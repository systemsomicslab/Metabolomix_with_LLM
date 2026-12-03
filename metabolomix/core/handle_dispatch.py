"""すべての道具の呼び出しをイベントループの外で回し、所定の時間で返らなければ受付番号を返す
（spec 2026-10-22 §4 の 1・spec 2026-11-06 §5・r2 の 10）。

FastMCP は同期関数のツールをイベントループのスレッドでそのまま呼ぶ。1 本が長く走ると、ほかの呼び出しは
すべて待たされ、デスクトップアプリの中継（36〜60 秒ほど）やチャット（240 秒）が呼び出しを諦めても、サーバの
仕事は走り続けてロックを持つ。そこで:

- **すべての同期の道具を、受付（`core.pending_loads.jobs`）のスレッドで回す**。呼び出しは最長
  `CALL_WAIT_SECONDS`（20 秒）待ち、その中で終われば戻り値をそのまま返す（受付は忘れる。例外もそのまま
  投げ直す）。終わらなければ `{"status": "running", "job_id": "job_…", "tool", "dataset_handle"?, "next"}` を
  返して仕事は続け、結果は `job_status(job_id)` で引く。待つ秒数の引数（旧 `wait_seconds`）は無い。
  例外は `OWN_WAIT`（自分で受付・待ちをする道具）だけで、これはワーカースレッドで呼ぶ。
- `dataset_handle` を渡した呼び出し: そのハンドルのロックの下で回す。
- 渡さない呼び出し（引数に `dataset_handle` を持つ道具と `SESSION_READERS`）: 開いているハンドルがちょうど 1 つで
  直近なら、**そのロックの下で**回す（同じデータセットへの対話と再解析の呼び出しが重ならない）。呼び出しの間は
  `session_state.pinned_handle` でそのハンドルに固定するので、途中で `load_dataset` が直近を切り替えても、ロックを
  取っていない別のハンドルの状態を触らない。ロックを待つ間にそのハンドルが閉じられたら、ツールを呼ばずに
  `missing_state` を返す。ハンドルが無ければそのまま呼び、2 つ以上なら尋ねる（下）。
- ロックは最長 `HANDLE_LOCK_WAIT`（15 秒。`CALL_WAIT_SECONDS` より短く、待ちきれないときは受付番号でなく封筒で
  返る）だけ待つ。空かなければツールを呼ばずに `HANDLE_BUSY`（`mcp_errors.handle_busy`。ロックを持つ呼び出しの
  `job_id` と道具）を返す——際限なく待つと、諦められた呼び出しが仕事の後でロックを取って黙って効く。2 つの
  ハンドルのロックを自分で取るツール（`dataset_merge_polarities`）も `acquire_all` で同じ上限と封筒を使う。
  `LONG_RUNNING`（長くかかると分かっている道具）だけは、ロックが空くまで待つ（受付番号を返してあるので、
  呼び出し側は `job_status` で引ける。待つ間の `job_status` は `queued_behind` で前の仕事を名指す）。
- ロックを持つ間は `DatasetHandle.running_job` に受付番号と道具を置く（ほかの呼び出しの `HANDLE_BUSY` がそれを
  名指す）。
- **暗黙の直近は、開いているハンドルが 1 つのときだけ**（r2 の 8）。`dataset_handle` を省いた呼び出しは、
  登録簿のハンドル（追い出したものも数える）がちょうど 1 つでそれが直近ならそれに固定して回し、2 つ以上
  （か、ただ 1 つが直近でない）なら何もせずに `needs_input`（`dataset_handle` を尋ねる。選択肢は入力の名前・
  極性・種別）を返す。直近が切り替わったことに気づかずに別のデータへ書く（陽の報告が陰のフォルダに入る）のを、
  呼び出しの側で止めるため。
- 呼び出しの後、ロックを放す前にハンドルの読み込みの指定を書き直す（`handles.persist`。変わっていなければ
  書かない）。追い出し・再起動の後に同じ手順で作り直せるようにするため。
- `SESSION_READERS`（`dataset_handle` を持たないが `session.dataset` / `session.library` を読むツール）も、
  渡さない呼び出しと同じ道を通す。ロックを取らずに読むと、同じデータセットへの別の呼び出しが行列を書き換えたり、
  `library_load` が store を閉じたりする最中に読んでしまう。

`install(mcp)` は全ツールの登録が済んだ後（server.py の末尾）で 1 回呼ぶ。包むのは同期の道具すべて（元から async の
道具は包まない）。包んだ関数は `tool.fn` を差し替えるだけで、module の関数はそのまま——ツールの中から別のツールの
関数を直に呼んでも、同じスレッドでそのまま走る（もう一度スレッドへ回したりロックを取り直したりしない）。
"""
from __future__ import annotations

import functools
import inspect
import json
import time

import anyio

from metabolomix.core import handles, output_limits, pending_loads, session_state
from metabolomix.core.atomic_io import DomainError
from metabolomix.core.mcp_errors import handle_busy, missing_state, mztab_error, needs_input
from metabolomix.core.serialization import json_payload

__all__ = ["CALL_WAIT_SECONDS", "HANDLE_LOCK_WAIT", "LONG_RUNNING", "NO_RESTORE", "OWN_WAIT",
           "SESSION_READERS", "acquire_all", "install", "queued_behind"]

#: 呼び出しが結果を待つ秒数。超えたら仕事を続けたまま受付番号（`job_…`）を返す。デスクトップアプリの中継が
#: 呼び出しを打ち切る 36〜60 秒ほどより短く（`pending_loads.MAX_WAIT_SECONDS` 以下）。
CALL_WAIT_SECONDS = 20.0

#: ハンドルのロックを待つ秒数（超えたらツールを呼ばずに `HANDLE_BUSY`）。`CALL_WAIT_SECONDS` より短く、
#: 待ちきれない呼び出しが受付番号でなく封筒ですぐ返るように。`LONG_RUNNING` の道具はこの上限を使わず、
#: ロックが空くまで待つ。
HANDLE_LOCK_WAIT = 15.0

#: 自分で受付と待ちをする道具（包みの受付に載せず、ワーカースレッドで呼ぶ）。`load_dataset` は読み込みを
#: 受付（`ld_…`）のスレッドで始めて `CALL_WAIT_SECONDS` 待ち、`dataset_load_status` / `job_status` は受付簿の
#: ロックを取って読み、終わるのを最長 `pending_loads.POLL_WAIT_SECONDS` 待つ（受付番号を返す側ではなく引く側）。
OWN_WAIT = frozenset({"load_dataset", "dataset_load_status", "job_status"})

#: 長くかかると分かっている道具。ハンドルのロックが空くまで待つ（ほかの道具は `HANDLE_LOCK_WAIT` で
#: `HANDLE_BUSY`）。受付番号を返すのはすべての道具と同じ。
LONG_RUNNING = frozenset({
    "pathway_project",        # MSLipidMapper（研究室サーバ → ローカルの R。最悪で 600 秒を超える）
    "dataset_homolog_check",  # auto は全特徴の名前を GOSLIN で読む（分のオーダー）
})

#: `dataset_handle` を持たないが、直近のハンドルの `session.dataset` / `session.library` を
#: （自身か、ヘルパー経由で）読むツール。直近のハンドルがあれば、そのロックと固定の下で回す。
#: 自身のソースで読むものは `tests/test_session_handle_unification.py` の検査が捕まえる（ヘルパー経由は手で載せる）。
SESSION_READERS: frozenset[str] = frozenset()  # 今は無い（全部が `dataset_handle` を持つ）


def _acquire(handle, *, queue: bool) -> str | None:
    """ハンドルのロックを取る。取れたら None、取れなければ何もせずに `HANDLE_BUSY` の封筒。

    `queue`（`LONG_RUNNING`）はロックが空くまで待ち、ほかは最長 `HANDLE_LOCK_WAIT` 秒だけ待つ（RLock なので、
    同じスレッドが持っていればすぐ取れる）。受付のスレッドで取ったら `handle.running_job` に受付番号と道具を置く。
    """
    started = time.monotonic()
    if queue:
        handle.lock.acquire()
    elif not handle.lock.acquire(timeout=HANDLE_LOCK_WAIT):
        return _busy(handle, time.monotonic() - started)
    entry = pending_loads.current_entry()
    if entry is not None and getattr(handle, "running_job", None) is None:
        handle.running_job = {"job_id": entry.job_id, "tool": entry.tool, "since": time.monotonic()}
    return None


def acquire_all(handle_list) -> tuple[list, str | None]:
    """自分でロックを取るツール（`dataset_merge_polarities`。引数に `dataset_handle` を持たず、2 つのハンドルの
    ロックを取る）の待ち。渡した順にロックを取り、待つのは**全部で**最長 `HANDLE_LOCK_WAIT` 秒（1 本ごとでは
    ない——1 本ごとに待つと呼び出しの待ちを超え、受付番号の後で黙って効く）。

    取れれば (取ったハンドル, None)。放すのは呼び出し側（逆順に `lock.release()`）。待ちきれなければ、取った
    ロックを放して ([], `HANDLE_BUSY`)（空かなかったハンドルを持つ呼び出しがあれば名指す。`_busy`）。
    """
    started = time.monotonic()
    deadline = started + HANDLE_LOCK_WAIT
    acquired: list = []
    for handle in handle_list:
        if handle.lock.acquire(timeout=max(0.0, deadline - time.monotonic())):
            acquired.append(handle)
            continue
        for held in reversed(acquired):
            held.lock.release()
        return [], _busy(handle, time.monotonic() - started)
    return acquired, None


def _release(handle) -> None:
    """`_acquire` で取ったロックを放す（自分が置いた `running_job` を外してから）。"""
    entry = pending_loads.current_entry()
    running = getattr(handle, "running_job", None)
    if entry is not None and running is not None and running.get("job_id") == entry.job_id:
        handle.running_job = None
    handle.lock.release()


def _busy(handle, waited: float) -> str:
    """ロックを待ちきれなかったときの `HANDLE_BUSY`（ロックを持つ呼び出しがあれば名指す）。"""
    running = getattr(handle, "running_job", None)
    job = None
    if running and running.get("job_id"):
        since = running.get("since")
        job = {"job_id": running["job_id"], "tool": running.get("tool"),
               "running_s": round(time.monotonic() - since, 1) if since is not None else None}
    return handle_busy(handle.handle_id, waited, job)


#: 追い出したハンドルを読み直さずに呼ぶツール（データセットを読まない。読み直せない入力のハンドルも閉じられる）。
NO_RESTORE = frozenset({"dataset_close"})


def _restore_failed(handle, name: str | None) -> str | None:
    """追い出したハンドルを、ツールを呼ぶ前に（ロックの下で）読み直す。読み直せなければその封筒
    （`DATASET_HANDLE_STALE`・入力が無いなど。ツールの中で例外にしない）、読み直せたか要らなければ None。"""
    if not handle.evicted or name in NO_RESTORE:
        return None
    try:
        handle.dataset
    except DomainError as exc:
        return mztab_error(exc.code, exc.message, exc.details or None)
    return None


def _with_reload_notes(payload, handle, was_evicted: bool):
    """追い出していたハンドルをこの呼び出しで記録から読み直したなら、読み直しの注記（`load_notes`）を戻り値の
    `reload_notes` に足す（読み直しで新しく分かったこと〔タグやフラグが読めない等〕を黙らない。PM レビューの 17）。
    JSON の object の戻り値だけ（画像などはそのまま）。注記が無ければ足さない。"""
    if not was_evicted or handle.evicted:
        return payload
    notes = list(getattr(handle.loaded_dataset, "load_notes", None) or [])
    if not notes or not isinstance(payload, str):
        return payload
    try:
        body = json.loads(payload)
    except ValueError:
        return payload
    if not isinstance(body, dict) or "reload_notes" in body:
        return payload
    body["reload_notes"] = {
        "dataset_handle": handle.handle_id, "n": len(notes), "first": notes[:3],
        "note": "このハンドルはメモリから追い出されていたので、この呼び出しで記録から読み直した。その読み込みの注記"
                "（全量は dataset_status の load_notes）。"}
    return json_payload(body)


def _call_locked(fn, kwargs: dict, *, queue: bool = False, name: str | None = None):
    handle = handles.registry.peek(kwargs.get("dataset_handle"))
    if handle is None:
        # 未知のハンドルはロックを取らずに呼ぶ（ツール側が封筒で答える）。
        return fn(**kwargs)
    busy = _acquire(handle, queue=queue)
    if busy is not None:
        return busy
    try:
        was_evicted = handle.evicted
        failed = _restore_failed(handle, name)
        if failed is not None:
            return failed
        return _with_reload_notes(fn(**kwargs), handle, was_evicted)
    finally:
        handles.persist(handle)
        _release(handle)


def _call_pinned(fn, kwargs: dict, handle, *, queue: bool = False, name: str | None = None):
    """`dataset_handle` を省いた呼び出しを、直近だったハンドルのロックと固定の下で呼ぶ。

    ロックを待つ間にそのハンドルが閉じられていれば、ツールを呼ばずに `missing_state` を返す
    （閉じたハンドルの代わりに、直近になった別のハンドルやセッション自身のライブラリを
    黙って使わない。何もしていないので、呼び直せば今の直近で動く）。待ちきれなければ
    `HANDLE_BUSY`（`_acquire`）。
    """
    busy = _acquire(handle, queue=queue)
    if busy is not None:
        return busy
    try:
        if handles.registry.peek(handle.handle_id) is not handle:
            return missing_state(
                "dataset", ["load_dataset"],
                f"この呼び出しが動く前に、直近のデータセットのハンドル {handle.handle_id} が"
                "閉じられました。何もしていません（別のハンドルへは落としていません）。"
                "load_dataset で読み直すか、呼び直してください。")
        was_evicted = handle.evicted
        failed = _restore_failed(handle, name)
        if failed is not None:
            return failed
        with session_state.pinned_handle(handle.handle_id):
            return _with_reload_notes(fn(**kwargs), handle, was_evicted)
    finally:
        handles.persist(handle)
        _release(handle)


def _implicit_handle(name: str):
    """`dataset_handle` を省いた呼び出しが使うハンドル。`(ハンドル or None, 封筒 or None)`。

    開いているハンドルが無ければ (None, None)（ツールが自分で答える。たいてい `missing_state`）。ちょうど 1 つで、
    それが直近（`load_dataset` が開いたもの）ならそれ。2 つ以上か、ただ 1 つのハンドルが直近でない（直近を
    閉じた・再起動の後に ID で開き直しただけ）なら `needs_input`（どのデータかを尋ねる。直近でないデータを黙って
    使わない）。"""
    open_handles = handles.registry.list()
    if not open_handles:
        return None, None
    current = getattr(session_state.session, "current_handle_id", None)
    if len(open_handles) == 1 and open_handles[0].handle_id == current:
        return open_handles[0], None
    options = [{"value": h.handle_id,
                "label": f"{h.label} [{h.summary_assay_kind}]"
                         + ("（直近に読み込んだもの）" if h.handle_id == current else "")}
               for h in open_handles]
    why = (f"データセットのハンドルが {len(open_handles)} つ開いているので" if len(open_handles) > 1
           else "開いているハンドルは直近に読み込んだものではない（直近は閉じた）ので")
    return None, needs_input(
        "dataset_handle",
        f"{why}、dataset_handle を省いた呼び出しがどのデータに効くかを決めない（直近に読み込んだものを"
        "黙って使うと、別の解析のデータに書きうる）。どれかを dataset_handle に入れて呼び直す。",
        options, argument="dataset_handle", retry_tools=[name])


class _Raised:
    """呼び出しが投げた例外（受付のスレッドから呼び出し側へ運ぶ。待ちの中で返れば投げ直す）。"""

    __slots__ = ("exc",)

    def __init__(self, exc: BaseException):
        self.exc = exc


def settled(payload):
    """受付の戻り値を、引く側（`job_status`）へ渡す形にする: 運んだ例外は封筒にする（`DomainError` は
    `mztab_error`、ほかは `JOB_FAILED`。例外の文言は置き場所を含みうるので種類だけ）。ほかはそのまま。"""
    if not isinstance(payload, _Raised):
        return payload
    exc = payload.exc
    if isinstance(exc, DomainError):
        return mztab_error(exc.code, exc.message, exc.details or None)
    return pending_loads.job_failure_envelope(exc)


def _catching(call):
    def run():
        try:
            return call()
        except Exception as exc:  # noqa: BLE001 - 呼び出し側で投げ直すか封筒にする
            return _Raised(exc)
    return run


def _job_call(fn, kwargs: dict, handle, name: str, *, takes_handle: bool):
    """受付のスレッドで回す呼び出し。`dataset_handle` を渡した呼び出しはそのハンドルのロックの下、省いた呼び出しは
    受け付けたときに決めた `handle`（開いているただ 1 つのハンドル。`_implicit_handle`）のロックと固定の下
    （`_call_pinned`）、ハンドルを取らない道具・ハンドルが無ければそのまま呼ぶ。"""
    queue = name in LONG_RUNNING
    if takes_handle and kwargs.get("dataset_handle") is not None:
        call = functools.partial(_call_locked, fn, kwargs, queue=queue, name=name)
    elif takes_handle and handle is not None:
        call = functools.partial(_call_pinned, fn, kwargs, handle, queue=queue, name=name)
    else:
        call = functools.partial(fn, **kwargs)
    return _catching(call)


def _wrap_call(fn, name: str, *, takes_handle: bool):
    """同期の道具を、受付のスレッドで回して `CALL_WAIT_SECONDS` 待つ形で包む。"""

    @functools.wraps(fn)
    async def runner(**kwargs):
        implicit = None
        if takes_handle and kwargs.get("dataset_handle") is None:
            implicit, asked = _implicit_handle(name)
            if asked is not None:
                return asked
        handle_id = kwargs.get("dataset_handle") or (implicit.handle_id if implicit is not None else None)
        try:
            # 受付番号を返すまでは、省いた job_status の候補に並べない（ここで結果を直に待つので）。
            entry = pending_loads.jobs.submit(_job_call(fn, kwargs, implicit, name, takes_handle=takes_handle),
                                              tool=name, label=handle_id, announced=False)
        except DomainError as exc:  # 走っている受付が上限（JOB_LIMIT）
            return mztab_error(exc.code, exc.message, exc.details or None)
        payload = await anyio.to_thread.run_sync(entry.wait, CALL_WAIT_SECONDS)
        if entry.done.is_set():
            # 待ちが切れた直後に終わった仕事は、wait が None を返しても結果が置いてある（終わりは結果を置いてから
            # done を立てる）。None を返さず、置かれた結果を読む（PM レビューの 11）。
            payload = entry.payload
            pending_loads.jobs.discard(entry.job_id)  # 受付番号を誰にも渡していないので覚えない
            if isinstance(payload, _Raised):
                raise payload.exc
            return payload
        pending_loads.jobs.announce(entry.job_id)
        return json_payload({
            "status": "running", "job_id": entry.job_id, "tool": name,
            **({"dataset_handle": handle_id} if handle_id else {}),
            **queued_behind(handle_id, entry.job_id),
            "note": (f"{CALL_WAIT_SECONDS:g} 秒で終わらなかったので、仕事を続けたまま受付番号を返した。結果は "
                     "job_status で引く（その間、同じハンドルへのほかの呼び出しは最長 "
                     f"{HANDLE_LOCK_WAIT:g} 秒待ってから何もせずに HANDLE_BUSY を返す）。"),
            "next": f'job_status(job_id="{entry.job_id}")'})

    return runner


def _wrap_thread(fn, name: str):
    """自分で受付と待ちをする道具（`OWN_WAIT`）をワーカースレッドで呼ぶ。"""

    @functools.wraps(fn)
    async def runner(**kwargs):
        return await anyio.to_thread.run_sync(functools.partial(fn, **kwargs))

    return runner


def queued_behind(handle_id: str | None, job_id: str) -> dict:
    """`job_id` の仕事がまだロックを待っていて、別の呼び出しがそのハンドルのロックを持っていれば
    `{"queued_behind": {"job_id", "tool"}}`、そうでなければ空。"""
    handle = handles.registry.peek(handle_id) if handle_id else None
    running = getattr(handle, "running_job", None) if handle is not None else None
    if not running or not running.get("job_id") or running["job_id"] == job_id:
        return {}
    return {"queued_behind": {"job_id": running["job_id"],
                              **({"tool": running["tool"]} if running.get("tool") else {})}}


def _limit_output(runner, name: str):
    """包んだ道具の戻り値に、設定ファイルの表の行数の上限（`[output] max_table_rows`）を掛ける
    （`core/output_limits.py`。設定が無ければ何も変えない）。どのツールの戻り値もここを通るので、1 か所で足りる。"""

    @functools.wraps(runner)
    async def limited(**kwargs):
        return output_limits.apply(name, await runner(**kwargs))

    return limited


def install(mcp) -> list[str]:
    """同期の道具をすべて包む（`OWN_WAIT` はワーカースレッドへ、ほかは受付へ）。包んだツール名を返す
    （2 回目は空）。"""
    wrapped = []
    for name, tool in mcp._tool_manager._tools.items():
        if tool.is_async:  # 元から async のツールと、包み済みのツール
            continue
        if name in OWN_WAIT:
            tool.fn = _wrap_thread(tool.fn, name)
        else:
            takes_handle = (name in SESSION_READERS
                            or "dataset_handle" in inspect.signature(tool.fn).parameters)
            tool.fn = _wrap_call(tool.fn, name, takes_handle=takes_handle)
        tool.fn = _limit_output(tool.fn, name)
        tool.is_async = True
        wrapped.append(name)
    return sorted(wrapped)
