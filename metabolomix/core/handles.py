"""データセットのハンドル（spec 2026-10-22 §4 の 1）。

対話のセッション（`session_state.session`）はデータセットとライブラリを 1 つずつしか
持てない。並行の再解析のエージェントが別の極性・データセットを同時に扱うと上書きし合う
ので、1 つのサーバのプロセスにハンドル（ID）ごとの状態を並べて持つ。

`DatasetHandle` は `dataset` と `library` を `AnalysisSession` と**同じ名前**で持つ。
ツールは `holder_for(dataset_handle)` が返したものの `.dataset` / `.library` を読むだけで、
ハンドルを渡さない呼び出しは `session_state.session` に効く。

**読み込んだデータセットはすべてここに住む**（spec 2026-11-06 §5）。`load_dataset` も
`session.dataset = ds` でハンドルを 1 本足し、対話のセッションはその直近のハンドル
（`session.current_handle_id`）を指すだけになる。`load_dataset` で開いたハンドルは
常に直近になる（`adopt_handle` が登録と直近の切り替えを 1 つのロックの下でやる）。同じ入力を開き直した
ときは読み込み済みの基（DatasetState）を使い回すが、ハンドルには複製を渡す——片方の
前処理がもう片方に見えないようにするため。

同じハンドルへの呼び出しは `lock` で直列化する（`core.handle_dispatch` が取る。ハンドルを
省いた対話の呼び出しも、直近のハンドルのロックを取る）。

**ハンドルは読み込みの指定としてディスクに残る**（r2 の 8）。入力から開いたハンドル（`load_dataset`）は、
入力・試料の表・除外・前処理の手順・比較の spec を記録（`persistence`。`tools/_handle_store.py` が入れる）として
設定ファイルのフォルダの `data/handles/` に書き、データセット・行列・結果はそのキャッシュにする。上限
（`max_handles`）はメモリに置くデータセットの数で、超えたら古く使ったものを黙って追い出し（`evict`）、次に
使うときに記録から読み直す（`DatasetHandle.dataset`）。サーバを起動し直しても、同じ ID を渡せば記録から開き直す
（`get` / `peek`）。記録の無いハンドル（試験の `session.dataset = ds`・定量の派生）は追い出さない。

依存: session_state（LibraryState）と atomic_io だけ。tools は import しない。
"""
from __future__ import annotations

import itertools
import os
import threading
import uuid
from collections import OrderedDict

from metabolomix.core import session_state, user_config
from metabolomix.core.atomic_io import DomainError

__all__ = [
    "DEFAULT_MAX_HANDLES",
    "MAX_BASES",
    "MAX_BASE_BYTES",
    "available_memory_bytes",
    "estimate_state_bytes",
    "DatasetHandle",
    "Reservation",
    "HandleRegistry",
    "holder_for",
    "persist",
    "registry",
]

#: ハンドルの上限の設定キー（`[server] max_dataset_handles`）と、それが無いときの上限。
MAX_HANDLES_SETTING = "server.max_dataset_handles"
DEFAULT_MAX_HANDLES = 8
#: 読み込み済みの基を何本まで覚えておくか（LRU）。mzTab-M の基は 1 本数十 MB 程度だが、解析フォルダの
#: 大きな基はそれでは済まない（`per_sample_mz` だけで特徴 × 試料の数百万要素。`load_dataset` は
#: 基と開くたびの複製を持つ）。本数の上限がこれで、大きさの上限は `MAX_BASE_BYTES`（両方で追い出す）。
MAX_BASES = 4
#: 覚えておく基の見積もりの合計の上限（バイト。`estimate_state_bytes` の和）。1 つでこれを超える基は
#: キャッシュしない（毎回読み直す）。ハンドルの複製は基と別に持つので、実メモリはこの数倍になりうる。
MAX_BASE_BYTES = 2 * 1024 ** 3

#: `per_sample_mz` の 1 要素（試料名 → m/z の dict の 1 項目）と `feature_metadata` の 1 件の
#: 見積もりの大きさ（バイト。CPython の dict と float / 小さな dict の実測の桁）。
_BYTES_PER_MZ_CELL = 100
_BYTES_PER_FEATURE_META = 1500


def available_memory_bytes() -> int | None:
    """今、使える物理メモリ（バイト）。取れなければ None（呼び出し側は「分からない」として進む）。

    Windows は `GlobalMemoryStatusEx` の `ullAvailPhys`、POSIX は `SC_AVPHYS_PAGES × SC_PAGE_SIZE`。
    """
    try:
        if os.name == "nt":
            import ctypes

            class _MemoryStatus(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            status = _MemoryStatus()
            status.dwLength = ctypes.sizeof(_MemoryStatus)
            if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
                return None
            value = int(status.ullAvailPhys)
        else:
            value = int(os.sysconf("SC_AVPHYS_PAGES")) * int(os.sysconf("SC_PAGE_SIZE"))
    except (AttributeError, OSError, ValueError):
        return None
    return value if value > 0 else None


def _array_bytes(value) -> int:
    """配列（と、配列を値に持つ dict / list）の `nbytes` の和。"""
    nbytes = getattr(value, "nbytes", None)
    if isinstance(nbytes, int):
        return nbytes
    if isinstance(value, dict):
        return sum(_array_bytes(v) for v in value.values())
    if isinstance(value, (list, tuple)):
        return sum(_array_bytes(v) for v in value)
    return 0


#: 統計エンジンの行列（`PreparedMatrix`）が抱える配列の欄。
_PREPARED_ARRAY_FIELDS = ("log2", "qc_log2", "sample_values", "detected_units", "sample_detected",
                          "sample_raw_values")


def _stat_matrix_bytes(ds) -> int:
    """`ds.stat_matrices`（行列 ID → 登録）の `PreparedMatrix` の配列の `nbytes` の和。"""
    total = 0
    for entry in (getattr(ds, "stat_matrices", None) or {}).values():
        prepared = entry.get("prepared") if isinstance(entry, dict) else None
        total += sum(_array_bytes(getattr(prepared, name, None)) for name in _PREPARED_ARRAY_FIELDS)
    return total


def estimate_state_bytes(ds) -> int:
    """`DatasetState` が抱える大きさの見積もり（バイト）。

    行列（`feature_matrix` `detected_mask` の配列、
    `stat_matrices` の `PreparedMatrix` の配列）の `nbytes` に、
    検出された全セルの m/z（`per_sample_mz` の要素数 × 100）と特徴のメタデータ（件数 × 1500）を足す。
    基のキャッシュの上限の判定だけに使う概算で、他の入れ物（同定の候補など）は数えない。
    """
    total = sum(_array_bytes(getattr(ds, name, None))
                for name in ("feature_matrix", "detected_mask", "per_sample_rt"))
    total += _stat_matrix_bytes(ds)
    per_sample_mz = getattr(ds, "per_sample_mz", None) or {}
    total += sum(len(cells) for cells in per_sample_mz.values()) * _BYTES_PER_MZ_CELL
    total += len(getattr(ds, "feature_metadata", None) or {}) * _BYTES_PER_FEATURE_META
    return total


def max_handles() -> int:
    """開いておけるハンドルの上限（設定ファイルの `[server] max_dataset_handles`。1 未満は 1）。

    設定ファイルが読めなければ `CONFIG_INVALID`（DomainError。`DATASET_HANDLE_LIMIT` と同じく
    読み込みの入口が封筒にする）。黙って既定の上限に落とさない。
    """
    try:
        setting = user_config.get_setting(MAX_HANDLES_SETTING)
    except user_config.ConfigInvalidError as exc:
        raise DomainError(exc.code, exc.message, exc.details()) from exc
    if setting is None:
        return DEFAULT_MAX_HANDLES
    return max(1, int(setting.value))


#: 読み込みの指定を残し、追い出したデータセットを読み直す仕組み（`tools/_handle_store.py` が入れる。無ければ
#: 記録を書かず、追い出さない）。`save(handle)`・`restore(handle)`（`handle` に読み直して入れる。読み直せなければ
#: DomainError）・`stub(handle_id)`（記録から追い出した状態のハンドルを作る。無ければ None）・`delete(handle_id)`。
persistence = None


class DatasetHandle:
    """1 つのハンドルの状態。`dataset` / `library` は AnalysisSession と同じ名前。

    `dataset` は追い出されていれば（`evicted`）、読むときに記録から読み直す。読み直さずに今メモリにある
    データセットだけを見るときは `loaded_dataset`（一覧・ほかのハンドルを覗く処理）。"""

    def __init__(self, dataset, *, polarity, polarity_source, source: dict,
                 arf2_path=None, dcl_path=None, library=None, handle_id: str | None = None):
        self.handle_id = handle_id or f"dh_{uuid.uuid4().hex[:12]}"
        self._dataset = dataset
        self.evicted = dataset is None
        # 読み込みの指定をディスクに書いたか（書いたハンドルだけを追い出せる）
        self.saved = False
        # 記録の要約（追い出したハンドルの一覧に出す数。`persistence` が置く）
        self.counts: dict = {}
        self.library = library if library is not None else session_state.LibraryState()
        self.lock = threading.RLock()
        self.polarity = polarity
        self.polarity_source = polarity_source
        self.source = dict(source)
        self.arf2_path = arf2_path
        self.dcl_path = dcl_path
        self.created_seq = 0
        self.last_used_seq = 0
        # 上限に数えるか。定量の派生（`source.kind == "quant"`）は数えない: 記録が無いので追い出せず、数えると
        # 上限を埋めて、ほかのチャットに自分のハンドルを閉じさせることになる（PM レビューの 7）
        self.counts_toward_limit = self.source.get("kind") != "quant"
        # `lock` を持っている長い仕事（`handle_dispatch.LONG_RUNNING`）: `{"job_id", "tool", "since"}`。
        # 仕事の受付のスレッドがロックを取ってから放す前まで置く。ロックを待ちきれなかったほかの呼び出しの
        # `HANDLE_BUSY` がこれを名指す（ロックの外から読む。読むだけなので食い違っても封筒の文面だけ）。
        self.running_job: dict | None = None

    @property
    def dataset(self):
        """データセット。追い出されていれば記録から読み直す（読み直せなければ DomainError）。"""
        if self._dataset is None and self.evicted:
            with self.lock:
                if self._dataset is None and self.evicted:
                    if persistence is None:
                        raise DomainError("DATASET_HANDLE_NOT_FOUND",
                                          f"ハンドル {self.handle_id} のデータセットを読み直せない（記録の仕組みが無い）。",
                                          {"dataset_handle": self.handle_id})
                    persistence.restore(self)
                    self.evicted = False
                    registry.make_room(keep=self)
        return self._dataset

    @dataset.setter
    def dataset(self, value) -> None:
        self._dataset = value
        self.evicted = False

    @property
    def input_name(self) -> str:
        """入力の名前（パスは出さない。`pipeline-run.json` は run のフォルダ名。入力の無いハンドルは入口の種類）。"""
        from pathlib import PurePath

        path = (self.source or {}).get("path")
        if path:
            pure = PurePath(str(path))
            return (pure.parent.name if pure.name.lower() == "pipeline-run.json" else pure.name) or str(path)
        return (self.source or {}).get("kind") or "session"

    @property
    def label(self) -> str:
        """見出し・選択肢に出す短い説明: 入力の名前と極性。データセットを読み直さない。"""
        return f"{self.input_name} ({self.polarity})" if self.polarity else self.input_name

    @property
    def record_tag(self) -> str | None:
        """統計の記録に付けるタグ（`load_dataset(record_tag=...)`。読み込みの指定 `source` に持つので、追い出し・再起動の
        後も残る）。無ければ None。"""
        return (self.source or {}).get("record_tag")

    @property
    def summary_assay_kind(self) -> str:
        """種別（追い出したハンドルは記録の値。読み直さない）。"""
        if self._dataset is not None:
            return session_state.dataset_assay_kind(self._dataset)
        return (self.counts or {}).get("assay_kind") or "unknown"

    @property
    def loaded_dataset(self):
        """今メモリにあるデータセット（追い出されていれば None。読み直さない）。"""
        return self._dataset

    def evict(self) -> None:
        """データセットとライブラリの接続を手放す（記録は残す。次に `dataset` を読むと読み直す）。
        ロックを持って呼ぶ。"""
        self.close()
        self._dataset = None
        self.evicted = True

    @property
    def assay_kind(self) -> str:
        """データセットのアッセイ種別（`DatasetState.assay_kind`。`AnalysisSession.assay_kind` と同じ名前）。"""
        return session_state.dataset_assay_kind(self.dataset)

    @assay_kind.setter
    def assay_kind(self, value: str) -> None:
        self.dataset.assay_kind = session_state.normalize_assay_kind(value)

    def close(self) -> None:
        store = self.library.store
        if store is not None:
            store.close()
        self.library.store = None
        self.library.last_match = None


class Reservation:
    """`HandleRegistry.reserve` が取った 1 本の枠。読み込みの間だけ持ち、登録（`add`）か
    `release` で返す（どちらも 1 回だけ効く）。"""

    __slots__ = ("_registry", "active")

    def __init__(self, registry: "HandleRegistry"):
        self._registry = registry
        self.active = True

    def release(self) -> None:
        """使わなかった枠を返す（登録で使った・返した後なら何もしない）。"""
        self._registry._release(self)


class HandleRegistry:
    """ハンドルの登録簿。登録・参照・解放はプロセス内の 1 本のロックで守る。"""

    def __init__(self):
        self._lock = threading.Lock()
        self._handles: dict[str, DatasetHandle] = {}
        self._reserved = 0  # 受け付けてまだ登録していない読み込み（`reserve` の枠）の数
        self._bases: OrderedDict = OrderedDict()
        self._base_sizes: dict[str, int] = {}  # key -> `estimate_state_bytes`（置いた時点）
        self._seq = itertools.count(1)

    def _open_ids(self) -> list[str]:
        return sorted(self._handles)

    def _in_memory(self) -> list[DatasetHandle]:
        return [h for h in self._handles.values() if not h.evicted]

    def _counted(self) -> list[DatasetHandle]:
        """上限に数える、メモリにあるハンドル（定量の派生を除く）。"""
        return [h for h in self._in_memory() if h.counts_toward_limit]

    def _evict_until(self, room: int, *, keep: DatasetHandle | None = None) -> None:
        """メモリにあるハンドルが `room` 本以下になるまで、記録のある（`saved`）ハンドルを古く使った順に追い出す。

        ロックを取れない（ほかのスレッドが使っている）ハンドル・このスレッドが既にロックを持つ（使っている途中の）
        ハンドル・`keep` は追い出さない。`self._lock` を持って呼ぶ。"""
        candidates = sorted((h for h in self._counted() if h.saved and h is not keep),
                            key=lambda h: h.last_used_seq)
        for handle in candidates:
            if len(self._counted()) <= room:
                return
            if handle.lock._is_owned() or not handle.lock.acquire(blocking=False):
                continue
            try:
                handle.evict()
            finally:
                handle.lock.release()

    def make_room(self, *, keep: DatasetHandle | None = None) -> None:
        """メモリにあるハンドルが上限を超えていれば、古く使ったものを追い出す（読み直した直後に呼ぶ）。"""
        try:
            limit = max_handles()
        except DomainError:
            return
        with self._lock:
            self._evict_until(limit, keep=keep)

    def _refuse_if_full(self, *, loading: int = 0) -> None:
        """上限に数えるハンドル（`_counted`）と `loading`（読み込み中の枠）の和が上限なら、記録のあるハンドルを
        古く使った順に追い出して空ける。空かなければ（使用中・記録が無い）`DATASET_HANDLE_LIMIT`。

        断りの文は「閉じる」を勧めず、ほかのハンドルの ID も並べない（ほかのチャットの解析のハンドルを閉じさせない。
        PM レビューの 7）。待つか上限を上げるかだけを言う。`self._lock` を持って呼ぶ。"""
        limit = max_handles()
        if len(self._counted()) + loading >= limit:
            self._evict_until(limit - loading - 1)
        if len(self._counted()) + loading >= limit:
            # 追い出せない（使用中の・記録の無い）ハンドルだけで埋まっている
            waiting = "読み込み中の受付と、" if loading else ""
            raise DomainError(
                "DATASET_HANDLE_LIMIT",
                f"メモリに置けるデータセットの上限（{limit}）に達していて、{waiting}ほかの呼び出しが使っている"
                "（または記録が無く読み直せない）ハンドルしか無いので、今は空けられません。少し待って呼び直してください"
                f"（上限は {user_config.config_file_path().name} の {user_config.config_key(MAX_HANDLES_SETTING)} "
                "で変えられます）。",
                {"max_handles": limit, **({"loading": loading} if loading else {})})

    def check_capacity(self) -> None:
        """もう 1 本足せるかを読み込みの**前に**確かめる（上限なら `DATASET_HANDLE_LIMIT`）。

        長い読み込みを済ませてから断らないための前置き。読み込みの間に別の呼び出しが
        足しうるので、`add` も同じ検査をもう一度する。数えるのは開いているハンドルだけ
        （`load_dataset` の受付は `reserve` で読み込み中の枠も数える）。
        """
        with self._lock:
            self._refuse_if_full()

    def reserve(self) -> Reservation:
        """`load_dataset` の受付で 1 本の枠を取る。

        開いているハンドルと、受け付けてまだ登録していない読み込みの枠の和が上限なら
        `DATASET_HANDLE_LIMIT`（登録で必ず断られる読み込みを何本も回さないため）。取った枠は
        `add(handle, reservation=…)` が登録と同時に消すか、`Reservation.release` で返す。
        """
        with self._lock:
            self._refuse_if_full(loading=self._reserved)
            self._reserved += 1
            return Reservation(self)

    def _release(self, reservation: Reservation) -> None:
        with self._lock:
            self._consume(reservation)

    def _consume(self, reservation: Reservation | None) -> None:
        """枠を 1 回だけ返す。`self._lock` を持って呼ぶ。"""
        if reservation is not None and reservation.active and reservation._registry is self:
            reservation.active = False
            self._reserved -= 1

    def add(self, handle: DatasetHandle, reservation: Reservation | None = None) -> None:
        """登録する。上限の検査（開いているハンドルの数）をもう一度する（受付の後の最後の砦）。

        `reservation` を渡すと、登録と同じロックの下でその枠を消す（断られたら枠は残り、
        呼び出し側が `release` する）。
        """
        with self._lock:
            if handle.counts_toward_limit:
                self._refuse_if_full()
            self._consume(reservation)
            seq = next(self._seq)
            handle.created_seq = handle.last_used_seq = seq
            self._handles[handle.handle_id] = handle

    def _from_disk(self, handle_id) -> DatasetHandle | None:
        """記録だけがあるハンドル（再起動の前に開いたもの）を、追い出した状態で登録して返す。
        `self._lock` を持って呼ぶ。"""
        if persistence is None or not isinstance(handle_id, str):
            return None
        handle = persistence.stub(handle_id)
        if handle is None:
            return None
        handle.created_seq = handle.last_used_seq = next(self._seq)
        self._handles[handle.handle_id] = handle
        return handle

    def get(self, handle_id: str) -> DatasetHandle:
        with self._lock:
            handle = self._handles.get(handle_id) or self._from_disk(handle_id)
            if handle is None:
                raise DomainError(
                    "DATASET_HANDLE_NOT_FOUND",
                    f"ハンドル {handle_id!r} は開いていません（閉じたか、サーバが再起動した）。"
                    "load_dataset で開き直してください。対話のセッションの状態には"
                    "落としていません。",
                    {"dataset_handle": handle_id, "open_handles": self._open_ids()})
            handle.last_used_seq = next(self._seq)
            return handle

    def holds(self, handle) -> bool:
        """`handle` がまだ登録簿にあるか（閉じられていないか）。記録は読まない。"""
        with self._lock:
            return self._handles.get(getattr(handle, "handle_id", None)) is handle

    def peek(self, handle_id) -> DatasetHandle | None:
        """使用の記録を動かさずに引く（無ければ None。記録だけがあるハンドルは追い出した状態で登録する）。"""
        with self._lock:
            return self._handles.get(handle_id) or self._from_disk(handle_id)

    def close(self, handle_id: str) -> None:
        with self._lock:
            if handle_id not in self._handles:
                self._from_disk(handle_id)      # 再起動の前に開いた（記録だけの）ハンドルも閉じられる
            handle = self._handles.pop(handle_id, None)
        if handle is None:
            raise DomainError(
                "DATASET_HANDLE_NOT_FOUND",
                f"ハンドル {handle_id!r} は開いていません。",
                {"dataset_handle": handle_id, "open_handles": self._open_ids()})
        with handle.lock:
            # 記録はハンドルのロックの下で消す: 走っている呼び出しの後片付けの `persist` と順番をそろえ、閉じた
            # ハンドルの記録を書き戻させない（`persist` は登録簿に無いハンドルを書かない。PM レビューの 17）
            if persistence is not None:
                persistence.delete(handle_id)   # 閉じたハンドルは再起動の後も開き直さない
            handle.close()

    def list(self) -> list[DatasetHandle]:
        with self._lock:
            return sorted(self._handles.values(), key=lambda h: h.created_seq)

    def handles_for_arf2(self, sha256: str) -> list[DatasetHandle]:
        """開いているハンドルのうち、データセットの `.arf2` の sha256 が `sha256` のもの（開いた順）。

        ハンドルの `.arf2`（`load_dataset(arf2_path=…)` の明示、無ければデータセットの記録）の
        ハッシュは、読み込みが `source_files` に残した値を使い、無ければ `file_digest.sha256_of`
        で測る。読めない・無い `.arf2` のハンドルは数えない。ハンドルのロックは取らない
        （呼び出し側が、ハンドルごとに自分のロックの下で触る）。
        """
        return [h for h in self.list() if _arf2_sha256(h) == sha256]

    # ---------- 読み込み済みの基 ----------

    def cached_base(self, key: str):
        """`(dataset, signature)` を返す（無ければ None）。指紋の照合は呼び出し側。"""
        with self._lock:
            entry = self._bases.get(key)
            if entry is not None:
                self._bases.move_to_end(key)
            return entry

    def put_base(self, key: str, dataset, signature) -> None:
        """基を覚える。件数（`MAX_BASES`）と見積もりの合計（`MAX_BASE_BYTES`）の両方で LRU を追い出す。

        1 つで `MAX_BASE_BYTES` を超える基は入れない（同じキーの古い基は捨てる。既存の他の基は残す）。
        """
        size = estimate_state_bytes(dataset)
        with self._lock:
            self._bases.pop(key, None)
            self._base_sizes.pop(key, None)
            if size > MAX_BASE_BYTES:
                return
            self._bases[key] = (dataset, signature)
            self._base_sizes[key] = size
            while len(self._bases) > MAX_BASES or (
                    len(self._bases) > 1 and sum(self._base_sizes.values()) > MAX_BASE_BYTES):
                evicted, _entry = self._bases.popitem(last=False)
                self._base_sizes.pop(evicted, None)


def _arf2_sha256(handle: DatasetHandle) -> str | None:
    """ハンドルの `.arf2` の sha256（無い・読めなければ None）。"""
    from metabolomix.core import file_digest
    from metabolomix.dataset.artifacts import artifact_path

    ds = handle.loaded_dataset          # 追い出したハンドルは読み直さない（明示の .arf2 だけで照らす）
    path = handle.arf2_path or (artifact_path(ds, "arf2") if ds is not None else None)
    if not path:
        return None
    recorded = (getattr(ds, "source_files", None) or {}).get(str(path))
    if recorded:
        return recorded
    try:
        return file_digest.sha256_of(path)
    except OSError:
        return None


registry = HandleRegistry()


def persist(handle) -> None:
    """ハンドルの読み込みの指定を書き直す（変わっていなければ書かない。記録の無いハンドル・仕組みが無いなら何もしない）。
    書けなくても呼び出しは止めない（次の呼び出しで書き直す）。ハンドルのロックを持って呼ぶ。

    登録簿に無い（閉じた）ハンドルは書かない: `dataset_close` の呼び出しの後片付けや、閉じられる前に走っていた呼び出しが
    記録を書き戻すと、閉じたハンドルが再起動の後に開き直る（PM レビューの 17）。"""
    if persistence is None or handle is None or handle.evicted or not registry.holds(handle):
        return
    try:
        persistence.save(handle)
    except (OSError, DomainError, ValueError, TypeError):
        pass


def holder_for(dataset_handle: str | None):
    """`None` なら対話のセッション、そうでなければそのハンドル（無ければ DomainError）。

    `registry` は module 修飾で読む（テストが差し替える）。
    """
    if dataset_handle is None:
        return session_state.session
    return registry.get(dataset_handle)
