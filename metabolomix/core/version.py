"""稼働中のサーバの版（起動時に 1 度だけ測る）と、更新の通知。

**なぜ要るか**: MCP サーバはクライアント（Claude Desktop 等）が起動したまま
生き続けるので、`git pull` でコードを更新しても**次の会話でも古いプロセスが
動き続ける**。さらに、サーバが開発中の作業ツリーから直に動いていると、関数の中の
遅い import が途中の書き換えを拾い、1 つのプロセスに違う版のコードが混ざりうる。
r2 の再解析（2026-11-25）では run の最中に main が動き、どの版で計算したかを
統計の記録の欄から推すしかなかった。

そこで (1) 起動の時に版（コミットと未コミットの変更の有無）を 1 度だけ測り
（`capture_build_info`）、統計の記録・報告の見出し・pipeline の記録と受領・差の書き出し・
根拠バンドル・`dataset_status` に同じ値を書く。(2) サーバは開発の作業ツリーではなく、
決めたコミットに置いた**配布の写し**（`scripts/deploy.ps1`。DEPLOY.md）から起こす。
更新は run の合間に配布のスクリプトで行い、MCP の道具からは行わない（どのチャットからでも
コードを進められた更新の道具は 2026-11-26 に外した）。

通知（`update_status`）は判定できないときは**すべて黙る**（オフライン・git 不在・
main 以外のブランチ）。通知が解析の邪魔をしてはいけないので、不明は通知なしに倒す。
このモジュールは stdlib だけに依存する（pipeline の worker も読む）。
"""
from __future__ import annotations

import hashlib
import subprocess
import threading
from datetime import datetime, timezone
from pathlib import Path

VERSION = "0.1.0"

#: 配布の正準ブランチ。開発のクローンはここに乗っている前提。
UPSTREAM_BRANCH = "main"
#: ローカルの git 操作（ネットワークを伴わない）の上限。
GIT_TIMEOUT_SEC = 10.0
#: fetch の上限。daemon スレッドで走るので、切れても誰も待たされない。
FETCH_TIMEOUT_SEC = 15.0
#: 配布の写しを作る・進めるスクリプト（DEPLOY.md）。通知の文面に書く。
DEPLOY_COMMAND = "powershell -ExecutionPolicy Bypass -File scripts/deploy.ps1"

_UNSET = object()
#: fetch が**成功した**ことを示す。未完了と失敗はどちらも「黙る」なので同一視してよい。
_fetch_ok = threading.Event()
_update_cache: object = _UNSET
_check_started = False
_check_lock = threading.Lock()
#: 起動の時に測った版（`capture_build_info`）。測る前は None。
_build_info: dict | None = None
_build_lock = threading.Lock()


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _git(*args: str, timeout: float = GIT_TIMEOUT_SEC) -> str | None:
    """git の標準出力（strip 済み）を返す。失敗・git 不在なら None。

    呼び出し側は None を「判定できなかった」として黙る側に倒すこと。
    """
    try:
        out = subprocess.run(
            ["git", "-C", str(_repo_root()), *args],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
            stdin=subprocess.DEVNULL, timeout=timeout, text=True, errors="replace")
    except (OSError, subprocess.TimeoutExpired):
        return None
    if out.returncode != 0:
        return None
    return (out.stdout or "").strip()


def _git_bytes(*args: str) -> bytes | None:
    """git の標準出力を bytes のまま返す（差分の指紋用。改行やエンコードを変えない）。"""
    try:
        out = subprocess.run(
            ["git", "-C", str(_repo_root()), *args],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
            stdin=subprocess.DEVNULL, timeout=GIT_TIMEOUT_SEC)
    except (OSError, subprocess.TimeoutExpired):
        return None
    return out.stdout if out.returncode == 0 else None


def _measure() -> dict:
    """版をいま測る。git が使えなければ `commit: None`（版数だけ）。

    `dirty` は追跡しているファイルの変更か、無視されていない未追跡のファイルがあること
    （`git status --porcelain`）。そのときの `dirty_fingerprint` は `git diff HEAD` と未追跡の
    ファイル名の sha256 の先頭 12 桁で、同じ未コミットの状態かを見分ける手がかり
    （中身の再現まではできない）。`checkout` は作業ツリーのフォルダ名（開発の木か配布の写しか）。
    """
    commit = _git("rev-parse", "HEAD")
    branch = _git("rev-parse", "--abbrev-ref", "HEAD")
    status = _git("status", "--porcelain") if commit else None
    dirty = bool(status) if status is not None else None
    fingerprint = None
    if dirty:
        digest = hashlib.sha256()
        digest.update(_git_bytes("diff", "HEAD", "--binary") or b"")
        untracked = sorted(line[3:] for line in (status or "").splitlines()
                           if line.startswith("??"))
        digest.update("\n".join(untracked).encode("utf-8"))
        fingerprint = digest.hexdigest()[:12]
    short = commit[:7] if commit else None
    label = VERSION + (f"+{short}" if short else "") + (".dirty" if dirty else "")
    return {
        "label": label,
        "version": VERSION,
        "commit": commit,
        "dirty": dirty,
        "dirty_fingerprint": fingerprint,
        "branch": None if branch in (None, "HEAD") else branch,
        "checkout": _repo_root().name,
        "captured_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }


def capture_build_info() -> dict:
    """起動の時に 1 度だけ版を測って覚える（2 度目からは覚えた値を返す）。

    `server.py` の起動と pipeline の worker の起動が呼ぶ。測る前にほかから
    `build_info()` が呼ばれたら、その時に測って覚える（テスト・CLI）。
    """
    global _build_info
    with _build_lock:
        if _build_info is None:
            _build_info = _measure()
        return dict(_build_info)


def build_info() -> dict:
    """起動の時に測った版（`label` `version` `commit` `dirty` `dirty_fingerprint` `branch`
    `checkout` `captured_at`）。記録に書くのはこの dict（`build_stamp`）。"""
    return capture_build_info()


def build_stamp() -> dict:
    """記録に書く版の欄（`label` `commit` `dirty` と、汚れていれば `dirty_fingerprint`、`checkout`）。"""
    info = build_info()
    stamp = {"label": info["label"], "commit": info["commit"], "dirty": info["dirty"],
             "checkout": info["checkout"]}
    if info.get("dirty_fingerprint"):
        stamp["dirty_fingerprint"] = info["dirty_fingerprint"]
    return stamp


def server_version() -> str:
    """`<version>+<git の短縮 SHA>`（未コミットの変更があれば末尾に `.dirty`）。git が無ければ版数だけ。

    起動の時に測った値（`capture_build_info`）で、途中で作業ツリーが変わっても更新しない。
    """
    return build_info()["label"]


def _reset_for_tests() -> None:
    """測った版を忘れる（テスト専用）。"""
    global _build_info
    with _build_lock:
        _build_info = None


def _run_update_fetch() -> None:
    """`origin/<UPSTREAM_BRANCH>` の ref を 1 回だけ更新する。

    成功したときだけフラグを立てる。失敗を握り潰すのは意図的で、
    オフラインのメンバーに通知の失敗を見せる意味がないため。
    """
    if _git("fetch", "--quiet", "origin", UPSTREAM_BRANCH,
            timeout=FETCH_TIMEOUT_SEC) is not None:
        _fetch_ok.set()


def start_update_check() -> None:
    """起動時に 1 回だけ、裏で fetch を投げる（プロセスにつき 1 回）。

    ツール呼び出しの中で同期実行すると、最初の 1 呼び出しがネットワーク待ちで
    止まる。daemon スレッドにしてあるので、終わっていなければ通知しないだけで
    サーバの終了を妨げない。
    """
    global _check_started
    with _check_lock:
        if _check_started:
            return
        _check_started = True
    threading.Thread(target=_run_update_fetch,
                     name="metabolomix-update-check", daemon=True).start()


def _behind_count(ref: str) -> int | None:
    count = _git("rev-list", "--count", f"HEAD..{ref}")
    if count is None:
        return None
    try:
        return int(count)
    except ValueError:
        return None


def _compute_update_status() -> dict | None:
    branch = _git("rev-parse", "--abbrev-ref", "HEAD")
    if branch == "HEAD":
        # 配布の写し（detached HEAD）。手元の main と比べる（ネットワークは要らない）。
        behind = _behind_count(UPSTREAM_BRANCH)
        if not behind or behind <= 0:
            return None
        return {
            "behind": behind,
            "message": (f"この配布の写しは手元の {UPSTREAM_BRANCH} より {behind} コミット遅れています。"
                        f"run の合間に `{DEPLOY_COMMAND}` で進め、MCP クライアントを再起動してください"
                        "（解析の途中では進めない。記録の版が混ざります）。"),
        }
    if branch != UPSTREAM_BRANCH:
        # 開発者は feature ブランチにいる。「配布物が遅れている」話ではないので鳴らさない。
        return None
    if not _fetch_ok.is_set():
        return None
    behind = _behind_count(f"origin/{UPSTREAM_BRANCH}")
    if not behind or behind <= 0:
        return None
    return {
        "behind": behind,
        "message": (f"origin/{UPSTREAM_BRANCH} より {behind} コミット遅れています。"
                    f"run の合間に git pull してから `{DEPLOY_COMMAND}` で配布の写しを進め、"
                    "MCP クライアントを再起動してください（pull だけでは起動中の古いプロセスが動き続けます）。"),
    }


def update_status() -> dict | None:
    """遅れていれば `{"behind": N, "message": ...}`、それ以外は None。

    main のクローンでは fetch が終わるまでは None を返すが**キャッシュしない**。起動直後の
    1 回目で黙ったことを覚えてしまうと、その後 fetch が届いても永久に通知できなくなるため。
    """
    global _update_cache
    if _update_cache is _UNSET:
        branch = _git("rev-parse", "--abbrev-ref", "HEAD")
        if branch == UPSTREAM_BRANCH and not _fetch_ok.is_set():
            return None
        _update_cache = _compute_update_status()
    return _update_cache  # type: ignore[return-value]
