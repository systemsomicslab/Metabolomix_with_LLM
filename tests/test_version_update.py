# tests/test_version_update.py
"""origin/main からの遅れ検知と、その通知の載せ方を固定する。

自動 pull はしない。走っている MCP サーバの裏でコードが変わると、import 済み
モジュールだけが古いまま残る混在状態になるため（docs/HISTRY.md 2026-09-04(4)）。
ここで縛るのは「黙るべきときに黙るか」が中心——通知機能が解析の邪魔をしては
いけないので、判定できない場合はすべて通知なしに倒す。
"""
import json as _json

import pytest

from metabolomix.core import version


@pytest.fixture(autouse=True)
def reset_version_state():
    """モジュール大域のキャッシュ・fetch 完了フラグをテスト間で持ち越さない。"""
    def _clear():
        version._update_cache = version._UNSET
        version._fetch_ok.clear()
    _clear()
    yield
    _clear()


def _fake_git(responses):
    """`_git` の差し替え。args の先頭サブコマンドで引く。"""
    def _run(*args, timeout=None):
        return responses.get(args[0])
    return _run


# ---------- 判定 ----------

def test_silent_until_fetch_succeeds(monkeypatch):
    """fetch が終わっていない間は通知しない（古い ref で誤った断定をしない）。"""
    monkeypatch.setattr(version, "_git", _fake_git({
        "rev-parse": "main", "rev-list": "7"}))
    assert version.update_status() is None


def test_reports_behind_count_on_main(monkeypatch):
    monkeypatch.setattr(version, "_git", _fake_git({
        "rev-parse": "main", "rev-list": "7"}))
    version._fetch_ok.set()
    status = version.update_status()
    assert status["behind"] == 7
    assert "git pull" in status["message"]
    assert "再起動" in status["message"]


def test_silent_when_up_to_date(monkeypatch):
    monkeypatch.setattr(version, "_git", _fake_git({
        "rev-parse": "main", "rev-list": "0"}))
    version._fetch_ok.set()
    assert version.update_status() is None


def test_silent_on_feature_branch(monkeypatch):
    """開発者は main 以外で作業する。そこで毎回鳴らせない。"""
    monkeypatch.setattr(version, "_git", _fake_git({
        "rev-parse": "feature/x", "rev-list": "12"}))
    version._fetch_ok.set()
    assert version.update_status() is None


def test_deployed_copy_compares_with_local_main_without_fetch(monkeypatch):
    """配布の写し（detached HEAD）は手元の main と比べる（fetch を待たない）。進め方は配布のスクリプト。"""
    seen = []

    def _run(*args, timeout=None):
        seen.append(args)
        return {"rev-parse": "HEAD", "rev-list": "3"}.get(args[0])

    monkeypatch.setattr(version, "_git", _run)
    status = version.update_status()
    assert status["behind"] == 3
    assert "scripts/deploy.ps1" in status["message"]
    assert ("rev-list", "--count", "HEAD..main") in seen


def test_deployed_copy_silent_when_level_with_main(monkeypatch):
    monkeypatch.setattr(version, "_git", _fake_git({"rev-parse": "HEAD", "rev-list": "0"}))
    assert version.update_status() is None


def test_silent_when_git_unavailable(monkeypatch):
    """git が無い・リポジトリでない場合は `_git` が None を返す。"""
    monkeypatch.setattr(version, "_git", _fake_git({}))
    version._fetch_ok.set()
    assert version.update_status() is None


def test_silent_when_count_is_not_a_number(monkeypatch):
    monkeypatch.setattr(version, "_git", _fake_git({
        "rev-parse": "main", "rev-list": "??"}))
    version._fetch_ok.set()
    assert version.update_status() is None


def test_status_is_computed_once(monkeypatch):
    """プロセス生存中は固定（起動時のコードが何かを示す値なので）。"""
    calls = []

    def _run(*args, timeout=None):
        calls.append(args[0])
        return {"rev-parse": "main", "rev-list": "2"}[args[0]]

    monkeypatch.setattr(version, "_git", _run)
    version._fetch_ok.set()
    assert version.update_status()["behind"] == 2
    calls.clear()
    assert version.update_status()["behind"] == 2
    assert calls == []


# ---------- 起動の時に測る版 ----------

def _fake_build_git(responses, *, diff=b""):
    def _run(*args, timeout=None):
        return responses.get(args[0])
    return _run, (lambda *args: diff)


@pytest.fixture
def fresh_build():
    version._reset_for_tests()
    yield
    version._reset_for_tests()


def test_build_info_clean_tree(monkeypatch, fresh_build):
    git, git_bytes = _fake_build_git({"rev-parse": "a" * 40, "status": ""})
    monkeypatch.setattr(version, "_git", git)
    monkeypatch.setattr(version, "_git_bytes", git_bytes)
    info = version.build_info()
    assert info["commit"] == "a" * 40
    assert info["dirty"] is False
    assert info["dirty_fingerprint"] is None
    assert info["label"] == f"{version.VERSION}+aaaaaaa"
    assert version.server_version() == info["label"]


def test_build_info_marks_uncommitted_changes(monkeypatch, fresh_build):
    git, git_bytes = _fake_build_git(
        {"rev-parse": "b" * 40, "status": " M metabolomix/x.py\n?? metabolomix/new.py"}, diff=b"diff")
    monkeypatch.setattr(version, "_git", git)
    monkeypatch.setattr(version, "_git_bytes", git_bytes)
    info = version.build_info()
    assert info["dirty"] is True
    assert info["label"].endswith("+bbbbbbb.dirty")
    assert len(info["dirty_fingerprint"]) == 12
    stamp = version.build_stamp()
    assert stamp["dirty"] is True and stamp["dirty_fingerprint"] == info["dirty_fingerprint"]


def test_build_info_is_measured_once(monkeypatch, fresh_build):
    """起動の時の値を返し続ける（途中で作業ツリーが動いても変えない）。"""
    git, git_bytes = _fake_build_git({"rev-parse": "c" * 40, "status": ""})
    monkeypatch.setattr(version, "_git", git)
    monkeypatch.setattr(version, "_git_bytes", git_bytes)
    first = version.capture_build_info()
    git2, _ = _fake_build_git({"rev-parse": "d" * 40, "status": " M x"})
    monkeypatch.setattr(version, "_git", git2)
    assert version.build_info() == first
    assert version.server_version().endswith("+ccccccc")


def test_build_info_without_git(monkeypatch, fresh_build):
    monkeypatch.setattr(version, "_git", lambda *a, **k: None)
    info = version.build_info()
    assert info["commit"] is None and info["dirty"] is None
    assert info["label"] == version.VERSION


def test_no_mcp_tool_moves_the_server_code():
    """更新は配布のスクリプトで行う。どのチャットからでもコードを進められる道具は持たない。"""
    import asyncio

    import server

    names = {tool.name for tool in asyncio.run(server.mcp.list_tools())}
    assert "server_update" not in names
    assert not hasattr(version, "apply_update")


# ---------- fetch の起動 ----------

def test_fetch_failure_leaves_checker_silent(monkeypatch):
    """オフライン・認証失敗は例外にせず、通知なしとして扱う。"""
    monkeypatch.setattr(version, "_git", _fake_git({
        "rev-parse": "main", "rev-list": "5"}))  # fetch だけ None
    version._run_update_fetch()
    assert not version._fetch_ok.is_set()
    assert version.update_status() is None


def test_fetch_success_enables_reporting(monkeypatch):
    monkeypatch.setattr(version, "_git", _fake_git({
        "fetch": "", "rev-parse": "main", "rev-list": "5"}))
    version._run_update_fetch()
    assert version._fetch_ok.is_set()
    assert version.update_status()["behind"] == 5


def test_start_update_check_runs_once(monkeypatch):
    started = []
    monkeypatch.setattr(version, "_check_started", False)
    monkeypatch.setattr(version.threading, "Thread",
                        lambda **kw: type("T", (), {"start": lambda self: started.append(kw)})())
    version.start_update_check()
    version.start_update_check()
    assert len(started) == 1
    assert started[0]["daemon"] is True


# ---------- 通知の載せ方 ----------

def test_dataset_status_carries_notice(monkeypatch):
    import numpy as np
    from metabolomix.core import session_state
    from metabolomix.mztab.dataset_state import DatasetState
    from metabolomix.tools.mztab_tools import dataset_status

    ds = DatasetState()
    ds.feature_matrix = np.ones((2, 2))
    ds.sample_names = ["s1", "s2"]
    ds.feature_ids = ["1", "2"]
    session_state.session = session_state.AnalysisSession()
    session_state.session.dataset = ds

    monkeypatch.setattr(version, "update_status", lambda: None)
    assert "update_available" not in _json.loads(dataset_status())

    monkeypatch.setattr(version, "update_status",
                        lambda: {"behind": 4, "message": "更新があります"})
    parsed = _json.loads(dataset_status())
    assert parsed["update_available"]["behind"] == 4


def test_load_dataset_shows_notice(tmp_path, monkeypatch):
    """入口ツールは `update_available` の鍵で更新を知らせる（最新なら鍵ごと出さない）。"""
    import json as _json

    from metabolomix.core import handles, session_state
    from metabolomix.tools.handle_tools import load_dataset
    from tests.reanalysis_fixtures import write_mztab

    mztab = write_mztab(tmp_path / "run" / "AlignResult-1.mzTab")
    session_state.session = session_state.AnalysisSession()
    try:
        monkeypatch.setattr(version, "update_status", lambda: None)
        assert "update_available" not in _json.loads(load_dataset(mztab_path=str(mztab)))

        monkeypatch.setattr(version, "update_status",
                            lambda: {"behind": 2, "message": "更新があります"})
        assert _json.loads(load_dataset(mztab_path=str(mztab)))["update_available"]["behind"] == 2
    finally:
        for handle in handles.registry.list():
            handles.registry.close(handle.handle_id)
        session_state.session = session_state.AnalysisSession()
