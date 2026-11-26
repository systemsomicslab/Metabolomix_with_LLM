"""道具の受付番号（`job_…`）と `job_status`（棚卸し B10-T27-T43・C6-M09-M10・r2 の 10）。

どの道具も `handle_dispatch.CALL_WAIT_SECONDS`（20 秒）の中で終わらなければ、仕事を続けたまま
`{"status": "running", "job_id"}` を返す（待つ秒数の引数は無い）。包みの振る舞いは、同じ名前の小さな
ツールを登録した FastMCP に `install` を当てて確かめる（本物の道具の中身に依らない）。待ちの秒数は
`tests.wait_helpers._waited` で 1 回の呼び出しの間だけ変える。待つところにはすべて期限を付ける。
"""
from __future__ import annotations

import asyncio
import json
import threading

import pytest
from mcp.server.fastmcp import FastMCP

import server
from tests.wait_helpers import _waited
from metabolomix.core import handle_dispatch, handles, pending_loads, session_state
from metabolomix.core.atomic_io import DomainError
from metabolomix.mztab.dataset_state import DatasetState
from metabolomix.tools import handle_tools

_TIMEOUT = 30.0


@pytest.fixture
def fresh(monkeypatch):
    monkeypatch.setattr(session_state, "session", session_state.AnalysisSession())
    book = pending_loads.PendingJobs()
    monkeypatch.setattr(pending_loads, "jobs", book)
    yield book
    for entry in list(book._entries.values()):
        assert entry.wait(_TIMEOUT) is not None, f"仕事が終わらない: {entry.load_id}"


@pytest.fixture
def mini():
    """`dataset_homolog_check` の名前を借りた小さなツール（`release` を放すまで終わらない）。"""
    app = FastMCP("job-test")
    state = {"release": threading.Event(), "started": threading.Event(), "error": None,
             "seen_handle": None, "lock_held": None}

    @app.tool(structured_output=False)
    def dataset_homolog_check(spec: str = "x", dataset_handle: str | None = None) -> str:
        state["started"].set()
        handle = handles.registry.peek(dataset_handle or session_state.session.current_handle_id)
        if handle is not None:
            # 受付のスレッドがハンドルのロックを持っている（別のスレッドからは取れない）。
            probe = {}

            def try_lock():   # 取れたら同じスレッドで放す（RLock は取ったスレッドしか放せない）
                got = handle.lock.acquire(timeout=0.01)
                if got:
                    handle.lock.release()
                probe["got"] = got

            thread = threading.Thread(target=try_lock)
            thread.start()
            thread.join(_TIMEOUT)
            state["lock_held"] = not probe.get("got")
        assert state["release"].wait(_TIMEOUT), "テストが Event を放さなかった"
        if state["error"] is not None:
            raise state["error"]
        return json.dumps({"status": "success", "spec": spec})

    assert handle_dispatch.install(app) == ["dataset_homolog_check"]
    try:
        yield app, state
    finally:
        state["release"].set()


def _call(app, name, args) -> dict:
    content = asyncio.run(app.call_tool(name, args))
    blocks = content[0] if isinstance(content, tuple) else content
    return json.loads(blocks[0].text)


# ---------- 包み（_wrap_call） ----------


def test_fast_job_returns_the_result_and_is_not_remembered(fresh, mini):
    app, state = mini
    state["release"].set()
    out = _call(app, "dataset_homolog_check", {"spec": "s"})
    assert out == {"status": "success", "spec": "s"}
    assert fresh._entries == {}


def test_slow_job_returns_job_id_then_the_result(fresh, mini):
    app, state = mini
    out = _waited(0.05, _call, app, "dataset_homolog_check", {"spec": "s"})
    assert out["status"] == "running" and out["tool"] == "dataset_homolog_check"
    job_id = out["job_id"]
    assert job_id.startswith("job_")
    assert out["next"] == f'job_status(job_id="{job_id}")'

    running = json.loads(handle_tools.job_status(job_id))
    assert running["status"] == "running" and running["job_id"] == job_id
    assert running["tool"] == "dataset_homolog_check" and running["elapsed_s"] >= 0

    state["release"].set()
    done = json.loads(_waited(_TIMEOUT, handle_tools.job_status, job_id))
    # 道具の戻り値の先頭に job_id（ハンドルが無ければ dataset_handle は付かない）。
    assert done == {"job_id": job_id, "status": "success", "spec": "s"}
    assert list(done)[0] == "job_id"
    # 番号を渡せば何度でも同じ結果。省いた問い合わせからは外れる（結果を渡した）。
    assert json.loads(handle_tools.job_status(job_id)) == done
    missing = json.loads(handle_tools.job_status())
    assert missing["error"]["code"] == "missing_state" and missing["error"]["state"] == "job"


def test_job_failure_is_an_envelope(fresh, mini):
    app, state = mini
    state["error"] = RuntimeError("secret path C:/lab/x")
    out = _waited(0.05, _call, app, "dataset_homolog_check", {})
    state["release"].set()
    done = json.loads(_waited(_TIMEOUT, handle_tools.job_status, out["job_id"]))
    assert done["error"]["code"] == "JOB_FAILED"
    assert "secret" not in json.dumps(done, ensure_ascii=False)   # 例外の文言は出さない


def test_job_holds_the_current_handle_lock_until_it_finishes(fresh, mini):
    app, state = mini
    ds = DatasetState()
    session_state.session.dataset = ds
    handle = handles.registry.peek(session_state.session.current_handle_id)
    out = _waited(0.05, _call, app, "dataset_homolog_check", {})
    assert out["status"] == "running"
    assert state["started"].wait(_TIMEOUT)
    assert not handle.lock.acquire(timeout=0.05)   # 走っている間はロックを取れない
    state["release"].set()
    assert json.loads(_waited(_TIMEOUT, handle_tools.job_status, out["job_id"]))[
        "status"] == "success"
    assert state["lock_held"] is True
    assert handle.lock.acquire(timeout=_TIMEOUT)    # 終われば放す
    handle.lock.release()


# ---------- job_status の受付番号の省き方 ----------


def test_job_status_without_jobs_is_missing_state(fresh):
    out = json.loads(handle_tools.job_status())
    assert out["error"]["code"] == "missing_state"
    assert out["error"]["state"] == "job"
    # どの道具も受付番号を返しうるが、作れる道具の候補には長くかかると分かっているものを挙げる
    assert out["error"]["required_tools"] == ["dataset_homolog_check", "pathway_project"]


def test_job_status_unknown_id_is_not_found(fresh):
    out = json.loads(handle_tools.job_status("job_000000000000"))
    assert out["error"]["code"] == "JOB_NOT_FOUND"


def test_job_status_picks_the_only_open_job(fresh, mini):
    app, state = mini
    job_id = _waited(0.05, _call, app, "dataset_homolog_check", {})["job_id"]
    out = json.loads(handle_tools.job_status())
    assert out["status"] == "running" and out["job_id"] == job_id
    state["release"].set()
    assert json.loads(_waited(_TIMEOUT, handle_tools.job_status))["status"] == "success"


def test_job_status_asks_when_several_jobs_are_open(fresh):
    gate = threading.Event()
    ids = [fresh.submit(lambda: (gate.wait(_TIMEOUT), "{}")[1], tool="pathway_project",
                        label=f"dh_{i}").job_id for i in range(2)]
    try:
        out = json.loads(handle_tools.job_status())
        body = out["needs_input"]
        assert body["argument"] == "job_id" and body["retry_tools"] == ["job_status"]
        assert [o["value"] for o in body["options"]] == ids
        assert all("pathway_project" in o["label"] for o in body["options"])
    finally:
        gate.set()


# ---------- 公開面 ----------


def test_every_tool_runs_off_the_event_loop_and_none_takes_wait_seconds():
    """どの道具もイベントループの外で回り（包まれて async）、待つ秒数の引数を持たない（r2 の 10）。"""
    assert handle_dispatch.LONG_RUNNING == frozenset({"pathway_project", "dataset_homolog_check"})
    tools = server.mcp._tool_manager._tools
    for name, tool in tools.items():
        assert tool.is_async, name
        assert "wait_seconds" not in tool.parameters["properties"], name
    assert tools["job_status"].annotations.readOnlyHint is True
    assert handle_dispatch.HANDLE_LOCK_WAIT < handle_dispatch.CALL_WAIT_SECONDS <= pending_loads.MAX_WAIT_SECONDS
    assert pending_loads.POLL_WAIT_SECONDS <= pending_loads.MAX_WAIT_SECONDS


# ---------- 受付番号を省いた job_status が他人の仕事を引かない・仕事がハンドルを名乗る（レビュー指摘 R16） ----------


def test_running_envelope_status_and_result_name_the_handle(fresh, mini):
    app, state = mini
    session_state.session.dataset = DatasetState()
    hid = session_state.session.current_handle_id
    out = _waited(0.05, _call, app, "dataset_homolog_check", {"spec": "s"})
    assert out["status"] == "running" and out["dataset_handle"] == hid
    running = json.loads(handle_tools.job_status(out["job_id"]))
    assert running["dataset_handle"] == hid and running["status"] == "running"
    state["release"].set()
    done = json.loads(_waited(_TIMEOUT, handle_tools.job_status, out["job_id"]))
    assert list(done)[:2] == ["job_id", "dataset_handle"]
    assert done["job_id"] == out["job_id"] and done["dataset_handle"] == hid
    assert done["status"] == "success" and done["spec"] == "s"


def test_job_still_inside_its_callers_wait_is_not_picked(fresh, mini):
    """受け付けた呼び出しがまだ自分の待ち（`CALL_WAIT_SECONDS`）の中で待っている仕事は、省いた job_status の候補に並ばない
    （その呼び出しが結果を直に受け取る。横取りすると持ち主が結果を失う）。"""
    app, state = mini
    box = {}
    caller = threading.Thread(
        target=lambda: box.setdefault("out", _call(app, "dataset_homolog_check", {"spec": "mine"})),
        daemon=True)
    caller.start()
    assert state["started"].wait(_TIMEOUT)
    assert len(fresh._entries) == 1               # 受付はある
    out = json.loads(handle_tools.job_status())
    assert out["error"]["code"] == "missing_state" and out["error"]["state"] == "job"
    state["release"].set()
    caller.join(_TIMEOUT)
    assert box["out"] == {"status": "success", "spec": "mine"}


def test_lone_job_on_another_handle_is_asked_not_taken(fresh, mini):
    """結果を渡していない受付が 1 本でも、直近でないハンドルの仕事なら黙って引かない（`needs_input`）。"""
    app, state = mini
    session_state.session.dataset = DatasetState()
    other = session_state.session.current_handle_id
    session_state.session.dataset = DatasetState()          # 直近は別のハンドル
    out = _waited(0.05, _call, app, "dataset_homolog_check", {"dataset_handle": other})
    job_id = out["job_id"]
    asked = json.loads(handle_tools.job_status())
    body = asked["needs_input"]
    assert [o["value"] for o in body["options"]] == [job_id]
    assert other in body["options"][0]["label"] and other in body["reason"]
    assert body["argument"] == "job_id" and body["retry_tools"] == ["job_status"]
    state["release"].set()
    done = json.loads(_waited(_TIMEOUT, handle_tools.job_status, job_id))   # 番号を渡せば引ける
    assert done["status"] == "success" and done["dataset_handle"] == other


def test_lone_job_on_the_current_handle_is_picked(fresh, mini):
    app, state = mini
    session_state.session.dataset = DatasetState()
    hid = session_state.session.current_handle_id
    job_id = _waited(0.05, _call, app, "dataset_homolog_check", {"dataset_handle": hid})["job_id"]
    state["release"].set()
    done = json.loads(_waited(_TIMEOUT, handle_tools.job_status))
    assert done["job_id"] == job_id and done["status"] == "success"


def test_unannounced_entries_are_not_listed():
    book = pending_loads.PendingJobs()
    gate = threading.Event()
    entry = book.submit(lambda: (gate.wait(_TIMEOUT), "{}")[1], tool="t", label="dh_a",
                        announced=False)
    try:
        assert book.unclaimed() == []
        book.announce(entry.job_id)
        assert [e["id"] for e in book.unclaimed()] == [entry.job_id]
        assert book.label_of(entry.job_id) == "dh_a"
    finally:
        gate.set()
    assert entry.wait(_TIMEOUT) == "{}"


def test_with_fields_prepends_without_overriding():
    assert json.loads(pending_loads.with_fields('{"a": 1, "job_id": "own"}',
                                                {"job_id": "job_x", "dataset_handle": "dh_1"})) == {
        "job_id": "own", "dataset_handle": "dh_1", "a": 1}
    assert pending_loads.with_fields('{"a": 1}', {"dataset_handle": None}) == '{"a": 1}'
    assert pending_loads.with_fields("[1]", {"job_id": "j"}) == "[1]"


# ---------- どの道具も同じ包み（r2 の 10） ----------


@pytest.fixture
def plain():
    """`LONG_RUNNING` でもハンドルも取らない道具（`release` を放すまで終わらない）と、すぐ投げる道具。"""
    app = FastMCP("plain-test")
    state = {"release": threading.Event(), "error": None}

    @app.tool(structured_output=False)
    def slow_probe(value: int = 1) -> str:
        assert state["release"].wait(_TIMEOUT), "テストが Event を放さなかった"
        if state["error"] is not None:
            raise state["error"]
        return json.dumps({"status": "success", "value": value})

    @app.tool(structured_output=False)
    def raising_probe() -> str:
        raise ValueError("boom")

    @app.tool(structured_output=False)
    async def async_probe() -> str:
        return json.dumps({"status": "success"})

    assert handle_dispatch.install(app) == ["raising_probe", "slow_probe"]   # 元から async の道具は包まない
    assert handle_dispatch.install(app) == []
    try:
        yield app, state
    finally:
        state["release"].set()


def test_an_ordinary_tool_returns_a_job_id_when_it_runs_long(fresh, plain):
    app, state = plain
    out = _waited(0.05, _call, app, "slow_probe", {"value": 7})
    assert out["status"] == "running" and out["tool"] == "slow_probe"
    assert "dataset_handle" not in out
    assert out["next"] == f'job_status(job_id="{out["job_id"]}")'
    state["release"].set()
    done = json.loads(_waited(_TIMEOUT, handle_tools.job_status, out["job_id"]))
    assert done == {"job_id": out["job_id"], "status": "success", "value": 7}


def test_an_exception_inside_the_wait_reaches_the_caller_as_before(fresh, plain):
    """待ちの中で投げた例外は、包む前と同じく呼び出し側へ（FastMCP の ToolError）。受付は残らない。"""
    from mcp.server.fastmcp.exceptions import ToolError

    app, _ = plain
    with pytest.raises(ToolError, match="boom"):
        asyncio.run(app.call_tool("raising_probe", {}))
    assert fresh._entries == {}


@pytest.mark.parametrize("error, code", [
    (DomainError("DATASET_BAD_REQUEST", "引数がおかしい", {"field": "value"}), "DATASET_BAD_REQUEST"),
    (RuntimeError("secret path C:/lab/x"), "JOB_FAILED")])
def test_an_exception_after_the_wait_is_an_envelope_in_job_status(fresh, plain, error, code):
    app, state = plain
    state["error"] = error
    out = _waited(0.05, _call, app, "slow_probe", {})
    state["release"].set()
    done = json.loads(_waited(_TIMEOUT, handle_tools.job_status, out["job_id"]))
    assert done["error"]["code"] == code
    assert "secret" not in json.dumps(done, ensure_ascii=False)


@pytest.mark.parametrize("tool, args", [
    ("dataset_load_status", {"load_id": "ld_nope"}),
    ("job_status", {"job_id": "job_nope"}),
])
def test_a_passed_wait_seconds_is_dropped_with_a_note_over_mcp(tool, args):
    """古い手順書が渡す `wait_seconds` は、引数の検査の誤りにせず外して `notes` に書く。"""
    out = _call(server.mcp, tool, {**args, "wait_seconds": 30})
    assert out["error"]["code"] in {"DATASET_LOAD_NOT_FOUND", "JOB_NOT_FOUND"}
    assert any("wait_seconds" in note and "r2 の 10" in note for note in out["notes"])



def test_a_job_that_finishes_right_after_the_wait_returns_its_result(fresh, mini, monkeypatch):
    """PM レビューの 11: 待ちが切れた直後に仕事が終わると、wait は None を返すが done は立っている。そのときも
    置かれた結果を返す（None を返さない・受付番号も返さない）。"""
    app, state = mini
    state["release"].set()
    original = pending_loads.PendingLoad.wait

    def late(self, seconds):
        original(self, _TIMEOUT)      # 仕事が終わるまで待ち……
        return None                    # ……待ちはその直前に切れたことにする

    monkeypatch.setattr(pending_loads.PendingLoad, "wait", late)
    out = _call(app, "dataset_homolog_check", {"spec": "s"})
    assert out == {"status": "success", "spec": "s"}
    assert fresh._entries == {}
