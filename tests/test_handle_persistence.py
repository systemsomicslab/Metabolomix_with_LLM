"""ハンドルを読み込みの指定としてディスクに残し、追い出し・再起動の後に読み直す（r2 の 8）。

fixture はテスト自身が tmp に作る（解析フォルダ）。設定ファイルの場所は conftest がテストごとの tmp に向けて
いるので、記録（`<設定のフォルダ>/data/handles/`）もテストごとに別の場所に書く。
"""
from __future__ import annotations

import asyncio
import json

import pytest

import server
from metabolomix.core import handles, session_state
from metabolomix.tools import _handle_store, handle_tools, objective, reports, sample_tools, stats_tools
from tests.config_fixtures import use_config
from tests.msdial_folder_fixtures import write_msdial_folder


def _folder(path, *, bump: float = 0.0):
    samples = [{"file_id": i, "name": f"s{i}", "class_id": "A" if i < 4 else "B"} for i in range(8)]
    spots = [{"name": f"PC 3{i}:1", "mz": 700.0 + i * 10,
              "heights": [100.0 + i * 5 + j * 3 + bump + (40.0 if j >= 4 and i % 2 == 0 else 0.0)
                          for j in range(8)]}
             for i in range(6)]
    write_msdial_folder(path, spots=spots, samples=samples)
    return path


def _load(path) -> str:
    out = json.loads(handle_tools.load_dataset(directory=str(path), library="none"))
    assert out["status"] == "success", out
    return out["dataset_handle"]


def _analyse(hid: str) -> dict:
    """除外・前処理・比較・PCA を回し、(行列, 結果, 除外, 直近の比較) を返す。"""
    sample_tools.dataset_exclude(samples=["s0"], mode="add", reason="外れ値", dataset_handle=hid)
    pre = json.loads(stats_tools.dataset_preprocess(dataset_handle=hid))
    cmp = json.loads(stats_tools.dataset_compare(reference_group="A", test_group="B", dataset_handle=hid))
    pca = json.loads(stats_tools.dataset_pca(dataset_handle=hid))
    assert pre["status"] == cmp["status"] == pca["status"] == "success"
    handle = handles.registry.get(hid)
    with handle.lock:
        handles.persist(handle)
    return _state(handle.dataset)


def _state(ds) -> dict:
    return {"matrices": sorted(ds.stat_matrices), "results": sorted(ds.results),
            "excluded": dict(ds.excluded_samples),
            "last_differential": (ds.last_differential or {}).get("result_id"),
            "rows": [(r["feature_id"], round(r["log2fc"], 9))
                     for r in ds.last_differential["engine"]["rows"] if r.get("log2fc") is not None]}


def _restart():
    """サーバの起動し直し（登録簿と対話のセッションを捨てる。ディスクの記録は残る）。"""
    handles.registry = handles.HandleRegistry()
    session_state.session = session_state.AnalysisSession()


@pytest.fixture(autouse=True)
def fresh_session():
    session_state.session = session_state.AnalysisSession()
    yield
    session_state.session = session_state.AnalysisSession()


def test_load_writes_the_record_without_paths_of_libraries(tmp_path):
    hid = _load(_folder(tmp_path / "a"))
    record = json.loads((_handle_store.handles_dir() / f"{hid}.json").read_text(encoding="utf-8"))
    assert record["schema"] == _handle_store.SCHEMA and record["handle_id"] == hid
    assert record["source"]["kind"] == "directory" and record["source"]["library"] == "none"
    assert record["counts"] == {"n_features": 6, "n_samples": 8, "assay_kind": "unknown"}


def test_evicted_handle_reloads_the_same_matrices_and_results(tmp_path):
    hid = _load(_folder(tmp_path / "a"))
    before = _analyse(hid)
    handle = handles.registry.get(hid)
    with handle.lock:
        handle.evict()
    assert handle.loaded_dataset is None
    assert _state(handle.dataset) == before          # 同じ ID・同じ数字に戻る


def test_restart_continues_with_the_same_id(tmp_path):
    hid = _load(_folder(tmp_path / "a"))
    before = _analyse(hid)
    _restart()
    listed = json.loads(handle_tools.dataset_list())
    assert listed["n_open"] == 0 and f"{hid}\tFalse\ton_disk" in listed["handles"]
    # ID を渡せば記録から読み直す（`load_dataset` を呼び直さない）
    status = json.loads(_call("dataset_status", dataset_handle=hid))
    assert "error" not in status, status
    assert _state(handles.registry.get(hid).dataset) == before
    # 読み直した後の書き出しも同じ結果を使う
    out = json.loads(stats_tools.dataset_compare(reference_group="A", test_group="B", dataset_handle=hid))
    assert out["result_id"] == before["last_differential"]


def test_changed_input_is_not_silently_reloaded(tmp_path):
    folder = _folder(tmp_path / "a")
    hid = _load(folder)
    _analyse(hid)
    _restart()
    _folder(folder, bump=7.0)                         # 記録の後に入力が変わった
    out = json.loads(_call("dataset_status", dataset_handle=hid))
    assert out["error"]["code"] == "DATASET_HANDLE_STALE"
    assert out["error"]["details"]["dataset_handle"] == hid


def test_close_removes_the_record(tmp_path):
    hid = _load(_folder(tmp_path / "a"))
    _restart()
    closed = json.loads(_call("dataset_close", dataset_handle=hid))   # 記録だけのハンドルも閉じられる
    assert closed["status"] == "success"
    assert not (_handle_store.handles_dir() / f"{hid}.json").exists()
    _restart()
    again = json.loads(_call("dataset_status", dataset_handle=hid))
    assert again["error"]["code"] == "DATASET_HANDLE_NOT_FOUND"


def test_limit_evicts_instead_of_refusing_and_list_shows_it(tmp_path, monkeypatch):
    use_config(monkeypatch, tmp_path, {"server.max_dataset_handles": 1})
    first = _load(_folder(tmp_path / "a"))
    second = _load(_folder(tmp_path / "b"))
    rows = json.loads(handle_tools.dataset_list())["handles"]
    assert f"{first}\tFalse\tevicted" in rows and f"{second}\tTrue\tloaded" in rows


# ---------- 暗黙の直近（開いているハンドルが 1 つのときだけ） ----------

def _call(name: str, **arguments) -> str:
    result = asyncio.run(server.mcp.call_tool(name, arguments))
    return "".join(block.text for block in result)


def test_implicit_call_uses_the_only_open_handle(tmp_path):
    _load(_folder(tmp_path / "a"))
    out = json.loads(_call("dataset_status"))
    assert "error" not in out and "needs_input" not in out


def test_implicit_call_asks_which_dataset_when_two_are_open(tmp_path):
    first = _load(_folder(tmp_path / "pos"))
    second = _load(_folder(tmp_path / "neg"))
    out = json.loads(_call("write_report", analysis_id="r-1", dataset="DS", body="本文"))
    asked = out["needs_input"]
    assert asked["argument"] == "dataset_handle" and asked["retry_tools"] == ["write_report"]
    assert {o["value"] for o in asked["options"]} == {first, second}
    assert any("（直近に読み込んだもの）" in o["label"] for o in asked["options"] if o["value"] == second)
    # 何も書いていない
    assert not (tmp_path / "neg" / "reports").exists() and not (tmp_path / "pos" / "reports").exists()


# ---------- 見出しにハンドル・入力・極性 ----------

def test_report_and_objective_headers_name_the_handle(tmp_path):
    from metabolomix.tools import notes

    hid = _load(_folder(tmp_path / "a"))
    text = reports.write_report("r-1", "DS", "本文", dataset_handle=hid)
    assert f"a・positive・{hid}" in text
    meta, _ = notes.parse_frontmatter((tmp_path / "a" / "reports" / "r-1.md").read_text(encoding="utf-8"))
    assert meta["handle"] == {"dataset_handle": hid, "input": "a", "polarity": "positive"}
    objective.record_objective(analysis_id="o-1", dataset_handle=hid)
    meta, _ = notes.parse_frontmatter((tmp_path / "a" / "reports" / "o-1.objective.md").read_text(encoding="utf-8"))
    assert meta["handle"]["dataset_handle"] == hid


def test_figure_caption_names_the_handle(tmp_path):
    from metabolomix.tools import _holder

    hid = _load(_folder(tmp_path / "a"))
    caption = _holder.identity_caption(handles.registry.get(hid))
    assert caption == f"a (positive) · {hid}"



def test_closing_a_loaded_handle_does_not_write_its_record_back(tmp_path):
    """PM レビューの 17: 読み込んだ（追い出していない）ハンドルを dataset_close で閉じても、呼び出しの後片付けの
    persist が記録を書き戻さない（再起動の後に開き直らない）。"""
    hid = _load(_folder(tmp_path / "a"))
    closed = json.loads(_call("dataset_close", dataset_handle=hid))
    assert closed["status"] == "success"
    assert not (_handle_store.handles_dir() / f"{hid}.json").exists()
    _restart()
    again = json.loads(_call("dataset_status", dataset_handle=hid))
    assert again["error"]["code"] == "DATASET_HANDLE_NOT_FOUND"


def test_a_call_that_reloads_an_evicted_handle_returns_the_load_notes(tmp_path, monkeypatch):
    """PM レビューの 17: 追い出したハンドルをこの呼び出しで読み直したら、その読み込みの注記を `reload_notes` で返す。"""
    hid = _load(_folder(tmp_path / "a"))
    handle = handles.registry.get(hid)
    with handle.lock:
        handle.evict()
    original = handles.persistence.restore

    def restore(h):
        original(h)
        h.loaded_dataset.load_notes.append("読み直しで分かったこと")

    monkeypatch.setattr(handles.persistence, "restore", restore)
    out = json.loads(_call("dataset_status", dataset_handle=hid))
    notes = handle.loaded_dataset.load_notes
    assert out["reload_notes"]["dataset_handle"] == hid and "読み直しで分かったこと" in notes
    assert out["reload_notes"]["n"] == len(notes) and out["reload_notes"]["first"] == notes[:3]
    # 読み直さない呼び出しには付かない
    again = json.loads(_call("dataset_status", dataset_handle=hid))
    assert "reload_notes" not in again
