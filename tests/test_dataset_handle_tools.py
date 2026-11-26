"""既存のツールの `dataset_handle`（spec 2026-10-22 §4 の 1）。

- 閉じた・無いハンドルは封筒で答え、対話のセッションへ落ちない。
- ハンドルの上での操作は対話のセッション（と別のハンドル）を変えない。
- ハンドルを渡さない呼び出しの戻り値は変更前と同じ（変更前のコードで採った値と比べる）。
"""
from __future__ import annotations

import asyncio
import json
import threading
import time
from pathlib import Path

import pytest

import server
from metabolomix.core import handles, session_state
from metabolomix.dataset import opening
from metabolomix.library import tools as library_tools
from metabolomix.mztab import identity as mztab_identity
from metabolomix.tools import dataset_analysis_tools as T
from metabolomix.tools import handle_tools, mztab_tools, stats_tools
from metabolomix.tools import reanalysis_tools as R
from tests.reanalysis_fixtures import NEG_FEATURES, write_mztab
from tests.config_fixtures import use_config
from tests.engine_chain import FLAT, engine_compare, engine_preprocess

GOLDEN = Path(__file__).parent / "fixtures" / "handle_golden_no_handle.json"
UNKNOWN = "dh_000000000000"


@pytest.fixture(autouse=True)
def fresh_state():
    session_state.session = session_state.AnalysisSession()
    handles.registry = handles.HandleRegistry()
    yield
    for handle in handles.registry.list():
        handles.registry.close(handle.handle_id)
    handles.registry = handles.HandleRegistry()
    session_state.session = session_state.AnalysisSession()


@pytest.fixture
def pos_mztab(tmp_path):
    return write_mztab(tmp_path / "AlignResult-1.mzTab")


def _open(path) -> str:
    # 旧 `dataset_handle_open` は直近を動かさなかった。この検査は「ハンドルを渡す呼び出しは対話の状態に
    # 触れない」ことを縛るので、開いたあとで直近を元に戻す（`load_dataset` はいつも直近にする）。
    previous = session_state.session.current_handle_id
    out = json.loads(handle_tools.load_dataset(mztab_path=str(path), library="none"))
    session_state.session.current_handle_id = previous
    return out["dataset_handle"]


def _tools(tmp_path):
    """ハンドルを受けるツール（既存のものと dataset_alignment_qc）と最小の引数。"""
    return [
        (mztab_tools.dataset_status, {}),
        (stats_tools.dataset_preprocess, {}),
        (stats_tools.dataset_pca, {}),
        (stats_tools.dataset_compare, {"reference_group": "HC", "test_group": "RA"}),
        (T.dataset_export_differential, {"output_path": str(tmp_path / "x.tsv")}),
        (T.dataset_export_evidence_bundle, {"output_dir": str(tmp_path / "b"), "result_id": "r"}),
        (T.dataset_set_sample_metadata, {"manifest_path": str(tmp_path / "m.tsv")}),
        (T.dataset_feature_search, {"feature_ids": ["1"]}),
        (library_tools.library_load, {}),
        (library_tools.library_match_feature, {"precursor_mz": 104.107}),
        (library_tools.library_plot_mirror, {}),
        (R.dataset_alignment_qc, {}),
    ]


def test_every_listed_tool_accepts_dataset_handle(tmp_path):
    import inspect
    for tool, _ in _tools(tmp_path):
        assert "dataset_handle" in inspect.signature(tool).parameters, tool.__name__
        assert inspect.signature(tool).parameters["dataset_handle"].default is None


def _fake_pipeline_run(tmp_path, *names: str) -> Path:
    """`input/` に `.arf2`・`.dcl` を置いた pipeline の run の殻（中身は読まれない）。

    run の記録は `store.load_run` が受ける最小のもの（ライブラリの記録を run から引くため）。
    """
    run = tmp_path / "pipeline_x"
    (run / "input").mkdir(parents=True)
    (run / "pipeline-run.json").write_text('{"schema": "pipeline-run.v1", "upstream": {"console_job_path": "job/analysis-job.json"}}', encoding="utf-8")
    for name in names:
        (run / "input" / name).write_bytes(b"")
    return run


def test_handle_open_finds_pipeline_arf2(tmp_path, monkeypatch, pos_mztab):
    """pipeline の run では mzTab は console/ の下、`.arf2`・`.dcl` は input/ にある。"""
    from metabolomix.mztab.loading import load_dataset_state

    run = _fake_pipeline_run(tmp_path, "AlignResult-1.arf2", "AlignResult-1.dcl")
    monkeypatch.setattr(opening, "_load",
                        lambda *_args: load_dataset_state(mztab_path=pos_mztab))

    out = json.loads(handle_tools.load_dataset(pipeline_path=str(run), library="none",
                                                      source="mztab"))

    assert out["status"] == "success", out
    assert out["arf2"] == "AlignResult-1.arf2"
    assert out["dcl"] == "AlignResult-1.dcl"


def test_handle_open_picks_newest_arf2_name_in_pipeline_input(tmp_path, monkeypatch, pos_mztab):
    from metabolomix.mztab.loading import load_dataset_state

    run = _fake_pipeline_run(tmp_path, "AlignResult-1.arf2", "AlignResult-2.arf2",
                             "AlignResult-2.dcl")
    monkeypatch.setattr(opening, "_load",
                        lambda *_args: load_dataset_state(mztab_path=pos_mztab))

    out = json.loads(handle_tools.load_dataset(pipeline_path=str(run), library="none",
                                                      source="mztab"))

    assert out["arf2"] == "AlignResult-2.arf2"
    assert out["dcl"] == "AlignResult-2.dcl"


def test_handle_open_without_pipeline_arf2_stays_null(tmp_path, monkeypatch, pos_mztab):
    from metabolomix.mztab.loading import load_dataset_state

    run = _fake_pipeline_run(tmp_path)
    monkeypatch.setattr(opening, "_load",
                        lambda *_args: load_dataset_state(mztab_path=pos_mztab))

    out = json.loads(handle_tools.load_dataset(pipeline_path=str(run), library="none",
                                                      source="mztab"))

    assert out["arf2"] is None and out["dcl"] is None


def test_unknown_handle_is_an_error_not_the_global_session(tmp_path, pos_mztab):
    handle_tools.load_dataset(mztab_path=str(pos_mztab))       # 対話のセッションにはデータがある
    for tool, kwargs in _tools(tmp_path):
        out = json.loads(tool(**kwargs, dataset_handle=UNKNOWN))
        assert out["error"]["code"] == "DATASET_HANDLE_NOT_FOUND", tool.__name__
        assert out["error"]["details"]["dataset_handle"] == UNKNOWN


def _declare_groups(ds):
    """試料名（HC1 …）はトークンに割れないので、群を MS-DIAL の試料の宣言として与える（QC は比較に入らない）。"""
    ds.msdial_samples = [{"name": name, "group": name[:2] if name[:2] in ("HC", "RA") else None,
                          "role": "qc" if name.startswith("QC") else "sample"}
                         for name in ds.sample_names]
    return ds


def test_preprocess_on_handle_leaves_global_and_other_handle_untouched(pos_mztab):
    handle_tools.load_dataset(mztab_path=str(pos_mztab))
    a, b = _open(pos_mztab), _open(pos_mztab)
    other = set(handles.registry.get(b).dataset.stat_matrices)
    interactive = set(session_state.session.dataset.stat_matrices)
    out = engine_preprocess(normalize="pqn", dataset_handle=a)
    assert out["matrix_id"] in handles.registry.get(a).dataset.stat_matrices
    assert set(handles.registry.get(b).dataset.stat_matrices) == other
    assert set(session_state.session.dataset.stat_matrices) == interactive
    assert out["matrix_id"] not in other | interactive


def test_differential_and_search_on_handle(pos_mztab):
    a = _open(pos_mztab)
    _declare_groups(handles.registry.get(a).dataset)
    diff = engine_compare("HC", "RA", dataset_handle=a)
    search = json.loads(T.dataset_feature_search(feature_ids=["1"], dataset_handle=a))
    assert search["stats_source"]["result_ids"] == [diff["result_id"]]
    status = json.loads(mztab_tools.dataset_status(dataset_handle=a))
    assert status["n_features"] == 3
    assert session_state.session.dataset is None


def test_library_tools_on_handle_without_library_are_missing_state(pos_mztab):
    a = _open(pos_mztab)
    out = json.loads(library_tools.library_match_feature(precursor_mz=104.107, dataset_handle=a))
    assert out["error"]["code"] == "missing_state"


def test_library_load_into_handle_keeps_global_empty(monkeypatch, tmp_path, pos_mztab):
    msp = tmp_path / "lab" / "pos.msp"
    msp.parent.mkdir()
    msp.write_text("NAME: Choline\nPRECURSORMZ: 104.107\nIONMODE: Positive\nNum Peaks: 2\n"
                   "60.0808 100\n104.107 50\n", encoding="ascii")
    use_config(monkeypatch, tmp_path, {"paths.library_cache": tmp_path / "cache"})
    a = _open(pos_mztab)
    out = json.loads(library_tools.library_load(file_path=str(msp), dataset_handle=a))
    assert out["status"] == "success"
    assert str(msp.parent) not in json.dumps(out)
    assert handles.registry.get(a).library.store is not None
    assert session_state.session.library.store is None


def _scrub(value, tmp: str):
    """乱数・時刻の ID・一時ディレクトリ・パスを含む指紋を伏せる（それ以外は 1 文字も変えずに比べる）。"""
    import re
    text = json.dumps(value, ensure_ascii=False, sort_keys=True)
    text = re.sub(r"res_[0-9a-f]{32}", "res_X", text)
    # データセットの指紋は読んだファイルのパスを含む（置き場所で変わる）。行列・比較の ID はその指紋から作る
    text = re.sub(r'"dataset_hash": "[0-9a-f]{64}"', '"dataset_hash": "X"', text)
    text = re.sub(r"mx_[0-9a-f]{16}", "mx_X", text)
    text = re.sub(r"cmp_[0-9a-f]{12}", "cmp_X", text)
    # 統計の記録の ID は時刻を含む
    text = re.sub(r"s_\d{8}T\d{6}Z_[0-9a-f]{8}", "s_X", text)
    for form in (tmp, tmp.replace("\\", "/"), json.dumps(tmp)[1:-1]):
        text = text.replace(form, "<TMP>")
    return json.loads(text)


def golden_outputs(directory: Path) -> dict:
    """ハンドルを渡さない呼び出しの戻り値（変更前のコードでも同じ関数で採る）。

    前処理と比較は統計エンジンのツール（D 段で v1 の鎖を消したときに golden の該当部分を採り直した）。
    """
    path = write_mztab(directory / "AlignResult-1.mzTab")
    session_state.session = session_state.AnalysisSession()
    handle_tools.load_dataset(mztab_path=str(path))

    def load(text, drop=()):
        data = json.loads(text)
        for key in drop:
            data.pop(key, None)
        return data

    out = {
        "status": load(mztab_tools.dataset_status(), ["server_version", "server_build", "update_available"]),
        "search_window": load(T.dataset_feature_search(min_mz=100, max_mz=600)),
    }
    _declare_groups(session_state.session.dataset)
    out["preprocess"] = load(stats_tools.dataset_preprocess(**{**FLAT, "normalize": "pqn"}), ["record"])
    out["differential"] = load(stats_tools.dataset_compare(
        reference_group="HC", test_group="RA", matrix_id=out["preprocess"]["matrix_id"]), ["record"])
    out["search_targets"] = load(T.dataset_feature_search(targets=[{
        "target_id": "t1", "inchikey": "OEYIOHPDSNJKLS-UHFFFAOYSA-N",
        "expected_mz": 104.107, "adduct": "[M]+", "rt_min": 1.2}]))
    return _scrub(out, str(directory))


@pytest.mark.parametrize("rdkit", [True, False])
def test_without_handle_output_is_unchanged(tmp_path, monkeypatch, rdkit):
    """ハンドルを渡さない呼び出しの戻り値は、変更前のコードで採った値と同じ。

    golden は RDKit が読める機械で採った。fixture に SMILES / InChI が無いので RDKit の有無は
    `inchikey_coverage.rdkit_available` の旗にしか出ない——旗を固定し、どちらでも比べる
    （Windows のアプリケーション制御が RDKit の DLL を拒否する機械でも落ちないように）。
    """
    monkeypatch.setattr(mztab_identity, "rdkit_available", lambda: rdkit)
    golden = json.loads(GOLDEN.read_text(encoding="utf-8"))
    golden["status"]["inchikey_coverage"]["rdkit_available"] = rdkit
    assert golden_outputs(tmp_path) == golden


# ---------- スレッドとロック（mcp.call_tool 経由） ----------

def test_same_handle_calls_are_serialized(pos_mztab):
    handle_id = _open(pos_mztab)
    handle = handles.registry.get(handle_id)
    real_lock = handle.lock
    spans = []

    class SpyLock:
        def __enter__(self):
            real_lock.acquire()
            start = time.perf_counter()
            time.sleep(0.2)
            spans.append(start)
            return self

        def acquire(self, blocking=True, timeout=-1):  # handle_dispatch は acquire(timeout=…) で取る
            self.__enter__()
            return True

        def release(self):
            self.__exit__(None, None, None)

        def __exit__(self, *exc):
            spans.append(time.perf_counter())
            real_lock.release()

    handle.lock = SpyLock()

    async def main():
        await asyncio.gather(
            server.mcp.call_tool("dataset_status", {"dataset_handle": handle_id}),
            server.mcp.call_tool("dataset_status", {"dataset_handle": handle_id}))

    asyncio.run(main())
    start1, end1, start2, end2 = spans[0], spans[1], spans[2], spans[3]
    assert end1 <= start2


def test_call_without_handle_runs_off_the_event_loop_thread(monkeypatch):
    """ハンドルが無くても、道具はイベントループのスレッドで呼ばない（どの道具も受付のスレッド。r2 の 10）。"""
    seen = []
    original = mztab_tools.missing_state

    def spy(*args, **kwargs):
        seen.append(threading.current_thread())
        return original(*args, **kwargs)

    monkeypatch.setattr(mztab_tools, "missing_state", spy)

    async def main():
        seen.append(threading.current_thread())
        await server.mcp.call_tool("dataset_status", {})

    asyncio.run(main())
    assert len(seen) == 2 and seen[0] is not seen[1]
    assert seen[1].name.startswith("job-")
