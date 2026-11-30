"""統計の記録のタグ（`load_dataset(record_tag=...)`、reanalysis-study の研究横断の回し直し。設計 2026-11-30 の 5.3）。

タグを付けたハンドルの統計の記録は、記録の ID とファイル名の末尾に `_<タグ>` が付く。タグは読み込みの指定に残り
（追い出し・再起動の後も）、そのハンドルは統計の記録のほか（報告・目的・図・パスウェイ・定量）を書かない。
fixture はテスト自身が tmp に作る（解析フォルダ）。
"""
from __future__ import annotations

import json
import re

import pytest

from metabolomix.analysis import stats_records
from metabolomix.core import handles, session_state
from metabolomix.core.atomic_io import DomainError
from metabolomix.quant import tools as quant_tools
from metabolomix.tools import handle_tools, objective, reports, stats_tools
from tests.msdial_folder_fixtures import write_msdial_folder

TAG = "xs-gut"
TAGGED_ID = re.compile(r"s_\d{8}T\d{6}Z_[0-9a-f]{8}_xs-gut")


def _folder(path):
    samples = [{"file_id": i, "name": f"s{i}", "class_id": "A" if i < 4 else "B"} for i in range(8)]
    spots = [{"name": f"PC 3{i}:1", "mz": 700.0 + i * 10,
              "heights": [100.0 + i * 5 + j * 3 + (40.0 if j >= 4 and i % 2 == 0 else 0.0) for j in range(8)]}
             for i in range(6)]
    write_msdial_folder(path, spots=spots, samples=samples)
    return path


def _load(path, **kw) -> dict:
    out = json.loads(handle_tools.load_dataset(directory=str(path), library="none", **kw))
    assert out["status"] == "success", out
    return out


def _stats_files(folder) -> list[str]:
    directory = folder / "reports" / "stats"
    return sorted(p.name for p in directory.iterdir()) if directory.is_dir() else []


def _restart():
    handles.registry = handles.HandleRegistry()
    session_state.session = session_state.AnalysisSession()


@pytest.fixture(autouse=True)
def fresh_session():
    session_state.session = session_state.AnalysisSession()
    yield
    session_state.session = session_state.AnalysisSession()


# --- stats_records ------------------------------------------------------------------------

def _write(reports_dir, **kw):
    table = stats_records.tsv_table("rows", ["feature_id"], [{"feature_id": "1"}], meta={"n": 1})
    full = stats_records.json_table("result", b"{}")
    return stats_records.write_stats_record(reports_dir, "compare", inputs={}, parent_ids=[], settings={},
                                            summary={}, tables=[table, full], **kw)


def test_tagged_record_puts_the_tag_in_the_id_files_and_table_meta(tmp_path):
    written = _write(tmp_path, tag=TAG)
    rid = written["record_id"]
    assert TAGGED_ID.fullmatch(rid) and written["tag"] == TAG
    assert stats_records.record_id_tag(rid) == TAG
    names = sorted(p.name for p in (tmp_path / "stats").iterdir())
    assert names == [f"{rid}.json", f"{rid}.result.json", f"{rid}.rows.tsv"]
    record = json.loads((tmp_path / "stats" / f"{rid}.json").read_text(encoding="utf-8"))
    assert record["record_id"] == rid and record["tag"] == TAG
    assert record["tables"]["rows"]["file"] == f"{rid}.rows.tsv"
    meta = (tmp_path / "stats" / f"{rid}.rows.tsv").read_text(encoding="utf-8").splitlines()[1]
    assert meta == f"# record_id: {rid}"


def test_untagged_record_is_unchanged(tmp_path):
    written = _write(tmp_path)
    assert re.fullmatch(r"s_\d{8}T\d{6}Z_[0-9a-f]{8}", written["record_id"])
    assert "tag" not in written and stats_records.record_id_tag(written["record_id"]) is None


def test_find_and_list_records_with_tags_do_not_take_table_json_for_records(tmp_path):
    plain = _write(tmp_path)["record_id"]
    tagged = _write(tmp_path, tag=TAG)["record_id"]
    assert stats_records.find_record([tmp_path], tagged) == tmp_path / "stats" / f"{tagged}.json"
    assert stats_records.find_record([tmp_path], plain) == tmp_path / "stats" / f"{plain}.json"
    assert stats_records.find_record([tmp_path], f"{plain}.result") is None
    listed, total = stats_records.list_records([tmp_path], 10)
    assert total == 2 and sorted(r["record_id"] for r in listed) == sorted([plain, tagged])


@pytest.mark.parametrize("bad", ["", "XS", "1xs", "xs_gut", "xs.gut", "x" * 33, 3])
def test_bad_tags_are_refused(tmp_path, bad):
    with pytest.raises(DomainError) as exc:
        _write(tmp_path, tag=bad)
    assert exc.value.code == "RECORD_TAG_INVALID"
    assert not (tmp_path / "stats").exists()


# --- ハンドル ------------------------------------------------------------------------------

def test_tagged_handle_writes_tagged_stats_records(tmp_path):
    folder = _folder(tmp_path / "a")
    out = _load(folder, record_tag=TAG)
    hid = out["dataset_handle"]
    assert out["record_tag"] == TAG and handles.registry.get(hid).record_tag == TAG
    pre = json.loads(stats_tools.dataset_preprocess(dataset_handle=hid))
    cmp = json.loads(stats_tools.dataset_compare(reference_group="A", test_group="B", dataset_handle=hid))
    # ハンドルを省いた呼び出し（直近のハンドルを読む対話のセッション）もタグを付ける
    pca = json.loads(stats_tools.dataset_pca())
    ids = [pre["record"]["record_id"], cmp["record"]["record_id"], pca["record"]["record_id"]]
    assert all(TAGGED_ID.fullmatch(i) for i in ids), ids
    files = _stats_files(folder)
    assert files and all("_xs-gut." in name for name in files), files
    # 親の ID もタグ付き（比較の親は前処理の記録）
    record = json.loads((folder / "reports" / "stats" / f"{ids[1]}.json").read_text(encoding="utf-8"))
    assert record["parent_ids"] == [ids[0]]
    back = json.loads(reports.read_report(analysis_id=ids[1], dataset_handle=hid))
    assert back.get("record_id", back.get("record", {}).get("record_id")) == ids[1], back


def test_untagged_handle_on_the_same_folder_writes_untagged_records(tmp_path):
    folder = _folder(tmp_path / "a")
    hid = _load(folder)["dataset_handle"]
    assert handles.registry.get(hid).record_tag is None
    pre = json.loads(stats_tools.dataset_preprocess(dataset_handle=hid))
    assert re.fullmatch(r"s_\d{8}T\d{6}Z_[0-9a-f]{8}", pre["record"]["record_id"])


def test_bad_tag_is_refused_before_loading(tmp_path):
    folder = _folder(tmp_path / "a")
    out = json.loads(handle_tools.load_dataset(directory=str(folder), library="none", record_tag="XS GUT"))
    assert out["error"]["code"] == "DATASET_BAD_REQUEST" and out["error"]["details"]["field"] == "record_tag"
    assert handles.registry.list() == []


def test_tagged_handle_refuses_untagged_records(tmp_path):
    folder = _folder(tmp_path / "a")
    hid = _load(folder, record_tag=TAG)["dataset_handle"]
    rep = json.loads(reports.write_report(analysis_id="x", dataset="d", body="b", dataset_handle=hid))
    assert rep["error"]["code"] == "RECORD_TAG_UNSUPPORTED", rep
    obj = json.loads(objective.record_objective(analysis_id="x", assay_kind="lipid", dataset_handle=hid))
    assert obj["error"]["code"] == "RECORD_TAG_UNSUPPORTED", obj
    quant = json.loads(quant_tools.dataset_quant_apply(skip=True, polarity="positive", dataset_handle=hid))
    assert quant["error"]["code"] == "RECORD_TAG_UNSUPPORTED", quant
    assert not (folder / "reports").exists() or not any(
        p.is_file() for p in (folder / "reports").rglob("*") if "stats" not in p.parts)


def test_tag_survives_eviction_and_restart(tmp_path):
    folder = _folder(tmp_path / "a")
    hid = _load(folder, record_tag=TAG)["dataset_handle"]
    json.loads(stats_tools.dataset_preprocess(dataset_handle=hid))
    handle = handles.registry.get(hid)
    with handle.lock:
        handles.persist(handle)
    _restart()
    again = handles.registry.get(hid)
    assert again.evicted and again.record_tag == TAG
    cmp = json.loads(stats_tools.dataset_compare(reference_group="A", test_group="B", dataset_handle=hid))
    assert cmp["status"] == "success" and TAGGED_ID.fullmatch(cmp["record"]["record_id"])
