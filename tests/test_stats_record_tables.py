"""統計の呼び出しごとに、全行の表を記録の隣に書き、`read_report` で読み戻す（r2 の 7）。

r2 の再解析では、比較の記録が要約だけで行を持たず（行はメモリの `ds.results` にしか無い）、確かめのたびに mzTab-M と `.arf`
から計算し直した。`output_path` のファイルはチャットから読めない。記録は表を指し、表は記録より先に書く（指す先の無い
記録を残さない）。
"""
from __future__ import annotations

import json

import pytest

from metabolomix.analysis import stats_records
from metabolomix.core.atomic_io import DomainError
from metabolomix.tools.reports import read_report
from metabolomix.tools.stats_tools import dataset_pca, dataset_preprocess
from tests.stats_record_helpers import table_path, table_rows
from tests.test_stats_results import _ds
from tests.test_stats_tools_compare import FLAT_OFF, _cmp, _install


def test_tables_are_written_before_the_record_and_listed(tmp_path):
    table = stats_records.tsv_table("rows", ("feature_id", "q", "ok", "ids"),
                                    [{"feature_id": "f1", "q": 0.5, "ok": True, "ids": ["a", "b"]},
                                     {"feature_id": "f2", "q": float("inf"), "ok": None}],
                                    meta={"normalization": {"method": "pqn"}, "skip": None})
    full = stats_records.json_table("result", b'{"a":1}\n')
    rec = stats_records.write_stats_record(tmp_path, "compare", inputs={}, parent_ids=[], settings={},
                                           summary={}, tables=[table, full])
    rid = rec["record_id"]
    assert rec["tables"]["rows"]["file"] == f"{rid}.rows.tsv" and rec["tables"]["rows"]["n_rows"] == 2
    assert rec["tables"]["result"] == {**rec["tables"]["result"], "format": "json", "n_rows": None}
    text = (tmp_path / "stats" / f"{rid}.rows.tsv").read_text(encoding="utf-8").splitlines()
    assert text[:4] == ["# schema: lipidmix.stats-table.v1", f"# record_id: {rid}", "# step: compare",
                        '# normalization: {"method":"pqn"}']
    assert text[4:] == ["feature_id\tq\tok\tids", "f1\t0.5\ttrue\ta,b", "f2\tinf\t\t"]
    assert stats_records.written_info(rec)["tables"] == {"rows": 2, "result": None}
    listed, total = stats_records.list_records([tmp_path], 5)
    assert total == 1 and listed[0]["record_id"] == rid and listed[0]["tables"] == {"rows": 2, "result": None}
    assert stats_records.find_record([tmp_path], rid) == tmp_path / "stats" / f"{rid}.json"
    assert stats_records.find_record([tmp_path], "../x") is None


def test_a_failed_table_leaves_no_record(tmp_path, monkeypatch):
    def boom(path, data):
        raise OSError("disk full")
    monkeypatch.setattr(stats_records, "write_new_bytes", boom)
    with pytest.raises(OSError):
        stats_records.write_stats_record(tmp_path, "compare", inputs={}, parent_ids=[], settings={}, summary={},
                                         tables=[stats_records.tsv_table("rows", ("a",), [{"a": 1}])])
    assert not list((tmp_path / "stats").glob("*.json")) if (tmp_path / "stats").is_dir() else True


def test_read_table_pages_and_filters(tmp_path):
    rows = [{"feature_id": f"f{k}", "v": k} for k in range(7)]
    rec = stats_records.write_stats_record(tmp_path, "pca", inputs={}, parent_ids=[], settings={}, summary={},
                                           tables=[stats_records.tsv_table("loadings", ("feature_id", "v"), rows)])
    path = tmp_path / "stats" / f"{rec['record_id']}.json"
    record = json.loads(path.read_text(encoding="utf-8"))
    page = stats_records.read_table(path, record, "loadings", offset=2, limit=3)
    assert page["rows"].splitlines() == ["feature_id\tv", "f2\t2", "f3\t3", "f4\t4"]
    assert page["n_rows"] == 7 and page["truncated"] is True and page["next_offset"] == 5
    last = stats_records.read_table(path, record, "loadings", offset=5, limit=3)
    assert last["truncated"] is False and last["next_offset"] is None
    only = stats_records.read_table(path, record, "loadings", feature_ids=["f6", "zz"])
    assert only["n_rows"] == 1 and only["rows"].splitlines()[1] == "f6\t6"
    with pytest.raises(DomainError) as exc:
        stats_records.read_table(path, record, "scores")
    assert exc.value.code == "STATS_TABLE_NOT_FOUND" and exc.value.details["tables"] == ["loadings"]


def test_preprocess_and_pca_records_carry_their_full_tables(tmp_path):
    ds = _install(_ds(), tmp_path)
    ds.excluded_features = {"f9": "test"}
    pre = json.loads(dataset_preprocess(**FLAT_OFF))
    assert pre["record"]["tables"] == {"features": 10}
    meta, rows = table_rows(pre, "features")
    assert meta["step"] == "preprocess" and meta["matrix_id"] == pre["matrix_id"]
    by_id = {r["feature_id"]: r for r in rows}
    assert by_id["f9"]["kept"] == "false" and by_id["f9"]["dropped_by"] == "excluded"
    kept = by_id["f0"]
    assert kept["kept"] == "true" and kept["dropped_by"] == "" and kept["id_evidence"] == "ms1_only"
    assert int(kept["n_values"]) + int(kept["n_missing"]) == int(kept["n_units"])
    pca = json.loads(dataset_pca(matrix_id=pre["matrix_id"], n_components=2))
    assert set(pca["record"]["tables"]) == {"scores", "loadings"}
    _meta, scores = table_rows(pca, "scores")
    assert list(scores[0]) == ["unit_id", "set", "group", "PC1", "PC2"] and {r["set"] for r in scores} >= {"fit"}
    _meta, loadings = table_rows(pca, "loadings")
    assert len(loadings) == pca["record"]["tables"]["loadings"] and "f9" not in {r["feature_id"] for r in loadings}


def test_read_report_reads_a_record_and_indexes_it(tmp_path):
    _install(_ds(), tmp_path)
    out = _cmp(reference_group="C", test_group="T")
    rid = out["record"]["record_id"]
    record = json.loads(read_report(analysis_id=rid))
    assert record["record_id"] == rid and record["step"] == "compare" and "rows" in record["tables"]
    assert "read_report" in record["next"]
    index = read_report()
    assert "# 統計の記録" in index and f"- {rid} | step=compare" in index
    capped = json.loads(read_report(analysis_id=rid, table="rows", limit=900))
    assert any("500" in n for n in capped["notes"])
    bad = json.loads(read_report(analysis_id=rid, table="nope"))
    assert bad["error"]["code"] == "STATS_TABLE_NOT_FOUND"
    assert json.loads(read_report(analysis_id=rid, table="rows", offset=-1))["error"]["code"] == "DATASET_BAD_REQUEST"
    # 記録の ID でない名前はこれまでどおりレポートを探す
    assert "レポートが見つかりません" in read_report(analysis_id="s_not_a_record")
    assert table_path(out, "rows").is_file()


def test_mass_accuracy_writes_a_record_with_its_rows(tmp_path):
    from metabolomix.mztab import loading
    from metabolomix.tools import reanalysis_tools as R
    from tests.reanalysis_fixtures import write_mztab
    from metabolomix.core import session_state

    ds = loading.load_dataset_state(mztab_path=write_mztab(tmp_path / "x.mzTab"))
    ds.analysis_dir = str(tmp_path / "analysis")
    session_state.session.dataset = ds
    out = json.loads(R.dataset_mass_accuracy())
    assert out["status"] == "success" and out["record"]["written"] is True
    meta, rows = table_rows(out)
    assert meta["step"] == "mass_accuracy" and rows
    assert {"feature_id", "id_evidence", "ppm", "theoretical_mz"} <= set(rows[0])
    assert out["record"]["tables"] == {"rows": len(rows)}
