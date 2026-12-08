"""`dataset_sample_peaks`: 特徴 × 試料のピークの RT・m/z・高さ・検出の印（読み取り）。

fixture はこのテストが tmp に作る。RT は試料ごとに違う値を `.arf` に書き、読んだ値が合うことを見る。
"""
from __future__ import annotations

import hashlib
import json

import numpy as np
import pytest

from metabolomix.core import handles, session_state
from metabolomix.dataset.opening import open_dataset
from metabolomix.quant.derive import derive
from metabolomix.tools import reanalysis_tools as R
from tests.msdial_folder_fixtures import write_matching_mztab, write_msdial_folder


@pytest.fixture(autouse=True)
def fresh_state():
    session_state.session = session_state.AnalysisSession()
    handles.registry = handles.HandleRegistry()
    yield
    for handle in handles.registry.list():
        handles.registry.close(handle.handle_id)
    handles.registry = handles.HandleRegistry()
    session_state.session = session_state.AnalysisSession()


def _spec() -> dict:
    samples = [{"file_id": i, "name": f"s{i}", "class_id": "A" if i < 2 else "B"}
               for i in range(3)]
    spots = [
        {"name": "PC 34:1", "mz": 760.5851, "heights": [100.0, 0.0, 50.0],
         "rts": [12.01, 12.50, 12.07], "gap_filled": [False, True, False]},
        {"name": "Unknown", "mz": 500.1, "heights": [10.0, 20.0, 30.0],
         "rts": [3.30, 3.31, 3.35]},
    ]
    return {"spots": spots, "samples": samples}


def _open_folder(tmp_path):
    write_msdial_folder(tmp_path, **_spec())
    ds = open_dataset(directory=str(tmp_path)).dataset
    session_state.session.dataset = ds
    return ds


COLUMNS = ["feature_id", "sample", "rt", "mz", "height", "detected"]


def _rows(out: str) -> list[dict]:
    """戻り値の `rows`（TSV、列名 1 回）を行の辞書にする。空欄は None、detected は真偽。"""
    payload = json.loads(out)
    assert "error" not in payload, payload
    return _parse_tsv(payload["rows"])


def _parse_tsv(text: str) -> list[dict]:
    lines = text.split("\n")
    assert lines[0].split("\t") == COLUMNS
    rows = []
    for line in lines[1:]:
        cells = line.split("\t")
        assert len(cells) == len(COLUMNS)
        row = dict(zip(COLUMNS, cells))
        rows.append({"feature_id": row["feature_id"], "sample": row["sample"],
                     "rt": float(row["rt"]),
                     "mz": float(row["mz"]) if row["mz"] != "" else None,
                     "height": float(row["height"]),
                     "detected": {"true": True, "false": False}[row["detected"]]})
    return rows


def _widen(ds, n_features: int, n_samples: int):
    """特徴を n_features、試料を n_samples に増やした（先頭のセルを並べ直した）データセットにする。"""
    ds.feature_ids = [str(i) for i in range(n_features)]
    ds.sample_names = [f"s{j}" for j in range(n_samples)]
    ds.feature_matrix = np.tile(ds.feature_matrix[:1, :1], (n_features, n_samples))
    ds.detected_mask = np.tile(ds.detected_mask[:1, :1], (n_features, n_samples))
    ds.per_sample_rt = np.tile(ds.per_sample_rt[:1, :1], (n_features, n_samples))


def test_rt_matches_arf_and_gap_fill_is_not_detected(tmp_path):
    _open_folder(tmp_path)
    rows = _rows(R.dataset_sample_peaks(["0"]))
    assert [r["sample"] for r in rows] == ["s0", "s1", "s2"]
    assert {r["feature_id"] for r in rows} == {"0"}
    assert [r["rt"] for r in rows] == pytest.approx([12.01, 12.50, 12.07])
    assert [r["detected"] for r in rows] == [True, False, True]
    assert [r["height"] for r in rows] == pytest.approx([100.0, 0.0, 50.0])
    assert rows[0]["mz"] == pytest.approx(760.5851)
    assert rows[1]["mz"] is None   # gap-fill のセルに実測 m/z は無い


def test_int_and_str_ids_and_order_of_request(tmp_path):
    _open_folder(tmp_path)
    rows = _rows(R.dataset_sample_peaks([1, "0"]))
    assert [r["feature_id"] for r in rows] == ["1"] * 3 + ["0"] * 3
    assert [r["rt"] for r in rows[:3]] == pytest.approx([3.30, 3.31, 3.35])


def test_unknown_feature_is_an_error(tmp_path):
    _open_folder(tmp_path)
    out = json.loads(R.dataset_sample_peaks(["0", "999"]))
    assert out["error"]["code"] == "DATASET_BAD_REQUEST"
    assert "999" in json.dumps(out["error"]["details"])


def test_more_than_200_features_is_not_refused(tmp_path):
    # 特徴の数の上限は無い（行が多ければ戻り値を切るだけ。output_path なら全量を書く）
    ds = _open_folder(tmp_path)
    _widen(ds, 250, 2)
    out = json.loads(R.dataset_sample_peaks([str(i) for i in range(250)]))
    assert "error" not in out and out["n_features"] == 250 and out["n_rows"] == 500
    assert out["truncated"] is False and len(_parse_tsv(out["rows"])) == 500


def test_exactly_200_features_succeeds(tmp_path):
    ds = _open_folder(tmp_path)
    ds.feature_ids = [str(i) for i in range(200)]
    ds.feature_matrix = np.tile(ds.feature_matrix[:1], (200, 1))
    ds.detected_mask = np.tile(ds.detected_mask[:1], (200, 1))
    ds.per_sample_rt = np.tile(ds.per_sample_rt[:1], (200, 1))
    rows = _rows(R.dataset_sample_peaks([str(i) for i in range(200)]))
    assert len(rows) == 200 * 3


def test_rows_are_a_tsv_with_one_header(tmp_path):
    _open_folder(tmp_path)
    out = json.loads(R.dataset_sample_peaks(["0", "1"]))
    lines = out["rows"].split("\n")
    assert lines[0] == "\t".join(COLUMNS)
    assert len(lines) == 1 + 6
    assert "feature_id" not in "\n".join(lines[1:])
    assert not out["rows"].lstrip().startswith(("{", "["))
    assert (out["n_features"], out["n_samples"], out["n_rows"]) == (2, 3, 6)
    # gap-fill の m/z は空欄、detected は true / false
    assert lines[2].split("\t")[3] == "" and lines[2].split("\t")[5] == "false"
    assert lines[1].split("\t")[3] == "760.5851"


def test_inline_row_limit_is_1000():
    assert R.MAX_SAMPLE_PEAK_INLINE_ROWS == 1000


def test_exactly_1000_rows_is_returned_inline(tmp_path):
    ds = _open_folder(tmp_path)
    _widen(ds, 200, 5)
    out = json.loads(R.dataset_sample_peaks([str(i) for i in range(200)]))
    assert out["n_rows"] == 1000 and "output_path" not in out
    assert len(_parse_tsv(out["rows"])) == 1000


def test_over_1000_rows_without_output_path_is_truncated_by_whole_features(tmp_path):
    ds = _open_folder(tmp_path)
    _widen(ds, 200, 6)   # 200 x 6 = 1200 行
    out = json.loads(R.dataset_sample_peaks([str(i) for i in range(200)]))
    assert "error" not in out and out["truncated"] is True
    assert (out["n_rows"], out["n_features"], out["n_samples"]) == (1200, 200, 6)
    assert out["n_features_shown"] == 166 and out["n_rows_shown"] == 996   # floor(1000 / 6) 特徴
    rows = _parse_tsv(out["rows"])
    assert len(rows) == 996 and rows[-1]["feature_id"] == "165"
    assert "output_path" in out["notes"][0]


def test_more_samples_than_the_limit_shows_the_first_1000_rows_of_one_feature(tmp_path):
    ds = _open_folder(tmp_path)
    _widen(ds, 2, 1001)
    out = json.loads(R.dataset_sample_peaks(["0", "1"]))
    assert out["truncated"] is True and out["n_rows"] == 2002
    assert out["n_features_shown"] == 1 and out["n_rows_shown"] == 1000
    assert len(_parse_tsv(out["rows"])) == 1000


def test_over_limit_with_output_path_writes_full_tsv(tmp_path):
    ds = _open_folder(tmp_path)
    _widen(ds, 200, 6)
    target = tmp_path / "out" / "peaks.tsv"
    out = json.loads(R.dataset_sample_peaks([str(i) for i in range(200)],
                                            output_path=str(target)))
    assert out["status"] == "success" and "rows" not in out
    assert (out["n_rows"], out["n_features"], out["n_samples"]) == (1200, 200, 6)
    assert out["output_path"] == str(target.resolve())
    data = target.read_bytes()
    assert out["sha256"] == hashlib.sha256(data).hexdigest()
    text = data.decode("utf-8")
    assert text.split("\n")[0] == "\t".join(COLUMNS)
    assert len(_parse_tsv(text)) == 1200


def test_output_path_with_few_rows_writes_file_and_returns_summary(tmp_path):
    _open_folder(tmp_path)
    target = tmp_path / "peaks.tsv"
    out = json.loads(R.dataset_sample_peaks(["0"], output_path=str(target)))
    assert out["n_rows"] == 3 and "rows" not in out
    assert len(_parse_tsv(target.read_text(encoding="utf-8"))) == 3


def test_empty_list_is_an_error(tmp_path):
    _open_folder(tmp_path)
    assert json.loads(R.dataset_sample_peaks([]))["error"]["code"] == "DATASET_BAD_REQUEST"


def test_mztab_dataset_reports_per_sample_rt_unavailable(tmp_path):
    write_matching_mztab(tmp_path / "x.mzTab", _spec())
    ds = open_dataset(mztab_path=str(tmp_path / "x.mzTab")).dataset
    session_state.session.dataset = ds
    out = json.loads(R.dataset_sample_peaks(["0"]))
    assert out["error"]["code"] == "DATASET_BAD_REQUEST"
    assert "per_sample_rt" in out["error"]["message"]


def test_mztab_next_to_its_arf_has_per_sample_rt(tmp_path):
    """mzTab-M でも、隣の `.arf` と同じアラインメントだと照合できれば試料ごとの RT を持つ（棚卸し B6-G09）。"""
    write_msdial_folder(tmp_path, **_spec())
    write_matching_mztab(tmp_path / "x.mzTab", _spec())
    ds = open_dataset(mztab_path=str(tmp_path / "x.mzTab")).dataset
    assert ds.detected_mask is not None
    assert ds.per_sample_rt.shape == ds.feature_matrix.shape
    session_state.session.dataset = ds
    rows = _rows(R.dataset_sample_peaks(["1"]))
    assert [(r["sample"], r["rt"]) for r in rows] == [
        ("s0", pytest.approx(3.30)), ("s1", pytest.approx(3.31)), ("s2", pytest.approx(3.35))]


def test_no_dataset_is_a_missing_state_envelope():
    out = json.loads(R.dataset_sample_peaks(["0"]))
    assert out["error"]["code"] == "missing_state"


def test_rt_array_is_compact_and_follows_derive(tmp_path):
    ds = _open_folder(tmp_path)
    assert isinstance(ds.per_sample_rt, np.ndarray)
    assert ds.per_sample_rt.shape == ds.feature_matrix.shape
    sub = derive(ds, matrix=ds.feature_matrix[[1]][:, [2, 0]],
                 detected=ds.detected_mask[[1]][:, [2, 0]],
                 feature_ids=["1"], sample_names=["s2", "s0"], state={})
    assert sub.per_sample_rt[0].tolist() == pytest.approx([3.35, 3.30])
    session_state.session.dataset = sub
    rows = _rows(R.dataset_sample_peaks(["1"]))
    assert [(r["sample"], r["rt"]) for r in rows] == [("s2", pytest.approx(3.35)),
                                                       ("s0", pytest.approx(3.30))]


def _assert_rt_unavailable(ds, feature_id):
    session_state.session.dataset = ds
    out = json.loads(R.dataset_sample_peaks([feature_id]))
    assert out["error"]["code"] == "DATASET_BAD_REQUEST"
    assert "per_sample_rt" in out["error"]["message"]


def test_derive_with_new_feature_ids_drops_rt(tmp_path):
    ds = _open_folder(tmp_path)
    new = derive(ds, matrix=ds.feature_matrix[:1], detected=ds.detected_mask[:1],
                 feature_ids=["positive:0"], state={})
    assert new.per_sample_rt is None
    _assert_rt_unavailable(new, "positive:0")


def test_merged_view_drops_rt(tmp_path):
    from metabolomix.analysis import feature_search

    ds = _open_folder(tmp_path)
    view, merged_from = feature_search.merged_dataset(ds, [["0", "1"]])
    assert merged_from and view.feature_ids == ["0"]
    assert ds.per_sample_rt is not None   # 元は動かさない
    assert view.per_sample_rt is None
    _assert_rt_unavailable(view, "0")


# --- 統計の記録（reports/stats/。step sample_peaks、表 rows） ---

def _record_table(out: dict) -> tuple[dict, list[str]]:
    """記録の表 `rows` の前提の行（`# キー: 値`）と、列名の行から後ろの行。"""
    from tests.stats_record_helpers import table_path

    meta, body = {}, []
    for line in table_path(out, "rows").read_text(encoding="utf-8").splitlines():
        if not body and line.startswith("# "):
            key, _sep, value = line[2:].partition(": ")
            meta[key] = value
        else:
            body.append(line)
    return meta, body


def test_each_call_writes_a_record_with_the_returned_rows(tmp_path):
    _open_folder(tmp_path)
    out = json.loads(R.dataset_sample_peaks([1, "0"]))
    record = out["record"]
    assert record["written"] is True and record["tables"] == {"rows": 6}
    stored = json.loads((tmp_path / "reports" / "stats" / f"{record['record_id']}.json")
                        .read_text(encoding="utf-8"))
    assert stored["step"] == "sample_peaks"
    assert stored["settings"] == {"feature_ids": ["1", "0"]}
    assert stored["summary"] == {"status": "success", "n_features": 2, "n_samples": 3, "n_rows": 6,
                                 "truncated": False}
    assert stored["inputs"]["dataset_hash"]
    meta, body = _record_table(out)
    assert (meta["step"], meta["n_features"], meta["n_samples"]) == ("sample_peaks", "2", "3")
    # 表の行は戻り値の rows と同じ文字列（列名 1 回、同じ丸め）
    assert "\n".join(body) == out["rows"]
    # 呼ぶたびに別の記録
    again = json.loads(R.dataset_sample_peaks([1, "0"]))
    assert again["record"]["record_id"] != record["record_id"] and again["rows"] == out["rows"]


def test_record_table_is_read_back_with_read_report(tmp_path):
    from metabolomix.tools.reports import read_report

    _open_folder(tmp_path)
    out = json.loads(R.dataset_sample_peaks(["0", "1"]))
    back = json.loads(read_report(analysis_id=out["record"]["record_id"], table="rows", feature_ids=["1"]))
    assert back["step"] == "sample_peaks" and back["n_rows"] == 3
    rows = _parse_tsv(back["rows"])   # 列は戻り値と同じ
    assert [(r["feature_id"], r["sample"]) for r in rows] == [("1", "s0"), ("1", "s1"), ("1", "s2")]
    assert [r["rt"] for r in rows] == pytest.approx([3.30, 3.31, 3.35])


def test_truncated_return_still_records_every_row(tmp_path):
    ds = _open_folder(tmp_path)
    _widen(ds, 200, 6)   # 200 x 6 = 1200 行。戻り値は 996 行
    out = json.loads(R.dataset_sample_peaks([str(i) for i in range(200)]))
    assert out["truncated"] is True and out["n_rows_shown"] == 996
    assert out["record"]["tables"] == {"rows": 1200}
    _meta, body = _record_table(out)
    rows = _parse_tsv("\n".join(body))
    assert len(rows) == 1200 and rows[-1]["feature_id"] == "199"
    # 戻り値の行は記録の表の先頭
    assert "\n".join(body[:997]) == out["rows"]
    assert "record" in out["notes"][0] and "read_report" in out["notes"][0]


def test_output_path_still_writes_the_file_and_also_the_record(tmp_path):
    _open_folder(tmp_path)
    target = tmp_path / "peaks.tsv"
    out = json.loads(R.dataset_sample_peaks(["0", "1"], output_path=str(target)))
    assert "rows" not in out and out["output_path"] == str(target.resolve())
    assert out["sha256"] == hashlib.sha256(target.read_bytes()).hexdigest()
    assert out["record"]["written"] is True and out["record"]["tables"] == {"rows": 6}
    _meta, body = _record_table(out)
    assert "\n".join(body) == target.read_text(encoding="utf-8")


def test_errors_write_no_record(tmp_path):
    _open_folder(tmp_path)
    assert "error" in json.loads(R.dataset_sample_peaks(["0", "999"]))
    assert "error" in json.loads(R.dataset_sample_peaks([]))
    assert not (tmp_path / "reports").exists()


def test_no_report_dir_returns_rows_with_record_not_written(tmp_path):
    ds = _open_folder(tmp_path)
    ds.analysis_dir = None   # 記録の置き場所が無い（設定の reports_dir も無い）
    out = json.loads(R.dataset_sample_peaks(["0"]))
    assert out["status"] == "success" and len(_parse_tsv(out["rows"])) == 3
    assert out["record"]["written"] is False and "reason" in out["record"]
    assert not (tmp_path / "reports").exists()


def test_tagged_handle_writes_a_tagged_record(tmp_path):
    from metabolomix.tools import handle_tools

    write_msdial_folder(tmp_path, **_spec())
    loaded = json.loads(handle_tools.load_dataset(directory=str(tmp_path), library="none", record_tag="xs-gut"))
    assert loaded["status"] == "success", loaded
    out = json.loads(R.dataset_sample_peaks(["0"], dataset_handle=loaded["dataset_handle"]))
    rid = out["record"]["record_id"]
    assert rid.endswith("_xs-gut")
    names = sorted(p.name for p in (tmp_path / "reports" / "stats").iterdir())
    assert names == [f"{rid}.json", f"{rid}.rows.tsv"]
