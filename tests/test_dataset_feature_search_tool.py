"""dataset_feature_search（MCP ツール層）のテスト。

純ロジックは tests/test_feature_search.py が固定している。ここでは
ツール層の仕事——前提状態の封筒・引数の取り違えの拒否・極性の出所・
差次的結果の選び方（名指しの古い結果は missing_state）・丸めと TSV・
注記——を見る。fixture はテスト自身が作る。
"""
import asyncio
import json
from types import SimpleNamespace

import numpy as np
import pytest

from metabolomix.analysis.feature_search import CANDIDATE_COLUMNS, STATS_COLUMNS, WINDOW_COLUMNS
from metabolomix.analysis.result_state import dataset_fingerprint
from metabolomix.core import session_state
from metabolomix.core.mcp_errors import MISSING_STATE
from metabolomix.mztab.dataset_state import DatasetState
from tests.engine_chain import engine_compare

GABA_KEY = "BTCSSZJGUNDROE-UHFFFAOYSA-N"
OTHER_KEY = "QNAYBMKLOCPYGJ-REOHCLBHSA-N"


@pytest.fixture(autouse=True)
def reset_session():
    session_state.session = session_state.AnalysisSession()
    yield
    session_state.session = session_state.AnalysisSession()


def _load_ds(n_features=20, n_samples=8):
    rng = np.random.default_rng(0)
    ds = DatasetState()
    ds.feature_matrix = rng.random((n_features, n_samples)) * 1000.0
    ds.sample_names = ([f"ctrl_{i}" for i in range(n_samples // 2)]
                       + [f"treat_{i}" for i in range(n_samples - n_samples // 2)])
    ds.feature_ids = [f"f{i}" for i in range(n_features)]
    ds.feature_metadata = {
        f"f{i}": {"name": f"Compound {i}", "mz": 100.0 + i, "rt": 1.0 + i * 0.1,
                  "inchikey": None, "inchikey_source": None}
        for i in range(n_features)
    }
    # f5 だけ SME 候補（MS/MS 同定）を持つ
    ds.feature_candidates = {"f5": [{"rank": 1, "chemical_name": "GABA", "inchikey": GABA_KEY,
                                     "adduct": "[M+H]1+", "charge": 1}]}
    ds.validation_result = {"ok": True, "errors": [], "warnings": []}
    session_state.session.dataset = ds
    return ds


def _differential():
    """前処理 → 2 群比較を統計エンジンのツールで回し、result_id を返す（群は試料名の ctrl / treat）。"""
    return engine_compare("ctrl", "treat",
                          preprocess={"group_levels": ["ctrl", "treat"]})["result_id"]


def _stale_then_current():
    """古い結果と今の結果の result_id を返す。除外（`dataset_exclude`）で古い結果を古くしてから計算し直す。"""
    from metabolomix.analysis.dataset_exclusions import apply_exclusions

    old = _differential()
    apply_exclusions(session_state.session.dataset, samples=["ctrl_0"], features=[],
                     mode="add", reason="テスト")
    return old, _differential()


def _target(**extra):
    target = {"target_id": "c1", "inchikey": GABA_KEY, "expected_mz": 105.0,
              "adduct": "[M+H]+", "rt_min": 1.5}
    target.update(extra)
    return target


def _search(**kw):
    from metabolomix.tools.dataset_analysis_tools import dataset_feature_search
    return json.loads(dataset_feature_search(**kw))


def _tsv(text):
    lines = text.splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def test_without_dataset_returns_missing_state():
    parsed = _search(min_mz=100.0)
    assert parsed["error"]["code"] == MISSING_STATE
    assert parsed["error"]["state"] == "dataset"
    assert parsed["error"]["required_tools"] == ["load_dataset"]


def test_window_and_targets_together_is_bad_request():
    _load_ds()
    parsed = _search(min_mz=100.0, targets=[_target()])
    assert parsed["error"]["code"] == "DATASET_BAD_REQUEST"
    # 引数の取り違えは別のツールを先に呼んでも直らない
    assert parsed["error"]["code"] != MISSING_STATE


def test_target_mode_payload_shape_and_rule_hash():
    _load_ds()
    rid = _differential()
    parsed = _search(targets=[_target()])
    assert set(parsed) == {"targets", "candidates", "stats", "stats_unmerged", "merge_split",
                           "results", "rule", "rt_offset", "stats_source", "notes"}
    # 一意の一致は 1 組だけなので、ずれは示さない（推定するだけで照合には当てない）
    assert parsed["rt_offset"]["n_pairs"] == 1 and parsed["rt_offset"]["shift_min"] is None
    assert parsed["rt_offset"]["reason"] == "too_few_pairs"
    assert "rt_offset_min" not in parsed["rule"]

    [target] = parsed["targets"]
    assert target["status"] == "resolved" and target["reason"] is None
    assert target["selected_feature_id"] == "f5"
    assert target["selected_adduct"] == "[M+H]+"
    assert target["selected_evidence"] == "sme_match"
    assert target["truncated"] == 0
    assert "candidates" not in target                     # 候補は TSV の側に 1 回だけ
    assert target["merged_from"] is None                  # 割れの組でない

    # merge_split（既定 true）は候補の末尾にも merged_from を足す
    assert parsed["candidates"].splitlines()[0] == "\t".join(CANDIDATE_COLUMNS + ("merged_from",))
    [row] = _tsv(parsed["candidates"])
    assert row["feature_id"] == "f5" and row["evidence"] == "sme_match" and row["merged_from"] == ""
    assert row["ppm"] == "0.0" and row["mz"] == "105.0"

    # merge_split（既定 true）は末尾に merged_from を足す。割れの無い特徴では空で、値は従来どおり
    assert parsed["stats"].splitlines()[0] == "\t".join(STATS_COLUMNS + ("merged_from",))
    [stat] = _tsv(parsed["stats"])
    assert stat["feature_id"] == "f5" and stat["result_id"] == rid
    assert stat["status"] == "tested" and stat["p"] != "" and stat["merged_from"] == ""
    assert _tsv(parsed["stats_unmerged"]) == [{k: v for k, v in stat.items() if k != "merged_from"}]
    assert parsed["merge_split"]["groups"] == [] and parsed["merge_split"]["recomputed"] == []

    rule = parsed["rule"]
    assert len(rule["rule_hash"]) == 64
    assert rule["polarity"] is None and rule["polarity_source"] == "unknown"
    assert rule["targets"][0]["target_id"] == "c1"
    assert parsed["stats_source"] == {
        "result_ids": [rid], "dataset_hash": dataset_fingerprint(session_state.session.dataset)}
    [summary] = parsed["results"]
    assert summary["result_id"] == rid
    assert summary["bh_population"]["n_features_total"] == 20

    # 既定値を明示しても、別の呼び出しでも、規則の hash は同じ（result_id を混ぜない）
    again = _search(targets=[_target(ppm=10, rt_tol_min=0.3)])
    assert again["rule"]["rule_hash"] == rule["rule_hash"]


def test_window_mode_payload_shape_and_rounding():
    ds = _load_ds()
    ds.feature_metadata["f1"]["mz"] = 101.123456789
    ds.feature_metadata["f1"]["rt"] = 1.123456789
    _differential()
    parsed = _search(min_mz=100.0, max_mz=102.0)
    assert set(parsed) == {"features", "stats", "stats_unmerged", "merge_split", "results",
                           "stats_source", "notes"}
    assert parsed["features"].splitlines()[0] == "\t".join(WINDOW_COLUMNS)
    rows = _tsv(parsed["features"])
    assert [r["feature_id"] for r in rows] == ["f0", "f1", "f2"]
    assert rows[1]["mz"] == "101.1235" and rows[1]["rt"] == "1.123"
    stats = _tsv(parsed["stats"])
    assert [s["feature_id"] for s in stats] == ["f0", "f1", "f2"]
    for s in stats:
        # p・q・平均は有効 4 桁
        for key in ("p", "q", "mean_a", "mean_b"):
            mantissa = s[key].split("e")[0].replace("-", "").replace(".", "").lstrip("0")
            assert 1 <= len(mantissa) <= 4, (key, s[key])
    # 検出マスクが無いので検出例数は空で、その理由が注記される
    assert all(s["detected_a"] == "" for s in stats)
    assert any("検出" in note for note in parsed["notes"])


def test_window_truncation_is_noted():
    _load_ds()
    parsed = _search(min_mz=100.0, max_results=2)
    assert len(_tsv(parsed["features"])) == 2
    assert any("18" in note for note in parsed["notes"])


def test_empty_feature_ids_is_a_condition_with_zero_hits_and_noted():
    _load_ds()
    parsed = _search(feature_ids=[])
    assert parsed["features"] == ""
    assert any("feature_ids" in note for note in parsed["notes"])


def test_named_stale_result_returns_missing_state():
    _load_ds()
    old, _ = _stale_then_current()
    parsed = _search(min_mz=100.0, result_ids=[old])
    assert parsed["error"]["code"] == MISSING_STATE
    assert parsed["error"]["state"] == "dataset_compare_result"
    assert parsed["error"]["required_tools"] == ["dataset_compare"]
    assert old in parsed["error"]["message"]

    missing = _search(min_mz=100.0, result_ids=["res_nope"])
    assert missing["error"]["code"] == MISSING_STATE


def test_omitted_result_ids_skip_stale_results_and_note_them():
    _load_ds()
    old, new = _stale_then_current()
    parsed = _search(min_mz=100.0, max_mz=101.0)
    assert parsed["stats_source"]["result_ids"] == [new]
    assert any(old in note for note in parsed["notes"])


def test_named_result_ids_are_deduplicated():
    _load_ds()
    rid = _differential()
    parsed = _search(min_mz=100.0, max_mz=100.5, result_ids=[rid, rid])
    assert parsed["stats_source"]["result_ids"] == [rid]
    assert len(_tsv(parsed["stats"])) == 1


def test_no_differential_result_returns_without_stats_and_notes_it():
    _load_ds()
    parsed = _search(min_mz=100.0, max_mz=102.0)
    assert len(_tsv(parsed["features"])) == 3
    assert parsed["stats"] == "" and parsed["results"] == []
    assert parsed["stats_source"]["result_ids"] == []
    assert any("差次的" in note for note in parsed["notes"])


def _write_negative_mztab(path):
    path.write_text(
        "MTD\tmzTab-version\t2.0.0-M\n"
        "SMH\tSML_ID\tadduct_ions\n"
        "SML\t1\t[M-H]1-\n"
        "SML\t2\t[M-H]1-\n",
        encoding="utf-8")


def test_polarity_from_job_declaration_is_preferred(tmp_path, monkeypatch):
    from metabolomix.console import job_manager
    ds = _load_ds()
    mztab = tmp_path / "align.mzTab"
    _write_negative_mztab(mztab)
    ds.source_files = {str(mztab): "sha"}
    ds.job_path = str(tmp_path / "analysis-job.json")
    monkeypatch.setattr(job_manager, "load_job", lambda path: SimpleNamespace(polarity="positive"))

    parsed = _search(targets=[{"target_id": "c1", "inchikey": GABA_KEY, "formula": "C4H9NO2"}])
    assert parsed["rule"]["polarity"] == "positive"
    assert parsed["rule"]["polarity_source"] == "job_declared"
    assert parsed["rule"]["targets"][0]["adduct_tiers"][0] == ["[M+H]+", "[M]+"]
    # 宣言と中身の多数決が食い違うことは注記する
    assert any("negative" in note for note in parsed["notes"])


def test_polarity_falls_back_to_adduct_majority(tmp_path):
    ds = _load_ds()
    mztab = tmp_path / "align.mzTab"
    _write_negative_mztab(mztab)
    ds.source_files = {str(mztab): "sha"}
    parsed = _search(targets=[{"target_id": "c1", "inchikey": GABA_KEY, "formula": "C4H9NO2"}])
    assert parsed["rule"]["polarity"] == "negative"
    assert parsed["rule"]["polarity_source"] == "adduct_majority"


def test_unknown_polarity_without_tiers_is_an_error_envelope():
    _load_ds()
    parsed = _search(targets=[{"target_id": "c1", "inchikey": GABA_KEY, "formula": "C4H9NO2"}])
    assert parsed["error"]["code"] == "POLARITY_UNKNOWN"


def test_invalid_target_is_an_error_envelope_not_an_exception():
    _load_ds()
    parsed = _search(targets=[{"target_id": "c1", "formula": "C4H9NO2"}])   # inchikey が無い
    assert parsed["error"]["code"] == "FEATURE_TARGET_INVALID"
    assert parsed["error"]["details"]["field"] == "inchikey"


def test_empty_window_query_is_an_error_envelope():
    _load_ds()
    parsed = _search()
    assert parsed["error"]["code"] == "FEATURE_SEARCH_EMPTY_QUERY"


def test_multiple_candidates_need_input_and_name_who_checks_next():
    ds = _load_ds()
    ds.feature_metadata["f6"]["mz"] = 105.0       # 同じ m/z・RT 窓に 2 つの未注釈の特徴
    ds.feature_metadata["f6"]["rt"] = 1.5
    ds.feature_candidates = {}
    parsed = _search(targets=[_target()])
    [target] = parsed["targets"]
    assert target["status"] == "needs_input"
    assert target["reason"] == "multiple_qualified_candidates"
    assert target["selected_feature_id"] is None
    assert target["selected_evidence"] == "unannotated"
    assert len(_tsv(parsed["candidates"])) == 2


def test_curation_flags_are_noted_but_not_applied(tmp_path, monkeypatch):
    from metabolomix.curation import apply as curation_apply
    ds = _load_ds()
    ds.source_files = {str(tmp_path / "align.mzTab"): "sha"}
    monkeypatch.setattr(curation_apply, "arf2_for_mztab", lambda path, **kw: tmp_path / "align.arf2")
    monkeypatch.setattr(curation_apply, "flags_for_arf2", lambda path: {"n": 3})
    parsed = _search(min_mz=100.0, max_mz=101.0)
    assert any("キュレーション" in note for note in parsed["notes"])


def test_unreadable_curation_flags_do_not_fail_the_search(tmp_path, monkeypatch):
    from metabolomix.curation import apply as curation_apply
    from metabolomix.curation.flags import FlagFileError
    ds = _load_ds()
    ds.source_files = {str(tmp_path / "align.mzTab"): "sha"}
    monkeypatch.setattr(curation_apply, "arf2_for_mztab", lambda path, **kw: tmp_path / "align.arf2")

    def _broken(path):
        raise FlagFileError(path, 3, "JSON として読めない")
    monkeypatch.setattr(curation_apply, "flags_for_arf2", _broken)
    parsed = _search(min_mz=100.0, max_mz=101.0)
    assert "error" not in parsed
    assert any("キュレーション" in note for note in parsed["notes"])


def test_payload_has_no_structured_duplicate():
    import server
    tools = asyncio.run(server.mcp.list_tools())
    tool = next(item for item in tools if item.name == "dataset_feature_search")
    assert tool.outputSchema is None              # content と structuredContent の二重送出をしない
    assert tool.annotations.readOnlyHint is True


def test_dataset_fingerprint_is_computed_once_per_call(monkeypatch):
    """データの指紋は行列全体の hash。結果ごとに計算し直さず、1 回で使い回す。"""
    import copy

    from metabolomix.analysis import result_state

    _load_ds()
    session_rid = _differential()
    ds = session_state.session.dataset
    handed = []
    for i in range(3):
        result = copy.deepcopy(ds.results[session_rid])
        rid = f"res_copy_{i}"
        result["result_id"] = rid
        result["provenance"].update(result_id=rid)
        ds.results[rid] = result
        handed.append(rid)

    calls = []
    original = result_state.dataset_fingerprint

    def counting(target):
        calls.append(target)
        return original(target)

    monkeypatch.setattr(result_state, "dataset_fingerprint", counting)
    parsed = _search(min_mz=100.0, max_mz=101.0)

    assert len(calls) == 1
    assert parsed["stats_source"]["result_ids"] == [session_rid, *handed]
    assert parsed["stats_source"]["dataset_hash"] == original(ds)


# ---------- 割れたスポットのまとめ（merge_split。spec 2026-10-28 §4.3 (c)） ----------

CE_KEY = "RJECHNNFRHZQKU-RMUVNZEASA-N"

#: 最初の 2 注入（ファイル名の順で HC1・HC2）だけが RT +0.6 の別スポット 31 に割れた CE。
#: 32〜37 は割れの無い特徴（BH の母集団を作る）。
SPLIT = (
    {"id": "30", "mz": 650.6000, "rt": 20.00, "values": [20, 21, 1000, 1010, 1020, 1030, 990, 995],
     "sme": [{"name": "CE 18:2", "inchikey": CE_KEY, "formula": "C45H76O2", "adduct": "[M+H]1+",
              "theo": 650.6000}]},
    {"id": "31", "mz": 650.6040, "rt": 20.60, "values": [1005, 1015, 22, 20, 21, 23, 20, 22],
     "sme": []},
) + tuple(
    {"id": str(32 + i), "mz": 300.0 + 37.0 * i, "rt": 3.0 + i,
     "values": [50 + i, 61 + 2 * i, 55, 70 + 3 * i, 66, 90 - i, 60, 61], "sme": []}
    for i in range(6))


def _merged_values():
    by_id = {f["id"]: f for f in SPLIT}
    return [max(a, b) for a, b in zip(by_id["30"]["values"], by_id["31"]["values"])]


def _load_mztab(path, features):
    from metabolomix.tools import handle_tools, mztab_tools
    from tests.reanalysis_fixtures import write_mztab

    handle_tools.load_dataset(mztab_path=str(write_mztab(path, features=features)))
    assert session_state.session.dataset is not None


def _differential_on_session():
    """HC 群と RA 群を統計エンジンで比較する。試料名（HC1 …）はトークンに割れないので、群は
    MS-DIAL の試料の宣言（`msdial_samples` の group）として与える。QC は比較に入らない。"""
    ds = session_state.session.dataset
    ds.msdial_samples = [{"name": name, "group": name[:2] if name[:2] in ("HC", "RA") else None,
                          "role": "qc" if name.startswith("QC") else "sample"}
                         for name in ds.sample_names]
    return engine_compare("HC", "RA")["result_id"]


def _oracle_rows(tmp_path):
    """30 の列を試料ごとの大きい方の値にし、31 を除いた行列を最初から読み込んで検定した行（ID → 行）。"""
    merged = ({**SPLIT[0], "values": _merged_values()},) + SPLIT[2:]
    _load_mztab(tmp_path / "oracle" / "AlignResult-1.mzTab", merged)
    _differential_on_session()
    ids = [f["id"] for f in merged]
    return {r["feature_id"]: r for r in _tsv(_search(feature_ids=ids, merge_split=False)["stats"])}


def _oracle_stats(tmp_path):
    return _oracle_rows(tmp_path)["30"]


def _split_session(tmp_path):
    _load_mztab(tmp_path / "split" / "AlignResult-1.mzTab", SPLIT)
    return _differential_on_session()


_NUMBERS = ("log2fc", "p", "q", "mean_a", "mean_b")


def test_feature_search_merge_split_recomputes_q(tmp_path):
    oracle = _oracle_stats(tmp_path)
    rid = _split_session(tmp_path)
    unmerged = {r["feature_id"]: r for r in _tsv(_search(feature_ids=["30", "31"],
                                                         merge_split=False)["stats"])}

    parsed = _search(feature_ids=["30", "31"])
    [row] = _tsv(parsed["stats"])                      # 2 スポットは 1 つの物質として 1 行
    assert parsed["stats"].splitlines()[0] == "\t".join(STATS_COLUMNS + ("merged_from",))
    assert row["feature_id"] == "30" and row["merged_from"] == "30;31"
    assert row["result_id"] == rid and row["status"] == "tested"
    # まとめた行列で最初から回した検定（BH はまとめた後の全特徴）と同じ数字
    assert {k: row[k] for k in _NUMBERS} == {k: oracle[k] for k in _NUMBERS}
    assert row["q"] != unmerged["30"]["q"]
    # まとめなかった場合の stats（従来の値）も同じ行の並びで残す
    assert {r["feature_id"]: r for r in _tsv(parsed["stats_unmerged"])} == unmerged
    assert parsed["stats_unmerged"].splitlines()[0] == "\t".join(STATS_COLUMNS)
    block = parsed["merge_split"]
    assert block["enabled"] is True and block["source"] == "find_split_pairs"
    assert block["groups"] == [["30", "31"]] and block["recomputed"] == [rid]
    assert block["bh_population"][rid]["n_features_total"] == len(SPLIT) - 1

    # 消える側の ID（31）を名指しても、残す ID の行に解く
    [only] = _tsv(_search(feature_ids=["31"])["stats"])
    assert only["feature_id"] == "30" and only["q"] == oracle["q"]

    # 目標照合でも、照合した特徴の stats はまとめた後の値
    target = {"target_id": "ce", "inchikey": CE_KEY, "expected_mz": 650.6, "adduct": "[M+H]+",
              "rt_min": 20.0}
    matched = _search(targets=[target])
    assert matched["targets"][0]["selected_feature_id"] == "30"
    assert matched["targets"][0]["merged_from"] == ["30", "31"]
    assert matched["candidates"].splitlines()[0].endswith("\treasons\tmerged_from")
    [stat] = _tsv(matched["stats"])
    assert stat["merged_from"] == "30;31" and stat["q"] == oracle["q"]
    assert _tsv(matched["stats_unmerged"])[0]["q"] == unmerged["30"]["q"]


def test_feature_search_no_split_stats_unchanged(tmp_path, monkeypatch):
    """まとめる組がデータセットに無ければ検定をやり直さず、stats は従来の値。"""
    from metabolomix.analysis import feature_search

    _load_mztab(tmp_path / "nosplit" / "AlignResult-1.mzTab", (SPLIT[0],) + SPLIT[2:])
    _differential_on_session()
    plain = _tsv(_search(feature_ids=["32", "33"], merge_split=False)["stats"])

    def _must_not_run(*args, **kwargs):
        raise AssertionError("まとめる組が無ければ検定をやり直さない")

    monkeypatch.setattr(feature_search, "retest_merged", _must_not_run)
    parsed = _search(feature_ids=["32", "33"])
    rows = _tsv(parsed["stats"])
    assert [{k: v for k, v in r.items() if k != "merged_from"} for r in rows] == plain
    assert all(r["merged_from"] == "" for r in rows)
    assert _tsv(parsed["stats_unmerged"]) == plain
    assert parsed["merge_split"]["recomputed"] == [] and parsed["merge_split"]["groups"] == []


def test_feature_search_merge_split_false(tmp_path):
    _split_session(tmp_path)
    parsed = _search(feature_ids=["30", "31"], merge_split=False)
    assert "stats_unmerged" not in parsed
    assert parsed["merge_split"] == {"enabled": False}
    assert parsed["stats"].splitlines()[0] == "\t".join(STATS_COLUMNS)
    assert [r["feature_id"] for r in _tsv(parsed["stats"])] == ["30", "31"]

    # 効かない設定（merge_split=false の alignment_qc_path）は誤りにせず、読まずに notes に書く。
    # 別のデータセットの JSON は、使うとき（merge_split=true）だけ拒む
    qc_path = tmp_path / "qc.json"
    qc_path.write_text(json.dumps({"schema": "alignment-qc.v1", "dataset_fingerprint": "other",
                                   "merge_groups": [{"features": ["30", "31"], "mergeable": True}]}),
                       encoding="utf-8")
    ignored = _search(feature_ids=["30"], merge_split=False, alignment_qc_path=str(qc_path))
    assert "error" not in ignored
    assert ignored["merge_split"] == {"enabled": False}
    assert ignored["stats"] == _search(feature_ids=["30"], merge_split=False)["stats"]
    assert sum("alignment_qc_path" in n for n in ignored["notes"]) == 1
    assert any("merge_split=false" in n for n in ignored["notes"])
    foreign = _search(feature_ids=["30"], alignment_qc_path=str(qc_path))
    assert foreign["error"]["code"] == "ANALYSIS_INPUT_INVALID"

    # dataset_alignment_qc が書いた JSON を渡すと、その merge_groups でまとめる
    from metabolomix.tools import reanalysis_tools as R
    written = tmp_path / "alignment_qc_pos.json"
    R.dataset_alignment_qc(output_path=str(written))
    via_file = _search(feature_ids=["31"], alignment_qc_path=str(written))
    assert via_file["merge_split"]["source"] == "alignment_qc"
    assert _tsv(via_file["stats"])[0]["merged_from"] == "30;31"


def test_feature_search_unrelated_feature_uses_the_merged_bh_population(tmp_path):
    """組が 1 つでもあれば、組に入らない特徴の stats もまとめた行列の BH（1 つの母集団）から出す。"""
    oracle = _oracle_rows(tmp_path)
    _split_session(tmp_path)
    [stored] = _tsv(_search(feature_ids=["32"], merge_split=False)["stats"])
    parsed = _search(feature_ids=["32"])
    [row] = _tsv(parsed["stats"])
    assert row["merged_from"] == ""
    assert {k: row[k] for k in _NUMBERS} == {k: oracle["32"][k] for k in _NUMBERS}
    assert row["q"] != stored["q"]                       # 母集団が 8 → 7 特徴
    assert _tsv(parsed["stats_unmerged"]) == [stored]
    assert parsed["merge_split"]["groups"] == [] and parsed["merge_split"]["recomputed"]


#: 30 に SME が無い（2 スポットとも unannotated）割れの組と、同じ m/z・近い RT に並ぶ無関係な 2 スポット。
BOTH_HALVES = ({**SPLIT[0], "sme": []}, SPLIT[1]) + SPLIT[2:] + (
    {"id": "40", "mz": 500.0000, "rt": 8.00, "values": [100, 110, 90, 120, 105, 95, 100, 101],
     "sme": []},
    {"id": "41", "mz": 500.0010, "rt": 8.20, "values": [98, 112, 91, 118, 104, 97, 99, 100],
     "sme": []},
)


def test_target_with_both_halves_in_the_window_resolves_to_the_kept_id(tmp_path):
    _load_mztab(tmp_path / "halves" / "AlignResult-1.mzTab", BOTH_HALVES)
    _differential_on_session()
    both = {"target_id": "ce", "inchikey": CE_KEY, "expected_mz": 650.6, "adduct": "[M+H]+",
            "rt_min": 20.3, "rt_tol_min": 0.5}
    [merged] = _search(targets=[both])["targets"]
    assert merged["status"] == "resolved" and merged["selected_feature_id"] == "30"
    assert merged["merged_from"] == ["30", "31"] and merged["counts"]["qualified"] == 1
    [plain] = _search(targets=[both], merge_split=False)["targets"]
    assert plain["status"] == "needs_input"
    assert plain["reason"] == "multiple_qualified_candidates"

    # 割れの組でない 2 スポットは、merge_split でも 1 つにならない
    unrelated = {"target_id": "x", "inchikey": CE_KEY, "expected_mz": 500.0, "adduct": "[M+H]+",
                 "rt_min": 8.1, "rt_tol_min": 0.3}
    [still] = _search(targets=[unrelated])["targets"]
    assert still["status"] == "needs_input" and still["merged_from"] is None


def test_target_candidates_include_the_partner_outside_the_mass_window(tmp_path):
    _load_mztab(tmp_path / "gap" / "AlignResult-1.mzTab", BOTH_HALVES)
    _differential_on_session()
    target = {"target_id": "ce", "inchikey": CE_KEY, "expected_mz": 650.608, "adduct": "[M+H]+",
              "rt_min": 20.6}
    parsed = _search(targets=[target])
    [summary] = parsed["targets"]
    assert summary["status"] == "resolved" and summary["selected_feature_id"] == "30"
    rows = {r["feature_id"]: r for r in _tsv(parsed["candidates"])}
    assert set(rows) == {"30", "31"}
    assert rows["30"]["qualified"] == "false" and "merge_partner" in rows["30"]["reasons"]
    assert summary["counts"]["mass"] == 1 and summary["counts"]["qualified"] == 1
    # 規則の隣に merge_split と組の hash。false は v7 と同じ hash
    from metabolomix.analysis import feature_search
    rule = parsed["rule"]
    assert rule["merge_split"] is True and len(rule["merge_groups_hash"]) == 64
    off = _search(targets=[target], merge_split=False)
    assert off["rule"]["merge_split"] is False and off["rule"]["merge_groups_hash"] is None
    [normalized] = feature_search.normalize_targets([target], dataset_polarity="positive")
    assert off["rule"]["rule_hash"] == feature_search.rule_hash([normalized])
    assert rule["rule_hash"] != off["rule"]["rule_hash"]
    assert {r["feature_id"] for r in _tsv(off["candidates"])} == {"31"}


def test_ppm_offset_with_window_search_is_noted_not_refused():
    # 窓検索では効かないが、誤りにせず効かなかったと notes に書く（C7）
    _load_ds()
    parsed = _search(feature_ids=["f1"], ppm_offset={"default": -3})
    assert "error" not in parsed
    assert [r["feature_id"] for r in _tsv(parsed["features"])] == ["f1"]
    [note] = [n for n in parsed["notes"] if "目標照合（targets）でないので効かなかった引数" in n]
    assert "ppm_offset" in note and "rt_offset_min" not in note
    # 形の誤りは窓検索でも誤り
    bad = _search(feature_ids=["f1"], ppm_offset={"default": "x"})
    assert bad["error"]["code"] == "DATASET_BAD_REQUEST"
    assert bad["error"]["details"]["field"] == "ppm_offset"


def test_ppm_offset_appears_in_rule():
    _load_ds()
    plain = _search(targets=[_target()])
    shifted = _search(targets=[_target()], ppm_offset={"bands": [{"max_mz": 200, "offset": -8.0}]})
    assert "ppm_offset" not in plain["rule"]
    assert shifted["rule"]["ppm_offset"]["bands"][0]["offset"] == -8.0
    assert shifted["rule"]["targets"][0]["ppm_offset"] == {"[M+H]+": -8.0}
    assert "ppm_offset" not in plain["rule"]["targets"][0]
    assert shifted["rule"]["rule_hash"] != plain["rule"]["rule_hash"]
    bad = _search(targets=[_target()], ppm_offset={"default": "x"})
    assert bad["error"]["code"] == "DATASET_BAD_REQUEST"


# ---- sort="intensity"・ontology / n_detected / 同定の標準化の列（B-2b Task 5） ----

def _intensity_ds():
    """f0..f4。検出セルの最大: f0=10, f1=50, f2=30, f3=検出なし（gap-fill だけ巨大）, f4=20。

    f1 の 50 は試料 s3 のセルなので、s3 を除外すると f1 は 5 になる。"""
    ds = DatasetState()
    ds.sample_names = ["s0", "s1", "s2", "s3"]
    ds.feature_ids = [f"f{i}" for i in range(5)]
    ds.feature_matrix = np.array([
        [10.0, 1.0, 1.0, 1.0],
        [5.0, 5.0, 5.0, 50.0],
        [30.0, 1.0, 1.0, 1.0],
        [9999.0, 9999.0, 9999.0, 9999.0],
        [20.0, 1.0, 1.0, 1.0],
    ])
    ds.detected_mask = np.array([
        [True, True, True, True],
        [True, True, True, True],
        [True, True, True, True],
        [False, False, False, False],
        [True, True, True, True],
    ])
    ds.feature_metadata = {
        f"f{i}": {"name": f"C{i}", "mz": 100.0 + i, "rt": 1.0, "ontology": "PC" if i < 2 else None}
        for i in range(5)
    }
    ds.feature_metadata["f0"]["identity"] = {"normalized": "PC 34:1", "refmet": None,
                                             "lipid_maps_category": None, "msi_level": 2}
    session_state.session.dataset = ds
    return ds


def _ids(parsed):
    return [r["feature_id"] for r in _tsv(parsed["features"])]


def test_sort_by_intensity_uses_detected_max():
    ds = _intensity_ds()
    # gap-fill だけが大きい f3 は最後（検出セル無し）。
    assert _ids(_search(min_mz=100.0, sort="intensity")) == ["f1", "f2", "f4", "f0", "f3"]
    # 除外した試料の列は順位に効かない（f1 の最大は s3 の 50 だったので 5 へ落ちる）。
    ds.excluded_samples = {"s3": "テスト"}
    assert _ids(_search(min_mz=100.0, sort="intensity")) == ["f2", "f4", "f0", "f1", "f3"]


def test_intensity_sort_without_conditions_returns_top_n():
    _intensity_ds()
    parsed = _search(sort="intensity", max_results=2)
    assert _ids(parsed) == ["f1", "f2"]
    assert any("打ち切" in n for n in parsed["notes"])


def test_mz_sort_without_conditions_still_refused():
    _intensity_ds()
    assert _search()["error"]["code"] == "FEATURE_SEARCH_EMPTY_QUERY"
    assert _search(sort="mz")["error"]["code"] == "FEATURE_SEARCH_EMPTY_QUERY"


def test_rows_carry_ontology_n_detected_identity():
    ds = _intensity_ds()
    ds.excluded_samples = {"s3": "テスト"}
    rows = {r["feature_id"]: r for r in _tsv(_search(min_mz=100.0)["features"])}
    assert rows["f0"]["ontology"] == "PC"
    assert rows["f0"]["n_detected"] == "3"          # 除外した試料は数えない
    assert rows["f3"]["n_detected"] == "0"
    assert rows["f0"]["normalized"] == "PC 34:1" and rows["f0"]["msi_level"] == "2"
    # 同定の標準化を持たない特徴（mzTab-M のデータセットも同じ）は空
    assert rows["f1"]["normalized"] == "" and rows["f1"]["msi_level"] == ""
    assert rows["f2"]["ontology"] == ""
    # 検出状態の無いデータセットでは n_detected も空（0 と区別する）
    ds.detected_mask = None
    rows = {r["feature_id"]: r for r in _tsv(_search(min_mz=100.0)["features"])}
    assert rows["f0"]["n_detected"] == ""


def test_excluded_features_are_omitted_in_both_sorts():
    ds = _intensity_ds()
    ds.excluded_features = {"f1": "テスト"}
    assert "f1" not in _ids(_search(min_mz=100.0))
    assert "f1" not in _ids(_search(min_mz=100.0, sort="intensity"))
    assert "f1" not in _ids(_search(sort="intensity"))


def test_sort_with_targets_is_ignored_with_a_note_and_bad_sort_is_rejected():
    _load_ds()
    plain = _search(targets=[_target()], sort="mz")
    parsed = _search(targets=[_target()], sort="intensity")
    # 目標照合では効かないので誤りにせず、notes に書いて規則の順のまま返す（C7）
    assert "error" not in parsed
    assert parsed["targets"] == plain["targets"] and parsed["candidates"] == plain["candidates"]
    assert parsed["rule"]["rule_hash"] == plain["rule"]["rule_hash"]
    assert any("sort='intensity'" in n for n in parsed["notes"])
    assert not any("sort=" in n for n in plain["notes"])
    # 形の誤り（mz / intensity 以外）は従来どおり誤り
    assert _search(min_mz=100.0, sort="bogus")["error"]["code"] == "DATASET_BAD_REQUEST"
    assert _search(targets=[_target()], sort="bogus")["error"]["code"] == "DATASET_BAD_REQUEST"


def test_intensity_sort_without_detected_mask_uses_all_cells_and_notes():
    ds = _intensity_ds()
    ds.detected_mask = None
    ds.feature_matrix[4, 1] = np.nan                  # NaN は無視される
    ds.excluded_samples = {"s3": "テスト"}            # 除外した試料の列も使わない
    parsed = _search(min_mz=100.0, sort="intensity")
    # f3 の gap-fill 値が全セルの最大として先頭になる。f1 は s3 を除いて 5、f0=10, f2=30, f4=20
    assert _ids(parsed) == ["f3", "f2", "f4", "f0", "f1"]
    assert all(r["n_detected"] == "" for r in _tsv(parsed["features"]))
    assert any("detected_mask" in n and "全セル" in n for n in parsed["notes"])
    # mz 順には注記を足さない
    assert not any("detected_mask" in n for n in _search(min_mz=100.0)["notes"])


# ---- 統計を付けない（include_statistics）・効かなかった引数の注記（B1・C7） ----

def test_include_statistics_false_drops_the_statistics():
    _load_ds()
    _differential()
    parsed = _search(min_mz=100.0, max_mz=102.0, include_statistics=False)
    assert set(parsed) == {"features", "merge_split", "notes"}
    assert len(_tsv(parsed["features"])) == 3
    assert parsed["merge_split"] == {"enabled": True}
    assert any("include_statistics=false" in n for n in parsed["notes"])
    target = _search(targets=[_target()], include_statistics=False)
    assert set(target) == {"targets", "candidates", "merge_split", "rule", "rt_offset", "notes"}
    assert target["targets"][0]["selected_feature_id"] == "f5"
    assert target["merge_split"]["groups"] == [] and "recomputed" not in target["merge_split"]
    # 規則は統計の有無によらない
    assert target["rule"]["rule_hash"] == _search(targets=[_target()])["rule"]["rule_hash"]


def test_include_statistics_false_notes_arguments_that_had_no_effect():
    _load_ds()
    rid = _differential()
    parsed = _search(min_mz=100.0, max_mz=102.0, include_statistics=False, result_ids=[rid],
                     contrast_id="x", with_group_labels=True)
    assert "error" not in parsed
    [note] = [n for n in parsed["notes"] if "効かなかった引数" in n]
    assert "result_ids" in note and "contrast_id='x'" in note and "with_group_labels=true" in note
    bad = _search(min_mz=100.0, include_statistics="no")
    assert bad["error"]["code"] == "DATASET_BAD_REQUEST"
    assert bad["error"]["details"]["field"] == "include_statistics"


def test_empty_result_ids_says_so_instead_of_no_result():
    _load_ds()
    _differential()
    parsed = _search(min_mz=100.0, max_mz=102.0, result_ids=[])
    assert parsed["stats"] == "" and parsed["results"] == []
    assert any("result_ids=[]" in n for n in parsed["notes"])
    assert not any("1 件も無い" in n for n in parsed["notes"])


def test_arguments_that_need_a_comparison_are_noted_without_one():
    _load_ds()
    parsed = _search(min_mz=100.0, max_mz=102.0, with_group_labels=True, contrast_id="T_vs_C",
                     alignment_qc_path="unused.json")
    assert "error" not in parsed and parsed["stats"] == ""
    [note] = [n for n in parsed["notes"] if "効かなかった引数" in n]
    for word in ("with_group_labels=true", "contrast_id='T_vs_C'", "alignment_qc_path"):
        assert word in note
    plain = _search(min_mz=100.0, max_mz=102.0, merge_split=False)
    assert any("merge_split=false" in n for n in plain["notes"] if "効かなかった引数" in n)
    # 比較の結果があれば効くので注記しない
    _differential()
    used = _search(min_mz=100.0, max_mz=102.0, with_group_labels=True)
    assert not any("効かなかった引数" in n for n in used["notes"])


def test_stats_have_presence_columns_from_the_comparison():
    ds = _load_ds()
    ds.detected_mask = np.ones_like(ds.feature_matrix, dtype=bool)
    _differential()
    parsed = _search(feature_ids=["f0"])
    header = parsed["stats"].splitlines()[0].split("\t")
    assert header[-5:] == ["detected_units_a", "detected_units_b", "presence_p", "detection_driven",
                           "merged_from"]
    [row] = _tsv(parsed["stats"])
    assert row["status"] == "tested"
    assert row["presence_p"] == "1.0"                          # 両群とも全個体で検出
    assert row["detection_driven"] == "false"                 # 検定できた行で、検出に差が無い
    assert (row["detected_units_a"], row["detected_units_b"]) == ("4", "4")
    [summary] = parsed["results"]
    assert summary["n_units_a"] == 4 and summary["n_units_b"] == 4


def test_detection_driven_and_rounded_presence_p_when_a_group_is_not_detected():
    ds = _load_ds()
    mask = np.ones_like(ds.feature_matrix, dtype=bool)
    mask[0, 4:] = False                                        # f0 は treat の 4 個体すべてで未検出
    mask[1, 5:] = False                                        # f1 は treat で 1/4
    ds.detected_mask = mask
    _differential()
    rows = {r["feature_id"]: r for r in _tsv(_search(feature_ids=["f0", "f1"])["stats"])}
    f0, f1 = rows["f0"], rows["f1"]
    assert (f0["detected_units_a"], f0["detected_units_b"]) == ("4", "0")
    assert (f1["detected_units_a"], f1["detected_units_b"]) == ("4", "1")
    # どちらも treat で実検出が半分に届かない＝量の比較をしていない（効果は検出の比較）
    assert f0["status"] == f1["status"] == "not_quantified"
    assert f0["log2fc"] == f0["q"] == "" and f0["detection_driven"] == ""
    # presence_p は p・q と同じく有効 4 桁（Fisher の p = 1/35・1/7 を 17 桁の repr で出さない）
    assert (f0["presence_p"], f1["presence_p"]) == ("0.02857", "0.1429")


# ---- RT の窓の中心のずれ（rt_offset_min。D3） ----

def test_rt_offset_min_shifts_target_rt_window_and_enters_the_rule():
    _load_ds()
    early = _target(rt_min=1.0)                                # f5 は RT 1.5（窓 ±0.3 の外）
    plain = _search(targets=[early])
    assert plain["targets"][0]["status"] == "needs_input"
    shifted = _search(targets=[early], rt_offset_min=0.5)
    assert shifted["targets"][0]["status"] == "resolved"
    assert shifted["targets"][0]["selected_feature_id"] == "f5"
    assert shifted["rule"]["rt_offset_min"] == 0.5
    assert shifted["rule"]["targets"][0]["rt_offset_min"] == 0.5
    assert shifted["rule"]["rule_hash"] != plain["rule"]["rule_hash"]
    assert "rt_offset_min" not in plain["rule"]
    [row] = _tsv(shifted["candidates"])
    assert row["delta_rt"] == "0.5"                            # 列は RT − rt_min のまま


def test_rt_offset_min_is_noted_for_window_search_and_refused_when_not_a_number():
    _load_ds()
    # 窓検索では効かないが、誤りにせず効かなかったと notes に書く（C7）
    window = _search(feature_ids=["f1"], rt_offset_min=0.5)
    assert "error" not in window
    assert [r["feature_id"] for r in _tsv(window["features"])] == ["f1"]
    [note] = [n for n in window["notes"] if "目標照合（targets）でないので効かなかった引数" in n]
    assert "rt_offset_min" in note
    for bad in (True, float("inf"), "0.5"):
        for out in (_search(targets=[_target()], rt_offset_min=bad),
                    _search(feature_ids=["f1"], rt_offset_min=bad)):
            assert out["error"]["code"] == "DATASET_BAD_REQUEST"
            assert out["error"]["details"]["field"] == "rt_offset_min"


def test_rt_offset_min_without_any_rt_target_is_dropped_with_a_note():
    """どの目標にも rt_min が無ければ RT の窓が無く効かない。rule に出さず（効いたと読ませない）、notes に書く。
    rule_hash は渡さないときと同じ（最終検証 F2。dataset_claim_evidence の spec の rt_offset_min と同じ扱い）。"""
    _load_ds()
    no_rt = _target(rt_min=None)
    plain = _search(targets=[no_rt], include_statistics=False)
    out = _search(targets=[no_rt], rt_offset_min=0.5, include_statistics=False)
    assert "error" not in out
    assert "rt_offset_min" not in out["rule"]
    assert "rt_offset_min" not in out["rule"]["targets"][0]
    assert out["rule"]["rule_hash"] == plain["rule"]["rule_hash"]
    assert out["targets"] == plain["targets"]
    [note] = [n for n in out["notes"] if "rt_offset_min" in n]
    assert "rt_min が無い" in note and "rule_hash" in note


def test_rt_offset_min_names_the_targets_it_did_not_apply_to():
    _load_ds()
    out = _search(targets=[_target(rt_min=1.0), _target(target_id="c2", rt_min=None)],
                  rt_offset_min=0.5, include_statistics=False)
    assert out["rule"]["rt_offset_min"] == 0.5
    by_id = {t["target_id"]: t for t in out["rule"]["targets"]}
    assert by_id["c1"]["rt_offset_min"] == 0.5 and "rt_offset_min" not in by_id["c2"]
    [note] = [n for n in out["notes"] if "rt_offset_min" in n]
    assert "c2" in note and "c1" not in note
