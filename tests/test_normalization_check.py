"""正規化の確かめ（r2 の 3）。

MTBLS9365 の r2 では、差の向きの多数派が正規化しだいで入れ替わり、PQN の後に内部標準が changed になっても警告が無かった。
内部標準は定量の経路と同じ物を見分けて正規化の係数から外し（行列には残す）、群で動けば比較の要約の先頭（交絡の次）に
出す。比較のたびに、使わなかった正規化（なし・tic・pqn）でも同じ対比を計算し、向きの件数と判定の入れ替わりを返す。
"""
from __future__ import annotations

import json
from types import SimpleNamespace

import numpy as np
import pytest

from metabolomix.analysis.stats import normalization_check as check
from metabolomix.analysis.stats import preprocess as P
from metabolomix.analysis.stats.data import from_dataset, internal_standards_of
from tests.stats_record_helpers import table_rows
from tests.test_stats_results import T_VS_C, _ds, _run
from tests.test_stats_tools_compare import FLAT_OFF, _cmp, _install

FLAT = {"drift": {"mode": "off"},
        "filters": {"blank_ratio": None, "detection": None, "qc_rsd": None, "d_ratio": None}}
LABELED = "PC 15:0-18:1(d7)"


def _normalize_step(prepared):
    return next(s for s in prepared.steps if s["step"] == "normalize")


def test_internal_standards_are_found_the_way_the_quant_path_finds_them():
    ds = SimpleNamespace(
        feature_ids=["1", "2", "3", "4", "5", "6"],
        feature_metadata={"1": {"name": "PC 34:1", "internal_standard_id": 3},   # MS-DIAL が 1 の内部標準を 3 にした
                          "2": {"name": "Cholesterol-d7"},
                          "3": {"name": "X", "internal_standard_id": 3},          # 自分を指すだけでは数えない
                          "4": {"name": "SM d18:1/16:0"},                          # 長鎖塩基の d18:1 は標識でない
                          "5": {"name": "Y"}, "6": {"name": "Z", "internal_standard_id": 6}},
        feature_annotations={"5": {"name": "LPC 18:1(d7)"}},
        quant_state={"normalized": True, "internal_standard_ids": ["4"]})
    assert internal_standards_of(ds) == {"2": "isotope_label", "3": "msdial_internal_standard",
                                         "4": "quant_normalize", "5": "isotope_label"}
    merged = SimpleNamespace(
        feature_ids=["positive:1", "positive:3"],
        feature_metadata={"positive:1": {"internal_standard_id": 3, "origin": {"polarity": "positive"}},
                          "positive:3": {"origin": {"polarity": "positive"}}})
    assert internal_standards_of(merged) == {"positive:3": "msdial_internal_standard"}


def test_internal_standards_are_left_out_of_the_normalization_factors():
    ds = _ds()
    plain = P.preprocess(from_dataset(ds), {**FLAT, "normalize": {"method": "pqn"}})
    assert "internal_standards_excluded" not in _normalize_step(plain)
    ds.feature_metadata["f9"]["name"] = LABELED
    study = from_dataset(ds)
    assert study.internal_standards == {"f9": "isotope_label"}
    prepared = P.preprocess(study, {**FLAT, "normalize": {"method": "pqn"}})
    step = _normalize_step(prepared)
    assert step["internal_standards_excluded"] == ["f9"] and step["factor_features"] == 9
    assert "f9" in prepared.feature_ids and prepared.matrix_id != plain.matrix_id   # 行列には残る
    # 係数は f9 を外した指定と同じ
    by_hand = P.preprocess(from_dataset(ds), {**FLAT, "normalize": {"method": "pqn", "exclude_features": ["f9"]}})
    assert np.allclose(step["factors"], _normalize_step(by_hand)["factors"])
    # 挙げた特徴で割るなら、内部標準でも外さない（内部標準で割る指定）
    own = _normalize_step(P.preprocess(study, {**FLAT, "normalize": {"method": "pqn", "features": ["f9"]}}))
    assert own["factor_features"] == 1 and "internal_standards_excluded" not in own


def test_no_normalization_keeps_the_matrix_and_says_nothing_about_factor_features():
    ds = _ds(n_qc=0)                       # QC が無いので auto は正規化しない
    plain = P.preprocess(from_dataset(ds), {**FLAT, "normalize": {"method": "auto"}})
    ds.feature_metadata["f9"]["name"] = LABELED
    prepared = P.preprocess(from_dataset(ds), {**FLAT, "normalize": {"method": "auto"}})
    step = _normalize_step(prepared)
    assert step["method"] == "none" and "factor_features_ignored" not in step
    assert not any(w.get("code") == "normalization_features_ignored" for w in prepared.warnings)
    assert prepared.matrix_id == plain.matrix_id


def test_variants_redo_only_the_normalization(monkeypatch):
    study = from_dataset(_ds())
    calls = []
    real = P._drift_step
    monkeypatch.setattr(P, "_drift_step", lambda *a, **k: calls.append(1) or real(*a, **k))
    config = {"drift": {"mode": "auto"}, "normalize": {"method": "pqn"}}
    out = P.normalization_variants(study, config, ["none", "tic", "pqn"])
    assert len(calls) == 1                 # ドリフト補正と足切りは 1 回
    for method in ("none", "tic", "pqn"):
        alone = P.preprocess(study, {**config, "normalize": {"method": method}})
        assert out[method].matrix_id == alone.matrix_id
        assert np.array_equal(out[method].log2, alone.log2, equal_nan=True)


def test_sensitivity_counts_directions_and_flips():
    ds = _ds()                             # T 群は f0〜f2 が 4 倍（ほかは同じ）
    spec, prepared, run = _run(ds, [T_VS_C])   # 正規化なし
    rows = run["analyses"][0]["result"]["rows"]
    result = check.sensitivity(from_dataset(ds), spec, prepared, rows)
    assert result["used"] == "none" and result["methods"] == ["none", "tic", "pqn"]
    entry = result["by_contrast"]["T_vs_C"]
    assert (entry["none"]["n_up"], entry["none"]["n_down"]) == (3, 0) and entry["none"]["majority"] == "up"
    # 総和で割ると T の総量の増えた分だけ、変わらない特徴が下がって見える
    assert entry["tic"]["n_down"] > 0 and entry["tic"]["n_gained"] == entry["tic"]["n_down"]
    assert {r["kind"] for r in result["flips"]} <= {"gained", "lost", "reversed"} and result["flips"]
    assert len(result["rows"]) == len(rows)
    assert entry["pqn"]["n_reversed"] == 0


def test_compare_puts_internal_standards_after_confounding_and_reports_sensitivity(tmp_path):
    from metabolomix.tools.stats_tools import dataset_preprocess
    ds = _install(_ds(), tmp_path)
    ds.feature_metadata["f9"]["name"] = LABELED
    for j, name in enumerate(ds.sample_names):
        if name.startswith("T"):
            ds.feature_matrix[9, j] *= 3       # 内部標準が群で動く
    json.loads(dataset_preprocess(**{**FLAT_OFF, "normalize": "pqn"}))
    out = _cmp(reference_group="C", test_group="T")
    keys = list(out)
    assert keys.index("internal_standards") == keys.index("confounding") + 1
    std = out["internal_standards"]
    assert std["n_identified"] == 1 and std["by_basis"] == {"isotope_label": 1}
    assert std["excluded_from_normalization_factors"] == 1 and std["n_moved"] == 1
    assert "warning" in std and std["rows"].splitlines()[1].split("\t")[1] == "f9"
    sens = out["normalization_sensitivity"]
    assert sens["used"] == "pqn" and sens["methods"] == ["pqn", "none", "tic"]
    assert set(sens["by_contrast"]) == {out["contrasts"][0]["contrast_id"]}
    meta, table = table_rows(out, "sensitivity")
    assert meta["used"] == "pqn" and len(table) == 10
    assert {"call_pqn", "log2fc_none", "q_tic", "kind"} <= set(table[0])


def test_compare_without_internal_standards_says_so(tmp_path):
    _install(_ds(), tmp_path)
    out = _cmp(reference_group="C", test_group="T")
    assert out["internal_standards"]["n_identified"] == 0 and "note" in out["internal_standards"]


def test_overview_states_the_internal_standards_and_the_sensitivity(tmp_path):
    from metabolomix.tools.overview_tools import dataset_overview
    _install(_ds(), tmp_path)
    out = json.loads(dataset_overview())
    facts = out["quality"]["facts"]
    assert any("内部標準を見分けられなかった" in f for f in facts)
    assert any("正規化を替えた同じ対比の changed の向き" in f for f in facts)
    assert "sensitivity" in out["record"]["tables"]



def test_moved_standards_named_only_by_a_label_are_called_candidates(tmp_path):
    """PM レビューの 14: 内部標準の表に見分けた根拠と同定の水準を出し、名前の標識だけ（MS/MS の一致なし）の内部標準が
    動いたときは「候補」と弱めて言う。"""
    from metabolomix.tools.stats_tools import dataset_preprocess
    ds = _install(_ds(), tmp_path)
    ds.feature_metadata["f9"]["name"] = LABELED
    for j, name in enumerate(ds.sample_names):
        if name.startswith("T"):
            ds.feature_matrix[9, j] *= 3
    json.loads(dataset_preprocess(**{**FLAT_OFF, "normalize": "pqn"}))
    std = _cmp(reference_group="C", test_group="T")["internal_standards"]
    header = std["rows"].splitlines()[0].split("\t")
    assert header[:5] == ["contrast_id", "feature_id", "name", "basis", "id_evidence"]
    row = dict(zip(header, std["rows"].splitlines()[1].split("\t")))
    assert row["basis"] == "isotope_label" and row["id_evidence"] != "msms_matched"
    assert std["n_moved_candidates"] == 1 and "候補" in std["warning"]


@pytest.mark.parametrize("name,labelled", [
    ("PC 15:0-18:1(d7)", True), ("Phenylalanine-D5", True), ("Leucine (D10)", True),
    ("Uridine-15N2", True), ("Glycine 15N", True), ("Water-18O", True), ("Glucose-13C6", True),
    ("Vitamin D3", False), ("SM d18:1/16:0", False), ("DG 16:0_18:1", False), ("C18OH", False),
])
def test_isotope_labels_cover_uppercase_deuterium_and_nitrogen_and_oxygen(name, labelled):
    from metabolomix.pathway.msp_lipid import has_isotope_label
    assert has_isotope_label(name) is labelled
