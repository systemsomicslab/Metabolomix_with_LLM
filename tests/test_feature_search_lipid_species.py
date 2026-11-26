# tests/test_feature_search_lipid_species.py
"""脂質の種の目標（`lipid_species`。InChIKey が一意に決まらない主張）の照合。

InChIKey の目標の正規化・rule_hash・照合の出力は、この口を足す前の値で固定する
（既存の挙動を変えない。ユーザー判断 2026-10-22）。
"""
import pytest

from metabolomix.analysis.feature_search import (
    classify_identity,
    match_target,
    normalize_targets,
    rule_hash,
    theoretical_mz,
)
from metabolomix.core.atomic_io import DomainError, canonical_hash
from metabolomix.msdial.lipid_identity import lipid_species_of
from tests.test_feature_search import GABA_KEY, MH, _candidate, _dataset, _row, _reasons

PC_FORMULA = "C42H76NO8P"          # PC 34:4
PC_MH = theoretical_mz(PC_FORMULA, "[M+H]+")
PC_KEY = "ABCDEFGHIJKLMN-UHFFFAOYSA-N"


def _species(**extra):
    target = {"target_id": "C1", "lipid_species": "PC 18:3_16:1", "formula": PC_FORMULA,
              "rt_min": 8.4, **extra}
    [normalized] = normalize_targets([target], dataset_polarity="positive")
    return normalized


def _pc(name, **overrides):
    fields = {"chemical_name": name, "inchikey": None, "inchikey_source": "none",
              "exp_mass_to_charge": PC_MH, "theoretical_mass_to_charge": PC_MH, **overrides}
    return _candidate(**fields)


# ---------- 種のレベルの読み ----------

@pytest.mark.parametrize("name, species", [
    ("PC 34:4", "PC 34:4"),
    ("PC 18:3_16:1", "PC 34:4"),
    ("PC 16:1/18:3", "PC 34:4"),
    ("PC 34:4|PC 18:3_16:1", "PC 34:4"),
    ("w/o MS2: PC 18:3_16:1", "PC 34:4"),
    ("PC O-34:1", "PC O-34:1"),
    ("PC P-34:1", "PC O-34:2"),        # GOSLIN の規約: P- はビニルエーテルの二重結合を数えて O- に
    ("PE 16:0_18:1;O", "PE 34:1;O"),
    ("Cer 18:1;O2/16:0", "Cer 34:1;O2"),
])
def test_lipid_species_of_reduces_to_species_level(name, species):
    assert lipid_species_of(name) == species


@pytest.mark.parametrize("name", [None, "", "PC", "Glucose", "Unknown", 34])
def test_lipid_species_of_rejects_coarser_or_unreadable_names(name):
    assert lipid_species_of(name) is None


# ---------- 目標の正規化 ----------

def test_species_target_is_reduced_and_keeps_the_input():
    target = _species()
    assert target["lipid_species"] == "PC 34:4"
    assert target["lipid_species_input"] == "PC 18:3_16:1"
    assert target["inchikey_block"] is None
    assert target["theoretical_mz"]["[M+H]+"] == pytest.approx(PC_MH)


def test_species_rule_hash_ignores_the_molecular_spelling_but_not_the_species():
    assert rule_hash([_species()]) == rule_hash([_species(lipid_species="PC 34:4")])
    assert rule_hash([_species()]) != rule_hash([_species(lipid_species="PC 34:3")])
    assert rule_hash([_species()]) != rule_hash([_species(lipid_species="PC O-34:4")])


@pytest.mark.parametrize("extra, field", [
    ({"inchikey": PC_KEY}, "lipid_species"),          # 排他
    ({"lipid_species": "PC"}, "lipid_species"),        # クラスだけ
    ({"lipid_species": "Glucose"}, "lipid_species"),
    ({"lipid_species": 34}, "lipid_species"),
    ({"lipid_species": ""}, "lipid_species"),
])
def test_invalid_species_targets_name_the_field(extra, field):
    raw = {"target_id": "C1", "lipid_species": "PC 34:4", "formula": PC_FORMULA, **extra}
    with pytest.raises(DomainError) as exc:
        normalize_targets([raw], dataset_polarity="positive")
    assert exc.value.code == "FEATURE_TARGET_INVALID"
    assert exc.value.details == {"target_id": "C1", "field": field}


def test_target_without_any_identifier_still_names_inchikey():
    with pytest.raises(DomainError) as exc:
        normalize_targets([{"target_id": "c1", "formula": "C4H9NO2"}], dataset_polarity="positive")
    assert exc.value.details["field"] == "inchikey"


# ---------- InChIKey の目標は変わらない（変更前の値で固定） ----------
# 値は 2026-11-14 に陽イオンの既定の付加体の層へ [M+CH3OH+H]+・[M+H-2H2O]+ を足した後のもの（A12-T18。
# 足す前は rule_hash 1890f39f…・照合 5ff0be55…。層を戻した計算で一致を確かめてある）。種の目標の追加では
# 変わらないことを縛る。

def test_inchikey_targets_are_byte_identical_to_before():
    [t] = normalize_targets([{"target_id": "c1", "inchikey": GABA_KEY, "formula": "C4H9NO2",
                              "rt_min": 1.2}], dataset_polarity="positive")
    # r2 の 4 で目標の ppm を質量の窓 mz_window（データの較正。較正が無ければ中心 0・幅 10）に替えた
    # （旧 1c44a07e… / 33131cfe…）
    assert sorted(t) == ["adduct_tiers", "applicable", "expected_mz", "formula", "inchikey_block",
                         "mz_window", "name", "polarity", "rt_min", "rt_tol_min", "target_id",
                         "theoretical_mz"]
    assert rule_hash([t]) == "e8cfefaa8e23ded5ef0711389e19d388b854486ec6fd9a49bbbd7c13a7defff4"
    t2 = normalize_targets([{"target_id": "c2", "inchikey": GABA_KEY, "expected_mz": 104.0706,
                             "adduct": "[M+H]+"}], dataset_polarity=None)
    assert rule_hash(t2) == "6797eccdb3aa5a4864e4cb5862b8b9f71e50dc3c4d64293543cde3ca7455c582"


def test_inchikey_matching_output_is_unchanged():
    ds = _dataset({
        "1": {"mz": MH, "rt": 1.2, "candidates": [_candidate()]},
        "2": {"mz": MH, "rt": 1.25, "candidates": [_candidate(inchikey="QWERTYUIOPASDF-UHFFFAOYSA-N")]},
        "3": {"mz": MH, "rt": 1.3},
    })
    [t] = normalize_targets([{"target_id": "c1", "inchikey": GABA_KEY, "formula": "C4H9NO2",
                              "rt_min": 1.2}], dataset_polarity="positive")
    out = match_target(ds, t, max_results=20)
    assert out["status"] == "resolved" and out["selected_feature_id"] == "1"
    assert canonical_hash(out) == PINNED_MATCH_HASH
    # 較正が無ければ窓は中心 0・幅 10 で、照合は前と同じ（ppm_calibrated の列を除けば前の値）
    stripped = {**out, "candidates": [{k: v for k, v in r.items() if k != "ppm_calibrated"}
                                      for r in out["candidates"]]}
    assert canonical_hash(stripped) == "9f4f16e347287e8aa4954efc00ad32fdde7454f3af5be9c6c1d350358752f409"


# r2 の 12 で候補の行に id_evidence を足した（その列を除けば前の値 114bf20c… と同じ）。r2 の 4 で
# ppm_calibrated を足した（その列を除けば 9f4f16e3… と同じ）
PINNED_MATCH_HASH = "2696f0da135459c9b4a8005c533a78b701ab5df0abc5c22a4dfaf545ff27a87e"


# ---------- 種の目標の照合 ----------

def test_molecular_species_candidate_matches_the_species_target():
    ds = _dataset({"1": {"mz": PC_MH, "rt": 8.4, "candidates": [_pc("PC 16:1_18:3")]}})
    out = match_target(ds, _species(), max_results=20)
    row = _row(out, "1")
    assert row["evidence"] == "sme_match" and row["qualified"] is True
    assert row["annotated_name"] == "PC 16:1_18:3"
    assert out["status"] == "resolved" and out["selected_feature_id"] == "1"
    assert out["selected_evidence"] == "sme_match"


def test_species_target_ignores_the_candidates_inchikey():
    # 種の目標は名前で照らす。候補の InChIKey（どの分子種の構造か）は見ない
    ds = _dataset({"1": {"mz": PC_MH, "rt": 8.4,
                         "candidates": [_pc("PC 34:4", inchikey=PC_KEY, inchikey_source="msp")]}})
    out = match_target(ds, _species(), max_results=20)
    assert _row(out, "1")["evidence"] == "sme_match"


def test_other_class_with_the_same_mass_is_contradicted():
    ds = _dataset({"1": {"mz": PC_MH, "rt": 8.4, "candidates": [_pc("PE 37:4")]}})
    out = match_target(ds, _species(), max_results=20)
    row = _row(out, "1")
    assert row["evidence"] == "contradicted" and row["qualified"] is False
    assert _reasons(row) == ["identifier_mismatch"]
    assert out["status"] == "needs_input" and out["reason"] == "no_qualified_candidate"


@pytest.mark.parametrize("name", ["PC O-34:4", "PC 34:3", "PC 34:4;O", "PC 36:4"])
def test_ether_modified_or_other_species_is_not_the_target(name):
    ds = _dataset({"1": {"mz": PC_MH, "rt": 8.4, "candidates": [_pc(name)]}})
    assert _row(match_target(ds, _species(), max_results=20), "1")["evidence"] == "contradicted"


def test_ether_target_matches_ether_and_plasmalogen_spellings():
    target = _species(lipid_species="PC O-34:2")
    assert target["lipid_species"] == "PC O-34:2"
    for name in ("PC O-16:0_18:2", "PC P-34:1"):
        ds = _dataset({"1": {"mz": PC_MH, "rt": 8.4, "candidates": [_pc(name)]}})
        assert _row(match_target(ds, target, max_results=20), "1")["evidence"] == "sme_match", name
    ds = _dataset({"1": {"mz": PC_MH, "rt": 8.4, "candidates": [_pc("PC 34:2")]}})
    assert _row(match_target(ds, target, max_results=20), "1")["evidence"] == "contradicted"


def test_two_features_of_the_species_are_needs_input():
    # 種のレベルでは区別できない 2 つの分子種（RT が近い）を規則は選ばない
    ds = _dataset({
        "1": {"mz": PC_MH, "rt": 8.35, "candidates": [_pc("PC 16:1_18:3")]},
        "2": {"mz": PC_MH, "rt": 8.50, "candidates": [_pc("PC 14:0_20:4")]},
    })
    out = match_target(ds, _species(), max_results=20)
    assert out["status"] == "needs_input" and out["reason"] == "multiple_qualified_candidates"
    assert out["selected_evidence"] == "sme_match" and out["selected_feature_id"] is None
    assert out["counts"]["by_evidence"]["sme_match"] == 2


def test_rank2_species_candidate_is_found():
    ds = _dataset({"1": {"mz": PC_MH, "rt": 8.4,
                         "candidates": [_pc("PE 37:4"), _pc("PC 34:4", rank=2, sme_id="2")]}})
    row = _row(match_target(ds, _species(), max_results=20), "1")
    assert row["evidence"] == "sme_match" and row["sme_rank"] == 2


def test_unreadable_candidate_name_is_unresolved_and_falls_to_sml():
    unreadable = _pc("Unknown")
    sml = {"sml_id": "1", "ambiguous": False, "name": "PC 34:4", "inchikey": None}
    ds = _dataset({"1": {"mz": PC_MH, "rt": 8.4, "candidates": [unreadable], "annotation": sml}})
    row = _row(match_target(ds, _species(), max_results=20), "1")
    assert row["evidence"] == "sml_match"
    assert "sme_identity_unresolved" in _reasons(row)
    # SML が別の種なら矛盾ではなく unannotated（SML は MS1 照合だけ）
    other = dict(sml, name="PE 37:4")
    assert classify_identity([], other, lipid_species="PC 34:4", adduct="[M+H]+") \
        == ("unannotated", [], None)


def test_ambiguous_sml_cannot_be_read_for_species():
    ambiguous = {"ambiguous": True, "sml_ids": ["1", "2"], "name": None, "inchikeys": []}
    assert classify_identity([], ambiguous, lipid_species="PC 34:4", adduct="[M+H]+") \
        == ("unannotated", [], None)


def test_species_identity_still_checks_the_adduct():
    ds = _dataset({"1": {"mz": PC_MH, "rt": 8.4,
                         "candidates": [_pc("PC 34:4", adduct="[M+Na]1+")]}})
    row = _row(match_target(ds, _species(), max_results=20), "1")
    assert row["evidence"] == "contradicted" and _reasons(row) == ["adduct_mismatch"]


def test_classify_identity_needs_exactly_one_identifier():
    with pytest.raises(ValueError):
        classify_identity([], None, adduct="[M+H]+")
    with pytest.raises(ValueError):
        classify_identity([], None, inchikey_block="BTCSSZJGUNDROE", lipid_species="PC 34:4",
                          adduct="[M+H]+")


# ---------- SME の名前は MS/MS の合否と同じ読み方（注記を外す。最終検証 F27） ----------

@pytest.mark.parametrize("name", [
    "PC 34:4; ExampleDB ID-0000", "PC 18:3_16:1; ExampleDB ID-0000", "Phosphatidylcholine 16:1-18:3",
    "low score: PC 34:4; ExampleDB ID-0000",
])
def test_noted_sme_name_is_read_like_the_msms_side(name):
    """MSP の記録名（注記付き）がそのまま SME の名前になる。走査も MS/MS の側（`record_lipid_species`）と同じく
    注記を外して種に読む——読めないとして unannotated に落とすと、MS/MS で同定された特徴が MS1 だけの SML に負ける。"""
    from metabolomix.analysis.msms_rules import name_lipid_species, record_lipid_species

    assert lipid_species_of(name) is None                       # 素の GOSLIN では読めない名前
    assert name_lipid_species(name) == ("PC 34:4", "name_cleaned")
    assert record_lipid_species({"name": name}) == name_lipid_species(name)
    assert classify_identity([_pc(name, adduct="[M+H]1+")], None, lipid_species="PC 34:4",
                             adduct="[M+H]+") == ("sme_match", [], 1)


def test_noted_sme_beats_an_ms1_only_sml_on_another_feature():
    ds = _dataset({
        "1": {"mz": PC_MH, "rt": 8.40, "candidates": [_pc("PC 34:4; ExampleDB ID-0000")],
              "annotation": {"sml_id": "1", "ambiguous": False, "name": "PC 34:4; ExampleDB ID-0000"}},
        "2": {"mz": PC_MH, "rt": 8.45,
              "annotation": {"sml_id": "2", "ambiguous": False, "name": "PC 34:4", "inchikey": None}},
    })
    out = match_target(ds, _species(), max_results=20)
    assert out["status"] == "resolved" and out["selected_feature_id"] == "1"
    assert out["selected_evidence"] == "sme_match"
    assert _row(out, "1")["evidence"] == "sme_match"


def test_noted_sme_of_another_species_is_contradicted():
    ds = _dataset({"1": {"mz": PC_MH, "rt": 8.4, "candidates": [_pc("PE 37:4; ExampleDB ID-0000")]}})
    row = _row(match_target(ds, _species(), max_results=20), "1")
    assert row["evidence"] == "contradicted" and row["qualified"] is False
    assert _reasons(row) == ["identifier_mismatch"]


def test_noted_sml_name_is_read_too():
    sml = {"sml_id": "1", "ambiguous": False, "name": "PE 36:2;O (oxPE)", "inchikey": None}
    assert classify_identity([], sml, lipid_species="PE 36:2;O", adduct="[M+H]+") \
        == ("sml_match", [], None)


def test_isotope_labelled_internal_standard_is_not_read_as_the_species():
    """内部標準（`(d7)`）の SME は、MS/MS の側と同じく種に読まない（評価できない候補として飛ばす）。"""
    from metabolomix.analysis.msms_rules import name_lipid_species

    assert lipid_species_of("PC 15:0_18:1(d7)") == "PC 33:1"     # 素の GOSLIN は標識を落として読む
    assert name_lipid_species("PC 15:0_18:1(d7)") == (None, None)
    assert classify_identity([_pc("PC 15:0_18:1(d7)")], None, lipid_species="PC 33:1",
                             adduct="[M+H]+") == ("unannotated", ["sme_identity_unresolved"], None)


def test_isotope_labelled_species_target_is_refused_not_read_as_the_natural_species():
    """目標の側も候補の側と同じく標識を読む（レビュー V3）。素の GOSLIN は `PC 15:0_18:1(d7)` を PC 33:1 に読むので、
    受けると内部標準の特徴（SME も同じ名前）を「SME の裏付けが無い」unannotated にし、天然の PC 33:1 を探してしまう。
    断って、標識の無い名前か窓検索を案内する。"""
    for name in ("PC 15:0_18:1(d7)", "PC 33:1(d7)", "w/o MS2: PC 15:0_18:1(d7)", "PE 16:0-d31_18:1"):
        raw = {"target_id": "IS", "lipid_species": name, "formula": "C41H73D7NO8P", "rt_min": 8.4}
        with pytest.raises(DomainError) as exc:
            normalize_targets([raw], dataset_polarity="positive")
        assert exc.value.code == "FEATURE_TARGET_INVALID"
        assert exc.value.details == {"target_id": "IS", "field": "lipid_species"}
        assert "標識" in exc.value.message and "窓検索" in exc.value.message
    # 長鎖塩基の d18:1 は標識ではない（`:` が続く）
    [target] = normalize_targets([{"target_id": "SM", "lipid_species": "SM d18:1/16:0", "formula": "C39H79N2O6P"}],
                                 dataset_polarity="positive")
    assert target["lipid_species"] == "SM 34:1;O2"
