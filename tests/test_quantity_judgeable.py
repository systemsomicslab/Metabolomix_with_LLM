"""量を判定できない特徴を量の比較として計算しない（r2 の 1）。

片方の群でほとんど検出されない特徴は、埋め値に支えられた log2fc と q を出さない。当てはめ・事前分布・量の補正の
母集団に入れず、効果は検出の比較（検出の数と Fisher の presence_q）で返す。差の書き出し（契約 v2）・根拠バンドル
（evidence-v4）・比較の要約も同じ値を読む。
"""
from __future__ import annotations

import csv
import json

import numpy as np
from pytest import approx

from metabolomix.analysis import evidence_export, export_contract, identity_evidence, spec_statistics, stats_results
from metabolomix.analysis.dataset_export import export_dataset_result
from metabolomix.analysis.stats.compare import compare
from metabolomix.analysis.stats.preprocess import PreparedMatrix, UnitInfo
from tests.test_compare_consumers import _annotate, _compare, _install
from tests.test_stats_results import _ds

BVA = [{"id": "BvsA", "factor": "group", "reference": "A", "test": "B"}]


def _prepared(log2, groups, detected=None, feature_ids=None) -> PreparedMatrix:
    log2 = np.asarray(log2, dtype=float)
    n, g = log2.shape
    feature_ids = feature_ids or [f"f{j:02d}" for j in range(g)]
    units = [UnitInfo(unit_id=f"u{i:02d}", group=groups[i], batch="b1", subject_id=None,
                      injection_order=None, n_injections=1, sample_ids=[f"u{i:02d}_inj0"],
                      attributes={}) for i in range(n)]
    return PreparedMatrix(
        matrix_id="mx_test", log2=log2, units=units, feature_ids=list(feature_ids),
        detected_units=None if detected is None else np.asarray(detected, bool),
        qc_log2=np.empty((0, g)), qc_ids=[], steps=[], config={}, quant=None,
        dataset_hash=None, subject_source="injection", warnings=[], feature_classes={},
        annotated_features=frozenset())


def _data(seed=0):
    rng = np.random.default_rng(seed)
    x = rng.normal(20.0, 0.3, (12, 20))
    x[6:, 0] += 4.0                   # 埋め値で支えた大きな差（B ではほとんど検出されない）
    x[6:, 1] += 1.5                   # 量で判定できる本物の差
    det = np.ones_like(x, dtype=bool)
    det[6:11, 0] = False              # B では 6 個体中 1 個体だけが実検出
    return x, det, ["A"] * 6 + ["B"] * 6


def _rows(res):
    return {r["feature_id"]: r for r in res["rows"]}


def test_not_judgeable_row_has_no_quantity_and_carries_presence():
    x, det, groups = _data()
    res = compare(_prepared(x, groups, det), factors=["group"], comparisons=BVA)
    r = _rows(res)["f00"]
    assert r["quantity_judgeable"] is False
    assert r["status"] == "not_quantified" and r["reason"] == "quantity_not_judgeable"
    assert r["effect_kind"] == "presence"
    for key in ("log2fc", "se", "ci_low", "ci_high", "statistic", "df", "p", "q",
                "mean_reference", "mean_test"):
        assert r[key] is None, key
    assert (r["detected_reference"], r["n_units_reference"]) == (6, 6)
    assert (r["detected_test"], r["n_units_test"]) == (1, 6)
    assert r["presence_p"] == approx(spec_statistics.detection_fisher_p(6, 6, 1, 6))
    assert r["presence_verdict"] in ("changed", "inconclusive")
    assert r["verdict"] == "inconclusive" and r["verdict_reason"] == "quantity_not_judgeable"
    judgeable = _rows(res)["f01"]
    assert judgeable["effect_kind"] == "quantity" and judgeable["verdict"] == "changed"
    assert res["bh_population"]["n_by_contrast"] == {"BvsA": 19}
    assert res["bh_population"]["n_not_judgeable_by_contrast"] == {"BvsA": 1}


def test_not_judgeable_feature_does_not_move_the_others():
    """当てはめ（事前分布）にも補正の母集団にも入れない＝その特徴を除いた行列と同じ数字になる。"""
    x, det, groups = _data()
    with_it = _rows(compare(_prepared(x, groups, det), factors=["group"], comparisons=BVA))
    keep = list(range(1, x.shape[1]))
    without = _rows(compare(_prepared(x[:, keep], groups, det[:, keep],
                                      feature_ids=[f"f{j:02d}" for j in keep]),
                            factors=["group"], comparisons=BVA))
    for fid, row in without.items():
        assert with_it[fid]["p"] == approx(row["p"], rel=1e-12)
        assert with_it[fid]["q"] == approx(row["q"], rel=1e-12)


def test_presence_is_corrected_in_its_own_population():
    x, det, groups = _data()
    det[6:, 2] = False                # もう 1 つ、B で全く検出されない特徴
    res = compare(_prepared(x, groups, det), factors=["group"], comparisons=BVA)
    rows = _rows(res)
    ps = [r["presence_p"] for r in res["rows"]]
    assert all(p is not None for p in ps)
    assert rows["f02"]["presence_q"] <= rows["f00"]["presence_q"]
    assert rows["f02"]["presence_verdict"] == (
        "changed" if rows["f02"]["presence_q"] <= 0.05 else "inconclusive")


def test_no_detected_mask_keeps_quantity_for_all():
    x, _, groups = _data()
    res = compare(_prepared(x, groups), factors=["group"], comparisons=BVA)
    r = _rows(res)["f00"]
    assert r["quantity_judgeable"] is None and r["status"] == "tested"
    assert r["effect_kind"] == "quantity" and r["presence_verdict"] is None
    assert res["bh_population"]["n_not_judgeable_by_contrast"] == {"BvsA": 0}


def _absent_in_t(tmp_path):
    """f3 が T 群で一度も実検出されない（値は埋め値）データセットを対話のセッションに置く。"""
    ds = _install(_annotate(_ds(per_group=6)), tmp_path)
    for j, name in enumerate(ds.sample_names):
        if name.startswith("T"):
            ds.detected_mask[3, j] = False
            ds.feature_matrix[3, j] *= 8        # 埋め値が大きな差を作る
    return ds


def test_compare_summary_counts_reasons_and_lists_presence(tmp_path):
    _absent_in_t(tmp_path)
    out = _compare(reference_group="C", test_group="T")
    contrast = out["contrasts"][0]
    assert contrast["verdict_reasons"]["quantity_not_judgeable"] == 1
    assert contrast["presence"]["n_presence_only"] == 1
    assert out["bh_population"]["n_not_judgeable_by_contrast"] == {contrast["contrast_id"]: 1}
    assert "f3" not in out["top"]
    header, *lines = out["presence_top"].splitlines()
    assert header.split("\t") == ["contrast_id", "feature_id", "name", "id_evidence", "detected_ref",
                                   "detected_test", "presence_p", "presence_q"]
    row = dict(zip(header.split("\t"), lines[0].split("\t")))
    assert row["feature_id"] == "f3" and row["detected_ref"] == "6/6" and row["detected_test"] == "0/6"


def test_export_and_bundle_blank_the_quantity_of_not_judgeable_rows(tmp_path):
    ds = _absent_in_t(tmp_path)
    _compare(reference_group="C", test_group="T")
    path = tmp_path / "out.tsv"
    export_dataset_result(ds, ds.last_differential, path)
    lines = path.read_text(encoding="utf-8").splitlines()
    meta = [line for line in lines if line.startswith("#")]
    body = [line.split("\t") for line in lines if not line.startswith("#")]
    assert body[0] == export_contract.EXPORT_COLUMNS
    rows = {r[0]: dict(zip(body[0], r)) for r in body[1:]}
    absent = rows["f3"]
    assert absent["quantity_judgeable"] == "false" and absent["significant"] == "false"
    for key in ("log2fc", "p_value", "q_value", "mean_a", "mean_b"):
        assert absent[key] == "", key
    assert (absent["detected_a"], absent["n_a"], absent["detected_b"], absent["n_b"]) == ("6", "6", "0", "6")
    assert rows["f0"]["quantity_judgeable"] == "true" and rows["f0"]["log2fc"] != ""
    assert any(line.startswith("# detection_available = true") and "n_quantity_not_judgeable = 1" in line
               for line in meta)
    two = stats_results.as_two_group(ds.last_differential)
    view = next(r for r in two["results"] if r["feature"] == "f3")
    assert view["effect_kind"] == "presence" and view["log2fc"] is None and view["q"] is None

    bundle = tmp_path / "bundle"
    evidence_export.export_dataset_evidence(ds, ds.last_differential, bundle, polarity="positive")
    with (bundle / "features.tsv").open(encoding="utf-8", newline="") as stream:
        features = {r["feature_id"]: r for r in csv.DictReader(stream, delimiter="\t")}
    assert features["f3"]["quantity_judgeable"] == "false" and features["f3"]["log2fc"] == ""
    assert (features["f3"]["detected_a"], features["f3"]["detected_b"]) == ("6", "0")
    manifest = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["contract_version"] == 4 and manifest["exporter"]["version"] == "evidence-v4"


def test_contract_v2_keeps_v1_columns_in_order():
    assert export_contract.CONTRACT_VERSION == 2
    assert export_contract.EXPORT_COLUMNS[:15] == export_contract.V1_COLUMNS
    assert export_contract.EXPORT_COLUMNS[15:] == ["id_evidence", "quantity_judgeable", "detected_a",
                                                   "detected_b", "n_a", "n_b"]


# --- 同定の証拠の水準 -------------------------------------------------------------------

class _DS:
    def __init__(self, annotations=None, metadata=None, candidates=None):
        self.feature_annotations = annotations or {}
        self.feature_metadata = metadata or {}
        self.feature_candidates = candidates or {}
        self.feature_ids = sorted(set(self.feature_annotations) | set(self.feature_metadata))


def test_flags_decide_before_markers_and_plain_lipid_names():
    ds = _DS(annotations={
        "1": {"name": "PC 34:1", "spectrum_matched": True, "ms2_presence": True},
        # 脂質（LBM）は弱い一致でも名前に印を付けない（r2 の MTBLS6965）
        "2": {"name": "Cer 12:1;O3/18:2(2OH)", "spectrum_matched": False, "ms2_presence": True},
        "3": {"name": "Hex2Cer 16:1;O2/32:4", "spectrum_matched": False, "ms2_presence": False},
        "4": {"name": "low score: Choline"},
        "5": {"name": "no MS2: Betaine"},
        "6": {"name": "w/o MS2: Glucose"},
        "7": {"name": "Alanine"},
        "8": {"name": None},
    }, candidates={"1": [{}], "2": [{}]})
    assert [identity_evidence.id_evidence(ds, f) for f in "12345678"] == [
        "msms_matched", "msms_low_score", "ms1_only", "msms_low_score", "ms1_only", "ms1_only",
        "ms1_only", "unannotated"]
    assert identity_evidence.feature_evidence(ds, "4")["name"] == "Choline"
    assert identity_evidence.id_evidence(ds, "3", curated={"name": "X"}) == "curated"


def test_an_inchikey_without_a_name_is_an_identification():
    ds = _DS(metadata={"1": {"inchikey": "K1"}, "2": {}},
             annotations={"3": {"inchikey": "K3"}, "4": {"inchikey": "K4", "ambiguous": True}},
             candidates={"5": [{"rank": 1, "inchikey": "K5"}]})
    evidence = {f: identity_evidence.feature_evidence(ds, f) for f in "12345"}
    assert evidence["1"] == {"level": "ms1_only", "name": None, "source": "inchikey_only"}
    assert evidence["2"]["level"] == "unannotated"
    assert evidence["3"]["level"] == "ms1_only"
    assert evidence["4"]["level"] == "unannotated"      # 曖昧な SML の InChIKey は同定にしない（書き出しも読まない）
    assert evidence["5"] == {"level": "msms_matched", "name": None, "source": "sme"}


def test_every_exported_row_has_an_id_evidence(tmp_path):
    ds = _absent_in_t(tmp_path)
    ds.feature_metadata["f0"].pop("name", None)          # 名前の無い、InChIKey だけの同定
    ds.feature_annotations = {}
    _compare(reference_group="C", test_group="T")
    path = tmp_path / "out.tsv"
    export_dataset_result(ds, ds.last_differential, path)
    body = [line.split("\t") for line in path.read_text(encoding="utf-8").splitlines()
            if not line.startswith("#")]
    rows = {r[0]: dict(zip(body[0], r)) for r in body[1:]}
    assert rows and all(r["id_evidence"] in identity_evidence.CONTRACT_LEVELS for r in rows.values())
    assert rows["f0"]["id_evidence"] == "ms1_only" and rows["f0"]["name"] == ""


def test_sme_without_flags_or_marker_reads_as_msms_matched():
    ds = _DS(metadata={"1": {"name": "Choline", "mz": 104.107, "rt": 1.2}}, candidates={"1": [{}]})
    assert identity_evidence.feature_evidence(ds, "1") == {
        "level": "msms_matched", "name": "Choline", "source": "sme"}


def test_display_name_marks_weak_candidates():
    ds = _DS(annotations={"1": {"name": "no MS2: Betaine"}, "2": {"name": "PC 34:1",
                                                                  "spectrum_matched": True}},
             metadata={"1": {"mz": 118.08634, "rt": 1.234}, "2": {"name": "PC 34:1"}})
    assert identity_evidence.display_name(ds, "1") == "118.0863@1.23（候補 Betaine、MS1 のみ）"
    assert identity_evidence.display_name(ds, "2") == "PC 34:1"
    assert identity_evidence.level_counts(ds)["ms1_only"] == 1


def test_without_detection_both_exports_declare_it(tmp_path):
    """契約の追記（2026-11-26。massbank-context と合意）: 検出の情報が無いデータでは quantity_judgeable と
    detected_a / detected_b を空にし、差の書き出しはメタ行 `detection_available = false`、根拠バンドルは
    `population.detection_unavailable_reason`（空でない値）で宣言する。n_a / n_b は書く。"""
    ds = _install(_annotate(_ds(per_group=6)), tmp_path)
    ds.detected_mask = None                 # .arf を伴わない mzTab-M と同じ: 検出の情報が無い
    _compare(reference_group="C", test_group="T")
    path = tmp_path / "out.tsv"
    export_dataset_result(ds, ds.last_differential, path)
    lines = path.read_text(encoding="utf-8").splitlines()
    meta = [line for line in lines if line.startswith("#")]
    body = [line.split("\t") for line in lines if not line.startswith("#")]
    rows = [dict(zip(body[0], r)) for r in body[1:]]
    assert rows
    assert any(line.startswith("# detection_available = false") for line in meta)
    for row in rows:
        assert (row["quantity_judgeable"], row["detected_a"], row["detected_b"]) == ("", "", "")
        assert row["n_a"] == "6" and row["n_b"] == "6"
        assert row["log2fc"] != ""          # 量は比べている（未判定として読む）

    bundle = tmp_path / "bundle"
    evidence_export.export_dataset_evidence(ds, ds.last_differential, bundle, polarity="positive")
    manifest = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["population"]["detection_unavailable_reason"]
    with (bundle / "features.tsv").open(encoding="utf-8", newline="") as stream:
        features = list(csv.DictReader(stream, delimiter="\t"))
    assert features
    for row in features:
        assert (row["quantity_judgeable"], row["detected_a"], row["detected_b"]) == ("", "", "")
        assert row["n_a"] == "6" and row["n_b"] == "6"


def test_bundle_declares_missing_detection_even_when_the_mask_is_usable(tmp_path, monkeypatch):
    """行の quantity_judgeable が空なら、検出の表（intensities の detected）が使えても宣言する（宣言の無い空を作らない）。"""
    ds = _install(_annotate(_ds(per_group=6)), tmp_path)
    _compare(reference_group="C", test_group="T")
    record = ds.last_differential
    view = stats_results.as_two_group(record)
    for row in view["results"]:
        row["quantity_judgeable"] = None     # 比較の行列が検出を持たなかった（外部の行列など）
    monkeypatch.setattr(evidence_export, "as_two_group", lambda *a, **k: view)
    evidence_export.export_dataset_evidence(ds, record, tmp_path / "b", polarity="positive")
    manifest = json.loads((tmp_path / "b" / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["population"]["detection_unavailable_reason"] == "detection_not_in_matrix"
