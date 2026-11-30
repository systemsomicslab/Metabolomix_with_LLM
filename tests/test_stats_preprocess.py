"""stats.preprocess: 選択・バッチ別ドリフト補正・同時の足切り・正規化・log2・個体でのまとめ。"""
import copy
from dataclasses import replace

import numpy as np
import pytest

from metabolomix.analysis.stats import preprocess as P
from metabolomix.analysis.stats.data import QuantState, SampleInfo, StudyData
from metabolomix.core.atomic_io import DomainError

OFF_FILTERS = {"blank_ratio": None, "detection": None, "qc_rsd": None, "d_ratio": None}


def _study(values, rows, *, detected=None, quant=None, feature_ids=None, dataset_hash="h"):
    """rows: (sample_id, role, group, batch, order, subject) のタプル列。"""
    values = np.asarray(values, dtype=float)
    samples = [SampleInfo(sample_id=r[0], role=r[1], group=r[2], batch=r[3],
                          injection_order=r[4], subject_id=r[5],
                          include=(r[6] if len(r) > 6 else True),
                          attributes=(r[7] if len(r) > 7 else {}))
               for r in rows]
    fids = feature_ids or [f"f{j}" for j in range(values.shape[1])]
    return StudyData(values=values, detected=None if detected is None else np.asarray(detected, bool),
                     sample_ids=[s.sample_id for s in samples], feature_ids=fids,
                     samples=samples, quant=quant, dataset_hash=dataset_hash)


def _simple(n_feat=3, *, with_qc=True, quant=None, detected=None):
    rng = np.random.default_rng(0)
    rows = [(f"a{i}", "sample", "G1", None, None, None) for i in range(3)]
    rows += [(f"b{i}", "sample", "G2", None, None, None) for i in range(3)]
    if with_qc:
        rows += [(f"q{i}", "qc", None, None, None, None) for i in range(3)]
    values = 1000.0 * (1 + 0.05 * rng.standard_normal((len(rows), n_feat)))
    return _study(values, rows, quant=quant, detected=detected)


def _step(prep, name):
    return next(s for s in prep.steps if s["step"] == name)


# --- 設定 -------------------------------------------------------------------

def test_config_defaults_merge_and_reject_unknown():
    cfg = P.normalize_preprocess_config(None)
    assert cfg == P.PREPROCESS_DEFAULTS and cfg is not P.PREPROCESS_DEFAULTS
    cfg = P.normalize_preprocess_config({"drift": {"span": 0.5}, "filters": {"qc_rsd": None}})
    assert cfg["drift"] == {"mode": "auto", "span": 0.5, "min_qc_per_batch": 4}
    assert cfg["filters"]["qc_rsd"] is None and cfg["filters"]["d_ratio"] == {"max": 0.5}
    for bad in ({"nope": 1}, {"drift": {"nope": 1}}, {"filters": {"qc_rsd": {"min": 1}}},
                {"drift": {"mode": "maybe"}}, {"normalize": {"method": "zscore"}},
                {"filters": {"qc_rsd": {"max": "high"}}}, {"drift": {"span": True}},
                {"collapse_replicates": "yes"}, {"filters": {"detection": {"by": "batch"}}}):
        with pytest.raises(DomainError) as e:
            P.normalize_preprocess_config(bad)
        assert e.value.code == "PREPROCESS_CONFIG_INVALID"


# --- 段の並び ---------------------------------------------------------------

def test_step_order_is_select_drift_filter_normalize_log_collapse():
    prep = P.preprocess(_simple(), {})
    assert [s["step"] for s in prep.steps] == ["select", "drift", "filter", "normalize", "log2", "collapse"]
    assert all(s["status"] in ("applied", "skipped") for s in prep.steps)
    assert all("reason" in s for s in prep.steps if s["status"] == "skipped")


def test_select_drops_excluded_and_other_roles():
    rows = [("a", "sample", "G1", None, None, None), ("b", "sample", "G1", None, None, None, False),
            ("c", "sample", "G2", None, None, None), ("d", "sample", "G2", None, None, None),
            ("s", "standard", None, None, None, None), ("e", "sample", "G1", None, None, None)]
    prep = P.preprocess(_study(np.full((6, 2), 10.0), rows), {"filters": OFF_FILTERS})
    sel = _step(prep, "select")
    assert [u.unit_id for u in prep.units] == ["a", "c", "d", "e"]
    assert sel["excluded_by_include"] == ["b"] and sel["excluded_by_role"] == {"standard": ["s"]}


# --- ドリフト ---------------------------------------------------------------

def _drift_study(*, b2_not_interspersed=False, quant=None, qc_step=3, noisy=False):
    """2 バッチ × 16 注入。QC は qc_step ごと。B1 は上向き・B2 は下向きの線形ドリフトで水準も違う。

    noisy=True で 3 つ目の特徴（非線形のドリフト × 決まった揺れ）を足す。補正後の QC 中央値は
    補正前の中央値と変わるので、水準合わせが補正前の中央値を使うと揃わない。
    """
    rows, vals = [], []
    for batch, start, base, slope in (("B1", 1, 1000.0, 0.03), ("B2", 17, 3000.0, -0.02)):
        for o in range(start, start + 16):
            is_qc = (o - start) % qc_step == 0 and not (batch == "B2" and b2_not_interspersed)
            group = None if is_qc else ("G1" if o % 2 else "G2")
            rows.append((f"{batch}_{o}", "qc" if is_qc else "sample", group, batch, float(o), None))
            t = o - start
            row = [base * (1 + slope * t), 2 * base * (1 + slope * t)]
            if noisy:
                row.append(base * (1 + 0.004 * slope * t * t) * (1 + 0.15 * np.sin(1.3 * o)))
            vals.append(row)
    if b2_not_interspersed:
        # QC を挟まない配置: B2 の QC を試料より前の注入順に置く
        for k in range(6):
            rows.append((f"B2_0.{k + 1}", "qc", None, "B2", 0.1 * (k + 1), None))
            vals.append([3000.0, 6000.0])
    return _study(vals, rows, quant=quant)


def _with_rows(study, extra):
    """extra: ((sample_id, role, group, batch, order, subject), values) の列を足した写し。"""
    rows = [(s.sample_id, s.role, s.group, s.batch, s.injection_order, s.subject_id) for s in study.samples]
    rows += [r for r, _ in extra]
    values = np.vstack([study.values] + [np.asarray(v, float)[None, :] for _, v in extra])
    return _study(values, rows, quant=study.quant)


def _raw_bio_log2(study):
    keep = [i for i, s in enumerate(study.samples) if s.role == "sample"]
    return np.log2(study.values[keep])


def test_drift_is_corrected_per_batch_then_levels_aligned():
    prep = P.preprocess(_drift_study(noisy=True),
                        {"filters": OFF_FILTERS, "normalize": {"method": "none"}})
    drift = _step(prep, "drift")
    assert drift["status"] == "applied" and drift["batches"] == ["B1", "B2"]
    assert drift["corrected_features"] == 3 and drift["uncorrected_features"] == 0
    qc_batch = [i.split("_")[0] for i in prep.qc_ids]
    orders = np.array([float(i.split("_")[1]) for i in prep.qc_ids])
    medians = []
    for b in ("B1", "B2"):
        rows = [k for k, x in enumerate(qc_batch) if x == b]
        for j in range(2):          # 線形のドリフトは局所線形の LOESS で消える
            y = prep.qc_log2[rows, j]
            assert abs(np.polyfit(orders[rows], y, 1)[0]) < 1e-9
        medians.append(np.median(2 ** prep.qc_log2[rows], axis=0))
    # 補正後の QC 中央値で水準を合わせるので、非線形・揺れのある特徴でも中央値が揃う
    assert medians[0] == pytest.approx(medians[1], rel=1e-9)
    assert np.nanstd(prep.log2[:, 0]) < 1e-9


def test_drift_skipped_when_qc_not_interspersed_in_a_batch():
    study = _drift_study(b2_not_interspersed=True)
    prep = P.preprocess(study, {"filters": OFF_FILTERS})
    drift = _step(prep, "drift")
    assert drift["status"] == "skipped" and drift["reason"] == "qc_not_interspersed:B2"
    with pytest.raises(DomainError) as e:
        P.preprocess(study, {"filters": OFF_FILTERS, "drift": {"mode": "on"}})
    assert e.value.code == "PREPROCESS_PRECONDITION"


def test_drift_skipped_reasons_no_order_and_too_few_qc():
    prep = P.preprocess(_simple(), {})
    assert _step(prep, "drift")["reason"] == "no_injection_order"
    prep = P.preprocess(_drift_study(), {"filters": OFF_FILTERS, "drift": {"min_qc_per_batch": 7}})
    assert _step(prep, "drift")["reasons"] == ["too_few_qc:B1", "too_few_qc:B2"]


def test_drift_requires_enough_qc_for_the_loess_span():
    """span 0.75 × 4 QC → 近傍 3（statsmodels は等間隔の QC で NaN を返す）→ 全体を飛ばし、値は触らない。"""
    cfg = {"filters": OFF_FILTERS, "normalize": {"method": "none"}}
    study = _drift_study(qc_step=5)                     # 各バッチ 4 QC
    prep = P.preprocess(study, cfg)
    drift = _step(prep, "drift")
    assert drift["status"] == "skipped"
    assert drift["reasons"] == ["too_few_qc_for_span:B1", "too_few_qc_for_span:B2"]
    assert np.array_equal(prep.log2, _raw_bio_log2(study))
    with pytest.raises(DomainError) as e:
        P.preprocess(study, {**cfg, "drift": {"mode": "on"}})
    assert e.value.code == "PREPROCESS_PRECONDITION"
    # 各バッチ 6 QC（近傍 4）なら補正する
    prep6 = P.preprocess(_drift_study(qc_step=3), cfg)
    assert _step(prep6, "drift")["status"] == "applied"
    assert np.nanstd(prep6.log2[:, 0]) < 1e-9


def test_drift_skipped_when_every_feature_fit_is_invalid_in_a_batch():
    # B2 の下向きのドリフトを遠い注入順のブランクへ外挿すると当てはめが負になる
    study = _with_rows(_drift_study(), [(("blank_far", "blank", None, "B2", 200.0, None), [10.0, 10.0])])
    cfg = {"filters": OFF_FILTERS, "normalize": {"method": "none"}}
    prep = P.preprocess(study, cfg)
    drift = _step(prep, "drift")
    assert drift["status"] == "skipped" and drift["reason"] == "fit_invalid:B2"
    assert drift["uncorrected_fit_invalid"] == {"B1": 0, "B2": 2}
    assert np.array_equal(prep.log2, _raw_bio_log2(study))
    with pytest.raises(DomainError) as e:
        P.preprocess(study, {**cfg, "drift": {"mode": "on"}})
    assert e.value.code == "PREPROCESS_PRECONDITION"


def test_feature_not_correctable_in_one_batch_is_left_uncorrected_everywhere():
    study = _drift_study()
    b2_qc = [i for i, s in enumerate(study.samples) if s.role == "qc" and s.batch == "B2"]
    study.values[b2_qc[:3], 1] = np.nan                 # f1: B2 の有限 QC が 3 本 < 4
    prep = P.preprocess(study, {"filters": OFF_FILTERS, "normalize": {"method": "none"}})
    drift = _step(prep, "drift")
    assert drift["status"] == "applied"
    assert drift["corrected_features"] == 1 and drift["uncorrected_features"] == 1
    assert drift["uncorrected_too_few_qc"] == {"B1": 0, "B2": 1}
    assert np.array_equal(prep.log2[:, 1], _raw_bio_log2(study)[:, 1])   # B1 でも触らない
    assert np.nanstd(prep.log2[:, 0]) < 1e-9


def test_drift_skipped_when_no_feature_is_correctable_in_all_batches():
    study = _drift_study()
    qc = {b: [i for i, s in enumerate(study.samples) if s.role == "qc" and s.batch == b]
          for b in ("B1", "B2")}
    study.values[qc["B1"][:3], 1] = np.nan              # f1 は B1 で、f0 は B2 で補正できない
    study.values[qc["B2"][:3], 0] = np.nan
    cfg = {"filters": OFF_FILTERS, "normalize": {"method": "none"}}
    prep = P.preprocess(study, cfg)
    drift = _step(prep, "drift")
    assert drift["status"] == "skipped" and drift["reason"] == "no_feature_correctable_in_all_batches"
    assert drift["uncorrected_too_few_qc"] == {"B1": 1, "B2": 1}
    assert np.array_equal(prep.log2, _raw_bio_log2(study))
    with pytest.raises(DomainError) as e:
        P.preprocess(study, {**cfg, "drift": {"mode": "on"}})
    assert e.value.code == "PREPROCESS_PRECONDITION"


def test_drift_records_rows_not_corrected():
    study = _with_rows(_drift_study(), [
        (("blank_nobatch", "blank", None, None, 5.5, None), [10.0, 10.0]),
        (("blank_noorder", "blank", None, "B1", None, None), [10.0, 10.0])])
    prep = P.preprocess(study, {"filters": OFF_FILTERS})
    drift = _step(prep, "drift")
    assert drift["status"] == "applied"
    assert drift["rows_not_corrected"] == [
        {"sample_id": "blank_nobatch", "reason": "batch_without_sample_or_qc"},
        {"sample_id": "blank_noorder", "reason": "no_injection_order"}]


def _warning(prep, code):
    return next((w for w in prep.warnings if w["code"] == code), None)


def test_is_normalized_with_qc_and_auto_drift_computes_off_and_says_so():
    """C3: 換算済み・QC あり・drift=auto は尋ねない。補正せずに計算し、理由と drift=on の選択肢を返す。"""
    quant = QuantState(normalized=True, method="internal_standard", unit="pmol")
    study = _drift_study(quant=quant)
    prep = P.preprocess(study, {"filters": OFF_FILTERS})
    assert isinstance(prep, P.PreparedMatrix)
    drift = _step(prep, "drift")
    assert drift["status"] == "skipped" and drift["reason"] == "quant_normalized"
    assert drift["rerun_with"] == {"preprocess.drift.mode": "on"}
    assert np.array_equal(prep.log2, _raw_bio_log2(study))      # 値は補正していない
    note = _warning(prep, "drift_not_applied_by_default")
    assert note["reasons"] == ["quant_normalized"]
    assert note["suggestion"] == {"preprocess.drift.mode": "on"} and "drift_mode" in note["message"]
    # 明示すれば補正する（注意は出ない）
    on = P.preprocess(_drift_study(quant=quant), {"drift": {"mode": "on"}, "filters": OFF_FILTERS})
    assert _step(on, "drift")["status"] == "applied"
    assert _warning(on, "drift_not_applied_by_default") is None


def test_auto_drift_never_holds_when_correction_is_impossible_anyway():
    """補正の条件を満たさないなら、その理由だけを返す（drift=on を勧めない）。"""
    quant = QuantState(normalized=True, method="internal_standard", unit="pmol")
    study = _drift_study(quant=quant, qc_step=5)                     # 各バッチ 4 QC（近傍が足りない）
    prep = P.preprocess(study, {"filters": OFF_FILTERS})
    drift = _step(prep, "drift")
    assert drift["reason"] == "too_few_qc_for_span:B1" and "rerun_with" not in drift
    assert _warning(prep, "drift_not_applied_by_default") is None
    no_order = P.preprocess(_simple(quant=quant), {})
    assert _step(no_order, "drift")["reason"] == "no_injection_order"
    assert _warning(no_order, "drift_not_applied_by_default") is None


def _file_order(study):
    """生体・QC の注入順に `injection_order_may_be_file_order` を立てた写し（MS-DIAL の既定の順）。"""
    study.samples = [replace(s, injection_order_source="mddata", injection_order_may_be_file_order=True)
                     for s in study.samples]
    return study


def test_auto_drift_holds_when_order_may_be_file_order_and_on_still_corrects():
    """A6: 注入順が MS-DIAL の既定かもしれないなら auto は補正しない。on は補正し、注意は残す。"""
    cfg = {"filters": OFF_FILTERS, "normalize": {"method": "none"}}
    prep = P.preprocess(_file_order(_drift_study()), cfg)
    drift = _step(prep, "drift")
    assert drift["status"] == "skipped" and drift["reason"] == "injection_order_may_be_file_order"
    assert _warning(prep, "drift_not_applied_by_default")["reasons"] == ["injection_order_may_be_file_order"]
    flag = _warning(prep, "injection_order_may_be_file_order")
    assert flag["n_samples"] == 32 and "MS-DIAL" in flag["message"]
    assert all(u.injection_order_may_be_file_order and u.injection_order_source == "mddata"
               for u in prep.units)
    # 止めた事情は matrix_id に入る（同じ設定で補正した行列と ID が食い違わない）
    assert prep.matrix_id != P.preprocess(_drift_study(), cfg).matrix_id
    on = P.preprocess(_file_order(_drift_study()), {**cfg, "drift": {"mode": "on"}})
    assert _step(on, "drift")["status"] == "applied"
    assert _warning(on, "injection_order_may_be_file_order") is not None
    assert _warning(on, "drift_not_applied_by_default") is None


def test_unflagged_order_keeps_the_matrix_id_and_has_no_order_warning():
    prep = P.preprocess(_drift_study(), {"filters": OFF_FILTERS})
    assert _step(prep, "drift")["status"] == "applied"
    assert _warning(prep, "injection_order_may_be_file_order") is None
    assert all(not u.injection_order_may_be_file_order for u in prep.units)


# --- LOESS の次数（E10-T21b） ------------------------------------------------

def test_local_poly_degree_one_matches_statsmodels_lowess():
    from statsmodels.nonparametric.smoothers_lowess import lowess
    rng = np.random.default_rng(7)
    for trial in range(40):
        n = int(rng.integers(5, 25))
        x = (np.arange(1, n + 1) * 3.0 if trial % 2
             else np.sort(rng.choice(np.arange(1, 300), n, replace=False)).astype(float))
        y = rng.lognormal(10, 0.3, n)
        xv = np.concatenate([np.sort(rng.uniform(x.min(), x.max(), 15)), x])
        span = float(rng.uniform(0.4, 1.0))
        ref = lowess(y, x, frac=span, it=0, delta=0.0, xvals=xv)
        ours = P._local_poly(x, y, xv, span, 1)
        assert np.array_equal(np.isfinite(ref), np.isfinite(ours))
        ok = np.isfinite(ref)
        np.testing.assert_allclose(ours[ok], ref[ok], rtol=1e-7)


def _quadratic_drift_study():
    """1 バッチ × 31 注入。QC は 3 つおき（11 本）。全試料が同じ 2 次のドリフト（中ほどで最大）。"""
    rows, vals = [], []
    for o in range(1, 32):
        is_qc = (o - 1) % 3 == 0
        rows.append((f"s{o}", "qc" if is_qc else "sample", None if is_qc else ("G1" if o % 2 else "G2"),
                     "B1", float(o), None))
        vals.append([1000.0 * (1 + 0.004 * (o - 1) * (31 - o))])
    return _study(vals, rows)


def test_loess_degree_two_removes_quadratic_drift_better_than_linear():
    cfg = {"filters": OFF_FILTERS, "normalize": {"method": "none"}}
    lin = P.preprocess(_quadratic_drift_study(), cfg)
    quad = P.preprocess(_quadratic_drift_study(), {**cfg, "drift": {"loess_degree": 2}})
    assert _step(quad, "drift")["status"] == "applied" and _step(quad, "drift")["loess_degree"] == 2
    assert _step(lin, "drift")["loess_degree"] == 1
    assert np.nanstd(quad.log2[:, 0]) < 1e-9                      # 局所 2 次は 2 次のドリフトを消す
    assert np.nanstd(lin.log2[:, 0]) > 10 * np.nanstd(quad.log2[:, 0])


def test_loess_degree_config_is_optional_and_validated():
    assert "loess_degree" not in P.normalize_preprocess_config({"drift": {"loess_degree": 1}})["drift"]
    assert P.normalize_preprocess_config({"drift": {"loess_degree": 2}})["drift"]["loess_degree"] == 2
    for bad in (3, 0, True, "2", 1.5):
        with pytest.raises(DomainError) as e:
            P.normalize_preprocess_config({"drift": {"loess_degree": bad}})
        assert e.value.code == "PREPROCESS_CONFIG_INVALID" and e.value.details["field"] == "drift.loess_degree"
    # 既定の 1 を書いても書かなくても同じ matrix_id、2 は別の ID
    a = P.preprocess(_drift_study(), {"filters": OFF_FILTERS}).matrix_id
    assert a == P.preprocess(_drift_study(), {"filters": OFF_FILTERS, "drift": {"loess_degree": 1}}).matrix_id
    assert a != P.preprocess(_drift_study(), {"filters": OFF_FILTERS, "drift": {"loess_degree": 2}}).matrix_id


def test_loess_degree_with_drift_off_is_ignored_with_a_note_and_keeps_the_id():
    """drift.mode=off は補正しないので loess_degree は効かない: 断らず、設定から捨てて注記し、ID は書かないときと同じ。"""
    notes: list[dict] = []
    cfg = P.normalize_preprocess_config({"drift": {"mode": "off", "loess_degree": 2}}, notes=notes)
    assert "loess_degree" not in cfg["drift"]
    assert [(n["code"], n.get("reason")) for n in notes] == [("loess_degree_ignored", "drift_off")]
    off = {"filters": OFF_FILTERS, "drift": {"mode": "off"}}
    plain = P.preprocess(_drift_study(), off)
    inert = P.preprocess(_drift_study(), {**off, "drift": {"mode": "off", "loess_degree": 2}})
    assert inert.matrix_id == plain.matrix_id
    np.testing.assert_array_equal(inert.log2, plain.log2)
    assert _warning(inert, "loess_degree_ignored") is not None
    assert _warning(plain, "loess_degree_ignored") is None


def test_loess_degree_two_needs_one_more_neighbour():
    """span 0.75 × 6 QC → 近傍 4: 局所線形は補正できるが、局所 2 次は近傍が足りない。"""
    cfg = {"filters": OFF_FILTERS, "normalize": {"method": "none"}}
    assert _step(P.preprocess(_drift_study(), cfg), "drift")["status"] == "applied"
    prep = P.preprocess(_drift_study(), {**cfg, "drift": {"loess_degree": 2}})
    assert _step(prep, "drift")["reasons"] == ["too_few_qc_for_span:B1", "too_few_qc_for_span:B2"]
    full = P.preprocess(_drift_study(), {**cfg, "drift": {"loess_degree": 2, "span": 1.0}})
    assert _step(full, "drift")["status"] == "applied"


# --- 正規化 -----------------------------------------------------------------

def test_is_normalized_defaults_to_no_normalization():
    quant = QuantState(normalized=True, method="internal_standard", unit="pmol")
    prep = P.preprocess(_simple(quant=quant), {"drift": {"mode": "off"}})
    norm = _step(prep, "normalize")
    assert norm["status"] == "skipped" and norm["method"] == "none" and norm["reason"] == "quant_normalized"


def test_default_normalization_is_pqn_with_qc_reference():
    prep = P.preprocess(_simple(), {})
    norm = _step(prep, "normalize")
    assert norm["status"] == "applied" and norm["requested"] == "auto"
    assert norm["method"] == "pqn" and norm["reference"] == "qc"


def test_normalization_factors_use_only_features_kept_by_filters():
    base = _simple(n_feat=4)
    rows = [(s.sample_id, s.role, s.group, s.batch, s.injection_order, s.subject_id) for s in base.samples]
    outlier = np.r_[1e6 * np.arange(1, 7), 1.0, 1e7, 50.0]
    with_outlier = _study(np.column_stack([base.values, outlier]), rows)
    cfg = {"normalize": {"method": "tic"}}
    a = _step(P.preprocess(base, cfg), "normalize")
    b_prep = P.preprocess(with_outlier, cfg)
    b = _step(b_prep, "normalize")
    assert "f4" in _step(b_prep, "filter")["filters"]["qc_rsd"]["dropped_ids"]
    assert a["factors"] == pytest.approx(b["factors"])
    # 外れ特徴を残すと係数は変わる（この検査が意味を持つことの確認）
    c = _step(P.preprocess(with_outlier, {**cfg, "filters": OFF_FILTERS}), "normalize")
    assert c["factors"] != pytest.approx(a["factors"])


def test_no_qc_skips_qc_steps_with_reasons():
    prep = P.preprocess(_simple(with_qc=False), {})
    assert _step(prep, "drift")["reason"] == "no_qc"
    filt = _step(prep, "filter")["filters"]
    assert filt["qc_rsd"]["status"] == "skipped" and filt["qc_rsd"]["reason"] == "too_few_qc"
    assert filt["d_ratio"]["status"] == "skipped" and filt["d_ratio"]["reason"] == "too_few_qc"
    norm = _step(prep, "normalize")
    # QC が無いと auto は正規化しない（2026-11-16 の決定。PQN の参照が生体試料になるため）
    assert norm["method"] == "none" and norm["status"] == "skipped" and norm["reason"] == "no_qc"
    assert prep.qc_log2.shape == (0, 3) and prep.qc_ids == []
    assert _warning(prep, "normalize_auto_no_qc") is not None
    assert _warning(prep, "pqn_reference_is_samples") is None
    # 明示の PQN は当て、参照（生体試料・全群の中央値）を明示する（A7）
    explicit = P.preprocess(_simple(with_qc=False), {"normalize": {"method": "pqn"}})
    norm = _step(explicit, "normalize")
    assert norm["method"] == "pqn" and norm["reference"] == "sample"
    assert norm["reference_definition"] == "median_of_samples_all_groups"
    assert _warning(explicit, "pqn_reference_is_samples") is not None
    with_qc = P.preprocess(_simple(), {})
    assert _step(with_qc, "normalize")["reference"] == "qc"
    assert "reference_definition" not in _step(with_qc, "normalize")      # QC があるときの形は変えない
    assert _warning(with_qc, "pqn_reference_is_samples") is None


# --- 正規化の特徴の部分集合（B2-T21） -------------------------------------------

def test_normalization_factors_from_a_feature_subset_apply_to_all_features():
    base = _simple(n_feat=4)
    cfg = {"normalize": {"method": "median"}, "filters": OFF_FILTERS, "drift": {"mode": "off"}}
    full = P.preprocess(base, cfg)
    sub = P.preprocess(base, {**cfg, "normalize": {"method": "median", "features": ["f1", "f0"]}})
    step = _step(sub, "normalize")
    assert step["factor_features"] == 2 and step["factor_feature_basis"] == "features"
    assert sub.feature_ids == full.feature_ids == ["f0", "f1", "f2", "f3"]     # どの特徴も残る
    expect = P.preprocess(_study(base.values[:, :2], [(s.sample_id, s.role, s.group, s.batch,
                                                       s.injection_order, s.subject_id)
                                                      for s in base.samples]),
                          {**cfg, "normalize": {"method": "median"}})
    assert step["factors"] == pytest.approx(_step(expect, "normalize")["factors"])
    assert step["factors"] != pytest.approx(_step(full, "normalize")["factors"])
    factors = np.array(step["factors"])
    bio = [i for i, s in enumerate(base.samples) if s.role == "sample"]
    np.testing.assert_allclose(sub.log2, np.log2(base.values[bio] / factors[bio, None]))


def test_normalization_exclude_features_keeps_them_in_the_matrix():
    base = _simple(n_feat=4)
    cfg = {"filters": OFF_FILTERS, "drift": {"mode": "off"}}
    out = P.preprocess(base, {**cfg, "normalize": {"method": "tic", "exclude_features": ["f3"]}})
    step = _step(out, "normalize")
    assert step["factor_feature_basis"] == "kept_features" and step["factor_features"] == 3
    assert step["excluded_from_factors"] == 1
    assert "f3" in out.feature_ids
    same = P.preprocess(base, {**cfg, "normalize": {"method": "tic", "features": ["f0", "f1", "f2"]}})
    assert step["factors"] == pytest.approx(_step(same, "normalize")["factors"])


def test_normalization_subset_can_use_a_feature_dropped_by_filters():
    """内部標準のように足切り（ここでは QC の RSD）で落ちる特徴でも係数の計算に使える。"""
    base = _simple(n_feat=3)
    rows = [(s.sample_id, s.role, s.group, s.batch, s.injection_order, s.subject_id) for s in base.samples]
    noisy = np.r_[1e3 * np.arange(1, 7), 1.0, 1e7, 50.0]
    study = _study(np.column_stack([base.values, noisy]), rows)
    prep = P.preprocess(study, {"drift": {"mode": "off"},
                                "normalize": {"method": "median", "features": ["f3"]}})
    assert "f3" not in prep.feature_ids
    step = _step(prep, "normalize")
    assert step["factor_features_filtered_out"] == ["f3"]


def test_normalization_denominator_checks_detection_and_names_the_cell():
    mask = np.ones((9, 3), dtype=bool)
    mask[2, 1] = False
    cfg = {"normalize": {"method": "median", "features": ["f1"]}, "filters": OFF_FILTERS}
    with pytest.raises(DomainError) as error:
        P.preprocess(_simple(detected=mask), cfg)
    assert error.value.code == "NORMALIZATION_STANDARD_UNDETECTED"
    assert error.value.details["invalid_cells"] == [{"sample_id": "a2", "feature_id": "f1", "reason": "gap_filled"}]
    assert _warning(P.preprocess(_simple(), cfg), "normalization_detection_unknown")
    valid = _simple(detected=np.ones_like(mask))
    assert _step(P.preprocess(valid, cfg), "normalize")["factors"] == pytest.approx(
        _step(P.preprocess(_simple(), cfg), "normalize")["factors"])


def test_normalization_subset_rejects_unknown_or_empty():
    base = _simple(n_feat=3)
    with pytest.raises(DomainError) as e:
        P.preprocess(base, {"normalize": {"method": "pqn", "features": ["f0", "zz"]}})
    assert e.value.code == "PREPROCESS_CONFIG_INVALID" and e.value.details["unknown_features"] == ["zz"]
    with pytest.raises(DomainError) as e:
        P.preprocess(base, {"normalize": {"method": "pqn", "features": ["f0"],
                                          "exclude_features": ["f0"]}})
    assert e.value.code == "PREPROCESS_CONFIG_INVALID"
    for bad in ("f0", [""], [1]):
        with pytest.raises(DomainError):
            P.normalize_preprocess_config({"normalize": {"features": bad}})
    # 空のリストは指定なしと同じ（設定に載らない）。features=[] は「絞らない」と読み、断らずに注記する
    notes: list[dict] = []
    assert P.normalize_preprocess_config({"normalize": {"features": []}}, notes=notes)["normalize"] == {"method": "auto"}
    assert [n["code"] for n in notes] == ["normalization_features_empty"]
    assert P.normalize_preprocess_config({"normalize": {"exclude_features": []}})["normalize"] == {"method": "auto"}
    cfg = {"filters": OFF_FILTERS, "drift": {"mode": "off"}, "normalize": {"method": "pqn"}}
    plain = P.preprocess(_simple(n_feat=3), cfg)
    empty = P.preprocess(_simple(n_feat=3), {**cfg, "normalize": {"method": "pqn", "features": []}})
    assert empty.matrix_id == plain.matrix_id
    np.testing.assert_array_equal(empty.log2, plain.log2)
    assert _warning(empty, "normalization_features_empty") is not None


@pytest.mark.parametrize("key", ["features", "exclude_features"])
def test_normalization_subset_with_method_none_is_ignored_with_a_note_and_keeps_the_id(key):
    """method=none は係数を計算しないので、係数の特徴の指定は効かない: 断らず、設定から捨てて注記する
    （auto が換算済みのデータで none に決まったときと同じ扱い。行列と ID は指定なしと同じ）。"""
    notes: list[dict] = []
    cfg = P.normalize_preprocess_config({"normalize": {"method": "none", key: ["f0"]}}, notes=notes)
    assert cfg["normalize"] == {"method": "none"}
    assert [(n["code"], n.get("reason")) for n in notes] == [("normalization_features_ignored", "method_none")]
    base = {"filters": OFF_FILTERS, "drift": {"mode": "off"}}
    plain = P.preprocess(_simple(n_feat=4), {**base, "normalize": {"method": "none"}})
    sub = P.preprocess(_simple(n_feat=4), {**base, "normalize": {"method": "none", key: ["f0"]}})
    assert sub.matrix_id == plain.matrix_id and sub.config == plain.config
    np.testing.assert_array_equal(sub.log2, plain.log2)
    warning = _warning(sub, "normalization_features_ignored")
    assert warning is not None and warning["reason"] == "method_none"
    assert _warning(plain, "normalization_features_ignored") is None


def test_normalization_subset_ignored_when_auto_resolves_to_none_says_so_and_keeps_the_id():
    """換算済みのデータでは auto が正規化しない: 指定は効かず、その旨を段と warnings に残し、ID は指定なしと同じ。"""
    quant = QuantState(normalized=True, method="internal_standard", unit="pmol")
    cfg = {"filters": OFF_FILTERS, "drift": {"mode": "off"}}
    plain = P.preprocess(_simple(n_feat=4, quant=quant), cfg)
    sub = P.preprocess(_simple(n_feat=4, quant=quant),
                       {**cfg, "normalize": {"method": "auto", "features": ["f0", "f1"]}})
    step = _step(sub, "normalize")
    assert step["status"] == "skipped" and step["reason"] == "quant_normalized"
    assert step["factor_features_ignored"] is True
    assert _warning(sub, "normalization_features_ignored")["reason"] == "quant_normalized"
    assert "factor_features_ignored" not in _step(plain, "normalize")
    assert _warning(plain, "normalization_features_ignored") is None
    assert sub.matrix_id == plain.matrix_id
    np.testing.assert_allclose(sub.log2, plain.log2)
    # 無い ID は、効かない場面でも誤り
    with pytest.raises(DomainError):
        P.preprocess(_simple(n_feat=4, quant=quant), {**cfg, "normalize": {"features": ["zz"]}})


# --- バッチの候補（A7-V65） -------------------------------------------------------

def test_batch_candidates_are_reported_but_not_used():
    study = _simple()
    study.batch_candidates = {"a0": {"value": "20240101", "source": "filename_date"},
                              "b0": {"value": "20240202", "source": "filename_date"}}
    prep = P.preprocess(study, {})
    note = _warning(prep, "batch_candidates")
    assert note["values"] == ["20240101", "20240202"] and note["n_samples"] == 2
    assert all(u.batch is None for u in prep.units)
    single = _simple()
    single.batch_candidates = {"a0": {"value": "20240101", "source": "filename_date"}}
    assert _warning(P.preprocess(single, {}), "batch_candidates") is None


# --- 足切り -----------------------------------------------------------------

def test_filters_masks_computed_after_drift_and_applied_together():
    study = _drift_study()
    rows = [(s.sample_id, s.role, s.group, s.batch, s.injection_order, s.subject_id) for s in study.samples]
    rows.append(("blank1", "blank", None, "B1", 5.5, None))
    order = np.array([r[4] for r in rows])
    # f2: 強いドリフトで生の QC の RSD は大きいが、補正後は小さい → 残る
    start = np.where(order >= 17, 17.0, 1.0)
    strong = 1000.0 * (1 + 0.2 * (order - start))
    strong[-1] = 10.0
    # f3: ブランクで大きく QC がばらつく → ブランク比と QC RSD の両方で落ちる
    is_qc = np.array([r[1] == "qc" for r in rows])
    noisy = np.where(is_qc, np.where(np.cumsum(is_qc) % 2, 100.0, 900.0), 100.0)
    noisy[-1] = 1000.0
    values = np.column_stack([np.vstack([study.values, [10.0, 10.0]]), strong, noisy])
    s2 = _study(values, rows)
    raw_qc = values[is_qc, 2]
    assert np.std(raw_qc, ddof=1) / np.mean(raw_qc) > 0.3
    prep = P.preprocess(s2, {"filters": {"d_ratio": None}})
    filt = _step(prep, "filter")
    assert "f2" in prep.feature_ids
    assert "f3" in filt["filters"]["qc_rsd"]["dropped_ids"]
    assert "f3" in filt["filters"]["blank_ratio"]["dropped_ids"]
    assert filt["dropped"] == 1 and prep.feature_ids == ["f0", "f1", "f2"]


def test_d_ratio_filter_default_half():
    rows = [(f"s{i}", "sample", "G1" if i < 4 else "G2", None, None, None) for i in range(8)]
    rows += [(f"q{i}", "qc", None, None, None, None) for i in range(4)]
    bio = np.array([80.0, 90, 110, 120, 80, 90, 110, 120])            # SD ≈ 17.9
    qc_lo = np.array([96.0, 98, 102, 104])                            # SD ≈ 3.65 → D ≈ 0.20
    qc_hi = np.array([86.0, 92, 108, 114])                            # SD ≈ 12.6 → D ≈ 0.70
    values = np.column_stack([np.r_[bio, qc_lo], np.r_[bio, qc_hi]])
    prep = P.preprocess(_study(values, rows), {"normalize": {"method": "none"}})
    filt = _step(prep, "filter")["filters"]
    assert P.PREPROCESS_DEFAULTS["filters"]["d_ratio"]["max"] == 0.5
    assert filt["d_ratio"]["dropped_ids"] == ["f1"] and filt["qc_rsd"]["dropped_ids"] == []
    assert prep.feature_ids == ["f0"]


def test_detection_filter_by_group_keeps_presence_only_features():
    rows = [(f"a{i}", "sample", "G1", None, None, None) for i in range(4)]
    rows += [(f"b{i}", "sample", "G2", None, None, None) for i in range(4)]
    values = np.full((8, 3), 100.0)
    det = np.ones((8, 3), bool)
    det[3:, 1] = False                       # f1: G1 で 3/4・G2 で 0/4（全体 3/8）→ 群ごとなら残す
    det[:, 2] = [True, False, False, False, True, False, False, False]  # f2: 各群 1/4 → 落とす
    prep = P.preprocess(_study(values, rows, detected=det), {})
    filt = _step(prep, "filter")["filters"]["detection"]
    assert filt["status"] == "applied" and filt["dropped_ids"] == ["f2"]
    assert prep.feature_ids == ["f0", "f1"]
    assert prep.detected_units[:, 1].tolist() == [True] * 3 + [False] * 5
    # 全体で見ると f1 は 3/8 < 0.5 で落ちる
    prep_all = P.preprocess(_study(values, rows, detected=det),
                            {"filters": {"detection": {"by": "all", "min_rate": 0.5}}})
    assert _step(prep_all, "filter")["filters"]["detection"]["dropped_ids"] == ["f1", "f2"]
    # detected が無ければ飛ばす
    prep2 = P.preprocess(_study(values, rows), {})
    assert _step(prep2, "filter")["filters"]["detection"]["reason"] == "no_detected_mask"
    assert prep2.detected_units is None


# --- log2・まとめ -----------------------------------------------------------

def test_log2_marks_non_positive_missing_without_pseudocount():
    rows = [(f"s{i}", "sample", "G1" if i < 2 else "G2", None, None, None) for i in range(4)]
    values = np.array([[8.0, 0.0], [8.0, 4.0], [16.0, np.nan], [16.0, -1.0]])
    prep = P.preprocess(_study(values, rows), {"filters": OFF_FILTERS, "normalize": {"method": "none"}})
    assert prep.log2[:, 0].tolist() == [3.0, 3.0, 4.0, 4.0]
    assert np.isnan(prep.log2[[0, 2, 3], 1]).all() and prep.log2[1, 1] == 2.0
    step = _step(prep, "log2")
    assert step["missing_cells"] == {"non_positive": 2, "non_finite": 1}


def test_replicates_averaged_on_log_scale_by_subject():
    rows = [("i1", "sample", "G1", "B", 1.0, "S1", True, {"sex": "F"}),
            ("i2", "sample", "G1", "B", 2.0, "S1", True, {"sex": "F"}),
            ("i3", "sample", "G2", "B", 3.0, "S2"), ("i4", "sample", "G2", "B", 4.0, "S3")]
    values = np.array([[4.0, 5.0], [16.0, 0.0], [2.0, 0.0], [2.0, 3.0]])
    det = np.array([[False, True], [True, False], [True, False], [True, True]])
    prep = P.preprocess(_study(values, rows, detected=det),
                        {"filters": OFF_FILTERS, "normalize": {"method": "none"},
                         "drift": {"mode": "off"}})
    assert prep.subject_source == "subject_id"
    assert [u.unit_id for u in prep.units] == ["S1", "S2", "S3"]
    s1 = prep.units[0]
    assert (s1.n_injections, s1.sample_ids, s1.injection_order, s1.group, s1.batch) == \
        (2, ["i1", "i2"], 1.5, "G1", "B")
    assert s1.attributes == {"sex": "F"}
    assert prep.log2[0, 0] == pytest.approx(3.0)
    assert prep.log2[0, 1] == pytest.approx(np.log2(5.0))     # 有限値だけの平均
    assert np.isnan(prep.log2[1, 1])                          # 全注入が欠測
    assert prep.detected_units[0].tolist() == [True, True]
    assert prep.detected_units[1].tolist() == [True, False]
    assert prep.warnings == []


def test_subject_inconsistent_and_mixed_source():
    # 群・属性が同じ注入（技術反復）でバッチが食い違うのは矛盾
    rows = [("i1", "sample", "G1", "B1", None, "S1"), ("i2", "sample", "G1", "B2", None, "S1"),
            ("i3", "sample", "G2", None, None, None)]
    with pytest.raises(DomainError) as e:
        P.preprocess(_study(np.ones((3, 1)), rows), {"filters": OFF_FILTERS})
    assert e.value.code == "SUBJECT_INCONSISTENT" and e.value.details["field"] == "batch"
    rows[1] = ("i2", "sample", "G1", "B1", None, "S1")
    prep = P.preprocess(_study(np.ones((3, 1)), rows), {"filters": OFF_FILTERS})
    assert prep.subject_source == "mixed" and [u.unit_id for u in prep.units] == ["S1", "i3"]


def test_unit_id_collision_between_subject_and_injection_is_rejected():
    rows = [("i1", "sample", "G1", None, None, "X"), ("i2", "sample", "G1", None, None, "X"),
            ("X", "sample", "G1", None, None, None), ("i4", "sample", "G2", None, None, None)]
    with pytest.raises(DomainError) as e:
        P.preprocess(_study(np.ones((4, 1)), rows), {"filters": OFF_FILTERS})
    assert e.value.code == "SUBJECT_INCONSISTENT" and e.value.details["unit_id"] == "X"


def test_injection_source_reports_replicate_name_warnings():
    rows = [(n, "sample", g, None, None, None) for n, g in
            (("P01_1", "G1"), ("P01_2", "G1"), ("P02_1", "G2"), ("P02_2", "G2"))]
    prep = P.preprocess(_study(np.ones((4, 1)), rows), {"filters": OFF_FILTERS})
    assert prep.subject_source == "injection" and len(prep.units) == 4
    assert {w["stem"] for w in prep.warnings if w["code"] == "possible_technical_replicates"} == {"P01", "P02"}


# --- matrix_id・補完 --------------------------------------------------------

def test_matrix_id_is_deterministic_and_config_sensitive():
    a = P.preprocess(_simple(), {}).matrix_id
    assert a == P.preprocess(_simple(), {}).matrix_id
    assert a.startswith("mx_") and len(a) == 19
    assert a == P.preprocess(_simple(), copy.deepcopy(P.PREPROCESS_DEFAULTS)).matrix_id
    assert a != P.preprocess(_simple(), {"normalize": {"method": "median"}}).matrix_id
    s = _simple()
    s.samples[0] = SampleInfo(**{**s.samples[0].__dict__, "group": "G9"})
    assert a != P.preprocess(s, {}).matrix_id
    nohash = _simple()
    nohash.dataset_hash = None
    other = _simple()
    other.dataset_hash = None
    other.values = other.values * 2
    assert P.preprocess(nohash, {}).matrix_id == P.preprocess(_simple_nohash(), {}).matrix_id
    assert P.preprocess(nohash, {}).matrix_id != P.preprocess(other, {}).matrix_id


def _simple_nohash():
    s = _simple()
    s.dataset_hash = None
    return s


def test_impute_for_pca_half_min_and_report():
    log2 = np.array([[1.0, np.nan], [3.0, 2.0], [np.nan, 4.0]])
    out, rep = P.impute_for_pca(log2)
    assert out.tolist() == [[1.0, 1.0], [3.0, 2.0], [0.0, 4.0]]
    assert rep == {"method": "half_min", "imputed_cells": 2}
    assert np.isnan(log2[0, 1])                               # 入力は書き換えない
    out2, _ = P.impute_for_pca(log2, reference_rows=np.array([1, 2]))
    assert out2[2, 0] == 2.0 and out2[0, 1] == 1.0
    out3, rep3 = P.impute_for_pca(np.array([[1.0, 2.0], [np.nan, 3.0], [1.5, 2.5]]), method="knn")
    assert np.isfinite(out3).all() and rep3 == {"method": "knn", "imputed_cells": 1}



# --- 対応のある計画（F5）・ブランク比（F6）・matrix_id（F6） ------------------------

def _paired_rows():
    """同じ 4 個体が群 A と B の両方に出る（各 2 注入）。"""
    return [(f"{m}_{g}_{r}", "sample", g, "B1", None, m)
            for m in ("m0", "m1", "m2", "m3") for g in ("A", "B") for r in (0, 1)]


def test_paired_design_keeps_one_unit_per_subject_and_group():
    rows = _paired_rows()
    rng = np.random.default_rng(3)
    values = rng.uniform(1e4, 2e4, (len(rows), 3))
    prep = P.preprocess(_study(values, rows), {"filters": OFF_FILTERS, "normalize": {"method": "none"},
                                               "drift": {"mode": "off"}})
    assert [u.unit_id for u in prep.units] == [f"{m}|{g}" for m in ("m0", "m1", "m2", "m3")
                                               for g in ("A", "B")]
    assert [u.subject_id for u in prep.units] == [m for m in ("m0", "m1", "m2", "m3") for _ in "AB"]
    assert [u.group for u in prep.units] == ["A", "B"] * 4
    assert all(u.n_injections == 2 for u in prep.units)
    np.testing.assert_allclose(prep.log2, np.log2(values).reshape(8, 2, 3).mean(axis=1))
    step = _step(prep, "collapse")
    assert step["n_units"] == 8 and step["subjects_with_multiple_units"] == 4


def test_subject_in_two_groups_is_two_units_not_an_error():
    rows = [("i1", "sample", "G1", None, None, "S1"), ("i2", "sample", "G2", None, None, "S1"),
            ("i3", "sample", "G2", None, None, None)]
    prep = P.preprocess(_study(np.ones((3, 1)), rows), {"filters": OFF_FILTERS})
    assert [u.unit_id for u in prep.units] == ["S1|G1", "S1|G2", "i3"]


def test_within_subject_attribute_is_not_averaged():
    rows = [(f"S1_t{t}_{r}", "sample", "G1", "B1", None, "S1", True, {"time": str(t)})
            for t in (0, 1) for r in (0, 1)]
    rows += [("S2_0", "sample", "G1", "B1", None, "S2", True, {"time": "0"}),
             ("S2_1", "sample", "G1", "B1", None, "S2", True, {"time": "0"})]
    values = np.array([[2.0], [8.0], [64.0], [256.0], [4.0], [4.0]])
    prep = P.preprocess(_study(values, rows), {"filters": OFF_FILTERS, "normalize": {"method": "none"},
                                               "drift": {"mode": "off"}})
    assert [u.unit_id for u in prep.units] == ["S1|G1|time=0", "S1|G1|time=1", "S2"]
    assert [u.attributes for u in prep.units] == [{"time": "0"}, {"time": "1"}, {"time": "0"}]
    assert prep.log2[:, 0].tolist() == pytest.approx([2.0, 7.0, 2.0])
    assert _step(prep, "collapse")["subjects_with_multiple_units"] == 1


def test_blank_ratio_uses_means_ignoring_missing():
    rows = [(f"s{i}", "sample", "G1" if i < 2 else "G2", None, None, None) for i in range(4)]
    rows += [(f"k{i}", "blank", None, None, None, None) for i in range(3)]
    # f0: 生体の平均 257.5 / ブランクの平均 5（NaN を除く）→ 残る（中央値なら 10/5=2 で落ちる）
    # f1: 生体の平均 100 / ブランクの平均 73.3 → 落ちる（中央値なら 100/10=10 で残る）
    values = np.array([[10.0, 100.0], [10.0, 100.0], [10.0, 100.0], [1000.0, 100.0],
                       [5.0, 10.0], [5.0, 10.0], [np.nan, 200.0]])
    prep = P.preprocess(_study(values, rows),
                        {"filters": {**OFF_FILTERS, "blank_ratio": {"min": 3.0}},
                         "normalize": {"method": "none"}, "drift": {"mode": "off"}})
    assert _step(prep, "filter")["filters"]["blank_ratio"]["dropped_ids"] == ["f1"]
    assert prep.feature_ids == ["f0"]


def test_matrix_id_includes_resolved_normalization():
    """normalize=auto でも、換算済みかどうかで決まる実際の方法が違えば matrix_id も違う。"""
    cfg = {"drift": {"mode": "off"}}
    a = P.preprocess(_simple(quant=QuantState(normalized=True, method="is", unit="pmol")), cfg)
    b = P.preprocess(_simple(quant=QuantState(normalized=False, method=None, unit=None)), cfg)
    assert _step(a, "normalize")["method"] == "none" and _step(b, "normalize")["method"] == "pqn"
    assert a.matrix_id != b.matrix_id


def test_drift_warns_when_the_correction_moves_values_far():
    """端の QC が極端に低い特徴は LOESS が引かれて生体の値を何倍も動かす。QC の 0 は当てはめから外す。
    どちらも段に数を残し、warnings の drift_correction_large で知らせる（r2 の MTBLS5071: QC 4 本・span 1.0）。"""
    cfg = {"drift": {"span": 1.0}, "filters": OFF_FILTERS, "normalize": {"method": "none"}}
    plain = P.preprocess(_drift_study(), cfg)
    drift = _step(plain, "drift")
    assert drift["large_correction"] == {"fold": 2.0, "n_features": 0}
    assert drift["qc_nonpositive_features"] == 0
    assert not [w for w in plain.warnings if w["code"] == "drift_correction_large"]

    study = _drift_study()
    values = study.values.copy()
    qc = [i for i, s in enumerate(study.samples) if s.role == "qc" and s.batch == "B1"]
    values[qc[-1], 0] *= 0.1        # 最後の QC だけ 1/10
    values[qc[0], 1] = 0.0          # QC の 0
    prep = P.preprocess(replace(study, values=values), cfg)
    drift = _step(prep, "drift")
    assert drift["status"] == "applied" and drift["corrected_features"] == 2
    assert drift["large_correction"] == {"fold": 2.0, "n_features": 1}
    assert drift["qc_nonpositive_features"] == 1
    (warn,) = [w for w in prep.warnings if w["code"] == "drift_correction_large"]
    assert (warn["n_features_large"], warn["n_features_qc_nonpositive"]) == (1, 1)
    assert "2 倍" in warn["message"] and "0 以下" in warn["message"]



def test_normalization_from_divides_by_the_given_factors():
    """PM レビューの 9: `normalization_from` を渡すと、その段の試料ごとの係数で割る（列を減らした行列でも計算し直さない）。
    渡した段に無い試料があれば計算し直す。"""
    rng = np.random.default_rng(3)
    rows = [(f"a{i}", "sample", "G1", None, None, None) for i in range(3)]
    rows += [(f"b{i}", "sample", "G2", None, None, None) for i in range(3)]
    values = np.abs(rng.normal(1000.0, 300.0, (6, 6))) + 10.0
    study = _study(values, rows)
    cfg = {"filters": OFF_FILTERS, "normalize": {"method": "pqn"}}
    base = P.preprocess(study, cfg)
    given = P.normalize_step_of(base)
    fewer = _study(values[:, :4], rows, feature_ids=study.feature_ids[:4])
    again = P.preprocess(fewer, cfg, normalization_from=given)
    step = _step(again, "normalize")
    assert step["factors_from"] == "given" and step["factors"] == given["factors"]
    np.testing.assert_allclose(again.log2, base.log2[:, :4])
    assert _step(P.preprocess(fewer, cfg), "normalize")["factors"] != given["factors"]   # 計算し直すと変わる

    other = _study(values[:5, :4], rows[:5], feature_ids=study.feature_ids[:4])
    missing = {**given, "factor_samples": given["factor_samples"][1:], "factors": given["factors"][1:]}
    assert "factors_from" not in _step(P.preprocess(other, cfg, normalization_from=missing), "normalize")
