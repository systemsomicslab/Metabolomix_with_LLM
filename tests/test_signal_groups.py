"""同じ信号の組（`metabolomix.analysis.signal_groups`。r2 の 4 の後半）。fixture はテスト自身が作る。

ST003841 は同じ m/z の小さいスポットを使い（支配的なスポットなら論文と合う）、MTBLS9365 は同じ組成式の 7 スポットの和を
見なかった。ここでは組の作り方（同じ信号・異性体・割れ）、支配的なスポットの並び、組の和、照合と比較の戻り値を固定する。
"""
from __future__ import annotations

import json

import numpy as np
import pytest

from metabolomix.analysis import identity_evidence, signal_groups
from metabolomix.analysis.stats.data import StudyData, merge_feature_columns
from metabolomix.core import session_state
from metabolomix.mztab.dataset_state import DatasetState
from tests.engine_chain import engine_compare

KEY = "BTCSSZJGUNDROE-UHFFFAOYSA-N"


@pytest.fixture(autouse=True)
def reset_session():
    session_state.session = session_state.AnalysisSession()
    yield
    session_state.session = session_state.AnalysisSession()


def _ds(features: dict[str, dict], values: dict[str, list[float]], *, n_samples: int = 8) -> DatasetState:
    """特徴（`mz`・`rt`・任意で `formula` `name` `adduct`）と試料ごとの値から DatasetState を作る（陽イオン）。"""
    ds = DatasetState()
    ids = list(features)
    ds.feature_ids = ids
    ds.feature_matrix = np.array([values[f] for f in ids], dtype=float)
    ds.sample_names = ([f"ctrl_{i}" for i in range(n_samples // 2)]
                       + [f"treat_{i}" for i in range(n_samples - n_samples // 2)])
    ds.feature_metadata = {f: {"name": meta.get("name"), "mz": meta["mz"], "rt": meta["rt"],
                               "formula": meta.get("formula"), "adduct": meta.get("adduct", "[M+H]+"),
                               "inchikey": None, "inchikey_source": None}
                           for f, meta in features.items()}
    ds.feature_candidates = {}
    ds.validation_result = {"ok": True, "errors": [], "warnings": []}
    return ds


def _flat(level: float, n: int = 8) -> list[float]:
    return [level] * n


def _info(ds, split=()):
    return signal_groups.groups_of(ds, split_groups=split,
                                   calibration={"schema": "mass-calibration.v1", "by_polarity": {}})


# ---- 組の作り方 ----

def test_co_eluting_spots_are_one_signal_and_the_dominant_comes_first():
    ds = _ds({"a": {"mz": 300.0, "rt": 5.00}, "b": {"mz": 300.0005, "rt": 5.05}, "c": {"mz": 300.0, "rt": 5.50}},
             {"a": _flat(10.0), "b": _flat(500.0), "c": _flat(50.0)})
    info = _info(ds)
    [group] = info["groups"]
    # c は RT が 0.5 分離れ、組成式も無いので同じ信号でも異性体でもない
    assert group["members"] == ["b", "a"] and group["kinds"] == ["co_eluting"]
    assert group["same_signal"] == [["b", "a"]]
    assert info["of"] == {"a": "sg1", "b": "sg1"}


def test_isomers_share_a_group_but_not_a_signal():
    ds = _ds({"i1": {"mz": 489.25, "rt": 3.0, "formula": "C24H40O7S"},
              "i2": {"mz": 489.2502, "rt": 4.0, "formula": "C24H40O7S"},
              "i3": {"mz": 489.2501, "rt": 6.0, "formula": "C24H40O7S"},
              "other": {"mz": 489.2501, "rt": 8.0, "formula": "C25H44O6S"}},
             {"i1": _flat(100.0), "i2": _flat(300.0), "i3": _flat(200.0), "other": _flat(1000.0)})
    [group] = _info(ds)["groups"]
    assert group["members"] == ["i2", "i3", "i1"] and group["kinds"] == ["isomer"]
    assert group["same_signal"] == [["i2"], ["i3"], ["i1"]]


def test_mass_window_and_polarity_and_exclusions_limit_the_groups():
    ds = _ds({"a": {"mz": 300.0, "rt": 5.0}, "far": {"mz": 300.01, "rt": 5.0},        # 33 ppm 離れる
              "x": {"mz": 400.0, "rt": 2.0}, "y": {"mz": 400.0, "rt": 2.0}},
             {"a": _flat(1.0), "far": _flat(1.0), "x": _flat(1.0), "y": _flat(2.0)})
    assert [g["members"] for g in _info(ds)["groups"]] == [["y", "x"]]
    ds.excluded_features = {"y": "テスト"}
    assert _info(ds)["groups"] == []


def test_detected_signal_orders_members_and_ties_go_to_detections():
    ds = _ds({"a": {"mz": 300.0, "rt": 5.0}, "b": {"mz": 300.0, "rt": 5.0}},
             {"a": [100.0, 100.0, 100.0, 100.0, 0, 0, 0, 0], "b": [50.0] * 8})
    # 信号の和は同じ（400）。検出の多い b が先
    assert _info(ds)["groups"][0]["members"] == ["b", "a"]
    # gap-fill の値は信号に数えない（検出の印があるとき）
    ds.detected_mask = np.array([[True] * 4 + [False] * 4, [True] + [False] * 7])
    ds.feature_matrix = np.array([[100.0] * 4 + [0.0] * 4, [50.0] * 8])
    assert _info(ds)["groups"][0]["members"] == ["a", "b"]


def test_split_pairs_join_the_displayed_group():
    ds = _ds({"s1": {"mz": 650.6, "rt": 20.0}, "s2": {"mz": 650.604, "rt": 20.6},
              "d": {"mz": 650.6, "rt": 20.05}},
             {"s1": _flat(10.0), "s2": _flat(20.0), "d": _flat(30.0)})
    [group] = _info(ds, split=[["s2", "s1"]])["groups"]
    assert set(group["members"]) == {"s1", "s2", "d"} and "split" in group["kinds"]
    assert group["kinds"] == ["co_eluting", "split"]


def test_co_eluting_links_do_not_chain_across_a_wide_rt_span():
    """PM レビューの 3: 同じ m/z の 4 スポット（RT 5.00〜5.27、0.09 分ずつ）を鎖で 1 つの同じ信号にしない。"""
    ds = _ds({"r1": {"mz": 300.0, "rt": 5.00}, "r2": {"mz": 300.0, "rt": 5.09},
              "r3": {"mz": 300.0, "rt": 5.18}, "r4": {"mz": 300.0, "rt": 5.27}},
             {"r1": _flat(10.0), "r2": _flat(20.0), "r3": _flat(30.0), "r4": _flat(40.0)})
    info = _info(ds)
    for group in info["groups"]:
        for part in group["same_signal"]:
            rts = [ds.feature_metadata[f]["rt"] for f in part]
            assert max(rts) - min(rts) <= signal_groups.RT_OVERLAP_MIN + 1e-9
    assert max(len(part) for g in info["groups"] for part in g["same_signal"]) == 2


def test_group_mass_span_is_bounded_by_the_calibration_width():
    """m/z の差がそれぞれ幅以内でも、組全体の m/z の幅が較正の幅を越える鎖はつながない。"""
    calibration = {"schema": "mass-calibration.v1", "by_polarity": {"positive": {"n": 50, "bands": [
        {"min_mz": None, "max_mz": None, "n": 50, "center_ppm": 0.0, "width_ppm": 5.0, "basis": "band"}]}}}
    ds = _ds({"m1": {"mz": 300.0, "rt": 5.0}, "m2": {"mz": 300.0012, "rt": 5.0}, "m3": {"mz": 300.0024, "rt": 5.0}},
             {"m1": _flat(1.0), "m2": _flat(2.0), "m3": _flat(3.0)})
    ds.feature_metadata = {f: {**m, "adduct": "[M+H]+"} for f, m in ds.feature_metadata.items()}
    info = signal_groups.groups_of(ds, calibration=calibration)
    for group in info["groups"]:
        mzs = [ds.feature_metadata[f]["mz"] for f in group["members"]]
        assert (max(mzs) - min(mzs)) / min(mzs) * 1e6 <= 5.0 + 1e-6


def test_groups_follow_the_calibration():
    """組は較正を覚える鍵に入れる（較正が変われば組も作り直す）。"""
    ds = _ds({"a": {"mz": 300.0, "rt": 5.0}, "b": {"mz": 300.003, "rt": 5.0}},     # 10 ppm 離れる
             {"a": _flat(1.0), "b": _flat(2.0)})
    wide = {"schema": "mass-calibration.v1", "by_polarity": {"positive": {"n": 50, "bands": [
        {"min_mz": None, "max_mz": None, "n": 50, "center_ppm": 0.0, "width_ppm": 15.0, "basis": "band"}]}}}
    narrow = {"schema": "mass-calibration.v1", "by_polarity": {"positive": {"n": 50, "bands": [
        {"min_mz": None, "max_mz": None, "n": 50, "center_ppm": 0.0, "width_ppm": 3.0, "basis": "band"}]}}}
    assert len(signal_groups.groups_of(ds, calibration=wide)["groups"]) == 1
    assert signal_groups.groups_of(ds, calibration=narrow)["groups"] == []


# ---- 組の和 ----

def _study(ids, values, detected=None):
    values = np.array(values, dtype=float)
    return StudyData(values=values, detected=None if detected is None else np.array(detected, dtype=bool),
                     sample_ids=[f"s{i}" for i in range(values.shape[0])], feature_ids=list(ids), samples=[])


def test_merge_feature_columns_sum_adds_present_values():
    study = _study(["a", "b", "c"], [[1.0, 2.0, 5.0], [np.nan, 3.0, 5.0], [np.nan, 0.0, 5.0]],
                   detected=[[True, False, True], [False, True, True], [False, False, True]])
    out = merge_feature_columns(study, [["a", "b"]], how="sum")
    assert list(out.feature_ids) == ["a", "c"]
    np.testing.assert_allclose(out.values[:, 0], [3.0, 3.0, np.nan])      # 行は試料。0 以下は無い値
    assert out.detected[:, 0].tolist() == [True, True, False]
    with pytest.raises(ValueError):
        merge_feature_columns(study, [["a", "b"]], how="mean")


def test_sum_study_takes_the_max_within_a_signal_then_adds_signals():
    groups = [{"members": ["a", "a2", "b"], "same_signal": [["a", "a2"], ["b"]]}]
    study = _study(["a", "a2", "b", "z"], [[10.0, 8.0, 1.0, 7.0], [4.0, 6.0, 2.0, 7.0]])
    out = signal_groups.sum_study(study, groups)
    assert list(out.feature_ids) == ["a", "z"]
    np.testing.assert_allclose(out.values[:, 0], [11.0, 8.0])      # max(10, 8) + 1、max(4, 6) + 2


# ---- 比較と照合の戻り値 ----

def _isomer_dataset():
    """同じ組成式の 3 スポット: 個々は逆向きに動くが、和は test で 2 倍になる（MTBLS9365 の形）。"""
    rng = np.random.default_rng(1)
    noise = lambda level: list(level * (1 + 0.02 * rng.standard_normal(8)))      # noqa: E731
    features = {"i1": {"mz": 489.25, "rt": 3.0, "formula": "C24H40O7S", "name": "isomer 1"},
                "i2": {"mz": 489.2502, "rt": 4.0, "formula": "C24H40O7S", "name": "isomer 2"},
                "i3": {"mz": 489.2501, "rt": 6.0, "formula": "C24H40O7S", "name": "isomer 3"}}
    values = {"i1": noise(1000.0)[:4] + noise(3000.0)[:4],
              "i2": noise(800.0)[:4] + noise(400.0)[:4],
              "i3": noise(200.0)[:4] + noise(600.0)[:4]}
    for i in range(10):
        features[f"bg{i}"] = {"mz": 200.0 + 13 * i, "rt": 1.0 + i}
        values[f"bg{i}"] = noise(500.0)
    ds = _ds(features, values)
    ds.analysis_dir = None
    return ds


def test_compare_attaches_the_group_with_its_dominant_and_sum(tmp_path):
    ds = _isomer_dataset()
    ds.analysis_dir = str(tmp_path / "analysis")
    session_state.session.dataset = ds
    out = engine_compare("ctrl", "treat", preprocess={"group_levels": ["ctrl", "treat"]})
    header, *rows = [line.split("\t") for line in out["top"].splitlines()]
    top = [dict(zip(header, row)) for row in rows]
    assert {r["feature_id"]: r["signal_group"] for r in top if r["feature_id"].startswith("i")} \
        == {r["feature_id"]: "sg1" for r in top if r["feature_id"].startswith("i")}
    block = out["signal_groups"]
    assert block["schema"] == "signal-groups.v1" and block["n_groups"] == 1 and block["n_touched"] == 1
    members = [line.split("\t") for line in block["members"].splitlines()]
    assert members[0][:3] == ["signal_group", "rank", "feature_id"]
    assert [m[2] for m in members[1:]] == ["i1", "i2", "i3"]                # 信号の大きい順（支配的が先）
    [sum_row] = [dict(zip(block["sums"].splitlines()[0].split("\t"), line.split("\t")))
                 for line in block["sums"].splitlines()[1:]]
    assert sum_row["dominant_feature_id"] == "i1" and sum_row["n_members"] == "3"
    # 和は 2000 → 4000（2 倍）。支配的なスポットそのもの（1000 → 3000）とは別の値
    assert float(sum_row["log2fc_sum"]) == pytest.approx(1.0, abs=0.1)
    assert float(sum_row["log2fc_dominant"]) == pytest.approx(np.log2(3.0), abs=0.1)
    assert sum_row["verdict_sum"] == "changed"
    assert out["record"]["tables"]["signal_groups"] == 3
    assert out["record"]["tables"]["signal_group_sums"] == 1


def test_co_eluting_spots_are_shown_together_but_not_merged_for_a_target():
    """PM レビューの 3: 較正の幅と RT で重なるだけの 2 スポットは、alignment_qc の割れの組でなければ 1 つの候補に数えない
    （見せる組には入り、どちらが支配的かは `signal_groups` の `members` と候補の `signal_group` 列で見える）。"""
    from metabolomix.tools.dataset_analysis_tools import dataset_feature_search

    ds = _ds({"small": {"mz": 104.0706, "rt": 1.20}, "big": {"mz": 104.0707, "rt": 1.25},
              "bg": {"mz": 300.0, "rt": 3.0}},
             {"small": _flat(50.0), "big": _flat(5000.0), "bg": _flat(10.0)})
    session_state.session.dataset = ds
    target = {"target_id": "gaba", "inchikey": KEY, "expected_mz": 104.0706, "adduct": "[M+H]+",
              "rt_min": 1.2}
    out = json.loads(dataset_feature_search(targets=[target], include_statistics=False))
    [summary] = out["targets"]
    assert summary["status"] == "needs_input" and summary["reason"] == "multiple_qualified_candidates"
    assert summary.get("merged_from") is None
    assert out["merge_split"]["n_groups"] == 0 and "n_split_groups" not in out["merge_split"]
    members = [line.split("\t") for line in out["signal_groups"]["members"].splitlines()[1:]]
    assert [m[2] for m in members] == ["big", "small"]           # 見せる組では支配的なスポットが先頭
    header = out["candidates"].splitlines()[0].split("\t")
    rows = [dict(zip(header, line.split("\t"))) for line in out["candidates"].splitlines()[1:]]
    assert {r["signal_group"] for r in rows if r["feature_id"] in ("big", "small")} == {"sg1"}


def test_feature_search_adds_group_sums_when_a_comparison_exists(tmp_path):
    from metabolomix.tools.dataset_analysis_tools import dataset_feature_search

    ds = _isomer_dataset()
    ds.analysis_dir = str(tmp_path / "analysis")
    session_state.session.dataset = ds
    engine_compare("ctrl", "treat", preprocess={"group_levels": ["ctrl", "treat"]})
    out = json.loads(dataset_feature_search(feature_ids=["i3"]))
    rows = out["features"].splitlines()
    assert rows[0].split("\t")[-1] == "signal_group" and rows[1].split("\t")[-1] == "sg1"
    sums = out["signal_groups"]["sums"].splitlines()
    assert sums[0].split("\t")[:2] == ["signal_group", "result_id"]
    assert len(sums) == 2 and sums[1].split("\t")[3] == "i1"



def test_group_sums_use_the_normalization_of_the_comparison(tmp_path):
    """PM レビューの 9: 組の和は元の比較の正規化の係数で前処理する（和の行列で PQN を計算し直さない）。

    同じ値の 2 スポットの組（同じ信号）の和は支配的なスポットそのものなので、同じ正規化なら log2fc_sum と log2fc_dominant が
    一致する。和の行列で計算し直すと、列が 1 本減って PQN の係数が変わり、食い違う。"""
    rng = np.random.default_rng(7)
    samples = 8
    features = {"a": {"mz": 300.0, "rt": 5.00}, "b": {"mz": 300.0, "rt": 5.02}}
    a = list(1000.0 * (1 + 0.05 * rng.standard_normal(samples)))
    a = [abs(v) + 100.0 for v in a]
    a = a[:samples // 2] + [3 * v for v in a[samples // 2:]]      # test で 3 倍（上位に載る）
    values = {"a": a, "b": list(a)}
    for i in range(6):
        features[f"bg{i}"] = {"mz": 200.0 + 17 * i, "rt": 1.0 + i}
        values[f"bg{i}"] = [abs(v) + 50.0 for v in 500.0 * (1 + 0.2 * rng.standard_normal(samples))]
    ds = _ds(features, values, n_samples=samples)
    ds.analysis_dir = str(tmp_path / "analysis")
    session_state.session.dataset = ds
    out = engine_compare("ctrl", "treat", preprocess={"group_levels": ["ctrl", "treat"], "normalize": "pqn"})
    header, *rows = [line.split("\t") for line in out["signal_groups"]["sums"].splitlines()]
    [row] = [dict(zip(header, r)) for r in rows]
    assert float(row["log2fc_sum"]) == pytest.approx(float(row["log2fc_dominant"]), abs=1e-3)



def test_member_names_read_like_the_other_tables():
    """PM レビューの 19: 組の中のスポットの表の name は、ほかの表と同じく MS/MS の一致に届かない名前を
    `m/z@RT（候補 X、…）` と書く（`low score: X` のまま出さない）。"""
    ds = _ds({"a": {"mz": 300.0, "rt": 5.00, "name": "low score: PC 34:1"},
              "b": {"mz": 300.0005, "rt": 5.05, "name": "w/o MS2: PC 34:1"}},
             {"a": _flat(10.0), "b": _flat(500.0)})
    names = {r["feature_id"]: r["name"] for r in signal_groups.member_rows(ds, _info(ds)["groups"])}
    assert names == {f: identity_evidence.display_name(ds, f) for f in ("a", "b")}
    assert names["a"].startswith("300.0000@5.00（候補 PC 34:1、")
    assert names["b"] == "300.0005@5.05（候補 PC 34:1、MS1 のみ）"
