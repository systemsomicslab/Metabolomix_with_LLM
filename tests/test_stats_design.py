from types import SimpleNamespace as U

import numpy as np
import pytest

from metabolomix.analysis.stats.design import build_design
from metabolomix.core.atomic_io import DomainError


def u(group, subject=None, batch=None, **attrs):
    return U(group=group, batch=batch, subject_id=subject, attributes=dict(attrs))


def test_two_groups_contrast_is_test_minus_reference():
    units = [u("HC"), u("HC"), u("RA"), u("RA")]
    d = build_design(units, factors=["group"],
                     comparisons=[{"id": "RA_vs_HC", "factor": "group",
                                   "reference": "HC", "test": "RA"}])
    assert d.cells == ["HC", "RA"] and d.columns == ["HC", "RA"]
    assert d.matrix.shape == (4, 2)
    assert list(d.contrasts["RA_vs_HC"]) == [-1.0, 1.0]
    assert d.contrast_info["RA_vs_HC"]["test_cells"] == ["RA"]


def test_group_and_covariate_can_have_the_same_display_name():
    units = [u(g, dose=v, dose_value=v) for g in ("control", "dose") for v in (1, 2, 3)]
    comp = [{"id": "diff", "factor": "group", "reference": "control", "test": "dose"}]
    for field in ("dose", "dose_value"):
        design = build_design(units, factors=["group"], comparisons=comp,
                              covariates=[{"name": field, "type": "numeric"}])
        assert list(design.contrasts["diff"]) == [-1, 1, 0]


def _two_by_two():
    units = []
    for a in ("a1", "a2"):
        for b in ("b1", "b2"):
            units += [u(a, B=b), u(a, B=b)]
    return units


def test_two_by_two_simple_effect_and_interaction():
    d = build_design(_two_by_two(), factors=["group", "B"], comparisons=[
        {"id": "s", "factor": "group", "reference": "a1", "test": "a2", "at": {"B": "b2"}},
        {"id": "i", "kind": "interaction", "factors": ["group", "B"],
         "levels": {"group": ["a1", "a2"], "B": ["b1", "b2"]}}])
    ix = {c: i for i, c in enumerate(d.columns)}
    assert d.cells == ["a1:b1", "a1:b2", "a2:b1", "a2:b2"]
    s = d.contrasts["s"]
    assert s[ix["a2:b2"]] == 1 and s[ix["a1:b2"]] == -1 and s.sum() == 0
    i = d.contrasts["i"]
    assert i[ix["a2:b2"]] == 1 and i[ix["a1:b2"]] == -1
    assert i[ix["a2:b1"]] == -1 and i[ix["a1:b1"]] == 1


def test_simple_effect_requires_at_for_two_factors():
    with pytest.raises(DomainError) as e:
        build_design(_two_by_two(), factors=["group", "B"], comparisons=[
            {"id": "s", "factor": "group", "reference": "a1", "test": "a2"}])
    assert e.value.code == "DESIGN_INVALID"


def test_unknown_level_is_invalid():
    with pytest.raises(DomainError) as e:
        build_design([u("HC"), u("RA")], factors=["group"], comparisons=[
            {"id": "x", "factor": "group", "reference": "HC", "test": "ZZ"}])
    assert e.value.code == "DESIGN_INVALID"


def test_block_nested_in_group_is_rank_deficient():
    units = [u("HC", "s1"), u("HC", "s2"), u("RA", "s3"), u("RA", "s4")]
    with pytest.raises(DomainError) as e:
        build_design(units, factors=["group"], comparisons=[], block="subject_id")
    assert e.value.code == "DESIGN_RANK_DEFICIENT"
    assert "columns" in e.value.details


def test_paired_block_is_full_rank():
    units = [u(g, s) for s in ("s1", "s2", "s3") for g in ("HC", "RA")]
    d = build_design(units, factors=["group"], block="subject_id", comparisons=[
        {"id": "c", "factor": "group", "reference": "HC", "test": "RA"}])
    assert d.columns == ["HC", "RA", "subject_id:s2", "subject_id:s3"]
    assert np.linalg.matrix_rank(d.matrix) == 4


def test_categorical_covariate_dummies_and_reference():
    units = [u("HC", batch="b1"), u("HC", batch="b2"), u("RA", batch="b3"),
             u("RA", batch="b1"), u("HC", batch="b3"), u("RA", batch="b2")]
    d = build_design(units, factors=["group"], comparisons=[],
                     covariates=[{"name": "batch", "type": "categorical", "reference": "b1"}])
    assert d.columns == ["HC", "RA", "batch:b2", "batch:b3"]


def test_numeric_covariate_and_missing_value():
    units = [u("HC", age="30"), u("HC", age="40"), u("RA", age="35"), u("RA", age="50")]
    d = build_design(units, factors=["group"], comparisons=[],
                     covariates=[{"name": "age", "type": "numeric"}])
    # 数値の共変量は中心化・尺度化して入る（cell の対比は変わらない）
    age = np.array([30.0, 40, 35, 50])
    assert d.columns[-1] == "age"
    np.testing.assert_allclose(d.matrix[:, -1], (age - age.mean()) / age.std())
    units[0].attributes.pop("age")
    with pytest.raises(DomainError) as e:
        build_design(units, factors=["group"], comparisons=[],
                     covariates=[{"name": "age", "type": "numeric"}])
    assert e.value.code == "DESIGN_INVALID"


def test_omnibus_has_cells_minus_one_columns():
    units = [u("A"), u("A"), u("B"), u("B"), u("C"), u("C")]
    d = build_design(units, factors=["group"], comparisons=[])
    assert d.omnibus.shape == (3, 2)
    assert list(d.omnibus[:, 1]) == [-1, 0, 1]


def test_empty_cell_with_two_factors_is_invalid():
    units = [u("a1", B="b1"), u("a1", B="b2"), u("a2", B="b1")]
    with pytest.raises(DomainError) as e:
        build_design(units, factors=["group", "B"], comparisons=[])
    assert e.value.code == "DESIGN_INVALID"
    assert e.value.details["empty_cells"] == ["a2:b2"]


def test_one_factor_has_no_dropped_cells():
    d = build_design([u("A"), u("B")], factors=["group"], comparisons=[])
    assert d.dropped_cells == []


def test_same_level_comparisons_are_invalid():
    for comps in (
        [{"id": "x", "factor": "group", "reference": "A", "test": "A"}],
    ):
        with pytest.raises(DomainError) as e:
            build_design([u("A"), u("B")], factors=["group"], comparisons=comps)
        assert e.value.code == "DESIGN_INVALID"
    for lv in ({"group": ["a1", "a1"], "B": ["b1", "b2"]},
               {"group": ["a1", "a2"], "B": ["b2", "b2"]}):
        with pytest.raises(DomainError) as e:
            build_design(_two_by_two(), factors=["group", "B"], comparisons=[
                {"id": "i", "kind": "interaction", "factors": ["group", "B"], "levels": lv}])
        assert e.value.code == "DESIGN_INVALID"


def test_constant_numeric_covariate_is_rank_deficient():
    """全個体で同じ値の数値共変量は cell の列と見分けられない（DESIGN_RANK_DEFICIENT）。"""
    units = [u("HC", age="30"), u("HC", age="30"), u("RA", age="30"), u("RA", age="30")]
    with pytest.raises(DomainError) as e:
        build_design(units, factors=["group"], comparisons=[],
                     covariates=[{"name": "age", "type": "numeric"}])
    assert e.value.code == "DESIGN_RANK_DEFICIENT"


def test_large_scale_numeric_covariate_passes_lm_fit_rank_check():
    """値の桁が大きい共変量（5e7 ± 1e6）でも、lm_fit と同じ基準で階数を満たす。"""
    from metabolomix.analysis.stats.limma import _is_full_rank

    rng = np.random.default_rng(1)
    cov = rng.normal(5e7, 1e6, 10)
    units = [u("A" if i < 5 else "B", protein=str(c)) for i, c in enumerate(cov)]
    d = build_design(units, factors=["group"], comparisons=[],
                     covariates=[{"name": "protein", "type": "numeric"}])
    assert _is_full_rank(d.matrix)


def test_rank_check_uses_lm_fit_criterion(monkeypatch):
    """lm_fit が拒む行列（固有値の比が 1e-13 以下）は build_design が先に DESIGN_RANK_DEFICIENT にする。"""
    from metabolomix.analysis.stats import design as module

    monkeypatch.setattr(module, "_is_full_rank", lambda x: False)
    with pytest.raises(DomainError) as e:
        build_design([u("HC"), u("HC"), u("RA"), u("RA")], factors=["group"], comparisons=[])
    assert e.value.code == "DESIGN_RANK_DEFICIENT"


def test_injection_order_covariate_is_read_from_the_unit_field():
    """注入順は試料の表の専用の欄で attributes に入らない。単位の属性から読む（r2 の MTBLS6039: DESIGN_INVALID）。"""
    orders = [3.0, 7.0, 4.0, 12.0]
    units = [U(group=g, batch=None, subject_id=None, injection_order=o, attributes={})
             for g, o in zip(["HC", "HC", "RA", "RA"], orders)]
    d = build_design(units, factors=["group"], comparisons=[],
                     covariates=[{"name": "injection_order", "type": "numeric"}])
    assert d.columns == ["HC", "RA", "injection_order"]
    x = np.array(orders)
    np.testing.assert_allclose(d.matrix[:, -1], (x - x.mean()) / x.std())
    units[0].injection_order = None
    with pytest.raises(DomainError) as e:
        build_design(units, factors=["group"], comparisons=[],
                     covariates=[{"name": "injection_order", "type": "numeric"}])
    assert e.value.code == "DESIGN_INVALID"
