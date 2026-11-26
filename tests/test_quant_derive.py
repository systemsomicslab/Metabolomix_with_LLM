"""定量の派生データセット: quant_state・derive・ハンドルへの登録。"""
from __future__ import annotations

import numpy as np
import pytest

from metabolomix.core import handles, session_state
from metabolomix.core.atomic_io import DomainError
from metabolomix.mztab.dataset_state import DatasetState
from metabolomix.quant import derive as qd
from tests.config_fixtures import use_config


def _ds() -> DatasetState:
    ds = DatasetState()
    ds.source_format = "msdial_folder"
    ds.feature_ids = ["f1", "f2"]
    ds.sample_names = ["s1", "s2", "s3"]
    ds.sample_assay_ids = ["a1", "a2", "a3"]
    ds.feature_matrix = np.arange(6, dtype=float).reshape(2, 3)
    ds.detected_mask = np.ones((2, 3), dtype=bool)
    ds.feature_metadata = {"f1": {"name": "x"}, "f2": {"name": "y"}}
    ds.stat_matrices = {"mx": {}}
    ds.results = {"r": {"v": 1}}
    ds.last_pca = {"p": 1}
    ds.last_differential = {"d": 1}
    ds.roles = {"s1": "sample", "s2": "qc", "s3": "blank"}
    ds.sample_meta = {"s1": {"batch": 1}, "s2": {"batch": 2}, "s3": {"batch": 3}}
    ds.sample_ids = ["i1", "i2", "i3"]
    ds.sample_raw_paths = ["r1", "r2", "r3"]
    ds.msdial_samples = [{"name": "s1"}, {"name": "s2"}, {"name": "s3"}]
    ds.per_sample_mz = {"f1": {"s1": 1.0, "s3": 3.0}, "f2": {"s2": 2.0}}
    ds.feature_candidates = {"f1": [{"a": 1}], "f2": [{"a": 2}]}
    ds.feature_annotations = {"f1": {"l": 1}, "f2": {"l": 2}}
    ds.feature_tags = {"f1": ["t"], "f2": ["u"]}
    ds.sml_rows = [{"x": 1}]
    ds.sme_rows = [{"x": 1}]
    ds.inchikey_coverage = {"total_features": 2}
    ds.feature_qc = {"source": "arf", "n_cells": 6, "n_detected": 6, "gap_filled_rate": 0.0}
    return ds


def _state():
    return qd.quant_state(normalized=True, method="internal_standard", unit="nmol/mL",
                          record_id="rec1", steps=["normalize"], skipped=[])


def test_quant_state_shape_and_extra():
    s = qd.quant_state(normalized=False, method=None, unit=None, record_id="r",
                       steps=[], skipped=[], internal_standard_ids=["a"])
    assert s["schema"] == "lipidmix.quant-state.v1" == qd.QUANT_STATE_SCHEMA
    assert s["normalized"] is False and s["method"] is None
    assert s["internal_standard_ids"] == ["a"]


def test_derive_resets_results_and_ids():
    ds = _ds()
    ds.figures = {"group_intensity": {"kind": "group_intensity", "payload": {}}}
    ds.discarded_figures = {"volcano": ["exclusion"]}
    new = qd.derive(ds, matrix=ds.feature_matrix * 2, detected=ds.detected_mask.copy(),
                    state=_state())
    assert new is not ds and new.dataset_id != ds.dataset_id
    assert new.dataset_id.startswith("ds_")
    assert new.results == {} and new.stat_matrices == {}
    # 親の行列から描いた図と、親の除外・試料の表の更新が捨てた図の印は持ち越さない（親は変えない）
    assert new.figures == {} and new.discarded_figures == {}
    assert set(ds.figures) == {"group_intensity"} and ds.discarded_figures == {"volcano": ["exclusion"]}
    assert new.last_pca is None and new.last_differential is None
    assert new.source_format == "msdial_folder"
    assert new.quant_state["normalized"] is True
    assert float(new.feature_matrix[1, 2]) == 10.0


def test_derive_substitutes_fields_and_validates_shape():
    ds = _ds()
    new = qd.derive(ds, matrix=np.ones((1, 2)), detected=np.ones((1, 2), dtype=bool),
                    feature_ids=["f2"], feature_metadata={"f2": {"name": "y"}},
                    sample_names=["s1", "s2"], state=_state())
    assert new.feature_ids == ["f2"] and new.sample_names == ["s1", "s2"]
    with pytest.raises(ValueError):
        qd.derive(ds, matrix=np.ones((1, 2)), detected=np.ones((1, 2), dtype=bool),
                  state=_state())
    with pytest.raises(ValueError):
        qd.derive(ds, matrix=np.ones((2, 3)), detected=np.ones((2, 2), dtype=bool),
                  state=_state())


def test_derive_keeps_original_untouched():
    ds = _ds()
    before = ds.feature_matrix.copy()
    new = qd.derive(ds, matrix=ds.feature_matrix * 0, detected=ds.detected_mask,
                    state=_state())
    new.feature_metadata["f1"]["name"] = "changed"
    assert np.array_equal(ds.feature_matrix, before)
    assert ds.feature_metadata["f1"]["name"] == "x"
    assert ds.results == {"r": {"v": 1}} and ds.quant_state is None


def test_register_new_handle_becomes_current():
    ds = _ds()
    session_state.session.dataset = ds
    src_id = session_state.session.current_handle_id
    src = handles.registry.get(src_id)
    src.arf2_path, src.dcl_path = "a.arf2", "a.dcl"
    new = qd.derive(ds, matrix=ds.feature_matrix, detected=ds.detected_mask, state=_state())
    hid = qd.register(src, new, step="normalize", parent_handle_ids=[src_id])
    assert hid != src_id and session_state.session.current_handle_id == hid
    assert session_state.session.dataset is new
    assert handles.registry.get(src_id).dataset is ds  # 元は残る
    h = handles.registry.get(hid)
    assert h.polarity_source == "quant"
    assert h.source == {"kind": "quant", "step": "normalize", "parents": [src_id]}
    assert h.arf2_path == "a.arf2" and h.dcl_path == "a.dcl"
    assert h.library is not src.library


def test_register_merge_leaves_paths_none():
    ds = _ds()
    session_state.session.dataset = ds
    src = handles.registry.get(session_state.session.current_handle_id)
    src.arf2_path = "a.arf2"
    new = qd.derive(ds, matrix=ds.feature_matrix, detected=ds.detected_mask, state=_state())
    hid = qd.register(src, new, step="merge", parent_handle_ids=["x", "y"])
    assert handles.registry.get(hid).arf2_path is None


def test_derived_handles_do_not_take_a_slot(tmp_path, monkeypatch):
    """PM レビューの 7: 派生のハンドルは記録が無く追い出せないので上限に数えない（数えると、ほかのチャットに自分の
    ハンドルを閉じさせる）。上限 1 で親が埋めていても派生を足せ、派生が何本あっても読み込みの枠は親の分だけ。"""
    use_config(monkeypatch, tmp_path, {"server.max_dataset_handles": 1})
    ds = _ds()
    session_state.session.dataset = ds
    src_id = session_state.session.current_handle_id
    src = handles.registry.get(src_id)
    ids = []
    for _ in range(3):
        new = qd.derive(ds, matrix=ds.feature_matrix, detected=ds.detected_mask, state=_state())
        ids.append(qd.register(src, new, step="normalize", parent_handle_ids=[src_id]))
    assert session_state.session.current_handle_id == ids[-1]
    assert all(not handles.registry.peek(i).counts_toward_limit for i in ids)
    assert handles.registry.peek(src_id) is src
    # 記録の無い親（session）が枠を埋めているので、読み込みの枠は無い。断りは閉じるよう勧めず、ID を並べない
    with pytest.raises(DomainError) as exc:
        handles.registry.check_capacity()
    assert exc.value.code == "DATASET_HANDLE_LIMIT"
    assert "dataset_close" not in exc.value.message and "open_handles" not in exc.value.details


def test_derive_realigns_reordered_subset_by_name():
    ds = _ds()
    new = qd.derive(ds, matrix=np.ones((2, 2)), detected=np.ones((2, 2), dtype=bool),
                    sample_names=["s3", "s1"], state=_state())
    assert new.sample_assay_ids == ["a3", "a1"]
    assert new.sample_ids == ["i3", "i1"] and new.sample_raw_paths == ["r3", "r1"]
    assert new.roles == {"s3": "blank", "s1": "sample"}
    assert new.sample_meta == {"s3": {"batch": 3}, "s1": {"batch": 1}}
    assert [m["name"] for m in new.msdial_samples] == ["s3", "s1"]
    assert new.per_sample_mz == {"f1": {"s3": 3.0, "s1": 1.0}, "f2": {}}
    with pytest.raises(ValueError):
        qd.derive(ds, matrix=np.ones((2, 1)), detected=np.ones((2, 1), dtype=bool),
                  sample_names=["nope"], state=_state())


def test_derive_realigns_renamed_by_index():
    ds = _ds()
    new = qd.derive(ds, matrix=np.ones((2, 2)), detected=np.ones((2, 2), dtype=bool),
                    sample_names=["M1", "M2"], sample_index=[2, 0], state=_state())
    assert new.sample_names == ["M1", "M2"]
    assert new.sample_assay_ids == ["a3", "a1"] and new.sample_raw_paths == ["r3", "r1"]
    assert new.roles == {"M1": "blank", "M2": "sample"}
    assert new.per_sample_mz["f1"] == {"M1": 3.0, "M2": 1.0}
    with pytest.raises(ValueError):
        qd.derive(ds, matrix=np.ones((2, 2)), detected=np.ones((2, 2), dtype=bool),
                  sample_index=[0], state=_state())


def test_derive_narrowing_prunes_feature_side_data():
    ds = _ds()
    new = qd.derive(ds, matrix=np.ones((1, 3)), detected=np.ones((1, 3), dtype=bool),
                    feature_ids=["f2"], state=_state())
    assert set(new.feature_metadata) == {"f2"} and set(new.feature_candidates) == {"f2"}
    assert set(new.feature_annotations) == {"f2"} and set(new.feature_tags) == {"f2"}
    assert set(new.per_sample_mz) == {"f2"}
    assert new.sml_rows is None and new.sme_rows is None and new.inchikey_coverage == {}
    assert new.feature_qc["n_cells"] == 3 and new.feature_qc["source"] == "arf"
    # 元は触らない
    assert set(ds.feature_candidates) == {"f1", "f2"}


def test_derive_carries_exclusions_to_the_new_names_and_ids():
    """除外も名前・ID で引く欄: 改名した試料の除外は新しい名前へ写し、選ばなかった試料・特徴の除外は落とす
    （親に無い ID の除外を残すと、統計が「存在しない特徴 ID」で止まる）。"""
    ds = _ds()
    ds.excluded_samples = {"s1": "bad", "s2": "qc fail"}
    ds.excluded_features = {"f1": "contaminant", "f2": "noise"}
    new = qd.derive(ds, matrix=np.ones((1, 2)), detected=np.ones((1, 2), dtype=bool), feature_ids=["f2"],
                    sample_names=["M1", "M2"], sample_index=[2, 0], state=_state())
    assert new.excluded_samples == {"M2": "bad"}
    assert new.excluded_features == {"f2": "noise"}
    assert ds.excluded_samples == {"s1": "bad", "s2": "qc fail"}            # 元は触らない
    same = qd.derive(ds, matrix=ds.feature_matrix, detected=ds.detected_mask, state=_state())
    assert same.excluded_samples == ds.excluded_samples and same.excluded_features == ds.excluded_features


def test_derive_does_not_alias_inputs():
    ds = _ds()
    m = np.ones((2, 3))
    d = np.ones((2, 3), dtype=bool)
    st = _state()
    new = qd.derive(ds, matrix=m, detected=d, state=st)
    assert not np.shares_memory(new.feature_matrix, m)
    assert not np.shares_memory(new.detected_mask, d)
    assert new.quant_state is not st and new.quant_state == st
    assert new.feature_matrix.dtype == float and new.detected_mask.dtype == bool


def test_set_current_sets_handle_id():
    session_state.session.set_current("dh_x")
    assert session_state.session.current_handle_id == "dh_x"
    session_state.session.set_current(None)


# ---- 探索専用の印（F4） ----

def test_derive_carries_exploratory_mark():
    ds = _ds()
    ds.exploratory_only, ds.exploratory_reason = True, "解析ジョブが完了していない（status failed）"
    new = qd.derive(ds, matrix=ds.feature_matrix, detected=ds.detected_mask, state=_state())
    assert new.exploratory_only is True and new.exploratory_reason == ds.exploratory_reason
    clean = qd.derive(_ds(), matrix=ds.feature_matrix, detected=ds.detected_mask, state=_state())
    assert clean.exploratory_only is False and clean.exploratory_reason is None
    assert qd.exploratory_info(clean) == {}
    assert qd.exploratory_info(new) == {"exploratory": {"exploratory_only": True,
                                                        "reason": ds.exploratory_reason}}


def test_carry_exploratory_combines_labelled_parents():
    a, b, new = _ds(), _ds(), _ds()
    qd.carry_exploratory(new, [a, b], labels=["positive", "negative"])
    assert new.exploratory_only is False and new.exploratory_reason is None
    b.exploratory_only, b.exploratory_reason = True, "r-b"
    qd.carry_exploratory(new, [a, b], labels=["positive", "negative"])
    assert new.exploratory_only is True and new.exploratory_reason == "negative: r-b"
    a.exploratory_only = True  # 理由の無い印も、どちらの親かが分かるように既定の文面で数える
    qd.carry_exploratory(new, [a, b], labels=["positive", "negative"])
    assert new.exploratory_reason == ("positive: incomplete analysis run (exploratory only); "
                                      "negative: r-b")
    qd.carry_exploratory(new, [a])  # ラベル無しで理由も無ければ理由は None（書き出しが既定を使う）
    assert new.exploratory_only is True and new.exploratory_reason is None
