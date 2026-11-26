"""POS と NEG の統合（merge / dataset_merge_polarities）。人工の解析フォルダと偽の規則で。"""
from __future__ import annotations

import json
import subprocess
import sys

import numpy as np
import pytest

from metabolomix.core import handles, session_state
from metabolomix.core.atomic_io import DomainError
from metabolomix.dataset.alignment_files import select_alignment
from metabolomix.dataset.msdial_adapter import load_msdial_folder
from metabolomix.quant import derive as qd
from metabolomix.quant import merge as qm
from metabolomix.quant import normalize as qn
from metabolomix.core import user_config
from tests.msdial_folder_fixtures import write_msdial_folder
from tests.quant_fake_rules import write_fake_rules

POLS = ("positive", "negative")


def _point(tmp_path, monkeypatch):
    folder = write_fake_rules(tmp_path / "rules")
    cfg = tmp_path / "lipidmix.local.toml"
    cfg.write_text(f"[quant]\nrules = '{folder}'\n", encoding="utf-8")
    monkeypatch.setenv("LIPIDMIX_CONFIG", str(cfg))


def _samples(names, group="A"):
    return [{"file_id": i, "name": n, "class_id": group} for i, n in enumerate(names)]


def _load(folder, names, spots, group="A"):
    write_msdial_folder(folder, spots=spots, samples=_samples(names, group))
    return load_msdial_folder(select_alignment(folder))


def _spot(name, heights, ontology="PC", mz=500.0):
    return {"name": name, "ontology": ontology, "heights": heights, "mz": mz}


def _state(ds, unit="nmol", record_id=None):
    ds.quant_state = qd.quant_state(
        normalized=unit is not None, method="internal_standard" if unit else None, unit=unit,
        record_id=record_id or f"q_{id(ds)}", steps=["normalize"] if unit else [],
        skipped=[] if unit else ["normalize"], internal_standard_ids=["0"] if unit else [])
    return ds


def _pair(tmp_path, pos_names=("S1_pos", "S2_pos", "S3_pos"),
          neg_names=("S1_neg", "S2_neg", "S3_neg"),
          root="run", unit="nmol"):
    pos = _load(tmp_path / root / "pos", list(pos_names),
                [_spot("IS-A", [10.0, 20.0, 50.0]), _spot("PC 34:1", [1.0, 2.0, 5.0], mz=600.0)])
    neg = _load(tmp_path / root / "neg", list(neg_names),
                [_spot("IS-B", [30.0, 40.0, 60.0]), _spot("PE 36:2", [3.0, 4.0, 6.0], "PE", 700.0)])
    pos.per_sample_mz = {"1": {n: 600.0 + i for i, n in enumerate(pos_names)}}
    neg.per_sample_mz = {"1": {n: 700.0 + i for i, n in enumerate(neg_names)}}
    pos.feature_tags = {"1": ["pos-tag"]}
    neg.feature_tags = {"1": ["neg-tag"]}
    pos.curation_flags = {"flags": {"1": "keep"}}
    return _state(pos, unit, "q_pos"), _state(neg, unit, "q_neg")


def _merge(pos, neg, **kw):
    kw.setdefault("polarities", POLS)
    return qm.merge(pos, neg, **kw)


def test_merge_by_polarity_token(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    merged, info = _merge(pos, neg, mapping_rows=None)
    assert info["rule"] == "polarity_token_removed"
    assert merged.sample_names == ["S1", "S2", "S3"]
    assert merged.feature_matrix.shape == (4, 3)
    assert pos.sample_names == ["S1_pos", "S2_pos", "S3_pos"]  # 元は不変
    assert pos.quant_state["steps"] == ["normalize"]


def test_neg_columns_follow_pos_order(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path, neg_names=("S2_neg", "S1_neg", "S3_neg"))
    merged, _ = _merge(pos, neg, mapping_rows=None)
    assert merged.sample_names == ["S1", "S2", "S3"]
    row = merged.feature_ids.index("negative:0")
    assert list(merged.feature_matrix[row]) == [40.0, 30.0, 60.0]  # S1 は NEG の 2 列目
    assert list(merged.feature_matrix[merged.feature_ids.index("positive:0")]) == [10.0, 20.0, 50.0]
    assert merged.detected_mask.shape == merged.feature_matrix.shape


def test_merge_stops_on_mismatched_samples(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path, neg_names=("S1_neg", "S2_neg", "S9_neg"))
    with pytest.raises(DomainError) as exc:
        _merge(pos, neg, mapping_rows=None)
    assert exc.value.code == "QUANT_MERGE_SAMPLE_MISMATCH"
    only = exc.value.details["only_in"]
    # 除いた名前の集合も揃わないので規則は名前を変えない（exact_name）。元の名前がそのまま出る
    assert exc.value.details["rule"] == "exact_name"
    assert only["positive"] == ["S1_pos", "S2_pos", "S3_pos"]
    assert only["negative"] == ["S1_neg", "S2_neg", "S9_neg"]
    assert exc.value.details["only_in_ids"] == only
    # 混在（トークンが付く側と付かない側）でも黙って部分集合にしない
    pos, neg = _pair(tmp_path, neg_names=("S1_neg", "S2_neg", "S3"), root="run2")
    merged, _ = _merge(pos, neg, mapping_rows=None)  # 付かない名前は正確一致で S2
    assert merged.sample_names == ["S1", "S2", "S3"]
    pos, neg = _pair(tmp_path, neg_names=("S1_neg", "S2_neg", "x3"), root="run3")
    with pytest.raises(DomainError):
        _merge(pos, neg, mapping_rows=None)


def _rows(pairs):
    rows = []
    for mode, src, sid in pairs:
        rows.append({"mode": mode, "source_sample": src, "sample_id": sid, "group": "A",
                     "sample_type": "sample"})
    return rows


def test_merge_with_mapping_csv(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path, neg_names=("zz", "yy", "ww"))
    rows = _rows([("positive", "S1_pos", "X1"), ("positive", "S2_pos", "X2"),
                  ("positive", "S3_pos", "X3"), ("negative", "zz", "X2"),
                  ("negative", "yy", "X1"), ("negative", "ww", "X3")])
    merged, info = _merge(pos, neg, mapping_rows=rows, mapping_input=("map.csv", "ab" * 32))
    assert info["rule"] == "mapping_csv" and merged.sample_names == ["X1", "X2", "X3"]
    row = merged.feature_ids.index("negative:0")
    assert list(merged.feature_matrix[row]) == [40.0, 30.0, 60.0]  # X1 は yy（NEG の 2 列目）
    rec = json.loads((tmp_path / "run" / "reports" / "quant"
                      / f"{info['record_id']}.json").read_text(encoding="utf-8"))
    assert rec["inputs"]["mapping:map.csv"] == "ab" * 32


def test_read_mapping(tmp_path):
    path = tmp_path / "map.csv"
    path.write_text("mode,source_sample,sample_id,group,sample_type\npos,a,S1,g,x\n",
                    encoding="utf-8")
    rows, sha = qm.read_mapping(path)
    assert rows == [{"mode": "positive", "source_sample": "a", "sample_id": "S1", "group": "g",
                     "sample_type": "x"}] and len(sha) == 64
    path.write_text("mode,source_sample\npos,a\n", encoding="utf-8")
    with pytest.raises(DomainError) as exc:
        qm.read_mapping(path)
    assert exc.value.code == "QUANT_BAD_REQUEST"
    with pytest.raises(DomainError) as exc:
        qm.read_mapping(tmp_path / "nope.csv")
    assert exc.value.code == "QUANT_MAPPING_NOT_FOUND"


def test_merge_refuses_same_polarity_and_mixed_units(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    with pytest.raises(DomainError) as exc:
        qm.merge(pos, neg, mapping_rows=None, polarities=("positive", "positive"))
    assert exc.value.code == "QUANT_MERGE_POLARITY_INVALID"
    with pytest.raises(DomainError) as exc:
        qm.merge(pos, neg, mapping_rows=None, polarities=("negative", "positive"))
    assert exc.value.code == "QUANT_MERGE_POLARITY_INVALID"
    _state(neg, "pmol")  # 単位違い
    with pytest.raises(DomainError) as exc:
        _merge(pos, neg, mapping_rows=None)
    assert exc.value.code == "QUANT_MERGE_STATE_MISMATCH"
    _state(neg, None)  # 片方だけ正規化
    with pytest.raises(DomainError) as exc:
        _merge(pos, neg, mapping_rows=None)
    assert exc.value.code == "QUANT_MERGE_STATE_MISMATCH"
    assert not (tmp_path / "run" / "reports").exists()  # 何も書かない


def test_mapping_mismatch_names_source_samples(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path, neg_names=("zz", "yy", "ww"))
    rows = _rows([("positive", "S1_pos", "X1"), ("positive", "S2_pos", "X2"),
                  ("positive", "S3_pos", "X3"), ("negative", "zz", "X1"),
                  ("negative", "yy", "X2"), ("negative", "ww", "X9")])
    with pytest.raises(DomainError) as exc:
        _merge(pos, neg, mapping_rows=rows)
    d = exc.value.details
    assert d["only_in"] == {"positive": ["S3_pos"], "negative": ["ww"]}
    assert d["only_in_ids"] == {"positive": ["X3"], "negative": ["X9"]}


def test_read_mapping_accepts_mode_aliases(tmp_path):
    path = tmp_path / "map.csv"
    path.write_text("mode,source_sample,sample_id,group,sample_type\n"
                    "POS,a,S1,g,x\nNeg,b,S1,g,x\nPositive,c,S2,g,x\nnegative,d,S2,g,x\n",
                    encoding="utf-8")
    rows, _ = qm.read_mapping(path)
    assert [r["mode"] for r in rows] == ["positive", "negative", "positive", "negative"]


def test_lock_timeout_is_busy(tmp_path, monkeypatch):
    """ロックを待ちきれなければ、ほかのツールと同じ `HANDLE_BUSY`（何もせず、新しいハンドルも作らない）。
    ロックを持つのが長い道具の仕事なら、その受付番号と道具を名指して `job_status` へ案内する。"""
    import threading
    import time

    from metabolomix.core import handle_dispatch
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    monkeypatch.setattr(handle_dispatch, "HANDLE_LOCK_WAIT", 0.2)
    held, release = threading.Event(), threading.Event()
    blocker = handles.registry.get(max(hp, hn))

    def hold():
        with blocker.lock:
            blocker.running_job = {"job_id": "job_x", "tool": "pathway_project",
                                   "since": time.monotonic()}
            held.set()
            release.wait(5)
            blocker.running_job = None
    t = threading.Thread(target=hold)
    t.start()
    held.wait(5)
    n_before = len(handles.registry.list())
    try:
        out = json.loads(_tool()(hp, hn))
    finally:
        release.set()
        t.join()
    error = out["error"]
    assert error["code"] == "HANDLE_BUSY"
    assert error["details"]["dataset_handle"] == blocker.handle_id
    assert error["details"]["job_id"] == "job_x" and error["details"]["tool"] == "pathway_project"
    assert error["required_tools"] == ["job_status"] and "job_x" in error["details"]["next"]
    assert len(handles.registry.list()) == n_before          # 何も登録していない
    ok = json.loads(_tool()(hp, hn))  # 取ったロックは戻っている
    assert ok["status"] == "merged"


class _SlowLock:
    """取るのに `delay` 秒かかるロック（取れたか・渡された待ちの上限を覚える）。"""

    def __init__(self, delay: float, ok: bool):
        self.delay, self.ok, self.timeouts, self.released = delay, ok, [], 0

    def acquire(self, blocking=True, timeout=-1):
        self.timeouts.append(timeout)
        import time
        time.sleep(self.delay)
        return self.ok

    def release(self):
        self.released += 1


def test_lock_wait_is_one_deadline_across_both_handles(tmp_path, monkeypatch):
    """2 つのハンドルのロックの待ちは合わせて最長 `HANDLE_LOCK_WAIT`（1 本ごとではない）。1 本目に時間を
    使ったら、2 本目はその残りしか待たない。待ちきれなければ取った 1 本目も放して何もしない。"""
    from metabolomix.core import handle_dispatch
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    monkeypatch.setattr(handle_dispatch, "HANDLE_LOCK_WAIT", 1.0)
    first, second = sorted((handles.registry.get(hp), handles.registry.get(hn)),
                           key=lambda h: h.handle_id)
    first.lock, second.lock = _SlowLock(0.4, True), _SlowLock(0.0, False)
    out = json.loads(_tool()(hp, hn))
    assert out["error"]["code"] == "HANDLE_BUSY"
    assert out["error"]["details"]["dataset_handle"] == second.handle_id
    assert "job_id" not in out["error"]["details"]       # 長い仕事の持ち物ではない
    assert first.lock.timeouts == [pytest.approx(1.0, abs=0.05)]
    assert 0 <= second.lock.timeouts[0] <= 0.65           # 残り（1.0 - 0.4）だけ。1 本ごとの 1.0 ではない
    assert first.lock.released == 1 and second.lock.released == 0


def test_merge_by_exact_name(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path, pos_names=("a", "b", "c"), neg_names=("b", "c", "a"))
    merged, info = _merge(pos, neg, mapping_rows=None)
    assert info["rule"] == "exact_name" and merged.sample_names == ["a", "b", "c"]
    row = merged.feature_ids.index("negative:0")
    assert list(merged.feature_matrix[row]) == [60.0, 30.0, 40.0]  # a は NEG の 3 列目


def _record(tmp_path, record_id):
    return json.loads((tmp_path / "run" / "reports" / "quant"
                       / f"{record_id}.json").read_text(encoding="utf-8"))


def test_merge_accepts_datasets_without_quant_state(tmp_path, monkeypatch):
    """dataset_quant_apply も skip も通っていない 2 つは、未正規化のまま統合して記録に書く。"""
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    pos.quant_state = neg.quant_state = None
    merged, info = _merge(pos, neg, mapping_rows=None)
    assert info["normalize"] == {"positive": "not_run", "negative": "not_run"}
    assert info["normalized"] is False and info["unit"] is None
    st = merged.quant_state
    assert st["normalized"] is False and st["method"] is None and st["unit"] is None
    assert st["steps"] == ["merge"] and st["skipped"] == [] and st["internal_standard_ids"] == []
    assert list(merged.feature_matrix[merged.feature_ids.index("negative:0")]) == [30.0, 40.0, 60.0]
    rec = _record(tmp_path, info["record_id"])
    assert rec["parent_ids"] == []  # 親の記録が無い
    assert rec["settings"]["normalize"] == {"positive": "not_run", "negative": "not_run"}
    assert rec["summary"]["normalized"] is False


def test_merge_treats_not_run_like_skipped(tmp_path, monkeypatch):
    """skip=True で飛ばした側と、正規化を通っていない側は同じ未正規化として統合する。"""
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path, unit=None)  # 両方 skip
    neg.quant_state = None
    merged, info = _merge(pos, neg, mapping_rows=None)
    assert info["normalize"] == {"positive": "skipped", "negative": "not_run"}
    assert merged.quant_state["skipped"] == ["normalize"]
    rec = _record(tmp_path, info["record_id"])
    assert rec["parent_ids"] == ["q_pos"]
    assert rec["settings"]["normalize"] == {"positive": "skipped", "negative": "not_run"}


def test_merge_still_refuses_normalized_with_not_run(tmp_path, monkeypatch):
    """片方だけ正規化済みなら、もう片方が正規化を通っていなくても混ぜない。"""
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    neg.quant_state = None
    with pytest.raises(DomainError) as exc:
        _merge(pos, neg, mapping_rows=None)
    assert exc.value.code == "QUANT_MERGE_STATE_MISMATCH"
    d = exc.value.details
    assert d["differs"]["normalized"] == [True, False] and d["differs"]["unit"] == ["nmol", None]
    assert d["normalize"] == {"positive": "applied", "negative": "not_run"}
    assert not (tmp_path / "run" / "reports").exists()  # 何も書かない


def test_merged_ids_and_origin(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    merged, _ = _merge(pos, neg, mapping_rows=None, pos_handle_id="dh_p", neg_handle_id="dh_n")
    assert merged.feature_ids == ["positive:0", "positive:1", "negative:0", "negative:1"]
    origin = merged.feature_metadata["negative:1"]["origin"]
    assert origin["polarity"] == "negative" and origin["feature_id"] == "1"
    assert origin["handle_id"] == "dh_n"
    assert origin["source_files"] and all("/" not in f and "\\" not in f
                                          for f in origin["source_files"])
    assert merged.feature_metadata["positive:1"]["name"] == "PC 34:1"
    # 副次データは両側の ID に付け替わる（derive の絞り込みで落ちない）
    assert merged.feature_tags == {"positive:1": ["pos-tag"], "negative:1": ["neg-tag"]}
    assert set(merged.feature_candidates) <= set(merged.feature_ids)
    assert merged.per_sample_mz["positive:1"] == {"S1": 600.0, "S2": 601.0, "S3": 602.0}
    assert merged.per_sample_mz["negative:1"] == {"S1": 700.0, "S2": 701.0, "S3": 702.0}
    assert set(pos.feature_tags) == {"1"}  # 元は不変
    assert merged.msdial_samples[0]["name"] == "S1"
    assert merged.roles.keys() == {"S1", "S2", "S3"} and merged.sample_meta.keys() == {"S1", "S2", "S3"}


@pytest.mark.parametrize("pos_source,neg_source,expected", [
    ("formula_adduct", "formula_adduct", "formula_adduct"),
    ("mztab", "mztab", "mztab"),
    ("formula_adduct", "mztab", "mixed"),
])
def test_merged_theoretical_mz_source(tmp_path, monkeypatch, pos_source, neg_source, expected):
    """SME の理論 m/z の出所は統合後も残す（2 極性で違えば mixed。質量精度の読み方が変わるため）。"""
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    pos.theoretical_mz_source, neg.theoretical_mz_source = pos_source, neg_source
    merged, _ = _merge(pos, neg, mapping_rows=None)
    assert merged.theoretical_mz_source == expected


def test_merged_theoretical_mz_computed_ids(tmp_path, monkeypatch):
    """計算した理論 m/z の特徴は統合後の ID で持つ（根拠バンドルが特徴ごとに来歴へ写すかを決める）。"""
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    pos.theoretical_mz_computed, neg.theoretical_mz_computed = {"1"}, set()
    merged, _ = _merge(pos, neg, mapping_rows=None)
    assert merged.theoretical_mz_computed == {"positive:1"}
    assert pos.theoretical_mz_computed == {"1"}  # 元は不変


def test_merged_quant_state_and_record(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    merged, info = _merge(pos, neg, mapping_rows=None)
    st = merged.quant_state
    assert st["normalized"] is True and st["unit"] == "nmol" and st["method"] == "internal_standard"
    assert st["steps"] == ["normalize", "merge"] and st["record_id"] == info["record_id"]
    assert st["internal_standard_ids"] == ["positive:0", "negative:0"]
    assert "curation_by_polarity" not in st  # 読み込み時の写しは持たない（選別がその場で読む）
    arf2s = st["arf2_by_polarity"]
    assert arf2s["positive"] == next(p for p in pos.source_files if p.endswith(".arf2"))
    assert arf2s["negative"] == next(p for p in neg.source_files if p.endswith(".arf2"))
    assert merged.curation_flags is None
    rec = json.loads((tmp_path / "run" / "reports" / "quant"
                      / f"{info['record_id']}.json").read_text(encoding="utf-8"))
    assert rec["step"] == "merge" and rec["parent_ids"] == ["q_pos", "q_neg"]
    assert any(p.endswith(".arf2") for p in rec["inputs"]) and len(rec["inputs"]) >= 4
    assert rec["settings"]["rules"]["digest"]


def test_merge_of_skipped_normalization(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    pos.quant_state = neg.quant_state = None
    p2, _ = qn.skip(pos, "positive")
    n2, _ = qn.skip(neg, "negative")
    merged, _ = _merge(p2, n2, mapping_rows=None)
    assert merged.quant_state["normalized"] is False
    assert merged.quant_state["skipped"] == ["normalize"]
    assert merged.quant_state["steps"] == ["merge"]


def test_record_in_common_parent(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    _merged, info = _merge(pos, neg, mapping_rows=None)
    assert (tmp_path / "run" / "reports" / "quant" / f"{info['record_id']}.json").is_file()
    assert not (tmp_path / "run" / "pos" / "reports").exists()


def test_nested_folders_need_record_folder(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos = _load(tmp_path / "run", ["S1_pos", "S2_pos", "S3_pos"], [_spot("PC 34:1", [1.0, 2.0, 3.0])])
    neg = _load(tmp_path / "run" / "neg", ["S1_neg", "S2_neg", "S3_neg"], [_spot("PE 36:2", [3.0, 4.0, 5.0], "PE")])
    _state(pos), _state(neg)
    with pytest.raises(DomainError) as exc:
        _merge(pos, neg, mapping_rows=None)
    assert exc.value.code == "QUANT_RECORD_LOCATION_REQUIRED"
    where = tmp_path / "records"
    where.mkdir()
    _merged, info = _merge(pos, neg, mapping_rows=None, folder=where)
    assert (where / "reports" / "quant" / f"{info['record_id']}.json").is_file()


def test_group_or_role_disagreement_stops(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    neg.msdial_samples[0]["group"] = "other"
    with pytest.raises(DomainError) as exc:
        _merge(pos, neg, mapping_rows=None)
    assert exc.value.code == "QUANT_MERGE_SAMPLE_CONFLICT"
    assert exc.value.details["conflicts"][0]["sample_id"] == "S1"
    pos, neg = _pair(tmp_path, root="run2")
    neg.roles[neg.sample_names[1]] = "qc"
    with pytest.raises(DomainError) as exc:
        _merge(pos, neg, mapping_rows=None)
    assert exc.value.code == "QUANT_MERGE_SAMPLE_CONFLICT"


def test_rules_unavailable(tmp_path, monkeypatch):
    pos, neg = _pair(tmp_path)
    monkeypatch.setenv("LIPIDMIX_CONFIG", str(tmp_path / "absent.toml"))
    with pytest.raises(DomainError) as exc:
        _merge(pos, neg, mapping_rows=None)
    assert exc.value.code == "quant_rules_unavailable"


# ---- derive の小さな変更 ----

def test_derive_rejects_duplicate_sample_index_and_renames_msdial_samples(tmp_path, monkeypatch):
    pos, _neg = _pair(tmp_path)
    ones = np.ones((len(pos.feature_ids), 2))
    mask = np.ones(ones.shape, dtype=bool)
    with pytest.raises(ValueError):
        qd.derive(pos, matrix=ones, detected=mask, sample_names=["a", "b"], sample_index=[0, 0],
                  state=pos.quant_state)
    new = qd.derive(pos, matrix=ones, detected=mask, sample_names=["a", "b"],
                    sample_index=[1, 0], state=pos.quant_state)
    assert [m["name"] for m in new.msdial_samples] == ["a", "b"]
    assert pos.msdial_samples[0]["name"] == "S1_pos"


# ---- ツール ----

def _open(ds, polarity):
    session_state.session.dataset = ds
    holder = handles.registry.get(session_state.session.current_handle_id)
    holder.polarity = polarity
    return holder.handle_id


def _tool():
    def run(hp, hn, mapping_csv=None, record_folder=None):
        return qm.merge_tool(handles.registry.get(hp), handles.registry.get(hn),
                             mapping_csv, record_folder)
    return run


def test_tool_merges_into_new_handle(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    out = json.loads(_tool()(hp, hn))
    assert out["status"] == "merged" and out["dataset_handle"] not in (hp, hn)
    assert out["rule"] == "polarity_token_removed" and out["n_samples"] == 3
    assert str(tmp_path) not in json.dumps(out)
    merged = handles.registry.get(out["dataset_handle"])
    assert merged.polarity is None  # 陽陰の両方なので極性は決まらない
    assert merged.source["parents"] == [hp, hn]
    assert merged.dataset.feature_metadata["negative:0"]["origin"]["handle_id"] == hn
    assert merged.arf2_path is None
    assert session_state.session.current_handle_id == out["dataset_handle"]
    assert merged.dataset.quant_state["record_id"] == out["record_id"]
    assert handles.registry.get(hp).dataset is pos  # 元のハンドルは残る


def test_tool_mismatch_needs_input_and_mapping(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path, neg_names=("zz", "yy", "ww"))
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    out = json.loads(_tool()(hp, hn))
    assert out["status"] == "needs_input" and out["reason"] == "sample_mismatch"
    assert out["rule"] == "exact_name"
    assert set(out["only_in"]) == {"positive", "negative"}
    assert sorted(out["only_in"]["negative"]) == ["ww", "yy", "zz"]
    assert "mode, source_sample, sample_id, group, sample_type" in out["how_to_answer"]
    assert not (tmp_path / "run" / "reports").exists()
    mapping = tmp_path / "map.csv"
    mapping.write_text("mode,source_sample,sample_id,group,sample_type\n"
                       "pos,S1_pos,X1,A,s\npos,S2_pos,X2,A,s\npos,S3_pos,X3,A,s\n"
                       "neg,zz,X1,A,s\nneg,yy,X2,A,s\nneg,ww,X3,A,s\n",
                       encoding="utf-8")
    ok = json.loads(_tool()(hp, hn, mapping_csv=str(mapping)))
    assert ok["status"] == "merged" and ok["rule"] == "mapping_csv"
    rec = json.loads((tmp_path / "run" / "reports" / "quant"
                      / f"{ok['record_id']}.json").read_text(encoding="utf-8"))
    assert "mapping:map.csv" in rec["inputs"]
    assert str(tmp_path) not in json.dumps(ok)


def test_tool_nested_needs_record_folder(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos = _state(_load(tmp_path / "run", ["S1_pos", "S2_pos", "S3_pos"], [_spot("PC 34:1", [1.0, 2.0, 3.0])]))
    neg = _state(_load(tmp_path / "run" / "neg", ["S1_neg", "S2_neg", "S3_neg"], [_spot("PE 36:2", [3.0, 4.0, 5.0], "PE")]))
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    out = json.loads(_tool()(hp, hn))
    assert out["status"] == "needs_input" and out["reason"] == "record_folder_required"
    assert "record_folder" in out["how_to_answer"]
    bad = json.loads(_tool()(hp, hn, record_folder=str(tmp_path / "missing")))
    assert bad["error"]["code"] == "QUANT_RECORD_FOLDER_INVALID"
    where = tmp_path / "records"
    where.mkdir()
    ok = json.loads(_tool()(hp, hn, record_folder=str(where)))
    assert ok["status"] == "merged"
    assert (where / "reports" / "quant" / f"{ok['record_id']}.json").is_file()


def test_tool_refusals_are_coded(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    hp, hn = _open(pos, "positive"), _open(neg, "positive")  # 同じ極性
    assert json.loads(_tool()(hp, hn))["error"]["code"] == "QUANT_MERGE_POLARITY_INVALID"
    hn2 = _open(_state(_pair(tmp_path, root="r2")[1], None), "negative")
    assert json.loads(_tool()(hp, hn2))["error"]["code"] in (
        "QUANT_MERGE_POLARITY_INVALID", "QUANT_MERGE_STATE_MISMATCH")


def test_tool_merges_without_normalize_step(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    pos.quant_state = neg.quant_state = None
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    out = json.loads(_tool()(hp, hn))
    assert out["status"] == "merged" and out["normalized"] is False
    assert out["normalize"] == {"positive": "not_run", "negative": "not_run"}


def test_tool_refuses_mixed_normalization_with_not_run(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    neg.quant_state = None
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    err = json.loads(_tool()(hp, hn))["error"]
    assert err["code"] == "QUANT_MERGE_STATE_MISMATCH"
    assert err["details"]["normalize"] == {"positive": "applied", "negative": "not_run"}


def test_tool_rules_unavailable_envelope(tmp_path, monkeypatch):
    pos, neg = _pair(tmp_path)
    monkeypatch.setenv("LIPIDMIX_CONFIG", str(tmp_path / "absent.toml"))
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    assert json.loads(_tool()(hp, hn))["error"]["code"] == "quant_rules_unavailable"


def test_merge_tool_registers_in_subprocess():
    code = (
        "from metabolomix.core.mcp_core import mcp\n"
        "import metabolomix.quant.tools as t\n"
        "tm = mcp._tool_manager._tools\n"
        "n = 'dataset_merge_polarities'\n"
        "assert n in t.__all__ and n in tm\n"
        "assert tm[n].annotations is not None and tm[n].output_schema is None\n"
        "assert {'positive_handle','negative_handle','mapping_csv','record_folder'} "
        "<= set(tm[n].parameters['properties'])\n"
        "print('ok')\n")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert out.returncode == 0 and "ok" in out.stdout, out.stderr


def test_merge_refuses_non_msdial_source(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    neg.source_format = "mztab"
    with pytest.raises(DomainError) as exc:
        _merge(pos, neg, mapping_rows=None)
    assert exc.value.code == "QUANT_SOURCE_UNSUPPORTED"
    assert not (tmp_path / "run" / "reports").exists()


def test_merge_accepts_selected_but_unnormalized(tmp_path, monkeypatch):
    """選別だけ通した（skip も挟めない）2 つも、未正規化どうしとして統合する。"""
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    for ds, rid in ((pos, "q_p"), (neg, "q_n")):
        ds.quant_state = qd.quant_state(normalized=False, method=None, unit=None, record_id=rid,
                                        steps=["select"], skipped=[])
    merged, info = _merge(pos, neg, mapping_rows=None)
    assert info["normalize"] == {"positive": "not_run", "negative": "not_run"}
    assert merged.quant_state["steps"] == ["select", "merge"]
    assert _record(tmp_path, info["record_id"])["parent_ids"] == ["q_p", "q_n"]


def test_merged_handle_does_not_take_a_slot(tmp_path, monkeypatch):
    """統合の派生も上限に数えない（PM レビューの 7）: 上限 2 を陽陰の 2 本が埋めていても統合できる。"""
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    cfg = tmp_path / "lipidmix.local.toml"  # _point が書いた設定に上限を足す（B-2 で環境変数は無い）
    cfg.write_text(cfg.read_text(encoding="utf-8") + "\n[server]\nmax_dataset_handles = 2\n",
                   encoding="utf-8")
    user_config._cache.clear()
    out = json.loads(_tool()(hp, hn))
    assert "error" not in out, out
    assert handles.registry.peek(out["dataset_handle"]).counts_toward_limit is False


def test_read_mapping_non_utf8_is_bad_request(tmp_path):
    path = tmp_path / "deep" / "map.csv"
    path.parent.mkdir()
    path.write_bytes("mode,source_sample,sample_id,group,sample_type\npos,試料1,S1,g,x\n"
                     .encode("cp932"))
    with pytest.raises(DomainError) as exc:
        qm.read_mapping(path)
    assert exc.value.code == "QUANT_BAD_REQUEST"
    assert "map.csv" in exc.value.message and str(path.parent) not in exc.value.message


# ---- 探索専用の印と、統合したデータセットの正規化（F4・F10） ----

def test_merge_carries_exploratory_from_either_side(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    merged, info = _merge(pos, neg, mapping_rows=None)
    assert merged.exploratory_only is False and merged.exploratory_reason is None
    assert "exploratory" not in info
    neg.exploratory_only, neg.exploratory_reason = True, "解析ジョブが完了していない（status failed）"
    merged, info = _merge(pos, neg, mapping_rows=None)  # POS だけの写しでは落ちていた
    assert merged.exploratory_only is True
    assert merged.exploratory_reason == "negative: 解析ジョブが完了していない（status failed）"
    assert info["exploratory"] == {"exploratory_only": True, "reason": merged.exploratory_reason}
    pos.exploratory_only, pos.exploratory_reason = True, None
    merged, _ = _merge(pos, neg, mapping_rows=None)
    assert merged.exploratory_reason == ("positive: incomplete analysis run (exploratory only); "
                                         "negative: 解析ジョブが完了していない（status failed）")
    assert pos.exploratory_reason is None  # 元は不変


def test_merge_takes_weaker_source_verification(tmp_path, monkeypatch):
    """出所の裏取りも POS だけの写しにしない（書き出しのメタ行で NEG の特徴まで verified を名乗る）。"""
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    pos.source_verification = neg.source_verification = "verified"
    merged, info = _merge(pos, neg, mapping_rows=None)
    assert merged.source_verification == "verified"
    assert "source_verification" not in info  # 陽陰で同じなら欄は無い
    for neg_value, expected in (("direct_unverified", "direct_unverified"),
                                ("legacy_unverified", "legacy_unverified"),
                                ("something_new", "something_new")):  # 知らない値はいちばん弱い
        neg.source_verification = neg_value
        merged, info = _merge(pos, neg, mapping_rows=None)
        assert merged.source_verification == expected
        assert info["source_verification"] == {"merged": expected, "positive": "verified",
                                               "negative": neg_value}
    pos.source_verification, neg.source_verification = "direct_unverified", "legacy_unverified"
    merged, info = _merge(pos, neg, mapping_rows=None)  # POS の側が弱くても弱いほう
    assert merged.source_verification == "direct_unverified"
    assert info["source_verification"]["merged"] == "direct_unverified"
    assert pos.source_verification == "direct_unverified"  # 元は不変
    assert neg.source_verification == "legacy_unverified"


def test_tool_merge_returns_source_verification(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    pos.source_verification, neg.source_verification = "verified", "direct_unverified"
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    out = json.loads(_tool()(hp, hn))
    assert out["source_verification"] == {"merged": "direct_unverified",
                                          "positive": "verified",
                                          "negative": "direct_unverified"}
    merged = handles.registry.get(out["dataset_handle"]).dataset
    assert merged.source_verification == "direct_unverified"


def test_tool_merge_returns_exploratory(tmp_path, monkeypatch):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    neg.exploratory_only, neg.exploratory_reason = True, "r-neg"
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    out = json.loads(_tool()(hp, hn))
    assert out["exploratory"] == {"exploratory_only": True, "reason": "negative: r-neg"}
    assert handles.registry.get(out["dataset_handle"]).dataset.exploratory_only is True


def test_merged_dataset_is_not_normalized(tmp_path, monkeypatch):
    """内部標準は極性ごとなので、統合したデータセットは正規化しない。skip=True も統合の状態
    （極性ごとの .arf2・内部標準）を消して極性を取り違えたハンドルを作るので掛けない。"""
    from metabolomix.quant.inputs import reference_input
    from tests.test_quant_normalize import REF

    _point(tmp_path, monkeypatch)
    ref = tmp_path / "ref.csv"
    ref.write_text(REF, encoding="utf-8")
    for unit, root in ((None, "run_a"), ("nmol", "run_b")):  # 未正規化どうし・正規化どうし
        pos, neg = _pair(tmp_path, unit=unit, root=root)
        merged, info = _merge(pos, neg, mapping_rows=None, pos_handle_id="dh_p",
                              neg_handle_id="dh_n")
        records = tmp_path / root / "reports" / "quant"
        before = sorted(p.name for p in records.iterdir())
        for call in (lambda: qn.preview(merged, reference_input(str(ref)), None, "positive"),
                     lambda: qn.apply(merged, reference_input(str(ref)), None, "positive"),
                     lambda: qn.skip(merged, "positive")):
            with pytest.raises(DomainError) as exc:
                call()
            assert exc.value.code == "QUANT_ALREADY_MERGED", unit
            assert exc.value.details == {"record_id": info["record_id"],
                                         "parent_handles": {"positive": "dh_p", "negative": "dh_n"}}
        assert sorted(p.name for p in records.iterdir()) == before  # 記録を書かない


# ---- アッセイ種別は両側から（最終検証 F19） ----

@pytest.mark.parametrize("pos_kind, neg_kind, expected, noted", [
    ("unknown", "unknown", "unknown", False),
    ("lipid", "lipid", "lipid", False),
    ("unknown", "lipid", "lipid", True),       # 陰イオンにだけ記録した種別を落とさない
    ("metabolite", "unknown", "metabolite", True),
    ("metabolite", "lipid", "unknown", True),  # 食い違えば、どちらの解釈規則も黙って当てない
])
def test_merge_takes_assay_kind_from_both_sides(tmp_path, monkeypatch, pos_kind, neg_kind, expected, noted):
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    pos.assay_kind, neg.assay_kind = pos_kind, neg_kind
    merged, info = _merge(pos, neg, mapping_rows=None)
    assert merged.assay_kind == expected and info["assay_kind"] == expected
    assert ("notes" in info) is noted
    if noted:
        assert len(info["notes"]) == 1 and "assay_kind" in info["notes"][0]
    if expected == "unknown" and noted:
        assert "record_objective" in info["notes"][0] and "食い違う" in info["notes"][0]
    assert (pos.assay_kind, neg.assay_kind) == (pos_kind, neg_kind)  # 元は不変


def test_tool_merge_carries_the_kind_recorded_on_the_negative_handle(tmp_path, monkeypatch):
    """陰イオンのハンドルが直近のときに record_objective(assay_kind="lipid") した（陰イオンだけが lipid）。"""
    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    handles.registry.get(hn).dataset.assay_kind = "lipid"
    out = json.loads(_tool()(hp, hn))
    assert out["status"] == "merged" and out["assay_kind"] == "lipid"
    assert any("negative の lipid" in note for note in out["notes"])
    merged = handles.registry.get(out["dataset_handle"])
    assert merged.dataset.assay_kind == "lipid"
    assert session_state.session.assay_kind == "lipid"   # 統合したハンドルが直近
    assert handles.registry.get(hp).dataset.assay_kind == "unknown"


def test_conflicting_kinds_send_the_user_to_the_parent_handles(tmp_path, monkeypatch):
    """陽陰の種別が食い違うときの注記は、誤っている側の極性のハンドルへ記録し直して統合し直すよう言う
    （レビュー V1）。統合したハンドルは陽イオンの写しで解析フォルダも陽イオンのものなので、そこへ記録すると
    陽イオンの解析フォルダの目的を書き換え、開き直した陽イオンのデータセットの種別まで変わる。注記どおりに
    すれば、陽イオンの目的は 1 バイトも変わらず、統合し直したハンドルが揃った種別を持つ。"""
    from metabolomix.core import mcp_core
    from metabolomix.tools import objective

    _point(tmp_path, monkeypatch)
    pos, neg = _pair(tmp_path)
    pos.analysis_dir = str(tmp_path / "run" / "pos")
    neg.analysis_dir = str(tmp_path / "run" / "neg")
    hp, hn = _open(pos, "positive"), _open(neg, "negative")
    objective.record_objective("study", assay_kind="metabolite", dataset_handle=hp)
    objective.record_objective("study", assay_kind="lipid", dataset_handle=hn)
    pos_file = tmp_path / "run" / "pos" / "reports" / "study.objective.md"
    before = pos_file.read_bytes()

    out = json.loads(_tool()(hp, hn))
    assert out["status"] == "merged" and out["assay_kind"] == "unknown"
    (note,) = out["notes"]
    assert "食い違う" in note and hp in note and hn in note and "統合し直す" in note
    assert out["dataset_handle"] not in note and "統合したハンドル>" not in note

    def recalled(holder_id, ds):
        return objective.recall_assay_kind(ds, mcp_core._report_dir_candidates(handles.registry.get(holder_id)))[0]

    # 注記どおり、誤っている側（陰イオン）を直して統合し直す
    objective.record_objective("study", assay_kind="metabolite", dataset_handle=hn)
    again = json.loads(_tool()(hp, hn))
    assert again["assay_kind"] == "metabolite" and "notes" not in again
    assert handles.registry.get(again["dataset_handle"]).dataset.assay_kind == "metabolite"
    # 陽イオンの解析フォルダの目的は書き換わらず、開き直したときの種別もそれぞれの記録のまま
    assert pos_file.read_bytes() == before
    assert recalled(hp, pos) == "metabolite" and recalled(hn, neg) == "metabolite"


def test_single_parent_derive_keeps_the_kind(tmp_path, monkeypatch):
    """正規化・選別の派生（親 1 つ）は親の種別をそのまま持つ。"""
    pos, _neg = _pair(tmp_path)
    pos.assay_kind = "metabolite"
    ones = np.ones((len(pos.feature_ids), 2))
    new = qd.derive(pos, matrix=ones, detected=np.ones(ones.shape, dtype=bool),
                    sample_names=["S1_pos", "S2_pos"], state=pos.quant_state)
    assert new.assay_kind == "metabolite"
