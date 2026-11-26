"""同定を「名前と証拠の水準の組」として持つ（r2 の 12）。

MS-DIAL の `low score:` の注釈も SME を持つので、SME があるだけで MS/MS が一致したとは言えない。水準は MS-DIAL の判定
（SML の `opt_global_spectrum_matched` / `opt_global_ms2_presence`）から決め、`library_msms_qualify` の判定し直しを先に使う。
名前を出す表は、一致に届かない名前を `m/z@RT（候補 X、…）` と書く。
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from metabolomix.analysis import compare_table, identity_evidence
from metabolomix.mztab import loading
from metabolomix.tools.mztab_tools import _identification_line
from metabolomix.tools.reanalysis_tools import _requalify_identity
from tests.reanalysis_fixtures import POS_FEATURES, write_mztab

CHOLINE_KEY = "OEYIOHPDSNJKLS-UHFFFAOYSA-N"


def _load(tmp_path: Path, matched):
    """特徴 1（Choline の SME あり）の MS-DIAL の判定を `matched` にした mzTab-M を読む。"""
    features = ({**POS_FEATURES[0], "matched": matched}, *({**f, "matched": None} for f in POS_FEATURES[1:]))
    return loading.load_dataset_state(mztab_path=write_mztab(tmp_path / "x.mzTab", features=features))


def test_low_score_sme_is_a_candidate_not_an_identification(tmp_path):
    ds = _load(tmp_path, matched=False)              # MS/MS はあるが一致していない（low score）
    ident = compare_table.identity_of(ds, "1")
    assert ident["id_evidence"] == "msms_low_score" and ident["name"] == "Choline"
    assert ident["display_name"] == "104.1070@1.20（候補 Choline、MS/MS の一致が弱い）"
    matched = _load(tmp_path, matched=True)
    assert compare_table.identity_of(matched, "1")["display_name"] == "Choline"
    assert identity_evidence.level_counts(ds) == {"msms_matched": 0, "msms_low_score": 1, "ms1_only": 0,
                                                  "curated": 0, "unannotated": 2}
    line = _identification_line(ds)
    assert "MS/MS 一致 0 件" in line and "MS/MS の一致が弱い 1 件" in line and "同定なし 2 件" in line


def _holder(tmp_path, matched=True):
    return SimpleNamespace(dataset=_load(tmp_path, matched=matched))


def _outcome(verdict, target_rank=1):
    return {"verdict": verdict, "target_rank": target_rank, "top1_is_target": target_rank == 1, "checks": []}


SCORED = [({"name": "Choline", "inchikey": CHOLINE_KEY}, {}),
          ({"name": "Betaine", "inchikey": "KWIUHFFTVRNATP-UHFFFAOYSA-N"}, {})]


def test_qualified_on_the_current_identity_raises_only_the_level(tmp_path):
    holder = _holder(tmp_path, matched=False)
    rules = {"target": {"inchikey_block": CHOLINE_KEY[:14]}}
    update = _requalify_identity(holder, 1, _outcome("qualified", target_rank=1), rules, SCORED, "h1")
    assert update == {"feature_id": "1", "id_evidence": "msms_matched", "name": "Choline", "rule_hash": "h1",
                      "changed": True}
    ident = compare_table.identity_of(holder.dataset, "1")
    assert ident["display_name"] == "Choline" and ident["id_evidence"] == "msms_matched"
    # 名前と InChIKey は MS-DIAL の同定のまま（食い違わない）
    assert identity_evidence.feature_inchikey(holder.dataset, "1") == CHOLINE_KEY
    assert holder.dataset.identity_requalified["1"] == {"verdict": "qualified", "rule_hash": "h1"}


def test_qualified_on_another_substance_does_not_replace_the_identity(tmp_path):
    """低スコアの Choline の特徴で Betaine（2 位）が qualified でも、同定を Betaine の確かな同定にしない（PM レビューの 1）。"""
    holder = _holder(tmp_path, matched=False)
    rules = {"target": {"inchikey_block": "KWIUHFFTVRNATP"}}
    update = _requalify_identity(holder, 1, _outcome("qualified", target_rank=2), rules, SCORED, "h1")
    assert update["changed"] is False and update["id_evidence"] == "msms_low_score" and update["name"] == "Choline"
    assert update["other_candidate_matched"] == {"name": "Betaine", "inchikey": "KWIUHFFTVRNATP-UHFFFAOYSA-N",
                                                 "rank": 2}
    assert "curation_submit" in update["note"]
    assert holder.dataset.identity_requalified == {}
    ident = compare_table.identity_of(holder.dataset, "1")
    assert ident["id_evidence"] == "msms_low_score" and ident["name"] == "Choline"
    assert identity_evidence.feature_inchikey(holder.dataset, "1") == CHOLINE_KEY


def test_not_qualified_lowers_only_the_current_identity(tmp_path):
    holder = _holder(tmp_path, matched=True)
    same = {"target": {"inchikey_block": CHOLINE_KEY[:14]}}
    other = {"target": {"inchikey_block": "KWIUHFFTVRNATP"}}
    # 別の物質を目標にして合わなかったことは、今の同定の確からしさを変えない
    assert _requalify_identity(holder, 1, _outcome("not_qualified", None), other, SCORED, "h2") is None
    assert identity_evidence.id_evidence(holder.dataset, "1") == "msms_matched"
    update = _requalify_identity(holder, 1, _outcome("not_qualified"), same, SCORED, "h3")
    assert update["id_evidence"] == "msms_low_score" and update["name"] == "Choline" and update["changed"] is True
    # 同じ特徴の後の判定は前の判定を置き換える
    _requalify_identity(holder, 1, _outcome("qualified"), same, SCORED, "h4")
    assert identity_evidence.id_evidence(holder.dataset, "1") == "msms_matched"


def test_not_evaluable_and_unknown_spots_change_nothing(tmp_path):
    holder = _holder(tmp_path, matched=False)
    rules = {"target": {"inchikey_block": CHOLINE_KEY[:14]}}
    assert _requalify_identity(holder, 1, _outcome("not_evaluable"), rules, SCORED, "h") is None
    assert _requalify_identity(holder, 999, _outcome("qualified"), rules, SCORED, "h") is None
    assert _requalify_identity(holder, None, _outcome("qualified"), rules, SCORED, "h") is None
    assert holder.dataset.identity_requalified == {}


def test_lipid_species_target_compares_the_species(tmp_path):
    ds = _load(tmp_path, matched=True)
    ds.feature_metadata["1"]["name"] = "PC 16:0_18:1"
    holder = SimpleNamespace(dataset=ds)
    rules = {"target": {"lipid_species": "PC 34:1"}}
    update = _requalify_identity(holder, 1, _outcome("not_qualified", None), rules, SCORED, "h")
    assert update is not None and update["id_evidence"] == "msms_low_score"


def test_restored_records_drop_old_upgrades_to_another_substance(tmp_path):
    """前の形の記録（別の物質の名前と InChIKey で qualified）は、ハンドルを開き直すときに捨てる。"""
    from metabolomix.tools._handle_store import _requalified_of

    ds = _load(tmp_path, matched=False)
    stored = {"1": {"verdict": "qualified", "rule_hash": "h", "name": "Betaine",
                    "inchikey": "KWIUHFFTVRNATP-UHFFFAOYSA-N"},
              "2": {"verdict": "not_qualified", "rule_hash": "g", "name": None, "inchikey": None}}
    assert _requalified_of(ds, stored) == {"2": {"verdict": "not_qualified", "rule_hash": "g"}}
    same = {"1": {"verdict": "qualified", "rule_hash": "h", "name": "Choline", "inchikey": CHOLINE_KEY}}
    assert _requalified_of(ds, same) == {"1": {"verdict": "qualified", "rule_hash": "h"}}



@pytest.mark.parametrize("name,level,rest", [
    ("low score: PC 34:1", "msms_low_score", "PC 34:1"),
    ("lowscore:PC 34:1", "msms_low_score", "PC 34:1"),
    ("No MS2: Glucose", "ms1_only", "Glucose"),
    ("w/o MS2: Glucose", "ms1_only", "Glucose"),
    ("wo MS2: Glucose", "ms1_only", "Glucose"),
    ("w/o MS1: PC 34:1", "msms_low_score", "PC 34:1"),
    ("Unsettled: PC 34:1", "msms_low_score", "PC 34:1"),
    ("PC 34:1", None, "PC 34:1"),
])
def test_markers_match_the_lipid_name_reader(name, level, rest):
    """PM レビューの 19: 印の正規表現は `lipid_identity` が外す印と同じ広さ（`w/o MS1:`・`unsettled:`・空白の違い）。"""
    from metabolomix.analysis.identity_evidence import split_marker
    assert split_marker(name) == (level, rest)
