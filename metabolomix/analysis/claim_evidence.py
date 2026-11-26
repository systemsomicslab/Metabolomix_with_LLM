"""特徴どうしの関係と、1 主張の証拠の束（spec 2026-10-22 §4 の 7・8）。

数値・ドメイン層の純ロジックで、MCP にもセッションにも依存しない（DatasetState・
ライブラリの store・`.arf2` / `.dcl` のパスを引数で受ける）。

**証拠の束は決めない。** 候補の網羅の走査（付加体・許容幅を広げた走査を含む）・各候補の
照合と MS/MS の合否・関係・**規則で選んだ既定の特徴**（`dataset_feature_search` の目標照合と
同じ規則。決まらなければ `needs_input`）を 1 つにまとめるだけ。特徴を最終的に決めるのは
再解析の実行役で、その特徴での統計は analysis-spec で別に呼ぶ。

**同じ spec・同じ入力なら同じ JSON。** 時刻を入れず、並びは特徴 ID・規則の順で固定する。
"""
from __future__ import annotations

import copy
import math

import numpy as np

from metabolomix.analysis import feature_search, mass_calibration, msms_rules
from metabolomix.core.atomic_io import DomainError, canonical_hash

__all__ = ["CLAIM_SCHEMA", "build", "feature_relations", "normalize_claim_spec"]

CLAIM_SCHEMA = "claim-evidence.v1"
SPEC_SCHEMA = "claim-evidence-spec.v1"
_INVALID = "CLAIM_SPEC_INVALID"
_DEFAULT_RELATIONS = {"rt_window": 0.05, "mz_tol": 0.01, "min_r": 0.7}


def _fail(message: str, **details) -> DomainError:
    return DomainError(_INVALID, message, details)


# ---------- 特徴どうしの関係 ----------

def _heights(ds, index: int) -> list:
    row = np.asarray(ds.feature_matrix[index], dtype=float)
    return [float(v) if math.isfinite(v) else None for v in row]


def _top_candidate(ds, fid) -> dict:
    candidates = (ds.feature_candidates or {}).get(fid) or []
    return candidates[0] if candidates else {}


def formula_index(ds) -> dict:
    """SME_ID → 分子式（SME 行の `chemical_formula`。DatasetState の候補は持たないので行から引く）。"""
    out = {}
    for row in getattr(ds, "sme_rows", None) or []:
        formula = row.get("chemical_formula")
        if formula not in (None, "", "null"):
            out[str(row.get("SME_ID"))] = formula
    return out


def _text(value) -> str | None:
    return value if isinstance(value, str) and value.strip() not in ("", "null") else None


def _partner(ds, index: int, formulas: dict) -> dict:
    """関係の相手 1 つ。同定は SME rank 1、無ければ（曖昧でない）SML 注釈（MS1 だけの同定）。

    組成式は SME 行の `chemical_formula`、無ければ SML 注釈の `chemical_formula`、それも無ければ
    特徴の `formula`（解析フォルダの `.arf2` のスポットの組成式）。解析フォルダから開いたデータセットは
    SME 行を持たないので、後の 2 つが同位体の期待比の材料になる。
    """
    fid = ds.feature_ids[index]
    meta = ds.feature_metadata.get(fid) or {}
    top = _top_candidate(ds, fid)
    annotation = (getattr(ds, "feature_annotations", None) or {}).get(fid) or {}
    if annotation.get("ambiguous"):
        annotation = {}
    named = bool(top) or bool(annotation)
    formula = (_text(formulas.get(top.get("sme_id"))) or _text(annotation.get("chemical_formula"))
               or (_text(meta.get("formula")) if named else None))
    return {"spot_id": fid, "mz": meta.get("mz"), "rt": meta.get("rt"),
            "name": top.get("chemical_name") or annotation.get("name"),
            "adduct": top.get("adduct") or annotation.get("adduct"),
            "formula": formula, "heights": _heights(ds, index)}


def feature_relations(ds, feature_id: str, *, rt_window: float, mz_tol: float, min_r: float,
                      adducts: list[str], formulas: dict | None = None) -> dict:
    """同時溶出の特徴と、付加体・同位体・源内断片の関係（`curation.relations` を流用）。

    `as_ion_of`: この特徴が、相手の（付加体・同位体・源内断片の）イオンとして説明できる関係。
    `ions_of_this`: 相手が、この特徴のイオンとして説明できる関係。
    MS-DIAL のリンク（`.arf2`）は使わないので、裏付けは試料間の強度の相関だけ。強い説明（`strong`）は
    付加体・源内断片なら相関 r ≥ min_r（Δm/z と同時溶出に加えて）、同位体なら加えて強度比が組成式の
    期待比に合うこと（`curation.relations`）。
    """
    from metabolomix.curation.relations import find_relations, profile_correlation

    formulas = formula_index(ds) if formulas is None else formulas
    index_of = {fid: i for i, fid in enumerate(ds.feature_ids)}
    if feature_id not in index_of:
        raise DomainError("FEATURE_NOT_FOUND", f"特徴が無い: {feature_id!r}",
                          {"feature_ids": [feature_id]})
    target = _partner(ds, index_of[feature_id], formulas)
    if target["rt"] is None or target["mz"] is None:
        raise DomainError("FEATURE_NOT_FOUND", f"特徴 {feature_id} に m/z か RT が無い",
                          {"feature_ids": [feature_id]})
    partners = [_partner(ds, i, formulas) for i, fid in enumerate(ds.feature_ids)
                if fid != feature_id and (ds.feature_metadata.get(fid) or {}).get("rt") is not None
                and abs(ds.feature_metadata[fid]["rt"] - target["rt"]) <= rt_window + 1e-9]
    partners = [p for p in partners if p["mz"] is not None]
    coeluting = sorted(
        ({"feature_id": p["spot_id"], "mz": p["mz"], "rt": p["rt"],
          "drt": p["rt"] - target["rt"],
          "r": profile_correlation(target["heights"], p["heights"]), "name": p["name"]}
         for p in partners),
        key=lambda row: (abs(row["drt"]), row["feature_id"]))
    as_ion_of = find_relations(target, partners, adducts=adducts, rt_window=rt_window,
                               mz_tol=mz_tol, min_r=min_r, links={})
    ions_of_this = []
    for partner in partners:
        for entry in find_relations(partner, [target], adducts=adducts, rt_window=rt_window,
                                    mz_tol=mz_tol, min_r=min_r, links={}):
            ions_of_this.append({**entry, "ion": partner["spot_id"], "of": feature_id})
    ions_of_this.sort(key=lambda e: (str(e["ion"]), e["relation"]))
    for entry in as_ion_of:
        entry.pop("candidate_id", None)
    for entry in ions_of_this:
        entry.pop("candidate_id", None)
    return {"feature_id": feature_id, "coeluting": coeluting, "as_ion_of": as_ion_of,
            "ions_of_this": ions_of_this}


# ---------- 証拠の束 ----------

def _rt_offset_min(spec: dict, raw_target: dict, notes: list[str] | None) -> float | None:
    """spec の `rt_offset_min`（RT の窓の中心のずれ、分。任意）。形の誤りは `CLAIM_SPEC_INVALID`。

    目標に `rt_min` が無ければ RT の窓が無く効かないので、誤りにせず捨てて `notes` に書く（規則にも
    `rule_hash` にも入れない）。省けば None（規則は従来のまま）。
    """
    value = spec.get("rt_offset_min")
    if value is None:
        return None
    if (isinstance(value, bool) or not isinstance(value, (int, float))
            or not math.isfinite(value)):
        raise _fail(f"rt_offset_min は有限の数（分）: {value!r}", field="rt_offset_min")
    if raw_target.get("rt_min") is None:
        if notes is not None:
            notes.append("rt_offset_min は target に rt_min が無い（RT の窓が無い）ので効かず、使っていない"
                         "（規則にも rule_hash にも入れていない）。")
        return None
    return float(value)


def normalize_claim_spec(spec, *, dataset_polarity: str | None,
                         notes: list[str] | None = None, calibration: dict | None = None) -> dict:
    """claim-evidence-spec.v1 を正規化する。効かない設定は捨てて理由を `notes` に足す（渡したとき）。

    質量の窓は `calibration`（`mass_calibration.calibration_of(ds)`）の中心と幅（r2 の 4）。`ppm_offset` と
    `target.ppm` は受けるが使わない。`scan.ppm` を挙げれば、走査はその幅で較正の中心のまわりを見る（省けば `"calibrated"`）。
    """
    allowed = {"schema", "claim_id", "target", "scan", "msms", "relations", "max_candidates",
               "merge_split", "ppm_offset", "rt_offset_min"}
    if not isinstance(spec, dict) or set(spec) - allowed:
        raise _fail(f"spec の未知のキー: {sorted(set(spec or {}) - allowed)}")
    if spec.get("schema", SPEC_SCHEMA) != SPEC_SCHEMA:
        raise _fail(f"schema は {SPEC_SCHEMA}")
    claim_id = spec.get("claim_id")
    if not isinstance(claim_id, str) or not claim_id.strip():
        raise _fail("claim_id は空でない文字列", field="claim_id")
    raw_target = spec.get("target")
    if not isinstance(raw_target, dict):
        raise _fail("target は dataset_feature_search の目標と同じ形の辞書", field="target")
    raw_target = {"target_id": claim_id.strip(), **raw_target}
    # 質量の窓は較正で決まる（r2 の 4）。中心のずれ・目標の ppm は受けるが使わない
    if notes is not None:
        if "ppm_offset" in spec:
            notes.append("ppm_offset は使っていない（質量の窓の中心と幅は、読み込んだデータの質量のずれの較正で決まる。"
                         "r2 の 4）。")
        if "ppm" in raw_target:
            notes.append("target.ppm は使っていない（質量の窓の幅は較正で決まる。幅を変えて確かめるなら scan.ppm）。")
    # RT の窓の中心のずれ（任意。dataset_feature_search の rt_offset_min と同じ意味）。既定の目標と
    # 走査の全変種に同じ値を渡す（幅 rt_tol_min と delta_rt は変えない）
    rt_offset = _rt_offset_min(spec, raw_target, notes)
    target = feature_search.normalize_targets([raw_target], dataset_polarity=dataset_polarity,
                                              calibration=calibration, rt_offset_min=rt_offset)[0]

    scan = spec.get("scan") or {}
    if not isinstance(scan, dict) or set(scan) - {"ppm", "rt_tol_min", "adduct_tiers"}:
        raise _fail("scan は {ppm, rt_tol_min, adduct_tiers}", field="scan")

    def _levels(key, default):
        values = scan.get(key, default)
        if (not isinstance(values, list) or not values
                or not all(isinstance(v, (int, float)) and not isinstance(v, bool) and v > 0
                           for v in values)):
            raise _fail(f"scan.{key} は正の数のリスト", field=f"scan.{key}")
        return sorted({float(v) for v in values})

    out_scan = {"ppm": _levels("ppm", None) if "ppm" in scan else "calibrated",
                "rt_tol_min": _levels("rt_tol_min", [target["rt_tol_min"]]),
                "adduct_tiers": scan.get("adduct_tiers")}
    if out_scan["adduct_tiers"] is not None:
        if target["expected_mz"] is not None:
            raise _fail("expected_mz の目標は付加体が固定なので scan.adduct_tiers は使えない",
                        field="scan.adduct_tiers")
        # 検証は目標の正規化に任せる（読めない付加体・極性の食い違いを同じ規則で落とす）
        feature_search.normalize_targets(
            [{**raw_target, "adduct_tiers": out_scan["adduct_tiers"]}],
            dataset_polarity=dataset_polarity, calibration=calibration, rt_offset_min=rt_offset)

    msms = spec.get("msms")
    out_msms = None
    if msms is not None:
        if not isinstance(msms, dict) or set(msms) - {"top_n", "rules", "mz_tol_ppm"}:
            raise _fail("msms は {top_n, rules, mz_tol_ppm}", field="msms")
        top_n = msms.get("top_n", 10)
        if isinstance(top_n, bool) or not isinstance(top_n, int) or top_n < 1:
            raise _fail("msms.top_n は 1 以上の整数", field="msms.top_n")
        ppm = msms.get("mz_tol_ppm")
        if ppm is not None and (isinstance(ppm, bool) or not isinstance(ppm, (int, float))
                                or not math.isfinite(ppm) or ppm <= 0):
            raise _fail("msms.mz_tol_ppm は 0 より大きい有限の数（省略可）", field="msms.mz_tol_ppm")
        rules = msms.get("rules") or {}
        if "target" in rules:
            raise _fail("msms.rules.target は書かない（主張の target から決まる）",
                        field="msms.rules")
        # 種の主張は種を、InChIKey の主張は InChIKey を規則の target に渡す
        identifier = ({"lipid_species": target["lipid_species"]} if target.get("lipid_species")
                      else {"inchikey": raw_target.get("inchikey")})
        out_msms = {"top_n": top_n, "rules": msms_rules.normalize_rules(
            rules, target={**identifier, "formula": target["formula"]})}
        if ppm is not None:
            # 渡したときだけ規則に載せる（省けば前駆体の窓は library_match_feature の既定と同じ）
            out_msms["mz_tol_ppm"] = float(ppm)

    relations = spec.get("relations")
    out_relations = None
    if relations is not None:
        if not isinstance(relations, dict) or set(relations) - set(_DEFAULT_RELATIONS):
            raise _fail("relations は {rt_window, mz_tol, min_r}", field="relations")
        out_relations = {k: float(relations.get(k, v)) for k, v in _DEFAULT_RELATIONS.items()}

    max_candidates = spec.get("max_candidates", 50)
    if isinstance(max_candidates, bool) or not isinstance(max_candidates, int) or max_candidates < 1:
        raise _fail("max_candidates は 1 以上の整数", field="max_candidates")
    merge = spec.get("merge_split", True)
    if not isinstance(merge, bool):
        raise _fail("merge_split は true / false", field="merge_split")
    out = {"schema": SPEC_SCHEMA, "claim_id": claim_id.strip(), "target": target,
           "raw_target": raw_target, "scan": out_scan, "msms": out_msms,
           "relations": out_relations, "max_candidates": max_candidates}
    if merge:
        # 既定（true）だけを規則に載せる。false は v7 と同じ規則（同じ rule_hash）になる
        out["merge_split"] = True
    if rt_offset is not None:
        # 効くときだけ規則に載せる（省けば従来と同じ spec・同じ rule_hash。目標の rt_offset_min にも入る）
        out["rt_offset_min"] = rt_offset
    return out


def rule_hash(normalized: dict, merge_groups_hash: str | None = None) -> str:
    """規則の hash。`merge_split` が真なら、判定でまとめた割れの組の hash（`merge_groups_hash`）も
    入れる（同じ spec でも組が変われば別の規則。`analysis_spec.rule_hash` と同じ扱い）。偽なら v7 と同じ。"""
    rule = {k: v for k, v in normalized.items() if k != "raw_target"}
    if "lipid_species_input" in rule["target"]:
        # 種の綴り（PC 18:3_16:1 と PC 34:4）は同じ規則（feature_search.rule_hash と同じ扱い）
        rule["target"] = {k: v for k, v in rule["target"].items() if k != "lipid_species_input"}
    if normalized.get("merge_split") and merge_groups_hash is not None:
        rule["merge_groups_hash"] = merge_groups_hash
    return canonical_hash(rule)


def _spectrum_count(spectra: dict | None, units: dict[str, set[str]]) -> int | None:
    """代表 MS/MS のある単位の数。頼んでいなければ None。True の単位があればその数（分からない単位が
    あれば下限）。True が無く、分からない（None）単位が 1 つでもあれば None、全部 False なら 0。
    単位の中は、どれか True なら True、True が無く None があれば None、全部 False なら False。"""
    if spectra is None:
        return None
    states = []
    for spots in units.values():
        values = [spectra.get(fid) for fid in spots]
        states.append(True if any(v is True for v in values)
                      else None if any(v is None for v in values) else False)
    n_true = sum(s is True for s in states)
    if n_true == 0 and any(s is None for s in states):
        return None
    return n_true


def _selection(match: dict, verdicts: dict[str, str | None] | None,
               spectra: dict[str, bool | None] | None = None) -> dict:
    """目標照合の判定と段ごとの件数（`counts`）。割れの組は 1 つの候補（`match_target` の
    `merged_from`。`selected_feature_id` は残す ID、`merged_from` にその群）。

    `counts.qualified` は**規則で qualified になった特徴（質量・RT・注釈）のうち、MS/MS の合否が
    `qualified` の数**（`verdicts` は特徴 ID → `msms.qualify.verdict`。MS/MS を頼んでいない・
    ライブラリが無いときは None で、数も None。割れの組はどちらかのスポット——窓の外の
    `merge_partner` も含む——が `qualified` なら 1）。
    `counts.rule_qualified` は**規則（質量の窓・RT の窓・注釈）で qualified になった特徴の数**
    （`dataset_feature_search` の `counts.qualified` と同じ数。MS/MS があるかどうかの数ではない）。
    `counts.msms_available` は同じ値の非推奨の別名（claim-evidence.v1 の互換のため残す）。
    `counts.msms_spectrum_available` は**質量の窓に入った候補（`counts.mass` と同じ母集団。
    `merge_partner` の行を除き、割れの組は 1 つ）のうち、組のどれかのスポットに代表 MS/MS がある
    数**（`spectra` は特徴 ID → `spectrum_available`。RT の窓では絞らない。MS/MS を頼んでいないときは
    None で、数も None。`max_candidates` で打ち切られて照会していない候補は数えない）。
    """
    out = {k: match[k] for k in ("status", "reason", "selected_feature_id", "selected_adduct",
                                 "selected_evidence", "adduct_tier_used")}
    if "merged_from" in match:
        out["merged_from"] = match["merged_from"]
    counts = match["counts"]
    units: dict[str, set[str]] = {}
    for row in match["candidates"]:
        if row["qualified"]:
            # 割れの組は群の両スポット（窓の外の merge_partner も含む）を見る
            spots = row.get("merged_from") or [row["feature_id"]]
            units.setdefault(spots[0], set()).update(spots)
    mass_units: dict[str, set[str]] = {}
    for row in match["candidates"]:
        if "merge_partner" not in row.get("reasons", "").split(";"):
            spots = row.get("merged_from") or [row["feature_id"]]
            mass_units.setdefault(spots[0], set()).update(spots)
    out["counts"] = {
        "mass": counts["mass"], "rt": counts["rt"],
        "qualified": (None if verdicts is None
                      else sum(any(verdicts.get(fid) == "qualified" for fid in spots)
                               for spots in units.values())),
        "rule_qualified": counts["qualified"],
        "msms_available": counts["qualified"],
        "msms_spectrum_available": _spectrum_count(spectra, mass_units),
        "by_evidence": dict(counts["by_evidence"]),
    }
    return out


def _split(info: dict | None) -> dict | None:
    """候補の割れの相手（`alignment_qc.split_partners` の 1 件）。組に入らなければ None。

    `partners` はまとめる相手（`merge_groups`。互いに最も近い mergeable な組）で、まとめない
    特徴（`group_aligned` など）では空。`component` はすべての組の連結成分のほかの特徴（報告用）。
    """
    if info is None:
        return None
    return {"group_id": info["group_id"], "partners": list(info["partners"]),
            "type": info["type"], "mergeable": info["mergeable"],
            "component": list(info["component"])}


def _spectrum_available(spot: dict) -> bool | None:
    """spot の照会から代表 MS/MS の有無。`ok` なら True、照会して無かった（`not_found` で
    `reason` が `no_spectrum`、または無い）なら False、それ以外（`.arf2` / `.dcl` のファイル自体が
    無い `reason` の `no_arf2` / `no_dcl`、`spot_not_found` `dcl_precursor_mismatch`
    `spot_id_not_integer`、ハンドルに `.arf2` / `.dcl` が無いときの封筒）は None（有無が分からない）。"""
    status = spot.get("status")
    if status == "ok":
        return True
    if status == "not_found" and spot.get("reason") not in ("no_arf2", "no_dcl"):
        return False
    return None


def _msms_for(fid, *, store, spot_query, arf2_path, dcl_path, msms_spec,
              lbm_only: bool = False) -> dict:
    """候補 1 つの照合（`library_msms_qualify` と同じ芯）。`window` は使った前駆体の窓、`top` の行は
    `msms_rules.candidate_rows`（`delta_ppm`・下限つきの断片の本数・`.dbs` の足切り・種の経路）。
    スポットに MS-DIAL の注釈があれば `msdial_name`・`msdial_rank`・`top_differs_from_msdial` を足す。"""
    from metabolomix.library import matching

    try:
        spot_id = int(fid)
    except (TypeError, ValueError):
        return {"status": "spot_id_not_integer", "spectrum_available": None}
    # 代表スペクトルの有無はライブラリの有無によらず先に照会する
    spot = spot_query(spot_id, arf2_path=arf2_path, dcl_file=dcl_path, rt=None, ion_mode=None)
    available = _spectrum_available(spot)
    if store is None:
        if lbm_only:
            # LBM だけで同定したデータセット: ライブラリが「無い」のではなく、評価できない。
            # 理由の文は候補ごとに繰り返さず、束に 1 回（`msms_not_evaluable_reason`）。
            return {"status": "not_evaluable", "reason": "lbm_only",
                    "spectrum_available": available}
        return {"status": "no_library", "spectrum_available": available}
    if spot.get("status") != "ok":
        return {"status": spot.get("status"), "message": spot.get("message"),
                "spectrum_available": available}
    matched = matching.score_candidates(store, precursor_mz=spot["precursor_mz"], rt=spot["rt"],
                                        ion_mode=spot["ion_mode"], measured=spot["measured"],
                                        mz_tol_ppm=msms_spec.get("mz_tol_ppm"))
    ms2_tol = matched["query"]["ms2_tol"]
    top = msms_rules.candidate_rows(matched["scored"], spot["precursor_mz"], msms_spec["rules"],
                              ms2_tol=ms2_tol, cutoffs=matched["dbs_cutoffs"],
                              top_n=msms_spec["top_n"])
    if matched["status"] == "no_candidates":
        qualify = {"verdict": "not_evaluable", "checks": [], "target_rank": None,
                   "top1_is_target": False, "reason": "no_library_candidates"}
    else:
        qualify = msms_rules.qualify(matched["scored"], spot["measured"], spot["precursor_mz"],
                                     msms_spec["rules"], ms2_tol=ms2_tol)
    return {"status": matched["status"], "precursor_mz": spot["precursor_mz"],
            "window": msms_rules.query_window(matched["query"]),
            "n_measured_peaks": len(spot["measured"]), "n_candidates": matched["n_candidates"],
            **matching.msdial_agreement(matched["scored"], spot.get("msdial_annotation")),
            "top": top, "qualify": qualify, "spectrum_available": available}


def build(ds, normalized: dict, *, store, spot_query, arf2_path, dcl_path,
          dataset_polarity: str | None, library_sha256: str | None,
          no_library_reason: str | None = None) -> dict:
    """証拠の束（claim-evidence.v1）を作る。`spot_query` は `library.tools.spot_msms_query`。

    候補ごとの `split` は割れたアライメントスポットの相手（`alignment_qc.find_split_pairs` を
    既定の閾値で回した結果。`dataset_alignment_qc` の既定と同じ）。`merge_split`（spec。既定 true）
    なら、その `merge_groups` の組を既定の特徴と走査の判定で 1 つの候補として数え（候補の一覧は
    スポットごとのまま）、組の片方だけが窓に入ったときは相手も候補に足す（`scans` に
    `merge_partner`。`split`・`msms`・`relations` も相手について作る）。束の `merge_split` と
    `merge_groups_hash`（判定でまとめた組の hash）を規則の隣に置き、真のときだけ `rule_hash` に入れる。
    """
    from metabolomix.analysis.analysis_spec import merge_groups_hash
    from metabolomix.analysis import alignment_qc
    from metabolomix.analysis.result_state import dataset_fingerprint

    dataset_hash = dataset_fingerprint(ds)
    qc = alignment_qc.find_split_pairs(ds, dataset_hash=dataset_hash)
    partners = alignment_qc.split_partners(qc)
    # 判定（既定の特徴・走査）でも割れの組は 1 つの候補（dataset_feature_search の merge_split と同じ）
    merge = bool(normalized.get("merge_split"))
    if merge:
        from metabolomix.analysis import signal_groups

        # 割れの組に、同じ信号のスポット（較正の幅と RT で重なる）を足した単位（r2 の 4）
        merged_map = feature_search.merge_map(signal_groups.units_for(
            ds, alignment_qc.usable_merge_groups(qc, ds.feature_ids)[0]))
    else:
        merged_map = None
    groups_hash = merge_groups_hash(list(merged_map.values())) if merge else None
    mz_array = feature_search._feature_mz_array(ds)
    unlimited = len(ds.feature_ids) * 16 + 1
    default = feature_search.match_target(ds, normalized["target"], max_results=unlimited,
                                          mz_array=mz_array, merged_from=merged_map)
    seen: dict[str, dict] = {}

    def _collect(match, scan_label):
        for row in match["candidates"]:
            entry = seen.setdefault(row["feature_id"], {
                "feature_id": row["feature_id"], "mz": row["mz"], "rt": row["rt"],
                "evidence": set(), "adducts": set(), "annotated_name": row["annotated_name"],
                "annotated_inchikey": row["annotated_inchikey"], "scans": set()})
            entry["evidence"].add(row["evidence"])
            entry["adducts"].add(row["adduct"])
            # 割れの相手として足した行（質量の窓の外）は、その走査で見えたものと区別する
            partner = "merge_partner" in row["reasons"].split(";")
            entry["scans"].add("merge_partner" if partner else scan_label)

    _collect(default, "default")
    scan_matches = []
    raw = normalized["raw_target"]
    calibration = mass_calibration.calibration_of(ds)
    widths = normalized["scan"]["ppm"]
    # 走査の幅を挙げなければ較正の幅だけ（中心はどの水準も較正の中心）
    for ppm in ([None] if widths == "calibrated" else widths):
        for rt_tol in normalized["scan"]["rt_tol_min"]:
            variant = {**raw, "rt_tol_min": rt_tol}
            if normalized["scan"]["adduct_tiers"] is not None:
                variant["adduct_tiers"] = normalized["scan"]["adduct_tiers"]
            target = feature_search.normalize_targets([variant], dataset_polarity=dataset_polarity,
                                                      calibration=calibration, width_ppm=ppm,
                                                      rt_offset_min=normalized.get("rt_offset_min"))[0]
            match = feature_search.match_target(ds, target, max_results=unlimited,
                                                mz_array=mz_array, merged_from=merged_map)
            level = "calibrated" if ppm is None else ppm
            label = f"ppm={'calibrated' if ppm is None else format(ppm, 'g')},rt_tol_min={rt_tol:g}"
            _collect(match, label)
            scan_matches.append((level, rt_tol, match))

    order = _feature_order(ds)
    ordered = sorted(seen, key=order)
    truncated = max(0, len(ordered) - normalized["max_candidates"])
    ordered = ordered[: normalized["max_candidates"]]
    polarity = dataset_polarity
    adducts = [a for tier in feature_search.DEFAULT_ADDUCT_TIERS.get(polarity or "", [])
               for a in tier]
    formulas = formula_index(ds) if normalized["relations"] is not None else {}
    candidates = []
    for fid in ordered:
        entry = seen[fid]
        item = {"feature_id": fid, "mz": entry["mz"], "rt": entry["rt"],
                "evidence": sorted(entry["evidence"]), "adducts": sorted(entry["adducts"]),
                "annotated_name": entry["annotated_name"],
                "annotated_inchikey": entry["annotated_inchikey"],
                "scans": sorted(entry["scans"]),
                "split": _split(partners.get(fid))}
        if normalized["msms"] is not None:
            item["msms"] = _msms_for(fid, store=store, spot_query=spot_query,
                                     arf2_path=arf2_path, dcl_path=dcl_path,
                                     msms_spec=normalized["msms"],
                                     lbm_only=bool(no_library_reason))
        if normalized["relations"] is not None:
            relations = feature_relations(ds, fid, adducts=adducts, formulas=formulas,
                                          **normalized["relations"])
            item["relations"] = {"as_ion_of": relations["as_ion_of"],
                                 "ions_of_this": relations["ions_of_this"],
                                 "n_coeluting": len(relations["coeluting"])}
        candidates.append(item)

    # MS/MS の合否（counts.qualified）。頼んでいない・ライブラリが無ければ数えない（None）。
    verdicts = None
    if normalized["msms"] is not None and store is not None:
        verdicts = {c["feature_id"]: ((c["msms"].get("qualify") or {}).get("verdict"))
                    for c in candidates}
    spectra = None
    if normalized["msms"] is not None:
        spectra = {c["feature_id"]: c["msms"].get("spectrum_available") for c in candidates}
    scans = [{"ppm": ppm, "rt_tol_min": rt_tol, **_selection(match, verdicts, spectra),
              "candidate_feature_ids": sorted({r["feature_id"] for r in match["candidates"]},
                                              key=order)}
             for ppm, rt_tol, match in scan_matches]
    rule = {k: copy.deepcopy(v) for k, v in normalized.items() if k != "raw_target"}
    extra = ({"msms_not_evaluable_reason": no_library_reason}
             if no_library_reason and normalized["msms"] is not None and store is None else {})
    return {
        "schema": CLAIM_SCHEMA,
        "claim_id": normalized["claim_id"],
        "rule_hash": rule_hash(normalized, groups_hash),
        "input_fingerprint": {"dataset_hash": dataset_hash,
                              "library_sha256": library_sha256},
        "rule": rule,
        "merge_split": merge,
        "merge_groups_hash": groups_hash,
        "dataset_polarity": polarity,
        "default_selection": _selection(default, verdicts, spectra),
        "scans": scans,
        "candidates": candidates,
        "truncated": truncated,
        **extra,
    }


def _feature_order(ds):
    position = {fid: i for i, fid in enumerate(ds.feature_ids)}
    return lambda fid: (position.get(fid, len(position)), fid)
