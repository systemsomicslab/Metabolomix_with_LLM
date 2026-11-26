"""比較の要約に載せる正規化の確かめ（r2 の 3）: 内部標準の行と、ほかの正規化での同じ対比。

計算は `stats/normalization_check.py`（純計算）。ここはデータセットの名前・同定の水準を引いて、戻り値の塊・注意・記録の表を
組む（`dataset_compare` と `dataset_overview` が読む）。
"""
from __future__ import annotations

from collections import Counter

from metabolomix.analysis import compare_table, stats_records
from metabolomix.analysis.stats import normalization_check as check

__all__ = ["internal_standards_block", "sensitivity_block", "sensitivity_warning", "sensitivity_table",
           "evaluate"]

#: 戻り値に載せる行の上限（全行は記録の表）。
_LIMIT = 20


def _fmt(value) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return format(value, ".4g")
    return str(value)


def _name(ds, fid) -> tuple[str, str]:
    ident = compare_table.identity_of(ds, fid)
    return (ident.get("display_name") or "").replace("\t", " "), ident.get("id_evidence") or ""


def _excluded_standards(prepared) -> list[str]:
    step = next((s for s in prepared.steps if s.get("step") == "normalize"), None) or {}
    found = list(step.get("internal_standards_excluded") or [])
    for sub in (step.get("by_polarity") or {}).values():
        found += sub.get("internal_standards_excluded") or []
    return sorted(set(found))


def _candidate(basis: str | None, level: str | None) -> bool:
    """名前の同位体の標識だけで見分け、MS/MS の一致の無い内部標準（候補。PM レビューの 14）。"""
    return basis == "isotope_label" and level != "msms_matched"


def internal_standards_block(ds, standards: dict, prepared, rows: list[dict]) -> dict:
    """内部標準の塊（比較の要約の先頭、交絡の次に置く）。見分けられなければ `n_identified: 0` と注記。

    表には見分けた根拠 `basis` と同定の水準 `id_evidence` を出し、名前の標識だけで見分けた MS/MS の一致の無いもの
    （候補）が動いたときは言い方を弱める（同定が違えば生体の物質の差でありうる。PM レビューの 14）。"""
    if not standards:
        return {"n_identified": 0,
                "note": "内部標準を見分けられなかった（定量の換算の記録・MS-DIAL の内部標準の割り当て・名前の同位体の"
                        "標識のどれも無い）。正規化を内部標準で確かめていない。"}
    found = check.internal_standard_check(rows, standards)
    in_matrix = sorted({str(r["feature_id"]) for r in found["rows"]})
    block = {"n_identified": len(standards), "by_basis": dict(Counter(standards.values())),
             "n_in_matrix": len(in_matrix),
             "excluded_from_normalization_factors": len(_excluded_standards(prepared)),
             "n_moved": len(found["moved"])}
    if not in_matrix:
        block["note"] = "見分けた内部標準は品質の足切りで行列から落ちた（群で動くかは確かめていない）。"
        return block
    moved_ids = {(r["contrast_id"], str(r["feature_id"])) for r in found["moved"]}
    ordered = sorted(found["rows"], key=lambda r: ((r["contrast_id"], str(r["feature_id"])) not in moved_ids,
                                                   r.get("q") is None, r.get("q") or 0.0))
    header = ["contrast_id", "feature_id", "name", "basis", "id_evidence", "verdict", "log2fc", "ci_low", "ci_high",
              "q", "presence_verdict"]
    lines = ["\t".join(header)]
    for r in ordered[:_LIMIT]:
        name, level = _name(ds, r["feature_id"])
        lines.append("\t".join([str(r["contrast_id"]), str(r["feature_id"]), name,
                                _fmt(standards.get(str(r["feature_id"]))), level, _fmt(r.get("verdict")),
                                _fmt(r.get("log2fc")), _fmt(r.get("ci_low")), _fmt(r.get("ci_high")),
                                _fmt(r.get("q")), _fmt(r.get("presence_verdict"))]))
    block["rows"] = "\n".join(lines)
    if len(ordered) > _LIMIT:
        block["rows_truncated"] = True
    if found["moved"]:
        candidates = sum(1 for r in found["moved"]
                         if _candidate(standards.get(str(r["feature_id"])), _name(ds, r["feature_id"])[1]))
        block["n_moved_candidates"] = candidates
        if candidates == len(found["moved"]):
            block["warning"] = (
                f"内部標準の候補が群で動いた（{candidates} 行。名前の同位体の標識だけで見分け、MS/MS の一致は無い）。"
                "本当に内部標準なら正規化・抽出・注入のどれかが群で偏った疑いがあるが、同定が違えば生体の物質の差でも"
                "ありうる。表の id_evidence を見て、MS/MS で確かめてから結論にする（normalization_sensitivity も見る）。")
        else:
            block["warning"] = (
                f"内部標準が群で動いた（{len(found['moved'])} 行"
                + (f"。うち {candidates} 行は名前の標識だけで見分けた候補" if candidates else "")
                + "）。内部標準は足した量が同じはずなので、正規化・抽出・注入のどれかが群で偏った疑いがある。"
                "差を結論にする前に、この表（basis・id_evidence）と normalization_sensitivity を見る。")
    return block


def sensitivity_block(ds, result: dict) -> dict:
    """ほかの正規化での同じ対比の塊（向きの件数と、判定が入れ替わる特徴の先頭）。"""
    used, methods = result["used"], result["methods"]
    block = {"used": used, "methods": methods,
             **({"not_computed": result["not_computed"]} if result["not_computed"] else {}),
             "by_contrast": result["by_contrast"], "n_flipped": len(result["flips"])}
    if not result["flips"]:
        return block
    header = ["contrast_id", "feature_id", "name", "id_evidence", "kind",
              *[f"call_{m}" for m in methods], *[f"log2fc_{m}" for m in methods], f"q_{used}"]
    lines = ["\t".join(header)]
    for r in result["flips"][:_LIMIT]:
        name, level = _name(ds, r["feature_id"])
        lines.append("\t".join([r["contrast_id"], r["feature_id"], name, level, r["kind"],
                                *[_fmt(r["calls"].get(m)) for m in methods],
                                *[_fmt(r["log2fc"].get(m)) for m in methods], _fmt(r["q"].get(used))]))
    block["flipped"] = "\n".join(lines)
    if len(result["flips"]) > _LIMIT:
        block["flipped_truncated"] = True
    return block


def sensitivity_warning(result: dict) -> dict | None:
    """正規化しだいで結論が揺れる対比があれば注意（無ければ None）。"""
    contrasts = check.sensitive_contrasts(result)
    if not contrasts:
        return None
    return {"code": "normalization_sensitive", "contrasts": contrasts,
            "message": "正規化を替えると、changed の向きの多数派が入れ替わるか、向きが逆になる特徴がある"
                       "（normalization_sensitivity）。差の向きを結論にするなら、正規化しだいであることを書く。"}


def sensitivity_table(ds, result: dict):
    """記録の表 `sensitivity`（全特徴 × 全対比。方法ごとの判定・log2fc・q）。"""
    methods = result["methods"]
    columns = ("contrast_id", "feature_id", "name", "id_evidence", "kind",
               *[f"call_{m}" for m in methods], *[f"log2fc_{m}" for m in methods], *[f"q_{m}" for m in methods])
    names: dict[str, tuple[str, str]] = {}
    rows = []
    for r in result["rows"]:
        fid = r["feature_id"]
        if fid not in names:
            ident = compare_table.identity_of(ds, fid)
            names[fid] = (ident.get("name") or "", ident.get("id_evidence") or "")
        row = {"contrast_id": r["contrast_id"], "feature_id": fid, "name": names[fid][0],
               "id_evidence": names[fid][1], "kind": r["kind"]}
        for m in methods:
            row[f"call_{m}"] = r["calls"].get(m)
            row[f"log2fc_{m}"] = r["log2fc"].get(m)
            row[f"q_{m}"] = r["q"].get(m)
        rows.append(row)
    return stats_records.tsv_table("sensitivity", columns, rows,
                                   meta={"used": result["used"], "methods": methods,
                                         "not_computed": result["not_computed"] or None})


def evaluate(ds, study, spec: dict, prepared, rows: list[dict]) -> dict:
    """比較 1 回ぶんの確かめ: `{internal_standards, sensitivity, warning, table}`。"""
    result = check.sensitivity(study, spec, prepared, rows)
    return {"internal_standards": internal_standards_block(ds, study.internal_standards, prepared, rows),
            "sensitivity": sensitivity_block(ds, result),
            "warning": sensitivity_warning(result),
            "table": sensitivity_table(ds, result)}
