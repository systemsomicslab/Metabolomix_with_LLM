"""正規化の確かめ（r2 の 3）: 内部標準が群で動くか、ほかの正規化で同じ対比がどう変わるか。

MTBLS9365 の r2 では、差の向きの多数派が正規化しだいで入れ替わり（PQN では一方の群が高い特徴が多く、正規化なしでは
他方が多い）、PQN の後に内部標準が changed になっても警告が無かった。比較のたびに、使った正規化のほかに
なし・総和（tic）・PQN でも同じ対比を計算し、向きの件数と判定の入れ替わりを返す。内部標準（`StudyData.internal_standards`）
の行が群で動けば印を付ける。純計算（MCP・セッションに依存しない）。
"""
from __future__ import annotations

import statistics

from metabolomix.analysis.stats.preprocess import PreparedMatrix, normalization_variants
from metabolomix.core.atomic_io import DomainError

__all__ = ["ALTERNATIVE_METHODS", "used_method", "call_of", "internal_standard_check", "sensitivity",
           "sensitive_contrasts"]

#: 比べる正規化（使った方法のほかに、これらを計算する）。
ALTERNATIVE_METHODS = ("none", "tic", "pqn")
_CHANGED = ("up", "down")


def used_method(prepared: PreparedMatrix) -> str:
    """行列の正規化の方法（段が無ければ none）。"""
    step = next((s for s in prepared.steps if s.get("step") == "normalize"), None) or {}
    return step.get("method") or "none"


def call_of(row: dict) -> str:
    """行の判定を向きつきで: changed は log2fc の符号で `up` / `down`（倍率の無い changed は `changed`）、
    ほかは判定そのもの（`unchanged` / `inconclusive`）。"""
    verdict = row.get("verdict")
    fc = row.get("log2fc")
    if verdict == "changed" and fc is not None:
        return "up" if fc > 0 else "down"
    return str(verdict)


def internal_standard_check(rows: list[dict], standards: dict[str, str]) -> dict:
    """内部標準の行（`standards` にある特徴）と、そのうち群で動いた行（量の判定が changed か、検出の比較が changed）。

    戻り値は `{"rows": [...], "moved": [...]}`（行は比較の行そのもの）。
    """
    mine = [r for r in rows if str(r.get("feature_id")) in standards]
    moved = [r for r in mine if r.get("verdict") == "changed" or r.get("presence_verdict") == "changed"]
    return {"rows": mine, "moved": moved}


def _direction(counts: dict) -> str:
    up, down = counts["n_up"], counts["n_down"]
    return "up" if up > down else "down" if down > up else "tie"


def _counts(rows: list[dict]) -> dict:
    calls = [call_of(r) for r in rows]
    fcs = [r["log2fc"] for r in rows if r.get("log2fc") is not None]
    out = {"n_up": calls.count("up"), "n_down": calls.count("down"),
           "n_log2fc_positive": sum(1 for v in fcs if v > 0),
           "n_log2fc_negative": sum(1 for v in fcs if v < 0),
           "median_log2fc": statistics.median(fcs) if fcs else None}
    out["majority"] = _direction(out)
    return out


def _compare_rows(spec: dict, study, prepared: PreparedMatrix) -> list[dict]:
    from metabolomix.analysis.stats.spec_v2 import run_spec_v2
    run = run_spec_v2(spec, study, prepared=prepared)
    analysis = next(a for a in run["analyses"] if a["kind"] == "compare")
    return analysis["result"]["rows"]


def sensitivity(study, spec: dict, prepared: PreparedMatrix, rows: list[dict],
                methods=ALTERNATIVE_METHODS) -> dict:
    """使った行列の比較の行（`rows`）と、同じ前処理で正規化だけ替えた行列の同じ対比を比べる。

    戻り値:
    - `used`: 使った正規化。`methods`: 計算できた方法（先頭が使った方法）。`not_computed`: 方法 → 作れなかった理由。
    - `by_contrast`: 対比 ID → 方法 → `{n_up, n_down, n_log2fc_positive, n_log2fc_negative, median_log2fc, majority}`
      （`majority` は changed の向きの多数派 `up` / `down` / `tie`）。使った方法以外には、使った方法と比べた
      `n_reversed`（up と down が入れ替わる）・`n_lost`（使った方法では changed、こちらでは changed でない）・
      `n_gained`（その逆）。
    - `flips`: 判定が入れ替わる行（reversed・lost・gained のどれか。unchanged と inconclusive の入れ替わりは数えない）の
      `{contrast_id, feature_id, kind, calls: {方法: call}, log2fc: {方法: 値}, q: {方法: 値}}`。`kind` は
      `reversed` が先、`lost` / `gained`。
    - `rows`: 全行（`flips` と同じ形。`kind` は入れ替わらなければ空）。記録の表に書く。
    """
    used = used_method(prepared)
    others = [m for m in methods if m != used]
    by_method: dict[str, dict] = {used: {(r["contrast_id"], str(r["feature_id"])): r for r in rows}}
    not_computed: dict[str, str] = {}
    try:
        variants = normalization_variants(study, prepared.config, others) if others else {}
    except DomainError as exc:
        variants = {m: exc for m in others}
    for method in others:
        variant = variants.get(method)
        if isinstance(variant, DomainError):
            not_computed[method] = f"{variant.code}: {variant.message}"
            continue
        try:
            alt = _compare_rows(spec, study, variant)
        except DomainError as exc:
            not_computed[method] = f"{exc.code}: {exc.message}"
            continue
        by_method[method] = {(r["contrast_id"], str(r["feature_id"])): r for r in alt}
    computed = list(by_method)
    contrasts = list(dict.fromkeys(r["contrast_id"] for r in rows))
    by_contrast: dict[str, dict] = {}
    for cid in contrasts:
        entry = {}
        for method in computed:
            entry[method] = _counts([r for (c, _f), r in by_method[method].items() if c == cid])
        by_contrast[cid] = entry
    all_rows, flips = [], []
    for key, base in by_method[used].items():
        base_call = call_of(base)
        calls, fcs, qs = {used: base_call}, {used: base.get("log2fc")}, {used: base.get("q")}
        kinds = set()
        for method in computed[1:]:
            other = by_method[method].get(key)
            if other is None:
                continue
            call = call_of(other)
            calls[method], fcs[method], qs[method] = call, other.get("log2fc"), other.get("q")
            if base_call in _CHANGED and call in _CHANGED and call != base_call:
                kinds.add("reversed")
                by_contrast[key[0]][method]["n_reversed"] = by_contrast[key[0]][method].get("n_reversed", 0) + 1
            elif base_call in _CHANGED and call not in _CHANGED:
                kinds.add("lost")
                by_contrast[key[0]][method]["n_lost"] = by_contrast[key[0]][method].get("n_lost", 0) + 1
            elif base_call not in _CHANGED and call in _CHANGED:
                kinds.add("gained")
                by_contrast[key[0]][method]["n_gained"] = by_contrast[key[0]][method].get("n_gained", 0) + 1
        kind = next((k for k in ("reversed", "lost", "gained") if k in kinds), "")
        row = {"contrast_id": key[0], "feature_id": key[1], "kind": kind, "calls": calls, "log2fc": fcs, "q": qs}
        all_rows.append(row)
        if kind:
            flips.append(row)
    for cid, entry in by_contrast.items():
        for method in computed[1:]:
            for name in ("n_reversed", "n_lost", "n_gained"):
                entry[method].setdefault(name, 0)
    order = {"reversed": 0, "lost": 1, "gained": 2}
    flips.sort(key=lambda r: (order[r["kind"]], r["q"].get(used) is None, r["q"].get(used) or 0.0,
                              r["contrast_id"], r["feature_id"]))
    return {"used": used, "methods": computed, "not_computed": not_computed, "by_contrast": by_contrast,
            "flips": flips, "rows": all_rows}


def sensitive_contrasts(result: dict) -> list[str]:
    """正規化しだいで結論が揺れる対比: changed の向きの多数派が方法で入れ替わるか、向きが逆になる特徴がある。"""
    used = result["used"]
    out = []
    for cid, entry in result["by_contrast"].items():
        base = entry[used]["majority"]
        others = [entry[m] for m in result["methods"][1:]]
        flipped_majority = any(o["majority"] != base and "tie" not in (o["majority"], base) for o in others)
        if flipped_majority or any(o.get("n_reversed") for o in others):
            out.append(cid)
    return out
