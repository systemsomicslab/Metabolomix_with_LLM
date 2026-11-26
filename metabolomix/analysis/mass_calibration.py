"""質量のずれの較正（r2 の 4）。

データセットの質量のずれ（実測 − 理論、ppm）を、極性ごとに m/z の関数として 1 度測り、m/z の照合（目標照合・主張の
根拠・新しい知見の候補）の窓の中心と幅に当てる。ST002901 の r2 では、陰イオンの低 m/z が +11〜12 ppm ずれているのを
知りながら ±8 ppm で探し、コハク酸の単量体・ウラシル・N-アセチルグリシンを「無い」とした。窓の中心も幅も、引数で
渡さずデータから決める。

測り方: SME の rank 1 の同定（`mass_accuracy.sme_ppm`）の誤差を、付加体の符号で極性に分け、m/z の帯（`BAND_EDGES`）
ごとに中心 = 中央値、幅 = max(`MIN_WIDTH_PPM`, 切り上げ(`WIDTH_MAD_FACTOR` × MAD))（MAD に 1.4826 を掛けた 3σ。
正規分布ならほぼ全部を覆う）。使う同定は MS-DIAL が MS/MS の一致とした（`msms_matched`）ものだけ（低スコアの同定は
取り違えを含み、幅を広げる。MTBLS9365 の陽は低スコア 1,993・一致 391。PM レビューの 4）。次の順で最初に足りるものを使う:
帯の一致が `MIN_PER_BAND` 以上（`basis: "band"`）→ 極性の一致（`basis: "polarity"`）→ 帯の rank 1 すべて（低スコア込み。
`evidence: "all_rank1"`）→ 極性の rank 1 すべて → 中心 0・幅 `DEFAULT_WIDTH_PPM`（`basis: "default"`）。幅は
`MAX_WIDTH_PPM` を越えない（越えたら `capped_from_ppm` に元の幅。ST002901 の陰の [2M-H]- で 37 ppm になった）。
低スコア込みの帯と上限に当たった帯は `notes` に書く。
数値・ドメイン層の純ロジック（MCP・セッションに依存しない）。
"""
from __future__ import annotations

import math
import statistics

__all__ = ["SCHEMA", "BAND_EDGES", "DEFAULT_WIDTH_PPM", "MAX_WIDTH_PPM", "measure", "calibration_of", "window",
           "center_ppm", "polarity_of_adduct", "summary_line"]

SCHEMA = "mass-calibration.v1"
#: m/z の帯の境目（帯は [前の境目, 次の境目)）。
BAND_EDGES = (200.0, 400.0, 800.0)
#: 帯・極性の中心と幅を測る最小の同定の数。
MIN_PER_BAND = 10
#: 幅 = MAD × この数（1.4826 × 3。正規分布の 3σ）。
WIDTH_MAD_FACTOR = 3.0 * 1.4826
#: 幅の下限（ppm）。同定の誤差がそろいすぎていても、これより狭くしない。
MIN_WIDTH_PPM = 3.0
#: 幅の上限（ppm）。誤差の広がりがこれを越えても窓は広げない（質量の照合が同定として意味を持たなくなる）。
MAX_WIDTH_PPM = 15.0
#: 測れないときの幅（ppm。中心は 0）。
DEFAULT_WIDTH_PPM = 10.0
_CACHE_ATTR = "_mass_calibration_cache"


def polarity_of_adduct(adduct) -> str | None:
    """付加体の符号から極性（`positive` / `negative`）。読めなければ None。"""
    from metabolomix.msdial.adducts import parse_adduct

    parsed = parse_adduct(adduct) if isinstance(adduct, str) and adduct.strip() else None
    if parsed is None:
        return None
    return {"+": "positive", "-": "negative"}.get(parsed.polarity)


def _center_width(values: list[float]) -> tuple[float, float]:
    center = statistics.median(values)
    mad = statistics.median(abs(v - center) for v in values)
    width = max(MIN_WIDTH_PPM, float(math.ceil(WIDTH_MAD_FACTOR * mad - 1e-9)))
    return float(center), width


def _fit_of(rows: list[dict]) -> tuple[float, float] | None:
    return _center_width([r["ppm"] for r in rows]) if len(rows) >= MIN_PER_BAND else None


def _fit(rows: list[dict]) -> dict:
    matched = [r for r in rows if r.get("matched")]
    overall_matched, overall_all = _fit_of(matched), _fit_of(rows)
    bands = []
    for low, high in zip((None, *BAND_EDGES), (*BAND_EDGES, None)):
        def inside(r, low=low, high=high):
            return (low is None or r["theoretical_mz"] >= low) and (high is None or r["theoretical_mz"] < high)

        band_all = [r for r in rows if inside(r)]
        band_matched = [r for r in band_all if r.get("matched")]
        for fit, basis, evidence in ((_fit_of(band_matched), "band", "msms_matched"),
                                     (overall_matched, "polarity", "msms_matched"),
                                     (_fit_of(band_all), "band", "all_rank1"),
                                     (overall_all, "polarity", "all_rank1")):
            if fit is not None:
                break
        else:
            fit, basis, evidence = (0.0, DEFAULT_WIDTH_PPM), "default", None
        center, width = fit
        band = {"min_mz": low, "max_mz": high, "n": len(band_all), "n_matched": len(band_matched),
                "center_ppm": round(center, 2), "width_ppm": min(width, MAX_WIDTH_PPM), "basis": basis}
        if evidence is not None:
            band["evidence"] = evidence
        if width > MAX_WIDTH_PPM:
            band["capped_from_ppm"] = width
        bands.append(band)
    return {"n": len(rows), "n_matched": len(matched), "bands": bands}


def _notes(by: dict) -> list[str]:
    """低スコア込みで測った帯と、幅の上限に当たった帯（読み込みの要約と `dataset_mass_accuracy` に出す）。"""
    loose, capped = [], []
    for pol, entry in by.items():
        for band in entry["bands"]:
            if band.get("evidence") == "all_rank1":
                loose.append(f"{pol} {_range(band)}")
            if "capped_from_ppm" in band:
                capped.append(f"{pol} {_range(band)}（{band['capped_from_ppm']:g} ppm）")
    notes = []
    if loose:
        notes.append("MS/MS の一致した同定が足りないので、低スコアの同定も込みで測った帯（取り違えを含み、中心と幅が"
                     "ゆるい）: " + "、".join(loose))
    if capped:
        notes.append(f"誤差の広がりが幅の上限 {MAX_WIDTH_PPM:g} ppm を越えたので上限で切った帯（窓の外の同定がありうる）: "
                     + "、".join(capped))
    return notes


def measure(ds) -> dict:
    """データセットの較正（`mass-calibration.v1`）: `{schema, by_polarity: {極性: {n, bands: [...]}}}`。

    極性は SME の付加体の符号（読めない付加体の同定は `unknown`）。同定が無ければ `by_polarity` は空で、照合は
    中心 0・幅 `DEFAULT_WIDTH_PPM`。
    """
    from metabolomix.analysis import identity_evidence, mass_accuracy

    by: dict[str, list[dict]] = {}
    for row in mass_accuracy.sme_ppm(ds, rank=1):
        # MS-DIAL の判定（判定し直しは較正を変えない。読み込みの後に 1 度測るため）
        row["matched"] = identity_evidence.feature_evidence(ds, row["feature_id"],
                                                            requalified=False)["level"] == "msms_matched"
        by.setdefault(polarity_of_adduct(row.get("adduct")) or "unknown", []).append(row)
    fitted = {pol: _fit(rows) for pol, rows in sorted(by.items())}
    out = {"schema": SCHEMA, "by_polarity": fitted}
    notes = _notes(fitted)
    if notes:
        out["notes"] = notes
    return out


def calibration_of(ds) -> dict:
    """データセットの較正（読み込みの後に 1 度測り、データセットに覚えておく）。"""
    key = (len(getattr(ds, "feature_ids", None) or []), id(getattr(ds, "feature_candidates", None)))
    cached = getattr(ds, _CACHE_ATTR, None)
    if cached is not None and cached[0] == key:
        return cached[1]
    value = measure(ds)
    try:
        setattr(ds, _CACHE_ATTR, (key, value))
    except AttributeError:
        pass
    return value


def window(calibration: dict | None, mz: float, polarity: str | None) -> dict:
    """理論 m/z の照合の窓 `{center_ppm, width_ppm, basis}`（実測 − 理論の ppm が中心から幅の内なら入る）。

    `polarity` の較正が無く、較正が 1 つだけで、極性が分からない（`polarity` が None か、ただ 1 つの較正が
    `unknown`＝付加体の読めない同定だけ）なら、それを使う。分かっている極性に別の極性の較正は当てない（陽の目標に
    陰の較正の中心と幅を使わない。PM レビューの 15）。そのときは既定の窓。
    """
    by = (calibration or {}).get("by_polarity") or {}
    entry = by.get(polarity) if polarity else None
    if entry is None and len(by) == 1:
        only = next(iter(by))
        if polarity is None or only == "unknown":
            entry = by[only]
    if entry is None:
        return {"center_ppm": 0.0, "width_ppm": DEFAULT_WIDTH_PPM, "basis": "default"}
    for band in entry["bands"]:
        if (band["min_mz"] is None or mz >= band["min_mz"]) and (band["max_mz"] is None or mz < band["max_mz"]):
            out = {"center_ppm": band["center_ppm"], "width_ppm": band["width_ppm"], "basis": band["basis"]}
            # 低スコア込みの帯・上限で切った帯だけ印を足す（ふつうの窓の形と hash は変えない）
            if band.get("evidence") == "all_rank1":
                out["evidence"] = "all_rank1"
            if "capped_from_ppm" in band:
                out["capped_from_ppm"] = band["capped_from_ppm"]
            return out
    return {"center_ppm": 0.0, "width_ppm": DEFAULT_WIDTH_PPM, "basis": "default"}


def center_ppm(calibration: dict | None, mz: float, polarity: str | None) -> float:
    """理論 m/z の較正の中心（実測 − 理論の ppm）。"""
    return window(calibration, mz, polarity)["center_ppm"]


def summary_line(calibration: dict) -> str:
    """読み込みの要約の 1 行（極性ごとの帯の中心と幅）。"""
    by = calibration.get("by_polarity") or {}
    if not by:
        return (f"質量のずれの較正: SME の同定が無いので測れない（照合は中心 0・幅 ±{DEFAULT_WIDTH_PPM:g} ppm）")
    parts = []
    for pol, entry in by.items():
        bands = "・".join(
            f"{_range(b)} {b['center_ppm']:+.1f}±{b['width_ppm']:g}"
            + ("" if b["basis"] == "band" else f"({b['basis']})")
            + ("(低スコア込み)" if b.get("evidence") == "all_rank1" else "")
            + ("(上限)" if "capped_from_ppm" in b else "")
            for b in entry["bands"])
        n_matched = entry.get("n_matched")
        count = f"同定 {entry['n']} 件" + ("" if n_matched is None else f"・MS/MS 一致 {n_matched} 件")
        parts.append(f"{pol}（{count}）{bands}")
    line = "質量のずれの較正（ppm、m/z の帯ごとの中心±幅。MS/MS の一致した同定で測り、照合に自動で当てる）: " + "; ".join(parts)
    notes = calibration.get("notes") or []
    return line + ("。" + " ".join(notes) if notes else "")


def _range(band: dict) -> str:
    low, high = band["min_mz"], band["max_mz"]
    if low is None:
        return f"<{high:g}"
    if high is None:
        return f"≥{low:g}"
    return f"{low:g}–{high:g}"
