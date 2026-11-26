"""質量のずれの較正（r2 の 4）。

データセットの質量のずれ（実測 − 理論、ppm）を、極性ごとに m/z の関数として 1 度測り、m/z の照合（目標照合・主張の
根拠・新しい知見の候補）の窓の中心と幅に当てる。ST002901 の r2 では、陰イオンの低 m/z が +11〜12 ppm ずれているのを
知りながら ±8 ppm で探し、コハク酸の単量体・ウラシル・N-アセチルグリシンを「無い」とした。窓の中心も幅も、引数で
渡さずデータから決める。

測り方: SME の rank 1 の同定（`mass_accuracy.sme_ppm`）の誤差を、付加体の符号で極性に分け、m/z の帯（`BAND_EDGES`）
ごとに中心 = 中央値、幅 = max(`MIN_WIDTH_PPM`, 切り上げ(`WIDTH_MAD_FACTOR` × MAD))（MAD に 1.4826 を掛けた 3σ。
正規分布ならほぼ全部を覆う）。帯の同定が `MIN_PER_BAND` 未満なら、その極性の全同定の中心と幅（`basis: "polarity"`）。
極性の同定が `MIN_PER_BAND` 未満なら、中心 0・幅 `DEFAULT_WIDTH_PPM`（`basis: "default"`）。
数値・ドメイン層の純ロジック（MCP・セッションに依存しない）。
"""
from __future__ import annotations

import math
import statistics

__all__ = ["SCHEMA", "BAND_EDGES", "DEFAULT_WIDTH_PPM", "measure", "calibration_of", "window", "center_ppm",
           "polarity_of_adduct", "summary_line"]

SCHEMA = "mass-calibration.v1"
#: m/z の帯の境目（帯は [前の境目, 次の境目)）。
BAND_EDGES = (200.0, 400.0, 800.0)
#: 帯・極性の中心と幅を測る最小の同定の数。
MIN_PER_BAND = 10
#: 幅 = MAD × この数（1.4826 × 3。正規分布の 3σ）。
WIDTH_MAD_FACTOR = 3.0 * 1.4826
#: 幅の下限（ppm）。同定の誤差がそろいすぎていても、これより狭くしない。
MIN_WIDTH_PPM = 3.0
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


def _fit(rows: list[dict]) -> dict:
    values = [r["ppm"] for r in rows]
    overall = _center_width(values) if len(values) >= MIN_PER_BAND else None
    bands = []
    for low, high in zip((None, *BAND_EDGES), (*BAND_EDGES, None)):
        chosen = [r["ppm"] for r in rows
                  if (low is None or r["theoretical_mz"] >= low) and (high is None or r["theoretical_mz"] < high)]
        if len(chosen) >= MIN_PER_BAND:
            (center, width), basis = _center_width(chosen), "band"
        elif overall is not None:
            (center, width), basis = overall, "polarity"
        else:
            (center, width), basis = (0.0, DEFAULT_WIDTH_PPM), "default"
        bands.append({"min_mz": low, "max_mz": high, "n": len(chosen), "center_ppm": round(center, 2),
                      "width_ppm": width, "basis": basis})
    return {"n": len(values), "bands": bands}


def measure(ds) -> dict:
    """データセットの較正（`mass-calibration.v1`）: `{schema, by_polarity: {極性: {n, bands: [...]}}}`。

    極性は SME の付加体の符号（読めない付加体の同定は `unknown`）。同定が無ければ `by_polarity` は空で、照合は
    中心 0・幅 `DEFAULT_WIDTH_PPM`。
    """
    from metabolomix.analysis import mass_accuracy

    by: dict[str, list[dict]] = {}
    for row in mass_accuracy.sme_ppm(ds, rank=1):
        by.setdefault(polarity_of_adduct(row.get("adduct")) or "unknown", []).append(row)
    return {"schema": SCHEMA, "by_polarity": {pol: _fit(rows) for pol, rows in sorted(by.items())}}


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

    `polarity` の較正が無く、較正が 1 つの極性だけなら、それを使う（極性の分からないデータセット）。
    """
    by = (calibration or {}).get("by_polarity") or {}
    entry = by.get(polarity) if polarity else None
    if entry is None and len(by) == 1:
        entry = next(iter(by.values()))
    if entry is None:
        return {"center_ppm": 0.0, "width_ppm": DEFAULT_WIDTH_PPM, "basis": "default"}
    for band in entry["bands"]:
        if (band["min_mz"] is None or mz >= band["min_mz"]) and (band["max_mz"] is None or mz < band["max_mz"]):
            return {"center_ppm": band["center_ppm"], "width_ppm": band["width_ppm"], "basis": band["basis"]}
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
            f"{_range(b)} {b['center_ppm']:+.1f}±{b['width_ppm']:g}" + ("" if b["basis"] == "band" else f"({b['basis']})")
            for b in entry["bands"])
        parts.append(f"{pol}（同定 {entry['n']} 件）{bands}")
    return "質量のずれの較正（ppm、m/z の帯ごとの中心±幅。照合に自動で当てる）: " + "; ".join(parts)


def _range(band: dict) -> str:
    low, high = band["min_mz"], band["max_mz"]
    if low is None:
        return f"<{high:g}"
    if high is None:
        return f"≥{low:g}"
    return f"{low:g}–{high:g}"
