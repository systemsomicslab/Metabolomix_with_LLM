"""比較のエンジン（統計エンジン spec §5〜§9）。

入口は `compare` の 1 つ。moderated t / F（limma 型）・welch・student・mannwhitney をすべてここから回す。

- 量（§6・§7）: 個体 × 特徴の log2（`PreparedMatrix.log2`）を検定する。欠測は欠測のまま。
  検定できるかは対比ごとに決める: 対比の reference・test の各 cell に有限値の個体が 2 以上あるときだけ検定し、
  さもなくばその行は `not_tested`（`insufficient_units`）。moderated t では、どれか 1 つの対比が検定できる
  特徴を当てはめ（limma と同じく事前分布の推定にも入る）、どの対比も検定できない特徴は外す。
  有限値の無い cell の係数は NaN になる（limma `lm.series` の NA 係数）。omnibus の F は全 cell に
  有限値の個体が 2 以上ある特徴だけに出す。
- 出方（§5）: `detected_units` があれば、単純な対比ごとに検出の例数の Fisher の正確検定。補正は量とは別に、
  対比ごとに Fisher の p を持つ特徴全体で掛ける（`presence_q`。量の q とは別の母集団）。
- 量を判定できない特徴（r2 の 1）: 対比のどれかの群（cell）で実検出の割合が `min_detected_fraction` 未満なら
  `quantity_judgeable=false` で、**量の比較として計算しない**: 当てはめにも事前分布の推定にも、量の補正の母集団にも
  入れず、行の log2fc・SE・CI・統計量・p・q・群の平均を空（None）にし、`status="not_quantified"`
  （`reason="quantity_not_judgeable"`）・`effect_kind="presence"` にする。その行の効果は検出の比較
  （`detected_reference` / `n_units_reference` 対 `detected_test` / `n_units_test` と `presence_p` / `presence_q`、
  `presence_verdict`）。埋め値で支えた差を量の差として表に写させない（r2 の 7 本のうち 6 本で起きた）。
  omnibus と要因の F も、全 cell で量を判定できる特徴だけに出す。判定は `inconclusive`（`quantity_not_judgeable`）。
- 多重比較の補正（`p_adjust`）: `bh`（既定。BH の q）/ `bonferroni` / `holm`（FWER の調整 p）/ `none`（p そのもの）。
  補正した値はどれも行の `q` に入り（判定もその値で読む）、方法は結果の `p_adjust_method` に書く。量・出方・
  omnibus・要因の F のすべてに同じ方法を当てる。
- 判定（§7・§15）: ①検定していない・§5 の印・補正の母集団の外（q が無い）→ `inconclusive`、②q ≤ 閾値 → `changed`、
  ③区間が ±幅の内 → `unchanged`、④それ以外 → `inconclusive`。区間が無ければ `unchanged` にしない。
- 補正の母集団（§8。名前は `bh_population` のまま）と交絡（§9）の表を結果に必ず書く。交絡では止めない（既定
  `allow_confounded=True`）: 全対比の群をまとめた表に加え、対比ごとの交絡（`confounding.by_contrast`）を書く。
  対比の `confounded` は 3 値: `true`＝その対比の群だけで見て完全交絡、`false`＝完全交絡ではない（部分・なし・
  単一バッチ）、`None`＝評価できない（バッチが不明な個体がある。「交絡なし」ではない）。
  `allow_confounded=False` を明示したときだけ、まとめた表かどれかの対比が完全交絡なら STATISTIC_CONFOUNDED で止める。
- 片群一定（D4）: 対比の群（cell）のどれかで、**読んだ値**（注入ごと。ドリフト補正・正規化・反復のまとめの前。
  `PreparedMatrix.sample_raw_values`）の有限の正値が 2 注入以上あり、すべて同じ（相対の丸めの誤差の内。埋め値の
  疑い）なら、行の `constant_in_group` にその cell を挙げ、件数を警告 `constant_in_group` に出す（判定は変えない）。
  判定の規則は v1 と共有（`spec_statistics.constant_columns`）。正規化の係数は試料ごとに違うので、検定する log2 で
  調べると埋め値が見えなくなる。読んだ値を持たない行列（外から作ったもの）は、個体の log2 の分散で調べる。
- 要因の F（2 因子以上・moderated t）: 主効果と交互作用（多水準を含む）の moderated F を `factorial` に返す。
  向きと log2fc を持たないので比較の行とは別の欄（omnibus と同じ扱い）。

MCP・セッションには依存しない。数字は丸めない（非有限は None。ただし F の分母の自由度 `df2` は、事前分布の
自由度 `df_prior` が ∞ なら `inf` のまま残す——F の参照分布は χ²(df1)/df1 の極限で、「計算していない」ではない）。
"""
from __future__ import annotations

import math
import warnings as _warnings
from types import SimpleNamespace

import numpy as np
from scipy import stats

from metabolomix.analysis import spec_statistics
from metabolomix.analysis.stats.confounding import (FILE_ORDER_WARNING, assert_not_confounded,
                                                    confounding_report)
from metabolomix.analysis.stats.design import Design, build_design, factorial_effects, unit_value
from metabolomix.analysis.stats.limma import contrasts_fit, ebayes, lm_fit
from metabolomix.analysis.stats.preprocess import PreparedMatrix
from metabolomix.core.atomic_io import DomainError

__all__ = ["TESTS", "EFFECT_SIZES", "BH_POPULATIONS", "P_ADJUST_METHODS", "SCHEMA", "CI_LEVEL",
           "adjust_p_values", "compare"]

TESTS = ("moderated_t", "welch", "student", "mannwhitney")
EFFECT_SIZES = ("log2_mean_difference", "arithmetic_mean_ratio")
BH_POPULATIONS = ("matrix", "annotated", "reported")
#: 多重比較の補正の方法（R の `p.adjust` の "BH" / "bonferroni" / "holm" / "none" と同じ値）。
P_ADJUST_METHODS = ("bh", "bonferroni", "holm", "none")
SCHEMA = "stats-compare.v1"
CI_LEVEL = 0.95
_MIN_UNITS = 2

_EFFECT_TEXT = {
    ("log2_mean_difference", True): "線形モデルの対比の係数（log2 の上の平均差＝幾何平均比の log2）。"
                                    "区間はモデルの SE と moderated の自由度から。正なら test が高い。",
    ("log2_mean_difference", False): "群の log2 平均の差（test − reference。幾何平均比の log2）。正なら test が高い。",
    ("arithmetic_mean_ratio", True): "log2(mean(2**test) / mean(2**reference))（算術平均比の log2。"
                                     "交互作用では cell の算術平均の log2 に対比の係数を掛けて足す）。区間はデルタ法"
                                     "（cell の算術平均の log2 の分散 s²/(n m² ln²2)、自由度は Welch–Satterthwaite）。",
}
_EFFECT_TEXT[("arithmetic_mean_ratio", False)] = _EFFECT_TEXT[("arithmetic_mean_ratio", True)]
#: mannwhitney の log2_mean_difference の効果（平均の差でなく位置のずれ）。
_HODGES_LEHMANN_TEXT = ("Hodges–Lehmann の推定（test − reference の log2 の値の全組の差の中央値。位置のずれの log2）。"
                        "区間は Mann–Whitney の U の分布から（Moses。個体が少なく作れなければ null と "
                        "ci_unavailable_reason=too_few_units_for_rank_ci）。正なら test が高い。")


def _effect_text(effect_size: str, test: str) -> str:
    if effect_size == "log2_mean_difference" and test == "mannwhitney":
        return _HODGES_LEHMANN_TEXT
    return _EFFECT_TEXT[(effect_size, test == "moderated_t")]


def _ruled_out(row: dict) -> None:
    """区間が否定する変化の大きさ（r2 の 2）。`rules_out_up_fc` は test/reference がこの倍率を超えることを、
    `rules_out_down_fc` は 1/この倍率を下回ることを、95% の区間が否定する（区間が無ければ null）。"""
    lo, hi = row.get("ci_low"), row.get("ci_high")
    row["rules_out_up_fc"] = _num(2.0 ** hi) if hi is not None else None
    row["rules_out_down_fc"] = _num(2.0 ** -lo) if lo is not None else None


#: 否定できる変化の大きさの分布に出す分位点。
_RULED_OUT_QUANTILES = (("min", 0.0), ("p10", 0.1), ("p25", 0.25), ("median", 0.5), ("p75", 0.75),
                        ("p90", 0.9), ("max", 1.0))


def ruled_out_change(rows: list[dict], cids, equivalence_fc: float) -> dict:
    """対比ごとの「この比較で否定できる変化の大きさ」（r2 の 2）。

    検定して変化と判定しなかった行（`verdict` が changed でない行）の `max(rules_out_up_fc, rules_out_down_fc)`（増えても
    減ってもこの倍率を超える変化は区間が否定する）の分位点 `fc_quantiles`、その行のうち区間のある行と無い行の数、否定できる
    大きさが同等の幅（`equivalence_fc`）より小さい行の数 `n_within_equivalence`（区間が同等の幅に収まる行。q が閾値を超えれば
    unchanged になる行）。changed の行は `n_changed` に別に数え、分布に入れない: 区間が 0 を含まないので、その行の
    `rules_out_*` は「無変化の否定」ではなく変化の大きさの上端で、混ぜると「この比較で否定できる大きさ」が大きく見える
    （PM レビューの 10）。`n_tested = n_changed + n_with_ci + n_without_ci`。"""
    out = {}
    for cid in cids:
        tested = [r for r in rows if r["contrast_id"] == cid and r["status"] == "tested"]
        changed = [r for r in tested if r.get("verdict") == "changed"]
        rest = [r for r in tested if r.get("verdict") != "changed"]
        values = sorted(max(r["rules_out_up_fc"], r["rules_out_down_fc"]) for r in rest
                        if r.get("rules_out_up_fc") is not None and r.get("rules_out_down_fc") is not None)
        out[cid] = {
            "n_tested": len(tested), "n_changed": len(changed), "n_with_ci": len(values),
            "n_without_ci": len(rest) - len(values),
            "fc_quantiles": ({name: round(float(np.quantile(values, q)), 3) for name, q in _RULED_OUT_QUANTILES}
                             if values else None),
            "equivalence_fc": equivalence_fc,
            "n_within_equivalence": sum(1 for v in values if v < equivalence_fc),
        }
    return out


def _spec_invalid(message: str, **details) -> DomainError:
    return DomainError("STATISTIC_SPECIFICATION_INVALID", message, details)


def _num(x) -> float | None:
    """有限なら float、それ以外（None・NaN・inf）は None。"""
    if x is None:
        return None
    x = float(x)
    return x if math.isfinite(x) else None


def adjust_p_values(pvalues: list, method: str = "bh") -> list:
    """多重比較の補正（R の `p.adjust` と同じ値）。None・非有限は母集団に入れず None を返す。

    `bh` は Benjamini–Hochberg の q、`bonferroni` は `min(1, m·p)`、`holm` は Holm の段階的な調整
    （`cummax((m − i + 1)·p_(i))` を 1 で頭打ち）、`none` は p そのもの。m は有限の p の数。
    """
    if method == "bh":
        return spec_statistics.bh(pvalues)
    if method not in P_ADJUST_METHODS:
        raise ValueError(f"p_adjust は {P_ADJUST_METHODS} のどれか: {method!r}")
    index = [i for i, p in enumerate(pvalues) if p is not None and math.isfinite(p)]
    out: list = [None] * len(pvalues)
    if not index:
        return out
    p = np.array([pvalues[i] for i in index], dtype=float)
    m = len(p)
    if method == "none":
        adjusted = p
    elif method == "bonferroni":
        adjusted = np.minimum(p * m, 1.0)
    else:
        order = np.argsort(p, kind="stable")
        ranked = np.minimum(np.maximum.accumulate(p[order] * (m - np.arange(m))), 1.0)
        adjusted = np.empty(m)
        adjusted[order] = ranked
    for i, value in zip(index, adjusted):
        out[i] = float(value)
    return out


def _q_interpretation(narrowed: bool, method: str) -> str:
    """`q` の読み方: 補正の母集団がデータの全特徴より狭ければ（除外・注釈のある特徴だけ・報告した特徴だけ）方法に
    よらず再現の確かめ（`reproduction_only`）、それ以外は方法ごと（FDR / FWER / 補正なし）。宣言の名前では決めない。"""
    if narrowed:
        return "reproduction_only"
    return {"bh": "discovery_fdr", "bonferroni": "fwer", "holm": "fwer", "none": "unadjusted"}[method]


def bh_population_block(name: str, feature_ids: list[str], population: set, excluded, *,
                        dropped_by_select: int = 0) -> dict:
    """補正の母集団の素性（r2 の 5）: `n_features_matrix`（前処理の足切りの後に行列に残った特徴の数）・`narrowed_by`
    （全特徴より狭めたもの: `exclude_features`＝入力の除外〔`dataset_exclude` を含む。足切りでどのみち落ちる除外は
    数えない〕・`select_features`＝定量の選別の派生のハンドル〔落とした特徴があるとき〕・`annotated`・`reported`。
    狭めていなければ空）・`excluded_feature_ids`（母集団を狭めた除外の特徴）・`feature_ids`（`annotated` / `reported` で
    狭めたとき、母集団の特徴。行列の順）。PM レビューの 16。"""
    excluded = list(excluded or ())
    narrowed_by = ["exclude_features"] if excluded else []
    if dropped_by_select:
        narrowed_by.append("select_features")
    inside = [f for f in feature_ids if f in population]
    subset = name != "matrix" and len(inside) < len(feature_ids)
    if subset:
        narrowed_by.append(name)
    return {"n_features_matrix": len(feature_ids), "narrowed_by": narrowed_by,
            "excluded_feature_ids": excluded, "feature_ids": inside if subset else None}


def _model_value(unit, name: str, *, block: bool = False) -> str | None:
    """design._value と同じ読み方で値を読む（`design.unit_value`）。無ければ None。"""
    return unit_value(unit, name, block=block)


def _validate(test, effect_size, bh_population, reported_feature_ids, q_threshold,
              equivalence_fc, min_detected_fraction, factors, comparisons, covariates, block,
              method="bh"):
    if method not in P_ADJUST_METHODS:
        raise _spec_invalid(f"p_adjust は {P_ADJUST_METHODS} のどれか", field="p_adjust", value=method)
    if test not in TESTS:
        raise _spec_invalid(f"test は {TESTS} のどれか", field="test", value=test)
    if effect_size not in EFFECT_SIZES:
        raise _spec_invalid(f"effect_size は {EFFECT_SIZES} のどれか", field="effect_size",
                            value=effect_size)
    if bh_population not in BH_POPULATIONS:
        raise _spec_invalid(f"bh_population は {BH_POPULATIONS} のどれか", field="bh_population",
                            value=bh_population)
    if bh_population == "reported" and reported_feature_ids is None:
        raise _spec_invalid("bh_population=reported には reported_feature_ids が要る",
                            field="reported_feature_ids")
    checks = (("q_threshold", q_threshold, lambda v: 0 < v <= 1),
              ("equivalence_fc", equivalence_fc, lambda v: v > 1),
              ("min_detected_fraction", min_detected_fraction, lambda v: 0 <= v <= 1))
    for name, value, ok in checks:
        if not (isinstance(value, (int, float)) and math.isfinite(value) and ok(value)):
            raise _spec_invalid(f"{name} の値が範囲の外", field=name, value=value)
    if not comparisons:
        raise _spec_invalid("比較（comparisons）が 1 つも無い", field="comparisons")
    if test != "moderated_t" and (len(factors) != 1 or covariates or block is not None):
        raise _spec_invalid(f"{test} は 1 因子・共変量なし・ブロックなしの比較だけ", field="test",
                            value=test)


def _not_tested(reason: str, status: str = "not_tested") -> dict:
    return {"status": status, "reason": reason, "log2fc": None, "se": None, "ci_low": None,
            "ci_high": None, "ci_unavailable_reason": None, "statistic": None, "df": None,
            "p": None}


#: 量を判定できない行の `status` / `reason`（量の比較として計算しない。効果は検出の比較）。
NOT_QUANTIFIED = "not_quantified"
QUANTITY_NOT_JUDGEABLE = "quantity_not_judgeable"


def _tested(log2fc, ci_low, ci_high, statistic, df, p, ci_reason=None, se=None) -> dict:
    """検定した行。`se` は log2fc の標準誤差（定義できない検定——順位の検定——では None）。"""
    return {"status": "tested", "reason": None, "log2fc": _num(log2fc), "se": _num(se),
            "ci_low": _num(ci_low), "ci_high": _num(ci_high), "ci_unavailable_reason": ci_reason,
            "statistic": _num(statistic), "df": _num(df), "p": _num(p)}


# --- 量の検定 -------------------------------------------------------------------

def _variance_tolerance(block: np.ndarray) -> np.ndarray:
    """退化の分散の許容（列ごと）。値の大きさ × 1e3·eps の 2 乗（moderated t の事後分散と welch/student の
    群内分散が同じ基準を使う）。"""
    with _warnings.catch_warnings():
        _warnings.simplefilter("ignore", RuntimeWarning)
        scale = np.nanmax(np.abs(block), axis=0)
    return (1e3 * np.finfo(float).eps * np.maximum(scale, 1.0)) ** 2


def _judgeable_cells_only(log2: np.ndarray, cell_idx: dict, cell_judgeable: dict | None) -> np.ndarray:
    """量を判定できない cell の値を特徴ごとに NaN にした写し（PM レビューの 2）。

    当てはめは対比をまたいで 1 度なので、ある対比で判定できない cell の埋め値も、そのままでは残差の分散と eBayes の
    事前分布に入る（3 群以上・2 因子・層でふつうに起きる）。NaN にした cell は、その特徴の当てはめから外れる（limma の
    NA と同じ。その cell の係数は推定できず、使う対比は `inestimable_contrast`）。検出状態が無ければそのまま。
    """
    if cell_judgeable is None:
        return log2
    out = None
    for cell, ok in cell_judgeable.items():
        bad = np.flatnonzero(~np.asarray(ok, dtype=bool))
        rows = cell_idx.get(cell) or []
        if bad.size == 0 or not rows:
            continue
        if out is None:
            out = np.array(log2, dtype=float, copy=True)
        out[np.ix_(rows, bad)] = np.nan
    return log2 if out is None else out


def _moderated(log2, design: Design, cids, testable, omnibus_ok, want_omnibus, effects=None):
    """moderated t（対比ごと）と、必要なら moderated F（omnibus と要因の効果 `effects`）。

    `testable[cid]` は対比ごとに検定できる特徴（G,）。どれか 1 つの対比で検定できる特徴を当てはめる。
    omnibus と要因の F は全 cell に有限値の個体が 2 以上ある特徴（`omnibus_ok`）だけに出す。
    戻り値は `(行, 事前分布, omnibus, 要因の F)`。F は特徴ごとに `(F, p, df1, df2)` か None。
    """
    g = log2.shape[1]
    effects = effects or {}
    out = {cid: [_not_tested("insufficient_units") for _ in range(g)] for cid in cids}
    omnibus = [None] * g if want_omnibus else None
    factorial = {name: [None] * g for name in effects}
    idx = np.flatnonzero(np.logical_or.reduce([testable[c] for c in cids]))
    if idx.size == 0:
        return out, None, omnibus, factorial
    try:
        fit = lm_fit(log2[:, idx].T, design.matrix, design.columns)
    except ValueError as exc:  # build_design が同じ基準で先に調べるが、念のため素の ValueError を漏らさない
        raise DomainError("DESIGN_RANK_DEFICIENT", f"線形モデルを当てはめられない: {exc}",
                          {"columns": list(design.columns)}) from exc
    cmat = np.column_stack([design.contrasts[c] for c in cids])
    try:
        mod = ebayes(contrasts_fit(fit, cmat, list(cids)), ci_level=CI_LEVEL)
    except ValueError:  # どの特徴にも残差の自由度・有限の分散が無い
        for cid in cids:
            for j in idx:
                if testable[cid][j]:
                    out[cid][j] = _not_tested("no_residual_degrees_of_freedom")
        return out, None, omnibus, factorial
    # 事後分散が 0 か浮動小数の丸めの大きさ（値の大きさ × 1e3·eps 以下の SD）なら退化とみなす。
    # 群の中で値が完全に同じ特徴は、残差が丸めの誤差だけになり t が 1e14 のような値になるため。
    tol = _variance_tolerance(log2[:, idx])
    with np.errstate(invalid="ignore"):
        ok = np.isfinite(mod.s2_post) & (mod.s2_post > tol)
    for k, cid in enumerate(cids):
        for pos, j in enumerate(idx):
            if not testable[cid][j]:
                continue
            if not ok[pos]:
                out[cid][j] = _not_tested("degenerate_variance")
            elif not (math.isfinite(mod.coefficients[pos, k]) and math.isfinite(mod.t[pos, k])):
                out[cid][j] = _not_tested("inestimable_contrast")
            else:
                out[cid][j] = _tested(mod.coefficients[pos, k], mod.ci_low[pos, k],
                                      mod.ci_high[pos, k], mod.t[pos, k], mod.df_total[pos],
                                      mod.p[pos, k], se=mod.se[pos, k])
    prior = {"s2_prior": float(mod.s2_prior), "df_prior": float(mod.df_prior)}

    def f_tests(matrix, names):
        """対比の組の moderated F（limma `classifyTestsF`）。特徴ごとに (F, p, df1, df2) か None。"""
        res = [None] * g
        with np.errstate(invalid="ignore"):  # 推定できない cell を持つ特徴の F は NaN（使わない）
            om = ebayes(contrasts_fit(fit, matrix, names), ci_level=CI_LEVEL)
        for pos, j in enumerate(idx):
            if omnibus_ok[j] and ok[pos] and _num(om.f[pos]) is not None and _num(om.f_p[pos]) is not None:
                res[j] = (float(om.f[pos]), float(om.f_p[pos]), int(om.f_df1), float(om.f_df2[pos]))
        return res

    if want_omnibus and design.omnibus.shape[1] > 0:
        omnibus = f_tests(design.omnibus, [f"{c}-{design.cells[0]}" for c in design.cells[1:]])
    for name, eff in effects.items():
        factorial[name] = f_tests(eff["matrix"], [f"{name}[{k}]" for k in range(eff["df1"])])
    return out, prior, omnibus, factorial


def _two_group_ci(a, b, kind):
    """log2 の値の平均差・区間・自由度・SE（welch は Welch–Satterthwaite、student はプールした SE）。"""
    return spec_statistics.mean_difference_ci(a, b, kind, level=CI_LEVEL)


def _pairwise_tests(log2, cell_idx, info, cids, testable, kind):
    g = log2.shape[1]
    out = {}
    tol = _variance_tolerance(log2) if log2.size else np.zeros(g)
    for cid in cids:
        ref_rows = cell_idx[info[cid]["reference_cells"][0]]
        test_rows = cell_idx[info[cid]["test_cells"][0]]
        res = []
        for j in range(g):
            if not testable[cid][j]:
                res.append(_not_tested("insufficient_units"))
                continue
            a, b = log2[ref_rows, j], log2[test_rows, j]
            fa, fb = a[np.isfinite(a)], b[np.isfinite(b)]
            if (kind in ("welch", "student") and fa.size > 1 and fb.size > 1
                    and fa.var(ddof=1) <= tol[j] and fb.var(ddof=1) <= tol[j]):
                # 両群とも群内で値が（丸めの誤差を除いて）同じ: t が 1e14 級になるので検定しない
                res.append(_not_tested("degenerate_variance"))
                continue
            r = spec_statistics.two_group(a, b, kind=kind, transform="none")
            if r["status"] != "tested":
                res.append(_not_tested(r["reason"]))
                continue
            a, b = a[np.isfinite(a)], b[np.isfinite(b)]
            if kind == "mannwhitney":
                # 効果は Hodges–Lehmann の推定、区間は Mann–Whitney の分布から（Moses。r2 の 2）
                est, lo, hi, why = spec_statistics.hodges_lehmann(a, b, level=CI_LEVEL)
                res.append(_tested(est, lo, hi, r["statistic"], None, r["p"], ci_reason=why))
            else:
                d, lo, hi, df, se = _two_group_ci(a, b, kind)
                res.append(_tested(d, lo, hi, r["statistic"], df, r["p"], se=se))
        out[cid] = res
    return out


def _auc(ref: np.ndarray, test: np.ndarray) -> float | None:
    """AUC（ROC 曲線の下の面積）= P(test の個体 > reference の個体) + 0.5·P(同じ値)。有限の値だけ。

    Mann–Whitney の U を両群の数の積で割ったもの（test 側の順位和から）。0.5 は分離なし、1 は test がすべて上、
    0 はすべて下。どちらかの群に値が無ければ None。r2 の MTBLS6039 で、論文の AUC を確かめるのに MW の p で近似した。
    """
    a, b = ref[np.isfinite(ref)], test[np.isfinite(test)]
    if not a.size or not b.size:
        return None
    ranks = stats.rankdata(np.concatenate([a, b]))
    u_test = float(ranks[a.size:].sum()) - b.size * (b.size + 1) / 2.0
    return u_test / (a.size * b.size)


def _linear_mean(x: np.ndarray) -> float | None:
    """個体の `2**log2` の算術平均（有限値だけ。有限値が無ければ None）。"""
    x = x[np.isfinite(x)]
    return _num(np.mean(np.exp2(x))) if x.size else None


def _arithmetic_ratio_ci(log2, cell_idx, weights, j):
    """算術平均比の log2（cell の算術平均の log2 に対比の係数を掛けて足す）と、その区間（デルタ法）。

    `(log2fc, 下, 上, SE, 区間が無い理由)`。cell の算術平均 m の log2 の分散を `s² / (n m² ln²2)`（s² は線形の値の
    不偏分散）で近似し、係数の 2 乗で足す。自由度は Welch–Satterthwaite。値が 2 個未満の cell があれば区間を作らない。
    """
    estimate, parts = 0.0, []
    for cell, weight in weights:
        x = log2[cell_idx[cell], j]
        x = x[np.isfinite(x)]
        if not x.size:
            return None, None, None, None, "no_values"
        top = float(x.max())
        lin = np.exp2(x - top)                  # 桁あふれしないよう最大値で揃える（比は変わらない）
        mean = float(lin.mean())
        estimate += weight * (top + math.log2(mean))
        if x.size < 2:
            parts.append(None)
            continue
        parts.append((weight * weight * float(lin.var(ddof=1)) / (x.size * mean * mean) / math.log(2) ** 2,
                      x.size))
    if any(p is None for p in parts):
        return estimate, None, None, None, "too_few_units"
    var = sum(v for v, _ in parts)
    if var <= 0:
        return estimate, None, None, None, "zero_variance"
    df = var ** 2 / sum(v * v / (n - 1) for v, n in parts)
    se = math.sqrt(var)
    half = float(stats.t.ppf((1 + CI_LEVEL) / 2, df)) * se
    return estimate, estimate - half, estimate + half, se, None


def _apply_arithmetic_ratio(quant, log2, design: Design, cell_idx, cids):
    """検定した行の log2fc を算術平均比の log2 に置き換え、区間と SE もその量のもの（デルタ法）にする。"""
    for cid in cids:
        vec = design.contrasts[cid]
        weights = [(c, vec[k]) for k, c in enumerate(design.cells) if vec[k] != 0]
        for j, row in enumerate(quant[cid]):
            if row["status"] != "tested":
                continue
            est, lo, hi, se, why = _arithmetic_ratio_ci(log2, cell_idx, weights, j)
            row["log2fc"], row["ci_low"], row["ci_high"], row["se"] = _num(est), _num(lo), _num(hi), _num(se)
            row["ci_unavailable_reason"] = why


# --- 判定 -----------------------------------------------------------------------

def _verdict(row: dict, q_threshold: float, eq_log2: float) -> tuple[str, str]:
    if row["quantity_judgeable"] is False:
        return "inconclusive", QUANTITY_NOT_JUDGEABLE
    if row["status"] != "tested":
        return "inconclusive", "not_tested"
    if row["q"] is None:  # 検定したが BH の母集団の外（q を出さない特徴は changed / unchanged にしない）
        return "inconclusive", "outside_bh_population"
    if row["q"] <= q_threshold:
        return "changed", "q_below_threshold"
    if row["ci_low"] is None or row["ci_high"] is None:
        return "inconclusive", "no_ci"
    if -eq_log2 < row["ci_low"] and row["ci_high"] < eq_log2:
        return "unchanged", "ci_within_equivalence"
    return "inconclusive", "neither"


# --- 入口 -----------------------------------------------------------------------

#: 警告の例に挙げる特徴の数の上限。
_EXAMPLES = 20


def _constant_cells(log2: np.ndarray, cell_idx: dict, cells, raw: np.ndarray | None = None,
                    raw_rows: dict | None = None) -> dict[str, np.ndarray]:
    """cell ごとに、値がすべて同じ（埋め値の疑い）特徴（G,）の印。

    `raw`（読んだ値＝注入 × 特徴）と `raw_rows`（cell → その個体の注入の行）があればそれで調べる: 有限の正値
    （エンジンは 0 以下を欠測とする）が 2 注入以上あり、すべて同じ（`spec_statistics.constant_columns`。v1 と同じ
    意味）。無ければ個体の log2 で、有限値が 2 個体以上あって分散が丸めの誤差の内。
    """
    if raw is not None and raw_rows is not None:
        return {c: spec_statistics.constant_columns(raw[raw_rows[c]], positive_only=True) for c in cells}
    g = log2.shape[1]
    tol = _variance_tolerance(log2) if log2.size else np.zeros(g)
    out = {}
    for c in cells:
        block = log2[cell_idx[c]]
        n_fin = np.isfinite(block).sum(axis=0)
        with _warnings.catch_warnings():
            _warnings.simplefilter("ignore", RuntimeWarning)
            var = np.nanvar(block, axis=0, ddof=1) if block.size else np.full(g, np.nan)
        with np.errstate(invalid="ignore"):
            out[c] = (n_fin >= _MIN_UNITS) & (var <= tol)
    return out


def _raw_rows(prepared, units, cell_idx: dict, cells) -> tuple[np.ndarray | None, dict | None]:
    """読んだ値（`sample_raw_values`）と、cell ごとのその個体の注入の行。読んだ値が無い・形が合わない・個体の
    注入が行に無いなら (None, None)（個体の log2 で調べる）。"""
    raw = getattr(prepared, "sample_raw_values", None)
    sample_ids = list(getattr(prepared, "sample_ids", None) or [])
    if raw is None:
        return None, None
    raw = np.asarray(raw, dtype=float)
    if raw.ndim != 2 or raw.shape != (len(sample_ids), len(prepared.feature_ids)):
        return None, None
    position = {sid: k for k, sid in enumerate(sample_ids)}
    rows = {}
    for c in cells:
        per_unit = [list(getattr(units[i], "sample_ids", None) or []) for i in cell_idx[c]]
        members = [sid for ids in per_unit for sid in ids]
        if not all(per_unit) or any(sid not in position for sid in members):
            return None, None
        rows[c] = [position[sid] for sid in members]
    return raw, rows


def _confounded_flag(status: str) -> bool | None:
    """対比の `confounded`: 完全交絡なら True、評価できない（バッチ不明）なら None、それ以外は False。"""
    if status == "not_evaluable":
        return None
    return status == "complete"


def _contrast_confounding(proxies, info, cids) -> dict[str, dict]:
    """対比ごとの交絡（その対比の群だけで見た群 × バッチ）。`confounded` は `_confounded_flag` の 3 値。"""
    out = {}
    for cid in cids:
        cells = info[cid]["reference_cells"] + info[cid]["test_cells"]
        status = confounding_report(proxies, cells)["batch_status"]
        out[cid] = {"batch_status": status, "confounded": _confounded_flag(status)}
    return out


def _df2(value) -> float | None:
    """F の分母の自由度。NaN は None、`df_prior = ∞` の ∞ は inf のまま（χ² の極限。`_num` で消さない）。"""
    value = float(value)
    return None if math.isnan(value) else value


def compare(prepared: PreparedMatrix, *, factors: list[str], comparisons: list[dict],
            covariates: list[dict] = (), block: str | None = None, test: str = "moderated_t",
            effect_size: str = "log2_mean_difference", bh_population: str = "matrix",
            reported_feature_ids: list[str] | None = None, q_threshold: float = 0.05,
            equivalence_fc: float = 1.2, min_detected_fraction: float = 0.5,
            allow_confounded: bool = True, p_adjust: str = "bh",
            member_detection: dict[str, tuple[list[str], np.ndarray]] | None = None) -> dict:
    """前処理済みの行列で、指定の対比ごとに量と出方を検定し、判定まで付ける（spec §5〜§9）。"""
    factors, comparisons, covariates = list(factors), list(comparisons), [dict(c) for c in covariates]
    method = p_adjust
    _validate(test, effect_size, bh_population, reported_feature_ids, q_threshold, equivalence_fc,
              min_detected_fraction, factors, comparisons, covariates, block, method)
    warnings = [dict(w) for w in prepared.warnings]

    # モデルの変数（因子・共変量・ブロック）の値が欠けた個体は解析から外す
    names = factors + [c.get("name") for c in covariates]
    keep, dropped_ids, dropped_vars = [], [], set()
    for i, u in enumerate(prepared.units):
        lacking = [n for n in names if _model_value(u, n) is None]
        if block is not None and _model_value(u, block, block=True) is None:
            lacking.append(block)
        if lacking:
            dropped_ids.append(u.unit_id)
            dropped_vars.update(lacking)
        else:
            keep.append(i)
    if dropped_ids:
        variables = sorted(dropped_vars)
        shown = dropped_ids[:20]
        more = f" ほか {len(dropped_ids) - len(shown)} 個体" if len(dropped_ids) > len(shown) else ""
        warnings.append({"code": "units_missing_model_values",
                         "message": f"{', '.join(variables)} の値が欠けた {len(dropped_ids)} 個体"
                                    f"（{', '.join(shown)}{more}）を比較から外しました。",
                         "variables": variables, "unit_ids": dropped_ids})
    units = [prepared.units[i] for i in keep]
    log2 = np.asarray(prepared.log2, dtype=float)[keep]
    det = None if prepared.detected_units is None else np.asarray(prepared.detected_units, bool)[keep]
    feature_ids = list(prepared.feature_ids)
    n_feat = len(feature_ids)

    # cell と対比（共変量・ブロックなしで先に作り、群の個体数と交絡を当てはめの前に調べる）
    base = build_design(units, factors=factors, comparisons=comparisons)
    cids = [c["id"] for c in comparisons]
    info = base.contrast_info
    unit_cell = [":".join(_model_value(u, f) for f in factors) for u in units]
    cell_idx = {c: [i for i, uc in enumerate(unit_cell) if uc == c] for c in base.cells}
    group_n = {c: len(cell_idx[c]) for c in base.cells}
    used_cells = list(dict.fromkeys(c for cid in cids
                                    for c in info[cid]["reference_cells"] + info[cid]["test_cells"]))
    cell_n = {c: group_n[c] for c in used_cells}
    if any(n < _MIN_UNITS for n in cell_n.values()):
        raise DomainError("STATISTIC_GROUP_TOO_SMALL",
                          f"対比に出る群の個体数が {_MIN_UNITS} 未満（反復注入は個体でまとめた後で数える）",
                          {"cell_n": cell_n})

    proxies = [SimpleNamespace(group=unit_cell[i], batch=u.batch, injection_order=u.injection_order,
                               injection_order_source=getattr(u, "injection_order_source", None),
                               injection_order_may_be_file_order=getattr(
                                   u, "injection_order_may_be_file_order", False))
               for i, u in enumerate(units)]
    confounding = confounding_report(proxies, used_cells)
    confounding["by_contrast"] = _contrast_confounding(proxies, info, cids)
    assert_not_confounded(confounding, allow_confounded=allow_confounded)
    # 注入順がファイルの順かもしれない注意は前処理の warnings にもう載っているので、上の欄では繰り返さない
    # （交絡の判定の warnings には残る）
    seen = {w.get("code") for w in warnings}
    warnings.extend(dict(w) for w in confounding["warnings"]
                    if not (w.get("code") == FILE_ORDER_WARNING and FILE_ORDER_WARNING in seen))
    complete = [cid for cid in cids if confounding["by_contrast"][cid]["confounded"] is True]
    if complete and confounding["batch_status"] != "complete":
        warnings.append({"code": "contrast_complete_confounding",
                         "message": "群とバッチが完全に交絡している対比があります"
                                    f"（{', '.join(complete)}）。その対比の群差はバッチ差と区別できません。",
                         "contrasts": complete})

    design = (build_design(units, factors=factors, comparisons=comparisons,
                           covariates=covariates, block=block)
              if covariates or block is not None else base)

    finite = np.isfinite(log2)
    cell_ok = {c: finite[cell_idx[c]].sum(axis=0) >= _MIN_UNITS for c in base.cells}
    # 量を判定できるか（cell ごとに実検出の割合が min_detected_fraction 以上）。検出状態が無ければ判定しない（None）
    cell_judgeable = (None if det is None else
                      {c: det[cell_idx[c]].sum(axis=0) / max(len(cell_idx[c]), 1) >= min_detected_fraction
                       for c in base.cells})
    judgeable = {cid: (None if cell_judgeable is None else
                       np.logical_and.reduce([cell_judgeable[c] for c in
                                              info[cid]["reference_cells"] + info[cid]["test_cells"]]))
                 for cid in cids}
    # クラスの集計（composition）: どれかのメンバーが検出された個体ならクラスは「検出」だが、それだけでは量を判定
    # できない。対比のすべての cell で同じメンバーが判定の割合を満たすときだけ、クラスの量を判定できるとする。
    member_counts = {}
    member_ok = {}
    if member_detection is not None:
        for cell, indices in cell_idx.items():
            original_indices = np.asarray(keep, dtype=int)[indices]
            member_counts[cell] = [member_detection[fid][1][original_indices].sum(axis=0) for fid in feature_ids]
            # 上の cell_judgeable と同じ式（割合で比べる。個体数 × 割合の浮動小数で比べると境で食い違う）
            member_ok[cell] = [counts / max(len(indices), 1) >= min_detected_fraction
                               for counts in member_counts[cell]]
            cell_judgeable[cell] = np.array([mask.any() for mask in member_ok[cell]], dtype=bool)
        def supporting_members(cells):
            return [np.logical_and.reduce([member_ok[c][j] for c in cells]).sum().item()
                    for j in range(n_feat)]
        support = {cid: supporting_members(info[cid]["reference_cells"] + info[cid]["test_cells"])
                   for cid in cids}
        judgeable = {cid: np.array(counts) > 0 for cid, counts in support.items()}

    # 量を判定できない特徴は量の比較として計算しない（当てはめ・事前分布・補正の母集団のどれにも入れない）
    testable = {cid: np.logical_and.reduce([cell_ok[c] for c in
                                            info[cid]["reference_cells"] + info[cid]["test_cells"]])
                     & (True if judgeable[cid] is None else judgeable[cid])
                for cid in cids}
    omnibus_ok = np.logical_and.reduce([cell_ok[c] for c in base.cells])
    if cell_judgeable is not None:
        omnibus_ok = omnibus_ok & np.logical_and.reduce([cell_judgeable[c] for c in base.cells])
    if member_detection is not None:
        omnibus_ok &= np.array(supporting_members(base.cells)) > 0

    # 量
    want_omnibus = test == "moderated_t" and (len(base.cells) >= 3 or len(cids) >= 2)
    effects = factorial_effects(design) if test == "moderated_t" else {}
    if test == "moderated_t":
        quant, prior, omnibus_raw, factorial_raw = _moderated(
            _judgeable_cells_only(log2, cell_idx, cell_judgeable), design, cids, testable, omnibus_ok,
            want_omnibus, effects)
    else:
        quant = _pairwise_tests(log2, cell_idx, info, cids, testable, test)
        prior, omnibus_raw, factorial_raw = None, None, {}
    if effect_size == "arithmetic_mean_ratio":
        _apply_arithmetic_ratio(quant, log2, design, cell_idx, cids)

    # 補正の母集団
    if bh_population == "matrix":
        population = set(feature_ids)
    elif bh_population == "annotated":
        population = set(prepared.annotated_features)
    else:
        population = {str(f) for f in reported_feature_ids}
    selected_out = int(getattr(prepared, "dropped_by_select", 0) or 0)
    population_info = bh_population_block(bh_population, list(feature_ids), population,
                                          getattr(prepared, "excluded_features", ()),
                                          dropped_by_select=selected_out)
    if population_info["narrowed_by"]:
        n_in = (len(population_info["feature_ids"]) if population_info["feature_ids"] is not None
                else len(feature_ids))
        n_excluded = len(population_info["excluded_feature_ids"])
        outside = "".join([f"と除外した {n_excluded} 特徴" if n_excluded else "",
                           f"と定量の選別で落とした {selected_out} 特徴" if selected_out else ""])
        redo = "、".join(([] if not n_excluded else ["除外を外し"])
                        + ([] if not selected_out else ["選別の前のハンドルで"]))
        warnings.append({"code": "bh_population_narrowed",
                         "message": f"補正の母集団はデータの全特徴（行列の {len(feature_ids)} 特徴{outside}）"
                                    f"より狭い {n_in} 特徴（{', '.join(population_info['narrowed_by'])}）。q は探索の FDR では"
                                    "なく、狭めた集合の中での再現の確かめ（reproduction_only）として読む。全特徴での q は"
                                    f"{redo + '、' if redo else ''}bh_population=\"matrix\" で比べ直す。",
                         "narrowed_by": population_info["narrowed_by"], "n_population": n_in,
                         "n_features_matrix": len(feature_ids),
                         "n_excluded": n_excluded, "n_dropped_by_select": selected_out})
    eq_log2 = math.log2(equivalence_fc)
    if bh_population == "reported":
        reported = sorted({str(f) for f in reported_feature_ids})
        outside = [f for f in reported if f not in set(feature_ids)]
        if outside:
            warnings.append({"code": "reported_features_not_in_matrix",
                             "message": f"reported_feature_ids の {len(outside)} / {len(reported)} 件が"
                                        "行列に無く、補正の母集団に入りません。",
                             "n_reported": len(reported), "n_not_in_matrix": len(outside),
                             "examples": outside[:_EXAMPLES]})

    raw, raw_rows = _raw_rows(prepared, units, cell_idx, used_cells)
    constant = _constant_cells(log2, cell_idx, used_cells, raw, raw_rows)
    rows: list[dict] = []
    bh_n: dict[str, int] = {}
    not_judgeable_n: dict[str, int] = {}
    presence_n: dict[str, int] = {}
    constant_n: dict[str, int] = {}
    constant_features: list[str] = []
    interpretation = _q_interpretation(bool(population_info["narrowed_by"]), method)
    for cid in cids:
        ref_cells, test_cells = info[cid]["reference_cells"], info[cid]["test_cells"]
        ref_rows = [i for c in ref_cells for i in cell_idx[c]]
        test_rows = [i for c in test_cells for i in cell_idx[c]]
        simple = info[cid]["kind"] == "simple"
        reference = info[cid]["reference"] if simple else " + ".join(ref_cells)
        test_label = info[cid]["test"] if simple else " + ".join(test_cells)
        contrast_confounded = confounding["by_contrast"][cid]["confounded"]

        ps = [quant[cid][j]["p"] if feature_ids[j] in population else None for j in range(n_feat)]
        qs = adjust_p_values(ps, method)
        bh_n[cid] = sum(p is not None for p in ps)

        pres_p: list = [None] * n_feat
        if det is not None and simple:
            for j in range(n_feat):
                pres_p[j] = spec_statistics.detection_fisher_p(
                    int(det[ref_rows, j].sum()), len(ref_rows),
                    int(det[test_rows, j].sum()), len(test_rows))
            presence_n[cid] = sum(p is not None for p in pres_p)
        pres_q = adjust_p_values(pres_p, method)

        n_const = 0
        not_judgeable_n[cid] = 0
        for j, fid in enumerate(feature_ids):
            if det is None:
                det_ref = det_test = judgeable_j = fill_ref = fill_test = None
            else:
                det_ref, det_test = int(det[ref_rows, j].sum()), int(det[test_rows, j].sum())
                judgeable_j = bool(judgeable[cid][j])
                # 値はあるが検出されていない個体（gap-fill の埋め値）
                fill_ref = int((finite[ref_rows, j] & ~det[ref_rows, j]).sum())
                fill_test = int((finite[test_rows, j] & ~det[test_rows, j]).sum())
            quant_row = quant[cid][j]
            if judgeable_j is False:
                # 量の比較として計算していない（testable から外した）。効果は検出の比較
                quant_row = _not_tested(QUANTITY_NOT_JUDGEABLE, status=NOT_QUANTIFIED)
                not_judgeable_n[cid] += 1
            const_cells = [c for c in ref_cells + test_cells if constant[c][j]]
            if const_cells:
                n_const += 1
                constant_features.append(fid)
            row = {"feature_id": fid, "contrast_id": cid, "reference": reference,
                   "test": test_label, "status": quant_row["status"],
                   "reason": quant_row["reason"],
                   "effect_kind": ("presence" if judgeable_j is False
                                   else "quantity" if quant_row["status"] == "tested" else None),
                   "n_reference": int(finite[ref_rows, j].sum()),
                   "n_test": int(finite[test_rows, j].sum()),
                   "n_units_reference": len(ref_rows), "n_units_test": len(test_rows),
                   "detected_reference": det_ref, "detected_test": det_test,
                   "gap_filled_reference": fill_ref, "gap_filled_test": fill_test,
                   "quantity_judgeable": judgeable_j,
                   "constant_in_group": const_cells or None,
                   "confounded": contrast_confounded}
            for key in ("log2fc", "se", "ci_low", "ci_high", "ci_unavailable_reason", "statistic",
                        "df", "p"):
                row[key] = quant_row[key]
            _ruled_out(row)
            # 個体の分離（AUC）。量で比べた単純な対比の行だけ（量を判定できない行・交互作用は null）
            row["auc"] = (_num(_auc(log2[ref_rows, j], log2[test_rows, j]))
                          if simple and quant_row["status"] == "tested" else None)
            if simple and judgeable_j is not False:
                row["mean_reference"] = _linear_mean(log2[ref_rows, j])
                row["mean_test"] = _linear_mean(log2[test_rows, j])
            else:
                row["mean_reference"] = row["mean_test"] = None
            row["q"] = _num(qs[j]) if judgeable_j is not False else None
            # この行の p が補正の母集団に入ったか（q を持つ行。母集団の外・検定していない行は false）
            row.update(in_bh_population=ps[j] is not None, q_interpretation=interpretation,
                       bh_population=bh_population, bh_n=bh_n[cid])
            if member_detection is not None:
                member_ids = member_detection[fid][0]
                row["n_members"] = len(member_ids)
                row["n_judgeable_members"] = support[cid][j]
                row["member_detection_by_cell"] = {
                    c: {"n_units": group_n[c], "detected_by_member": dict(zip(member_ids, member_counts[c][j].tolist()))}
                    for c in dict.fromkeys(ref_cells + test_cells)}
            row["presence_p"], row["presence_q"] = _num(pres_p[j]), _num(pres_q[j])
            row["presence_verdict"] = (None if row["presence_q"] is None
                                       else "changed" if row["presence_q"] <= q_threshold else "inconclusive")
            row["verdict"], row["verdict_reason"] = _verdict(row, q_threshold, eq_log2)
            rows.append(row)
        if n_const:
            constant_n[cid] = n_const

    if constant_n:
        examples = list(dict.fromkeys(constant_features))
        warnings.append({"code": "constant_in_group",
                         "message": f"群（cell）の中で値がすべて同じ（埋め値の疑い）の行が {sum(constant_n.values())} 行"
                                    f"（{len(examples)} 特徴）あります。片群が一定の値だと群の差は値の大小でなく"
                                    "埋め方で決まりうるので、行の constant_in_group を確かめてください（判定は変えていない）。",
                         "n_rows": sum(constant_n.values()), "n_features": len(examples),
                         "by_contrast": constant_n, "examples": examples[:_EXAMPLES]})

    if bh_population == "annotated":
        empty = [cid for cid in cids if bh_n[cid] == 0]
        if empty:
            annotated = set(prepared.annotated_features)
            warnings.append({"code": "bh_population_empty",
                             "message": "注釈のある特徴のうち検定できたものが無い対比があり、q を出せません"
                                        f"（{', '.join(empty)}）。",
                             "contrasts": empty, "n_annotated": len(annotated),
                             "n_annotated_in_matrix": len(annotated & set(feature_ids))})

    def f_rows(raw):
        fq = adjust_p_values([o[1] if o else None for o in raw], method)
        return [{"feature_id": fid, "f": o[0] if o else None, "f_p": o[1] if o else None,
                 "f_q": _num(fq[j]), "df1": o[2] if o else None, "df2": _df2(o[3]) if o else None}
                for j, (fid, o) in enumerate(zip(feature_ids, raw))]

    omnibus = f_rows(omnibus_raw) if want_omnibus else None
    factorial = None
    if factorial_raw:
        factorial = {"effects": {name: {"factors": eff["factors"], "df1": eff["df1"]}
                                 for name, eff in effects.items()},
                     "hypothesis": "cell means の主効果（他の因子の水準を等しい重みで平均した周辺平均の差。"
                                   "Type III）と交互作用（差の差の全体）。moderated F（limma classifyTestsF）。",
                     "rows": [{"effect": name, **r} for name in effects
                              for r in f_rows(factorial_raw[name])]}

    presence = {"detection_available": det is not None, "bh_n_by_contrast": presence_n,
                "min_detected_fraction": min_detected_fraction}
    if det is None:
        presence["reason"] = "detected_mask_unavailable"

    return {
        "schema": SCHEMA,
        "matrix_id": prepared.matrix_id,
        "test": test,
        "effect_size_definition": {"name": effect_size, "description": _effect_text(effect_size, test)},
        "ci_level": CI_LEVEL,
        "p_adjust_method": method,
        "verdict_rule": {"q_threshold": q_threshold, "equivalence_fc": equivalence_fc,
                         "equivalence_log2": eq_log2},
        "ruled_out_change": ruled_out_change(rows, cids, equivalence_fc),
        "bh_population": {"name": bh_population, "n_by_contrast": bh_n,
                          # 量を判定できず、量の補正の母集団から外した特徴の数（検出の比較は presence の母集団）
                          "n_not_judgeable_by_contrast": not_judgeable_n,
                          "p_adjust_method": method,
                          "q_interpretation": interpretation,
                          **population_info},
        "presence": presence,
        "prior": prior,
        "design": {"columns": list(design.columns), "factors": factors, "covariates": covariates,
                   "block": block},
        "group_n": group_n,
        "subject_source": prepared.subject_source,
        "confounding": confounding,
        "warnings": warnings,
        "rows": rows,
        "omnibus": omnibus,
        "factorial": factorial,
    }
