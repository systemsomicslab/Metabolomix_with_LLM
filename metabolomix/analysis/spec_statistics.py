"""再解析の spec が呼ぶ検定・効果量・補正（spec 2026-10-22 §4 の 3）。

数値・ドメイン層の純ロジックで、MCP にもセッションにも依存しない。統計エンジン
（`analysis/stats/`）とは別の、論文の方法を写すための入口で、定義は呼び出しごとに名前で選ぶ:

- `student`: 等分散の t（`scipy.stats.ttest_ind(equal_var=True)`）、両側。
- `welch`: 不等分散の t、両側。
- `mannwhitney`: `scipy.stats.mannwhitneyu(alternative="two-sided")`。
- `ols`: `transform(y) ~ 1 + group(test=1) + 共変量` の最小二乗。群の係数の t の両側 p。

`transform="log2"` は有限の正値だけに当て、ほかは欠測にする（clip も pseudocount も
入れない）。

ほかに、外部の値との Spearman の ρ（`spearman`。spec の `correlate`）と、群の値が
すべて同じか（`constant_groups` / `constant_columns`。埋め値の印。統計エンジンの `compare` と共有する）。
"""
from __future__ import annotations

import functools
import itertools
import math
import warnings

import numpy as np
from scipy import stats

__all__ = ["FC_DEFINITIONS", "KINDS", "bh", "constant_columns", "constant_groups",
           "detection_driven",
           "detection_fisher_p", "fold_change", "ols_group", "spearman", "transform_values",
           "two_group"]

KINDS = ("student", "welch", "mannwhitney", "ols")
FC_DEFINITIONS = ("arithmetic_mean_ratio", "geometric_mean_ratio")
TRANSFORMS = ("log2", "none")
_MIN_N = 2


def transform_values(values, transform: str) -> np.ndarray:
    array = np.asarray(values, dtype=float)
    if transform == "none":
        return np.where(np.isfinite(array), array, np.nan)
    out = np.full(array.shape, np.nan)
    usable = np.isfinite(array) & (array > 0)
    out[usable] = np.log2(array[usable])
    return out


def _result(status="not_testable", reason=None, statistic=None, p=None, **extra) -> dict:
    return {"status": status, "reason": reason, "statistic": statistic, "p": p, **extra}


#: 区間の水準（v1 の検定の区間。統計エンジンの `stats.compare.CI_LEVEL` と同じ）。
CI_LEVEL = 0.95
#: Mann–Whitney の U の分布を正確に数える上限（n_ref × n_test。超えれば正規近似）。
_MW_EXACT_MAX = 2500


@functools.lru_cache(maxsize=512)
def mann_whitney_ci_rank(m: int, n: int, tail: float) -> int:
    """Hodges–Lehmann の区間で、差を並べた両端から外す数 k（`P(U ≤ k−1) ≤ tail` を満たす最大の k）。

    U は Mann–Whitney の統計量（同順位なしの帰無分布）。`m × n` が `_MW_EXACT_MAX` 以下なら正確な分布
    （ガウスの二項係数 [m+n, m]_q の係数を数える）、超えれば正規近似。0 なら区間を作れない（個体が少ない:
    4 対 4 で k=1、3 対 3 では作れない）。
    """
    if m < 1 or n < 1:
        return 0
    size = m * n
    if size > _MW_EXACT_MAX:
        z = stats.norm.ppf(1 - tail)
        return max(0, int(math.floor(size / 2 - z * math.sqrt(size * (m + n + 1) / 12))))
    length = size + 1
    counts = [0] * length
    counts[0] = 1
    for i in range(1, m + 1):
        step = n + i
        for k in range(length - 1, step - 1, -1):
            counts[k] -= counts[k - step]
        for k in range(i, length):
            counts[k] += counts[k - i]
    limit = tail * math.comb(m + n, m)
    cumulative, k = 0, 0
    for u in range(length):
        cumulative += counts[u]
        if cumulative > limit:
            break
        k = u + 1
    return k


def hodges_lehmann(a, b, *, level: float = CI_LEVEL) -> tuple[float, float | None, float | None, str | None]:
    """test − reference の位置のずれの Hodges–Lehmann の推定（全組の差の中央値）と、Mann–Whitney の分布からの区間
    （Moses の区間: 差を並べた k 番目と N−k+1 番目）。`(推定, 下, 上, 区間が無い理由)`。有限値だけを渡す。"""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    diffs = np.sort(np.subtract.outer(b, a).ravel())
    estimate = float(np.median(diffs))
    k = mann_whitney_ci_rank(int(a.size), int(b.size), (1 - level) / 2)
    if k < 1:
        return estimate, None, None, "too_few_units_for_rank_ci"
    return estimate, float(diffs[k - 1]), float(diffs[diffs.size - k]), None


def mean_difference_ci(a, b, kind: str, *, level: float = CI_LEVEL) -> tuple[float, float, float, float, float]:
    """平均の差（test − reference）・区間・自由度・SE。welch は Welch–Satterthwaite、student はプールした SE。"""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    d = float(b.mean() - a.mean())
    na, nb = a.size, b.size
    va, vb = a.var(ddof=1), b.var(ddof=1)
    if kind == "welch":
        sa, sb = va / na, vb / nb
        se = math.sqrt(sa + sb)
        df = (sa + sb) ** 2 / (sa ** 2 / (na - 1) + sb ** 2 / (nb - 1))
    else:
        df = na + nb - 2
        se = math.sqrt(((na - 1) * va + (nb - 1) * vb) / df * (1 / na + 1 / nb))
    half = stats.t.ppf((1 + level) / 2, df) * se
    return d, d - half, d + half, float(df), se


def two_group(ref_raw, test_raw, *, kind: str, transform: str) -> dict:
    """2 群の検定（student / welch / mannwhitney）。`n_ref`/`n_test` は使った値の数。

    検定できた行は効果と区間も持つ（r2 の 2）: `estimate`（変換した値の上の test − reference。t は平均の差、
    mannwhitney は Hodges–Lehmann の推定）・`ci_low` / `ci_high`（95%。mannwhitney は Moses の区間で、個体が少なければ
    null と `ci_unavailable_reason`）。"""
    a = transform_values(ref_raw, transform)
    b = transform_values(test_raw, transform)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    counts = {"n_ref": int(a.size), "n_test": int(b.size)}
    if a.size < _MIN_N or b.size < _MIN_N:
        return _result(reason="insufficient_finite_values", **counts)
    if kind in ("student", "welch") and np.var(a) == 0 and np.var(b) == 0:
        return _result(reason="zero_variance", **counts)
    # ほぼ同じ値の群で scipy が出す桁落ちの警告は、特徴数ぶん並ぶだけなので抑える
    # （p はそのまま返す。分散 0 の群は上で not_testable にしてある）。
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        if kind == "mannwhitney":
            statistic, p = stats.mannwhitneyu(b, a, alternative="two-sided")
        else:
            statistic, p = stats.ttest_ind(b, a, equal_var=(kind == "student"))
    if not math.isfinite(p):
        return _result(reason="test_statistic_not_finite", **counts)
    if kind == "mannwhitney":
        estimate, low, high, why = hodges_lehmann(a, b)
    else:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            estimate, low, high, _df, _se = mean_difference_ci(a, b, kind)
        why = None
    return _result(status="tested", statistic=float(statistic), p=float(p), estimate=_finite(estimate),
                   ci_low=_finite(low), ci_high=_finite(high), ci_unavailable_reason=why, **counts)


def _finite(x) -> float | None:
    if x is None:
        return None
    x = float(x)
    return x if math.isfinite(x) else None


def ols_group(y_raw, group, covariates, *, transform: str) -> dict:
    """`transform(y) ~ 1 + group + covariates` の群の係数。

    `group` は 0（基準）/1（比較）、`covariates` は（n × p）の数値行列（符号化済み）。
    y が欠測の行は除く。自由度が 0 以下・計画行列が階数不足なら not_testable。
    """
    y = transform_values(y_raw, transform)
    group = np.asarray(group, dtype=float)
    cov = np.asarray(covariates, dtype=float).reshape(len(group), -1)
    design = np.column_stack([np.ones(len(group)), group, cov])
    ok = np.isfinite(y) & np.all(np.isfinite(design), axis=1)
    y, design = y[ok], design[ok]
    n, p = design.shape
    counts = {"n_ref": int((design[:, 1] == 0).sum()), "n_test": int((design[:, 1] == 1).sum()),
              "beta_log2": None}
    if counts["n_ref"] < _MIN_N or counts["n_test"] < _MIN_N:
        return _result(reason="insufficient_finite_values", **counts)
    dof = n - p
    if dof <= 0:
        return _result(reason="no_residual_degrees_of_freedom", **counts)
    if np.linalg.matrix_rank(design) < p:
        return _result(reason="rank_deficient", **counts)
    beta, *_ = np.linalg.lstsq(design, y, rcond=None)
    residual = y - design @ beta
    s2 = float(residual @ residual) / dof
    se = math.sqrt(s2 * np.linalg.inv(design.T @ design)[1, 1])
    if se == 0:
        return _result(reason="zero_variance", **counts)
    t = float(beta[1]) / se
    counts["beta_log2"] = float(beta[1])
    half = float(stats.t.ppf((1 + CI_LEVEL) / 2, dof)) * se
    return _result(status="tested", statistic=t, p=float(2 * stats.t.sf(abs(t), dof)),
                   estimate=float(beta[1]), ci_low=float(beta[1]) - half, ci_high=float(beta[1]) + half,
                   ci_unavailable_reason=None, **counts)


def fold_change(ref_raw, test_raw, definition: str) -> float | None:
    """test / ref の倍率。平均が 0 以下・値が無ければ None。"""
    a = np.asarray(ref_raw, dtype=float)
    b = np.asarray(test_raw, dtype=float)
    if definition == "arithmetic_mean_ratio":
        a, b = a[np.isfinite(a)], b[np.isfinite(b)]
        if not a.size or not b.size or a.mean() <= 0 or b.mean() <= 0:
            return None
        return float(b.mean() / a.mean())
    la, lb = transform_values(a, "log2"), transform_values(b, "log2")
    la, lb = la[np.isfinite(la)], lb[np.isfinite(lb)]
    if not la.size or not lb.size:
        return None
    return float(2.0 ** (lb.mean() - la.mean()))


def bh(pvalues: list) -> list:
    """Benjamini–Hochberg の q。None・非有限は母集団に入れず None を返す。"""
    index = [i for i, p in enumerate(pvalues) if p is not None and math.isfinite(p)]
    out: list = [None] * len(pvalues)
    if not index:
        return out
    p = np.array([pvalues[i] for i in index], dtype=float)
    order = np.argsort(p, kind="stable")
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1.0)
    q = np.empty(len(p))
    q[order] = adjusted
    for i, value in zip(index, q):
        out[i] = float(value)
    return out


def detection_fisher_p(detected_ref: int, n_ref: int, detected_test: int, n_test: int) -> float:
    """検出の有無（検出 / 未検出）の 2×2 の Fisher の正確検定、両側 p。"""
    return float(stats.fisher_exact([[detected_test, n_test - detected_test],
                                     [detected_ref, n_ref - detected_ref]])[1])


def detection_driven(direction: str | None, detected_ref: int | None, n_ref: int,
                     detected_test: int | None, n_test: int) -> bool | None:
    """群の差が、値の大小でなく検出の有無から来ているか（機械的な当てはめで、判定は変えない）。

    高い側の群の検出が群の例数の半分に満たない（`<`）か、低い側の群の検出が 0 なら True。
    向きが無いか検出の例数が無ければ None。
    """
    if direction is None or detected_ref is None or detected_test is None:
        return None
    if direction == "test_higher":
        high, n_high, low = detected_test, n_test, detected_ref
    else:
        high, n_high, low = detected_ref, n_ref, detected_test
    return bool(high < n_high / 2 or low == 0)


#: Spearman の ρ を出す最少の組の数（これ未満は ρ を null にする）。
SPEARMAN_MIN_N = 5
#: 組がこの数以下なら、同順位の有無によらず全順列（9! = 362,880 通り）を数えた正確な並べ替えの p。
#: R の `cor.test(method="spearman")` が正確な分布を数える境界と同じ。
SPEARMAN_EXACT_MAX_N = 9
#: 同順位が無ければ、組がこの数以下まで正確な並べ替えの p（S の帰無分布を部分集合の動的計画法で数える。
#: 14 組で一時に約 40 MB・0.15 秒、n ごとに 1 回だけ）。
SPEARMAN_EXACT_NO_TIES_MAX_N = 14
#: 組がこの数以下で同順位が無ければ AS 89 の Edgeworth 展開（R の `cor.test` と同じ）、超えれば t 近似。
SPEARMAN_EDGEWORTH_MAX_N = 1290
#: 近似（Edgeworth・t）の両側 p がこれ未満なら使わず、並べ替えの p にする。近似は裾で p を小さく出しすぎる:
#: Edgeworth は正確な分布（10〜16 組）・4×10⁶ 回の並べ替え（20〜50 組）と比べて 1e-3 以上ではずれが数 %
#: 以内（1e-3 以上の範囲は n によらず中心を含む 1 つの区間で単調）だが、3e-4 の辺りから正確な p の半分以下に
#: なり、さらに裾では 0 に潰れる（n=10 の ρ=0.95 で正確な p の 1/200。R も 0）。t 近似も裾では小さく
#: （|ρ| = 1 で 0）、1290 組の 1e-3 では Edgeworth との差が 0.5 % 以内。
SPEARMAN_APPROX_MIN_P = 1e-3
#: 並べ替えの回数（両側 p の最小は 2 / (回数 + 1) ≈ 2e-5）と、その乱数の種（同じ入力なら同じ p）。
SPEARMAN_PERMUTATIONS = 100_000
_SPEARMAN_SEED = 0
#: 並べ替えの帰無分布を一度に作る行の数（n が大きくても一時の行列を数十 MB に抑える）。
_PERMUTATION_CHUNK = 2000
#: Spearman の p の出し方（`spearman` の `p_method`）。
SPEARMAN_P_METHODS = ("exact_permutation", "edgeworth", "monte_carlo_permutation", "t_approx")
#: AS 89（Best & Roberts 1975）の Edgeworth 展開の係数（R の `prho` と同じ）。
_AS89 = (0.2274, 0.2531, 0.1745, 0.0758, 0.1033, 0.3932, 0.0879, 0.0151, 0.0072, 0.0831, 0.0131,
         4.6e-4)


@functools.lru_cache(maxsize=None)
def _permutations(n: int) -> np.ndarray:
    """0..n−1 の全順列（n! × n、int8）。n ≤ `SPEARMAN_EXACT_MAX_N` だけで呼ぶ。"""
    count = math.factorial(n)
    flat = np.fromiter(itertools.chain.from_iterable(itertools.permutations(range(n))),
                       dtype=np.int8, count=count * n)
    return flat.reshape(count, n)


@functools.lru_cache(maxsize=None)
def _s_null_lower_half(n: int) -> np.ndarray:
    """同順位の無い n 組の `S = Σ d²`（順位の差の 2 乗和）の帰無分布の下半分: S = 0..n(n²−1)/6 の値ごとの順列の数。

    位置 0..n−1 に順位を 1 つずつ割り当てる動的計画法で、状態は使った順位の集合（2ⁿ 通り。使った数ごとの層に
    分ける）と途中の S。S の分布は n(n²−1)/6 を中心に対称なので下半分だけを数える。
    n ≤ `SPEARMAN_EXACT_NO_TIES_MAX_N` だけで呼ぶ（数は n! ≤ 14! で int64 に収まる）。
    """
    half = n * (n * n - 1) // 6
    masks = np.arange(1 << n, dtype=np.int64)
    used = np.zeros(1 << n, dtype=np.int64)
    for bit in range(n):
        used += (masks >> bit) & 1
    order = np.argsort(used, kind="stable")
    bounds = np.searchsorted(used[order], np.arange(n + 2))
    layers = [order[bounds[k]:bounds[k + 1]] for k in range(n + 1)]
    index = np.empty(1 << n, dtype=np.int64)
    for layer in layers:
        index[layer] = np.arange(layer.size)
    current = np.zeros((1, half + 1), dtype=np.int64)
    current[0, 0] = 1
    for position in range(n):
        layer = layers[position]
        nxt = np.zeros((layers[position + 1].size, half + 1), dtype=np.int64)
        for rank in range(n):
            free = ((layer >> rank) & 1) == 0
            step = (position - rank) ** 2
            if step <= half:
                # 順位を 1 つ決めると、使った集合から次の集合への対応は 1 対 1（同じ行へ重ねて足さない）
                target = index[layer[free] | (1 << rank)]
                nxt[target, step:] += current[np.flatnonzero(free), :half + 1 - step]
        current = nxt
    return current[0]


def _two_sided(upper: float, lower: float) -> float:
    return float(min(1.0, 2.0 * min(upper, lower)))


def _tail_counts(null: np.ndarray, observed: float) -> tuple[int, int]:
    """帰無分布のうち観測以上・観測以下の数（丸めの誤差で同じ値を取りこぼさない幅つき）。"""
    tol = 1e-9 * max(1.0, abs(observed), float(np.abs(null).max()) if null.size else 0.0)
    return int((null >= observed - tol).sum()), int((null <= observed + tol).sum())


def _exact_p(ra: np.ndarray, rb: np.ndarray, ties: bool) -> float:
    """全順列を数えた正確な両側 p（`min(1, 2·min(上側, 下側))`。R・scipy の並べ替えの両側と同じ）。

    同順位が無ければ S の帰無分布（n ごとに 1 回だけ数える。対称なので観測の側の裾は
    `P[S′ ≤ min(s, S の最大 − s)]`）から、あれば平均の順位のまま `rb` を並べ替えて `Σ (ra − ā)·rb` を数える
    （ρ は周辺を変えない並べ替えでこの量に比例する）。
    """
    n = int(ra.size)
    if not ties:
        lower_half = _s_null_lower_half(n)
        s = int(round(float(((ra - rb) ** 2).sum())))
        tail = int(lower_half[:min(s, 2 * (lower_half.size - 1) - s) + 1].sum())
        return float(min(1.0, 2.0 * tail / math.factorial(n)))
    centered = ra - ra.mean()
    null = rb[_permutations(n)] @ centered
    upper, lower = _tail_counts(null, float(rb @ centered))
    return _two_sided(upper / null.size, lower / null.size)


def _monte_carlo_p(ra: np.ndarray, rb: np.ndarray) -> float:
    """モンテカルロの並べ替えの両側 p（`rb` を `SPEARMAN_PERMUTATIONS` 回並べ替える。種は固定）。

    片側ごとに `(1 + 観測以上の数) / (1 + 回数)`（観測の並びも帰無分布の 1 つに数える。p が 0 にならない）を
    とり、`min(1, 2·min(上側, 下側))`。同順位は平均の順位のまま並べ替える（周辺を変えない）。
    """
    centered = ra - ra.mean()
    observed = float(rb @ centered)
    rng = np.random.default_rng(_SPEARMAN_SEED)
    upper = lower = 0
    for start in range(0, SPEARMAN_PERMUTATIONS, _PERMUTATION_CHUNK):
        size = min(_PERMUTATION_CHUNK, SPEARMAN_PERMUTATIONS - start)
        null = rng.permuted(np.tile(rb, (size, 1)), axis=1) @ centered
        up, low = _tail_counts(null, observed)
        upper, lower = upper + up, lower + low
    total = SPEARMAN_PERMUTATIONS + 1
    return _two_sided((1 + upper) / total, (1 + lower) / total)


def _as89_upper(n: int, s: int) -> float:
    """P[S′ ≥ s]（同順位の無い n 組。AS 89 の Edgeworth 展開。R の `prho` と同じ式）。

    裾では展開が [0, 1] を外れ、ここで 0 か 1 に抑える（R も同じで、強い相関の p が 0 になる）。その値は
    使わない: `spearman` は両側 p が `SPEARMAN_APPROX_MIN_P` 未満なら並べ替えの p に替える。
    """
    if s <= 0:
        return 1.0
    if s > n * (n * n - 1) / 3:
        return 0.0
    c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11, c12 = _AS89
    b = 1.0 / n
    x = (6.0 * (s - 1) * b / (n * n - 1) - 1.0) * math.sqrt(1.0 / b - 1.0)
    y = x * x
    u = x * b * (c1 + b * (c2 + c3 * b) + y * (-c4 + b * (c5 + c6 * b) - y * b * (
        c7 + c8 * b - y * (c9 - c10 * b + y * b * (c11 - c12 * y)))))
    return float(min(1.0, max(0.0, u / math.exp(y / 2.0) + stats.norm.sf(x))))


def _edgeworth_p(ra: np.ndarray, rb: np.ndarray) -> float:
    """同順位の無い組の両側 p（R の `cor.test(method="spearman")` と同じ: 観測の側の裾の 2 倍）。"""
    n = int(ra.size)
    s = int(round(float(((ra - rb) ** 2).sum())))
    if s > (n ** 3 - n) / 6:
        one = _as89_upper(n, s)
    else:
        one = 1.0 - _as89_upper(n, s + 2)        # P[S′ ≤ s]（S は偶数の値だけをとる）
    return float(min(1.0, 2.0 * one))


def spearman(x, y) -> dict:
    """両方が有限の組だけで Spearman の ρ（同順位は平均の順位）と両側 p。

    t 近似（自由度 n−2）は小さい n で p を小さく出しすぎる（n=5 の |ρ|=1 で 0、正確には 2/5! = 0.0167）。
    p の出し方（`p_method`）は組の数と同順位で決まる:

    - 組が `SPEARMAN_EXACT_MAX_N`（9）以下、または同順位が無く `SPEARMAN_EXACT_NO_TIES_MAX_N`（14）以下:
      全順列を数えた正確な並べ替えの p（`exact_permutation`）。同順位が無ければ S の正確な分布（9 組以下は R の
      `cor.test(method="spearman")` と同じ値。R は 10 組から Edgeworth）、あれば平均の順位のまま並べ替える
      条件付きの正確な p（R は同順位があると t 近似に落ちる）。
    - 15〜`SPEARMAN_EDGEWORTH_MAX_N`（1290）組で同順位が無い: AS 89 の Edgeworth 展開（`edgeworth`。R と同じ）。
    - 1290 組を超える: t 近似（`t_approx`）。
    - 10 組以上で同順位がある（1290 組まで）、または近似（Edgeworth・t）の両側 p が `SPEARMAN_APPROX_MIN_P`
      （1e-3）未満: モンテカルロの並べ替え（`monte_carlo_permutation`。`SPEARMAN_PERMUTATIONS` 回、種は固定で
      同じ入力なら同じ p。最小は 2/(回数+1) ≈ 2e-5 で、最小のときは「観測より極端な並べ替えが無かった」＝本当の
      p はそれ以下）。同順位（未検出の 0 など）があると t 近似は p を最大で半分ほどに小さく出し、近似は裾で
      p を何桁も小さく出す（Edgeworth は 0 に潰れる）。

    p は 0 にならない（正確な p の最小は 2/n!、並べ替えの最小は 2/(回数+1)、近似は 1e-3 以上だけを使う）。
    組が `SPEARMAN_MIN_N` 未満なら ρ と p は null（`reason: too_few_pairs`）、どちらかの値がすべて同じなら null
    （`constant`）。どちらも `p_method` は null。
    """
    a = np.asarray(x, dtype=float)
    b = np.asarray(y, dtype=float)
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok], b[ok]
    n = int(a.size)
    if n < SPEARMAN_MIN_N:
        return {"n": n, "rho": None, "p": None, "reason": "too_few_pairs", "p_method": None}
    ra, rb = stats.rankdata(a), stats.rankdata(b)
    if np.all(ra == ra[0]) or np.all(rb == rb[0]):
        return {"n": n, "rho": None, "p": None, "reason": "constant", "p_method": None}
    rho = float(np.corrcoef(ra, rb)[0, 1])
    rho = max(-1.0, min(1.0, rho))
    ties = len(np.unique(ra)) < n or len(np.unique(rb)) < n
    if n <= SPEARMAN_EXACT_MAX_N or (not ties and n <= SPEARMAN_EXACT_NO_TIES_MAX_N):
        return {"n": n, "rho": rho, "p": _exact_p(ra, rb, ties), "reason": None,
                "p_method": "exact_permutation"}
    p = method = None
    if n > SPEARMAN_EDGEWORTH_MAX_N:
        t = rho * math.sqrt((n - 2) / (1.0 - rho * rho)) if abs(rho) < 1.0 else math.inf
        p, method = float(2 * stats.t.sf(abs(t), n - 2)), "t_approx"
    elif not ties:
        p, method = _edgeworth_p(ra, rb), "edgeworth"
    if p is None or p < SPEARMAN_APPROX_MIN_P:
        # 同順位のある組と、近似が裾に入った組（近似は p を小さく出しすぎ、Edgeworth は 0 に潰れる）
        p, method = _monte_carlo_p(ra, rb), "monte_carlo_permutation"
    return {"n": n, "rho": rho, "p": p, "reason": None, "p_method": method}


#: 「すべて同じ」の許容（相対）。値の大きさ × 1e3·eps（統計エンジンの退化の分散と同じ基準）。
CONSTANT_RTOL = 1e3 * float(np.finfo(float).eps)


def constant_columns(block, *, positive_only: bool = False) -> np.ndarray:
    """列ごとに、観測の値が 2 つ以上あり、すべて同じ（相対の丸めの誤差 `CONSTANT_RTOL` の内）か。

    観測の値は有限の値（`positive_only` なら有限の正値。0 以下を欠測とする統計エンジンの読み方）。
    `block` は（値 × 列）。1 次元なら 1 列として扱う。
    """
    x = np.asarray(block, dtype=float)
    if x.ndim == 1:
        x = x[:, None]
    if x.shape[0] == 0:
        return np.zeros(x.shape[1], dtype=bool)
    with np.errstate(invalid="ignore"):
        observed = np.isfinite(x) & (x > 0) if positive_only else np.isfinite(x)
    n = observed.sum(axis=0)
    hi = np.where(observed, x, -np.inf).max(axis=0)
    lo = np.where(observed, x, np.inf).min(axis=0)
    scale = np.where(observed, np.abs(x), 0.0).max(axis=0)
    with np.errstate(invalid="ignore"):
        return (n >= 2) & (hi - lo <= CONSTANT_RTOL * scale)


def constant_groups(values_by_group: dict[str, np.ndarray], *,
                    positive_only: bool = False) -> list[str] | None:
    """観測の値が 2 つ以上あり、すべて同じ（`constant_columns`）群の名前（埋め値の印）。無ければ None。

    渡すのは**読んだ値**（試料・注入ごと。正規化・ドリフト補正・反復のまとめの前）。片群一定の印
    （`constant_in_group`）の意味は v1（analysis_spec）と統計エンジン（stats/compare）で同じ。
    """
    out = [label for label, raw in values_by_group.items()
           if bool(constant_columns(np.asarray(raw, dtype=float).ravel(),
                                    positive_only=positive_only)[0])]
    return out or None
