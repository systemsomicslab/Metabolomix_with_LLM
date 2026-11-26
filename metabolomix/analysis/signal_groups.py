"""同じ信号の組（r2 の 4 の後半。signal-groups.v1）。

ST003841 では同じ m/z の小さいスポットを使って論文と食い違い（支配的なスポットなら合う）、MTBLS9365 では硫酸胆汁酸の
7 スポットの和を見ずに「総量でなく異性体の入れ替わり」と読んだ。行がスポットごとで、同じ信号の兄弟も、支配的な
スポットも、組の和も見えなかったため。

組（signal group）は**見せるための組**で、次の辺でつないだ成分（2 スポット以上）:

- `co_eluting`: 同じ極性で、実測 m/z の差が較正の幅（`mass_calibration`。観測どうしなので中心は打ち消し合う）以内、かつ
  RT の差が `RT_OVERLAP_MIN` 以内（同じ信号がアラインメントで 2 つ以上のスポットになったように見えるもの）。
- `isomer`: 同じ極性・同じ組成式（注釈の組成式）で、m/z の差が較正の幅以内（同じイオンの異性体。RT は問わない）。
- `split`: `alignment_qc` の割れの組（`feature_search.merge_plan` の `groups`）。

つなぎは鎖にしない（PM レビューの 3。RT 5.00〜5.27 の 4 スポットが 0.09 分ずつの鎖で 1 つになった）: `co_eluting` は、つないだ
後の部分の RT の幅が `RT_OVERLAP_MIN` 以内、組全体の m/z の幅が較正の幅以内のときだけつなぎ、`isomer` は組全体の m/z の幅が
較正の幅以内のときだけつなぐ。`split` は `alignment_qc` が確かめた組なので幅を問わない。

組の中のスポットは信号（検出セルの値の和。除外した試料を除く）の降順、同じなら検出の数の降順に並べ、先頭を支配的な
スポットとする。`same_signal` は `co_eluting` と `split` だけでつないだ部分。組の和（`sum_study`）は、部分ごとに大きい方の
値を取ってから部分どうしを足す（同じ信号を 2 度数えない）。

**組は見せるのと組の和だけに使う。** 判定（目標照合・主張の根拠）と統計で 1 つに数える単位（`merge_split`）は
`alignment_qc` の割れの組（相補の検出・互いに最も近い・注釈の両立・ΔRT の下限・迷う組はまとめない）だけで、
`co_eluting` のつなぎはそれを素通りしない。
"""
from __future__ import annotations

import math

import numpy as np

__all__ = ["SCHEMA", "RT_OVERLAP_MIN", "MAX_SHOWN_GROUPS", "MEMBER_COLUMNS", "SUM_COLUMNS", "groups_of",
           "touching", "member_rows", "sum_study", "summed_prepared", "sum_rows", "tsv", "block"]

SCHEMA = "signal-groups.v1"
#: 同じ信号に見える RT の差の上限（分）。`co_eluting` でつないだ部分の RT の幅もこれを越えない。
RT_OVERLAP_MIN = 0.1
#: 戻り値に載せる組の数の上限（全組は記録の表か `dataset_feature_search` で引く）。
MAX_SHOWN_GROUPS = 20
#: 組の中のスポットの表の列（組ごとに支配的なスポットが先）。`same_signal` はそのスポットが入る同じ物質の部分の先頭。
MEMBER_COLUMNS = ("signal_group", "rank", "feature_id", "same_signal", "mz", "rt", "name", "id_evidence",
                  "signal_share", "n_detected", "kinds")
#: 組の和の比較の表の列。`*_sum` は組の和、`*_dominant` は支配的なスポットそのもの。2 列目は対比（比較では
#: `contrast_id`、特徴検索では `result_id`）。
SUM_COLUMNS = ("signal_group", "{key}", "n_members", "dominant_feature_id", "log2fc_sum", "q_sum",
               "verdict_sum", "log2fc_dominant", "q_dominant", "verdict_dominant")
_DIGITS = {"mz": 4, "rt": 3, "signal_share": 3}
_SIGNIFICANT = {"log2fc_sum": 4, "log2fc_dominant": 4, "q_sum": 3, "q_dominant": 3}
_CACHE_ATTR = "_signal_groups_cache"


class _Union:
    """連結成分と、成分ごとの m/z と RT の幅（`span`）。"""

    def __init__(self, n: int):
        self.parent = list(range(n))
        self.mz = [[math.inf, -math.inf] for _ in range(n)]
        self.rt = [[math.inf, -math.inf] for _ in range(n)]

    def place(self, i: int, mz: float, rt: float | None) -> None:
        self.mz[i] = [mz, mz]
        self.rt[i] = [rt, rt] if rt is not None else [math.inf, -math.inf]

    def find(self, i: int) -> int:
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def span(self, a: int, b: int) -> tuple[float, float]:
        """`a` と `b` の成分をつないだときの m/z の幅（ppm。小さい側に対して）と RT の幅（分。RT が無ければ 0）。"""
        ra, rb = self.find(a), self.find(b)
        lo, hi = min(self.mz[ra][0], self.mz[rb][0]), max(self.mz[ra][1], self.mz[rb][1])
        rlo, rhi = min(self.rt[ra][0], self.rt[rb][0]), max(self.rt[ra][1], self.rt[rb][1])
        return (hi - lo) / lo * 1e6, (rhi - rlo) if rhi >= rlo else 0.0

    def join(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            keep, drop = min(ra, rb), max(ra, rb)
            self.parent[drop] = keep
            self.mz[keep] = [min(self.mz[keep][0], self.mz[drop][0]), max(self.mz[keep][1], self.mz[drop][1])]
            self.rt[keep] = [min(self.rt[keep][0], self.rt[drop][0]), max(self.rt[keep][1], self.rt[drop][1])]


def _formula(ds, fid: str) -> str | None:
    meta = (getattr(ds, "feature_metadata", None) or {}).get(fid) or {}
    annotation = (getattr(ds, "feature_annotations", None) or {}).get(fid) or {}
    for value in (meta.get("formula"), annotation.get("chemical_formula")):
        if isinstance(value, str) and value.strip() and value.strip().lower() not in ("null", "unknown", "na"):
            return value.strip().replace(" ", "")
    return None


def _signals(ds) -> tuple[np.ndarray, np.ndarray]:
    """特徴ごとの信号（検出セルの値の和）と検出の数（除外した試料を除く）。検出の印が無ければ正の値のセル。"""
    from metabolomix.analysis.dataset_analysis import included_sample_indices

    values = np.asarray(ds.feature_matrix, dtype=float)
    mask = getattr(ds, "detected_mask", None)
    mask = None if mask is None or np.shape(mask) != values.shape else np.asarray(mask, dtype=bool)
    cols = included_sample_indices(ds)
    if cols is not None:
        values = values[:, cols]
        mask = None if mask is None else mask[:, cols]
    present = np.isfinite(values) & (values > 0)
    if mask is not None:
        present &= mask
    return np.where(present, values, 0.0).sum(axis=1), present.sum(axis=1)


def _cache_key(ds, split_groups, calibration: dict) -> tuple:
    import json

    matrix = getattr(ds, "feature_matrix", None)
    return (len(ds.feature_ids), id(matrix), np.shape(matrix), id(getattr(ds, "feature_candidates", None)),
            getattr(ds, "metadata_revision", 0), frozenset(getattr(ds, "excluded_features", None) or ()),
            frozenset(getattr(ds, "excluded_samples", None) or ()), tuple(tuple(g) for g in split_groups),
            json.dumps(calibration, sort_keys=True, default=str))


def _default_polarity(ds) -> str | None:
    from metabolomix.mztab.polarity import dataset_polarity

    try:
        return dataset_polarity(ds)[0]
    except Exception:       # noqa: BLE001 — 極性が読めないデータセット（較正は 1 つの極性なら使う）
        return None


def groups_of(ds, *, split_groups=(), calibration: dict | None = None) -> dict:
    """データセットの組 `{schema, rt_overlap_min, groups, of}`（データセットに覚えて使い回す）。

    `groups` は組の並び（`{signal_group, members, same_signal, kinds, signal, n_detected}`。`members` は支配的な
    スポットが先頭、`same_signal` は同じ物質の部分ごとの並び〔部分の中も信号の順〕、`signal` / `n_detected` は
    members と同じ並びの値）。`of` は特徴 ID → 組の ID。除外した特徴と m/z の無い特徴は入れない。
    `split_groups` は割れの組（まとめる組。先頭が残す ID）。
    """
    from metabolomix.analysis import mass_calibration
    from metabolomix.analysis.stats.data import merged_feature_polarity

    split_groups = [[str(f) for f in g] for g in split_groups or ()]
    if calibration is None:
        calibration = mass_calibration.calibration_of(ds)
    key = _cache_key(ds, split_groups, calibration)
    cached = getattr(ds, _CACHE_ATTR, None)
    if cached is not None and cached[0] == key:
        return cached[1]
    excluded = set(getattr(ds, "excluded_features", None) or ())
    ids = [str(f) for f in ds.feature_ids]
    metadata = getattr(ds, "feature_metadata", None) or {}
    polarity_of = merged_feature_polarity(ds)
    default_polarity = None if polarity_of else _default_polarity(ds)
    rows = []
    for index, fid in enumerate(ids):
        meta = metadata.get(fid) or {}
        mz, rt = meta.get("mz"), meta.get("rt")
        if fid in excluded or isinstance(mz, bool) or not isinstance(mz, (int, float)) or not mz > 0:
            continue
        rt = float(rt) if isinstance(rt, (int, float)) and not isinstance(rt, bool) and math.isfinite(rt) else None
        polarity = polarity_of.get(fid, default_polarity)
        width = mass_calibration.window(calibration, float(mz), polarity)["width_ppm"]
        rows.append((float(mz), index, rt, polarity, width, _formula(ds, fid)))
    rows.sort()
    max_width = max((row[4] for row in rows), default=0.0)
    union, same = _Union(len(ids)), _Union(len(ids))
    for mz, index, rt, *_ in rows:
        union.place(index, mz, rt)
        same.place(index, mz, rt)
    kind_of: dict[int, set[str]] = {}

    def link(a: int, b: int, kind: str, *, same_signal: bool) -> None:
        union.join(a, b)
        if same_signal:
            same.join(a, b)
        kind_of.setdefault(a, set()).add(kind)
        kind_of.setdefault(b, set()).add(kind)

    for i, (mz_a, ia, rt_a, pol_a, width_a, formula_a) in enumerate(rows):
        for mz_b, ib, rt_b, pol_b, width_b, formula_b in rows[i + 1:]:
            gap = (mz_b - mz_a) / mz_a * 1e6
            if gap > max_width:
                break
            width = max(width_a, width_b)
            if gap > width or pol_a != pol_b:
                continue
            # 鎖にしない: つないだ後の組の m/z の幅（と、同じ信号の部分の RT の幅）が上限を越えるならつながない
            if union.span(ia, ib)[0] > width + 1e-9:
                continue
            if (rt_a is not None and rt_b is not None and abs(rt_a - rt_b) <= RT_OVERLAP_MIN + 1e-9
                    and same.span(ia, ib)[1] <= RT_OVERLAP_MIN + 1e-9):
                link(ia, ib, "co_eluting", same_signal=True)
            elif formula_a is not None and formula_a == formula_b:
                link(ia, ib, "isomer", same_signal=False)
    position = {fid: i for i, fid in enumerate(ids)}
    listed = {index for _, index, *_ in rows}
    for group in split_groups:
        present = [position[f] for f in group if f in position and position[f] in listed]
        for other in present[1:]:
            link(present[0], other, "split", same_signal=True)
    signal, n_detected = _signals(ds)
    members: dict[int, list[int]] = {}
    for _, index, *_ in rows:
        members.setdefault(union.find(index), []).append(index)

    def order(i: int) -> tuple:
        return (-float(signal[i]), -int(n_detected[i]), i)

    groups, of = [], {}
    for root in sorted(members):
        chosen = sorted(members[root], key=order)
        if len(chosen) < 2:
            continue
        group_id = f"sg{len(groups) + 1}"
        parts: dict[int, list[int]] = {}
        for i in chosen:
            parts.setdefault(same.find(i), []).append(i)
        groups.append({"signal_group": group_id, "members": [ids[i] for i in chosen],
                       "same_signal": [[ids[i] for i in part]
                                       for part in sorted(parts.values(), key=lambda p: order(p[0]))],
                       "kinds": sorted({k for i in chosen for k in kind_of.get(i, ())}),
                       "signal": [float(signal[i]) for i in chosen],
                       "n_detected": [int(n_detected[i]) for i in chosen]})
        for i in chosen:
            of[ids[i]] = group_id
    value = {"schema": SCHEMA, "rt_overlap_min": RT_OVERLAP_MIN, "groups": groups, "of": of}
    try:
        setattr(ds, _CACHE_ATTR, (key, value))
    except AttributeError:
        pass
    return value


def touching(info: dict, feature_ids) -> list[dict]:
    """`feature_ids` のどれかを含む組（組の並びのまま）。"""
    wanted = {info["of"][str(f)] for f in feature_ids if str(f) in info["of"]}
    return [g for g in info["groups"] if g["signal_group"] in wanted]


def member_rows(ds, groups: list[dict]) -> list[dict]:
    """組の中のスポットの行（`MEMBER_COLUMNS`）。"""
    from metabolomix.analysis import identity_evidence

    metadata = getattr(ds, "feature_metadata", None) or {}
    out = []
    for group in groups:
        total = sum(group["signal"])
        head_of = {fid: part[0] for part in group["same_signal"] for fid in part}
        kinds = ";".join(group["kinds"])
        for rank, (fid, signal, n) in enumerate(zip(group["members"], group["signal"], group["n_detected"]), 1):
            meta = metadata.get(fid) or {}
            out.append({"signal_group": group["signal_group"], "rank": rank, "feature_id": fid,
                        "same_signal": head_of.get(fid), "mz": meta.get("mz"), "rt": meta.get("rt"),
                        # ほかの表と同じ書き方（MS/MS の一致に届かない名前は `m/z@RT（候補 X、MS1 のみ）`。PM レビューの 19）
                        "name": identity_evidence.display_name(ds, fid) or meta.get("name"),
                        "id_evidence": identity_evidence.id_evidence(ds, fid),
                        "signal_share": signal / total if total > 0 else None, "n_detected": n,
                        "kinds": kinds})
    return out


def sum_study(study, groups: list[dict]):
    """組ごとに列を 1 本（先頭＝支配的なスポットの ID）にした StudyData の写し。

    同じ物質の部分は試料ごとの大きい方の値で 1 列にし（同じ信号を 2 度数えない）、部分どうしは足す（`how="sum"`）。
    """
    from metabolomix.analysis.stats.data import merge_feature_columns

    parts = [part for group in groups for part in group["same_signal"] if len(part) >= 2]
    merged = merge_feature_columns(study, parts) if parts else study
    heads = [[part[0] for part in group["same_signal"]] for group in groups]
    heads = [h for h in heads if len(h) >= 2]
    return merge_feature_columns(merged, heads, how="sum") if heads else merged


def summed_prepared(study, groups: list[dict], config: dict, *, base=None):
    """組の和の StudyData と、それを**元の行列の正規化の係数で**前処理したもの `(summed, prepared)`。

    和の行列で正規化の係数を計算し直すと、組の和（`log2fc_sum`）と支配的なスポット（`log2fc_dominant`）で正規化が
    違ってしまう（PM レビューの 9）。`base` は元の比較の前処理済みの行列（無ければ `study` から作る）。"""
    from metabolomix.analysis.stats.preprocess import normalize_step_of, preprocess

    if base is None:
        base = preprocess(study, config)
    summed = sum_study(study, groups)
    return summed, preprocess(summed, config, normalization_from=normalize_step_of(base))


def sum_rows(groups: list[dict], comparisons, *, key: str) -> list[dict]:
    """組の和の比較の行（`SUM_COLUMNS`。2 列目の名前は `key`）。

    `comparisons` は `(対比の名前, 組を足した行列での行, 足さない行列での行)` の並び。行は統計エンジンの行
    （`feature_id`）か 2 群の形の行（`feature`）で、`log2fc`・`q`・`verdict` を読む。組の和の行の特徴 ID は支配的な
    スポットの ID。"""
    def index(rows):
        return {str(r.get("feature_id", r.get("feature"))): r for r in rows or ()}

    out = []
    for group in groups:
        head = group["members"][0]
        for label, summed, plain in comparisons:
            s, p = index(summed).get(head) or {}, index(plain).get(head) or {}
            out.append({"signal_group": group["signal_group"], key: label, "n_members": len(group["members"]),
                        "dominant_feature_id": head,
                        "log2fc_sum": s.get("log2fc"), "q_sum": s.get("q"), "verdict_sum": s.get("verdict"),
                        "log2fc_dominant": p.get("log2fc"), "q_dominant": p.get("q"),
                        "verdict_dominant": p.get("verdict")})
    return out


def sum_columns(key: str) -> tuple[str, ...]:
    return tuple(c.format(key=key) for c in SUM_COLUMNS)


def _cell(column: str, value) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        if not math.isfinite(value):
            return ""
        if column in _DIGITS:
            return str(round(value, _DIGITS[column]))
        if column in _SIGNIFICANT:
            return format(value, f".{_SIGNIFICANT[column]}g")
        return format(value, ".4g")
    return str(value).replace("\t", " ").replace("\n", " ")


def tsv(rows: list[dict], columns) -> str:
    """行を TSV（列名 1 回）にする。行が無ければ空文字。"""
    if not rows:
        return ""
    return "\n".join(["\t".join(columns), *("\t".join(_cell(c, r.get(c)) for c in columns) for r in rows)])


def block(ds, info: dict, feature_ids, *, sums: list[dict] | None = None, key: str = "contrast_id",
          limit: int = MAX_SHOWN_GROUPS) -> dict:
    """戻り値に載せる組の欄: `feature_ids` に触れる組の中のスポット（`members`）と、あれば組の和（`sums`）。

    載せる組は `limit` まで（越えた数は `n_not_shown`）。`n_groups` はデータセット全体の組の数。"""
    touched = touching(info, feature_ids)
    shown = touched[:limit]
    out = {"schema": SCHEMA, "rt_overlap_min": RT_OVERLAP_MIN, "n_groups": len(info["groups"]),
           "n_touched": len(touched), "members": tsv(member_rows(ds, shown), MEMBER_COLUMNS)}
    if sums is not None:
        wanted = {g["signal_group"] for g in shown}
        out["sums"] = tsv([r for r in sums if r["signal_group"] in wanted], sum_columns(key))
    if len(touched) > len(shown):
        out["n_not_shown"] = len(touched) - len(shown)
    return out
