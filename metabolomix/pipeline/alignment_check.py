"""受領の完了の点検: 解析フォルダの割れたスポットと内部標準の検出（r2 の 11）。

受領の工程（`receipt.write_receipt`）が、検証を通った極性ごとに解析フォルダを開いて数える。割れは
`dataset_alignment_qc` と同じ `alignment_qc.find_split_pairs`（既定のしきい値。注入順と群は受領の
試料の表の行）の要約、内部標準は `stats.data.internal_standards_of` が見分けた特徴ごとの検出の数。
処理し直しの run（`identity.derived_from`）は、元の run の同じ数と並べる（`versus_origin`）。

受領のファイルには内部標準を全件書き、`pipeline_status` と `load_dataset` には `compact` で縮めて返す。
worker の中で動くので、グローバル session は import しない。点検に失敗しても run は止めず、
`error` に code を書く（受領の警告にもしない——点検は付け足しで、Console の成否ではない）。
"""
from __future__ import annotations

from pathlib import Path

from metabolomix.core.atomic_io import DomainError

__all__ = ["MAX_LISTED", "check_unit", "compact", "compare_with_origin", "summary_line"]

#: 返す一覧（内部標準・比べた差）の上限（戻り値を肥大させない）。
MAX_LISTED = 20


def _open(analysis_dir: Path, rows: list[dict] | None, measure: str):
    from metabolomix.dataset.alignment_files import select_alignment
    from metabolomix.dataset.msdial_adapter import load_msdial_folder
    from metabolomix.pipeline.session_handoff import bind_manifest_rows

    ds = load_msdial_folder(select_alignment(analysis_dir), measure=measure)
    if rows:
        bind_manifest_rows(ds, rows)
    return ds


def _split_summary(ds) -> dict:
    from metabolomix.analysis.alignment_qc import find_split_pairs

    try:
        qc = find_split_pairs(ds)
    except DomainError as exc:
        return {"error": exc.code}
    summary = qc.get("summary") or {}
    return {"n_pairs": summary.get("n_pairs"),
            "by_type": summary.get("by_type"),
            "n_mergeable_pairs": summary.get("n_mergeable_pairs"),
            "n_merge_groups": summary.get("n_merged_pairs"),
            "n_features_affected": summary.get("n_features_affected"),
            "injection_order_source": qc.get("injection_order_source")}


def _feature_name(ds, fid: str) -> str:
    metadata = (getattr(ds, "feature_metadata", None) or {}).get(fid) or {}
    annotation = (getattr(ds, "feature_annotations", None) or {}).get(fid) or {}
    for name in (annotation.get("name"), metadata.get("name")):
        if isinstance(name, str) and name.strip():
            return name.strip()
    return fid


def _standards(ds) -> dict:
    import numpy as np

    from metabolomix.analysis.stats.data import internal_standards_of

    found = internal_standards_of(ds)
    ids = [str(f) for f in ds.feature_ids]
    position = {fid: i for i, fid in enumerate(ids)}
    n_samples = len(ds.sample_names)
    mask = getattr(ds, "detected_mask", None)
    mask = np.asarray(mask, dtype=bool) if mask is not None else None
    if mask is not None and mask.shape != (len(ids), n_samples):
        mask = None
    entries = []
    for fid, basis in found.items():
        n_detected = int(mask[position[fid]].sum()) if mask is not None else None
        entries.append({"feature_id": fid, "name": _feature_name(ds, fid), "basis": basis,
                        "n_detected": n_detected})
    # 検出の少ない順（落ちたものが先頭）。
    entries.sort(key=lambda e: (e["n_detected"] if e["n_detected"] is not None else -1, e["name"]))
    out = {"n": len(entries), "n_samples": n_samples, "detection_known": mask is not None}
    if mask is not None:
        out["n_not_detected"] = sum(1 for e in entries if e["n_detected"] == 0)
        out["n_detected_in_all"] = sum(1 for e in entries if e["n_detected"] == n_samples)
    out["standards"] = entries
    return out


def check_unit(analysis_dir: Path, rows: list[dict] | None, *, measure: str = "peak_height") -> dict:
    """解析フォルダの割れの要約と内部標準の検出（`split_pairs` / `internal_standards`）。読めなければ `error`。

    点検は Console が終わった後の受領の工程で回るので、想定外の例外（数え方の誤りを含む）でも工程を落とさず、
    例外の型を `error` に書いて返す（PM レビューの 8）。"""
    try:
        ds = _open(Path(analysis_dir), rows, measure)
        return {"split_pairs": _split_summary(ds), "internal_standards": _standards(ds)}
    except DomainError as exc:
        return {"error": exc.code}
    except Exception as exc:  # noqa: BLE001 — 点検の失敗で受領（Console の後）を落とさない
        return {"error": type(exc).__name__}


def _detections(check: dict) -> dict[str, int | None]:
    """内部標準の名前 → 検出の数（同じ名前が 2 スポットにあれば多い方）。"""
    out: dict = {}
    for entry in (check.get("internal_standards") or {}).get("standards") or []:
        name, n = entry.get("name"), entry.get("n_detected")
        if name is None:
            continue
        if name not in out or (n or 0) > (out[name] or 0):
            out[name] = n
    return out


def compare_with_origin(now: dict, origin: dict, origin_id: str | None) -> dict:
    """処理し直しの run の点検（`now`）を元の run の点検（`origin`）と並べる。

    割れの組の数とまとめられる組の数、内部標準の検出（名前で突き合わせる。スポットの ID は run ごとに違う）:
    `lost`（元は 1 試料以上で検出、今は 0 か無い）・`gained`（その逆）・`fewer` / `more`（検出の数が減った /
    増えた。差の大きい順）。
    """
    out: dict = {"pipeline_id": origin_id}
    if now.get("error") or origin.get("error"):
        out["error"] = now.get("error") or origin.get("error")
        return out
    before, after = origin.get("split_pairs") or {}, now.get("split_pairs") or {}
    out["split_pairs"] = {key: {"origin": before.get(key), "now": after.get(key)}
                          for key in ("n_pairs", "n_mergeable_pairs", "n_merge_groups")}
    old, new = _detections(origin), _detections(now)
    lost = sorted(name for name, n in old.items() if (n or 0) > 0 and not (new.get(name) or 0))
    gained = sorted(name for name, n in new.items() if (n or 0) > 0 and not (old.get(name) or 0))
    changed = [(name, old[name], new[name]) for name in old
               if name in new and old[name] is not None and new[name] is not None
               and old[name] != new[name] and name not in lost and name not in gained]
    fewer = sorted((c for c in changed if c[2] < c[1]), key=lambda c: (c[2] - c[1], c[0]))
    more = sorted((c for c in changed if c[2] > c[1]), key=lambda c: (c[1] - c[2], c[0]))
    standards = {"n": {"origin": len(old), "now": len(new)},
                 "lost": lost[:MAX_LISTED], "gained": gained[:MAX_LISTED],
                 "fewer": [{"name": n, "origin": a, "now": b} for n, a, b in fewer[:MAX_LISTED]],
                 "more": [{"name": n, "origin": a, "now": b} for n, a, b in more[:MAX_LISTED]]}
    if max(len(lost), len(gained), len(fewer), len(more)) > MAX_LISTED:
        standards["truncated"] = True
    out["internal_standards"] = standards
    return out


def compact(check: dict | None) -> dict | None:
    """`pipeline_status` に返す形: 内部標準の一覧を検出の少ない `MAX_LISTED` 件に縮める。"""
    if not isinstance(check, dict):
        return check
    out = dict(check)
    standards = out.get("internal_standards")
    if isinstance(standards, dict):
        listed = standards.get("standards") or []
        standards = dict(standards)
        standards["standards"] = listed[:MAX_LISTED]
        if len(listed) > MAX_LISTED:
            standards["truncated"] = True
        out["internal_standards"] = standards
    return out


def summary_line(polarity: str, check: dict | None) -> str | None:
    """`load_dataset` の注記に置く 1 行（割れの組の数・内部標準の検出・元の run との比べ）。"""
    if not isinstance(check, dict):
        return None
    if check.get("error"):
        return f"run の完了の点検（{polarity}）は数えられなかった（{check['error']}）。"
    split = check.get("split_pairs") or {}
    standards = check.get("internal_standards") or {}
    parts = []
    if split.get("error"):
        parts.append(f"割れの点検は {split['error']}")
    else:
        parts.append(f"割れたスポットの組 {split.get('n_pairs')}（まとめられる組 {split.get('n_mergeable_pairs')}。"
                     "dataset_alignment_qc で詳細）")
    if standards.get("detection_known"):
        parts.append(f"内部標準 {standards.get('n')} 件のうち全試料で検出 {standards.get('n_detected_in_all')}・"
                     f"どの試料でも未検出 {standards.get('n_not_detected')}")
    else:
        parts.append(f"内部標準 {standards.get('n')} 件（検出の印が無い）")
    versus = check.get("versus_origin")
    if isinstance(versus, dict) and not versus.get("error"):
        pairs = (versus.get("split_pairs") or {}).get("n_pairs") or {}
        lost = (versus.get("internal_standards") or {}).get("lost") or []
        parts.append(f"元の run（{versus.get('pipeline_id')}）では割れの組 {pairs.get('origin')}"
                     + (f"、今は検出されない内部標準 {', '.join(lost[:5])}" if lost else ""))
    return f"run の完了の点検（{polarity}）: " + "。".join(parts) + "。"
