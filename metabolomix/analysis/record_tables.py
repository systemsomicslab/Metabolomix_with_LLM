"""統計の記録の隣に書く全行の表（比較の表は `compare_table`。ここは前処理・PCA・質量精度・候補・v1 の解析）。

どの表も `stats_records.RecordTable`（TSV）で、特徴の行には同定の列（`name`・`id_evidence`。名前はいつも水準と組で
読む）を添える。前提の行（`# キー: 値`）に正規化の段などを書く。MCP・セッションには依存しない。
"""
from __future__ import annotations

import numpy as np

from metabolomix.analysis import compare_table
from metabolomix.analysis.stats_records import RecordTable, tsv_table

__all__ = ["FEATURE_COLUMNS", "feature_identity", "preprocess_features", "pca_tables", "rows_with_identity"]

#: 前処理の特徴の表の列。
FEATURE_COLUMNS = ("feature_id", "name", "id_evidence", "kept", "dropped_by", "n_units", "n_values",
                   "n_detected", "n_gap_filled", "n_missing")


def feature_identity(ds, fid: str) -> dict:
    """特徴の行に添える同定の列（`name`・`ontology`・`id_evidence`）。"""
    ident = compare_table.identity_of(ds, str(fid))
    return {"name": ident["name"], "ontology": ident["ontology"], "id_evidence": ident["id_evidence"]}


def rows_with_identity(ds, rows: list[dict], key: str = "feature_id") -> list[dict]:
    """行に同定の列を足す（`ds` が無い外部の行列の行はそのまま）。"""
    if ds is None:
        return rows
    known = set(getattr(ds, "feature_ids", None) or [])
    cache: dict[str, dict] = {}
    out = []
    for row in rows:
        fid = row.get(key)
        if fid is None or str(fid) not in known:
            out.append(row)
            continue
        if fid not in cache:
            cache[fid] = feature_identity(ds, str(fid))
        out.append({**cache[fid], **row})
    return out


def _dropped_by(steps, exclude_features) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for fid in exclude_features or []:
        out.setdefault(str(fid), []).append("excluded")
    for step in steps or []:
        if step.get("step") != "filter":
            continue
        for name, info in (step.get("filters") or {}).items():
            for fid in info.get("dropped_ids") or []:
                out.setdefault(str(fid), []).append(name)
    return out


def preprocess_features(ds, all_feature_ids, prepared, exclude_features=()) -> RecordTable:
    """前処理の特徴の表: 全特徴について行列に残したか（`kept`）、落とした段（`dropped_by`。`excluded` は除外の指定、
    ほかは足切りの名前）と、残した特徴の個体ごとの値の内訳（値あり・検出・gap-fill の埋め値・欠測の個体の数）。"""
    dropped = _dropped_by(prepared.steps, exclude_features)
    position = {fid: j for j, fid in enumerate(prepared.feature_ids)}
    finite = np.isfinite(prepared.log2) if prepared.log2 is not None else None
    det = prepared.detected_units
    n_units = len(prepared.units)
    rows = []
    for fid in all_feature_ids:
        fid = str(fid)
        j = position.get(fid)
        row = {"feature_id": fid, **feature_identity(ds, fid), "kept": j is not None,
               "dropped_by": dropped.get(fid) or ([] if j is not None else ["other"])}
        if j is not None and finite is not None:
            values = finite[:, j]
            row.update(n_units=n_units, n_values=int(values.sum()), n_missing=int((~values).sum()))
            if det is not None:
                detected = np.asarray(det[:, j], dtype=bool)
                row.update(n_detected=int((values & detected).sum()),
                           n_gap_filled=int((values & ~detected).sum()))
        rows.append(row)
    meta = {"matrix_id": prepared.matrix_id, "n_units": n_units, "n_qc": len(prepared.qc_ids),
            "detection_available": det is not None,
            "normalization": compare_table.normalization_of(prepared.steps)}
    return tsv_table("features", FEATURE_COLUMNS, rows, meta=meta)


def pca_tables(ds, result: dict, labels: dict) -> list[RecordTable]:
    """PCA のスコア（個体と投影した QC）とローディング（軸に使った特徴 × 主成分）の表。"""
    n_comp = len(result["explained_variance_ratio"])
    pcs = [f"PC{k + 1}" for k in range(n_comp)]
    rows = []
    for kind, ids, scores in (("fit", result["unit_ids"], result["scores"]["units"]),
                              ("qc_projected", result["qc_ids"], result["scores"]["qc"])):
        for uid, score in zip(ids, scores):
            rows.append({"unit_id": uid, "set": kind, "group": labels.get(uid) if kind == "fit" else "QC",
                         **dict(zip(pcs, score))})
    meta = {"matrix_id": result.get("matrix_id"), "scaling": result.get("scaling"),
            "imputation": result.get("imputation"),
            "explained_variance_ratio": result.get("explained_variance_ratio")}
    scores = tsv_table("scores", ("unit_id", "set", "group", *pcs), rows, meta=meta)
    loadings = np.asarray(result["loadings"], dtype=float)
    lrows = [{"feature_id": fid, **feature_identity(ds, fid), **dict(zip(pcs, loadings[:, j]))}
             for j, fid in enumerate(result["kept_features"])]
    return [scores, tsv_table("loadings", ("feature_id", "name", "id_evidence", *pcs), lrows, meta=meta)]
