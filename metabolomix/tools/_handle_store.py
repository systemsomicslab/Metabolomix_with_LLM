"""ハンドルの読み込みの指定をディスクに残し、追い出したハンドルを読み直す（r2 の 8。非ツールの共有部品）。

ハンドル（`core.handles.DatasetHandle`）は「読み込みの指定」で、データセット・行列・結果はそのキャッシュ。
指定は 1 ハンドル 1 ファイル（`<設定ファイルのフォルダ>/data/handles/<handle_id>.json`。`lipidmix.handle.v1`）:

- 入力（`load_dataset` の入口・パス・極性・アダプタ・値の欄・未完了を読むか）と、ライブラリを読むか（`auto` / `none`）
- 試料の表（`dataset_set_sample_metadata` の行）・除外（`dataset_exclude`）・アッセイ種別・同定の判定し直し
- 前処理の手順（今の行列の設定・群の上書き・除外）と、比較（spec と log2FC の閾値）・PCA（行列・尺度・成分の数・補完・群）

読み直し（`restore`）は入力を同じアダプタで開き、データの指紋が記録と同じかを確かめてから（違えば
`DATASET_HANDLE_STALE`）、試料の表・除外を当て、行列と結果を同じ手順で作り直す（ID は決定的なので同じ ID に
戻る）。作り直せなかった行列・結果は `load_notes` に書いて飛ばす（読み直しは止めない）。`library_load` で
明示に読んだライブラリは記録しない（データセットが覚えたライブラリだけを開き直す）。

記録するのは入力から開いたハンドル（`source.kind` が `load_dataset` の入口）だけ。`session.dataset = ds` の
ハンドルと定量・統合の派生は記録せず、追い出さない。`core.handles.persistence` にこのモジュールを入れるのは
`tools/handle_tools.py` の import（サーバの起動で必ず通る）。
"""
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

from metabolomix.core import handles, user_config
from metabolomix.core.atomic_io import DomainError, atomic_write_json

__all__ = ["SCHEMA", "handles_dir", "save", "restore", "stub", "delete", "saved_records"]

SCHEMA = "lipidmix.handle.v1"
#: 記録するハンドルの入口（`load_dataset` の 4 つ）。
RELOADABLE_KINDS = ("directory", "mztab_path", "job_path", "pipeline_path")
_ID_RE = re.compile(r"^dh_[0-9a-f]{12}$")
#: 読み直しのアダプタ（記録の `adapter`）→ `open_dataset(source=...)`。
_SOURCE_OF_ADAPTER = {"msdial_folder": "folder", "mztab": "mztab"}


def handles_dir() -> Path:
    """記録の置き場所（設定ファイルのフォルダの `data/handles`。参照ライブラリのキャッシュと同じ流儀）。"""
    return user_config.config_file_path().parent / "data" / "handles"


def _path(handle_id: str) -> Path | None:
    if not isinstance(handle_id, str) or not _ID_RE.match(handle_id):
        return None
    return handles_dir() / f"{handle_id}.json"


def _jsonable(value):
    """JSON に書けるならその値（書けなければ None）。"""
    from metabolomix.core.serialization import json_safe

    try:
        safe = json_safe(value)
        json.dumps(safe, ensure_ascii=False)
        return safe
    except (TypeError, ValueError):
        return None


# --- 書く ---------------------------------------------------------------------

def _matrices(ds, dataset_hash: str) -> list[dict]:
    """今の（古くない）行列の前処理の手順（登録の順）。古さは `stats_results.get_matrix` と同じ規則で、指紋は
    測り直さずハンドルの値を使う（呼び出しのたびに行列全体を測らない）。"""
    revision = getattr(ds, "metadata_revision", 0)
    out = []
    for matrix_id, entry in sorted((getattr(ds, "stat_matrices", None) or {}).items(),
                                   key=lambda kv: kv[1].get("seq") or 0):
        if entry.get("metadata_revision") != revision or entry.get("dataset_hash") != dataset_hash:
            continue
        config = _jsonable(entry.get("config"))
        if config is None:
            continue
        out.append({"matrix_id": matrix_id, "config": config,
                    "group_overrides": dict(entry.get("group_overrides") or {}),
                    "exclusions": {"samples": list(entry["exclusions"]["samples"]),
                                   "features": list(entry["exclusions"]["features"])},
                    "origin": entry.get("origin"),
                    **({"record_id": entry["record_id"]} if entry.get("record_id") else {})})
    return out


def _results(ds, matrix_ids: set[str]) -> list[dict]:
    """作り直せる結果（比較と PCA。今の行列から出たもの）の手順。"""
    revision = getattr(ds, "metadata_revision", 0)
    out = []
    for result_id, record in (getattr(ds, "results", None) or {}).items():
        kind = record.get("kind") if isinstance(record, dict) else None
        if kind not in ("compare", "stat_pca") or record.get("matrix_id") not in matrix_ids:
            continue
        if (record.get("provenance") or {}).get("metadata_revision", revision) != revision:
            continue
        if kind == "compare":
            spec = _jsonable(record.get("spec"))
            if spec is None:
                continue
            out.append({"kind": kind, "result_id": result_id, "matrix_id": record["matrix_id"],
                        "spec": spec, "log2fc_threshold": record.get("log2fc_threshold"),
                        **({"origin": record["origin"]} if record.get("origin") else {})})
        else:
            out.append({"kind": kind, "result_id": result_id, "matrix_id": record["matrix_id"],
                        "scaling": record.get("scaling"), "n_components": record.get("n_components"),
                        "impute": record.get("impute"), "groups": record.get("groups")})
    return out


def _snapshot(handle) -> dict:
    from metabolomix.analysis.result_state import dataset_fingerprint

    ds = handle.loaded_dataset
    if getattr(handle, "_hashed_dataset", None) is not ds:
        # 入力の指紋はデータセットごとに 1 回だけ測る（読み込みで決まり、解析の状態では変わらない）
        handle.dataset_hash = dataset_fingerprint(ds)
        handle._hashed_dataset = ds
    matrices = _matrices(ds, handle.dataset_hash)
    results = _results(ds, {m["matrix_id"] for m in matrices})
    kept = {r["result_id"] for r in results}
    last_diff = (getattr(ds, "last_differential", None) or {}).get("result_id")
    last_pca = (getattr(ds, "last_pca", None) or {}).get("result_id")
    return {
        "schema": SCHEMA,
        "handle_id": handle.handle_id,
        "source": dict(handle.source),
        "arf2_path": handle.arf2_path,
        "dcl_path": handle.dcl_path,
        "polarity": handle.polarity,
        "polarity_source": handle.polarity_source,
        "dataset_hash": handle.dataset_hash,
        "analysis_dir": getattr(ds, "analysis_dir", None),
        "counts": {"n_features": len(getattr(ds, "feature_ids", None) or []),
                   "n_samples": len(getattr(ds, "sample_names", None) or []),
                   "assay_kind": getattr(ds, "assay_kind", "unknown")},
        "state": {
            "assay_kind": getattr(ds, "assay_kind", "unknown"),
            "metadata_revision": getattr(ds, "metadata_revision", 0),
            "sample_metadata_rows": _jsonable(getattr(ds, "sample_metadata_rows", None)),
            "sample_ids": list(getattr(ds, "sample_ids", None) or []),
            "excluded_samples": dict(getattr(ds, "excluded_samples", None) or {}),
            "excluded_features": dict(getattr(ds, "excluded_features", None) or {}),
            "identity_requalified": _jsonable(getattr(ds, "identity_requalified", None)) or {},
            "matrices": matrices,
            "results": results,
            "last_differential": last_diff if last_diff in kept else None,
            "last_pca": last_pca if last_pca in kept else None,
        },
    }


def save(handle) -> None:
    """ハンドルの指定を書く（前に書いたものと同じなら書かない）。入力から開いたハンドルだけ。ロックを持って呼ぶ。"""
    if (handle.source or {}).get("kind") not in RELOADABLE_KINDS or handle.loaded_dataset is None:
        return
    path = _path(handle.handle_id)
    if path is None:
        return
    blob = _snapshot(handle)
    text = json.dumps(blob, sort_keys=True, ensure_ascii=False, default=str)
    if text != getattr(handle, "_persisted_text", None):
        path.parent.mkdir(parents=True, exist_ok=True)
        atomic_write_json(path, {**blob, "saved_at": time.strftime("%Y-%m-%dT%H:%M:%S%z")})
        handle._persisted_text = text
    handle.saved = True
    handle.counts = dict(blob["counts"])


# --- 読む ---------------------------------------------------------------------

def _read(handle_id: str) -> dict | None:
    path = _path(handle_id)
    if path is None:
        return None
    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(record, dict) or record.get("schema") != SCHEMA \
            or record.get("handle_id") != handle_id:
        return None
    return record


def stub(handle_id: str):
    """記録から、追い出した状態のハンドルを作る（記録が無い・読めなければ None）。"""
    record = _read(handle_id)
    if record is None:
        return None
    handle = handles.DatasetHandle(
        None, polarity=record.get("polarity"), polarity_source=record.get("polarity_source"),
        source=record.get("source") or {}, arf2_path=record.get("arf2_path"),
        dcl_path=record.get("dcl_path"), handle_id=handle_id)
    handle.saved = True
    handle.dataset_hash = record.get("dataset_hash")
    handle.counts = dict(record.get("counts") or {})
    handle.analysis_dir = record.get("analysis_dir")
    return handle


def saved_records(*, exclude: set[str] | frozenset = frozenset(), limit: int | None = 20) -> list[dict]:
    """ディスクにある記録（新しい順。`exclude` の ID は除く。`limit=None` なら全部）。一覧（`dataset_list`）が使う。"""
    try:
        files = sorted(handles_dir().glob("dh_*.json"), key=lambda p: p.stat().st_mtime, reverse=True)
    except OSError:
        return []
    out = []
    for path in files:
        handle_id = path.stem
        if handle_id in exclude or not _ID_RE.match(handle_id):
            continue
        record = _read(handle_id)
        if record is None:
            continue
        out.append(record)
        if limit is not None and len(out) >= limit:
            break
    return out


def delete(handle_id: str) -> None:
    path = _path(handle_id)
    if path is None:
        return
    try:
        path.unlink()
    except FileNotFoundError:
        pass


def restore(handle) -> None:
    """記録から入力を開き直し、指定を当て直して `handle` に入れる（ロックを持って呼ぶ）。

    記録が無ければ `DATASET_HANDLE_NOT_FOUND`、入力が開けなければその DomainError、データが記録の後に
    変わっていれば `DATASET_HANDLE_STALE`（今のデータで続けるなら load_dataset で開き直す）。"""
    from metabolomix.analysis.result_state import dataset_fingerprint
    from metabolomix.dataset import opening

    record = _read(handle.handle_id)
    if record is None:
        raise DomainError("DATASET_HANDLE_NOT_FOUND",
                          f"ハンドル {handle.handle_id} の記録が無い（閉じたか、記録の置き場所が変わった）。"
                          "load_dataset で開き直してください。", {"dataset_handle": handle.handle_id})
    src = record.get("source") or {}
    kind = src.get("kind")
    if kind not in RELOADABLE_KINDS or not src.get("path"):
        raise DomainError("DATASET_HANDLE_NOT_FOUND",
                          f"ハンドル {handle.handle_id} の記録に入力が無い。load_dataset で開き直してください。",
                          {"dataset_handle": handle.handle_id})
    try:
        opened = opening.open_dataset(
            **{kind: src["path"]}, polarity=src.get("polarity"),
            source=_SOURCE_OF_ADAPTER.get(src.get("adapter"), "auto"),
            measure=src.get("measure") or "peak_height",
            allow_incomplete=bool(src.get("allow_incomplete", False)))
    except DomainError as exc:
        raise DomainError(exc.code,
                          f"ハンドル {handle.handle_id} の入力（{Path(src['path']).name}）を読み直せない: {exc.message}",
                          {**(exc.details or {}), "dataset_handle": handle.handle_id}) from exc
    ds = opened.dataset
    recorded = record.get("dataset_hash")
    if recorded is not None and dataset_fingerprint(ds) != recorded:
        raise DomainError(
            "DATASET_HANDLE_STALE",
            f"ハンドル {handle.handle_id} の入力（{Path(src['path']).name}）が、記録した後に変わっている"
            "（データの指紋が違う）。前の行列・結果は作り直せないので開き直していない。今のデータで続けるなら"
            " load_dataset で開き直してください（新しいハンドルになる）。",
            {"dataset_handle": handle.handle_id, "input": Path(src["path"]).name})
    notes = _apply_state(ds, record.get("state") or {})
    ds.load_notes = [*(getattr(ds, "load_notes", None) or []), *notes]
    handle.dataset_hash = recorded or dataset_fingerprint(ds)
    handle._hashed_dataset = ds
    handle._dataset = ds
    if src.get("library") != "none":
        from metabolomix.tools.handle_tools import _open_library_for

        store, _note = _open_library_for(ds)
        handle.library.store = store
        handle.library.source_path = store.library_file_name if store is not None else None
    handle.saved = True
    # 書いた記録と同じ中身なので、次の保存は書き直さない
    handle._persisted_text = json.dumps({k: v for k, v in record.items() if k != "saved_at"},
                                        sort_keys=True, ensure_ascii=False, default=str)


def _requalified_of(ds, stored: dict) -> dict:
    """記録の判定し直しを `{verdict, rule_hash}` で戻す。前の形（名前と InChIKey を持った）の記録のうち、InChIKey が
    今の同定と別の物質のもの（別の物質を確かな同定に格上げしていた）は捨てる。"""
    from metabolomix.analysis import identity_evidence

    out = {}
    for fid, entry in (stored or {}).items():
        if not isinstance(entry, dict) or entry.get("verdict") not in ("qualified", "not_qualified"):
            continue
        key = str(entry.get("inchikey") or "").strip()[:14].upper()
        if key and key != identity_evidence.feature_inchikey(ds, str(fid))[:14].upper():
            continue
        out[str(fid)] = {"verdict": entry["verdict"], "rule_hash": entry.get("rule_hash")}
    return out


def _apply_state(ds, state: dict) -> list[str]:
    """試料の表・除外・種別・判定し直しを当て、行列と結果を作り直す。作り直せなかったものの注記を返す。"""
    from metabolomix.analysis import stats_results
    from metabolomix.analysis.stats import pca as stats_pca
    from metabolomix.analysis.stats import preprocess as stats_preprocess
    from metabolomix.analysis.stats import spec_v2
    from metabolomix.analysis.stats.data import from_dataset
    from metabolomix.core import session_state

    notes: list[str] = []
    rows = state.get("sample_metadata_rows")
    if rows:
        ds.sample_metadata_rows = rows
        ds.sample_ids = list(state.get("sample_ids") or [row.get("sample_id") for row in rows])
    ds.excluded_samples = dict(state.get("excluded_samples") or {})
    ds.excluded_features = dict(state.get("excluded_features") or {})
    ds.metadata_revision = int(state.get("metadata_revision") or 0)
    ds.assay_kind = session_state.normalize_assay_kind(state.get("assay_kind") or "unknown")
    if state.get("identity_requalified"):
        ds.identity_requalified = _requalified_of(ds, state["identity_requalified"])
    ds.stat_matrices = {}
    ds.results = {}
    prepared_of: dict[str, object] = {}
    for item in state.get("matrices") or []:
        try:
            inputs = {"exclude_samples": list(item["exclusions"]["samples"]),
                      "exclude_features": list(item["exclusions"]["features"]),
                      "group_overrides": dict(item.get("group_overrides") or {})}
            study = from_dataset(ds, **inputs)
            prepared = stats_preprocess.preprocess(study, item["config"])
            if prepared.matrix_id != item["matrix_id"]:
                notes.append(f"行列 {item['matrix_id']} は作り直すと ID が変わった（{prepared.matrix_id}）ので、"
                             "前の ID では引けない。dataset_preprocess で作り直してください。")
            entry = stats_results.register_matrix(
                ds, prepared, item["config"], inputs["group_overrides"],
                exclusions={"samples": inputs["exclude_samples"], "features": inputs["exclude_features"]},
                origin=item.get("origin"))
            if item.get("record_id"):
                entry["record_id"] = item["record_id"]
            prepared_of[item["matrix_id"]] = prepared
        except (DomainError, ValueError, KeyError, TypeError) as exc:
            notes.append(f"行列 {item.get('matrix_id')} を作り直せなかった（{type(exc).__name__}）。")
    for item in state.get("results") or []:
        prepared = prepared_of.get(item.get("matrix_id"))
        if prepared is None:
            continue
        try:
            if item["kind"] == "compare":
                spec = item["spec"]
                given = spec.get("input") or {}
                study = from_dataset(ds, exclude_samples=list(given.get("exclude_samples") or []),
                                     exclude_features=list(given.get("exclude_features") or []),
                                     group_overrides=dict(given.get("group_overrides") or {}))
                run = spec_v2.run_spec_v2(spec, study, prepared=prepared)
                rec = stats_results.register_compare(ds, run, log2fc_threshold=item["log2fc_threshold"],
                                                     units=prepared.units, make_current=False,
                                                     origin=item.get("origin"))
            else:
                result = stats_pca.pca(prepared, scaling=item["scaling"], n_components=item["n_components"],
                                       impute=item["impute"])
                rec = stats_results.register_pca(ds, result, item.get("groups"), make_current=False)
            if rec["result_id"] != item["result_id"]:
                notes.append(f"結果 {item['result_id']} は作り直すと ID が変わった（{rec['result_id']}）。")
        except (DomainError, ValueError, KeyError, TypeError) as exc:
            notes.append(f"結果 {item.get('result_id')} を作り直せなかった（{type(exc).__name__}）。")
    for attr, key in (("last_differential", "last_differential"), ("last_pca", "last_pca")):
        rid = state.get(key)
        if rid and rid in ds.results:
            setattr(ds, attr, ds.results[rid])
    return notes


handles.persistence = sys.modules[__name__]
