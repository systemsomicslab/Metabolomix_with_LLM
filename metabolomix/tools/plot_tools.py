"""描画の MCP ツール `dataset_plot`（spec §8）。`kind` ごとの関数へ振り分ける。

入力は `DatasetState`（ハンドル）。数値・描画の組み立ては `plots/*` の純粋な部品を使い、ここは
結果の選び方（古い結果は描かない）・別の kind の引数の扱い（断らずに外して notes）・`.EIC.aef` の出所・戻り値の形だけを持つ。
作った図の記録は `ds.figures[kind]` に置き、`save_figure(kind=...)` がそこから描く。

`kind` と形式名（Use-LLLM が読む）:
    volcano        lipidmix.volcano.v1        直近の差次的結果（2 群）か `result_id`
    pca            lipidmix.pca_scores.v1     直近の `dataset_pca` か `result_id`。`color_by`
    loadings       lipidmix.pca_loadings.v1   同じ PCA。`pcs` `top_n` `value`
    group_intensity  lipidmix.group_intensity.v1   項目（クラス・分子種）ごとの群別の試料別強度
    species        lipidmix.species_intensity.v1 分子種（スポット）ごとの群別の値（割合か強度）
    species_pca    lipidmix.species_pca.v1    選んだ分子種の PCA のスコア図（結果も登録する）
    eic            lipidmix.eic.v1            `feature_id`（= MasterAlignmentID）の試料別クロマトグラム
    eic_compounds  lipidmix.eic.multi.v1      1 試料に同定済みの物質を重ねる

group_intensity / species / species_pca は `plot_species_kinds.py`（項目の解決・行は `plots/dataset_rows.py`）。
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from typing import Callable

import numpy as np
from mcp.server.fastmcp import Image
from mcp.types import ToolAnnotations

from metabolomix.analysis import result_state, stats_results
from metabolomix.analysis.dataset_analysis import included_sample_indices
from metabolomix.core.atomic_io import DomainError
from metabolomix.core.mcp_core import mcp
from metabolomix.core.mcp_errors import missing_state, mztab_error
from metabolomix.core.serialization import json_payload
from metabolomix.core.tool_helpers import is_stat_pca, stat_pca_rows
from metabolomix.dataset.artifacts import artifact_path
from metabolomix.analysis import identity_evidence
from metabolomix.plots import eic as eic_plot
from metabolomix.plots import pca_loadings as loadings_plot
from metabolomix.plots import group_intensity as group_intensity_plot
from metabolomix.plots import pca_scores as scores_plot
from metabolomix.plots import render as plot_render
from metabolomix.plots import species as species_plot
from metabolomix.plots import volcano as volcano_plot
from metabolomix.plots.result_output import build_annotated, figure_annotations
from metabolomix.tools import plot_species_kinds
from metabolomix.tools._contrast_choice import contrast_envelope
from metabolomix.tools._holder import resolve_holder

__all__ = ["dataset_plot"]

#: 結果（`ds.last_*` / `ds.results`）から描く kind。`result_id` を受ける。
RESULT_KINDS = ("volcano", "pca", "loadings")

#: 項目を選んで群ごとに描く kind（`plot_species_kinds`）が共有する引数。
_ITEM_ARGS = ("items", "groups", "low_reliability_samples", "standard_samples", "apply_curation",
              "exclude_auto_likely_wrong")

#: kind ごとの引数。ここに無い引数が渡されたら使わず、どの kind の引数かを説明（payload は `notes`）に書く。
_KIND_ARGS: dict[str, tuple[str, ...]] = {
    "volcano": ("contrast_id",),
    "pca": ("color_by",),
    "loadings": ("pcs", "top_n", "value"),
    "group_intensity": _ITEM_ARGS + ("detection_limit",),
    "species": _ITEM_ARGS + ("value", "share_basis", "require_msms"),
    "species_pca": _ITEM_ARGS + ("require_msms", "normalize", "log_transform", "orient_by"),
    "eic": ("feature_id", "file_ids"),
    "eic_compounds": ("file_id", "names", "ontologies"),
}

#: `top_n=0`（loadings）は全特徴量。既定は主成分ごとに正負の上位 15。
_DEFAULT_TOP_N = 15


class _Missing(Exception):
    """前提の状態が無い（`missing_state` の封筒にする）。"""

    def __init__(self, state: str, required_tools: list[str], message: str):
        super().__init__(message)
        self.state, self.required_tools, self.message = state, required_tools, message


def _bad(message: str, **details) -> DomainError:
    return DomainError("DATASET_BAD_REQUEST", message, details)


@dataclass
class _Request:
    result_id: str | None = None
    contrast_id: str | None = None
    title: str | None = None
    color_by: str | None = None
    pcs: list[int] | None = None
    top_n: int | None = None
    value: str | None = None
    feature_id: str | None = None
    file_ids: list[int] | None = None
    file_id: int | None = None
    names: list[str] | None = None
    ontologies: list[str] | None = None
    items: list[str] | None = None
    groups: list[str] | None = None
    low_reliability_samples: list[str] | None = None
    standard_samples: list[str] | None = None
    apply_curation: bool | None = None
    exclude_auto_likely_wrong: bool | None = None
    detection_limit: float | None = None
    share_basis: list[str] | None = None
    require_msms: bool | None = None
    normalize: str | None = None
    log_transform: bool | None = None
    orient_by: str | None = None
    given: set = field(default_factory=set)


def _record(kind: str, payload: dict, *, title, caption: str, result_id=None, result=None,
            metadata_revision: int | None = None) -> dict:
    """`ds.figures[kind]` に置く図の記録（`save_figure` が読む）。

    `metadata_revision` は、試料の情報（群・バッチ・役割）を色や題に焼き込んだ図だけが持つ。
    情報が更新されると（結果は現在のままでも）図は古い——`save_figure` が版の違いで拒む。
    """
    return {"kind": kind, "payload": payload, "title": title, "caption": caption,
            "result_id": result_id, "result": result, "metadata_revision": metadata_revision}


# ---------- 結果の選び方（古い結果は描かない） ----------

def _pick_result(ds, family: str, result_id: str | None, *, also_kinds: tuple = ()) -> dict:
    """PCA（family="pca"）か差次的結果（"differential"）を 1 つに決める。

    `result_id` があれば `ds.results` から引き、現在のものでなければ `STALE_ANALYSIS_RESULT`
    （古い結果を現在のものとして描かない）。無ければ直近（`ds.last_pca` / `ds.last_differential`）で、
    無ければ作り直すツールを案内する。`also_kinds` は `result_id` で名指しされたときに family のほかに
    受ける来歴の kind（loadings が `species_pca` の結果を受ける）。
    """
    tool = "dataset_pca" if family == "pca" else "dataset_compare"
    if result_id is None:
        last = ds.last_pca if family == "pca" else ds.last_differential
        if not last:
            what = "PCA" if family == "pca" else "2 群の差次的解析"
            raise _Missing("pca_result" if family == "pca" else "dataset_compare_result", [tool],
                           f"直近の{what}の結果がありません。先に {tool} を実行してください"
                           "（前処理・除外・群の変更で古くなった結果は捨てられます）。")
        result_state.assert_current(ds, last)
        return last
    result = (ds.results or {}).get(result_id)
    if result is None:
        raise _bad(f"result_id={result_id} の結果がありません。{tool} の戻り値の result_id を渡すか、"
                   "省いて直近の結果を使ってください。", result_id=result_id)
    accepted = (*also_kinds, "stat_pca" if family == "pca" else "compare")
    if (result.get("provenance") or {}).get("kind") not in accepted:
        raise _bad(f"result_id={result_id} は{'PCA' if family == 'pca' else '差次的解析'}の結果ではありません"
                   f"（{tool} の result_id を渡してください）。", result_id=result_id)
    result_state.assert_current(ds, result)
    return result


def _result_id(result: dict) -> str | None:
    return (result.get("provenance") or {}).get("result_id")


# ---------- volcano / pca / loadings ----------

def _volcano(ds, req: _Request) -> dict:
    result_id, contrast_id = req.result_id, req.contrast_id
    if result_id is not None:                       # `result_id#contrast_id`（特徴検索が出す形）も受ける
        result_id, contrast_id = stats_results.split_result_ref(result_id, contrast_id)
    record = _pick_result(ds, "differential", result_id)
    # 対比 1 つを 2 群の形に読む（複数の対比で contrast_id が無ければ CONTRAST_REQUIRED）。
    result = stats_results.as_two_group(record, contrast_id)
    if not result.get("volcano"):
        raise _bad("この差次的結果は 2 群比較の volcano 点列を持っていません（volcano は 2 群比較だけ）。",
                   result_id=_result_id(result))
    payload = volcano_plot.build_volcano_plot_payload(result, title=req.title)
    points = [p for p in result["volcano"] if volcano_plot._is_drawable(p)]
    up = sum(1 for p in points if p.get("sig") == "up")
    down = sum(1 for p in points if p.get("sig") == "down")
    # 並びは test vs reference（対比 ID `test_vs_ref` と同じ向き。log2fc は正なら test が高い）
    caption = (f"Volcano: {result.get('b')} (n={result.get('n_b')}) vs {result.get('a')} (n={result.get('n_a')})"
               f" — 全 {len(result['volcano'])} 特徴のうち up={up} / down={down} / ns={len(points) - up - down}"
               f"（検定不能 {len(result['volcano']) - len(points)} 件は非描画）。"
               f" しきい値 q<{result.get('q_threshold')}, |log2FC|>={result.get('log2fc_threshold')}。"
               " 個々の特徴量名と統計値は dataset_compare の結果を参照。")
    return _record("volcano", payload, title=req.title, caption=caption,
                   result_id=_result_id(result), result=result)


def _explained(result: dict) -> list:
    """PCA の記録の寄与率（統計エンジンの結果は `engine` の中、分子種 PCA は記録の直下）。"""
    source = result.get("engine") if is_stat_pca(result) else result
    return list((source or {}).get("explained_variance_ratio") or [])


def _pca(ds, req: _Request) -> dict:
    color_by = req.color_by or "group"
    if color_by not in scores_plot.COLOR_BY:
        raise _bad(f"color_by は {' / '.join(scores_plot.COLOR_BY)} のどれかを指定してください"
                   f"（受け取った値: {color_by!r}）。", color_by=color_by)
    result = _pick_result(ds, "pca", req.result_id)
    caveats = []
    scores = stat_pca_rows(result)
    projected = [row["name"] for row in scores if not row["fitted"]]
    if color_by == "group":
        colors = {row["name"]: row["group"] for row in scores}
    elif color_by == "role":
        colors = {row["name"]: row["role"] for row in scores}
    else:
        entry = stats_results.get_matrix(ds, result.get("matrix_id"))
        batch = dict(stats_results.sample_batches(ds))           # QC の注入（試料 ID）
        batch.update({u.unit_id: u.batch for u in entry["prepared"].units} if entry else {})
        colors = {row["name"]: batch.get(row["id"]) for row in scores}
    if projected:
        caveats.append("QC は主成分の軸の計算に使わず、同じ軸へ投影した点（白抜き）。")
    try:
        payload = scores_plot.build_pca_scores_payload(
            scores, _explained(result), colors, color_by=color_by,
            result_id=_result_id(result), title=req.title, caveats=caveats, projected=projected)
    except ValueError as exc:
        raise _bad(str(exc)) from exc
    evr = _explained(result)
    caption = (f"PCA スコア（{len(payload['points'])} 試料、色={color_by}、result_id={_result_id(result)}）: "
               + "、".join(f"PC{i + 1} {v * 100:.1f}%" for i, v in enumerate(evr[:2])) + "。")
    return _record("pca", payload, title=req.title, caption=caption, result_id=_result_id(result),
                   metadata_revision=getattr(ds, "metadata_revision", 0))


def _loadings(ds, req: _Request) -> dict:
    pcs = list(req.pcs) if req.pcs is not None else [1, 2]
    value = req.value or "r"
    if req.top_n is not None and (isinstance(req.top_n, bool) or not isinstance(req.top_n, int)
                                  or req.top_n < 0):
        raise _bad(f"top_n は 0 以上の整数を指定してください（0 は全特徴量。受け取った値: {req.top_n!r}）。")
    top_n = _DEFAULT_TOP_N if req.top_n is None else (None if req.top_n == 0 else req.top_n)
    result = _pick_result(ds, "pca", req.result_id, also_kinds=("species_pca",))
    try:
        if (result.get("provenance") or {}).get("kind") == "species_pca":
            # 分子種 PCA: 特徴の行は結果が持つ（相関 r は autoscale した PCA で計算済み）
            features, r_ok = result["loadings_rows"], True
        else:
            features, r_ok = loadings_plot.dataset_features(ds, result)
        payload = loadings_plot.build_loadings_payload(
            features, source="dataset", result_id=_result_id(result),
            explained_variance_ratio=_explained(result), pcs=pcs,
            top_n=top_n, value=value, r_available=r_ok)
    except ValueError as exc:
        raise _bad(str(exc)) from exc
    parts = "、".join(f"{p['pc']} {p['explained_pct']}%（{len(p['rows'])} 行）" for p in payload["panels"])
    caption = (f"PCA ローディング（result_id={payload['result_id'] or '(なし)'}、値={payload['value']}）: {parts}。")
    if payload["caveats"]:
        caption += " 注意: " + " / ".join(payload["caveats"])
    return _record("loadings", payload, title=req.title, caption=caption, result_id=_result_id(result))


# ---------- eic / eic_compounds ----------

def _eic_file(ds):
    path = artifact_path(ds, "eic")
    if path is None:
        raise DomainError(
            "COMPANION_ARTIFACT_MISSING",
            "このデータセットには .EIC.aef が無いため、EIC は描けません（mzTab-M だけから読んだデータセット、"
            "または .EIC.aef を持たない解析フォルダ）。.EIC.aef を含む MS-DIAL の解析フォルダを "
            "load_dataset(directory=...) で開き直してください。",
            {"role": "eic", "artifact_paths": sorted(getattr(ds, "artifact_paths", None) or {})})
    return path


def _catalog_records(ds) -> list[dict]:
    """データセットの特徴表を、EIC の照合部品（`eic/identity_map` `eic/mz_backfill`）が食う
    `.arf2` 風のレコードにする。特徴 ID は MasterAlignmentID（整数）のものだけ。"""
    heights = np.zeros(len(ds.feature_ids))
    matrix = getattr(ds, "feature_matrix", None)
    if matrix is not None and len(ds.feature_ids):
        values = np.asarray(matrix, dtype=float)
        kept = included_sample_indices(ds)
        if kept is not None:
            values = values[:, kept]
        finite = np.isfinite(values)
        heights = np.where(finite, values, 0.0).sum(axis=1) / np.maximum(finite.sum(axis=1), 1)
    records = []
    for index, fid in enumerate(ds.feature_ids):
        try:
            alignment_id = int(fid)
        except (TypeError, ValueError):
            continue
        meta = (ds.feature_metadata or {}).get(fid) or {}
        records.append({"AlignmentID": alignment_id, "Name": meta.get("name"),
                        "Ontology": meta.get("ontology"), "AdductType": meta.get("adduct"),
                        "RT": meta.get("rt"), "MassCenter": meta.get("mz"),
                        "HeightAverage": float(heights[index])})
    return records


def _backfill_notes(ds, spots: list[dict], records: list[dict]) -> list[str]:
    """欠損 m/z（古い MS-DIAL の -1）を特徴表の m/z で補い、注記を返す（`eic/mz_backfill`）。"""
    from metabolomix.eic import mz_backfill

    if not mz_backfill.has_missing_mz(spots):
        return []
    arf2 = artifact_path(ds, "arf2")
    note = mz_backfill.backfill_caveat(mz_backfill.backfill_missing_mz(spots, records),
                                       arf2.name if arf2 else "データセットの特徴表")
    return [note] if note else []


def _contiguity_note(ds) -> list[str]:
    ids = []
    for fid in ds.feature_ids:
        try:
            ids.append(int(fid))
        except (TypeError, ValueError):
            return []
    if sorted(ids) == list(range(len(ids))):
        return []
    return ["特徴 ID は .arf2 の MasterAlignmentID で、連番になっていない（イオンモビリティのデータなど）。"
            ".EIC.aef のスポット番号も同じ MasterAlignmentID の空間なので、特徴 ID をそのまま番号として引いた"
            "（RT と m/z を特徴表と照合している）。"]


def _default_file_ids(ds) -> list[int] | None:
    """`file_ids` を省いたときの試料。解析に残さない試料（`included_sample_indices`）があるときだけ、
    残す試料の FileID に絞る（全試料ならリーダーの既定＝すべて）。FileID を決められなければ None。"""
    kept = included_sample_indices(ds)
    if kept is None:
        return None
    assays = list(getattr(ds, "sample_assay_ids", None) or [])
    if len(assays) != len(ds.sample_names) or not all(str(a).isdigit() for a in assays):
        return None
    return [int(assays[i]) for i in kept] or None


def _eic(ds, req: _Request) -> dict:
    from metabolomix.eic.identity_map import verify_spot_match
    from metabolomix.eic.reader import read_eic_spot_css1

    path = _eic_file(ds)
    if req.feature_id is None:
        raise _bad("kind=eic には feature_id が要ります（dataset_feature_search の feature_id）。")
    fid = str(req.feature_id)
    if fid not in set(ds.feature_ids):
        raise _bad(f"feature_id={fid!r} はこのデータセットの特徴にありません"
                   "（dataset_feature_search で探せます）。", feature_id=fid)
    try:
        spot_id = int(fid)
    except ValueError:
        raise _bad(f"feature_id={fid!r} は整数ではなく、.EIC.aef のスポット番号（MasterAlignmentID）に"
                   "対応づけられません。", feature_id=fid) from None
    file_ids = req.file_ids if req.file_ids is not None else _default_file_ids(ds)
    try:
        spot = read_eic_spot_css1(str(path), spot_id, file_ids=file_ids)
    except ValueError as exc:
        raise _bad(f"EIC を読めませんでした: {exc}（file_ids で 12 試料以内に絞ってください）。",
                   feature_id=fid) from exc
    notes = _backfill_notes(ds, [spot], _catalog_records(ds)) + _contiguity_note(ds)
    meta = (ds.feature_metadata or {}).get(fid) or {}
    if meta.get("rt") is not None and meta.get("mz") is not None and float(spot["mz"]) > 0:
        reason = verify_spot_match({"rt": meta["rt"], "mz": meta["mz"]}, spot)
        if reason:
            notes.append(f"feature {fid} の RT/m/z（{float(meta['rt']):.3f} min / {float(meta['mz']):.4f}）と "
                         f"EIC スポット {spot_id} が合わない（{reason}）。番号の対応が崩れている可能性があり、"
                         "別の特徴のクロマトグラムを見ているかもしれません。")
    payload = eic_plot.build_eic_plot_payload(spot, path, title=req.title)
    payload["caveats"].extend(notes)
    # 同定の証拠の水準（MS-DIAL の判定）。MS/MS の一致に届かない名前は候補として書く
    payload["id_evidence"] = identity_evidence.id_evidence(ds, fid)
    name = identity_evidence.display_name(ds, fid) or fid
    caption = (f"EIC（feature {fid} {name}、m/z {spot['mz']:.4f}、RT {spot['rt']:.2f} min）: "
               f"{len(payload['series'])} 試料のクロマトグラム。")
    return _record("eic", payload, title=req.title, caption=caption)


def _eic_compounds(ds, req: _Request) -> dict:
    from metabolomix.eic.identity_map import select_identity_candidates
    from metabolomix.eic.reader import read_eic_spots_css1

    path = _eic_file(ds)
    file_id = req.file_id
    if isinstance(file_id, bool) or not isinstance(file_id, int):
        raise _bad("kind=eic_compounds には整数の file_id が要ります（1 回の呼び出しで 1 試料。"
                   "試料を比べるときは試料ごとに呼びます）。")
    records = _catalog_records(ds)
    try:
        candidates, caveats, total_matched = select_identity_candidates(
            records, names=req.names, ontologies=req.ontologies)
    except ValueError as exc:
        raise _bad(str(exc)) from exc
    if not candidates:
        raise _bad(f"names={req.names} / ontologies={req.ontologies} に一致する特徴がありません"
                   "（dataset_feature_search で名前・クラスの表記を確認してください）。")
    try:
        spots = read_eic_spots_css1(str(path), [c["spot_id"] for c in candidates], file_ids=[file_id])
    except ValueError as exc:
        raise _bad(f"EIC を読めませんでした: {exc}") from exc
    caveats = caveats + _backfill_notes(ds, spots, records) + _contiguity_note(ds)
    arf2 = artifact_path(ds, "arf2")
    try:
        payload = eic_plot.build_multi_compound_plot_payload(
            candidates, spots, file_id=file_id, file_path=path, arf2_path=arf2,
            top_n=eic_plot.DEFAULT_COMPOUND_TOP_N, title=req.title, queries=req.names,
            ontologies=req.ontologies, caveats=caveats, total_matched=total_matched)
    except ValueError as exc:
        raise _bad(str(exc)) from exc
    # 同定の証拠の水準を系列に並べ、MS/MS の一致に届かない名前は凡例でも候補と分かるように書く
    for item in payload["series"]:
        level = identity_evidence.id_evidence(ds, str(item["spot_id"]))
        item["id_evidence"] = level
        if level in identity_evidence.LEVEL_TEXT:
            item["label"] = f"{item['label']}（{identity_evidence.LEVEL_TEXT[level]}）"
    selection = payload["selection"]
    drawn = "、".join(item["label"] for item in payload["series"]) or "なし"
    sample = payload["sample"].get("sample_name") or f"FileID {file_id}"
    caption = (f"EIC 重ね描き（{sample}）: 候補 {selection['candidates']} 件のうち "
               f"{selection['plotted']} 件を描画 — {drawn}。")
    if selection["dropped"]:
        caption += (f" 除外 {len(selection['dropped'])} 件（理由は output='payload' の "
                    "selection.dropped、または caveats を参照）。")
    return _record("eic_compounds", payload, title=req.title, caption=caption)


#: kind -> 図の記録を作る関数 `(ds, _Request) -> record`。
_KINDS: dict[str, Callable[[object, _Request], dict]] = {
    "volcano": _volcano,
    "pca": _pca,
    "loadings": _loadings,
    "group_intensity": plot_species_kinds.group_intensity,
    "species": plot_species_kinds.species,
    "species_pca": plot_species_kinds.species_pca,
    "eic": _eic,
    "eic_compounds": _eic_compounds,
}


def build_figure(ds, kind: str, **args) -> dict:
    """`kind` の図の記録を作る（`ds.figures` へは置かない。`save_figure(result_id=...)` も使う）。"""
    request = _Request(**args)
    return _KINDS[kind](ds, request)


# ---------- ファイルへの保存（`dataset_plot(output_path=...)` と `save_figure` が共有する） ----------

#: PNG と同名の SVG も書く kind（報告書用に dpi 300）。ほかは dpi 120 の PNG だけ。
SVG_KINDS = ("loadings", "group_intensity", "species", "species_pca")


def write_figure_files(ds, record: dict, out_path, title: str | None = None, *, history_dir=None,
                       caption: str | None = None) -> list:
    """全形式の描画後に置換する。失敗時は元の組を戻し、報告書の場合は変更前の版も残す。
    `caption` は図の上端に入れる 1 行（どのデータの図か。`save_figure` が渡す）。"""
    import filecmp
    import os
    import shutil
    from pathlib import Path
    from tempfile import TemporaryDirectory

    from metabolomix.tools import notes

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out_path.parent) as tmp:
        staged = _render_figure_files(ds, record, Path(tmp) / out_path.name, title=title, caption=caption)
        files = {out_path.parent / p.name: p for p in staged}
        destinations = list(files)
        if history_dir is not None and out_path.with_suffix(".svg") not in files:
            destinations.append(out_path.with_suffix(".svg"))
        with notes._directory_lock(out_path.parent):
            backup_dir = Path(tmp) / "previous"
            changes = {}
            backups = {}
            for path in destinations:
                new = files.get(path)
                if path.is_file():
                    if new is not None and filecmp.cmp(path, new, shallow=False):
                        continue
                    backup_dir.mkdir(exist_ok=True)
                    backups[path] = shutil.copy2(path, backup_dir / path.name)
                elif new is None:
                    continue
                changes[path] = new
            published = []
            try:
                for path, new in changes.items():
                    if new is None:
                        path.unlink()
                    else:
                        os.replace(new, path)
                    published.append(path)
                if history_dir is not None:
                    for path, backup in backups.items():
                        backups[path] = notes.keep_history(backup, history_dir)
            except BaseException:
                for path in reversed(published):
                    if path in backups:
                        os.replace(backups[path], path)
                    else:
                        path.unlink(missing_ok=True)
                raise
    return list(files)


def _render_figure_files(ds, record: dict, out_path, title: str | None = None,
                         caption: str | None = None) -> list:
    """図の記録をファイルに書き、書いたパス（PNG が先）を返す。

    pca / volcano は `save_result_figure`（dpi 120。探索専用・未調整の交絡の但し書きを図に入れる。一時ファイルから
    置換）、loadings / group_intensity / species / species_pca は dpi 300 の PNG と同名 `.svg`、eic / eic_compounds は
    dpi 120 の PNG。`title` を省けば図を作ったときの題。
    """
    from pathlib import Path

    from metabolomix.plots.result_output import save_result_figure

    kind = record["kind"]
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    title = title or record.get("title")
    if kind == "pca":
        save_result_figure(ds, record["payload"], out_path, kind="pca", title=title, caption=caption)
        return [out_path]
    if kind == "volcano":
        save_result_figure(ds, record["result"], out_path, kind="volcano", title=title, caption=caption)
        return [out_path]
    if kind in SVG_KINDS:
        build = {"loadings": loadings_plot.render_loadings_plot,
                 "group_intensity": group_intensity_plot.render_group_intensity_plot,
                 "species": species_plot.render_species_plot,
                 "species_pca": scores_plot.render_pca_scores}[kind]
        if kind == "species_pca":
            title = title or record["payload"]["title"]
        svg = out_path.with_suffix(".svg")
        plot_render.render_files(build, {"png": out_path, "svg": svg}, record["payload"],
                                 dpi=300, title=title, caption=caption)
        return [out_path, svg]
    plot_render.render_files(eic_plot.render_eic_plot, {"png": out_path}, record["payload"],
                             dpi=120, title=title, caption=caption)
    return [out_path]


# ---------- 描画 ----------

def _png(ds, record: dict) -> bytes:
    kind, title = record["kind"], record["title"]
    if kind == "volcano":
        notes = figure_annotations(ds, record["result"])
        return plot_render.render_png(build_annotated, volcano_plot.render_volcano_plot, notes,
                                      record["result"], title=title)
    if kind == "pca":
        notes = figure_annotations(ds, None)
        return plot_render.render_png(build_annotated, scores_plot.render_pca_scores, notes,
                                      record["payload"], title=title)
    if kind == "loadings":
        return plot_render.render_png(loadings_plot.render_loadings_plot, record["payload"], title=title)
    if kind == "group_intensity":
        return plot_render.render_png(group_intensity_plot.render_group_intensity_plot,
                                      record["payload"], title=title)
    if kind == "species":
        return plot_render.render_png(species_plot.render_species_plot, record["payload"], title=title)
    if kind == "species_pca":
        return plot_render.render_png(scores_plot.render_pca_scores, record["payload"],
                                      title=title or record["payload"]["title"])
    return plot_render.render_png(eic_plot.render_eic_plot, record["payload"], title=title)


def _drop_unused_arguments(kind: str, request: _Request) -> list[str]:
    """`kind` が使わない引数を `request` から外し、外したことの注記（どの kind の引数か）を返す。

    断らない: その kind の図は外した引数によらず同じものを描くので、描いて説明（payload は `notes`）に書く
    （`save_figure` の使わない `result_id` / `contrast_id` と同じ扱い）。値の誤りは各 kind が `DATASET_BAD_REQUEST`。
    """
    allowed = set(_KIND_ARGS[kind]) | ({"result_id"} if kind in RESULT_KINDS else set())
    notes = []
    for name in sorted(request.given - allowed):
        owners = ([k for k, args in _KIND_ARGS.items() if name in args]
                  or (list(RESULT_KINDS) if name == "result_id" else []))
        notes.append(f"{name} は kind={' / '.join(owners)} の引数なので使っていない（kind={kind!r}）。")
        setattr(request, name, None)
    request.given &= allowed
    return notes


def _with_notes(envelope: str, notes: list[str]) -> str:
    """誤りの封筒（`{"error": {...}}`）の `details.notes` に、使わなかった引数の注記を足す（注記が無ければそのまま）。

    `dataset_plot` が描けずに返すどの誤りの封筒にも、断らずに外した引数を書く（直して呼び直す前に知れる）。
    `missing_state` の封筒も `details` を持つ（`state` / `required_tools` / `message` はそのまま）。誤りでない封筒
    （`needs_input`）は変えない。
    """
    if not notes:
        return envelope
    body = json.loads(envelope)
    error = body.get("error") if isinstance(body, dict) else None
    if not isinstance(error, dict):
        return envelope
    error["details"] = {**(error.get("details") or {}), "notes": list(notes)}
    return json_payload(body)


@mcp.tool(annotations=ToolAnnotations(
    # 図を ds.figures へ、species_pca は結果を ds.results へ登録する（メモリ上）。`output_path` を渡せば
    # 描いた図をそのファイルにも書く（同じパスは上書き）。
    readOnlyHint=False, destructiveHint=False, idempotentHint=False),
    structured_output=False)
def dataset_plot(
    kind: str,
    dataset_handle: str | None = None,
    result_id: str | None = None,
    output: str | None = None,
    title: str | None = None,
    color_by: str | None = None,
    pcs: list[int] | None = None,
    top_n: int | None = None,
    value: str | None = None,
    feature_id: str | int | None = None,
    file_ids: list[int] | None = None,
    file_id: int | None = None,
    names: list[str] | None = None,
    ontologies: list[str] | None = None,
    items: list[str] | None = None,
    groups: list[str] | None = None,
    low_reliability_samples: list[str] | None = None,
    standard_samples: list[str] | None = None,
    apply_curation: bool | None = None,
    exclude_auto_likely_wrong: bool | None = None,
    detection_limit: float | None = None,
    share_basis: list[str] | None = None,
    require_msms: bool | None = None,
    normalize: str | None = None,
    log_transform: bool | None = None,
    orient_by: str | None = None,
    contrast_id: str | None = None,
    output_path: str | None = None,
) -> list | str:
    """データセットの図を描く。既定は PNG 画像と 1 行の説明。`output_path` を渡せば同じ図をファイルにも書く。

    kind と、その kind だけの引数（別の kind の引数は断らずに使わず、説明の最後の `notes:` 行〔payload は `notes`、描けなかった
    誤りの封筒は `missing_state` も含めて `details.notes`〕にどの kind の引数かを書く）:
      - `volcano`: 直近の 2 群の差次的結果（`dataset_compare`。`result_id` で名指しもできる）。対比が複数の結果は `contrast_id`
        （`T_vs_C` など。`result_id#contrast_id` の形でも可）で 1 つ選ぶ（2 群の対比が複数で省くと `needs_input`〔選択肢は対比の
        一覧〕、交互作用は `CONTRAST_NOT_TWO_GROUP`）。並びは `test vs reference`（log2fc は正なら test が高い）。
      - `pca`: 直近の `dataset_pca`（`result_id` で名指し）。`color_by="group"`（既定）/ `"batch"` / `"role"`。
      - `loadings`: 同じ PCA のローディング（`result_id` に `species_pca` の結果も渡せる。横棒、色は特徴のクラス＝`ontology`）。
        `pcs`（既定 [1, 2]、1〜3 個）、`top_n`（主成分ごとに正負の上位 N。既定 15、0 は全特徴量で 60 まで）、`value="r"`（既定。
        特徴量と主成分スコアの相関）/ `"coefficient"`。
      - `eic`: `feature_id`（`dataset_feature_search` の ID）の試料別クロマトグラム。`file_ids` で試料を絞る（省けば全試料。12 を
        超えるときは要指定。除外した試料は省いた呼び出しから外れる）。
      - `eic_compounds`: 1 試料（`file_id`）に、同定済みの物質（`names` は名前の部分一致、`ontologies` はクラスの完全一致。どちらかが
        要る）を重ねる。RT と m/z が特徴表と合わない物質は描かず、理由は payload の `selection.dropped`。
      - `group_intensity`: 項目（`items` = クラス名〔`ontology` に完全一致。配下の全特徴の合計〕・分子種名〔`|` で分けた候補名に
        完全一致〕・特徴 ID。`"PE+EtherPE"` のように `+` で合算。当たらない項目は N.D.、1〜30 件）ごとに、群（`groups` = 試料名・
        Class ID・因子のトークン。1 群以上。QC・ブランクは `qc` / `blank` を書いたときだけ入る）の試料別の強度合計を 1 パネルに並べる。
        縦軸は log10 で全パネル共通、群は log10 の平均 ± SD。検定はしない（`dataset_compare`）。`detection_limit` は検出下限の破線
        （図と同じ単位。省略時に param ファイルの Minimum peak height を使うのは生のピーク高さだけ）。
      - `species`: `items` を分子種（特徴）に展開し、1 分子種 1 パネル（1 回 40 まで）。`value="share"`（既定。試料ごとの 値 ÷ 分母の
        合計 × 100。棒 = 群平均、ひげ = SD）/ `"intensity"`（log10 の平均 ± SD。payload の `value` は `"height"`）。`share_basis` は
        割合の分母にする項目（省略時は `items`。当たらない部品があれば描かずにエラー）。`require_msms=True` で MS/MS の裏付けの無い
        分子種も（分母からも）除く。
      - `species_pca`: 選んだ分子種（`species` と同じ `items` `groups` `require_msms`）の PCA のスコア図。`normalize="none"`（既定）/
        `"total"`、`log_transform`（既定 True）、`orient_by`（群名。その群の平均スコアが正になる向きにそろえる）。
        `low_reliability_samples` は計算に使わず投影だけ。結果は `result_id`（`lipidmix.species_pca.v1`）で登録する。
      3 つの共通: `low_reliability_samples`（白抜き。平均・SD から外す）、`standard_samples`（その試料にだけ実質的な強度がある分子種を
        クラスの合計から外す）、`apply_curation`（既定 True。`.arf2` の人の判断〔wrong / redundant 除外・assign の付け替え〕）、
        `exclude_auto_likely_wrong`（最新の `curation_review` の likely_wrong も除く）。除いたものは payload の `excluded`。内部標準
        （`(d7)` 等）はクラスの合計に入れない。`dataset_exclude` した試料は描かず、除外した特徴はクラスにも名前指定にも入れない。
        群・試料の情報は図に焼き込む（試料の情報を更新したあとの図は `save_figure` が古いとして拒む）。
    `.EIC.aef` の無いデータセット（mzTab-M だけ）の `eic` 系は COMPANION_ARTIFACT_MISSING。前処理・除外・群の変更で古くなった結果の
    `result_id` は STALE_ANALYSIS_RESULT。`result_id` を省いて直近の結果が無ければ missing_state（作り直すツールを案内）。

    output: `"image"`（既定）= PNG と説明。`"payload"` = 描画中立の点列 JSON（形式名 `lipidmix.volcano.v1` `lipidmix.pca_scores.v1`
        `lipidmix.pca_loadings.v1` `lipidmix.group_intensity.v1` `lipidmix.species_intensity.v1` `lipidmix.species_pca.v1`
        `lipidmix.eic.v1` `lipidmix.eic.multi.v1`。volcano は有意な点を全件、ns の点を間引いて返す）。環境変数
        `LIPIDMIX_PLOT_OUTPUT` で既定を変えられる。画面に出すだけなら image（payload より桁違いに安い）。返す PNG は画素数に上限が
        あり、大きな図は解像度を下げて返す。
    output_path: 描いた図を書くファイル（`.png`。親のフォルダは作る。同じパスは上書き）。`save_figure` と同じ描き方で（返す PNG とは
        別に描く）、loadings / group_intensity / species / species_pca は dpi 300 の PNG と同名の `.svg`、ほかは dpi 120 の PNG。
        書いたパスは説明（payload なら `saved_files`）に出る。
    title: 図の題。dataset_handle: `load_dataset` が返したハンドル（省略時は直近）。

    作った図は kind ごとに最後の 1 つを記録し（`ds.figures[kind]`）、`save_figure(kind=...)` が `reports/figures/` へ書く。
    """
    if feature_id is not None:
        feature_id = str(feature_id)  # MCP クライアントは数字だけの ID を整数で送ることがある
    request = _Request(
        result_id=result_id, contrast_id=contrast_id, title=title, color_by=color_by, pcs=pcs, top_n=top_n, value=value,
        feature_id=feature_id, file_ids=file_ids, file_id=file_id, names=names, ontologies=ontologies,
        items=items, groups=groups, low_reliability_samples=low_reliability_samples,
        standard_samples=standard_samples, apply_curation=apply_curation,
        exclude_auto_likely_wrong=exclude_auto_likely_wrong, detection_limit=detection_limit,
        share_basis=share_basis, require_msms=require_msms, normalize=normalize,
        log_transform=log_transform, orient_by=orient_by)
    request.given = {name for name, given in (
        ("result_id", result_id), ("contrast_id", contrast_id), ("color_by", color_by), ("pcs", pcs), ("top_n", top_n),
        ("value", value), ("feature_id", feature_id), ("file_ids", file_ids),
        ("file_id", file_id), ("names", names), ("ontologies", ontologies), ("items", items),
        ("groups", groups), ("low_reliability_samples", low_reliability_samples),
        ("standard_samples", standard_samples), ("apply_curation", apply_curation),
        ("exclude_auto_likely_wrong", exclude_auto_likely_wrong), ("detection_limit", detection_limit),
        ("share_basis", share_basis), ("require_msms", require_msms), ("normalize", normalize),
        ("log_transform", log_transform), ("orient_by", orient_by)) if given is not None}
    if kind not in _KINDS:
        return mztab_error("DATASET_BAD_REQUEST",
                           f"kind は {', '.join(_KINDS)} のどれかを指定してください（受け取った値: {kind!r}）。",
                           {"kinds": list(_KINDS)})
    # 使わない引数は断らず、戻り値の notes に書く。描けなかった誤りの封筒にも `details.notes` で添える
    # （`_with_notes`。引数の形の誤り・ハンドル・データセットの無いとき・書けないときも）。
    notes = _drop_unused_arguments(kind, request)
    try:
        mode = plot_render.resolve_plot_output(output)
    except ValueError as exc:
        return _with_notes(mztab_error("DATASET_BAD_REQUEST", str(exc), {"output": output}), notes)
    if output_path is not None and not str(output_path).lower().endswith(".png"):
        return _with_notes(mztab_error(
            "DATASET_BAD_REQUEST",
            f"output_path は .png のファイルを指定してください（受け取った値: {output_path!r}）。",
            {"output_path": output_path}), notes)
    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return _with_notes(holder, notes)
    ds = holder.dataset
    if ds is None:
        return _with_notes(missing_state("dataset", ["load_dataset"],
                                         "DatasetState がありません。先に load_dataset を実行してください。"),
                           notes)
    try:
        record = _KINDS[kind](ds, request)
        saved = []
        if output_path is not None:
            from pathlib import Path

            try:
                saved = [str(p) for p in write_figure_files(ds, record, Path(output_path).expanduser(),
                                                            title=title)]
            except OSError as exc:
                # output_path に書けないときだけ（図の組み立て・入力の読み取りの OSError はここに来ない）。
                # 図の置き場（ds.figures）は変えない。
                return _with_notes(mztab_error("FIGURE_SAVE_FAILED", f"図を書けませんでした: {exc}",
                                               {"output_path": output_path}), notes)
        if mode == plot_render.PAYLOAD:
            body = json_payload({**record["payload"], **({"saved_files": saved} if saved else {}),
                                 **({"notes": notes} if notes else {})})
        else:
            png = _png(ds, record)
            caption = record["caption"]
            if saved:
                caption += f" 保存: {', '.join(saved)}"
            if notes:
                caption += "\nnotes: " + " ".join(notes)
            body = [caption, Image(data=png, format="png")]
    except _Missing as exc:
        return _with_notes(missing_state(exc.state, exc.required_tools, exc.message), notes)
    except DomainError as exc:
        # 使わなかった引数も添える（例: eic_compounds に file_id でなく file_ids を渡した）。対比を選ばせる問い
        # （needs_input）は誤りの封筒ではないので変えない
        return _with_notes(contrast_envelope(exc, "dataset_plot"), notes)
    except ValueError as exc:                      # 描くものが無い等（描画部品の検査）
        return _with_notes(mztab_error("DATASET_BAD_REQUEST", str(exc), {"kind": kind}), notes)
    ds.figures[kind] = record
    # 描き直した図は新しいもの（捨てた図の印を消す。save_figure はもう STALE_FIGURE を返さない）
    (getattr(ds, "discarded_figures", None) or {}).pop(kind, None)
    return body
