"""比較の全行の表（全特徴 × 全対比と、F 検定）。統計の記録の隣に書く（`stats_records.RecordTable`）。

`dataset_compare`・`dataset_overview`（中の比較）・`dataset_analysis_run`（v2 の compare）が、呼ぶたびに記録の隣に書く。
差次的エクスポート（`export_contract.py` の契約の列。別リポジトリ massbank-context との契約）とは別物で、
あちらの列・版は変えない。こちらは比較の行（`stats-compare.v1` の `rows`）をそのまま全列で、同定の列を
添えて書く:

- `rows`: 列は `COLUMNS`（対比 × 特徴。行の順はエンジンの行の順）。`feature_id` の次に特徴の位置の列 `mz`・`rt`
  （`POSITION_COLUMNS`。アライメントスポットの代表の m/z と RT〔分〕＝`feature_metadata` の値。差次的エクスポートの `mz`・`rt` と
  同じ出どころ。位置を持たない行〔外部の行列・クラスの集計〕は空欄）。行の表を読む側は列名で読む（位置で読まない）。
- `ftests`: 多群の omnibus F と要因の F（主効果・交互作用。`stats-compare.v1` の `omnibus` / `factorial`）があるときだけ。
  列は `FTEST_COLUMNS`（`kind` = `omnibus` / `factorial`、`effect` は要因の効果の名前（`group` / `group:B` など）で、
  omnibus では空）。

表の先頭の前提の行（`# キー: 値`。`compare_meta`）に、検定・補正の方法と母集団（対比ごとの数）・検出の判定の閾値・
正規化とドリフト補正の段を書く。行ごとの `in_bh_population` はその行の p が補正の母集団に入ったか（q を持つ行）、
`gap_filled_reference` / `gap_filled_test` は値はあるが検出されていない（MS-DIAL の gap-fill の埋め値）個体の数
（`detected_*` は検出された個体の数、`n_*` は値のある個体の数、`n_units_*` は群の個体の数）。
値の書き方は `stats_records.cell`。無限大は `inf` と書く（F の `df2` は事前分布の自由度 `df_prior` が ∞ のとき
∞＝χ² の極限で、空欄の「計算していない」と区別する）。`confounded` は `true`（その対比が完全交絡）/ `false` /
空欄（バッチ不明で評価できない。交絡なしではない）。
同定の列は `feature_metadata`（`.arf2` / mzTab-M SME）を先に、無ければ `feature_annotations`（SML。
MS1 注釈）から取る。`name` は MS-DIAL の確からしさの印（`low score:` など）を外した名前で、`id_evidence` は同定の
証拠の水準（`msms_matched` / `msms_low_score` / `ms1_only` / `unannotated`。`identity_evidence`）。名前を読むときは
いつも水準と組で読む。`msi_level` は道具が付けた MSI の水準（解析フォルダのデータセットだけが持つ。mzTab-M では空欄）。
MCP・セッションには依存しない（`ds` と比較の結果を受け取って表を作るだけ）。
"""
from __future__ import annotations

import numbers

from metabolomix.analysis import identity_evidence
from metabolomix.analysis.stats_records import RecordTable, tsv_table

__all__ = ["COLUMNS", "FTEST_COLUMNS", "IDENTITY_COLUMNS", "POSITION_COLUMNS", "STAT_COLUMNS", "compare_meta",
           "identity_of", "normalization_of", "position_of", "record_tables"]

IDENTITY_COLUMNS = ("name", "ontology", "inchikey", "id_evidence", "annotation_source",
                    "msms_assigned", "msi_level")
STAT_COLUMNS = ("reference", "test", "status", "reason", "effect_kind", "n_reference", "n_test",
                 "n_units_reference", "n_units_test",
                 "detected_reference", "detected_test", "gap_filled_reference", "gap_filled_test",
                 "quantity_judgeable", "constant_in_group",
                 "confounded", "mean_reference", "mean_test", "log2fc", "se", "ci_low", "ci_high",
                 "ci_unavailable_reason", "rules_out_up_fc", "rules_out_down_fc", "auc",
                 "statistic", "df", "p", "in_bh_population", "q", "q_interpretation", "bh_population", "bh_n",
                 "presence_p", "presence_q", "presence_verdict", "verdict", "verdict_reason")
#: 特徴の位置の列（アライメントスポットの代表の m/z と RT〔分〕。`rows` だけが持つ）。
POSITION_COLUMNS = ("mz", "rt")
COLUMNS = ("contrast_id", "feature_id", *POSITION_COLUMNS, *IDENTITY_COLUMNS, *STAT_COLUMNS)
FTEST_COLUMNS = ("kind", "effect", "feature_id", "name", "id_evidence", "f", "df1", "df2", "f_p", "f_q")


def identity_of(ds, fid: str) -> dict:
    """特徴 1 つの同定の列（`IDENTITY_COLUMNS` のキー）と、表に出す名前 `display_name`
    （`identity_evidence.display_name`。MS/MS の一致に届かない名前は `m/z@RT（候補 X、MS1 のみ）`）。"""
    meta = (getattr(ds, "feature_metadata", None) or {}).get(fid) or {}
    ann = (getattr(ds, "feature_annotations", None) or {}).get(fid) or {}
    ident = meta.get("identity") or {}
    evidence = identity_evidence.feature_evidence(ds, fid)
    return {"name": evidence["name"] or "",
            "ontology": meta.get("ontology") or ann.get("ontology") or "",
            "inchikey": meta.get("inchikey") or ann.get("inchikey") or "",
            "id_evidence": evidence["level"],
            "display_name": identity_evidence.display_name(ds, fid),
            "annotation_source": meta.get("annotation_source") or "",
            "msms_assigned": meta.get("msms_assigned"),
            "msi_level": ident.get("msi_level")}


def _number(value) -> float | None:
    """数（numpy のスカラーも）だけを float にする。真偽・文字列・None は None。"""
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        return None
    return float(value)


def position_of(ds, fid: str) -> dict:
    """特徴 1 つの位置の列（`POSITION_COLUMNS`）: アライメントスポットの代表の m/z と RT（分）。無ければ None（表では空欄）。"""
    meta = (getattr(ds, "feature_metadata", None) or {}).get(fid) or {}
    return {"mz": _number(meta.get("mz")), "rt": _number(meta.get("rt"))}


def _step(steps, name: str) -> dict | None:
    return next((s for s in steps or [] if s.get("step") == name), None)


def normalization_of(steps) -> dict | None:
    """前処理の段の並びから正規化の段の要点（方法・頼んだ方法・参照・係数の特徴・当てなかった理由）。無ければ None。"""
    step = _step(steps, "normalize")
    if step is None:
        return None
    keys = ("status", "method", "requested", "reference", "reference_definition", "reason",
            "factor_features", "factor_feature_basis", "factors_set_to_one")
    out = {k: step[k] for k in keys if step.get(k) is not None}
    if step.get("by_polarity"):
        out["by_polarity"] = sorted(step["by_polarity"])
    return out


def _drift_of(steps) -> dict | None:
    step = _step(steps, "drift")
    if step is None:
        return None
    return {k: step[k] for k in ("status", "method", "reason") if step.get(k) is not None}


def compare_meta(engine: dict, steps) -> dict:
    """比較の表の前提の行（検定・補正の方法と母集団・検出の判定・正規化）。`steps` は行列の前処理の段。"""
    bh = engine.get("bh_population") or {}
    presence = engine.get("presence") or {}
    return {
        "result_schema": engine.get("schema"),
        "matrix_id": engine.get("matrix_id"),
        "test": engine.get("test"),
        "effect_size": (engine.get("effect_size_definition") or {}).get("name"),
        "ci_level": engine.get("ci_level"),
        "p_adjust_method": engine.get("p_adjust_method"),
        "bh_population": bh.get("name"),
        "bh_population_n_by_contrast": bh.get("n_by_contrast"),
        "q_interpretation": bh.get("q_interpretation"),
        # 母集団の素性（r2 の 5）: 行列の特徴の数・狭めたもの・除外した特徴・狭めた母集団の特徴（全量）
        "n_features_matrix": bh.get("n_features_matrix"),
        "bh_population_narrowed_by": bh.get("narrowed_by"),
        "excluded_feature_ids": bh.get("excluded_feature_ids"),
        "bh_population_feature_ids": bh.get("feature_ids"),
        "n_not_judgeable_by_contrast": bh.get("n_not_judgeable_by_contrast"),
        "detection_available": presence.get("detection_available"),
        "min_detected_fraction": presence.get("min_detected_fraction"),
        "verdict_rule": engine.get("verdict_rule"),
        "subject_source": engine.get("subject_source"),
        "normalization": normalization_of(steps),
        "drift": _drift_of(steps),
    }


def _ftest_rows(engine: dict, ident) -> list[dict]:
    rows = []
    for o in engine.get("omnibus") or []:
        rows.append({"kind": "omnibus", "effect": None, **o, **ident(o["feature_id"])})
    factorial = engine.get("factorial") or {}
    for o in factorial.get("rows") or []:
        rows.append({"kind": "factorial", **o, **ident(o["feature_id"])})
    return rows


def record_tables(ds, engine: dict, *, steps=None, prefix: str | None = None) -> list[RecordTable]:
    """比較の結果（`stats-compare.v1`）の全行の表。F 検定があれば `ftests` も。

    `prefix` を渡すと表の名前は `<prefix>` と `<prefix>.ftests`（`dataset_analysis_run` の解析ごと）、無ければ
    `rows` と `ftests`。`steps` は行列の前処理の段（前提の行の正規化に書く）。
    """
    cache: dict[str, dict] = {}

    def ident(fid):
        if fid not in cache:
            cache[fid] = identity_of(ds, fid)
        return cache[fid]

    meta = compare_meta(engine, steps)
    position: dict[str, dict] = {}

    def where(fid):
        if fid not in position:
            position[fid] = position_of(ds, fid)
        return position[fid]

    rows = [{**r, **ident(r["feature_id"]), **where(r["feature_id"])} for r in engine["rows"]]
    out = [tsv_table(prefix or "rows", COLUMNS, rows, meta=meta)]
    ftests = _ftest_rows(engine, ident)
    if ftests:
        out.append(tsv_table(f"{prefix}.ftests" if prefix else "ftests", FTEST_COLUMNS, ftests, meta=meta))
    return out
