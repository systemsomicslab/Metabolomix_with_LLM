"""再解析の spec で呼ぶ MCP ツール（spec 2026-10-22 §4）。

**再解析で使う**（判定の数字を、その場で書くコードではなく版のあるテスト済みの実装から
出すため）。数値の実装は `metabolomix/analysis/` の純ロジックにあり、ここは spec を
正規化して呼び、戻り値を小さくするだけ。どのツールも `dataset_handle` を受け、省略時は
対話のセッションのデータセットを読む（書き換えない）。

統計を出すツール（`dataset_analysis_run`・`dataset_novel_candidates`・`dataset_mass_accuracy`）と、報告の数字の出どころになる
`dataset_claim_evidence`・`dataset_sample_peaks` は呼ぶたびに `reports/stats/` へ記録を 1 件書き、その隣に全行の表（と結果の
全量の JSON `result`）を書く。戻り値の行が上限を超えるときは断らず、先頭の行と `truncated`・全件数を返す（全行は
`read_report(analysis_id=<record_id>, table=...)`）。
ほかのツールの大きな結果は `output_path` に JSON（キーの順を固定。長い辞書とリストは要素ごとに改行して、
行の範囲で読める）で書き、要約だけを返す。同じ spec・同じ入力なら同じファイルになる。
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Literal

from mcp.types import ToolAnnotations

from metabolomix.core.atomic_io import DomainError, atomic_write_bytes
from metabolomix.core.mcp_core import mcp
from metabolomix.core.mcp_errors import missing_state, mztab_error
from metabolomix.core.serialization import json_payload, round_floats
from metabolomix.tools._holder import resolve_holder

__all__ = ["dataset_alignment_qc", "dataset_analysis_run", "dataset_claim_evidence",
           "dataset_feature_relations", "dataset_homolog_check", "dataset_mass_accuracy",
           "dataset_novel_candidates", "dataset_sample_peaks", "library_msms_qualify"]

#: 戻り値に載せる行の上限（解析ごと）。超えれば先頭の行だけを載せ、`truncated` を立てる（全行は記録の表）。
MAX_INLINE_ROWS = 50

ROW_COLUMNS = ("feature_id", "status", "reason", "group_ref", "group_test", "n_ref", "n_test",
               "mean_ref", "mean_test", "fc_test_over_ref", "log2fc_test_over_ref",
               "statistic", "p", "q", "beta_log2", "effect", "ci_low", "ci_high", "ci_unavailable_reason",
               "direction", "meets_thresholds",
               "merged_from", "detected_reference", "detected_test", "detection_fisher_p",
               "detection_driven", "quantity_judgeable", "constant_in_group")
_SIGNIFICANT = frozenset({"mean_ref", "mean_test", "statistic", "p", "q", "beta_log2",
                          "detection_fisher_p", "effect", "ci_low", "ci_high"})
_DECIMAL4 = frozenset({"fc_test_over_ref", "log2fc_test_over_ref"})


def _cell(column: str, value):
    if value is None:
        return None
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (list, tuple)):
        return ";".join(str(v) for v in value)
    if isinstance(value, float) and math.isfinite(value):
        if column in _SIGNIFICANT:
            return str(float(f"{value:.4g}"))
        if column in _DECIMAL4:
            rounded = round(value, 4)
            return str(0.0 if rounded == 0 else rounded)
        # そのほかの float は有効 6 桁（既定 repr の 17 桁を返さない）
        return str(float(f"{value:.6g}"))
    return str(value)


def rows_table(rows: list[dict], columns=ROW_COLUMNS) -> str:
    from metabolomix.arf2.reader import format_spots_as_table

    cells = [{c: _cell(c, row.get(c)) for c in columns} for row in rows]
    return format_spots_as_table(cells, columns=list(columns)) if cells else ""


def _finite(value):
    """JSON に書けない非有限の float を null にする（集合は並べた list にする）。"""
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {k: _finite(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_finite(v) for v in value]
    if isinstance(value, (set, frozenset)):
        return sorted(_finite(v) for v in value)
    return value


#: `write_result` が 1 行に詰める上限の字数。これより長い辞書・リストは要素ごとに改行する。
JSON_LINE_WIDTH = 1000


def _json_key(key) -> str:
    """辞書のキーを `json.dumps` と同じ規則で JSON の文字列にする（int・float・真偽・None も）。"""
    if isinstance(key, bool):
        key = "true" if key else "false"
    elif key is None:
        key = "null"
    elif not isinstance(key, str):
        key = json.dumps(key)
    return json.dumps(key, ensure_ascii=False)


def _json_lines(value, width: int = JSON_LINE_WIDTH) -> str:
    """値を JSON にする。1 行に収まれば詰め、収まらない辞書・リストは要素ごとに改行する。

    行ごとに区切るのは、大きな結果（割れの組・候補・行）をファイルの行の範囲で読めるようにするため
    （1 行の JSON は行の範囲で区切れない）。空白は改行だけで、字下げはしない。キーは昇順。
    `width` はこの値を詰めて書ける字数で、要素の行は辞書のキー（`"key":`）と区切りの `,` の分を
    引いて渡す——行は `JSON_LINE_WIDTH` 字以下になる。数や文字列だけのリストは、`,` を含めて上限を
    超えない分ずつ詰める。例外は分けられない 1 つの値（長い文字列・長いキーと数）だけで、その行は超える。
    """
    compact = json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"),
                         allow_nan=False)
    if len(compact) <= width or not isinstance(value, (dict, list)) or not value:
        return compact
    if isinstance(value, dict):
        items = []
        for key in sorted(value):
            prefix = _json_key(key) + ":"
            items.append(prefix + _json_lines(value[key], JSON_LINE_WIDTH - len(prefix) - 1))
    elif any(isinstance(v, (dict, list)) for v in value):
        items = [_json_lines(v, JSON_LINE_WIDTH - 1) for v in value]
    else:
        items, line = [], ""
        for text in (json.dumps(v, ensure_ascii=False, allow_nan=False) for v in value):
            # 行の末尾の区切り `,` まで数える（最後の行には付かないが、同じ規則で詰める）
            if line and len(line) + 1 + len(text) + 1 > JSON_LINE_WIDTH:
                items.append(line)
                line = text
            else:
                line = f"{line},{text}" if line else text
        items.append(line)
    opening, closing = ("{", "}") if isinstance(value, dict) else ("[", "]")
    return opening + "\n" + ",\n".join(items) + "\n" + closing


def result_bytes(payload: dict) -> bytes:
    """`write_result` が書くバイト列（キーの順を固定・長い辞書とリストは要素ごとに改行・非有限は null）。"""
    return (_json_lines(_finite(payload)) + "\n").encode("utf-8")


def json_table(name: str, body: bytes):
    """記録の隣に書く全量の JSON の表（`stats_records.json_table`）。"""
    from metabolomix.analysis.stats_records import json_table as _json_table

    return _json_table(name, body)


def write_result(output_path: str, payload: dict) -> str:
    """結果の JSON を書く（`result_bytes`）。同じ中身なら同じバイト列になる。書いた絶対パスを返す。"""
    path = Path(output_path)
    atomic_write_bytes(path, result_bytes(payload))
    return str(path.resolve())


def _dataset_or_error(holder, needed: bool):
    """(ds, error)。データセットが要るのに無ければ missing_state の封筒。"""
    ds = getattr(holder, "dataset", None)
    if needed and ds is None:
        return None, missing_state(
            "dataset", ["load_dataset"],
            "データセットがありません。load_dataset が返したハンドルを渡すか、"
            "先に load_dataset を実行してください。")
    return ds, None


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=False, destructiveHint=False,
                                      idempotentHint=False),
          structured_output=False)
def dataset_analysis_run(spec: dict, dataset_handle: str | None = None) -> str:
    """spec で行列を作って検定する。状態は変えず（ハンドルは読むだけ）、呼ぶたびに記録を 1 件書く。

    spec は論文の方法を写したものでも、自分で決めた群の分け直し（`group_overrides`・試料の表の列の `design.factors`）・
    試料の除外（`exclude_samples`）・層別・順位検定（`mannwhitney`）・共変量・個体ごとの比（v1 の `aggregate` の ratio）
    でもよい。記録が残るので、報告の数字を後から辿れる（試料ごとの値から自分で検定するより、こちらを使う）。

    記録は `reports/stats/<record_id>.json`（step `analysis_run`: 渡した spec と正規化した spec・`rule_hash`・ハンドルの身元・
    戻り値・時刻）。その隣に結果の全量の JSON（表 `result`）と、行を持つ解析ごとの全行の表（表の名前は解析 ID。v2 の compare は
    `dataset_compare` の表と同じ列〔同定の水準・検出と埋め値の個体の数・補正の母集団〕、F 検定は `<解析 ID>.ftests`、composition は
    `<解析 ID>.clr` / `.absolute`）を書く。戻り値の `record` がその場所と表の行数（書けなければ `written: false` と理由。解析は成功）。
    全行は `read_report(analysis_id=record.record_id, table=...)` で読み戻す。

    `spec["schema"] == "analysis-spec.v2"` なら統計エンジン、それ以外は v1（analysis-spec.v1）。spec の形・既定・戻り値の欄は
    `docs_read(topic="reanalysis", section="統計の spec")`（v2 は 2.1）、v1 の `matrix` は `section="行列の recipe"`。
    v1 の欄: `input`（データセットか外部の行列: TSV・MetaboLights の MAF・mwTab・xlsx）・`groups`・`comparison`
    （比較名は `<test>_vs_<ref>`）・`analyses`（名前つきの解析。感度解析は 1 つの spec に並べる）・`covariates`・
    `aggregate`・`features`・`correlate`。v1 の `test.transform="log2"`（既定）は 0 以下の値を黙って欠測にするので、公開された
    処理済みの値の埋め値（群の中で一定の値）を見るなら `transform="none"` で回し、行の `constant_in_group` を見る。

    - 返すのは数字・向き（`direction`）・閾値を機械的に当てた `meets_thresholds` で、再現したかの判定は返さない。
      正規化した spec・`rule_hash`・`input_fingerprint` が入り、同じ spec・同じ入力なら同じ JSON。
    - spec だけで再現する: v2 の除外は `input.exclude_samples` / `exclude_features` と `group_overrides` だけで、
      `dataset_exclude` の除外は読まない（spec に無い除外があれば注意 `dataset_exclusions_not_in_spec`。v1 も読まず、除外が
      あれば `notes` に書く）。割れたスポットの
      まとめ（`features.merge_split`、既定 true。外部の行列では何もしない）は `dataset_alignment_qc` がハンドルに持つ結果を使わない。
      v2 のまとめは `input.merge_split`（既定 false）。真なら前処理の前に、データセットの全試料から見つけた mergeable な
      割れの組を 1 列にまとめ（v1 と同じ組）、戻り値と表 `result` の `merge_split` に組を残す。
    - `aggregate` と `features.feature_ids` は併用できない（`ANALYSIS_SPEC_INVALID`。種ごとの行は aggregate の無い別の spec で回す）。
    - 効かない設定は誤りにせず `notes` に書く。v2 の `bh_population` が reported でない解析の `reported_feature_ids`・
      `normalize.method="none"` の `features` / `exclude_features`・`drift.mode="off"` の `loess_degree`、v1 の `steps` に無い段の
      設定・`merge_split=false` や外部の行列での `features.alignment_qc`・ols でない検定の共変量は捨てる（v2 は正規化した spec と
      `rule_hash` に入れない）。v1 の `correction=none` の `bh_population` と `thresholds.q`（`meets_thresholds` は false）・
      drift_correct の解析が無い spec の `injection_order`・ols の無い spec の `covariates`（この 2 つの TSV は読まない）は spec と
      `rule_hash` に残す。plsda の `n_permutations` は上限 10000 に下げる。
    - v2 の前処理は確認を求めない（`drift.mode="auto"` が補正を当てなかったら、前処理の段と warnings の
      `drift_not_applied_by_default` に理由と呼び直し方）。陽陰を統合したデータセットはドリフト補正と正規化を極性ごとに当てる
      （`dataset_preprocess` と同じ）。plsda の交差検証と並べ替え検定は同じ個体の単位（`design.block`、無ければ `subject_id`）を
      まとめて分割・入れ替える。札の並びが `n_permutations` 以下か 1,000 以下なら、すべて数え上げた正確な p
      （`permutation.method: "exact"`）。p は `min_attainable_p` を下回らない。
    - compare と composition の要約は交絡 `confounding`（`batch_status`・`by_contrast`）を持つ。compare の判定の件数は全対比の
      合計で、対比が 2 つ以上なら対比ごとの件数 `by_contrast` も持つ。

    戻り値は解析ごとに行を TSV で返し、50 行を超える解析は p の小さい順の先頭 50 行だけを載せる（`truncated: true`・`n_rows` が
    全件・`rows_order`。断らない）。集約の要約（`aggregate`）は `contributions`（`share_median` の大きい順）・`members`・`summed`・
    `dropped`・`merged_from` を 50 件までにする（件数は `n_<名前>`、切ったかは `<名前>_truncated`。全量は表 `result`）。
    dataset_handle: ハンドルのデータセット。省略時は対話のセッション。
    """
    from metabolomix.analysis import analysis_spec

    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    if isinstance(spec, dict) and spec.get("schema") == "analysis-spec.v2":
        return _analysis_run_v2(spec, holder)
    from metabolomix.analysis.stats_run_summary import bh_population_summary, first_by_p

    notes: list[str] = []
    try:
        normalized = analysis_spec.normalize_spec(spec, notes=notes)
        ds, error = _dataset_or_error(holder, normalized["input"]["source"] == "dataset"
                                      or normalized["aggregate"] is not None
                                      and "select" in (normalized["aggregate"] or {}))
        if error:
            return error
        result = analysis_spec.run_spec(normalized, ds, notes=notes)
        if normalized["input"]["source"] == "dataset":
            notes.extend(_v1_exclusion_notes(ds))
        if notes:
            result["notes"] = list(notes)
    except DomainError as exc:
        return mztab_error(exc.code, exc.message, exc.details or None)

    summary, truncated, aggregate_cut = [], [], {}
    for analysis in result["analyses"]:
        rows = analysis["rows"]
        item = {
            "analysis_id": analysis["analysis_id"],
            "n_features_in": analysis["matrix"]["n_features_in"],
            "n_features_out": analysis["matrix"]["n_features_out"],
            "bh_population_n": analysis["bh_population_n"],
            # q の読み方（行列の全特徴より狭い母集団なら reproduction_only。q を出さない解析は null）と母集団
            "q_interpretation": analysis.get("q_interpretation"),
            "bh_population": (bh_population_summary(analysis["bh_population"])
                              if analysis.get("bh_population") else None),
            "n_rows": len(rows),
            "n_tested": sum(1 for r in rows if r["status"] == "tested"),
            # 量を判定できず量の比較として出さなかった行（PM レビューの 12）と、その規則を当てたか
            "n_not_judgeable": sum(1 for r in rows if r.get("quantity_judgeable") is False),
            "quantity_rule": analysis.get("quantity_rule"),
            "n_meets_thresholds": sum(1 for r in rows if r["meets_thresholds"]),
            "detection_available": any(r["detected_reference"] is not None for r in rows),
            "n_detection_driven": sum(1 for r in rows if r["detection_driven"]),
            "n_constant_in_group": sum(1 for r in rows if r["constant_in_group"]),
        }
        if "aggregate" in analysis:
            item["aggregate"], cut = _aggregate_summary(analysis["aggregate"])
            if cut:
                aggregate_cut[analysis["analysis_id"]] = cut
        if "covariate_excluded_samples" in analysis:
            item["covariate_excluded_samples"] = analysis["covariate_excluded_samples"]
        shown = first_by_p(rows, MAX_INLINE_ROWS)
        item["rows"] = rows_table(shown)
        item["truncated"] = len(shown) < len(rows)
        if item["truncated"]:
            item["rows_order"] = "p_ascending"
            truncated.append(analysis["analysis_id"])
        summary.append(item)
    if truncated:
        notes.append(_truncated_note(truncated))
    if aggregate_cut:
        notes.extend(_aggregate_cut_notes(aggregate_cut))
    payload = {
        "status": "success",
        "schema": result["schema"],
        "rule_hash": result["rule_hash"],
        "merge_split": {"enabled": result["merge_split"]["enabled"],
                        "source": result["merge_split"]["source"],
                        "n_groups_used": len(result["merge_split"]["groups"]),
                        "n_groups_skipped": len(result["merge_split"]["skipped"]),
                        "groups_hash": result["merge_split"]["groups_hash"]},
        "input_fingerprint": result["input_fingerprint"],
        **({"input_read": result["input_read"]} if "input_read" in result else {}),
        "comparison": result["comparison"],
        "group_ref": result["group_ref"],
        "group_test": result["group_test"],
        "analyses": summary,
        **({"correlate": _correlate_summary(result["correlate"])} if "correlate" in result else {}),
    }
    tail = {**({"notes": notes} if notes else {}),
            "note": "判定（再現したか）は返さない。direction は group_test から見た向き。"}
    tables = [json_table("result", result_bytes(result)),
              *(_v1_rows_table(ds, a) for a in result["analyses"])]
    record = _write_run_record(holder, spec, result, {**payload, **tail}, tables)
    return json_payload({**payload, "record": record, **tail})


def _v1_exclusion_notes(ds) -> list[str]:
    """v1 は spec だけで再現するので `dataset_exclude` の除外を読まない。除外があれば、効いていないことを書く
    （r2 の MTBLS6039: 除外した試料が v1 の検定に入った）。"""
    n_samples = len(getattr(ds, "excluded_samples", None) or {})
    n_features = len(getattr(ds, "excluded_features", None) or {})
    if not (n_samples or n_features):
        return []
    return [f"dataset_exclude の除外（試料 {n_samples}・特徴 {n_features}）は v1 の spec に効いていない（spec だけで"
            "再現するため）。試料を外すなら groups の TSV でその試料の群を空にするか、analysis-spec.v2 の "
            "input.exclude_samples / exclude_features に書く。"]


def _truncated_note(analysis_ids: list[str]) -> str:
    return (f"行が {MAX_INLINE_ROWS} を超える解析（{analysis_ids}）は p の小さい順の先頭 {MAX_INLINE_ROWS} 行だけを載せた。"
            "全行は記録の表（read_report(analysis_id=record.record_id, table=<解析 ID>)）にある。")


def _v1_rows_table(ds, analysis: dict):
    """analysis-spec.v1 の解析 1 つの全行の表（列は `ROW_COLUMNS` に同定の列を足したもの。外部の行列は同定が空欄）。"""
    from metabolomix.analysis.record_tables import rows_with_identity
    from metabolomix.analysis.stats_records import tsv_table

    columns = ("feature_id", "name", "id_evidence", *ROW_COLUMNS[1:])
    return tsv_table(analysis["analysis_id"], columns, rows_with_identity(ds, analysis["rows"]),
                     meta={"schema_of_rows": "analysis-result.v1", "bh_population_n": analysis["bh_population_n"]})


_CONTRIBUTION_COLUMNS = ("feature_id", "share_median", "share_median_ref", "share_median_test",
                         "share_max")
_CORRELATE_COLUMNS = ("analysis_id", "feature_id", "external_id", "merged_into", "n", "rho", "p",
                      "p_method", "reason")
#: 戻り値に名前を並べる試料の数の上限（全件は記録の表 `result`）。
_NAME_LIST_LIMIT = 10


#: 集約の要約で件数を数えて先頭 `MAX_INLINE_ROWS` 件に切るリスト（`merged_from` は辞書で、同じく先頭だけ）。
_AGGREGATE_LISTS = ("members", "summed", "dropped", "merged_from")


def _share_order(index_row: tuple[int, dict]):
    """寄与の並べ替えの鍵: `share_median` の大きい順（null・非有限は後ろ）、同じなら元の順。"""
    index, row = index_row
    share = row.get("share_median")
    usable = (isinstance(share, (int, float)) and not isinstance(share, bool)
              and math.isfinite(share))
    return (not usable, -share if usable else 0.0, index)


def _aggregate_summary(info: dict) -> tuple[dict, list[str]]:
    """集約の要約と、切ったものの名前（寄与 `contributions` が先、あとは `_AGGREGATE_LISTS` の順）。

    和のメンバーごとの寄与（`contributions`）は TSV にする。リストはそれぞれ自分の長さで切る:
    寄与は和に入ったメンバー（`summed`）が `MAX_INLINE_ROWS` を超えたときだけ `share_median` の大きい順
    （和を支配するメンバー）の先頭 `MAX_INLINE_ROWS` 行にし（`contributions_order`）、超えなければ `summed`
    の順の全行のまま。`members`・`summed`・`dropped`・`merged_from` は `MAX_INLINE_ROWS` を超えたものだけ
    先頭 `MAX_INLINE_ROWS` 件を載せる（断らない。`members` だけが長く、和に入ったものが少ないこともある）。
    件数はいつも `n_<名前>`、切ったかは `<名前>_truncated`。全量は記録の表 `result`（結果の JSON。結果と
    `rule_hash` は変えない。戻り値の要約だけを切る）。
    """
    out = {k: v for k, v in info.items() if k != "contributions" and k not in _AGGREGATE_LISTS}
    cut_lists: list[str] = []
    for key in _AGGREGATE_LISTS:
        if key not in info:
            continue
        values = info[key]
        shown = (dict(list(values.items())[:MAX_INLINE_ROWS]) if isinstance(values, dict)
                 else list(values[:MAX_INLINE_ROWS]))
        out[key] = shown
        out[f"n_{key}"] = len(values)
        out[f"{key}_truncated"] = len(shown) < len(values)
        if out[f"{key}_truncated"]:
            cut_lists.append(key)
    if "contributions" not in info:
        return out, cut_lists
    rows = info["contributions"]
    shown = rows
    if len(rows) > MAX_INLINE_ROWS:
        shown = [row for _i, row in sorted(enumerate(rows), key=_share_order)][:MAX_INLINE_ROWS]
        out["contributions_order"] = "share_median_desc"
    out["contributions"] = rows_table(round_floats(shown, digits=4), _CONTRIBUTION_COLUMNS)
    out["n_contributions"] = len(rows)
    out["contributions_truncated"] = len(shown) < len(rows)
    return out, (["contributions"] if out["contributions_truncated"] else []) + cut_lists


def _aggregate_cut_notes(cut_by_analysis: dict[str, list[str]]) -> list[str]:
    """集約の要約で切ったものだけを名指す `notes`（同じものを切った解析は 1 行にまとめる）。

    寄与の並べ替え（`share_median` の大きい順）は寄与そのものを切ったときだけ書く。メンバーの一覧
    だけを切った解析の寄与は `summed` の順の全行で、並べ替えていない。
    """
    where = "記録の全量の JSON（read_report(analysis_id=record.record_id, table=\"result\")）"
    grouped: dict[tuple[str, ...], list[str]] = {}
    for analysis_id, names in cut_by_analysis.items():
        grouped.setdefault(tuple(names), []).append(analysis_id)
    notes = []
    for names, analysis_ids in grouped.items():
        parts = []
        if "contributions" in names:
            parts.append(f"寄与 contributions を share_median の大きい順の先頭 {MAX_INLINE_ROWS} 行")
        lists = [name for name in names if name != "contributions"]
        if lists:
            parts.append(f"{'・'.join(lists)} を先頭 {MAX_INLINE_ROWS} 件")
        notes.append(f"集約の要約（解析 {analysis_ids}）は、{'、'.join(parts)}だけ載せた（件数は n_*、"
                     f"切ったものは *_truncated）。全量は {where} にある。")
    return notes


def _correlate_summary(block: dict) -> dict:
    """`correlate` の要約。行（組ごとの ρ）は TSV で、`MAX_INLINE_ROWS` を超えれば先頭だけ（全行は記録の表 `result`）。"""
    rows = block["rows"]
    out = {"stage": block["stage"], "external": block["external"],
           "n_samples_matched": block["n_samples_matched"],
           "n_unmatched_samples": len(block["unmatched_samples"]),
           "unmatched_samples": block["unmatched_samples"][:_NAME_LIST_LIMIT],
           "n_unmatched_external_samples": len(block["unmatched_external_samples"]),
           "unmatched_external_samples": block["unmatched_external_samples"][:_NAME_LIST_LIMIT],
           "n_rows": len(rows)}
    shown = rows[:MAX_INLINE_ROWS]
    # p は `_cell` が有効 4 桁にする（小数 4 桁に丸めると 5e-5 未満の p が 0.0 に化ける）。ρ だけ小数 4 桁
    out["rows"] = rows_table([{**r, "rho": None if r["rho"] is None else round(r["rho"], 4)}
                              for r in shown], _CORRELATE_COLUMNS)
    out["truncated"] = len(shown) < len(rows)
    return out


def _analysis_run_v2(spec: dict, holder) -> str:
    """analysis-spec.v2 を統計エンジンで実行する（状態を変えず、記録を 1 件書く）。"""
    from metabolomix.analysis import stats_results
    from metabolomix.analysis import stats_run_summary as S
    from metabolomix.analysis.stats.spec_v2 import normalize_spec_v2, run_spec_v2
    from metabolomix.core.serialization import json_safe, truncate_lists

    ds, error = _dataset_or_error(holder, True)
    if error:
        return error
    # 効かない設定を捨てた・上限に下げた理由（normalize_spec_v2）と、行を切った理由をここに集める
    notes: list[str] = []
    try:
        normalized = normalize_spec_v2(spec, notes=notes)
        assay_kind = _assay_kind(holder)
        result = run_spec_v2(normalized, ds, assay_kind=assay_kind)
    except DomainError as exc:
        details = truncate_lists(json_safe(exc.details), S.LIST_LIMIT,
                                 keys=tuple(_DETAIL_LIST_KEYS)) if exc.details else None
        return mztab_error(exc.code, exc.message, details)

    inp = normalized["input"]
    # spec の試料は表示名か試料 ID（名前が先。`stats.data.from_dataset`）、dataset_exclude の除外は表示名。
    # 両方をエンジンの試料 ID にそろえて比べる（同じ試料を ID で書いた spec を「無い除外」と数えない）
    sample_id = stats_results.sample_ids_by_name(ds)
    n_samples = len({sample_id.get(s, s) for s in ds.excluded_samples}
                    - {sample_id.get(s, s) for s in inp["exclude_samples"]})
    n_features = len(set(ds.excluded_features) - set(inp["exclude_features"]))
    extra = ([{"code": "dataset_exclusions_not_in_spec", "n_samples": n_samples,
               "n_features": n_features}] if n_samples or n_features else [])
    summary = S.run_summary(result, extra_warnings=extra)
    by_id = {e["analysis_id"]: e for e in result["analyses"]}
    truncated = []
    for item in summary["analyses"]:
        if item["kind"] not in ("pca", "plsda"):     # 行の表を持たない解析には rows を付けない
            entry = by_id[item["analysis_id"]]
            item["rows"] = S.inline_rows(entry, rows_table, limit=MAX_INLINE_ROWS)
            item["truncated"] = S.n_rows(entry) > MAX_INLINE_ROWS
            if item["truncated"]:
                item["rows_order"] = "p_ascending"
                truncated.append(item["analysis_id"])
    if truncated:
        notes.append(_truncated_note(truncated))
    merge = result.get("merge_split")
    if merge is not None:   # input.merge_split の要約（まとめた組の全量は表 `result` の merge_split）
        summary["merge_split"] = {"enabled": merge["enabled"], "source": merge["source"],
                                  "n_groups_used": len(merge["groups"]), "n_groups_skipped": len(merge["skipped"]),
                                  "groups_hash": merge["groups_hash"]}
    payload = json_safe(round_floats({"status": "success", "assay_kind": assay_kind, **summary}))
    tail = {**({"notes": notes} if notes else {}),
            "note": "判定（再現したか）は返さない。状態は変えていない（記録は record）。"}
    record = _write_run_record(holder, spec, result, {**payload, **tail}, _v2_tables(ds, result))
    return json_payload({**payload, "record": record, **tail})


def _v2_tables(ds, result: dict) -> list:
    """analysis-result.v2 の記録の表: 全量の JSON `result` と、compare（と F 検定）・composition の全行の表。"""
    from metabolomix.analysis import compare_table
    from metabolomix.analysis.stats_records import tsv_table
    from metabolomix.core.serialization import json_safe

    steps = (result.get("preprocess") or {}).get("steps")
    tables = [json_table("result", result_bytes(json_safe(result)))]
    for entry in result["analyses"]:
        aid, res = entry["analysis_id"], entry["result"]
        if entry["kind"] == "compare":
            tables += compare_table.record_tables(ds, res, steps=steps, prefix=aid)
        elif entry["kind"] == "composition":
            for name in ("clr", "absolute"):
                sub = res.get(name)
                if sub is not None:
                    tables.append(tsv_table(f"{aid}.{name}", ("contrast_id", "feature_id", *compare_table.STAT_COLUMNS,
                                                              "n_members", "n_judgeable_members", "member_detection_by_cell"),
                                            sub["rows"], meta=compare_table.compare_meta(sub, steps)))
    return tables


#: エラーの details で切る一覧のキー（件数は `<key>_n_more` に残す）。
_DETAIL_LIST_KEYS = ("samples", "sample_ids", "unit_ids", "feature_ids", "candidates", "examples",
                     "unknown_samples", "unknown_features", "columns")


def _handle_identity(holder) -> dict:
    """記録に残すハンドルの身元（ID・入口の種類と名前・極性・種別。パスは書かない）。

    `dataset_handle` を省いた呼び出しは、固定中（`pinned_handle`）か直近のハンドル。
    """
    from metabolomix.core import handles, session_state
    from metabolomix.tools.handle_tools import _input_name

    handle_id = getattr(holder, "handle_id", None)
    handle = holder if handle_id else None
    if handle is None:
        handle_id = session_state.pinned_handle_id() or getattr(holder, "current_handle_id", None)
        handle = handles.registry.peek(handle_id) if handle_id else None
    source = getattr(handle, "source", None) or {}
    return {"dataset_handle": handle_id, "source_kind": source.get("kind"),
            "source": _input_name(source.get("path")), "polarity": getattr(handle, "polarity", None),
            "assay_kind": _assay_kind(holder)}


def _write_run_record(holder, spec, result: dict, returned: dict, tables=()) -> dict:
    """`reports/stats/` に step `analysis_run` の記録を 1 件書く（名前は時刻と乱数で、呼ぶたびに別のファイル）。

    `inputs` はハンドルの身元と `input_fingerprint`、`settings` は渡した spec・正規化した spec・`rule_hash`、
    `summary` は戻り値（`record` を除く）、`tables` は記録の隣に書く全行の表と全量の JSON。書き先が決まらない・
    書けないときは `{"written": False, "reason"}`。
    """
    from metabolomix.analysis import stats_records
    from metabolomix.core import mcp_core

    try:
        reports_dir = mcp_core._resolve_report_dir(holder, tagged_ok=True)
        written = stats_records.write_stats_record(
            reports_dir, "analysis_run",
            tag=mcp_core.record_tag_of(holder),
            inputs={**_handle_identity(holder), "input_fingerprint": result["input_fingerprint"]},
            parent_ids=[],
            settings={"spec": spec, "normalized_spec": result["spec"], "rule_hash": result["rule_hash"]},
            summary=returned, tables=tables)
    except DomainError as exc:
        return {"written": False, "reason": f"{exc.code}: {exc.message}"}
    except OSError as exc:
        return {"written": False, "reason": f"OSError: {exc}"}
    return stats_records.written_info(written)


def _write_tool_record(holder, ds, step: str, settings: dict, summary: dict, tables) -> dict:
    """`dataset_mass_accuracy`・`dataset_novel_candidates`・`dataset_claim_evidence`・`dataset_sample_peaks` の記録
    （ハンドルの身元とデータの指紋・設定・戻り値と表）。書けないときは `{"written": False, "reason"}`。"""
    from metabolomix.analysis import stats_records
    from metabolomix.analysis.result_state import dataset_fingerprint
    from metabolomix.core import mcp_core
    from metabolomix.core.serialization import json_safe

    try:
        reports_dir = mcp_core._resolve_report_dir(holder, tagged_ok=True)
        written = stats_records.write_stats_record(
            reports_dir, step,
            tag=mcp_core.record_tag_of(holder),
            inputs={**_handle_identity(holder), "dataset_hash": dataset_fingerprint(ds)},
            parent_ids=[], settings=json_safe(settings), summary=json_safe(summary), tables=tables)
    except DomainError as exc:
        return {"written": False, "reason": f"{exc.code}: {exc.message}"}
    except OSError as exc:
        return {"written": False, "reason": f"OSError: {exc}"}
    return stats_records.written_info(written)


def _assay_kind(holder) -> str:
    """そのハンドル（データセット）の脂質／代謝物の別（無ければ unknown）。

    組成のクラスはいつも MS-DIAL の ontology で切る。種別が変えるのはラベル `class_label_kind` と、`lipid` で
    脂質と読めない注釈の特徴を脂質クラスから外して `non_lipid` にまとめ、名前か ClassyFire のクラスと組成式から
    MS-DIAL の脂質クラスが決まった特徴をそのクラスへ移して数える（`lipid_class_relabel`）ことだけ（`composition`）。"""
    return getattr(holder, "assay_kind", "unknown") or "unknown"


# ---------- 共通 ----------

def _polarity(holder, ds) -> str | None:
    """ハンドルなら開いたときに決めた極性、対話のセッションならその場で決める。"""
    if hasattr(holder, "handle_id"):
        return holder.polarity
    from metabolomix.mztab.polarity import dataset_polarity
    return dataset_polarity(ds)[0]


def _spot_query_for(holder, dataset_handle):
    """ハンドルに `.arf2` / `.dcl` が無ければ、対話のフォルダを探さずに断る spot の照会。"""
    from metabolomix.library import tools as library_tools
    from metabolomix.tools._holder import alignment_paths

    arf2_path, dcl_path, lacking = alignment_paths(holder, dataset_handle, None, None)
    if lacking:
        return (lambda *_a, **_k: dict(lacking)), arf2_path, dcl_path
    return library_tools.spot_msms_query, arf2_path, dcl_path


def _library_sha(store) -> str | None:
    return store.summary()["source_sha256"] if store is not None else None


def _bad_mz_tol_ppm(value) -> bool:
    return value is not None and (isinstance(value, bool) or not isinstance(value, (int, float))
                                  or not math.isfinite(value) or value <= 0)


# ---------- MS/MS の合否 ----------

@mcp.tool(annotations=ToolAnnotations(readOnlyHint=False, destructiveHint=False, idempotentHint=True),
          structured_output=False)
def library_msms_qualify(rules: dict, spot_id: int | None = None,
                         precursor_mz: float | None = None, rt: float | None = None,
                         ion_mode: str | None = None, arf2_path: str | None = None,
                         dcl_file: str | None = None, top_n: int = 10,
                         dataset_handle: str | None = None,
                         mz_tol_ppm: float | None = None) -> str:
    """MS/MS の照合に、spec で書いた合否の規則（msms-rules.v1）を当てる。

    照合は `library_match_feature` と同じ（`spot_id` か `precursor_mz` のどちらか一方）。規則の形・既定・検査・候補の表の列は
    `docs_read(topic="reanalysis", section="MS/MS の合否")`。`target` は `inchikey` か、InChIKey が一意に決まらない脂質の種の
    `lipid_species`（同位体の標識のある内部標準の名前は `MSMS_RULES_INVALID`）。既定の規則でも断片の一致を 1 本求め
    （`min_fragments_excl_precursor` 既定 1）、測定の基準ピークに対して `min_fragment_relative_intensity`（既定 0.01）以上の窓だけを
    数える。`checks` に設定した検査を並べ、`verdict` は `qualified` / `not_qualified` / `not_evaluable`（MS/MS が無ければ
    `not_evaluable`。「断片が合わなかった」ではない）。「明らかに別物か」は判断しない。断片と前駆体の組成が両立するか（断片の
    組成が前駆体の組成に含まれるか）は見ない。`rule_hash` は正規化した規則から作る。
    MS-DIAL が付けた `msms_matched` は、類似度の低い一致や少ない断片の一致を含むことがある（研究横断の例: dot 0.21・断片 4 本で
    「セラミド」）。名前を MS/MS で裏付けたと書く前に、この道具で判定し直す。付加体は確かめない: 前駆体の窓の中で別の付加体の
    別の物質が重なることがある（LPC 18:1 の [M+Na]⁺ 544.3374 と LPC 20:4 の [M+H]⁺ 544.3398 は 4.4 ppm）。付加体は、その付加体に
    固有の断片（PC・LPC の [M+H]⁺ は m/z 184.07 が基準ピーク）と、同じ m/z の別のスポットとの比べで確かめる。
    `target_rank` と `top1_is_target`（1 位が目標か）を返し、`spot_id` のスポットに MS-DIAL の注釈があれば `msdial_name`・
    `msdial_rank`・`top_differs_from_msdial` も返す。
    `spot_id` で判定したとき、目標が今の同定（InChIKey の先頭ブロックか脂質の種）と同じなら、判定はデータセットの同定の
    証拠の水準を MS-DIAL の判定より先に決める（`identity_update`、`changed: true`）: `qualified` → `msms_matched`、`not_qualified`
    → `msms_low_score`。名前と InChIKey は MS-DIAL の同定のまま。別の物質を目標にした判定は同定も水準も変えない（`qualified` なら
    `identity_update` は `changed: false` と `other_candidate_matched`。置き換えるのは `curation_submit` の assign だけ）。
    概観・比較の top・検索・書き出しがこの水準を読む。
    データセットを読み直すと消える（同じ規則で呼び直せば同じ水準になる）。

    mz_tol_ppm: 前駆体の窓（MS-DIAL と同じく m/z 500 を超えたら ppm で広がる）に重ねる ppm の絞り込み（任意、0 より大きい数）。
        使った窓は `query`（`mz_tol`・`mz_window`・`mz_tol_ppm`）に出る。
    ion_mode: `positive` / `negative`（`pos` / `neg` / `+` / `-` も可。読めない値は `DATASET_BAD_REQUEST`）。
    dataset_handle: ハンドルのライブラリ・`.arf2` / `.dcl` を使う。省略時は対話のセッション。
    """
    from metabolomix.analysis import msms_rules
    from metabolomix.library import matching
    from metabolomix.library import tools as library_tools

    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    store = holder.library.store
    if store is None:
        lbm_only = library_tools.lbm_only_not_evaluable(holder)
        if lbm_only is not None:
            return json_payload({**lbm_only, "verdict": "not_evaluable", "checks": []})
        return missing_state("library_store", ["library_load", "load_dataset"],
                             "参照ライブラリが読み込まれていません。")
    if (spot_id is None) == (precursor_mz is None):
        return mztab_error("DATASET_BAD_REQUEST", "spot_id か precursor_mz のどちらか一方を指定する",
                           {"field": "spot_id"})
    if isinstance(top_n, bool) or not isinstance(top_n, int) or top_n < 1:
        return mztab_error("DATASET_BAD_REQUEST", "top_n は 1 以上の整数", {"field": "top_n"})
    if _bad_mz_tol_ppm(mz_tol_ppm):
        return mztab_error("DATASET_BAD_REQUEST", "mz_tol_ppm は 0 より大きい有限の数（省略可）",
                           {"field": "mz_tol_ppm"})
    try:
        ion_mode = matching.normalize_ion_mode(ion_mode)
    except ValueError as exc:
        return mztab_error("DATASET_BAD_REQUEST", str(exc), {"field": "ion_mode"})
    try:
        normalized = msms_rules.normalize_rules(rules)
    except DomainError as exc:
        return mztab_error(exc.code, exc.message, exc.details or None)
    from metabolomix.tools._holder import alignment_paths

    arf2_path, dcl_file, lacking = alignment_paths(
        holder, dataset_handle, arf2_path, dcl_file,
        need=("arf2", "dcl") if spot_id is not None else ("dcl",))
    if lacking:
        return json_payload({**lacking, "verdict": "not_evaluable", "checks": []})
    annotation = None
    if spot_id is not None:
        spot = library_tools.spot_msms_query(int(spot_id), arf2_path=arf2_path, dcl_file=dcl_file,
                                             rt=rt, ion_mode=ion_mode)
        measured = spot.get("measured") if spot["status"] == "ok" else None
        if spot["status"] == "ok":
            precursor_mz, rt, ion_mode = spot["precursor_mz"], spot["rt"], spot["ion_mode"]
            annotation = spot.get("msdial_annotation")
    else:
        measured = library_tools._measured_spectrum(precursor_mz, rt=rt, dcl_file=dcl_file)
        spot = {"status": "ok" if measured else "not_found"}
    base = {"rule_hash": msms_rules.rules_hash(normalized), "rules": normalized,
            "query": {"spot_id": spot_id, "precursor_mz": precursor_mz, "rt": rt,
                      "ion_mode": ion_mode}}
    if not measured:
        return json_payload(round_floats({
            "status": spot["status"], "verdict": "not_evaluable", "checks": [], **base,
            "message": spot.get("message") or "MS/MS が無い（未取得）。断片が合わなかったのではない。"}))
    matched = matching.score_candidates(store, precursor_mz=precursor_mz, rt=rt,
                                        ion_mode=ion_mode, measured=measured,
                                        mz_tol_ppm=mz_tol_ppm)
    base["query"].update(msms_rules.query_window(matched["query"]))
    ms2_tol = matched["query"]["ms2_tol"]
    if matched["status"] == "no_candidates":
        return json_payload(round_floats({"status": "no_candidates", "verdict": "not_evaluable",
                                          "checks": [], **base}))
    outcome = msms_rules.qualify(matched["scored"], measured, precursor_mz, normalized,
                                 ms2_tol=ms2_tol)
    cutoffs = matched["dbs_cutoffs"]
    rows = msms_rules.candidate_rows(matched["scored"], precursor_mz, normalized, ms2_tol=ms2_tol,
                                     cutoffs=cutoffs, top_n=top_n)
    columns = list(msms_rules.CANDIDATE_COLUMNS)
    if cutoffs:
        columns.append("passes_dbs_cutoffs")
    if "lipid_species" in normalized["target"]:
        columns += ["lipid_species", "species_route"]
    identity_update = _requalify_identity(holder, spot_id, outcome, normalized, matched["scored"],
                                          base["rule_hash"])
    return json_payload(round_floats({
        "status": "success", **library_tools.identified_by_lbm(holder, spot_id),
        **outcome, **base,
        **({"identity_update": identity_update} if identity_update else {}),
        **matching.msdial_agreement(matched["scored"], annotation),
        **({"dbs_cutoffs": cutoffs} if cutoffs else {}),
        "n_candidates": matched["n_candidates"],
        "candidates": rows_table(rows, columns),
    }))


def _requalify_identity(holder, spot_id, outcome: dict, rules: dict, scored: list, rule_hash: str) -> dict | None:
    """`spot_id` の特徴の同定の証拠の水準を、この判定で置き換える（r2 の 12）。

    水準を変えるのは、目標が今の同定（InChIKey の先頭ブロックか脂質の種）と同じときだけ: `qualified` → `msms_matched`、
    `not_qualified` → `msms_low_score`。名前と InChIKey は MS-DIAL の同定のまま（水準だけを変える）。変えたら
    `{feature_id, id_evidence, name, rule_hash, changed: true}`。

    別の物質を目標にした判定は今の同定を変えない（`not_qualified` は今の同定の確からしさを変えない。`qualified` でも、
    低スコアの取り違えを別の物質の確かな同定に格上げしない）。`qualified` なら `{feature_id, id_evidence, name,
    changed: false, other_candidate_matched: {name, inchikey, rank}}` で返す。同定を置き換えるのは `curation_submit` の
    assign（`curated`）だけ。ほかは None。
    """
    from metabolomix.analysis import identity_evidence, msms_rules

    ds = holder.dataset
    fid = None if spot_id is None else str(spot_id)
    if ds is None or fid is None or fid not in ds.feature_ids:
        return None
    verdict = outcome["verdict"]
    if verdict == "not_evaluable":
        return None
    target = rules["target"]
    current = identity_evidence.feature_evidence(ds, fid)
    if "lipid_species" in target:
        same = (current["name"] is not None
                and msms_rules.record_lipid_species({"name": current["name"]})[0] == target["lipid_species"])
    else:
        key = identity_evidence.feature_inchikey(ds, fid)
        same = bool(key) and key[:14].upper() == target["inchikey_block"]
    if not same:
        if verdict != "qualified":
            return None
        rank = outcome.get("target_rank")
        record = scored[rank - 1][0] if rank else {}
        return {"feature_id": fid, "id_evidence": current["level"], "name": current["name"], "changed": False,
                "other_candidate_matched": {"name": record.get("name") or target.get("lipid_species"),
                                            "inchikey": record.get("inchikey") or None, "rank": rank},
                "note": "目標は今の同定と別の物質なので、同定と水準は変えていない（置き換えるなら curation_submit の assign）。"}
    identity_evidence.record_requalification(ds, fid, verdict=verdict, rule_hash=rule_hash)
    evidence = identity_evidence.feature_evidence(ds, fid)
    return {"feature_id": fid, "id_evidence": evidence["level"], "name": evidence["name"], "rule_hash": rule_hash,
            "changed": True}


# ---------- 同族列 ----------

@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True), structured_output=False)
def dataset_homolog_check(spec: dict, dataset_handle: str | None = None) -> str:
    """同族列の RT の単調性を検査する（homolog-check.v1）。

    spec は `members`（`feature_id`・`carbons`・`double_bonds` を手で並べる）か `auto`（`lipid_class` の SME rank 1 の名前を
    GOSLIN で種のレベルに読んで集める。`evidence` に `sml` を足すと SML の名前も見る。`adduct` で付加体を絞る）のどちらか一方と、
    `rule`（`carbon_direction` 既定 increasing・`double_bond_direction` 既定 decreasing・`max_violations` 既定 0）。
    `P-` は種のレベルで `O-` に直る（プラスマローゲンの列は `lipid_class="PE O-"`）。種のレベルの修飾（`;O` など）は列を分け、
    `"PE;O"` のように修飾を書けばその修飾の種だけを集める。同位体の標識のある内部標準の名前は集めない。
    戻り値は `verdict`（pass / fail / not_evaluable）・比べた隣どうしの対の数 `n_pairs`・違反の TSV・`duplicates`・`rule_hash`。
    比べた対が 0 なら検査していないので `not_evaluable`（理由は `notes`）。名前の読み方・修飾・重複・付加体の比べ方は
    `docs_read(topic="reanalysis", section="同族列")`。

    dataset_handle: ハンドルのデータセット。省略時は対話のセッション。
    """
    from metabolomix.analysis import homolog

    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    ds, error = _dataset_or_error(holder, True)
    if error:
        return error
    try:
        normalized = homolog.normalize_spec(spec)
        if normalized["members"] is not None:
            members = normalized["members"]
            known = set(ds.feature_ids)
            unknown = [m["feature_id"] for m in members if m["feature_id"] not in known]
            if unknown:
                raise DomainError("FEATURE_NOT_FOUND", f"特徴が無い: {unknown}",
                                  {"feature_ids": unknown})
        else:
            features = []
            for fid in ds.feature_ids:
                candidates = (ds.feature_candidates or {}).get(fid) or []
                top = candidates[0] if candidates else {}
                annotation = (ds.feature_annotations or {}).get(fid) or {}
                features.append({"feature_id": fid, "adduct": top.get("adduct"),
                                 "names": {"sme": top.get("chemical_name"),
                                           "sml": annotation.get("name")}})
            members = homolog.members_from_names(features, normalized["auto"])
    except DomainError as exc:
        return mztab_error(exc.code, exc.message, exc.details or None)
    rt_of = {fid: (ds.feature_metadata.get(fid) or {}).get("rt") for fid in ds.feature_ids}
    outcome = homolog.check(members, rt_of, normalized["rule"])
    notes = []
    auto = normalized["auto"]
    modifications = {}
    for m in members:
        modifications.setdefault(m.get("modification") or "", []).append(m["feature_id"])
    if len(modifications) > 1:
        # 修飾の違う種（酸化・水酸化）は保持が違うので、同じ（炭素数, 二重結合数）に混ぜず別の列で比べた。
        # 2 つ以上の修飾が集まるのは lipid_class に修飾を書かないときだけ（書けばその修飾だけを集める）
        breakdown = "・".join(f"{';' + mod if mod else '無修飾'} {len(fids)} 件"
                              for mod, fids in sorted(modifications.items()))
        example = next(mod for mod in sorted(modifications) if mod)
        notes.append(f"集めた種の修飾（GOSLIN の種のレベルの `;` の後ろ）は {breakdown}。修飾の違う種は保持が違うので、"
                     "修飾ごとに別の列で比べた（同じ炭素数・二重結合数でも重複にも隣どうしにもしない。duplicates と"
                     f"違反の種は修飾を添えて書く）。1 つの修飾の列だけを見るなら lipid_class="
                     f"{auto['lipid_class'] + ';' + example!r} のように修飾を書く。")
    if outcome["n_pairs"] == 0:
        n_species = len({(m.get("modification") or "", m["carbons"], m["double_bonds"]) for m in members
                         if rt_of.get(m["feature_id"]) is not None})
        found = (f"auto（lipid_class={auto['lipid_class']!r}・adduct={auto['adduct']!r}・"
                 f"evidence={'/'.join(auto['evidence'])}）が集めた特徴は {len(members)} 件"
                 if auto is not None else f"members は {len(members)} 件")
        notes.append(f"{found}、RT のある種は {n_species} 個で、比べられる隣どうし（同じ二重結合数で炭素数が隣・"
                     "同じ炭素数で二重結合数が隣）の対が無い。検査していないので verdict は not_evaluable"
                     "（違反が無いという意味ではない）。")
        # 修飾を書いた指定（"PE P-;O"）も、クラスの部分が P- なら同じ案内（修飾はそのまま付け直す）
        class_part, wanted_modification = homolog._wanted_class(auto["lipid_class"]) if auto is not None else ("", None)
        if auto is not None and class_part.rstrip().endswith(" P-"):
            ether_class = (class_part.rstrip()[:-2] + "O-"
                           + (f";{wanted_modification}" if wanted_modification is not None else ""))
            notes.append(f"名前は GOSLIN の種のレベルに読むので、P-（プラスマローゲン）は O- に直る（PE P-18:0_20:4 は "
                         f"PE O-38:5）。lipid_class={auto['lipid_class']!r} の種は集まらない——プラスマローゲンの列は "
                         f"lipid_class={ether_class!r} で集める（O- のエーテルと同じ列になる）。")
    # 修飾のある種を集めたときだけ members に modification の列を足す（無修飾だけの列は前と同じ形）
    member_columns = ("feature_id", "carbons", "double_bonds",
                      *(("modification",) if any(modifications) else ()), "rt", "status")
    violations = [{"axis": v["axis"], "low": v["low"], "high": v["high"], "rt_low": v["rt_low"],
                   "rt_high": v["rt_high"], "features_low": ";".join(v["features_low"]),
                   "features_high": ";".join(v["features_high"])} for v in outcome["violations"]]
    return json_payload(round_floats({
        "status": "success",
        "verdict": outcome["verdict"],
        "n_members": len(outcome["members"]),
        "n_pairs": outcome["n_pairs"],
        "n_violations": outcome["n_violations"],
        "violations": rows_table(violations, ("axis", "low", "high", "rt_low", "rt_high",
                                              "features_low", "features_high")),
        "members": rows_table(outcome["members"], member_columns),
        "duplicates": outcome["duplicates"],
        "rule": normalized["rule"],
        "rule_hash": homolog.rule_hash(normalized),
        **({"notes": notes} if notes else {}),
    }, digits=4))


# ---------- 特徴どうしの関係 ----------

@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True), structured_output=False)
def dataset_feature_relations(feature_id: str | int, rt_window: float = 0.05, mz_tol: float = 0.01,
                              min_r: float = 0.7, adducts: list[str] | None = None,
                              dataset_handle: str | None = None) -> str:
    """特徴 1 つについて、同時溶出の特徴と付加体・同位体・源内断片の関係を返す（規則はアラインメントのキュレーションの関係と同じ。
    MS-DIAL のリンクは使わない）。

    rt_window: 同時溶出とみなす RT の差（分、既定 0.05）。
    mz_tol: 関係の m/z の許容（Da、既定 0.01）。
    min_r: 試料間の強度の相関（log1p の Pearson）がこれ以上なら裏付けあり（既定 0.7）。
    adducts: 付加体の候補（省略時はデータセットの極性の既定の層を平らにしたもの）。
    dataset_handle: ハンドルのデータセット。省略時は対話のセッション。

    `as_ion_of`（この特徴が相手のイオン）と `ions_of_this`（相手がこの特徴のイオン）を TSV で返す。付加体の決め方・同位体の
    期待比・`strong` / `ambiguous` / `informational` の条件は `docs_read(topic="reanalysis", section="特徴どうしの関係")`。
    既定の `mz_tol` では Cl の M+2（37Cl）と 13C2 の M+2 が同じ窓に入り、`ambiguous` になる。
    MS-DIAL は同位体のピーク（M+1、37Cl の M+2）や二量体に、別の物質の名前を付けることがある（研究横断で、LPC 18:1 の M+1・
    薬物の 37Cl 体・二量体の例）。名前の付いた特徴を別の物質として数える前に `as_ion_of` を見る。同じ分子の同位体・付加体・
    二量体の行は、互いに独立の裏付けにならない。二量体（[2M+H]⁺ など）と Na 付加体の行の倍率は分子の倍率ではない（強度が
    線形でなく、研究横断の 6 組では二量体の倍率が単量体の 1.2〜4.2 倍）。倍率は主のイオンの行で言う。
    """
    from metabolomix.analysis import claim_evidence, feature_search

    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    ds, error = _dataset_or_error(holder, True)
    if error:
        return error
    polarity = _polarity(holder, ds)
    if adducts is None:
        adducts = [a for tier in feature_search.DEFAULT_ADDUCT_TIERS.get(polarity or "", [])
                   for a in tier]
    try:
        out = claim_evidence.feature_relations(ds, str(feature_id), rt_window=rt_window,
                                               mz_tol=mz_tol, min_r=min_r, adducts=adducts)
    except DomainError as exc:
        return mztab_error(exc.code, exc.message, exc.details or None)
    relation_columns = ("of", "of_name", "relation", "dmz_mda", "drt", "r", "isotope_ratio",
                        "expected_ratio", "isotope_consistent", "strong", "ambiguous",
                        "informational")
    ion_columns = ("ion", "relation", "dmz_mda", "drt", "r", "isotope_consistent", "strong",
                   "ambiguous", "informational")
    return json_payload(round_floats({
        "status": "success",
        "feature_id": out["feature_id"],
        "query": {"rt_window": rt_window, "mz_tol": mz_tol, "min_r": min_r, "adducts": adducts},
        "n_coeluting": len(out["coeluting"]),
        "coeluting": rows_table(out["coeluting"], ("feature_id", "mz", "rt", "drt", "r", "name")),
        "as_ion_of": rows_table(out["as_ion_of"], relation_columns),
        "ions_of_this": rows_table(out["ions_of_this"], ion_columns),
    }, digits=4))


# ---------- 試料ごとのピーク ----------

#: `dataset_sample_peaks` が戻り値に載せる行（特徴 × 試料）の上限。超えれば先頭の特徴の行だけを載せる。
MAX_SAMPLE_PEAK_INLINE_ROWS = 1000
SAMPLE_PEAK_COLUMNS = ("feature_id", "sample", "rt", "mz", "height", "detected")


def _peak_cell(value) -> str | None:
    """`dataset_sample_peaks` の数値のセル（小数 6 桁。非有限・None は空欄）。"""
    if value is None:
        return None
    value = float(value)
    return str(round(value, 6)) if math.isfinite(value) else None


# 呼ぶたびに reports/stats/ へ記録と全行の表を 1 件足す（非冪等。dataset_mass_accuracy と同じ）。output_path を渡せば
# そのパスへも TSV を書く（既存のファイルは置き換える）。
@mcp.tool(annotations=ToolAnnotations(readOnlyHint=False, destructiveHint=False,
                                      idempotentHint=False),
          structured_output=False)
def dataset_sample_peaks(feature_ids: list[str | int], dataset_handle: str | None = None,
                         output_path: str | None = None) -> str:
    """特徴 × 試料ごとのピークの `rt`・`mz`・`height`・`detected` を返す。割れた 2 スポットが 1 つの物質か、RT のドリフトを
    試料ごとに見るための読み取り。全行の表は呼ぶたびに統計の記録に残る（戻り値の `record`）。検定はしないので、この値で
    群を比べるなら `dataset_analysis_run`（検定の記録が残る）で回す。

    feature_ids: 特徴 ID（int でも str でもよい。`str()` に直す。重複は 1 つ）。知らない ID は `DATASET_BAD_REQUEST`
        （details の `unknown`）。
    dataset_handle: ハンドルのデータセット。省略時は対話のセッション。
    output_path: 全量の TSV の写しをここへも書き（既存のファイルは置き換える）、要約（`n_rows`・`n_features`・`n_samples`・
        `output_path`・`sha256`・`record`）だけを返す。省けばこのファイルは書かない（記録と表 `rows` はどちらでも書く）。

    記録: 呼ぶたびに `reports/stats/` へ記録（step `sample_peaks`）を 1 件書き、その隣に全行の表 `rows`（戻り値と同じ列・同じ値。
    `truncated` で切る前の全行）を書く（`read_report(analysis_id=record.record_id, table="rows")`）。この値から自分で計算した
    数字を報告に書くときは、その `record_id` を添える（書けなければ `record.written=false` で、値は返る）。
    行（列 `feature_id, sample, rt, mz, height, detected`）は依頼の特徴の順 × データセットの試料の順の TSV（`rows` の文字列）。
    戻り値に載せるのは 1,000 行まで。超えれば断らず、先頭の特徴から特徴ごとにそろえて載せ、`truncated: true`・`n_rows`（全件）・
    `n_rows_shown`・`n_features_shown` を返す（全行は記録の表 `rows`）。試料ごとの RT の無いデータセット（隣の `.arf` と照合できなかった mzTab-M〔照合は
    `summary` の検出状態の行〕・統合などで作り直したもの）は `DATASET_BAD_REQUEST`（`directory` / `job_path` / `pipeline_path` で解析フォルダを読む）。
    列の意味は `docs_read(topic="reanalysis", section="特徴どうしの関係")` の 6.1。
    """
    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    ds, error = _dataset_or_error(holder, True)
    if error:
        return error
    if not isinstance(feature_ids, list) or not feature_ids:
        return mztab_error("DATASET_BAD_REQUEST", "feature_ids は 1 件以上の特徴 ID のリスト",
                           {"field": "feature_ids"})
    rt_matrix = getattr(ds, "per_sample_rt", None)
    if rt_matrix is None:
        return mztab_error(
            "DATASET_BAD_REQUEST",
            "このデータセットには per_sample_rt が無い（mzTab-M を隣の .arf と照合できなかったか、"
            "統合などで作り直した）。解析フォルダ（.arf）から読むか、照合できる .arf を mzTab-M の隣に置く。",
            {"field": "per_sample_rt", "source_format": getattr(ds, "source_format", None)})
    row_of = {fid: i for i, fid in enumerate(ds.feature_ids)}
    wanted = list(dict.fromkeys(str(f) for f in feature_ids))
    unknown = [f for f in wanted if f not in row_of]
    if unknown:
        return mztab_error("DATASET_BAD_REQUEST", f"データセットに無い特徴 ID: {unknown[:10]}",
                           {"field": "feature_ids", "unknown": unknown[:50]})
    matrix = ds.feature_matrix
    mask = getattr(ds, "detected_mask", None)
    mz_cells = getattr(ds, "per_sample_mz", None) or {}
    n_samples = len(ds.sample_names)
    n_rows = len(wanted) * n_samples
    # 全行を作る（記録の表と output_path に書く）。戻り値に載せるのは上限まで
    rows = []
    for fid in wanted:
        i = row_of[fid]
        cells = mz_cells.get(fid, {})
        for j, sample in enumerate(ds.sample_names):
            mz = cells.get(sample)
            detected = bool(mask[i, j]) if mask is not None else mz is not None
            rows.append({"feature_id": fid, "sample": sample,
                         "rt": _peak_cell(rt_matrix[i, j]), "mz": _peak_cell(mz),
                         "height": _peak_cell(matrix[i, j]),
                         "detected": "true" if detected else "false"})
    from metabolomix.analysis.stats_records import tsv_table
    from metabolomix.arf2.reader import format_spots_as_table

    summary = {"status": "success", "n_features": len(wanted), "n_samples": n_samples,
               "n_rows": n_rows}
    if output_path is None:
        n_features_shown = len(wanted)
        if n_rows > MAX_SAMPLE_PEAK_INLINE_ROWS:
            # 特徴ごとにそろえて載せる（1 つの特徴の試料を途中で切らない。試料が上限を超えるときだけ切る）
            n_features_shown = max(1, MAX_SAMPLE_PEAK_INLINE_ROWS // max(1, n_samples))
        shown = rows[:min(n_features_shown * n_samples, MAX_SAMPLE_PEAK_INLINE_ROWS)]
        payload = {**summary, "truncated": len(shown) < n_rows,
                   "rows": format_spots_as_table(shown, columns=list(SAMPLE_PEAK_COLUMNS))}
        if payload["truncated"]:
            payload.update(
                n_rows_shown=len(shown), n_features_shown=n_features_shown,
                notes=[f"行（特徴 × 試料）が {MAX_SAMPLE_PEAK_INLINE_ROWS} を超える（{len(wanted)} 特徴 × "
                       f"{n_samples} 試料 = {n_rows} 行）ので、先頭の {n_features_shown} 特徴の {len(shown)} 行だけを"
                       "載せた。全行は記録の表（read_report(analysis_id=record.record_id, table=\"rows\")）にある"
                       "（output_path を渡せばファイルにも書く）。"])
    else:
        try:
            data = format_spots_as_table(rows, columns=list(SAMPLE_PEAK_COLUMNS)).encode("utf-8")
            atomic_write_bytes(Path(output_path), data)
        except DomainError as exc:
            return mztab_error(exc.code, exc.message, exc.details or None)
        payload = {**summary, "output_path": str(Path(output_path).resolve()),
                   "sha256": hashlib.sha256(data).hexdigest()}
    # 統計の記録（全行は表 rows。値は戻り値と同じ文字列なので、報告の数字とそのまま照らせる）
    record = _write_tool_record(
        holder, ds, "sample_peaks", {"feature_ids": wanted},
        {k: v for k, v in payload.items() if k != "rows"},
        [tsv_table("rows", SAMPLE_PEAK_COLUMNS, rows,
                   meta={"n_features": len(wanted), "n_samples": n_samples,
                         "detection_available": mask is not None})])
    return json_payload({**payload, "record": record})


# ---------- 証拠の束 ----------

#: output_path なしで戻り値に載せる候補の上限。超えれば `CANDIDATES_ORDER` の先頭だけを載せ、`truncated` を立てる。
MAX_INLINE_CANDIDATES = 10
#: 打ち切ったときに載せる候補の並び（戻り値の `candidates_order`）。
CANDIDATES_ORDER = "default_selection_first"


def _inline_candidates(bundle: dict, limit: int) -> list[dict]:
    """戻り値に載せる候補（`limit` 件まで）。並びは `CANDIDATES_ORDER`:

    既定の特徴（`default_selection` の `selected_feature_id` と `merged_from`）→ 既定の照合で見えた候補
    （`scans` に `default`）→ ほかの候補。同じ段の中は束の並び（データセットの特徴の順）。既定の特徴の
    MS/MS・関係を打ち切りで落とさないため。
    """
    selection = bundle.get("default_selection") or {}
    chosen = set(selection.get("merged_from") or [])
    if selection.get("selected_feature_id") is not None:
        chosen.add(selection["selected_feature_id"])

    def tier(candidate: dict) -> int:
        if candidate["feature_id"] in chosen:
            return 0
        return 1 if "default" in candidate.get("scans", ()) else 2

    # sorted は安定なので、同じ段の中は束の並びのまま
    return sorted(bundle["candidates"], key=tier)[:limit]


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=False, destructiveHint=False,
                                      idempotentHint=False),
          structured_output=False)
def dataset_claim_evidence(spec: dict, dataset_handle: str | None = None,
                           output_path: str | None = None) -> str:
    """1 主張（目標の物質）の証拠の束（claim-evidence.v1）を作る。特徴は決めない（統計は `dataset_analysis_run` を別に呼ぶ）。

    spec: `claim_id`・`target`（`dataset_feature_search` の目標と同じ形。`target_id` は `claim_id`。脂質の種の主張は `inchikey` の
        代わりに `lipid_species`。同位体の標識のある内部標準の名前は `FEATURE_TARGET_INVALID`）・`scan`（`ppm` と `rt_tol_min` の
        水準のリスト、任意で `adduct_tiers`。全組で走査する）・`msms`（`{top_n, rules, mz_tol_ppm}`。`rules` は msms-rules.v1 で
        target は書かない。`mz_tol_ppm` は任意で、前駆体の窓に重ねる ppm の絞り込み）・`relations`（`rt_window` / `mz_tol` /
        `min_r`）・`max_candidates`（既定 50）・`merge_split`（既定 true。割れの組〔`dataset_alignment_qc` の `merge_groups`。
        較正の幅と RT で重なるだけのスポットは入れない〕を 1 つの候補と数え、MS/MS の合否はどれかのスポットが `qualified` なら合格と数える）・`rt_offset_min`（任意。RT の窓の中心のずれ。`dataset_feature_search`
        と同じ意味で、既定の特徴と走査の全変種に効き、幅は変えない）。質量の窓は読み込んだデータの較正の中心と幅
        （`dataset_feature_search` と同じ。`ppm_offset`・`target.ppm` は使わず `notes`）。`scan.ppm` を挙げれば、その幅で較正の
        中心のまわりを走査する（省けば較正の幅だけ。`scans[].ppm` は `"calibrated"`）。各欄の規則と `rule_hash` への入り方は
        `docs_read(topic="reanalysis", section="証拠の束")`。
    output_path: JSON の写しをここへも書き、要約だけを返す。省略時は束を返し、候補が 10 を超えれば断らず先頭の 10 件だけを
        載せる（並びは既定の特徴 → 既定の照合で見えた候補 → ほか。`truncated: true`・`n_candidates` が全件・`n_candidates_shown`・
        `candidates_order`。`max_candidates` で打ち切った数は `max_candidates_truncated`）。どちらでも呼ぶたびに `reports/stats/` へ
        記録（step `claim_evidence`）を書き、束の全量は記録の表 `bundle`（戻り値の `record`。`read_report(analysis_id=
        record.record_id, table="bundle")`）。
    dataset_handle: ハンドルのデータセット・ライブラリ・`.arf2` / `.dcl`。省略時は対話のセッション。

    束は、規則で選んだ既定の特徴（`default_selection`。`dataset_feature_search` の目標照合と同じ規則で、決まらなければ
    `needs_input`）、走査ごとの判定、候補ごとの照合（spot_id = SMF_ID）・合否・関係を持つ。割れの組はいつも既定の閾値で探し、
    `dataset_alignment_qc` がハンドルに持つ結果は使わない。候補ごとの `msms` は使った前駆体の窓 `window`（`mz_tol`・
    `mz_window`・`mz_tol_ppm`）と、`qualify` の `target_rank`・`top1_is_target` を持ち、スポットに MS-DIAL の注釈があれば
    `msdial_name`・`msdial_rank`・`top_differs_from_msdial` も持つ（`library_msms_qualify` と同じ）。`rule_hash`・
    `input_fingerprint`（データの指紋・ライブラリの sha256）を含み、同じ spec・同じ入力なら同じ JSON になる。
    """
    from metabolomix.analysis import claim_evidence, mass_calibration
    from metabolomix.library import tools as library_tools

    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    ds, error = _dataset_or_error(holder, True)
    if error:
        return error
    polarity = _polarity(holder, ds)
    spot_query, arf2_path, dcl_path = _spot_query_for(holder, dataset_handle)
    store = holder.library.store
    # 同定が LBM だけのデータセットでライブラリが無いときは、MS/MS の照合を no_library でなく
    # not_evaluable（理由つき）にする（no_library は library_load を促すが、MSP は無い）。
    lbm_only = library_tools.lbm_only_not_evaluable(holder) if store is None else None
    notes: list[str] = []
    try:
        normalized = claim_evidence.normalize_claim_spec(
            spec, dataset_polarity=polarity, notes=notes,
            calibration=mass_calibration.calibration_of(ds))
        bundle = claim_evidence.build(ds, normalized, store=store,
                                      spot_query=spot_query,
                                      arf2_path=arf2_path, dcl_path=dcl_path,
                                      dataset_polarity=polarity,
                                      library_sha256=_library_sha(store),
                                      no_library_reason=(lbm_only or {}).get("reason"))
        if notes:
            # 効かずに捨てた設定の理由は束にも残す（無ければ欄ごと無いので、束は従来と同じ JSON）
            bundle["notes"] = list(notes)
        written = write_result(output_path, bundle) if output_path else None
    except DomainError as exc:
        return mztab_error(exc.code, exc.message, exc.details or None)
    n_candidates = len(bundle["candidates"])
    if written is None:
        if n_candidates <= MAX_INLINE_CANDIDATES:
            out = round_floats({"status": "success", **bundle})
        else:
            # 候補が多いときは断らず、既定の特徴を先に、先頭の候補だけを載せる（全件は記録の表 bundle）
            shown = _inline_candidates(bundle, MAX_INLINE_CANDIDATES)
            cut_notes = [f"候補が {MAX_INLINE_CANDIDATES} を超える（{n_candidates} 件）ので、既定の特徴 → 既定の"
                         f"照合で見えた候補 → ほかの候補の順（同じ段の中は特徴の並び順）の先頭 {len(shown)} 件"
                         "だけを載せた。全件は記録の表 bundle（read_report(analysis_id=record.record_id, "
                         "table=\"bundle\")）にある。"]
            if bundle["truncated"]:
                cut_notes.append(f"max_candidates={normalized['max_candidates']} で {bundle['truncated']} 件を"
                                 "打ち切っている（記録の表にも入らない。要るなら max_candidates を増やす）。")
            partial = {k: v for k, v in bundle.items() if k not in ("candidates", "truncated", "notes")}
            out = round_floats({
                "status": "success", **partial, "candidates": shown,
                "truncated": True, "n_candidates": n_candidates, "n_candidates_shown": len(shown),
                "candidates_order": CANDIDATES_ORDER, "max_candidates_truncated": bundle["truncated"],
                "notes": notes + cut_notes,
            })
    else:
        out = round_floats({
            "status": "success", "output_path": written, "claim_id": bundle["claim_id"],
            "rule_hash": bundle["rule_hash"], "input_fingerprint": bundle["input_fingerprint"],
            "default_selection": bundle["default_selection"],
            "n_candidates": n_candidates, "truncated": bundle["truncated"],
            "scans": [{k: s[k] for k in ("ppm", "rt_tol_min", "status", "selected_feature_id")}
                      for s in bundle["scans"]],
            **({"notes": notes} if notes else {}),
        })
    # 統計の記録（束の全量は表 bundle。戻り値の要約は候補を除く。PM レビューの 19）
    summary = {k: v for k, v in out.items() if k != "candidates"}
    record = _write_tool_record(holder, ds, "claim_evidence",
                                {"spec": spec, "normalized_spec": normalized, "rule_hash": bundle["rule_hash"]},
                                summary, [json_table("bundle", result_bytes(bundle))])
    return json_payload({**out, "record": record})


# ---------- 質量精度・新しい知見の候補 ----------

@mcp.tool(annotations=ToolAnnotations(readOnlyHint=False, destructiveHint=False,
                                      idempotentHint=False),
          structured_output=False)
def dataset_mass_accuracy(band_edges: list[float] | None = None, rank: int = 1,
                          subset: Literal["rank1", "msms_matched"] = "rank1",
                          dataset_handle: str | None = None) -> str:
    """SME（MS/MS の照合で付いた同定）の質量誤差（ppm）の分布を m/z 帯ごとに返し、照合に当てている較正を並べる。

    band_edges: 帯の境界（理論 m/z。既定 [200] → `<200` と `≥200`）。
    rank: 見る SME 候補の順位（既定 1）。
    subset: `rank1`（既定。rank の SME すべて）か `msms_matched`（そのうち、特徴の MS/MS が参照スペクトルに照合されたもの。
        `rank=1` のときだけで、ほかは `DATASET_BAD_REQUEST`。列の無い mzTab では `subset_available: false` と `note` を付けて
        n=0 を返す）。
    dataset_handle: ハンドルのデータセット。省略時は対話のセッション。

    帯ごとに `n median q1 q3 within_5ppm within_10ppm` と勧める許容幅 `recommended_mz_tol_ppm`、全体の勧めは
    `recommended_tolerance`（`n` `mz_tol_ppm` `median_ppm` `mad_ppm` `basis`）。勧める幅は `ceil(|中央値| + 3 × MAD)` で、
    同定が 10 件未満なら null（`reason: too_few`）。
    `calibration`（mass-calibration.v1）は読み込みの後に 1 度測った質量のずれの較正で、極性ごと・m/z の帯ごとの中心（中央値）と
    幅（3 × 1.4826 × MAD を切り上げ、3 ppm 以上）を持つ。目標照合（`dataset_feature_search` / `dataset_claim_evidence`）・
    新しい知見の候補・キュレーションの質量の帯・`library_match_feature` の `mz_tol_ppm` の絞り込みの中心は、これが自動で当たる
    （引数で渡さない。r2 の 4）。この道具の帯（`band_edges`）と `subset` は見るための切り方で、較正を変えない。`subset` の既定
    `rank1` は、特徴の MS/MS が参照スペクトルに照合されていない同定も含む（絞るなら `msms_matched`）。理論 m/z の出所 `theoretical_mz_source`（`mztab` / `formula_adduct` / `mixed`）と、試料ごとの誤差と
    注入順の関係 `injection_trend`（`per_injection`・`spearman_rho`・`rho_unavailable_reason`・`n_samples`・
    `injection_order_source`・`warnings`。試料ごとの実測 m/z が無ければ `{"status": "unavailable"}`）の意味は
    `docs_read(topic="reanalysis", section="質量精度")`。
    呼ぶたびに `reports/stats/` へ記録（step `mass_accuracy`）を 1 件書き、その隣に同定ごとの誤差の表 `rows`（特徴・理論と実測の
    m/z・ppm・名前と同定の水準）を書く（`read_report(analysis_id=record.record_id, table="rows")`）。
    """
    from metabolomix.analysis import mass_accuracy, mass_calibration

    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    ds, error = _dataset_or_error(holder, True)
    if error:
        return error
    edges = [200.0] if band_edges is None else band_edges
    if (not isinstance(edges, list) or not all(isinstance(e, (int, float)) and not isinstance(e, bool)
                                                and e > 0 for e in edges)):
        return mztab_error("DATASET_BAD_REQUEST", "band_edges は正の数のリスト",
                           {"field": "band_edges"})
    if isinstance(rank, bool) or not isinstance(rank, int) or rank < 1:
        return mztab_error("DATASET_BAD_REQUEST", "rank は 1 以上の整数", {"field": "rank"})
    if subset not in mass_accuracy.SUBSETS:
        return mztab_error("DATASET_BAD_REQUEST", f"subset は {list(mass_accuracy.SUBSETS)}",
                           {"field": "subset"})
    if subset == "msms_matched" and rank != 1:
        return mztab_error("DATASET_BAD_REQUEST",
                           "subset=msms_matched は rank 1 の同定だけ（SML の照合の旗は rank 1 の同定を"
                           "表す）", {"field": "rank"})
    available = subset != "msms_matched" or mass_accuracy.has_match_information(ds)
    rows = mass_accuracy.sme_ppm(ds, rank=rank, subset=subset) if available else []
    summary = mass_accuracy.band_summary(rows, [float(e) for e in edges])
    extra = {} if available else {
        "subset_available": False,
        "note": "この mzTab の SML に opt_global_spectrum_matched が無く、MS/MS で照合された同定を"
                "選べない（n=0）。subset=rank1 を使う"}
    payload = round_floats({"status": "success", "rank": rank, "subset": subset,
                            **extra,
                            "theoretical_mz_source": _theoretical_mz_source(ds),
                            "band_edges": sorted(float(e) for e in edges),
                            **summary,
                            "injection_trend": mass_accuracy.injection_trend(ds, rows),
                            "calibration": mass_calibration.calibration_of(ds)},
                           digits=4)
    record = _write_tool_record(holder, ds, "mass_accuracy",
                                {"band_edges": payload["band_edges"], "rank": rank, "subset": subset},
                                payload, [_mass_rows_table(ds, rows)])
    return json_payload({**payload, "record": record})


_MASS_COLUMNS = ("feature_id", "name", "id_evidence", "inchikey", "adduct", "theoretical_mz", "mz", "ppm")


def _mass_rows_table(ds, rows: list[dict]):
    """質量精度の記録の表: 同定ごとの理論と実測の m/z と誤差（ppm）。`name` は SME の候補の名前、`id_evidence` は特徴の水準。"""
    from metabolomix.analysis import identity_evidence
    from metabolomix.analysis.stats_records import tsv_table

    out = [{**r, "id_evidence": identity_evidence.id_evidence(ds, r["feature_id"])} for r in rows]
    return tsv_table("rows", _MASS_COLUMNS, out, meta={"theoretical_mz_source": _theoretical_mz_source(ds)})


def _theoretical_mz_source(ds) -> str:
    """SME の理論 m/z の出所（`DatasetState.theoretical_mz_source`。`mztab` / `formula_adduct` / `mixed`）。"""
    return getattr(ds, "theoretical_mz_source", None) or "mztab"


def _novel_result_stats(ds, result: dict, source: dict, *,
                        dataset_hash: str | None = None) -> tuple[dict, dict]:
    """2 群比較の結果からの統計（特徴 ID → log2fc・p・q）と、割れのまとめの記録。

    `merge_split` が真でまとめる組が 1 つでもあれば、すべての特徴の統計をまとめた行列で検定し
    直した値にする（q はまとめた後の全特徴の BH。`dataset_feature_search` の `merge_split` と
    同じ規則・同じ実装）。組が無ければ結果の値のまま。
    """
    from metabolomix.analysis import feature_search

    def _rows(found):
        # 統計エンジンの行は判定も渡す（新しい知見の候補は changed の行だけ。R16）。analysis-spec.v1 の行は判定を持たない
        return {row["feature"]: {"log2fc_test_over_ref": row.get("log2fc"),
                                 "p": row.get("p"), "q": row.get("q"),
                                 **({"verdict": row["verdict"]} if "verdict" in row else {})}
                for row in found.get("results") or []}

    stats_rows = _rows(result)
    enabled = bool(source.get("merge_split"))
    merge = {"enabled": enabled, "source": None, "groups": []}
    if enabled:
        plan = feature_search.merge_plan(ds, alignment_qc_path=source.get("alignment_qc"),
                                         field="statistics.alignment_qc",
                                         dataset_hash=dataset_hash)
        merged = feature_search.merged_results(ds, [result], plan["groups"], ds.feature_ids)
        for redone in merged["results"].values():
            stats_rows = _rows(redone)
        merge.update(source=plan["source"], groups=list(merged["touched"].values()))
    return stats_rows, merge


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=False, destructiveHint=False,
                                      idempotentHint=False),
          structured_output=False)
def dataset_novel_candidates(spec: dict, dataset_handle: str | None = None) -> str:
    """新しい知見の候補の一覧（novel-candidates.v1）。論文の同定リストとの突き合わせはしない。

    SME（rank 1）の同定があり、質量誤差が読み込んだデータの較正の窓（極性・m/z の帯ごとの中心と幅。`dataset_mass_accuracy` の
    `calibration`。規則の `mass_calibration` として `rule_hash` に入る）に入り、
    q が `q_max` 未満の特徴から、`exclude`（`feature_ids`・`inchikey_blocks`）を除いた一覧を q の昇順で返す（`rule_hash` つき）。
    spec の `statistics` は次のどちらか:
    - `{"result_id"}`（`dataset_compare` の 2 群比較。q に加えて判定が `changed` の行だけ）。対比が複数の結果は
      `"result_id#contrast_id"` か `{"result_id", "contrast_id"}` で 1 つ選ぶ（同じ規則・同じ `rule_hash`。`#` の後ろと `contrast_id`
      が食い違えば `DATASET_BAD_REQUEST`、ID だけなら `needs_input`〔`field="statistics.result_id"`〕）。任意で `merge_split`
      （既定 true）と `alignment_qc`（`dataset_alignment_qc` の JSON。省けばこのハンドルの最後の結果〔データ・試料の表・除外が
      変わっていなければ〕、無ければその場で探す）。
    - `{"analysis_spec", "analysis_id"}`（analysis-spec.v1 だけ。v2 の結果は `dataset_compare` の `result_id` で渡す）。割れの
      まとめは spec の `features.merge_split` が決め、ハンドルの最後の結果は使わない。
    割れの組（`dataset_alignment_qc` の `merge_groups`）は 1 候補に数え、統計はまとめた行列で検定し直した値。効かない設定は誤りにせず `notes` に書く
    （analysis_spec で選んだ解析が `correction=none` なら、q が無いので候補が出ないことも）。任意の `labels`（外部の印の TSV。
    列と件数を足すだけで、並び・件数・除外・`rule_hash` は変えない）の形、行の欄（`ppm_calibrated` は較正の中心を引いた誤差）、
    `theoretical_mz_source` の意味は `docs_read(topic="reanalysis", section="質量精度")`。spec の `ppm`・`ppm_offset` は使わない
    （`notes`）。

    行は TSV で返し、50 を超えれば q の昇順の先頭 50 行だけを載せる（`truncated: true`・`n_rows` が全件。断らない）。呼ぶたびに
    `reports/stats/` へ記録（step `novel_candidates`。正規化した規則と `rule_hash`）を 1 件書き、その隣に全行の表 `rows`（同定の
    水準 `id_evidence` つき）と結果の全量の JSON `result` を書く（`read_report(analysis_id=record.record_id, table="rows")`）。
    dataset_handle: ハンドルのデータセット。省略時は対話のセッション。
    """
    from metabolomix.analysis import analysis_spec, mass_accuracy, mass_calibration
    from metabolomix.analysis.feature_search import select_results
    from metabolomix.analysis.result_state import dataset_fingerprint

    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    ds, error = _dataset_or_error(holder, True)
    if error:
        return error
    notes: list[str] = []
    try:
        spec = _drop_ineffective_novel_settings(spec, notes)
        spec = _drop_retired_novel_settings(spec, notes)
        normalized = mass_accuracy.normalize_novel_spec(spec, calibration=mass_calibration.calibration_of(ds))
        source = normalized["statistics"]
        if "result_id" in source:
            # データの指紋は 1 回だけ計算し、結果の照合と割れの照合で使い回す
            dataset_hash = dataset_fingerprint(ds)
            chosen = select_results(ds, [source["result_id"]], dataset_hash=dataset_hash,
                                    single=True)
            if not chosen["results"]:
                return missing_state(
                    "dataset_compare_result", ["dataset_compare"],
                    f"result_id={source['result_id']} の今も有効な 2 群比較がありません"
                    f"（無い: {chosen['missing']} / 古い: {chosen['stale']}）。")
            result = chosen["results"][0]
            group_ref, group_test = result.get("a"), result.get("b")
            stats_rows, merge = _novel_result_stats(ds, result, source,
                                                    dataset_hash=dataset_hash)
        else:
            run_notes: list[str] = []
            run = analysis_spec.run_spec(source["analysis_spec"], ds, notes=run_notes)
            notes += [f"statistics.analysis_spec: {n}" for n in run_notes]
            analysis = next(a for a in run["analyses"] if a["analysis_id"] == source["analysis_id"])
            chosen_spec = next(a for a in source["analysis_spec"]["analyses"]
                               if a["analysis_id"] == source["analysis_id"])
            if chosen_spec["correction"] == "none":
                # 候補は q < q_max の行だけ。補正しない解析は q を持たないので、空の一覧は「該当なし」ではない
                notes.append(f"statistics.analysis_id={source['analysis_id']} は correction=none なので q を計算せず"
                             "（行の q は null）、q_max を満たす行が無い（候補の一覧はこの理由で空）。q で絞るなら "
                             "correction=bh の解析を選ぶ。")
            group_ref, group_test = run["group_ref"], run["group_test"]
            stats_rows = {row["feature_id"]: row for row in analysis["rows"]
                          if row["status"] == "tested"}
            merge = {key: run["merge_split"][key] for key in ("enabled", "source", "groups")}
        # まとめないとき（merge_split=false）は行も戻り値も v7 と同じ形
        rows = mass_accuracy.novel_candidates(
            ds, normalized, stats_rows, group_ref=group_ref, group_test=group_test,
            merged_from={g[0]: g for g in merge["groups"]} if merge["enabled"] else None)
        labels_info = None
        if "labels" in normalized:
            spec_labels = normalized["labels"]
            read = mass_accuracy.read_labels(spec_labels)
            counts = mass_accuracy.attach_labels(rows, read["by_feature"], name=spec_labels["name"],
                                                 order=spec_labels["order"])
            known = set(ds.feature_ids)
            labels_info = {"name": spec_labels["name"], "sha256": read["sha256"],
                           "order": spec_labels["order"], "n_rows": read["n_rows"],
                           "n_unmatched": sum(1 for f in read["by_feature"] if f not in known),
                           "counts": counts}
        # まとめた組の hash は、まとめるとき（組が 0 でも）だけ規則に入れる
        groups_hash = (analysis_spec.merge_groups_hash(merge["groups"]) if merge["enabled"]
                       else None)
        merge_info = ({"enabled": True, "source": merge["source"],
                       "n_groups": len(merge["groups"]),
                       "groups_hash": groups_hash} if merge["enabled"] else None)
        result_payload = {"schema": mass_accuracy.NOVEL_SCHEMA,
                          "rule": normalized,
                          "rule_hash": mass_accuracy.rule_hash(normalized, groups_hash),
                          "group_ref": group_ref, "group_test": group_test,
                          "theoretical_mz_source": _theoretical_mz_source(ds),
                          **({"merge_split": merge_info} if merge_info else {}),
                          **({"labels": labels_info} if labels_info else {}),
                          "rows": rows}
        if notes:
            result_payload["notes"] = list(notes)
    except DomainError as exc:
        from metabolomix.tools._contrast_choice import contrast_envelope

        # 対比が複数の結果を ID だけで渡したときは誤りでなく問い（spec の statistics.result_id で選ぶ）
        return contrast_envelope(exc, "dataset_novel_candidates", spec_field="statistics.result_id")
    columns = ("feature_id", "name", "inchikey", "adduct", "mz", "rt", "ppm", "ppm_calibrated", "group_ref",
               "group_test", "log2fc_test_over_ref", "p", "q", "direction")
    if merge_info:
        columns += ("merged_from",)
    if labels_info:
        columns += (f"labels.{labels_info['name']}",)
    # 行は q の昇順。超える分は切って、全件の数と打ち切りの印を返す（断らない。全行は記録の表）
    shown = rows[:MAX_INLINE_ROWS]
    inline = {"truncated": len(shown) < len(rows),
              "rows": rows_table([{**r, "mz": round(r["mz"], 4), "ppm": round(r["ppm"], 2),
                                   "ppm_calibrated": round(r["ppm_calibrated"], 2),
                                   "rt": None if r["rt"] is None else round(r["rt"], 3)}
                                  for r in shown], columns)}
    if inline["truncated"]:
        notes.append(f"行が {MAX_INLINE_ROWS} を超える（{len(rows)} 件）ので、q の昇順の先頭 {MAX_INLINE_ROWS} 行だけを"
                     "載せた。全行は記録の表（read_report(analysis_id=record.record_id, table=\"rows\")）にある。")
    record = _write_tool_record(holder, ds, "novel_candidates",
                                {"spec": spec, "rule": result_payload["rule"],
                                 "rule_hash": result_payload["rule_hash"]},
                                {"n_rows": len(rows), "group_ref": group_ref, "group_test": group_test},
                                _novel_tables(ds, rows, columns, result_payload))
    return json_payload({
        "status": "success",
        "rule_hash": result_payload["rule_hash"],
        "group_ref": group_ref, "group_test": group_test,
        "theoretical_mz_source": result_payload["theoretical_mz_source"],
        **({"merge_split": merge_info} if merge_info else {}),
        **({"labels": labels_info} if labels_info else {}),
        "n_rows": len(rows),
        **inline,
        **({"notes": notes} if notes else {}),
        "record": record,
    })


def _novel_tables(ds, rows: list[dict], columns, payload: dict) -> list:
    """新しい知見の候補の記録の表: 全行（同定の水準つき）と結果の全量の JSON。"""
    from metabolomix.analysis import identity_evidence
    from metabolomix.analysis.stats_records import tsv_table

    full = [{**r, "id_evidence": identity_evidence.id_evidence(ds, r["feature_id"])} for r in rows]
    table_columns = (columns[0], columns[1], "id_evidence", *columns[2:])
    return [tsv_table("rows", table_columns, full, meta={"rule_hash": payload["rule_hash"]}),
            json_table("result", result_bytes(payload))]


def _drop_retired_novel_settings(spec, notes: list[str]):
    """novel-candidates の spec から、廃止した質量の窓の設定（`ppm`・`ppm_offset`）を除いた写し（理由は `notes`）。

    質量の窓は読み込んだデータの較正で決まる（r2 の 4）。誤りにはしない。
    """
    if not isinstance(spec, dict):
        return spec
    dropped = [key for key in ("ppm", "ppm_offset") if key in spec]
    if not dropped:
        return spec
    notes.append(", ".join(dropped) + " は使っていない（質量の窓の中心と幅は、読み込んだデータの質量のずれの較正で決まる。"
                 "規則の mass_calibration。r2 の 4）。")
    return {k: v for k, v in spec.items() if k not in dropped}


#: `statistics.result_id` の経路だけの設定と、analysis_spec の隣では効かない理由（notes に書く）
_RESULT_ID_ONLY = {
    "contrast_id": "比較は spec の comparison の 1 つ",
    "merge_split": "割れたスポットをまとめるかは spec の features.merge_split が決める",
    "alignment_qc": "割れの組は spec の features.alignment_qc か、無ければその場で探したもの。spec だけで再現する",
}


def _drop_ineffective_novel_settings(spec, notes: list[str]):
    """novel-candidates の spec から、書いても効かない設定を除いた写し（理由は `notes`）。

    `statistics.merge_split=false` の `statistics.alignment_qc` と、`statistics.analysis_spec` の隣の
    `statistics.contrast_id`・`statistics.merge_split`・`statistics.alignment_qc`（`result_id` の経路の設定。
    analysis_spec では比較は spec の comparison の 1 つ、割れのまとめは spec の `features.merge_split` /
    `features.alignment_qc` が決める）は使われないので外す（誤りにしない）。
    `statistics.analysis_spec`（analysis-spec.v1）の効かない設定は `analysis_spec.normalize_spec` が外し、
    その注記をここで集める。形の誤りは触らない（`normalize_novel_spec` が断る）。
    """
    from metabolomix.analysis import analysis_spec

    stats_spec = spec.get("statistics") if isinstance(spec, dict) else None
    if not isinstance(stats_spec, dict):
        return spec
    if "analysis_spec" in stats_spec:
        try:
            analysis_spec.normalize_spec(stats_spec["analysis_spec"], notes=notes)
        except DomainError:
            pass  # 形の誤りは normalize_novel_spec が同じ理由で断る
        notes[:] = [f"statistics.analysis_spec: {n}" for n in notes]
        if "result_id" in stats_spec:
            return spec           # 統計の出所が 2 つ: 形の誤り（normalize_novel_spec が断る）
        # result_id の経路の設定は analysis_spec では効かない（spec だけで再現する）
        dropped = [key for key in _RESULT_ID_ONLY if key in stats_spec]
        for key in dropped:
            notes.append(f"statistics.{key} は statistics.analysis_spec では効かず（{_RESULT_ID_ONLY[key]}）、"
                         "使っていない")
        if dropped:
            return {**spec, "statistics": {k: v for k, v in stats_spec.items() if k not in dropped}}
        return spec
    if stats_spec.get("merge_split") is False and "alignment_qc" in stats_spec:
        notes.append("statistics.alignment_qc は statistics.merge_split=false なので効かず、使っていない")
        return {**spec, "statistics": {k: v for k, v in stats_spec.items() if k != "alignment_qc"}}
    return spec


# ---------- アライメントの品質 ----------

#: 戻り値に並べる group_aligned の組（チームの監査に回す組）の列。並べるのは先頭 `MAX_INLINE_ROWS` 組まで。
_GROUP_ALIGNED_COLUMNS = ("pair_id", "feature_a", "feature_b", "mz", "rt_a", "rt_b", "delta_rt",
                          "adduct", "name_a", "name_b")


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=False, destructiveHint=False,
                                      idempotentHint=True),
          structured_output=False)
def dataset_alignment_qc(output_path: str | None = None, ppm: float = 15.0,
                         max_rt_gap: float = 1.0, max_interleaved_rt_gap: float = 0.15,
                         min_block_size: int = 2, dataset_handle: str | None = None) -> str:
    """1 つの物質が 2 つ以上のアライメントスポットに割れた組を探す（alignment-qc.v1）。

    候補は同じ付加体・|Δm/z| ≤ ppm・0.05 < ΔRT ≤ max_rt_gap 分の 2 スポットで、試料ごとの受け持ちが補い合う組を割れとする。
    型は `injection_block`（両方が min_block_size（既定 2）試料以上を受け持つときだけ）・`group_aligned`（まとめない）・
    `interleaved`。`mergeable` は注釈が両立する `injection_block` と、ΔRT ≤ max_interleaved_rt_gap（既定 0.15 分）の
    `interleaved`。そのうち互いに |ΔRT| が最も近い 2 スポット（`merge_groups`）だけを、統計の側が試料ごとに大きい方の値で
    1 つにまとめる。受け持ち・型・注入順の出所・欄の意味は `docs_read(topic="reanalysis", section="割れたアライメントスポット")`。
    型は群と注入順だけから決まり、測定のセッション（日・バッチ）は見ない。セッションに沿う割れでも、少数の試料が逆のスポットに
    入れば `interleaved` になる（研究横断の例: `both_detected_fraction` が 0、ΔRT 0.07 分の組）。名前の両立しない組
    （`names_compatible` が false）と、最も近い相手でない組はまとめられず、2 つのスポットのまま比べられる。群の差を言う特徴が
    組に入るときは、試料ごとの受け持ちを群・注入順・セッションと照らす。

    output_path: 全体（組・連結成分・試料ごとの受け持ち）を JSON でここへ書く（長いリストは要素ごとに改行する）。戻り値は要約と
        `group_aligned` の組（先頭 50 組。`n_group_aligned` が全件、超えれば `group_aligned_truncated: true`）だけ。
    dataset_handle: ハンドルのデータセット。省略時は対話のセッション。

    結果はこのハンドルに最後の 1 つとして持ち（`kept_on_handle`）、`dataset_feature_search` の `alignment_qc_path`・
    `dataset_novel_candidates` の `statistics.alignment_qc` を省いたときに使われる（データ・試料の表・除外が変われば使われない）。
    `dataset_analysis_run`（spec の `features.alignment_qc` に JSON のパスを書く）と `dataset_claim_evidence`（いつも既定の閾値で
    探す）は使わない。
    """
    from metabolomix.analysis import alignment_qc

    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    ds, error = _dataset_or_error(holder, True)
    if error:
        return error
    try:
        qc = _finite(round_floats(alignment_qc.find_split_pairs(
            ds, ppm=ppm, max_rt_gap=max_rt_gap, max_interleaved_rt_gap=max_interleaved_rt_gap,
            min_block_size=min_block_size),
            digits=6))
        data = result_bytes(qc)
        written = None
        if output_path:
            atomic_write_bytes(Path(output_path), data)
            written = str(Path(output_path).resolve())
    except DomainError as exc:
        return mztab_error(exc.code, exc.message, exc.details or None)
    # 最後の結果をハンドルに持つ（sha256 は output_path のファイルと同じバイト列のもの）
    alignment_qc.remember(ds, qc, sha256=hashlib.sha256(data).hexdigest())
    flagged = [p for p in qc["pairs"] if p["type"] == "group_aligned"]
    payload = {"status": "success", "schema": qc["schema"],
               "injection_order_source": qc["injection_order_source"],
               "signal": qc["params"]["signal"],
               "summary": round_floats(qc["summary"], digits=4),
               "kept_on_handle": True}
    if written:
        payload["output_path"] = written
    if flagged:
        shown = flagged[:MAX_INLINE_ROWS]
        payload["n_group_aligned"] = len(flagged)
        payload["group_aligned_truncated"] = len(shown) < len(flagged)
        payload["group_aligned"] = rows_table(
            [{"pair_id": p["pair_id"], "feature_a": p["features"][0],
              "feature_b": p["features"][1], "mz": round(p["mz"][0], 4),
              "rt_a": round(p["rt"][0], 3), "rt_b": round(p["rt"][1], 3),
              "delta_rt": round(p["delta_rt"], 3), "adduct": p["adduct"],
              "name_a": p["names"][0], "name_b": p["names"][1]} for p in shown],
            _GROUP_ALIGNED_COLUMNS)
        if payload["group_aligned_truncated"]:
            payload["notes"] = [
                f"group_aligned の組が {len(flagged)} あり、先頭 {len(shown)} 組だけを載せた。全組は "
                "output_path の JSON の pairs（type が group_aligned）にある"
                + ("。" if written else "（output_path を指定して呼び直すと書く）。")]
    return json_payload(payload)
