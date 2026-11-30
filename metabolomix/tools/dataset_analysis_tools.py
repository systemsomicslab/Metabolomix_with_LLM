"""DatasetState に対する解析 MCP ツール。

load_dataset → dataset_preprocess → dataset_compare
→ dataset_export_differential の順に実行する（PCA の `dataset_pca` は `stats_tools`）。解析フォルダも mzTab-M も
`load_dataset` が同じ DatasetState にするので、同じ入力からは同じ数字が出る。dataset_feature_search は読み取り専用で、特徴の検索・目的の物質の
判定に差次的結果の統計を添えて返す（判定の純ロジックは analysis/feature_search.py）。

戻り値には要約だけを載せ、全量（差次的の results/volcano）は
session.dataset に保持する（CLAUDE.md の戻り値肥大禁止）。
"""
from __future__ import annotations

import math
from pathlib import Path

from mcp.types import ToolAnnotations

from metabolomix.analysis import export_contract, stats_results
from metabolomix.core.atomic_io import DomainError
from metabolomix.core.mcp_core import mcp
from metabolomix.core.mcp_errors import missing_state, mztab_error
from metabolomix.core.serialization import json_payload, round_floats
from metabolomix.tools._contrast_choice import contrast_envelope
from metabolomix.tools._holder import resolve_holder
# 極性の決め方は mztab/polarity.py が唯一の実装（ハンドルの読み込みと共有）。
from metabolomix.mztab.polarity import dataset_polarity as _dataset_polarity

__all__ = [
    "dataset_export_differential",
    "dataset_export_evidence_bundle",
    "dataset_set_sample_metadata",
    "dataset_feature_search",
]

# 欠けている状態 → それを作れるツール。missing_state の required_tools になる。
# **自分自身は入れない**（クライアントが同じ呼び出しを繰り返すループになる）。
_RECOVERY_TOOLS = {
    "dataset": ["load_dataset"],
    "dataset_compare_result": ["dataset_compare"],
}


@mcp.tool(annotations=ToolAnnotations(
    readOnlyHint=False, destructiveHint=False, idempotentHint=True),
    structured_output=False)
def dataset_export_differential(output_path: str,
                                result_id: str | None = None,
                                apply_curation: bool = True,
                                dataset_handle: str | None = None,
                                contrast_id: str | None = None,
                                exclude_feature_ids: list[str | int] | None = None) -> str:
    """指定した差次的結果（`dataset_compare` の後）を InChIKey 付きの 1 ファイルへ書き出す。

    出力は差次的エクスポートの契約（v2。v1 の 15 列の後に id_evidence・quantity_judgeable・detected_a・detected_b・n_a・n_b、
    contract_version などのメタ行）で、下流のパスウェイ解析にそのまま渡せる。id_evidence は同定の証拠の水準（msms_matched /
    msms_low_score / ms1_only / curated）。量を判定できない行（どちらかの群で実検出の割合が足りない）は log2fc・p_value・q_value・
    mean_a・mean_b が空で significant は false（効果は detected_a / n_a 対 detected_b / n_b）。検出の情報が無いデータ（.arf を
    伴わない mzTab-M など）は quantity_judgeable・detected_a・detected_b が空で、メタ行 `detection_available = false` で宣言する
    （n_a・n_b は書く。読む側は未判定として扱う）。
    有意な行だけでなく InChIKey が付いた全行を出す。`q_value` はいつも Benjamini–Hochberg の q（比較が `bonferroni` /
    `holm` / `none` なら同じ母集団の p から計算し直し、`significant` もその q で読む。戻り値の `q_value_source` と `notes`）。
    `ontology` と `msi_level` は空欄（メタ行が宣言する）。メタ行に `result_id` と `preprocess_id`（その結果が読んだ行列の
    `matrix_id`）も入る。探索専用のデータセットも書き出し、メタ行 `# exploratory = true` と `exploratory_reason` を足す
    （戻り値にも `exploratory`）。列とメタ行の意味は `docs_read(topic="dataset")` の 11.4。

    result_id: 書き出す結果（省略時は直近の差次的結果）。除外・試料の表の変更で古くなった結果は書き出さない
        （`STALE_ANALYSIS_RESULT`）。
    contrast_id: 結果が対比を複数持つときに書き出す対比の ID（`T_vs_C` など。`result_id#contrast_id` の形でも渡せる）。
        対比が 1 つなら省略できる。複数で省けば `needs_input`（`argument="contrast_id"`、選択肢は対比の一覧）、未知の ID は
        `CONTRAST_REQUIRED`（details に候補）。2×2 の交互作用の対比（差の差）も書ける（メタ行 `contrast_kind = interaction`）。
    apply_curation（既定 true）: `curation_submit` のフラグを当てる。wrong のスポットは同定なしとして出力から外し、assign は
        同定を置き換え（name_source / inchikey_source = curation）、redundant は外す。フラグがあればメタ行 `# curation = ...` で
        適用状況を宣言し、戻り値の `curation` は `{state, wrong_excluded, suspect, orphaned}`（assign か redundant があれば
        `assigned`・`redundant_excluded` も）。フラグが無ければ出力は変わらない。フラグ記録に読めない行があれば書き出さずに
        `CURATION_FLAGS_INVALID`。
    exclude_feature_ids: 検定の後で書き出しから落とす特徴 ID（外来の分子など）。q は計算し直さず、落とした件数をメタ行
        `n_excluded_after_test` に書く。結果に無い ID は戻り値の `exclude_feature_ids_not_found`（誤りにはしない）。解析から外すなら
        `dataset_exclude`（結果は古くなり、検定からやり直す）。
    dataset_handle: `load_dataset` が返したハンドル。省略時は対話のセッションのデータセット。ハンドルの状態だけを読み書きする。
    """
    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    ds = holder.dataset
    if ds is None:
        return _missing("dataset", "DatasetState がありません。先に load_dataset を実行してください。")
    if exclude_feature_ids is not None and (
            isinstance(exclude_feature_ids, (str, bytes)) or not isinstance(exclude_feature_ids, list)):
        return mztab_error("DATASET_BAD_REQUEST", "exclude_feature_ids は特徴 ID のリストで渡してください。",
                           {"field": "exclude_feature_ids"})

    last = ds.last_differential
    if result_id is not None:
        try:
            result_id, contrast_id = stats_results.split_result_ref(result_id, contrast_id)
        except DomainError as exc:
            return mztab_error(exc.code, exc.message, exc.details or None)
        last = (ds.results or {}).get(result_id)
    if not last or last.get("kind") != "compare":
        return _missing(
            "dataset_compare_result",
            "先に dataset_preprocess → dataset_compare を実行してください。"
            if result_id is None else
            f"result_id={result_id} の 2 群比較の結果がありません。")

    from metabolomix.analysis.dataset_export import export_dataset_result
    from metabolomix.curation import apply as curation_apply
    from metabolomix.curation.flags import FlagFileError, orphaned_warning

    curation = None
    flag_set = None
    lookup = curation_apply.arf2_lookup_kwargs(ds)
    arf2 = next(filter(None, (curation_apply.arf2_for_mztab(p, **lookup) for p in ds.source_files)), None)
    if arf2 is not None:
        try:
            flag_set = curation_apply.flags_for_arf2(arf2)
        except FlagFileError as exc:
            return mztab_error("CURATION_FLAGS_INVALID", str(exc), exc.details())
        if flag_set["n"]:
            # SMF_ID と MasterAlignmentID が同じ空間だと言えるのは、隣接 .arf との
            # 対応が検証済み（feature_axis = "arf_spot_index == mztab_smf_id"）のときだけ。
            mapped = (getattr(ds, "feature_qc", None) or {}).get("source") == "arf"
            state = ("not_applied" if not apply_curation
                     else "applied" if mapped else "unmapped")
            curation = {"state": state, "flag_set": flag_set}

    try:
        info = export_dataset_result(ds, last, Path(output_path), curation=curation,
                                     contrast_id=contrast_id,
                                     exclude_feature_ids=exclude_feature_ids)
    except DomainError as exc:
        if exc.code in ("STALE_ANALYSIS_RESULT", "ANALYSIS_RESULT_NOT_FOUND"):
            # 再計算すれば直る。どのツールを呼べばよいかを機械可読に返す。
            return _missing("dataset_compare_result", exc.message)
        return contrast_envelope(exc, "dataset_export_differential")

    curation_stats = info.pop("curation_stats", None)
    info["curation"] = curation_apply.payload_summary(info["curation"], flag_set, curation_stats)
    orphaned = (flag_set or {}).get("orphaned", 0)
    return json_payload({
        "status": "success",
        **info,
        **({"warnings": [orphaned_warning(orphaned)]} if orphaned else {}),
        "log2fc_sign": "log2fc は正なら group_b が高い（上昇）。",
        "note": ("n_unannotated は InChIKey が付かず書き出さなかった行数です。"
                 "「変化が無かった」ではなく「調べていない」行です。"
                 + ("n_excluded_after_test は検定の後で落とした行数で、q は計算し直していません"
                    "（n_features_total はこの行も数えます: n_with_inchikey + n_unannotated + "
                    "n_excluded_after_test）。"
                    if exclude_feature_ids is not None else "")),
    })


@mcp.tool(annotations=ToolAnnotations(
    readOnlyHint=False, destructiveHint=False, idempotentHint=True),
    structured_output=False)
def dataset_set_sample_metadata(manifest_path: str | None = None, dataset_handle: str | None = None,
                                updates: dict[str, dict] | None = None) -> str:
    """実験情報シート（sample-manifest.v1 / v2）を読み込み、全件を検証してから DatasetState へ一括適用する。

    manifest_path か updates の片方を指定する。ファイルのないセッションでは
    updates={"既存の試料ID": {"subject_id": "個体ID", "covariates": {"AGE": 42}}} で指定した欄だけを更新できる。
    上流の Console をやり直さずに、群・バッチ・注入順・qc_pool などの誤記入を訂正できる。シートに不備があればデータセットを一切
    変えずにエラーを返す（一部だけ適用される状態は作らない）。v2 のシートは既知の列（と任意の `subject_id`）の後ろに因子の列
    （`Genotype`・`Treatment` など）を足せる（列名が空か、既知の列・足した列どうしと重なれば `SAMPLE_MANIFEST_INVALID`）。値は
    そのまま試料の表に載り、analysis-spec v2 の `design.factors`・`covariates` が列名で引く。任意の列 `subject_id`（反復測定の
    被験者）は `sample_meta` に持ち、`dataset_preprocess`（`collapse_replicates=True` が既定）が同じ個体の反復注入を 1 個体に
    まとめる鍵、`dataset_compare(block="subject_id")` が同じ個体を対応づける鍵になる。列が無ければ反復をまとめず、注入が単位。

    試料の表が変われば（`group` だけ・`subject_id` だけの変更でも）、登録した行列（`matrix_id`）・`dataset_compare` の結果・
    `dataset_pca` の結果はすべて古くなる（何が変わったかは `changed_fields`。古い `matrix_id` は `missing_state`）。
    `dataset_preprocess` を前と同じ引数で呼び直し、返った新しい `matrix_id` を `dataset_compare` / `dataset_pca` に渡す
    （`matrix_id` を省くと既定の前処理で行列を作り直すので、前に選んだ前処理とは別の行列になりうる）。

    陽陰を統合したデータセット（`dataset_merge_polarities`）では、シートは陽イオンの raw を挙げ、`batch`・`injection_order` は
    陽イオンの測定だけを決める（群・役割・include・subject_id・因子の列は両極性に効く）。陰イオンの測定を変えるなら、陰イオンの
    ハンドルに陰イオンの raw を挙げたシートを当ててから統合し直す。統合し直すと統合したハンドルへ当てたシートと除外
    （`dataset_exclude`）は引き継がれないので、陽イオンのシートは統合し直してできたハンドルか統合し直す前の陽イオンのハンドルに、
    除外は統合し直してできたハンドルに当て直す。統合したデータセットに当てたときは戻り値の `notes` にこの旨を書く。

    dataset_handle: `load_dataset` が返したハンドル。省略時は対話のセッションのデータセット。ハンドルの状態だけを読み書きする。
    """
    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    ds = holder.dataset
    if ds is None:
        return _missing("dataset", "DatasetState がありません。先に load_dataset を実行してください。")

    from metabolomix.analysis.sample_manifest import apply_sample_manifest, apply_sample_updates

    if (manifest_path is None) == (updates is None):
        return mztab_error("SAMPLE_MANIFEST_INVALID", "manifest_path と updates の一方だけを指定してください。")
    try:
        summary = apply_sample_updates(ds, updates) if updates is not None else apply_sample_manifest(ds, manifest_path)
    except DomainError as exc:
        return mztab_error(exc.code, exc.message, exc.details or None)
    except OSError as exc:
        return mztab_error(
            "SAMPLE_MANIFEST_NOT_FOUND", str(exc), {"manifest_path": manifest_path})

    from metabolomix.analysis.stats.data import merged_feature_polarity
    notes = []
    if merged_feature_polarity(ds):
        from metabolomix.analysis.stats.preprocess import run_remedy
        notes.append("陽陰を統合したデータセット: シートは陽イオンの raw を挙げるので、batch・injection_order は"
                     "陽イオンの測定だけを決めた（群・役割・include・subject_id・因子の列は試料ごとなので両極性の特徴に"
                     "効く）。陰イオンの測定は統合が残した値（quant_state.polarity_runs.negative）のまま。"
                     + run_remedy("negative")
                     + "いまこのハンドルへ当てたシートは、陽イオンのハンドルにも当ててから統合し直すか、統合し直してできた"
                     "ハンドルに当て直す（このハンドルの除外も当て直す）。")
    return json_payload({
        "status": "success",
        **summary,
        **({"notes": notes} if notes else {}),
        "next": (("試料の表が変わったので（group だけの変更でも）、登録した行列（matrix_id）・dataset_compare と"
                  "dataset_pca の結果は古くなりました。dataset_preprocess を前と同じ引数で（既定でよいなら"
                  "既定のまま）呼び直し、返った新しい matrix_id を dataset_compare / dataset_pca に渡して"
                  "やり直してください（matrix_id を省くと既定の前処理で作り直すので、前に選んだ前処理とは"
                  "別の行列になりえます）。")
                 if summary.get("changed_fields") else
                 "試料の表は変わっていません（登録した行列・結果はそのまま使えます）。"),
    })


# ---------- 内部ヘルパ ----------

def _missing(state: str, message: str) -> str:
    return missing_state(state, _RECOVERY_TOOLS[state], message)


# ---------- dataset_feature_search（spec 2026-10-19） ----------

_POLARITIES = ("positive", "negative")

# 丸めの桁（spec §4.2）。m/z 4 桁・ppm 2 桁・RT 3 桁・log2FC 4 桁。p・q・平均・presence_p は有効 4 桁。
_CANDIDATE_DIGITS = {"theoretical_mz": 4, "mz": 4, "ppm": 2, "ppm_calibrated": 2, "rt": 3, "delta_rt": 3}
_WINDOW_DIGITS = {"mz": 4, "rt": 3}
_STATS_DIGITS = {"log2fc": 4}
_STATS_SIGNIFICANT = ("p", "q", "mean_a", "mean_b", "presence_p")


def _round(value, digits: int):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return value
    value = float(value)
    if not math.isfinite(value):
        return value
    rounded = round(value, digits)
    return 0.0 if rounded == 0 else rounded          # "-0.0" を出さない


def _significant(value, digits: int = 4):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return value
    value = float(value)
    if not math.isfinite(value):
        return value
    return float(f"{value:.{digits}g}")


def _cell(value):
    """TSV の 1 セル。数値は丸め済みのものを repr のまま出す（format_spots_as_table の
    固定小数 4 桁に任せると p = 1e-6 が 0 になる）。bool は JSON と同じ小文字。"""
    if value is None:
        return None
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def _table(rows: list[dict], columns, *, digits: dict | None = None,
           significant: tuple = ()) -> str:
    """行を TSV（列名 1 回）にする。行が無ければ空文字。"""
    from metabolomix.arf2.reader import format_spots_as_table

    digits = digits or {}
    cells = []
    for row in rows:
        out = {}
        for column in columns:
            value = row.get(column)
            if column in digits:
                value = _round(value, digits[column])
            elif column in significant:
                value = _significant(value)
            out[column] = _cell(value)
        cells.append(out)
    return format_spots_as_table(cells, columns=list(columns)) if cells else ""


def _curation_note(ds) -> str | None:
    """キュレーションのフラグがあれば「反映していない」注記。読めなくても検索は止めない。

    フラグの見つけ方は dataset_export_differential と同じ（兄弟の `.arf2`）。
    """
    from metabolomix.curation import apply as curation_apply
    from metabolomix.curation.flags import FlagFileError

    lookup = curation_apply.arf2_lookup_kwargs(ds)
    arf2 = next(filter(None, (curation_apply.arf2_for_mztab(p, **lookup)
                              for p in (getattr(ds, "source_files", None) or {}))), None)
    if arf2 is None:
        return None
    try:
        n_flags = curation_apply.flags_for_arf2(arf2)["n"]
    except (FlagFileError, OSError) as exc:
        return (f"キュレーションのフラグ記録を読めなかった（{exc}）。この検索はキュレーションを"
                "反映していない（SME / SML の生の同定だけを見ている）。")
    if not n_flags:
        return None
    return (f"キュレーションのフラグが {n_flags} 件あるが、この検索は反映していない"
            "（SME / SML の生の同定だけを見ている）。dataset_export_differential の同定とは"
            "食い違いうる。")


def _target_summary(match: dict, groups: dict) -> dict:
    """目標 1 件の判定（候補の行は TSV の側に 1 回だけ載せるので外す）。`groups` は `signal_groups.groups_of`。

    選んだ特徴が同じ信号の組に入れば、組（`signal_group`）と組の支配的なスポット（`group_dominant`）を添える。"""
    keys = ("target_id", "status", "reason", "selected_feature_id", "selected_adduct",
            "selected_evidence", "adduct_tier_used", "counts", "truncated")
    out = {key: match[key] for key in keys}
    if "merged_from" in match:
        out["merged_from"] = match["merged_from"]           # merge_split=true のときだけ
    group_id = groups["of"].get(str(match["selected_feature_id"]))
    if group_id is not None:
        group = next(g for g in groups["groups"] if g["signal_group"] == group_id)
        out["signal_group"] = group_id
        out["group_dominant"] = group["members"][0]
    out["theoretical_mz"] = {adduct: _round(mz, 4)
                             for adduct, mz in match["theoretical_mz"].items()}
    return out


def _group_sums(ds, results: list[dict], groups: dict, feature_ids: list[str], notes: list[str]) -> list[dict] | None:
    """行に触れる同じ信号の組の和を、比較の結果ごとに検定し直した行（`signal_groups.sum_rows`）。

    和の行列は全組を足したもの（BH の母集団は足した後の全特徴）。組に触れない・結果が無いなら None。
    やり直せない結果は飛ばして `notes` に書く。"""
    from metabolomix.analysis import feature_search, signal_groups

    touched = signal_groups.touching(groups, feature_ids)
    if not results or not touched:
        return None
    comparisons = []
    for result in results:
        rid = feature_search._result_id(result)
        try:
            redone = feature_search.retest_merged(ds, result, sum_groups=groups["groups"])
        except DomainError as exc:
            notes.append(f"{rid} の同じ信号の組の和を検定し直せなかった: {exc.message}")
            continue
        comparisons.append((rid, redone["results"], result["results"]))
    return signal_groups.sum_rows(touched, comparisons, key="result_id") if comparisons else None


def _rule_targets(normalized: list[dict]) -> list[dict]:
    """戻り値に写す正規化後の目標（理論 m/z だけ 4 桁に丸める。hash は丸める前から作る）。"""
    shown = []
    for target in normalized:
        item = dict(target)
        item["theoretical_mz"] = {adduct: _round(mz, 4)
                                  for adduct, mz in target["theoretical_mz"].items()}
        shown.append(item)
    return shown


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True), structured_output=False)
def dataset_feature_search(
    feature_ids: list[str | int] | None = None,
    min_mz: float | None = None,
    max_mz: float | None = None,
    min_rt: float | None = None,
    max_rt: float | None = None,
    targets: list[dict] | None = None,
    result_ids: list[str] | None = None,
    max_results: int = 20,
    with_group_labels: bool = False,
    merge_split: bool = True,
    alignment_qc_path: str | None = None,
    sort: str = "mz",
    dataset_handle: str | None = None,
    contrast_id: str | None = None,
    include_statistics: bool = True,
    rt_offset_min: float | None = None,
) -> str:
    """DatasetState の特徴を探し、目的の物質に当たる特徴を規則で判定する（読み取り専用）。

    `targets` の有無で窓検索と目標照合が切り替わる（同時指定は `DATASET_BAD_REQUEST`）。戻り値の欄・判定・`rt_offset`・
    `merge_split` の意味は `docs_read(topic="mztab")` の 13.8。

    **窓検索**（`targets` なし）: `feature_ids`（SMF_ID の完全一致。`[]` は 0 件）・`min_mz`/`max_mz`・`min_rt`/`max_rt`（分）の
    AND（境界を含む）。条件が無ければ `FEATURE_SEARCH_EMPTY_QUERY`（`sort="intensity"` なら条件なしで上位 `max_results` 件）。
    `dataset_exclude` した特徴は出さない。`features` は TSV（`feature_id mz rt evidence name inchikey adduct n_sme ontology
    n_detected normalized msi_level`）。注釈の無い特徴にも統計を付ける。

    **目標照合**（`targets`、1 回 50 件まで）: 各要素は `target_id`・`inchikey`（必須。先頭 14 文字で照合）と、`formula` か
    （`expected_mz` と `adduct`）。InChIKey が一意に決まらない脂質の種は `inchikey` の代わりに `lipid_species`（`PC 34:4`・
    `PC 18:3_16:1`。opt-in。分子種は確かめない。同位体の標識のある内部標準の名前は `FEATURE_TARGET_INVALID`——窓検索で探す）。
    任意で `name`・`rt_min`・`rt_tol_min`（既定 0.3）・`adduct_tiers`・`polarity`（省けば明示した付加体の符号。
    データセットと違う目標は `not_applicable`、陽陰が混ざる付加体は `FEATURE_TARGET_INVALID`）。付加体の層を上から、証拠の水準
    `sme_match` → `sml_match` → `unannotated`（`rt_min` があるときだけ qualified）の順に見て、qualified がちょうど 1 つのときだけ
    `resolved`、2 つ以上なら `needs_input`（`multiple_qualified_candidates`）、無ければ `needs_input`（`no_qualified_candidate`）。
    強度・ppm・RT の近さでは選ばない。データセットの極性はジョブの宣言 → mzTab-M の付加体の多数決の順に決める
    （`rule.polarity_source`）。戻り値は `targets`・`candidates`（TSV。目標ごとに `max_results` 件まで）・`rule`（正規化した規則と
    `rule_hash`。`rule.targets` から hash を計算し直せないので、照合は `rule_hash` の値どうしで行う）・`rt_offset`（系統的な
    RT のずれの見積もり。照合には当てない。その呼び出しの目標の一意の一致だけから見積もるので、目標の組を替えると値が変わる）。
    `rt_min` は同じ LC 条件の RT のときだけ照合の手がかりになる（別のカラム・グラジエントの RT は使わない）。付加体の層の既定は、陽イオン `[M+H]+ [M]+` ／ `[M+Na]+ [M+NH4]+ [M+H-H2O]+
    [M+H-NH3]+ [2M+H]+ [M+2H]2+ [M+CH3OH+H]+ [M+H-2H2O]+`、陰イオン `[M-H]-` ／ `[M-H2O-H]- [M+Cl]- [M+FA-H]- [M+CH3COO]-
    [2M-H]- [M+Na-2H]-`。

    質量の窓は引数で渡さず、読み込んだデータの**較正**で決める（r2 の 4）: SME の同定の質量のずれを極性・m/z の帯ごとに測った
    中心と幅（`load_dataset` の要約の 1 行・`dataset_mass_accuracy` の `calibration`）。各目標の窓は `rule.targets[].mz_window`
    （付加体 → `{center_ppm, width_ppm, basis}`）で、`rule_hash` に入る。候補の `ppm` は実測 − 理論、`ppm_calibrated` は較正の
    中心を引いた値（窓の幅と比べる値。候補はこの絶対値の順）。目標の `ppm` は使わない（`notes`）。窓検索の `min_mz` / `max_mz` は
    実測の m/z で、較正を当てない。

    同じ信号の組（r2 の 4）: `features` / `candidates` の末尾の `signal_group` は行が入る組（較正の幅と RT で重なるスポット・同じ
    組成式の異性体・割れの組をつないだもの。鎖にはしない: 組全体の m/z の幅は較正の幅、重なりでつないだ部分の RT の幅は 0.1 分
    まで）。組は見せるのと組の和だけに使い、判定と統計で 1 つに数えるのは割れの組だけ（`merge_split`）。`signal_groups` は行に触れる組の中のスポット（信号の大きい順。先頭が支配的なスポット）と、
    統計があれば組の和で比べ直した log2fc・q・判定（`sums`。支配的なスポットそのものの値と並ぶ）。`targets[*]` は選んだ特徴の
    `signal_group` と `group_dominant`。

    include_statistics: False なら比較の統計（`stats`・`stats_unmerged`・`results`・`stats_source`）を付けない（前処理などを
        決める前に群の差を見ないとき。既定 True）。
    result_ids: 統計を付ける 2 群比較。省略時は今も有効な 2 群比較の全部（古いものは使わず `notes` に挙げる）。ID は対比が 1 つなら
        `result_id`、複数なら `result_id#contrast_id`（交互作用の対比は使わない）。名指しした ID が無い・古いときは `missing_state`。
        差次的結果が 1 件も無ければ統計なしで返す。統計の付かない呼び出しでは、統計にだけ効く引数（`with_group_labels`・
        `contrast_id`・`result_ids`）を誤りにせず `notes` に書く。
    contrast_id: `dataset_compare` の結果から使う対比を 1 つに絞る（その対比が無い結果は飛ばす）。どの結果にも無い対比・名指しと
        食い違う対比は `CONTRAST_REQUIRED` / `DATASET_BAD_REQUEST`。対比を選ばないと読めない曖昧さは `needs_input`
        （`argument="contrast_id"`、選択肢は対比の一覧）。
    max_results: 窓検索の行数・目標ごとの候補数の上限（既定 20）。打ち切りは `notes` に書く。
    sort: 窓検索の並び（`mz` 既定 = m/z 昇順 / `intensity` = 検出セルの値の最大の降順）。目標照合では効かない（`notes` に書く）。
        ほかの値は `DATASET_BAD_REQUEST`。
    with_group_labels: True（opt-in）なら `stats` の末尾に `comparison`（`<group_b>_vs_<group_a>`）・`group_a`・`group_b`・
        `log2fc_test_over_ref` を足す。既定 False では列は変わらない。
    merge_split: True（既定）なら、割れたアライメントスポットの組（`dataset_alignment_qc` の `merge_groups`。相補の検出・互いに
        最も近い・注釈の両立を確かめた組だけ。較正の幅と RT で重なるだけのスポットはまとめない）を試料ごとの大きい方の値で
        1 列にまとめた行列で、差次的結果と同じ前処理・同じ検定・まとめた後の全特徴での BH をやり直した値を `stats` に出す（組が
        1 つでもあれば全行。無ければやり直さない）。目標照合でも組のスポットを 1 つの候補と数える（残す ID）。まとめる前の値は
        `stats_unmerged`、単位は `merged_from`。やり直せないときは `FEATURE_MERGE_UNAVAILABLE`。False ならまとめない。
    alignment_qc_path: `dataset_alignment_qc` が今のデータセットで書いた JSON（割れの組の出所。統計が無くても同じ信号の組に効く）。
        省略時はこのハンドルで `dataset_alignment_qc` が最後に出した結果（データ・試料の表・除外が変わっていないもの）、無ければ
        その場で既定の閾値で探す（使った方は `merge_split.source`）。`merge_split=False` では読まずに `notes` に書く。
    rt_offset_min: 目標照合の RT の窓の中心のずれ（分、任意）。中心を `rt_min + rt_offset_min` にする（幅 `rt_tol_min` と
        `candidates.delta_rt` 列は変えない）。`rt_min` のある目標にだけ効き、渡したときだけ `rule_hash` に入る。どの目標にも
        `rt_min` が無いとき・窓検索では使わずに `notes` に書く。有限の数でなければ `DATASET_BAD_REQUEST`。
    dataset_handle: `load_dataset` が返したハンドル。省略時は対話のセッションのデータセット。ハンドルの状態だけを読み書きする。

    `stats` は TSV（`feature_id result_id status log2fc p q mean_a mean_b detected_a detected_b detected_units_a detected_units_b
    presence_p detection_driven`）。`status` が `not_quantified`（量を判定できず、効果は検出の比較）/ `not_in_matrix` / `not_testable` の行は数値欄が空（「差が無かった」ではない）。
    キュレーションのフラグは反映しない。
    """
    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    ds = holder.dataset
    if ds is None:
        return _missing("dataset", "DatasetState がありません。先に load_dataset を実行してください。")
    if rt_offset_min is not None and (isinstance(rt_offset_min, bool)
                                      or not isinstance(rt_offset_min, (int, float))
                                      or not math.isfinite(rt_offset_min)):
        return mztab_error("DATASET_BAD_REQUEST", f"rt_offset_min は有限の数（分）: {rt_offset_min!r}",
                           {"field": "rt_offset_min"})
    for name, flag in (("merge_split", merge_split), ("include_statistics", include_statistics)):
        if not isinstance(flag, bool):
            return mztab_error("DATASET_BAD_REQUEST", f"{name} は true / false: {flag!r}",
                               {"field": name})
    if sort not in ("mz", "intensity"):
        return mztab_error("DATASET_BAD_REQUEST", f"sort は mz か intensity: {sort!r}",
                           {"field": "sort"})

    notes: list[str] = []
    # 効かない引数は誤りにせず、使わずに notes に書く（C7。形の誤りは上で断る）
    if alignment_qc_path is not None and not merge_split:
        notes.append("alignment_qc_path は merge_split=false なので効かず、使っていない"
                     "（割れたスポットをまとめない。ファイルも読んでいない）。")
        alignment_qc_path = None
    if targets is not None and sort != "mz":
        notes.append(f"窓検索（targets なし）でないので効かなかった引数: sort={sort!r}"
                     "（目標照合は規則の順で並ぶ）。")

    if feature_ids is not None:
        feature_ids = [str(f) for f in feature_ids]  # 整数で来ても文字列にそろえる
    window = {"feature_ids": feature_ids, "min_mz": min_mz, "max_mz": max_mz,
              "min_rt": min_rt, "max_rt": max_rt}
    given_window = [name for name, value in window.items() if value is not None]
    if targets is not None and given_window:
        return mztab_error(
            "DATASET_BAD_REQUEST",
            "targets（目標照合）と窓の引数（feature_ids・m/z・RT）は同時に指定できません"
            "（どちらの意味か曖昧になる）。どちらか一方で呼び直してください。",
            {"window_arguments": given_window})
    if isinstance(max_results, bool) or not isinstance(max_results, int) or max_results < 1:
        return mztab_error("DATASET_BAD_REQUEST",
                           f"max_results は 1 以上の整数で指定してください: {max_results!r}",
                           {"field": "max_results"})

    from metabolomix.analysis import feature_search, mass_calibration, signal_groups
    from metabolomix.analysis.result_state import dataset_fingerprint

    payload: dict = {}
    if targets is None:
        # 目標照合にだけ効く中心のずれは、窓検索では誤りにせず効かなかったと書く（C7。形の誤りは誤り）
        if rt_offset_min is not None:
            notes.append("目標照合（targets）でないので効かなかった引数: rt_offset_min"
                         "（窓検索の RT の窓はずらさない）。")
    # データの指紋（行列全体の hash）は 1 回だけ計算し、割れの照合・結果の選択（古い結果を
    # 選ばない照合）・stats_source のすべてで使う。
    dataset_hash = dataset_fingerprint(ds)
    plan = None
    try:
        if merge_split:
            # 割れの組（alignment_qc）。判定でも統計でも 1 つに数える
            plan = feature_search.merge_plan(ds, alignment_qc_path=alignment_qc_path,
                                             dataset_hash=dataset_hash)
        groups = signal_groups.groups_of(ds, split_groups=plan["groups"] if plan else ())
        if targets is None:
            rows, truncated = feature_search.search_window(
                ds, **window, max_results=max_results, sort=sort)
            for row in rows:
                row["signal_group"] = groups["of"].get(str(row["feature_id"]))
            if feature_ids is not None and not feature_ids:
                notes.append("feature_ids=[] は「どの ID でもない」条件として扱った（0 件）。")
            for fid in (feature_ids or []):
                if fid in ds.excluded_features:
                    notes.append(f"{fid} は除外済み（理由: {ds.excluded_features[fid]}）なので返さない"
                                 "（戻すなら dataset_exclude(mode=\"remove\")）。")
            if sort == "intensity" and ds.detected_mask is None:
                notes.append("このデータセットには検出の印（detected_mask）が無く gap-fill のセルを"
                             "見分けられないので、強度順は全セル（除外した試料を除く）の最大で並べた。")
            if truncated:
                notes.append(f"max_results={max_results} で打ち切った（ほか {truncated} 件）。"
                             "窓を狭めるか max_results を増やしてください。")
            payload["features"] = _table(rows, feature_search.WINDOW_COLUMNS + ("signal_group",),
                                         digits=_WINDOW_DIGITS)
            stat_features = [row["feature_id"] for row in rows]
        else:
            if isinstance(targets, list) and not targets:
                return mztab_error("FEATURE_TARGET_INVALID", "targets が空です（1 件以上渡す）。",
                                   {"target_id": None, "field": "targets"})
            polarity, polarity_source, polarity_notes = _dataset_polarity(ds)
            notes.extend(polarity_notes)
            normalized = feature_search.normalize_targets(
                targets, dataset_polarity=polarity, calibration=mass_calibration.calibration_of(ds),
                rt_offset_min=rt_offset_min)
            with_ppm = [str(t.get("target_id")) for t in targets if isinstance(t, dict) and "ppm" in t]
            if with_ppm:
                notes.append("目標の ppm は使っていない（質量の窓の中心と幅は、読み込んだデータの質量のずれの較正で決まる。"
                             "rule.targets[].mz_window）: " + ", ".join(with_ppm) + "。")
            if rt_offset_min is not None:
                # RT の窓の無い（rt_min の無い）目標には効かない。どれにも効かなければ規則に載せない（C7）
                without_rt = [t["target_id"] for t in normalized if "rt_offset_min" not in t]
                rt_offset_applied = len(without_rt) < len(normalized)
                if not rt_offset_applied:
                    notes.append("rt_offset_min はどの目標にも rt_min が無い（RT の窓が無い）ので効かず、"
                                 "使っていない（規則にも rule_hash にも入れていない）。")
                elif without_rt:
                    notes.append("rt_offset_min は rt_min の無い目標（RT の窓が無い）には効かない: "
                                 + ", ".join(without_rt) + "。")
            # 特徴の m/z 配列は 1 回だけ作り、全目標で使い回す
            mz_array = feature_search._feature_mz_array(ds)
            # 割れの組は判定でも 1 つの候補（残す ID）として数える
            merged_map = feature_search.merge_map(plan["groups"]) if merge_split else None
            matches = [feature_search.match_target(ds, target, max_results=max_results,
                                                   mz_array=mz_array, merged_from=merged_map)
                       for target in normalized]
            cut = [f"{m['target_id']}: {m['truncated']} 件" for m in matches if m["truncated"]]
            if cut:
                notes.append(f"候補を目標ごとに max_results={max_results} 件で打ち切った"
                             f"（{', '.join(cut)}）。")
            candidates = [row for m in matches for row in m["candidates"]]
            for row in candidates:
                row["signal_group"] = groups["of"].get(str(row["feature_id"]))
            payload["targets"] = [_target_summary(m, groups) for m in matches]
            # 系統的な RT のずれの推定（当てない。当てるなら rt_offset_min で呼び直す）
            payload["rt_offset"] = round_floats(
                feature_search.estimate_rt_offset(ds, normalized, mz_array=mz_array,
                                                  merged_from=merged_map), digits=3)
            if merge_split:
                shown = [{**row, "merged_from": ";".join(row["merged_from"] or []) or None}
                         for row in candidates]
                payload["candidates"] = _table(
                    shown, feature_search.CANDIDATE_COLUMNS + ("merged_from", "signal_group"),
                    digits=_CANDIDATE_DIGITS)
            else:
                payload["candidates"] = _table(candidates,
                                               feature_search.CANDIDATE_COLUMNS + ("signal_group",),
                                               digits=_CANDIDATE_DIGITS)
            stat_features = list(dict.fromkeys(row["feature_id"] for row in candidates))
    except DomainError as exc:
        return mztab_error(exc.code, exc.message, exc.details or None)

    ineffective: list[str] = []            # 比較の統計が付かないので効かなかった引数（C7）
    if not include_statistics:
        results: list[dict] = []
        notes.append("include_statistics=false なので比較の統計（stats・results）を付けていない。")
        if result_ids is not None:
            ineffective.append("result_ids")
        if contrast_id is not None:
            ineffective.append(f"contrast_id={contrast_id!r}")
    else:
        try:
            chosen = feature_search.select_results(
                ds, None if result_ids is None else list(dict.fromkeys(result_ids)),
                dataset_hash=dataset_hash, contrast_id=contrast_id)
        except DomainError as exc:                # 対比の指定の誤り（CONTRAST_* / DATASET_BAD_REQUEST）
            # 対比を省いた曖昧さは誤りでなく問い（needs_input。contrast_id で選んで呼び直す）
            return contrast_envelope(exc, "dataset_feature_search")
        if result_ids is not None:
            if chosen["missing"] or chosen["stale"]:
                # 名指しの結果を黙って落とすと、呼び出し側は統計が付いたつもりで読む
                return _missing(
                    "dataset_compare_result",
                    "result_ids に指定した差次的結果が使えません"
                    f"（無い・2 群比較でない: {chosen['missing']} / 古い: {chosen['stale']}）。"
                    "dataset_compare で計算し直すか、result_ids を省略して今も有効な結果だけを"
                    "使ってください。")
        else:
            if chosen["stale"]:
                notes.append("古い差次的結果（前処理・群の訂正前）は統計に使っていない: "
                             + ", ".join(chosen["stale"]))
            for entry in chosen["missing"]:       # 効かなかった contrast_id・交互作用だけの結果
                notes.append(f"統計に使えなかった指定: {entry}")
        results = chosen["results"]
        if not results:
            if result_ids is not None and not result_ids:
                notes.append("result_ids=[] なので統計を付けていない（統計を外すだけなら "
                             "include_statistics=false）。")
            else:
                notes.append("差次的結果（2 群比較）が 1 件も無いので統計を付けていない"
                             "（dataset_compare を実行すると付く）。")
            if contrast_id is not None:
                ineffective.append(f"contrast_id={contrast_id!r}")
    if not results and with_group_labels:
        ineffective.append("with_group_labels=true")
    if ineffective:
        notes.append("比較の統計を付けていないので効かなかった引数: " + ", ".join(ineffective) + "。")

    merge_block: dict = {"enabled": merge_split}
    group_sums = None
    if not include_statistics:
        if plan is not None:
            # 候補の数え方と組に使った割れの組（統計はやり直していない）
            wanted = set(stat_features)
            merge_block.update({
                "source": plan["source"], "alignment_qc_sha256": plan["alignment_qc_sha256"],
                "n_groups": len(plan["groups"]),
                "groups": [list(group) for group in plan["groups"] if wanted.intersection(group)]})
        payload["merge_split"] = merge_block
    else:
        unmerged = None
        if not merge_split:
            stats = feature_search.feature_stats(ds, stat_features, results,
                                                 with_labels=with_group_labels)
        else:
            try:
                merged = feature_search.merged_feature_stats(ds, stat_features, results,
                                                             groups=plan["groups"],
                                                             with_labels=with_group_labels)
            except DomainError as exc:
                return contrast_envelope(exc, "dataset_feature_search")
            stats, unmerged = merged["stats"], merged["stats_unmerged"]
            for row in stats:
                row["merged_from"] = ";".join(row["merged_from"]) if row["merged_from"] else None
            merge_block.update({
                "source": plan["source"],
                "alignment_qc_sha256": plan["alignment_qc_sha256"],
                "n_groups": len(plan["groups"]),
                "groups": list(merged["touched"].values()),
                "renamed": merged["renamed"],
                "recomputed": list(merged["results"]),
                "bh_population": {
                    summary["result_id"]: summary["bh_population"]
                    for summary in feature_search.result_summaries(merged["view"],
                                                                   list(merged["results"].values()))},
            })
            if merged["renamed"]:
                notes.append("割れたスポットをまとめ、消える側の ID を残す ID の行に出した: "
                             + ", ".join(f"{a} → {b}" for a, b in merged["renamed"].items()))
        if any(row["detected_a"] is None for row in stats):
            if getattr(ds, "detected_mask", None) is None:
                notes.append("検出状態（gap-fill の区別）を取り込めていないので detected_a / "
                             "detected_b は空（非ゼロ値は実測と補間を区別しない）。")
            else:
                notes.append("結果の試料と検出状態の列の対応を保証できず、detected_a / detected_b を"
                             "数えていない結果がある。")
        if any(r.get("n_units_a") not in (None, r.get("n_a")) or r.get("n_units_b") not in (None, r.get("n_b"))
               for r in results):
            notes.append("反復注入を個体にまとめた比較がある: detected_a / detected_b は注入の数、"
                         "detected_units_a / detected_units_b・presence_p・detection_driven は個体の数"
                         "（results の n_units_a / n_units_b）で数える。")
        columns = (feature_search.STATS_COLUMNS_LABELED if with_group_labels
                   else feature_search.STATS_COLUMNS)
        digits = {**_STATS_DIGITS, "log2fc_test_over_ref": 4}
        if merge_split:
            payload["stats"] = _table(stats, columns + ("merged_from",), digits=digits,
                                      significant=_STATS_SIGNIFICANT)
            payload["stats_unmerged"] = _table(unmerged, columns, digits=digits,
                                               significant=_STATS_SIGNIFICANT)
        else:
            payload["stats"] = _table(stats, columns, digits=digits, significant=_STATS_SIGNIFICANT)
        payload["merge_split"] = merge_block
        payload["results"] = feature_search.result_summaries(ds, results)
        group_sums = _group_sums(ds, results, groups, stat_features, notes)
    # 同じ信号の組（r2 の 4）: 行に触れる組の中のスポット（支配的なスポットが先頭）と、統計があれば組の和
    payload["signal_groups"] = signal_groups.block(ds, groups, stat_features, sums=group_sums, key="result_id")
    if targets is not None:
        from metabolomix.analysis.analysis_spec import merge_groups_hash

        # merge_split=true は判定でまとめた割れの組の hash を規則の隣に置き、rule_hash にも入れる
        # （false は v7 と同じ規則・同じ hash）
        groups_hash = merge_groups_hash(plan["groups"]) if merge_split else None
        payload["rule"] = {"targets": _rule_targets(normalized), "polarity": polarity,
                           "polarity_source": polarity_source,
                           "merge_split": merge_split, "merge_groups_hash": groups_hash,
                           "rule_hash": feature_search.rule_hash(
                               normalized, merge_groups_hash=groups_hash)}
        if rt_offset_min is not None and rt_offset_applied:
            payload["rule"]["rt_offset_min"] = float(rt_offset_min)
    if include_statistics:
        payload["stats_source"] = {
            "result_ids": [(r.get("provenance") or {}).get("result_id") for r in results],
            "dataset_hash": dataset_hash,
        }
    curation = _curation_note(ds)
    if curation:
        notes.append(curation)
    payload["notes"] = notes
    return json_payload(payload)


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=False, destructiveHint=False, idempotentHint=True), structured_output=False)
def dataset_export_evidence_bundle(output_dir: str, result_id: str | None = None,
                                   apply_curation: bool = True,
                                   dataset_handle: str | None = None,
                                   contrast_id: str | None = None) -> str:
    """2 群結果を根拠バンドル v4（evidence-v4。v3 の samples・intensities・adduct・comparison.polarity に、注釈の行の
    id_evidence と、特徴の行の quantity_judgeable・detected_a・detected_b・n_a・n_b を足したもの）へ出力する。
    検出の情報が無いデータは quantity_judgeable・detected_a・detected_b が空で、manifest の
    `population.detection_unavailable_reason`（空でない値）で宣言する（n_a・n_b は書く）。

    result_id: `dataset_compare` の結果（省けば直近の差次的結果。`result_id#contrast_id` の形も受ける）。
    contrast_id: 対比を 1 つ選ぶ（対比が 1 つなら省略可）。複数で省けば `needs_input`（`argument="contrast_id"`、選択肢は対比の
        一覧）、未知の ID は `CONTRAST_REQUIRED`、交互作用は `CONTRAST_NOT_TWO_GROUP`。
    dataset_handle: `load_dataset` が返したハンドル。省略時は対話のセッションのデータセット。ハンドルの状態だけを読み書きする。

    `features.tsv` の `q_value` と `significant` は BH の q とその q で読んだ判定（比較が `bonferroni` / `holm` / `none` なら同じ
    母集団で p から計算し直し、戻り値の `notes` に書く）。`intensities.tsv` は結果が読んだ行列の線形値（正規化の後・log2 の前、
    補完なし）。探索専用のデータセットも断らず、manifest の最上位と `comparison` に `exploratory` を足す（戻り値にも）。
    spectrum_links は同じアラインメントの `.dcl` へ ID（SMF_ID == AlignmentID == `.dcl` の番号）で結ぶ（`.arf2` / `.dcl` は
    ハンドルならそのハンドルのもの、対話のセッションなら `load_dataset` と同じ探し方）。結べないときは links を空にし、manifest の
    `provenance.spectrum_links_status` と `spectrum_links_reason` に理由を書く。manifest と各ファイルの欄は
    `docs_read(topic="reanalysis", section="根拠バンドル")`。
    """
    from metabolomix.analysis.evidence_export import export_dataset_evidence
    from metabolomix.curation import apply as curation_apply
    from metabolomix.curation.flags import FlagFileError
    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    ds = holder.dataset
    if ds is None:
        return _missing("dataset", "DatasetState がありません。先に load_dataset を実行してください。")
    if result_id is None:
        result = ds.last_differential
        if not result or result.get("kind") != "compare":
            return _missing('dataset_compare_result',
                            '直近の差次的結果がありません。先に dataset_compare を実行してください'
                            '（前処理・除外・群の変更で古くなった結果は捨てられます）。')
    else:
        try:
            result_id, contrast_id = stats_results.split_result_ref(result_id, contrast_id)
        except DomainError as exc:
            return mztab_error(exc.code, exc.message, exc.details or None)
        result = (getattr(ds,'results',None) or {}).get(result_id)
        if result is None:
            return _missing('dataset_compare_result','指定した2群結果がありません。先にdataset_compareを実行してください。')
    try:
        curation = None
        lookup = curation_apply.arf2_lookup_kwargs(ds)
        arf2 = next(filter(None, (curation_apply.arf2_for_mztab(p, **lookup) for p in ds.source_files)), None)
        if arf2 is not None:
            flags = curation_apply.flags_for_arf2(arf2)
            mapped = (getattr(ds,'feature_qc',None) or {}).get('source') == 'arf'
            state = 'not_applied' if not apply_curation else 'applied' if mapped else 'unmapped'
            curation = dict(state=state,flag_set=flags)
        polarity = holder.polarity if dataset_handle else _dataset_polarity(ds)[0]
        if dataset_handle:
            arf2_path, dcl_path = holder.arf2_path, holder.dcl_path
        else:
            from metabolomix.tools.handle_tools import _alignment_files
            arf2_path, dcl_path = _alignment_files(ds, None)
        return json_payload(export_dataset_evidence(ds,result,Path(output_dir),curation=curation,
                                                    polarity=polarity,arf2_path=arf2_path,
                                                    dcl_path=dcl_path,contrast_id=contrast_id))
    except DomainError as exc:
        if exc.code == 'STATS_MATRIX_MISSING':
            return _missing('dataset_compare_result',exc.message+' dataset_compareを実行し直してください。')
        return contrast_envelope(exc, 'dataset_export_evidence_bundle')
    except (ValueError,OSError,FlagFileError) as exc:
        return mztab_error('EVIDENCE_EXPORT_FAILED',str(exc))
