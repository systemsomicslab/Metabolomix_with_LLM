"""最初の概観 `dataset_overview`（spec 2026-11-06-dataset-overview-design、計画 2026-11-09-a-overview）。

品質 → 全体 → クラス → 分子種の 4 段で「群の間で何が変わり、何が変わっていないか」を粗く示す。
`dataset_overview` が出す（`load_dataset(overview=True)` も読み込みの最後に `build_overview_payload(embedded=True)` を
呼んで同じものを載せる）。鎖を進めた後は `dataset_overview` で同じ形を出し直す。統計はすべて C のエンジン（既定の前処理・PCA・spec v2 の比較・組成）を通す。

概観の比較と PCA は `ds.results` に登録する（`result_id` で掘れる）が、直近（`last_differential` / `last_pca`）は
動かさない（判断 #3）。概観そのものは `ds.results[ovw_…]` と `reports/stats/`（step=overview）に残す。記録の隣には
中の比較の全行の表と、中の PCA のスコア・ローディングの表（`record_tables.pca_tables`。`dataset_pca` の記録と同じ形）を書く。
"""
from __future__ import annotations

import json

from mcp.types import ToolAnnotations

from metabolomix.analysis import (compare_table, identity_evidence, overview, record_tables, stats_records,
                                  stats_results)
from metabolomix.analysis.dataset_export import exploratory_reason
from metabolomix.analysis.result_state import dataset_fingerprint
from metabolomix.analysis.stats import pca as stats_pca
from metabolomix.analysis.stats import quality, spec_v2
from metabolomix.analysis.stats.composition import composition
from metabolomix.analysis import normalization_summary
from metabolomix.analysis.stats.confounding import confounding_report
from metabolomix.analysis.stats.data import from_dataset, polarity_samples
from metabolomix.analysis.stats.preprocess import runs_remedy
from metabolomix.core import mcp_core
from metabolomix.core.atomic_io import DomainError
from metabolomix.core.mcp_core import mcp
from metabolomix.core.mcp_errors import missing_state, mztab_error
from metabolomix.core.serialization import json_payload, json_safe, round_floats
from metabolomix.tools._holder import resolve_holder
from metabolomix.tools._matrix_store import register_default

__all__ = ["dataset_overview"]

_TOP_N_MAX = 20
_Q, _EQ_FC, _LOG2FC = 0.05, 1.2, 1.0
_MSDIAL_SOURCE = "msdial_folder"          # quant.table.MSDIAL_SOURCE と同じ（定量の鎖が使える入口）
_NOTE = ("考察は事実 ID（例 {oid}#S1）を挙げて、事実と別の欄に書く。サーバは考察を書かない。"
         "判定は changed / unchanged / inconclusive だけ（有意でないことは変わっていないことではない）。")
#: drift=auto が補正を止めた理由（前処理の drift の段の `reasons`）→ 概観の事実に書く短い言い方。
#: `injection_order_may_be_file_order` は試料の表から出所を読めないときの言い方（読めれば `_order_doubt`）。
_DRIFT_HELD = {"quant_normalized": "内部標準などで換算済み",
               "injection_order_may_be_file_order": "注入順が MS-DIAL の既定（ファイルの順）かシートの宣言で"
                                                    "ファイル名の順かもしれない"}


def _order_doubt(samples) -> str:
    """注入順が確かでない（`data.order_may_be_file_order`）理由を、その注入の出所どおりに言う。

    MS-DIAL が振った値がファイル名の順と一致する（`injection_order_may_be_file_order`）か、試料の表が宣言
    `# injection_order_source = filename` でファイル名の順と書いた（出所 `filename`）か。ドリフト補正に使う
    注入（含める生体・QC）だけを見る。どちらも無い（読めない）ときは両方を挙げる言い方。"""
    used = [s for s in samples if s.include and s.role in ("sample", "qc")]
    msdial = any(s.injection_order_may_be_file_order for s in used)
    declared = any(s.injection_order_source == "filename" for s in used)
    if msdial and declared:
        return "注入順が MS-DIAL の既定（ファイルの順）かもしれない注入と、シートの宣言でファイル名の順の注入がある"
    if msdial:
        return "注入順が MS-DIAL の既定（ファイルの順）かもしれない"
    if declared:
        return "注入順はシートの宣言（# injection_order_source = filename）でファイル名の順で、実際の測定順とは限らない"
    return _DRIFT_HELD["injection_order_may_be_file_order"]


def _held_why(reasons, samples) -> str:
    return "・".join(_order_doubt(samples) if r == "injection_order_may_be_file_order" and samples is not None
                    else _DRIFT_HELD.get(r, r) for r in reasons)


def _drift_note(prepared, study=None) -> tuple[str | None, bool]:
    """既定の前処理が drift=auto で補正を止めたなら、その旨の文と、drift_mode="on" で呼び直せるか。

    陽陰を統合したデータセットでは、止めた極性（段の `by_polarity` の `rerun_with`）を名指しする。注入順が確かで
    ない極性があれば、drift_mode="on" はその注入順のまま当てはめると添え、その極性の測定の入れ直し方
    （`preprocess.runs_remedy`。陰イオンはそのハンドルへのシートと統合し直し、陽イオンを最後に）を書く。ほかの極性が
    補正の条件を満たさない（段の全体に `rerun_with` が無い）ときも止めた極性は書き、drift_mode="on" はその極性のせいで
    PREPROCESS_PRECONDITION になると添える（呼び直せない）。注入順が確かでない理由は `study`（前処理に渡した
    試料の表）があれば出所どおりに言う（MS-DIAL の既定かもしれない・シートの宣言でファイル名の順）。
    止めていなければ `(None, False)`。
    """
    step = next((s for s in prepared.steps if s.get("step") == "drift"), {})
    by = step.get("by_polarity") or {}
    held = {p: st.get("reasons") or [] for p, st in by.items() if st.get("rerun_with")}
    rerunnable = bool(step.get("rerun_with"))
    if held:
        # 陽陰を統合したデータセット: 補正は極性ごと。止めた極性だけを名指しする
        why = "; ".join(f"{p}: " + _held_why(rs, polarity_samples(study, p) if study is not None else None)
                        for p, rs in held.items())
        head = (f"ドリフト補正は既定（drift=auto）では {', '.join(held)} に当てなかった（{why}）。概観はその極性を"
                "補正なしで計算した")
        unsure = [p for p, rs in held.items() if "injection_order_may_be_file_order" in rs]
        remedy = runs_remedy(unsure)
        if rerunnable:
            if not unsure:
                return head + "（補正するなら dataset_preprocess(drift_mode=\"on\")）", True
            return (head + "（補正するなら dataset_preprocess(drift_mode=\"on\")。ただし注入順が確かでない極性（"
                    + ", ".join(unsure) + "）はその注入順のまま当てはめる。実際の注入順で補正するなら先に（書いた順に）入れる: "
                    + remedy.rstrip("。") + "）"), True
        other = [p for p, st in by.items() if p not in held and st.get("status") != "applied"]
        return (head + f"。ほかの極性（{', '.join(other)}）は補正の条件を満たさないので、drift_mode=\"on\" は "
                "PREPROCESS_PRECONDITION になる。"
                + ("実際の注入順で補正するなら先に（書いた順に）入れる: " + remedy if unsure else "")).rstrip(), False
    if not rerunnable:
        return None, False
    why = _held_why(step.get("reasons") or [], study.samples if study is not None else None)
    return (f"ドリフト補正は既定（drift=auto）では当てなかった（{why}）。概観は補正なしで計算した"
            "（補正するなら dataset_preprocess(drift_mode=\"on\")）"), True


def _curation_judgments(holder, ds) -> int | None:
    """`.arf2` に当たるキュレーションの判断の件数（無い・読めなければ None）。"""
    from metabolomix.curation.apply import flags_for_arf2
    from metabolomix.dataset.artifacts import artifact_path

    path = getattr(holder, "arf2_path", None) or artifact_path(ds, "arf2")
    if not path:
        return None
    try:
        return int(flags_for_arf2(path)["n"])
    except Exception:  # noqa: BLE001 - 判断の件数は状態の表示だけ。読めなくても概観は止めない
        return None


def _recipe(prepared) -> str:
    steps = {s.get("step"): s for s in prepared.steps}
    drift = steps.get("drift", {})
    filters = (steps.get("filter") or {}).get("filters") or {}
    applied = [k for k, v in filters.items() if v.get("status") == "applied"]
    norm = (steps.get("normalize") or {}).get("method")
    return (f"前処理 {prepared.matrix_id}（drift {drift.get('status', '?')}・足切り {'/'.join(applied) or 'なし'}"
            f"・正規化 {norm}・特徴 {len(prepared.feature_ids)}・個体 {len(prepared.units)}）")


def _state_line(holder, ds, chain: dict, prepared, assay_kind: str) -> str:
    source = getattr(holder, "source", None) or {}
    done = [name for name in ("normalize", "merge", "select") if chain[name]]
    cur = chain["curation"]
    return ("・".join([
        f"入口 {source.get('kind') or ds.source_format}",
        f"極性 {getattr(holder, 'polarity', None) or '不明'}",
        f"assay_kind {assay_kind}",
        ("暫定（選別の前: " + ", ".join(chain["pending"]) + " が済んでいない）") if chain["provisional"]
        else "鎖は選別まで済み",
        f"キュレーションの判断 {'不明' if cur is None else cur} 件",
        f"済んだ工程 {', '.join(done) or 'なし'}",
    ]) + "。" + (_recipe(prepared) if prepared is not None else "前処理の行列なし"))


def _counts(ds, study, prepared) -> dict:
    roles: dict[str, int] = {}
    for s in study.samples:
        if s.include:
            roles[s.role or "unknown"] = roles.get(s.role or "unknown", 0) + 1
    # 同定の証拠の水準ごとの特徴の数（MS-DIAL の判定。名前だけで確かな同定と読まない）
    levels = identity_evidence.level_counts(ds)
    return {"samples_by_role": roles, "n_features": len(ds.feature_ids), "id_evidence": levels}


def _compare(ds, study, prepared, config, inputs, comps):
    # 全群をまとめた表の完全交絡は呼ぶ前に外してある。多群で一部の対だけが完全交絡なら止めずに比べ、
    # 記録の `confounding.by_contrast` と対比の `confounded` の印に残す（dataset_compare の既定と同じ）。
    spec = spec_v2.normalize_spec_v2(stats_results.compare_spec(
        factors=["group"], comparisons=comps, covariates=[], block=None, method="moderated_t",
        effect_size="log2_mean_difference", bh_population="matrix", q_threshold=_Q,
        equivalence_fc=_EQ_FC, allow_confounded=True, preprocess=config, inputs=inputs))
    run = spec_v2.run_spec_v2(spec, study, prepared=prepared)
    return stats_results.register_compare(ds, run, log2fc_threshold=_LOG2FC, units=prepared.units,
                                          make_current=False, origin="overview")


def _write_record(holder, entry, oid, matrix_id, settings, summary, tables=()) -> dict:
    """概観の記録を書く。`tables` は中の比較の全行の表（`rows` / `ftests` / `sensitivity`。比較を回したときだけ）と、
    中の PCA のスコア・ローディングの表（`scores` / `loadings`。PCA が計算できたときだけ）。"""
    try:
        reports_dir = mcp_core._resolve_report_dir(holder, tagged_ok=True)
        written = stats_records.write_stats_record(
            reports_dir, "overview",
            tag=mcp_core.record_tag_of(holder),
            inputs={"dataset_hash": entry.get("dataset_hash"), "matrix_id": matrix_id, "result_id": oid},
            parent_ids=[entry["record_id"]] if entry.get("record_id") else [],
            settings=settings, summary=summary, tables=tables)
    except DomainError as exc:
        return {"written": False, "reason": f"{exc.code}: {exc.message}"}
    except OSError as exc:
        return {"written": False, "reason": f"OSError: {exc}"}
    return stats_records.written_info(written)


def _texts(section: dict) -> dict:
    """戻り値の段: 事実は 1 文字列ずつ（構造は記録と ds.results に残す）。"""
    out = {k: v for k, v in section.items() if k != "facts" and v not in (None, "")}
    out["facts"] = [x["text"] for x in section.get("facts", [])]
    return out


def _error_text(exc: DomainError) -> str:
    """失敗の理由の 1 行（`details` の内訳も落とさない。長ければ切る）。"""
    details = json_payload(round_floats(json_safe(exc.details))) if exc.details else ""
    return f"{exc.code}: {exc.message}" + (f" {details[:400]}" if details else "")


def _quality_only(holder, ds, study, exc: DomainError, *, rsd, failed, drift, detection, blocks, n_blank,
                  assay_kind, top_n, embedded) -> dict:
    """既定の前処理が失敗した（特徴が残らない など）ときの概観: 品質の段だけを出し、他の 3 段は理由つきで省く。

    品質が悪いデータほど前処理で行が落ちるので、ここで品質の段まで失うと「差を語れる状態か」が言えない（§4.1）。
    交絡は前処理の個体が無いので評価しない（`not_computed`）。技術反復らしいまとまり（`blocks`）は前処理の前の
    試料から見るので出す（名前からの反復の注意は前処理が出すので無い）。
    """
    reason = _error_text(exc)
    conf = {"batch_status": "not_computed", "injection_order": {"status": "not_computed"}}
    verdict, reasons = quality.quality_verdict(rsd=rsd, failed=failed, drift=drift, confounding=conf,
                                               replicate_warnings=[], replicate_blocks=blocks)
    n_qc = sum(1 for s in study.samples if s.include and s.role == "qc")
    q_sec = overview.quality_facts(rsd=rsd, failed=failed, detection=detection, drift=drift, confounding=conf,
                                   replicate_warnings=[], verdict=verdict, reasons=reasons, n_qc=n_qc,
                                   n_blank=n_blank, drift_note=None, pca_id=None, replicate_blocks=blocks)
    skipped = {"facts": [], "omitted": f"既定の前処理の行列が作れない（{reason}）",
               "next": "dataset_preprocess() で足切りの段ごとの理由を見る（filters を緩める・"
                       "dataset_exclude で外れた試料を外す）→ dataset_overview()"}
    sections = {"quality": q_sec, "global": skipped, "classes": dict(skipped), "species": dict(skipped)}
    chain = overview.chain_state(ds, curation_judgments=_curation_judgments(holder, ds))
    oid = overview.overview_id(dataset_hash=dataset_fingerprint(ds),
                               metadata_revision=getattr(ds, "metadata_revision", 0), matrix_id=None,
                               compare_id=None, pca_id=None,
                               extra={"top_n": top_n, "assay_kind": assay_kind, "chain": chain,
                                      "preprocess_failed": exc.code})
    settings = {"thresholds": quality.QUALITY_THRESHOLDS, "top_n": top_n, "chain": chain,
                "assay_kind": assay_kind, "preprocess_error": {"code": exc.code, "details": exc.details}}
    reg = overview.register_overview(ds, result_id=oid, matrix_id=None, sections=sections, parents=[],
                                     settings=json_safe(settings))
    written = _write_record(holder, {}, oid, None, json_safe(settings), json_safe(round_floats(reg["facts"])))
    payload = {
        "status": "success",
        "overview_id": oid,
        "provisional": chain["provisional"],
        "assay_kind": assay_kind,
        "state": _state_line(holder, ds, chain, None, assay_kind),
        **({} if embedded else {"counts": _counts(ds, study, None)}),
        "quality": _texts(q_sec),
        "global": _texts(sections["global"]),
        "classes": _texts(sections["classes"]),
        "species": _texts(sections["species"]),
        "result_ids": {},
        "record": written,
        "note": _NOTE.format(oid=oid),
    }
    return json_safe(payload)


def build_overview_payload(holder, *, top_n: int = 5, embedded: bool = False, top_capped: bool = False,
                           capped_from: int | None = None) -> dict:
    """概観を計算して登録し、戻り値の dict を返す。`DomainError` はそのまま送出する（呼び出し側が封筒にする）。

    `embedded=True`（`load_dataset` の中）は `counts` を省く（`load_dataset` の summary と重なるため）。
    `top_capped=True`（求めた `top_n` を上限に下げた）なら、分子種の段の上位の表を切ったときに印を付ける。
    `capped_from`（下げる前の `top_n`）を渡すと、戻り値の `notes` に下げたことと、比べ方に合う全行の引き方を書く
    （`_cap_note`）。
    """
    ds = holder.dataset
    # 種別はハンドル（データセット）ごと。直近のハンドルを読み替えず、渡されたもの（holder）の値を使う。
    assay_kind = getattr(holder, "assay_kind", "unknown") or "unknown"

    _, inputs, config = stats_results.matrix_inputs(ds, None)
    study = from_dataset(ds, **inputs)
    # 品質の材料は前処理の前の試料から（前処理が失敗しても品質の段は出す）
    rsd = quality.qc_rsd_summary(study)
    failed = quality.failed_qc(study)
    drift = quality.drift_signs(study)
    detection = quality.detection_summary(study)
    # subject_id が無いときの、データからの技術反復らしいまとまり（候補を挙げるだけで subject_id は入れない）
    blocks = quality.replicate_blocks(study)
    n_blank = sum(1 for s in study.samples if s.include and s.role == "blank")

    # 1. 既定の前処理（drift=auto が補正を止めたら、補正なしで計算したことを事実に書く。§7）
    try:
        prepared = stats_results.prepare_default(study, config)
        drift_note, drift_rerunnable = _drift_note(prepared, study)
        entry, _record = register_default(holder, ds, study, prepared, config, inputs)
    except DomainError as exc:
        return _quality_only(holder, ds, study, exc, rsd=rsd, failed=failed, drift=drift,
                             detection=detection, blocks=blocks, n_blank=n_blank, assay_kind=assay_kind,
                             top_n=top_n, embedded=embedded)

    # 2. 品質
    plan = overview.group_plan(ds, prepared)
    conf = confounding_report(prepared.units, plan["levels"])
    replicates = [w for w in prepared.warnings if w.get("code") == "possible_technical_replicates"]
    verdict, reasons = quality.quality_verdict(rsd=rsd, failed=failed, drift=drift, confounding=conf,
                                               replicate_warnings=replicates, replicate_blocks=blocks)

    # 3. 全体（PCA は直近にしない）
    pca_rec, pca_result = None, None
    labels = stats_results.unit_group_labels(ds, prepared)
    try:
        pca_result = stats_pca.pca(prepared)
        pca_rec = stats_results.register_pca(ds, pca_result, labels, make_current=False)
    except DomainError:
        pca_result = None

    # 4. 比較（群が 2 つ以上・完全交絡でないとき。直近にしない）。探索専用のデータセットも dataset_compare・
    # 書き出しと同じく断らずに比べ、比較の数字を使う段の事実に印を付ける
    comps, pairs_omitted = overview.group_comparisons(plan)
    exploratory = exploratory_reason(ds)
    record, omitted = None, None
    if plan["mode"] == "none":
        omitted = plan["reason"]
    elif conf.get("batch_status") == "complete":
        omitted = "群とバッチが完全交絡なので比較しない（品質の段を見る）"
    else:
        try:
            record = _compare(ds, study, prepared, config, inputs, comps)
        except DomainError as exc:
            omitted = f"{exc.code}: {exc.message}"
    # 正規化の確かめ（r2 の 3）: 内部標準が群で動くか、ほかの正規化で同じ対比がどう変わるか（品質の段の事実）
    checked = (normalization_summary.evaluate(ds, study, record["spec"], prepared, record["engine"]["rows"])
               if record is not None else None)

    q_note = None if verdict != "poor" else "品質 Q1 が poor のため参考"
    q_sec = overview.quality_facts(rsd=rsd, failed=failed, detection=detection,
                                   drift=drift, confounding=conf, replicate_warnings=replicates,
                                   verdict=verdict, reasons=reasons, n_qc=len(prepared.qc_ids),
                                   n_blank=n_blank, drift_note=drift_note, drift_rerunnable=drift_rerunnable,
                                   pca_id=pca_rec["result_id"] if pca_rec else None, replicate_blocks=blocks,
                                   normalization=checked)
    g_sec = overview.global_facts(pca_result=pca_result, labels=labels, record=record, plan=plan,
                                  omitted=omitted, quality_note=q_note, exploratory=exploratory)

    # 5. クラス（付加体の選別の後だけ。§4.3）
    chain = overview.chain_state(ds, curation_judgments=_curation_judgments(holder, ds))
    if getattr(ds, "source_format", None) != _MSDIAL_SOURCE:
        gate = "解析フォルダ以外（mzTab-M など）から開いたので定量の鎖（付加体の選別）が使えない"
        gate_next = 'dataset_analysis_run（analysis-spec.v2 の kind="composition"）で組成を明示に計算する'
    elif not chain["select"]:
        gate = "付加体の選別の前（内部標準の行と同じ分子種の複数の付加体がクラスの合計に入り、見せかけの unchanged が出る）"
        gate_next = ("dataset_quant_preview → dataset_quant_apply（換算しないなら skip=True）→ "
                     "dataset_select_features → dataset_overview()")
    elif record is None:
        gate, gate_next = f"比較を回していない（{omitted}）", g_sec["next"]
    else:
        gate, gate_next = None, ""
    comp_result = None
    if gate is None:
        try:
            comp_result = composition(prepared, assay_kind=assay_kind, factors=["group"], comparisons=comps,
                                      test="moderated_t", effect_size="log2_mean_difference",
                                      bh_population="matrix", q_threshold=_Q, equivalence_fc=_EQ_FC)
        except DomainError as exc:
            gate, gate_next = f"{exc.code}: {exc.message}", g_sec["next"]
    c_sec = overview.class_facts(composition_result=comp_result, gate=gate, gate_next=gate_next,
                                 plan=plan, quality_note=q_note, exploratory=exploratory)

    # 6. 分子種
    s_sec = overview.species_facts(ds, record=record, plan=plan, top_n=top_n, pairs_omitted=pairs_omitted,
                                   omitted=omitted, quality_note=q_note, exploratory=exploratory,
                                   report_cut=top_capped)

    sections = {"quality": q_sec, "global": g_sec, "classes": c_sec, "species": s_sec}
    ids = {"compare": record["result_id"] if record else None,
           "pca": pca_rec["result_id"] if pca_rec else None}
    oid = overview.overview_id(dataset_hash=prepared.dataset_hash,
                               metadata_revision=getattr(ds, "metadata_revision", 0),
                               matrix_id=prepared.matrix_id, compare_id=ids["compare"], pca_id=ids["pca"],
                               extra={"top_n": top_n, "drift_off_undecided": drift_note is not None,
                                      "assay_kind": assay_kind, "chain": chain})
    settings = {"thresholds": quality.QUALITY_THRESHOLDS, "top_n": top_n, "plan": plan,
                "verdict_rule": {"q": _Q, "equivalence_fc": _EQ_FC}, "log2fc_threshold": _LOG2FC,
                "result_ids": ids, "chain": chain, "assay_kind": assay_kind,
                # 探索専用のときだけ足す（そうでないデータセットの記録の形は変えない）
                **({"exploratory": {"exploratory_only": True, "reason": exploratory}} if exploratory else {})}
    reg = overview.register_overview(ds, result_id=oid, matrix_id=prepared.matrix_id, sections=sections,
                                     parents=[prepared.matrix_id, ids["compare"], ids["pca"]],
                                     settings=json_safe(settings))
    tables = ([*compare_table.record_tables(ds, record["engine"], steps=prepared.steps), checked["table"]]
              if record else [])
    if pca_result is not None:
        # 中の PCA のスコアとローディング（単独の dataset_pca の記録と同じ表。全体の段の座標の出どころ）
        tables += record_tables.pca_tables(ds, pca_result, labels)
    written = _write_record(holder, entry, oid, prepared.matrix_id, json_safe(settings),
                            json_safe(round_floats(reg["facts"])), tables)
    payload = {
        "status": "success",
        "overview_id": oid,
        "provisional": chain["provisional"],
        "assay_kind": assay_kind,
        "state": _state_line(holder, ds, chain, prepared, assay_kind),
        **({} if embedded else {"counts": _counts(ds, study, prepared)}),
        "quality": _texts(q_sec),
        "global": _texts(g_sec),
        "classes": _texts(c_sec),
        "species": _texts(s_sec),
        "result_ids": {k: v for k, v in ids.items() if v},
        "record": written,
        "note": _NOTE.format(oid=oid),
    }
    if capped_from is not None:
        payload["notes"] = [_cap_note(capped_from, mode=plan["mode"] if record else None)]
    return json_safe(payload)


@mcp.tool(annotations=ToolAnnotations(readOnlyHint=False, destructiveHint=False, idempotentHint=False),
          structured_output=False)
def dataset_overview(top_n: int = 5, dataset_handle: str | None = None) -> str:
    """最初の概観: 品質 → 全体 → クラス → 分子種の 4 段で「群の間で何が変わり、何が変わっていないか」を粗く示す。

    `load_dataset(overview=True)` も読み込みの最後に同じものを返す（`overview` 欄。既定は載せない）。鎖を進めた後（キュレーション・
    換算・統合・選別・除外・試料の表の更新）に呼び直すと、同じ形で出し直す。図は入れない（各段の `next` の dataset_plot で描く）。
    - 計算は既定の前処理（drift=auto がドリフト補正を当てなかったら補正なしで計算し、そう書く）・PCA（QC は投影）・moderated t
      （2 群は 1 対比、3〜6 群は全対と moderated F、7 群以上は基準との対比と F）。判定は changed / unchanged / inconclusive だけ
      （q≤0.05、同等 ±1.2 倍）。
    - 2 群の向きは仮（試料の表で先に現れた群を基準。名前から対照を推測しない）。向きを決めるのは
      `dataset_compare(reference_group=..., test_group=...)`。
    - 品質の判定（`ok` / `caution` / `poor` / `not_evaluable`）を先に置く。`poor` でも差の段は「参考」と添えて出すが、群とバッチが
      完全交絡なら比較を回さない。群が 1 つでも比較しない。注入順がファイルの順かもしれなければ注入順を使う事実に但し書きを添え、
      next に実際の測定順の入れ方を足す。探索専用のデータセットは比較を回し、全体・クラス・分子種の段の先頭に探索専用の印の事実を置く。
      subject_id が無く、群の中の注入がデータの上で k 本ずつの技術反復らしいまとまりに分かれれば、群ごとの候補を事実に挙げ、next に
      subject_id の入れ方を足す（候補を示すだけで subject_id は入れない）。
    - クラスの段は付加体の選別（`dataset_select_features`）の後だけ出す（それまでは理由と次の一手）。
    - 事実には段ごとの ID（`Q1` `G1` `C1` `S1`）が付き、外からは `<overview_id>#Q1` で引く。サーバは考察を書かない。
    - 比較と PCA は `result_ids` で掘れる（volcano・特徴検索・書き出し）が、直近の結果にはしない。`reports/stats/` に概観の記録を
      1 件追記する（既定の前処理の行列を新しく作ったときはその記録も。書けなくても概観は成功し `record.written=false`）。
      記録の隣に、中の比較の全行の表 `rows`（多群は `ftests` も）と、中の PCA のスコア `scores`・ローディング `loadings`
      （`dataset_pca` の記録と同じ形。全体の段の座標の出どころ）を書く（`read_report(analysis_id=record.record_id, table=...)`）。
    欄・但し書き・`notes` の全行の引き方は `docs_read(topic="dataset")` の 11.9。

    top_n: 分子種の段の上位の件数（既定 5、上限 20）。20 を超える値は断らず 20 に下げて `notes` に書く（上位の表を 20 行で切ったら
        `species.top_truncated: true` と `species.top_n_more`）。整数でない・負の値は DATASET_BAD_REQUEST。
    dataset_handle: `load_dataset` が返したハンドル。省略時は対話のセッションのデータセット。

    戻り値の `assay_kind` はそのハンドルの種別（組成のラベルとクラスの段の規則を決める。`record_objective(assay_kind=...)` で確定）。
    """
    if isinstance(top_n, bool) or not isinstance(top_n, int) or top_n < 0:
        return mztab_error("DATASET_BAD_REQUEST", "top_n は 0 以上の整数です。", {"top_n": top_n})
    # 長いだけの指定は断らない: 上限に下げて出し、全行の引き方を notes に書く（dataset_compare と同じ）
    capped_from = top_n if top_n > _TOP_N_MAX else None
    if capped_from is not None:
        top_n = _TOP_N_MAX
    holder = resolve_holder(dataset_handle)
    if isinstance(holder, str):
        return holder
    if holder.dataset is None:
        return missing_state("dataset", ["load_dataset"],
                             "DatasetState がありません。先に load_dataset を実行してください。")
    try:
        payload = build_overview_payload(holder, top_n=top_n, top_capped=capped_from is not None,
                                         capped_from=capped_from)
    except DomainError as exc:
        return mztab_error(exc.code, exc.message, json_safe(exc.details) if exc.details else None)
    if capped_from is not None and "notes" not in payload:
        # 品質の段だけで返った（既定の前処理で特徴が残らない）: 比較が無いので引き方は書かない
        payload = {**payload, "notes": [_cap_note(capped_from, mode=None)]}
    return json_payload(payload)


def _cap_note(requested: int, *, mode: str | None) -> str:
    """`top_n` を上限に下げたことの注記。全行は概観の記録の隣の表（中の比較の `rows` と、多群なら `ftests`）。

    - `two`: 上位は 1 対比の行。記録の表 `rows` と、概観の比較（`result_ids.compare`）を特徴検索・書き出しに名指しして引ける。
    - `multi`: 上位は moderated F の q（`f_q`）の順。記録の表 `ftests`（概観と同じ F の母集団）に全行がある。
    - None: 比較を回していない（群が 1 つ・完全交絡・品質の段だけ）。引き方は書かない。
    """
    head = f"top_n={requested} は上限の {_TOP_N_MAX} に下げた（戻り値を肥大させない）。"
    if mode == "two":
        return head + ("全行は記録の表（read_report(analysis_id=record.record_id, table=\"rows\")）にあり、"
                       "result_ids.compare を dataset_feature_search（result_ids に名指し）・"
                       "dataset_export_differential（result_id）でも引ける。")
    if mode == "multi":
        return head + ("多群の上位は moderated F の q（f_q）の順で、載せなかった行は記録の F 検定の表"
                       "（read_report(analysis_id=record.record_id, table=\"ftests\")。概観と同じ F の母集団）にある。"
                       "対比ごとの行は表 rows か、result_ids.compare を dataset_feature_search に名指し。")
    return head
