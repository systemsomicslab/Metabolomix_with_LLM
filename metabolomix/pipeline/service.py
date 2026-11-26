"""生データフォルダpipelineの公開サービス層（`pipeline_*` ツールの実体。plan 2026-11-09）。

pipeline は上流だけを回す: 極性の単位ごとに raw を配置し（`prepare_input`）、MS-DIAL
Console を回し（`upstream`）、出来た mzTab-M と解析フォルダ（`.arf`）を確かめ
（`validate_outputs`）、最後に受領（`receipt`）を書く。続き（データセットを開く・前処理・
比較）は対話の側で `load_dataset(pipeline_path=…, polarity=…)` から。

このモジュールが解く問題は2つ。

1. **受付**（`plan_pipeline` / `start_pipeline`）: `resolve_request` → 単位ごとに
   `inspect_inputs`（読取専用の入力計画）と `sample_manifest` の事前検査 →
   `find_or_create_run` → （`start_pipeline`だけ）workerの起動、という順で進める。
   `plan_pipeline`は検査・保存のみで起動しない。壊れたシート等の既知の不正入力は、
   Console起動前に検出し、runは作るがworkerは起動せず`needs_input`のまま保存する
   （spec §9.2「既知の不正入力はConsole起動前に拒否する」）。
2. **工程handler一式**（`build_handlers`）: `engine` が要求するstage契約
   （`context: dict -> StageResult`）へ薄く配線する。ワーカー（`pipeline.worker`）だけが
   これを呼ぶ——MCP接続やグローバルsessionへは一切触れない（`metabolomix.core.session_state`
   / `metabolomix.core.mcp_core` / `metabolomix.tools.*` をimportしない）。

**Console用workerを二重起動しない**: `upstream` handlerは共通監視経路
`metabolomix.console.execution.supervise`を直接呼ぶ——pipeline用workerが既に
「起動して見張る」役を担っているため。単位は要求の順に 1 つずつ回す（1 台の PC で
Console を 2 本並べない）。run を跨いでも、機械全体で Console は 1 本
（`console.machine_slot.console_slot`。待つ間は工程の `waiting` に出す）。

**launchはsys.executableで、cwdは常にこのcheckout自身**（`_REPO_ROOT`）。
"""
from __future__ import annotations

import copy
import hashlib
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

from metabolomix.analysis.sample_manifest import parse_manifest
from metabolomix.console import execution as console_execution
from metabolomix.console import failure_diagnosis
from metabolomix.console import input_csv as console_input_csv
from metabolomix.console import job_manager
from metabolomix.console import machine_slot
from metabolomix.console import method_file as method_file_mod
from metabolomix.console import method_keys as method_keys_mod
from metabolomix.core.atomic_io import DomainError, canonical_hash
from metabolomix.core.polarity_names import canonical_polarity
from metabolomix.core.process_control import launch_detached
from metabolomix.handoff.schema import SCHEMA_VERSION, AnalysisJob
from metabolomix.dataset import alignment_files
from metabolomix.mztab import evidence as mztab_evidence
from metabolomix.mztab import loading as mztab_loading
from metabolomix.pipeline import engine
from metabolomix.pipeline import inputs as inputs_mod
from metabolomix.pipeline import receipt as receipt_mod
from metabolomix.pipeline import recovery
from metabolomix.pipeline import request as request_mod
from metabolomix.pipeline import store

__all__ = [
    "build_handlers",
    "launch_pipeline_worker",
    "plan_pipeline",
    "resume_pipeline",
    "start_pipeline",
]

#: このcheckoutのルート（`metabolomix/pipeline/`の2階層上）。launchのcwdを
#: 呼び出し元のcwdや別checkoutへ暗黙に依存させないため、ここで固定する。
_REPO_ROOT = Path(__file__).resolve().parents[2]

#: 単位の根（`<pipeline_root>/<極性>`）の下の書込み先（Console の実行フォルダは `store.console_attempt_dir`）。
_INPUT_SUBDIR = "input"  # metabolomix.pipeline.inputs._INPUT_SUBDIRと同じ値
#: `pipeline_plan` / `pipeline_run` の戻り値に出す受付の警告（`request.resolve_request` が出す）。
_INTAKE_WARNING_CODES = frozenset({"REQUEST_FILE_DOWNSTREAM_IGNORED",
                                   "REQUEST_FILE_UNIT_KEYS_IGNORED"})

#: Console の順番待ちを取消で抜けた（Console は起こしていない）。
CONSOLE_WAIT_CANCELLED = "CONSOLE_WAIT_CANCELLED"

#: 起動受理を待つ上限（秒）。「短い上限」——超えても失敗と決め付けず、
#: pipeline_pathと（未確認の）launch状態を返す。
_HANDSHAKE_TIMEOUT_S = 3.0
_HANDSHAKE_POLL_S = 0.05


def _now_iso() -> str:
    return datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds")


# ---------------------------------------------------------------------------
# 受付: plan_pipeline / start_pipeline
# ---------------------------------------------------------------------------

def _resolve_exe_path() -> Path:
    from metabolomix.console import runner as console_runner
    try:
        exe = console_runner.get_exe_path()
    except EnvironmentError as exc:
        # 未設定は MSDIAL_EXE_NOT_FOUND、設定ファイルが読めなければ CONFIG_INVALID。
        # どちらも利用者が直す手掛かり（設定ファイルの場所・キー・行）を details に持つ。
        code = getattr(exc, "code", "MSDIAL_EXE_NOT_FOUND")
        details = dict(getattr(exc, "details", {}) or {})
        if code == "MSDIAL_EXE_NOT_FOUND":
            # 設定ファイルの編集は MCP クライアントからはできない。人間の作業であることと
            # コピペできる手順を機械可読で添える。
            details = {**console_runner.msdial_exe_setup_help(), **details}
        raise DomainError(code, str(exc), details) from exc
    return Path(exe)


def _plan_fingerprint(plan: dict) -> str:
    """単位の入力計画の内容hash（受付冪等性の根拠。spec §9.3）。

    採用する形式・raw stat・メソッド/LBM/実行体・Console の試料シートのhash・極性を対象にする
    ——`overrides`（絶対パスを含みうる）や`unverified`（判断の説明文）は
    「同一入力」の判定に無関係なので混ぜない。
    """
    content = {
        "raw_stat": plan["raw_stat"],
        "selected_format": plan["selected_format"],
        "method_sha256": plan["method"]["sha256"],
        "lbm_sha256": plan["lbm"]["sha256"],
        "exe_sha256": plan["exe"]["sha256"],
        "polarity": plan["polarity"]["value"],
    }
    # 研究室 MSP は msp_only / msp_then_lbm のときだけ入れる（auto の指紋は変えない）。
    msp_sha256 = (plan.get("msp") or {}).get("sha256")
    if msp_sha256:
        content["msp_sha256"] = msp_sha256
    # 要求の上書きは Console が読む実効メソッドを変えるので「入力」に入れる（無ければ指紋は変えない）。
    user_overrides = (plan.get("method") or {}).get("user_overrides")
    if user_overrides:
        content["method_overrides"] = {key: entry["to"] for key, entry in user_overrides.items()}
    if plan.get("manifest_sha256"):
        content["manifest_sha256"] = plan["manifest_sha256"]
    return canonical_hash(content)


def _precheck_manifest(raw_root: Path, manifest_path: Path | None, plan: dict) -> DomainError | None:
    """既知の不正入力（壊れたシート等）をConsole起動前に検出する（spec §9.2）。

    `manifest_path` は単位が読む表（受付では要求が指す外の表、run を作った後は run の中の写し）。
    `expected_sources`は`plan["entries"]`のトップレベル名（primaryのみ）——
    ディレクトリ形式raw（`.d`等）でも1測定単位=1entryになるのはここだけ。
    """
    if manifest_path is None:
        return None
    if not manifest_path.is_file():
        return DomainError(
            "SAMPLE_MANIFEST_NOT_FOUND",
            f"sample_manifestが指すファイルが見つかりません: {manifest_path}",
            {"path": str(manifest_path)})
    expected_sources = [e["name"] for e in plan["entries"] if e.get("role") == "primary"]
    try:
        parse_manifest(manifest_path, source_root=raw_root, expected_sources=expected_sources)
    except DomainError as exc:
        return exc
    return None


def _manifest_rows_for_planning(raw_root: Path, unit_req: dict) -> list[dict] | None:
    """計画（アライメントの参照ファイルの選択）に使う実験情報シートの行を、先に読む。

    シートが無い・読めない・予定の raw と合わない場合は None（ファイル名順へ戻す）。
    不正なシートの報告は`_precheck_manifest`の役目で、ここでは止めない。
    """
    manifest_path = inputs_mod.resolve_manifest_path(raw_root, unit_req)
    if manifest_path is None or not manifest_path.is_file():
        return None
    try:
        expected_sources = inputs_mod.list_primary_names(raw_root, unit_req)
        return parse_manifest(manifest_path, source_root=raw_root,
                              expected_sources=expected_sources)
    except DomainError:
        return None


def _mark_needs_input_without_launch(pipeline_path: Path, exc: DomainError, *, stage_id: str) -> None:
    """事前検査で見つかった不正入力を、workerを起動せずneeds_inputとして保存する。

    既に処理済み（find_or_create_runの再利用等でplanned以外）のrunは書き換えない。
    """
    record = store.load_run(pipeline_path)
    if record["status"] != "planned":
        return
    record = copy.deepcopy(record)
    record["status"] = "needs_input"
    record["needs_input"] = {
        "code": exc.code, "stage_id": stage_id, "message": exc.message,
        "details": dict(exc.details),
    }
    store.save_run(pipeline_path, record, expected_revision=record["state_revision"])


def _resolved_settings(inputs: dict) -> dict:
    """`pipeline_plan`の戻り値へ載せる、単位の「解決した実行条件」だけを抜き出す。

    載せるのは method / lbm / polarity / library_mode / msp / alignment_reference
    （msp_only / msp_then_lbm では実効の足切り dot_product_cutoffs も）だけ。研究室の
    ライブラリは置き場所を載せずファイル名・sha256・出どころ（spec 2026-10-07 §3.3）。
    `raw_stat`・`entries`・`overrides`のような大きな中間データは載せない。
    """
    method = inputs.get("method") or {}
    lbm = inputs.get("lbm") or {}
    polarity = inputs.get("polarity") or {}
    msp = inputs.get("msp") or {}
    library_mode = inputs.get("library_mode", "auto")
    resolved_msp = {"file": msp.get("file"), "sha256": msp.get("sha256"),
                    "source": msp.get("source", "not_used")}
    if library_mode == "msp_then_lbm":
        resolved_lbm = {"file": lbm.get("file"), "sha256": lbm.get("sha256"),
                        "source": lbm.get("source")}
        resolved_msp["priority"] = msp.get("priority")
    elif inputs_mod.is_lab_lbm(inputs):
        # auto でも [library] lbm から解いた LBM は研究室の資産。path の中身をファイル名にする。
        resolved_lbm = {"path": Path(lbm["path"]).name if lbm.get("path") else None,
                        "sha256": lbm.get("sha256")}
    else:
        resolved_lbm = {"path": lbm.get("path"), "sha256": lbm.get("sha256")}
    resolved_method = {"source_path": method.get("source_path"), "sha256": method.get("sha256")}
    if method.get("source_name"):
        resolved_method["source_name"] = method["source_name"]
    for key in ("user_overrides", "key_params", "key_params_undeclared"):
        if method.get(key) is not None:
            resolved_method[key] = method[key]
    resolved = {
        "method": resolved_method,
        "lbm": resolved_lbm,
        "polarity": {"value": polarity.get("value"), "source": polarity.get("source")},
        "library_mode": library_mode,
        "msp": resolved_msp,
        "alignment_reference": inputs.get("alignment_reference"),
    }
    if "sample_manifest" in inputs:
        sheet = inputs.get("sample_manifest") or {}
        resolved["sample_manifest"] = ({"path": sheet["path"], "name": sheet.get("name"),
                                        "sha256": sheet.get("sha256")} if sheet.get("path") else None)
    if library_mode in ("msp_only", "msp_then_lbm"):
        resolved["dot_product_cutoffs"] = inputs.get("dot_product_cutoffs")
    return resolved


def _dispatch_summary(pipeline_path: Path, *, launched: bool, launch: dict | None = None,
                      include_resolved: bool = False) -> dict:
    """コンパクトな発送の要約（CLAUDE.md「戻り値を肥大させない」）。

    status・pipeline_id/path・単位（極性）・needs_input（あれば）・受付の警告（あれば）・
    launch状態だけを返す。`include_resolved=True`（`plan_pipeline`だけが渡す）のときに
    限り、単位ごとの解決済み条件を`resolved.units.<極性>`として足す。
    """
    record = store.load_run(pipeline_path)
    units = store.run_units(record)
    summary: dict = {
        "status": record["status"],
        "pipeline_id": record["identity"]["pipeline_id"],
        "pipeline_path": str(pipeline_path),
        "units": list(units),
        "launched": launched,
    }
    if include_resolved:
        summary["resolved"] = {"units": {p: _resolved_settings(u.get("inputs") or {})
                                         for p, u in units.items()}}
    if record.get("needs_input"):
        summary["needs_input"] = record["needs_input"]
    # 受付の警告（要求ファイルから読み飛ばしたもの）。読み飛ばした値こそ受付の時点で見せる。
    intake = [w for w in record.get("warnings") or []
              if w.get("code") in _INTAKE_WARNING_CODES]
    warnings = intake + _launch_warnings(launch)
    if warnings:
        summary["warnings"] = warnings
    if launch is not None:
        summary["launch"] = launch
    return summary


def _launch_warnings(launch: dict | None) -> list[dict]:
    """起動の結果から返す警告。worker が閉じたら止めるかの分からない Windows の Job に残って
    いれば `WORKER_IN_JOB`（E2-T02。`engine.worker_in_job_warning`）。

    `worker_in_job` は中継が `IsProcessInJob(worker, NULL)` で確かめた値（何段目の Job でも）。
    中継の直近の Job が `inherited_job`（`relay_breakaway`）なら、中継は worker を外へ出せず、
    worker はその Job（閉じても止めない）に残ったと分かる（警告せず、その外側の段を確かめていない注記を
    `launch.outer_jobs` に添える。`_launch_and_await`）。それ以外で worker が Job にいるなら、
    中継から見えない外側の段にいる。"""
    if not launch:
        return []
    relay_breakaway = launch.get("relay_breakaway")
    warning = engine.worker_in_job_warning(
        in_job=launch.get("worker_in_job"),
        nearest_job=relay_breakaway if relay_breakaway == "inherited_job" else None,
        details={"breakaway": launch.get("breakaway"), "relay_breakaway": relay_breakaway})
    return [warning] if warning else []


def _recheck_manifests(pipeline_path: Path) -> tuple[str, DomainError] | None:
    """保存済みの要求と入力計画で、単位ごとに `_precheck_manifest` をやり直す。

    最初に見つかった不正を `(stage_id, error)` で返す。どれも通れば None。
    """
    record = store.load_run(pipeline_path)
    request = json.loads(
        (pipeline_path / record["request"]["saved_path"]).read_text(encoding="utf-8"))
    source_root = Path(record["identity"]["source_root"])
    for index, unit in enumerate(request["units"]):
        polarity = unit["polarity"]
        unit_state = record["units"][polarity]
        unit_root = pipeline_path / (unit_state.get("unit_root") or polarity)
        plan = store.absolutize_unit_inputs(unit_state["inputs"], unit_root)
        raw_root = request_mod.unit_source_root(source_root, unit)
        manifest_path = inputs_mod.unit_manifest_path(
            plan, raw_root=raw_root, unit_request=request_mod.unit_request(request, index, source_root))
        error = _precheck_manifest(raw_root, manifest_path, plan)
        if error is not None:
            return store.unit_stage_id("prepare_input", polarity), error
    return None


def _is_run_folder(path: Path) -> bool:
    """`path` が run のフォルダ（`pipeline-run.json` そのものかその親）か。"""
    path = Path(path).expanduser()
    if path.name == store.RUN_FILENAME:
        return path.is_file()
    return (path / store.RUN_FILENAME).is_file()


#: 処理し直しの要求が受けるキー（r2 の 11）。
_DERIVED_KEYS = frozenset({"method_overrides", "units"})


def _derived_fail(message: str, **details) -> None:
    raise DomainError("PIPELINE_REQUEST_INVALID", message,
                      {"accepted": sorted(_DERIVED_KEYS), **details})


def _source_changed(which: str, name: str, origin: Path) -> DomainError:
    return DomainError(
        "PIPELINE_SOURCE_CHANGED",
        f"元の run の{which}（{name}）が、run を作った後に書き換えられたか消えています。この run は"
        "作った時の写しを持たない古い run なので、同じ条件を組めません。元の条件を入れた要求で"
        "生データのフォルダから pipeline_run を呼んでください。",
        {"which": which, "file": name, "origin": str(origin)})


def _origin_method(inputs: dict, origin_root: Path) -> str:
    """元の run が Console に渡したメソッドの原本（run の中の写し。古い run は外の原本を sha256 で確かめる）。"""
    method = inputs.get("method") or {}
    path = Path(method["source_path"])
    if method.get("sha256") and (not path.is_file() or inputs_mod._sha256_file(path) != method["sha256"]):
        raise _source_changed("メソッド", method.get("source_name") or path.name, origin_root)
    return str(path)


def _origin_sheet(inputs: dict, origin_root: Path, record: dict, origin_request: dict,
                  index: int) -> str | None:
    """元の run が読んだ試料の表（run の中の写し。null は表なし）。古い run は外の表を、受領が記録した
    sha256（無ければ受付の sha256）で確かめる。元の run が表を読んでいなければ None。"""
    source_root = Path(record["identity"]["source_root"])
    unit = origin_request["units"][index]
    path = inputs_mod.unit_manifest_path(
        inputs, raw_root=request_mod.unit_source_root(source_root, unit),
        unit_request=request_mod.unit_request(origin_request, index, source_root))
    if "sample_manifest" in inputs:
        return str(path) if path else None
    receipt = receipt_mod.read_receipt(origin_root, record) or {}
    recorded = ((((receipt.get("units") or {}).get(unit["polarity"]) or {}).get("samples") or {})
                .get("manifest") or {}).get("sha256")
    expected = recorded or inputs.get("manifest_sha256")
    if not expected:
        return None
    if path is None or not path.is_file() or inputs_mod._sha256_file(path) != expected:
        raise _source_changed("試料の表", path.name if path else inputs_mod.DEFAULT_MANIFEST_NAME,
                              origin_root)
    return str(path)


def _derived_request(run_path: Path, request: dict | None) -> tuple[Path, dict, dict, dict]:
    """処理し直し: 元の run と変える設定（`method_overrides`）だけから、新しい run の要求を組む（r2 の 11）。

    受けるのは `method_overrides`（全極性）と `units: {<極性>: {"method_overrides": …}}`（極性ごと）だけで、
    値 null のキーは元の run の上書きを外す。生データ・メソッド・試料の表・共有の項目は元の run のもの（メソッドと
    試料の表は元の run の中の写し）。ライブラリ（LBM・MSP）と Console の実行体は今の設定から解くので、元の run の
    sha256 と同じかを `_assert_same_tools` が確かめる（違えば `PIPELINE_SOURCE_CHANGED`。PM レビューの 6）。
    戻り値は `(生データのフォルダ, 要求, derived_from, 元の run の極性ごとの入力)`。
    """
    origin_root = recovery.normalize_pipeline_root(Path(run_path).expanduser())
    record = store.load_run(origin_root)
    if store.is_legacy(record):
        raise store.legacy_refusal(origin_root, "処理し直し")
    request = {} if request is None else request
    if not isinstance(request, dict):
        _derived_fail("request はオブジェクトである必要があります。", value=request)
    unknown = set(request) - _DERIVED_KEYS
    if unknown:
        _derived_fail(
            "run のフォルダを渡した pipeline_run は処理し直しで、変える設定（method_overrides）だけを受けます。"
            "ほかの条件は元の run のものを使います（変えるなら生データのフォルダから新しい run）。",
            unknown_keys=sorted(unknown))
    top = request.get("method_overrides") or {}
    per_unit = request.get("units") or {}
    if not isinstance(top, dict):
        _derived_fail("method_overrides は {キー: 値} のオブジェクトです。", value=top)
    if not isinstance(per_unit, dict) or any(
            not isinstance(v, dict) or set(v) - {"method_overrides"} for v in per_unit.values()):
        _derived_fail('処理し直しの units は {<極性>: {"method_overrides": {…}}} の形です。', value=per_unit)
    origin_request = json.loads(
        (origin_root / record["request"]["saved_path"]).read_text(encoding="utf-8"))
    polarities = [u["polarity"] for u in origin_request["units"]]
    per_unit = {canonical_polarity(p): v for p, v in per_unit.items()}
    stray = sorted(set(per_unit) - set(polarities))
    if stray:
        _derived_fail(f"元の run に極性 {', '.join(stray)} の単位はありません。", available=polarities)
    if not top and not any((v.get("method_overrides") or {}) for v in per_unit.values()):
        _derived_fail("変える設定（method_overrides）がありません。同じ条件なら元の run をそのまま使えます。")

    out: dict = {"schema": origin_request.get("schema", request_mod.SCHEMA)}
    for key in sorted(request_mod.SHARED_KEYS):
        if origin_request.get(key) is not None:
            out[key] = origin_request[key]
    units = []
    for index, unit in enumerate(origin_request["units"]):
        polarity = unit["polarity"]
        state = record["units"][polarity]
        inputs = store.absolutize_unit_inputs(
            state["inputs"], origin_root / (state.get("unit_root") or polarity))
        entry = {key: value for key, value in unit.items()
                 if value is not None and key not in ("sample_manifest", "method_overrides")}
        # 保存した要求のライブラリはファイル名だけ（`request.with_in_run_sources`）。元の run の記録の場所に戻す
        # （中身は `_assert_same_tools` が記録の sha256 で確かめる。PM レビューの 13）
        for key, section in (("lbm_file", "lbm"), ("msp_file", "msp")):
            recorded = (inputs.get(section) or {}).get("path")
            if entry.get(key) and recorded:
                entry[key] = str(recorded)
        entry["method_file"] = _origin_method(inputs, origin_root)
        entry["sample_manifest"] = _origin_sheet(inputs, origin_root, record, origin_request, index)
        overrides = dict(unit.get("method_overrides") or {})
        for patch in (top, (per_unit.get(polarity) or {}).get("method_overrides") or {}):
            try:
                overrides = method_keys_mod.merge_overrides(overrides, patch)
            except method_keys_mod.MethodOverrideError as exc:
                _derived_fail(str(exc), polarity=polarity)
        if overrides:
            entry["method_overrides"] = overrides
        units.append(entry)
    out["units"] = units
    derived_from = {"pipeline_id": record["identity"]["pipeline_id"], "pipeline_path": str(origin_root)}
    origin_inputs = {polarity: (state.get("inputs") or {}) for polarity, state in record["units"].items()}
    return Path(record["identity"]["source_root"]), out, derived_from, origin_inputs


#: 処理し直しで元の run と同じでなければならない、設定から解く入力（入力計画の鍵 → 利用者に見せる名前）。
_PINNED_TOOLS = (("lbm", "LBM（脂質ライブラリ）"), ("msp", "MSP（参照ライブラリ）"), ("exe", "MS-DIAL Console の実行体"))


def _assert_same_tools(origin_inputs: dict, plans: dict, origin_root: str) -> None:
    """処理し直しの run の LBM・MSP・Console の実行体が、元の run と同じ中身（sha256）かを確かめる（PM レビューの 6）。

    この 3 つは今の設定（`[library]` / `[msdial] exe`）やメソッドの宣言から解くので、run の後に設定や原本が変わると、
    元の run との違い（`versus_origin`）が `method_overrides` のせいに見える。違えば `PIPELINE_SOURCE_CHANGED`
    （`details.changed` に極性・どれと、LBM・MSP は sha256 の先頭 12 桁〔`origin_sha256` / `current_sha256`〕、Console の
    実行体はファイル名〔`origin_file` / `current_file`〕。研究室のライブラリはパスもファイル名も出さない: チャットが報告に
    写すと追跡される記録に入るため。PM レビューの 6 の追い）。元の run が sha256 を持たない入力（使っていない・古い run）は
    比べない。
    """
    changed = []
    for polarity, plan in plans.items():
        origin = origin_inputs.get(polarity) or {}
        for key, label in _PINNED_TOOLS:
            before, after = origin.get(key) or {}, plan.get(key) or {}
            if not before.get("sha256") or before.get("sha256") == after.get("sha256"):
                continue
            entry = {"polarity": polarity, "which": key, "label": label}
            if key in _LIBRARY_TOOLS:
                entry.update(origin_sha256=_short_sha(before), current_sha256=_short_sha(after))
            else:
                entry.update(origin_file=_file_name(before), current_file=_file_name(after))
            changed.append(entry)
    if changed:
        names = "、".join(sorted({c["label"] for c in changed}))
        raise DomainError(
            "PIPELINE_SOURCE_CHANGED",
            f"元の run と今の設定で {names} の中身が違います。処理し直しは method_overrides だけを変えるので、"
            "このまま進めると元の run との違いが上書きのせいに見えます。元の run と同じファイルに戻すか、"
            "生データのフォルダから新しい run として pipeline_run を呼んでください。",
            {"which": names, "changed": changed, "origin": origin_root})


#: 研究室のライブラリ（違いを sha256 の先頭だけで示し、ファイル名を出さない）。
_LIBRARY_TOOLS = ("lbm", "msp")


def _short_sha(entry: dict) -> str | None:
    digest = entry.get("sha256")
    return str(digest)[:12] if digest else None


def _file_name(entry: dict) -> str | None:
    name = entry.get("file") or entry.get("path")
    return Path(name).name if name else None


#: 選択肢と保存する要求に絶対パスで載せないライブラリのキー（PM レビューの 13）。
_LIBRARY_KEYS = ("lbm_file", "msp_file")


def _without_library_paths(entry: dict, index: int, omitted: list[dict]) -> dict:
    """`entry` から絶対パスのライブラリ（`lbm_file` / `msp_file`）を外した写し。外したものは `omitted` に
    `{index, key, file}`（ファイル名だけ）を足す。相対のパス（生データのフォルダ基準）はそのまま。"""
    out = dict(entry)
    for key in _LIBRARY_KEYS:
        value = out.get(key)
        if value and Path(str(value)).expanduser().is_absolute():
            del out[key]
            if not any(o["index"] == index and o["key"] == key for o in omitted):
                omitted.append({"index": index, "key": key, "file": Path(str(value)).name})
    return out


def _with_sheets(explicit: dict | None, resolved: dict, picks: dict[int, str | None],
                 file_has_units: bool, omitted: list[dict]) -> dict:
    """要求に、単位 `picks` の `sample_manifest` を足した写し（`SAMPLE_MANIFEST_REQUIRED` の選択肢）。

    選択肢は戻り値に載るので、絶対パスのライブラリ（`lbm_file` / `msp_file`）は外し、外したものを `omitted` に
    書く（研究室のライブラリの置き場所を戻り値に出さない。PM レビューの 13）。"""
    out = copy.deepcopy(explicit or {})
    if "units" in out:
        for index, value in picks.items():
            out["units"][index]["sample_manifest"] = value
        out["units"] = [_without_library_paths(u, i, omitted) for i, u in enumerate(out["units"])]
    elif not file_has_units and len(resolved["units"]) == 1:
        out["sample_manifest"] = picks[0]
        out = _without_library_paths(out, 0, omitted)
    else:
        units = []
        for index, unit in enumerate(resolved["units"]):
            entry = {key: value for key, value in unit.items()
                     if value is not None and key != "sample_manifest"}
            entry["sample_manifest"] = picks.get(index, unit.get("sample_manifest"))
            units.append(_without_library_paths(entry, index, omitted))
        out["units"] = units
    return out


def _require_sample_manifest(source_root: Path, explicit: dict | None, resolved: dict) -> None:
    """`sample_manifest` を省いた単位があれば `SAMPLE_MANIFEST_REQUIRED`（既定の表を黙って拾わない。r2 の 11）。

    `details.options` は呼び直しの `request` の候補: 既定の表（生データのフォルダの `sample-manifest.tsv`。
    省いた単位のすべてにあるときだけ）と、表なし（null。各ファイルが別の群）。公開層が `needs_input` にする。
    """
    sources = (resolved.get("value_sources") or {}).get("units") or []
    missing = [index for index in range(len(resolved["units"]))
               if (sources[index] if index < len(sources) else {}).get("sample_manifest", "default")
               == "default"]
    if not missing:
        return
    defaults: dict[int, str] = {}
    listed = []
    for index in missing:
        unit = resolved["units"][index]
        raw_dir = unit.get("raw_dir") or "."
        candidate = request_mod.unit_source_root(source_root, unit) / inputs_mod.DEFAULT_MANIFEST_NAME
        if candidate.is_file():
            defaults[index] = (inputs_mod.DEFAULT_MANIFEST_NAME if raw_dir == "."
                               else f"{raw_dir}/{inputs_mod.DEFAULT_MANIFEST_NAME}")
        listed.append({"index": index, "raw_dir": raw_dir, "polarity": unit.get("polarity"),
                       "default_sheet": defaults.get(index)})
    file_has_units = "units" in request_mod.read_request_file(source_root)[0]
    options = []
    omitted: list[dict] = []
    if len(defaults) == len(missing):
        options.append({"value": {"request": _with_sheets(explicit, resolved, defaults, file_has_units,
                                                          omitted)},
                        "label": f"生データのフォルダの {inputs_mod.DEFAULT_MANIFEST_NAME} を試料の表にする"})
    options.append({"value": {"request": _with_sheets(explicit, resolved, {i: None for i in missing},
                                                      file_has_units, omitted)},
                    "label": ("試料の表なし（各ファイルが別の群になり、`N percent detected in one group` は"
                              "群ごとに効かない）")})
    message = ("試料の表（sample_manifest）が指定されていません。Console に群・役割・注入順を渡すには表が要ります"
               "（既定の表を黙って拾うのはやめました）。表のパスを request の sample_manifest に入れるか、"
               "表なしなら null を入れて呼び直してください。ISA / mwTab からは pipeline_sample_sheet で作れます。")
    if omitted:
        names = "、".join(f"{o['key']}（{o['file']}）" for o in omitted)
        message += (f"選択肢の request には絶対パスのライブラリ {names} を載せていません（研究室のライブラリの置き場所を"
                    "戻り値に出さないため）。呼び直すときは、元の request と同じ値を足してください（足さなければ"
                    "設定とメソッドの宣言から解きます）。")
    raise DomainError(
        "SAMPLE_MANIFEST_REQUIRED", message,
        {"units": listed, "options": options, **({"libraries_omitted": omitted} if omitted else {})})


def _prepare_run(dataset_root: Path, request: dict | None,
                 request_id: str | None) -> tuple[Path, DomainError | None]:
    """resolve_request→単位ごとの inspect_inputs と事前検査→find_or_create_run。

    `dataset_root` が run のフォルダなら処理し直し（`_derived_request`）。生データのフォルダなら、
    `sample_manifest` を省いた単位があれば `SAMPLE_MANIFEST_REQUIRED`（`_require_sample_manifest`）。
    メソッドと試料の表は run を作る時に run の中へ写し（`store.copy_sources_into_run`）、保存する要求も
    写しを指す（`request.with_in_run_sources`）。

    戻り値は`(pipeline_path, manifest_error)`——`manifest_error`が非Noneなら
    workerを起動してはいけない。
    """
    derived_from = origin_inputs = None
    if _is_run_folder(dataset_root):
        dataset_root, request, derived_from, origin_inputs = _derived_request(Path(dataset_root), request)
    source_root = Path(dataset_root).expanduser()
    resolved = request_mod.resolve_request(source_root, request,
                                           request_file=derived_from is None)
    if derived_from is not None:
        resolved["derived_from"] = derived_from
    else:
        _require_sample_manifest(source_root, request, resolved)
    exe_path = _resolve_exe_path()

    plans: dict[str, dict] = {}
    fingerprints: dict[str, str] = {}
    manifest_error: tuple[str, DomainError] | None = None
    for index in range(len(resolved["units"])):
        unit = resolved["units"][index]
        raw_root = request_mod.unit_source_root(source_root, unit)
        unit_req = request_mod.unit_request(resolved, index, source_root)
        # アライメントの参照ファイルを注入順の中央にするため、シートを先に解して渡す。
        plan = inputs_mod.inspect_inputs(
            raw_root, unit_req, exe_path=exe_path,
            manifest_rows=_manifest_rows_for_planning(raw_root, unit_req))
        polarity = plan["polarity"]["value"]
        if polarity in plans:
            raise DomainError(
                "PIPELINE_REQUEST_INVALID",
                f"2 つの単位が同じ極性（{polarity}）に解決されました。polarity を明示してください。",
                {"polarity": polarity})
        resolved = request_mod.pin_polarity(resolved, index, polarity)
        plan["sample_manifest"] = inputs_mod.manifest_source_record(raw_root, unit_req)
        plan["manifest_sha256"] = plan["sample_manifest"]["sha256"]
        plans[polarity] = plan
        fingerprints[polarity] = _plan_fingerprint(plan)
        if manifest_error is None:
            manifest_path = plan["sample_manifest"]["path"]
            error = _precheck_manifest(raw_root, Path(manifest_path) if manifest_path else None, plan)
            if error is not None:
                manifest_error = (polarity, error)

    if origin_inputs is not None:
        _assert_same_tools(origin_inputs, plans, derived_from["pipeline_path"])
    # run は作る時にメソッドと試料の表を自分の中へ写す。保存する要求も写しを指す（外のパスを残さない）。
    resolved = request_mod.with_in_run_sources(resolved, plans)
    inputs = {"fingerprint": canonical_hash({"units": fingerprints}), "units": plans}
    pipeline_path = store.find_or_create_run(
        source_root, resolved, inputs, request_id=request_id)

    if manifest_error is not None:
        polarity, error = manifest_error
        _mark_needs_input_without_launch(
            pipeline_path, error, stage_id=store.unit_stage_id("prepare_input", polarity))
        return pipeline_path, error
    return pipeline_path, None


def plan_pipeline(dataset_root: Path, request: dict | None = None,
                  request_id: str | None = None) -> dict:
    """入力検査・不足情報・固定要求の保存のみを行う。Consoleは起動しない。

    戻り値には単位ごとの解決済み条件を`resolved.units.<極性>`として載せる
    ——起動前に解決結果を確認する入口として案内しているため（`_resolved_settings`）。
    """
    pipeline_path, _manifest_error = _prepare_run(dataset_root, request, request_id)
    return _dispatch_summary(pipeline_path, launched=False, include_resolved=True)


def start_pipeline(dataset_root: Path, request: dict | None = None,
                   request_id: str | None = None) -> dict:
    """計画と起動を一括実行する。

    起動受理は、workerのidentity保存と起動handshakeを確認した後に返す
    （`_await_launch_handshake`）。応答待ちには短い上限を設け、上限時は起動失敗と
    決め付けず再起動もしない。

    `find_or_create_run`が既存runを再利用した場合は起動しない。新規に作られたrunだけが
    `status="planned"`のまま返るので、それだけを起動条件とする。既存runを本当に
    進めたい利用者は`pipeline_resume`を使う。
    """
    pipeline_path, manifest_error = _prepare_run(dataset_root, request, request_id)
    if manifest_error is not None:
        return _dispatch_summary(pipeline_path, launched=False)

    baseline_record = store.load_run(pipeline_path)
    if baseline_record["status"] != "planned":
        return _dispatch_summary(pipeline_path, launched=False)

    launch_info = _launch_and_await(pipeline_path, baseline_record=baseline_record)
    return _dispatch_summary(pipeline_path, launched=True, launch=launch_info)


def resume_pipeline(path: Path, updates: dict | None = None,
                    request_id: str | None = None, rerun_upstream: bool = False) -> dict:
    """試料の対応表の訂正・停止した工程からの再開。`prepare_resume`の後、結果が
    `planned`のときだけworkerを起動する（no-op resumeでは起動しない）。

    `path`は`pipeline-run.json`そのものでもその親（pipeline_root）でもよい。正規化した
    `pipeline_path`を戻り値・`launch_pipeline_worker`・handshakeの全経路で使い回す。
    """
    pipeline_path = recovery.normalize_pipeline_root(path)
    prior_status = store.load_run(pipeline_path)["status"]
    result = recovery.prepare_resume(
        pipeline_path, updates=updates, request_id=request_id, rerun_upstream=rerun_upstream)

    summary = dict(result)
    summary["pipeline_path"] = str(pipeline_path)
    if result["status"] == "planned" and prior_status == "needs_input":
        # 受付の事前検査で止まった run は、起動する前に同じ検査をやり直す（シートが
        # 直っていないまま worker を起動しない）。
        found = _recheck_manifests(pipeline_path)
        if found is not None:
            stage_id, error = found
            _mark_needs_input_without_launch(pipeline_path, error, stage_id=stage_id)
            record = store.load_run(pipeline_path)
            summary["status"] = record["status"]
            summary["needs_input"] = record.get("needs_input")
            summary["launch"] = {"launched": False}
            return summary
    if result["status"] == "planned":
        baseline_record = store.load_run(pipeline_path)
        launch_info = _launch_and_await(pipeline_path, baseline_record=baseline_record)
        summary["launch"] = launch_info
        launch_warnings = _launch_warnings(launch_info)
        if launch_warnings:
            summary["warnings"] = list(summary.get("warnings") or []) + launch_warnings
    else:
        summary["launch"] = {"launched": False}
    return summary


# ---------------------------------------------------------------------------
# worker起動
# ---------------------------------------------------------------------------

def launch_pipeline_worker(path: Path) -> dict:
    """`metabolomix.pipeline.worker`を切り離して起動する（待たない）。

    `sys.executable`で起動し、cwdは`_REPO_ROOT`へ固定する。本番workerは試験専用の
    環境変数・任意import名を一切受け付けない（引数は`--pipeline`のみ）。
    stdout/stderrは`launch_detached`がログファイルへ結ぶ。

    `launch_detached`はworkerをすぐ終わる中継のプロセスから起こす。workerの親が残らない
    ので、MCPサーバがプロセスの木ごと消されてもworkerとConsoleは残る（Jobがbreakawayを
    許さない環境では、Jobごとの終了には巻き込まれる）。戻り値のpid・identityはworkerのもの。
    `worker_in_job` が真なら worker はまだどこかの Job に入っている（警告するかは `_launch_warnings`）。
    """
    pipeline_path = Path(path)
    command = [sys.executable, "-m", "metabolomix.pipeline.worker",
               "--pipeline", str(pipeline_path)]
    log_path = pipeline_path / store.CONTROL_SUBDIR / "worker-launch.log"
    return launch_detached(command, cwd=_REPO_ROOT, log_path=log_path)


def _launch_and_await(pipeline_path: Path, *, baseline_record: dict) -> dict:
    """launch直前の状態を基準にworkerを起動し、handshakeを待つ。

    worker が Job に残り、中継の直近の Job が `inherited_job` なら（`WORKER_IN_JOB` は出さない）、外側の段を
    確かめていない注記（`engine.worker_outer_jobs_note`。`outer_jobs` / `outer_jobs_note`）を起動の結果に添える。
    """
    launch_info = launch_pipeline_worker(pipeline_path)
    launch_info.update(engine.worker_outer_jobs_note(
        in_job=launch_info.get("worker_in_job"), nearest_job=launch_info.get("relay_breakaway")) or {})
    baseline_identity = (baseline_record.get("worker") or {}).get("identity")
    baseline_status = baseline_record["status"]
    launch_info["handshake"] = _await_launch_handshake(
        pipeline_path, baseline_identity=baseline_identity, baseline_status=baseline_status)
    return launch_info


def _await_launch_handshake(pipeline_path: Path, *, baseline_identity, baseline_status: str) -> str:
    """workerのidentity保存を短時間だけ待つ。超えても失敗と決め付けない。

    今回のlaunchで**新しい**identityが書かれた（baselineと異なる）か、statusが
    baselineから動いた場合だけを「本当にworkerが起動した」証拠として扱う。
    """
    deadline = time.monotonic() + _HANDSHAKE_TIMEOUT_S
    while time.monotonic() < deadline:
        record = store.load_run(pipeline_path)
        identity = (record.get("worker") or {}).get("identity")
        if identity is not None and identity != baseline_identity:
            return "confirmed"
        if record.get("status") != baseline_status:
            return "confirmed"
        time.sleep(_HANDSHAKE_POLL_S)
    return "not_confirmed"


# ---------------------------------------------------------------------------
# build_handlers: 工程handler一式
# ---------------------------------------------------------------------------

def build_handlers() -> dict:
    """`engine.run_engine`へ渡すhandler一式（キーはhandlerキー。stage_idではない）。"""
    return {
        "prepare_input": _handle_prepare_input,
        "upstream": _handle_upstream,
        "validate_outputs": _handle_validate_outputs,
        "receipt": _handle_receipt,
    }


def _ok(warnings: list | None = None, **extra) -> dict:
    return {"status": "succeeded", "result_refs": [], "warnings": list(warnings or []),
            "error": None, **extra}


def _pipeline_relative(path: Path, pipeline_root: Path) -> str:
    """pipeline_root 相対（記録に残すパスの規約）。外を指すなら絶対のまま。"""
    try:
        return str(Path(path).resolve().relative_to(Path(pipeline_root).resolve())).replace("\\", "/")
    except ValueError:
        return str(path)


# ---------- prepare_input ----------

def _handle_prepare_input(context: dict) -> dict:
    """単位の入力計画（`unit_state["inputs"]`＝`inspect_inputs`の出力）を
    `<pipeline_root>/<極性>/input/` へ実配置する。

    `rerun_upstream=True`がこのstageをpendingへ戻した場合は、既存の配置済みファイルと
    突き合わせて再配置する（`stage_inputs`自身の冪等性）。
    """
    unit_root = context["unit_root"]
    plan = store.absolutize_unit_inputs(context["unit_state"]["inputs"], unit_root)
    snapshot = inputs_mod.stage_inputs(plan, unit_root)
    snapshot = store.relativize_unit_inputs(snapshot, unit_root)
    warnings = [{"code": "INPUT_UNVERIFIED", "message": note}
                for note in plan.get("unverified", [])]
    return _ok(warnings, unit_updates={"inputs": snapshot})


# ---------- upstream ----------

def _handle_upstream(context: dict) -> dict:
    """`execution.supervise`を直接呼ぶ（Console用workerを二重起動しない）。

    `console_job_path`は`analysis-job.json`そのものへの、pipeline_root 相対のパスとして
    記録する（`run_dir = job_path.parent` の規約）。

    **run_dirはattemptごとに分ける**（`<極性>/console/attempt-NNNN/`。spec §9.3
    「Consoleの再試行だけは`rerun_upstream=true`の明示を必要とし、新しいjob/attemptを
    作る」）。固定パスにすると、再実行が前回の終了証跡・ログ・実行前スナップショットを
    上書きし、timeoutで打ち切った事実が後から証明できなくなる。stageの`attempt`は
    `engine.mark_stage_running`が単調に増やすので、これが「何回目のConsole実行か」になる。

    **機械全体で Console は 1 本**（B8-T66）。Console を起こす前に `machine_slot.console_slot`
    で順番を取る。待つ間は `context["report_waiting"]` で工程の `waiting` に出し、取消が
    来たら `CONSOLE_WAIT_CANCELLED`（Console は起こしていない）。順番が来たら commit の空きを
    測り、下限を下回れば警告 `LOW_COMMIT_MEMORY`（止めない）。完了しなかったら
    `failure_diagnosis` の見立て（資源不足・壊れた入力・ログに名前の出た入力）を
    `details.diagnosis` と `details.cause` に載せる。
    """
    pipeline_root = context["pipeline_root"]
    cancel_path = engine.cancel_request_path(pipeline_root)
    report_waiting = context.get("report_waiting") or (lambda _waiting: None)
    waited_notice: list[bool] = []

    def _on_wait() -> None:
        waited_notice.append(True)
        waiting = {"reason": "console_slot", "since": _now_iso(),
                   "message": ("この機械では MS-DIAL Console を同時に 1 本だけ回す。"
                               "ほかの run の Console が終わるのを待っている。")}
        holder = machine_slot.read_owner()
        if holder:
            waiting["holder"] = {key: holder.get(key)
                                 for key in ("pipeline_id", "unit", "since") if holder.get(key)}
        report_waiting(waiting)

    owner = {"pipeline_id": context["pipeline_id"], "unit": context["unit"],
             "pipeline_path": str(pipeline_root)}
    try:
        with machine_slot.console_slot(owner=owner, on_wait=_on_wait,
                                       should_abort=cancel_path.exists) as waited_s:
            if waited_notice:
                report_waiting(None)
            return _run_console_unit(context, cancel_path=cancel_path,
                                     waited_s=waited_s if waited_notice else None)
    except DomainError as exc:
        if exc.code != "LOCK_WAIT_ABORTED":
            raise
        return {"status": "failed", "result_refs": [], "warnings": [],
                "error": {"code": CONSOLE_WAIT_CANCELLED,
                          "message": ("ほかの run の MS-DIAL Console が終わるのを待っている間に取消を受けた。"
                                      "この単位の Console は起こしていない。"),
                          "details": {"unit": context["unit"]}}}


#: シートがあるのにフォルダを `-i` に渡した理由（工程の警告 `CONSOLE_INPUT_FOLDER` の文面）。
_CONSOLE_INPUT_FOLDER_REASONS = {
    "manifest_unreadable": ("実験情報シートを Console の起動時に読めなかったので、`-i` にフォルダを渡した"
                            "（各ファイルが別の群になり `N percent detected in one group` は効かない）。"),
    "path_not_csv_safe": ("raw のパスに ASCII でない文字か `,` があり、Console の CSV で渡せないので、"
                          "`-i` にフォルダを渡した（各ファイルが別の群になり `N percent detected in one group` は効かない）。"),
}


def _console_input(manifest_path: Path | None, dataset_root: Path,
                   raw_paths: list[Path], method_path: Path) -> dict:
    """Console の `-i` を決める: 実験情報シートがあれば試料の表（CSV）を解析フォルダに書き、無ければフォルダ。

    フォルダを渡すと Console は各ファイルに別の群を振る（`console.input_csv`）。シートは run の中の写し
    （`inputs.unit_manifest_path`）で、行は受領（`receipt._samples`）と同じく解析フォルダを基準に解す。CSV には全 raw を `raw_paths`（`list_raw_inputs`）の順に書く（`include` は
    見ない）。戻り値は監視入力と run の記録の `upstream.console_input` に入る:
    `{"form": "csv", "path", "sha256", "manifest_sha256", "n_files", "classes", "file_types",
    "acquisition_type", "analytical_order_source", "batch_order"?}` か `{"form": "folder", "reason", ...}`。
    """
    path = manifest_path
    if path is None:
        return {"form": "folder", "reason": "no_manifest"}
    try:
        content = path.read_bytes()
        rows = parse_manifest(path, source_root=dataset_root,
                              expected_sources=[p.name for p in raw_paths], content=content)
    except (DomainError, OSError, ValueError) as exc:
        return {"form": "folder", "reason": "manifest_unreadable",
                "error_code": getattr(exc, "code", type(exc).__name__)}
    unsafe = console_input_csv.unsafe_names(raw_paths)
    if unsafe:
        return {"form": "folder", "reason": "path_not_csv_safe", "files": unsafe[:5]}
    acquisition = console_input_csv.acquisition_type(method_file_mod.read_method_keys(method_path))
    csv_rows, summary = console_input_csv.build_rows(raw_paths, rows, acquisition=acquisition)
    csv_path = dataset_root / console_input_csv.CSV_FILENAME
    digest = console_input_csv.write_csv(csv_path, csv_rows)
    return {"form": "csv", "path": str(csv_path), "sha256": digest,
            "manifest_sha256": hashlib.sha256(content).hexdigest(), **summary}


def _run_console_unit(context: dict, *, cancel_path: Path, waited_s: float | None) -> dict:
    """機械全体の Console の順番を取った後の `upstream` の本体（`_handle_upstream`）。"""
    pipeline_root = context["pipeline_root"]
    unit_root = context["unit_root"]
    request = context["unit_request"]
    inputs_snapshot = store.absolutize_unit_inputs(context["unit_state"]["inputs"], unit_root)
    run_dir = store.console_attempt_dir(unit_root, context.get("attempt"))
    run_dir.mkdir(parents=True, exist_ok=True)
    job_path = run_dir / job_manager.JOB_FILENAME
    dataset_root = unit_root / _INPUT_SUBDIR

    if not job_path.is_file():
        method_rel = inputs_snapshot["method"].get("effective_relative_path")
        method_abs = ((unit_root / method_rel) if method_rel
                      else Path(inputs_snapshot["method"]["source_path"]))
        raw_paths = [p.resolve() for p in job_manager.list_raw_inputs(dataset_root)]
        manifest_path = inputs_mod.unit_manifest_path(
            inputs_snapshot, raw_root=inputs_snapshot.get("source_root"), unit_request=request)
        console_input = _console_input(manifest_path, dataset_root, raw_paths, method_abs)
        now = _now_iso()
        job = AnalysisJob(
            schema=SCHEMA_VERSION, job_id=f"pipeline_{context['pipeline_id']}_{context['unit']}",
            status="planned", created_at=now, updated_at=now,
            dataset_root=str(dataset_root),
            input_count=job_manager.count_raw_inputs(dataset_root),
            software_name="MS-DIAL", software_version="", execution_mode="console",
            method_file=str(method_abs), omics="lipidomics",
            polarity=inputs_snapshot["polarity"]["value"], measure=request.get("measure"),
            run_dir=str(run_dir), save_project=request["save_project"],
            timeout_s=request["timeout_s"],
        )
        job.save(job_path)
        console_execution.write_supervision_inputs(run_dir, {
            "raw_inventory": [str(p) for p in raw_paths],
            "method_sha256": inputs_snapshot["method"].get("effective_sha256"),
            "exe_path": inputs_snapshot["exe"]["path"],
            "exe_sha256": inputs_snapshot["exe"].get("sha256"),
            "console_input": console_input,
        })

    memory, commit_warning = machine_slot.check_commit_memory()
    supervised = console_execution.supervise(job_path, cancel_path=cancel_path)
    job = job_manager.load_job(job_path)

    upstream_update = {
        "console_job_path": _pipeline_relative(job_path, pipeline_root),
        "execution_id": supervised.get("execution_id"),
        "verification": {"status": job.status, "termination": supervised.get("termination"),
                         "exit_code": supervised.get("exit_code")},
    }
    # この attempt の Console に渡した `-i` の形（監視入力に固定したもの）。これを書く前の run には無い。
    console_input = (console_execution.read_supervision_state(run_dir).get("inputs") or {}).get(
        "console_input")
    if isinstance(console_input, dict):
        upstream_update["console_input"] = (
            {**console_input, "path": _pipeline_relative(Path(console_input["path"]), pipeline_root)}
            if console_input.get("path") else dict(console_input))
    if memory is not None:
        upstream_update["memory_before"] = memory
    if waited_s is not None:
        upstream_update["console_slot_waited_s"] = round(waited_s, 1)
    warnings = [commit_warning] if commit_warning else []
    if isinstance(console_input, dict) and console_input.get("reason") not in (None, "no_manifest"):
        warnings.append({"code": "CONSOLE_INPUT_FOLDER",
                         "message": _CONSOLE_INPUT_FOLDER_REASONS.get(
                             console_input["reason"], console_input["reason"])})
    warnings += [{"code": "CONSOLE_WARNING", "message": w} for w in job.warnings[:5]]

    if job.status == "completed":
        return _ok(warnings, unit_updates={"upstream": upstream_update})

    message = job.error or (
        f"MS-DIAL Consoleの実行が完了しませんでした"
        f"（termination={supervised.get('termination')}）。")
    details = {"termination": supervised.get("termination"),
               "exit_code": supervised.get("exit_code"),
               "unit": context["unit"]}
    if supervised.get("termination") in {"exited", "worker_lost"}:
        diagnosis = failure_diagnosis.diagnose_failure(
            run_dir / console_execution.CONSOLE_LOG_FILENAME,
            exit_code=supervised.get("exit_code"),
            raw_paths=job_manager.list_raw_inputs(dataset_root))
        if diagnosis:
            details["diagnosis"] = diagnosis
            if diagnosis.get("cause"):
                details["cause"] = diagnosis["cause"]
                message = f"{message} {diagnosis['message']}"
    return {"status": "failed", "result_refs": [], "warnings": warnings,
            "error": {"code": "MSDIAL_EXECUTION_FAILED", "message": message,
                      "details": details},
            "unit_updates": {"upstream": upstream_update}}


# ---------- validate_outputs ----------

def _find_gui_project(run_dir: Path) -> Path | None:
    candidates = sorted(run_dir.rglob("*.mdproject"))
    return candidates[0] if candidates else None


def _matching_alignment(gate, input_dir: Path) -> tuple[dict | None, dict | None]:
    """解析フォルダ（`<極性>/input/`）の `.arf` のうち、正準 mzTab-M と同じアラインメントだと
    確かめられたものがちょうど 1 本あれば `{"arf", "arf2"}`（名前）を返す。

    選び方は `dataset/opening` と同じ（`mztab.evidence.first_matching_arfs`）: まずこの
    attempt のジョブが集めた `peak_matrix_source`、どれも通らなければ解析フォルダのバッチを
    新しい順に 1 本ずつ。照合は `matching_arfs`（特徴数・m/z・試料名）。`rerun_upstream` の
    やり直しで前の attempt のバッチが残っていても、それを 2 本目に数えない。
    合わなければ (None, 警告)。
    """
    details: dict = {"analysis_dir": f"{input_dir.parent.name}/{input_dir.name}"}

    axes: list = []

    def verify(paths):
        # 照合の軸（特徴の m/z・試料名）は mzTab-M を 1 回だけ読んで使い回す（フォールバックの
        # バッチごとに呼ばれるので、毎回読むとバッチの数だけ同じ mzTab-M を解析する）。
        if not axes:
            state, _parsed = mztab_loading.read_mztab_parsed(gate.mztab_path)
            axes.extend(mztab_evidence.join_axes(state))
        return mztab_evidence.matching_arfs(paths, feature_mz=axes[0], sample_names=axes[1])

    try:
        passed, rejected, _scan, candidates = mztab_evidence.first_matching_arfs(
            gate.mztab_path, mztab_loading.job_artifact_paths(gate.job), verify,
            alignment_files.batch_arfs_newest_first(input_dir))
    except DomainError as exc:
        return None, {"code": "ANALYSIS_FOLDER_UNMATCHED",
                      "message": f"解析フォルダの .arf を mzTab-M と照合できませんでした"
                                 f"（{exc.code}）。mzTab-M（source=\"mztab\"）なら読めます。",
                      "details": {**details, "error_code": exc.code}}
    details["candidates"] = [p.name for p in candidates]
    if len(passed) == 1:
        # 同じバッチの `.arf2`（`<stem>_PeakProperties.arf` → `<stem>.arf2`。開く側と同じ規則）。
        try:
            arf2 = alignment_files.select_alignment(passed[0]).arf2.name
        except DomainError:
            arf2 = None
        return {"arf": passed[0].name, "arf2": arf2}, None
    if not candidates:
        return None, {"code": "ANALYSIS_FOLDER_UNMATCHED",
                      "message": "解析フォルダに MS-DIAL のアラインメント（.arf）がありません。"
                                 "mzTab-M（source=\"mztab\"）なら読めます。",
                      "details": details}
    reason = ("複数あります: " + ", ".join(p.name for p in passed)) if passed else "ありません"
    return None, {"code": "ANALYSIS_FOLDER_UNMATCHED",
                  "message": f"mzTab-M と同じアラインメントだと確かめられた .arf が{reason}。"
                             "mzTab-M（source=\"mztab\"）なら読めます。",
                  "details": {**details, "matching": [p.name for p in passed],
                              "rejected": rejected}}


def _handle_validate_outputs(context: dict) -> dict:
    """Console の出力を確かめる: 正準 mzTab-M（ジョブの門）・解析フォルダの `.arf`・
    `save_project` なら GUI project（`*.mdproject`）。

    mzTab-M が無い・ジョブが完了していないなら失敗（その単位は読めない）。解析フォルダの
    `.arf` が mzTab-M と合わないのは失敗にしない（警告 `ANALYSIS_FOLDER_UNMATCHED`。
    `source="mztab"` なら読めるので、run は `partial`）。
    """
    pipeline_root = context["pipeline_root"]
    unit_root = context["unit_root"]
    job_rel = (context["unit_state"].get("upstream") or {}).get("console_job_path")
    if not job_rel:
        raise DomainError("PIPELINE_RUN_INVALID", "upstream の記録（console_job_path）がありません。",
                          {"unit": context["unit"]})
    job_path = pipeline_root / job_rel
    gate = mztab_loading.job_gate(job_path, allow_incomplete=False)

    warnings: list[dict] = []
    result_refs: list[dict] = []
    alignment, warning = _matching_alignment(gate, unit_root / _INPUT_SUBDIR)
    if warning is not None:
        warnings.append(warning)

    gui_project = None
    if context["unit_request"].get("save_project"):
        project_path = _find_gui_project(job_path.parent)
        if project_path is None:
            warnings.append({"code": "GUI_PROJECT_UNAVAILABLE",
                             "message": "save_project=trueですがGUIプロジェクト(.mdproject)が"
                                        "見つかりません。"})
        else:
            ref = receipt_mod.persist_result(pipeline_root, {
                "output_name": f"gui_project:{context['unit']}", "kind": "gui_project",
                "result_id": f"res_gui_project_{context['pipeline_id']}_{context['unit']}",
                "path": str(project_path),
            })
            result_refs.append(ref)
            gui_project = ref["relative_path"]

    outputs = {"mztab": _pipeline_relative(gate.mztab_path, pipeline_root),
               "alignment": alignment, "gui_project": gui_project}
    return {"status": "succeeded", "result_refs": result_refs, "warnings": warnings,
            "error": None, "unit_updates": {"outputs": outputs}}


# ---------- receipt ----------

def _handle_receipt(context: dict) -> dict:
    """受領（`results/receipt.json`）を書いて登録する。受領の警告は工程の警告にする。"""
    pipeline_root = context["pipeline_root"]
    record = store.load_run(pipeline_root)
    receipt, ref = receipt_mod.write_receipt(record, pipeline_root)
    warnings = [{"code": w["code"], "message": w["message"]}
                for w in receipt.get("warnings") or []]
    return {"status": "succeeded", "result_refs": [ref], "warnings": warnings, "error": None}
