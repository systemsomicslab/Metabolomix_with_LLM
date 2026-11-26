"""受領（`results/receipt.json`、`lipidmix.pipeline-receipt.v1`）と成果物の登録（plan 2026-11-09）。

pipeline は上流（Console → mzTab-M → 解析フォルダ）までを回し、最後の `receipt` 工程で
「極性ごとに、どの解析フォルダが・どの条件で・どれだけ確かめられて出来たか」を 1 つの
JSON に残す。続きは対話の側で `load_dataset(pipeline_path=…, polarity=…)` から。

- `build_receipt(record, pipeline_root)`: run の記録から受領を組み立てる（書かない）。
- `write_receipt(record, pipeline_root)`: 組み立てて書き、成果物として登録した ref を返す。
- `read_receipt(pipeline_root, record)`: 今の受領を、登録した hash と照合してから読む。
- `persist_result`: 書き終えた成果物（または、この場で書く数値結果）を ref にする。

研究室の参照ライブラリ（MSP・`[library] lbm` の LBM）は、ファイル名と sha256 と出どころ
だけを示す（run の記録の `inputs` は絶対パスのまま）。

受領の中のパスの基点は欄ごとに違う:

- 解析フォルダ・照合した `.arf` / `.arf2`・mzTab-M など pipeline が作ったものは
  `pipeline_root` 相対。
- `units.<極性>.samples.manifest.path`（実験情報シート）は利用者のデータ側にあるので
  **`dataset_root`（run の `identity.source_root`）相対**。その外にあるシートは絶対パスで書く。
- `next` は実際のパスを持たず、`<pipeline_path>`（`PIPELINE_PATH_PLACEHOLDER`）という
  置き場所の印を入れて書く。`pipeline_status`（`recovery._receipt_summary`）が読むときに
  その run の実際のパスで埋める（受領そのものは書き換えない）。

**sessionを一切importしない**（`tests/test_pipeline_engine.py` の AST の検査）。
"""
from __future__ import annotations

import hashlib
import json
import math
import os
from datetime import datetime, timezone
from pathlib import Path

from metabolomix.analysis.sample_manifest import parse_manifest
from metabolomix.console import job_manager
from metabolomix.console import method_file as method_file_mod
from metabolomix.core.atomic_io import DomainError, atomic_write_json
from metabolomix.core.version import build_stamp
from metabolomix.pipeline import inputs as inputs_mod
from metabolomix.pipeline import request as request_mod
from metabolomix.pipeline import store

__all__ = [
    "unit_method_params",
    "PIPELINE_PATH_PLACEHOLDER",
    "RECEIPT_OUTPUT_NAME",
    "RECEIPT_RELATIVE_PATH",
    "RECEIPT_SCHEMA",
    "build_receipt",
    "persist_result",
    "read_receipt",
    "stage_error_summary",
    "write_receipt",
]

RECEIPT_SCHEMA = "lipidmix.pipeline-receipt.v1"
RECEIPT_RELATIVE_PATH = "results/receipt.json"
RECEIPT_OUTPUT_NAME = "receipt"
#: 受領の `next` の中で、run の場所を指す置き場（読む側が実際のパスで埋める）。
PIPELINE_PATH_PLACEHOLDER = "<pipeline_path>"

_INPUT_SUBDIR = "input"


def _now_iso() -> str:
    return datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds")


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


#: 工程の誤りの要約（`stage_error_summary`）に載せる文面の上限（字）と、疑わしいファイルの上限。
_MAX_ERROR_MESSAGE_CHARS = 600
_MAX_SUSPECT_FILES = 10


def stage_error_summary(error: dict) -> dict:
    """失敗した工程の誤りの短い要約: `{"code", "message", "cause"?, "suspect_files"?}`。

    `pipeline_status` の `errors`（`recovery.read_status`）と受領の単位の `error` が使う。
    Console が完了しなかったときの見立て（`MSDIAL_EXECUTION_FAILED` の `details.cause` と
    `details.diagnosis.suspect_files`）と、配置の工程で切れた計測ファイル（`PIPELINE_INPUT_INVALID`
    の `details.files`）を `cause` / `suspect_files`（`[{"name", "reason"}]`。ファイル名だけ）に
    そろえる。ログの行（`details.diagnosis.log_lines`）は載せない（`include_details=True` の
    記録にある）。
    """
    details = error.get("details") if isinstance(error.get("details"), dict) else {}
    message = error.get("message")
    if isinstance(message, str) and len(message) > _MAX_ERROR_MESSAGE_CHARS:
        message = message[:_MAX_ERROR_MESSAGE_CHARS] + "…"
    out: dict = {"code": error.get("code"), "message": message}
    if details.get("cause"):
        out["cause"] = details["cause"]
    diagnosis = details.get("diagnosis") if isinstance(details.get("diagnosis"), dict) else {}
    suspects = diagnosis.get("suspect_files") or []
    total = 0
    if not suspects and error.get("code") == "PIPELINE_INPUT_INVALID":
        suspects = details.get("files") or []
        total = details.get("n_files") if isinstance(details.get("n_files"), int) else 0
    suspects = [{"name": entry.get("name"), "reason": entry.get("reason")}
                for entry in suspects if isinstance(entry, dict) and entry.get("name")]
    if suspects:
        out["suspect_files"] = suspects[:_MAX_SUSPECT_FILES]
        total = max(total, len(suspects))
        if total > _MAX_SUSPECT_FILES:
            out["n_suspect_files"] = total
    return out


# ---------- 成果物の登録 ----------

def _sanitize_nonfinite(value, *, reasons: list, path_prefix: str = ""):
    """非有限float（NaN/Infinity）をnullへ変換し、理由をreasonsへ記録する。

    `json.dump(..., allow_nan=False)`（`atomic_write_json`の既定）は非有限floatに
    出会うと例外で落ちる。呼ぶ前にここで潰す（pickleは使わない）。
    """
    if isinstance(value, bool):
        return value
    if isinstance(value, float):
        if math.isfinite(value):
            return value
        reason = "nan" if math.isnan(value) else ("inf" if value > 0 else "-inf")
        reasons.append({"path": path_prefix or "$", "reason": reason})
        return None
    if isinstance(value, dict):
        return {k: _sanitize_nonfinite(v, reasons=reasons,
                                       path_prefix=f"{path_prefix}.{k}" if path_prefix else str(k))
                for k, v in value.items()}
    if isinstance(value, list):
        return [_sanitize_nonfinite(v, reasons=reasons, path_prefix=f"{path_prefix}[{i}]")
                for i, v in enumerate(value)]
    return value


def _result_path_for(pipeline_root: Path, relative: str, payload: dict) -> Path:
    """`relative` へ書く。既存と内容が違うなら内容 hash を足した別名を返す。

    既存が無い、または既存の中身が完全に同じなら `relative` をそのまま使う。
    別名は `<stem>__<先頭8桁>.json` で、同じ内容なら同じ名前に落ちる（決定論的）。
    """
    path = pipeline_root / relative
    # 直列化は atomic_write_json と同一にする（ensure_ascii=False・区切り詰め・
    # allow_nan=False）。ここがずれると、同じ内容でも別名に落ちて冪等でなくなる。
    encoded = json.dumps(payload, ensure_ascii=False,
                         separators=(",", ":"), allow_nan=False).encode("utf-8")
    if not path.is_file():
        return path
    if path.read_bytes() == encoded:
        return path
    digest = hashlib.sha256(encoded).hexdigest()[:8]
    return path.with_name(f"{path.stem}__{digest}{path.suffix}")


def persist_result(pipeline_root, result: dict) -> dict:
    """成果物への参照(ref)を確定する。

    `result` は次のいずれかの形:

    - 既に書き終えたファイルを登録するだけ:
      ``{"output_name", "kind", "result_id", "path", parent_ids?, request_revision?}``。
      hashを計算し、pipeline_root相対へ書き換えるだけで、ファイルには書き込まない。
    - この場でJSONとして書く数値結果:
      ``{"output_name", "kind", "result_id", "data", relative_path?, parent_ids?,
      request_revision?}``。非有限値はnull+理由へ変換してから書く。

    戻り値は `output_name/result_id/kind/relative_path/hash/parent_ids/request_revision`
    を持つref（`store.verify_result_refs` がそのまま検証できる形）。
    """
    pipeline_root = Path(pipeline_root)
    output_name = result["output_name"]
    kind = result["kind"]
    result_id = result["result_id"]
    nonfinite_reasons: list = []

    if "path" in result:
        path = Path(result["path"])
        if not path.is_absolute():
            path = pipeline_root / path
        if not path.is_file():
            raise DomainError(
                "OUTPUT_ARTIFACT_MISSING",
                f"登録しようとした成果物ファイルがありません: {path}",
                {"path": str(path)})
    elif "data" in result:
        relative = result.get("relative_path") or f"results/{result_id}.json"
        sanitized = _sanitize_nonfinite(result["data"], reasons=nonfinite_reasons)
        payload = {
            "schema": "pipeline-result-data.v1",
            "kind": kind,
            "data": sanitized,
            "nonfinite_reasons": nonfinite_reasons,
        }
        # 既に記録された ref の (relative_path, hash) は検証可能なまま残す。内容が
        # 変わったときだけ別名へ逃がす——内容が同じ再実行ではファイルを増やさない。
        path = _result_path_for(pipeline_root, relative, payload)
        atomic_write_json(path, payload)
    else:
        raise DomainError(
            "OUTPUT_RESULT_INVALID",
            "resultには書き込み済みファイルのpath、またはこの場で書くdataの"
            "いずれかが必要です。",
            {"keys": sorted(result)})

    try:
        relative_path = str(path.resolve().relative_to(pipeline_root.resolve()))
    except ValueError as exc:
        raise DomainError(
            "OUTPUT_OUTSIDE_PIPELINE_ROOT",
            f"成果物がpipeline_root外にあります: {path}",
            {"path": str(path), "pipeline_root": str(pipeline_root)}) from exc
    relative_path = relative_path.replace(os.sep, "/")

    ref = {
        "output_name": output_name,
        "result_id": result_id,
        "kind": kind,
        "relative_path": relative_path,
        "hash": _sha256_file(path),
        "parent_ids": list(result.get("parent_ids") or []),
        "request_revision": result.get("request_revision"),
    }
    if nonfinite_reasons:
        ref["nonfinite_reasons"] = nonfinite_reasons
    return ref


# ---------- 受領の組み立て ----------

def _file_name(path: str | None) -> str | None:
    return Path(path).name if path else None


def _relative_to(path: Path, root: Path) -> str | None:
    try:
        return str(Path(path).resolve().relative_to(Path(root).resolve())).replace(os.sep, "/")
    except (OSError, ValueError):
        return None


def _load_request(pipeline_root: Path, record: dict) -> dict | None:
    saved = (record.get("request") or {}).get("saved_path")
    if not saved:
        return None
    try:
        return json.loads((Path(pipeline_root) / saved).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _library(inputs: dict) -> dict:
    """ライブラリの欄（研究室の資産はファイル名と sha256 と出どころだけ）。"""
    msp = inputs.get("msp") or {}
    lbm = inputs.get("lbm") or {}
    msp_out = None
    if msp.get("sha256"):
        msp_out = {"file": msp.get("file") or _file_name(msp.get("path")),
                   "sha256": msp.get("sha256"), "source": msp.get("source")}
    lbm_out = None
    if lbm.get("path") or lbm.get("sha256"):
        lbm_out = {"file": lbm.get("file") or _file_name(lbm.get("path")),
                   "sha256": lbm.get("sha256"), "source": lbm.get("source")}
    return {"mode": inputs.get("library_mode", "auto"), "msp": msp_out, "lbm": lbm_out}


def _samples(pipeline_root: Path, record: dict, request: dict | None, polarity: str,
             unit_root: Path, warnings: list[dict]) -> dict:
    """試料の欄。今の実験情報シートを、Console が読んだ raw の一覧で解して載せる。"""
    input_dir = unit_root / _INPUT_SUBDIR
    raw_names = ([p.name for p in job_manager.list_raw_inputs(input_dir)]
                 if input_dir.is_dir() else [])
    out = {"manifest": None, "rows": None, "n_raw": len(raw_names)}
    if request is None:
        return out
    dataset_root = Path(record["identity"]["source_root"])
    try:
        index = request_mod.unit_index(request, polarity)
    except DomainError:
        return out
    unit_req = request_mod.unit_request(request, index, dataset_root)
    raw_root = request_mod.unit_source_root(dataset_root, request["units"][index])
    unit_inputs = store.absolutize_unit_inputs(
        ((record.get("units") or {}).get(polarity) or {}).get("inputs") or {}, unit_root)
    manifest_path = inputs_mod.unit_manifest_path(unit_inputs, raw_root=raw_root, unit_request=unit_req)
    if manifest_path is None:
        return out
    try:
        digest = _sha256_file(manifest_path)
    except OSError:
        digest = None
    if "sample_manifest" in unit_inputs:
        # run の中の写し（r2 の 11）。場所は run の相対、`name` は元の名前。
        out["manifest"] = {"path": _relative_to(manifest_path, pipeline_root) or manifest_path.name,
                           "name": (unit_inputs.get("sample_manifest") or {}).get("name"),
                           "sha256": digest}
    else:
        out["manifest"] = {"path": _relative_to(manifest_path, dataset_root) or str(manifest_path),
                           "sha256": digest}
    if not manifest_path.is_file():
        warnings.append({"code": "SAMPLE_MANIFEST_INVALID", "unit": polarity,
                         "message": f"実験情報シートが受領の時点で見つかりません: "
                                    f"{out['manifest']['path']}"})
        return out
    try:
        rows = parse_manifest(manifest_path, source_root=input_dir, expected_sources=raw_names)
    except DomainError as exc:
        warnings.append({"code": "SAMPLE_MANIFEST_INVALID", "unit": polarity,
                         "message": f"実験情報シートを受領の時点で読めませんでした（{exc.code}）: "
                                    f"{exc.message}"})
        return out
    for row in rows:
        if isinstance(row.get("source_file"), str):
            row["source_file"] = (_relative_to(Path(row["source_file"]), pipeline_root)
                                  or row["source_file"])
    out["rows"] = rows
    return out


def unit_method_params(unit_root: Path, inputs: dict, upstream: dict | None = None) -> dict | None:
    """単位が Console に渡した実効メソッドの、結果を大きく変えるキーの値。

    `key_params` は実効メソッドの値（`method_file.KEY_PARAM_KEYS`）、`undeclared` は宣言の無い
    （Console の既定で走る）キー、`overrides` は要求の `method_overrides` が変えたキー
    （`{"from": 原本の値か null, "to": 値}`）。実効メソッドをまだ書いていない・読めない単位は None。
    受領を書く前の run（古い run を含む）でも、実効メソッドのファイルから読み直せる。
    `upstream`（run の記録の単位の `upstream`）が `-i` の形を持てば `console_input`（`"csv"`＝試料の表で
    群を渡した / `"folder"`＝各ファイルが別の群）。それを記録する前の run には無い。
    """
    method = (inputs or {}).get("method") or {}
    rel = method.get("effective_relative_path")
    path = Path(unit_root) / rel if rel else None
    # `read_method_keys` は無いファイルを空の辞書で返す。それを「全部未宣言」と見せない。
    if path is None or not path.is_file():
        return None
    try:
        keys = method_file_mod.read_method_keys(path)
    except OSError:
        return None
    out = {"key_params": method_file_mod.extract_key_params(keys),
           "undeclared": method_file_mod.undeclared_key_params(keys)}
    if method.get("user_overrides"):
        out["overrides"] = method["user_overrides"]
    form = ((upstream or {}).get("console_input") or {}).get("form")
    if form:
        out["console_input"] = form
    return out


def _console_input_warning(polarity: str, console_input: dict | None, samples: dict) -> dict | None:
    """Console に渡した試料の表が、今の実験情報シートと違う版から作られたなら警告する。"""
    if not console_input:
        return None
    if console_input.get("form") != "csv" and console_input.get("reason") != "no_manifest":
        return None
    current = (samples.get("manifest") or {}).get("sha256")
    if current == console_input.get("manifest_sha256"):
        return None
    return {"code": "CONSOLE_INPUT_MANIFEST_CHANGED", "unit": polarity,
            "message": ("実行時の Console 入力と現在の実験情報シートが異なる。訂正後の群・種類で"
                        "絞り込みを再計算するには、訂正後のシートを指定し、request_id を省いて"
                        " pipeline_run を呼ぶ。成功済みの極性は pipeline_resume で再計算されない。")}


def _unit_receipt(pipeline_root: Path, record: dict, request: dict | None,
                  polarity: str, unit: dict, warnings: list[dict]) -> dict:
    status = store.unit_status(record, polarity)
    unit_root_rel = unit.get("unit_root") or polarity
    unit_root = pipeline_root / unit_root_rel
    inputs = unit.get("inputs") or {}
    upstream = unit.get("upstream") or {}
    outputs = unit.get("outputs") or {}
    method = inputs.get("method") or {}
    exe = inputs.get("exe") or {}
    job_rel = upstream.get("console_job_path")
    verification = upstream.get("verification") or {}

    stages = record.get("stages") or {}
    stage_warnings: list[dict] = []
    error = None
    for handler in store.UNIT_HANDLERS:
        sid = store.unit_stage_id(handler, polarity)
        stage = stages.get(sid) or {}
        for w in stage.get("warnings") or []:
            stage_warnings.append({"code": w.get("code"), "stage_id": sid,
                                   "message": w.get("message")})
        if error is None and stage.get("status") in ("failed", "cancelled") and stage.get("error"):
            error = {**stage_error_summary(stage["error"]), "stage_id": sid}

    samples = _samples(pipeline_root, record, request, polarity, unit_root, warnings)
    console_input = upstream.get("console_input")
    stale = _console_input_warning(polarity, console_input, samples)
    if stale is not None:
        warnings.append(stale)

    return {
        "status": {"validated": "validated", "failed": "failed"}.get(status, "not_run"),
        "raw_dir": unit.get("raw_dir") or ".",
        "analysis_dir": f"{unit_root_rel}/{_INPUT_SUBDIR}",
        "console_job": job_rel,
        "mztab": outputs.get("mztab"),
        "alignment": outputs.get("alignment"),
        "method": {"file": _file_name(method.get("source_path")),
                   "sha256": method.get("sha256"),
                   "effective_sha256": method.get("effective_sha256"),
                   **(unit_method_params(unit_root, inputs, upstream) or {})},
        "library": _library(inputs),
        # Console の版は欄に置かない: ジョブ（analysis-job.json）は版を記録しないので、
        # 置けばいつも null になる。実行体は名前と sha256 で特定する。
        # `input` は `-i` の形（run の記録の `upstream.console_input`。それを記録する前の run は null）。
        "console": {"exe_file": _file_name(exe.get("path")), "exe_sha256": exe.get("sha256"),
                    "input": console_input},
        "alignment_reference": inputs.get("alignment_reference"),
        "samples": samples,
        "validation": {"job_status": verification.get("status"),
                       "termination": verification.get("termination"),
                       "exit_code": verification.get("exit_code"),
                       "gui_project": outputs.get("gui_project"),
                       "warnings": stage_warnings},
        "error": error,
    }


def _next_call(units: dict[str, dict]) -> str | None:
    """検証を通った単位を開く、そのまま動く呼び出し（無ければ None）。

    解析フォルダが mzTab-M と合わなかった単位（`alignment: null`。警告
    `ANALYSIS_FOLDER_UNMATCHED`）は、既定の `source`（解析フォルダ）では
    `ALIGNMENT_NOT_FOUND` / `ALIGNMENT_AMBIGUOUS` で止まるので、`source="mztab"` の呼び出しを
    別に示す。2 つの呼び出しは ` / ` で並べる。
    """
    folder = [p for p, u in units.items() if u["status"] == "validated" and u.get("alignment")]
    mztab = [p for p, u in units.items()
             if u["status"] == "validated" and not u.get("alignment")]
    calls = []
    for polarities, extra in ((folder, ""), (mztab, ', source="mztab"')):
        if polarities:
            choice = " または ".join(f'"{p}"' for p in polarities)
            calls.append(f'load_dataset(pipeline_path="{PIPELINE_PATH_PLACEHOLDER}", '
                         f'polarity={choice}{extra})')
    return " / ".join(calls) or None


def build_receipt(record: dict, pipeline_root) -> dict:
    """run の記録から受領を組み立てる（ファイルには書かない）。

    単位の順は run の単位の順（要求の順）。`warnings` は受領の時点で見つかった問題
    （事前検査の後に書き換えられて読めなくなった実験情報シートなど）。
    """
    pipeline_root = Path(pipeline_root)
    request = _load_request(pipeline_root, record)
    warnings: list[dict] = []
    units = {polarity: _unit_receipt(pipeline_root, record, request, polarity, unit, warnings)
             for polarity, unit in store.run_units(record).items()}
    return {
        "schema": RECEIPT_SCHEMA,
        "pipeline_id": (record.get("identity") or {}).get("pipeline_id"),
        "created_at": _now_iso(),
        "request_revision": (record.get("request") or {}).get("revision"),
        # 受領を書いた worker の版と、run を作ったサーバの版（`version.build_stamp`）。
        "code_version": {"receipt": build_stamp(),
                         "created_by": (record.get("identity") or {}).get("created_by")},
        "units": units,
        "warnings": warnings,
        "next": _next_call(units),
    }


def _absolute_rows(pipeline_root: Path, unit: dict) -> list[dict] | None:
    """受領の単位の試料の表の行（`source_file` は絶対に戻す）。"""
    rows = (unit.get("samples") or {}).get("rows")
    if not isinstance(rows, list) or not rows:
        return None
    out = []
    for row in rows:
        if isinstance(row, dict):
            row = dict(row)
            source = row.get("source_file")
            if isinstance(source, str) and source and not Path(source).is_absolute():
                row["source_file"] = str(pipeline_root / source)
            out.append(row)
    return out or None


def _unit_check(pipeline_root: Path, unit: dict, measure: str) -> dict:
    """検証を通った単位の解析フォルダを点検する（`alignment_check.check_unit`）。"""
    from metabolomix.pipeline import alignment_check

    alignment = unit.get("alignment") or {}
    if not alignment.get("arf"):
        return {"error": "ANALYSIS_FOLDER_UNMATCHED"}
    return alignment_check.check_unit(pipeline_root / unit["analysis_dir"] / alignment["arf"],
                                      _absolute_rows(pipeline_root, unit), measure=measure)


def _origin_check(derived_from: dict, polarity: str, measure: str) -> dict:
    """元の run の同じ極性の点検: 受領にあればそれ、無ければ（点検の前の受領）元の解析フォルダを数える。"""
    from metabolomix.pipeline.recovery import normalize_pipeline_root

    try:
        origin_root = normalize_pipeline_root(Path(derived_from["pipeline_path"]))
        origin_record = store.load_run(origin_root)
    except Exception as exc:  # noqa: BLE001 — 元の run が読めなくても受領は書く
        return {"error": getattr(exc, "code", None) or "ORIGIN_RUN_UNREADABLE"}
    origin = (((read_receipt(origin_root, origin_record) or {}).get("units") or {}).get(polarity)
              or None)
    if origin is None or origin.get("status") != "validated":
        return {"error": "ORIGIN_UNIT_NOT_VALIDATED"}
    held = origin.get("alignment_check")
    if isinstance(held, dict) and not held.get("error"):
        return held
    return _unit_check(origin_root, origin, measure)


def attach_alignment_checks(receipt: dict, record: dict, pipeline_root) -> None:
    """受領の検証を通った単位に、完了の点検 `alignment_check` を足す（r2 の 11。`alignment_check`）。

    処理し直しの run（`identity.derived_from`）は元の run の同じ極性と並べた `versus_origin` も足す。
    点検は Console の成否ではないので、失敗しても `error` に code（想定外の例外なら型の名前）を書くだけで受領の
    警告にしない。単位ごと・元の run との比べごとに広く捕まえ、ほかの単位の点検と受領の書き込みを続ける（Console が
    終わった後なので、点検の例外で受領の工程を落とすと失うものが大きい。PM レビューの 8）。
    """
    from metabolomix.pipeline import alignment_check

    pipeline_root = Path(pipeline_root)
    try:
        request = _load_request(pipeline_root, record) or {}
    except Exception:  # noqa: BLE001 — 要求が読めなくても既定の測り方で点検する
        request = {}
    measure = request.get("measure") or "peak_height"
    derived = (record.get("identity") or {}).get("derived_from")
    for polarity, unit in (receipt.get("units") or {}).items():
        if unit.get("status") != "validated":
            continue
        try:
            check = _unit_check(pipeline_root, unit, measure)
        except Exception as exc:  # noqa: BLE001
            check = {"error": type(exc).__name__}
        if isinstance(derived, dict) and derived.get("pipeline_path"):
            try:
                check["versus_origin"] = alignment_check.compare_with_origin(
                    check, _origin_check(derived, polarity, measure), derived.get("pipeline_id"))
            except Exception as exc:  # noqa: BLE001
                check["versus_origin"] = {"pipeline_id": derived.get("pipeline_id"), "error": type(exc).__name__}
        unit["alignment_check"] = check


def write_receipt(record: dict, pipeline_root) -> tuple[dict, dict]:
    """受領を組み立てて `results/receipt.json` へ書き、(受領, 登録した ref) を返す。

    検証を通った単位には完了の点検（`attach_alignment_checks`）を足す。
    同じ場所へ上書きする（受領は run の今の姿を 1 つだけ指す）。前の ref は
    `store.current_result_refs` が最後の 1 件に畳むので、上書きで壊れたとは読まれない。
    """
    pipeline_root = Path(pipeline_root)
    receipt = build_receipt(record, pipeline_root)
    attach_alignment_checks(receipt, record, pipeline_root)
    if (record.get("identity") or {}).get("derived_from"):
        receipt["derived_from"] = dict(record["identity"]["derived_from"])
    path = pipeline_root / RECEIPT_RELATIVE_PATH
    atomic_write_json(path, receipt)
    ref = persist_result(pipeline_root, {
        "output_name": RECEIPT_OUTPUT_NAME, "kind": "receipt",
        "result_id": f"res_receipt_{receipt['pipeline_id']}", "path": str(path),
        "request_revision": receipt["request_revision"],
    })
    return receipt, ref


def read_receipt(pipeline_root, record: dict) -> dict | None:
    """今の受領を読む。登録が無い・hash が合わない・読めないなら None。"""
    pipeline_root = Path(pipeline_root)
    refs = [r for r in store.current_result_refs(record)
            if r.get("output_name") == RECEIPT_OUTPUT_NAME]
    if not refs:
        return None
    ref = refs[-1]
    if store.verify_result_refs(pipeline_root, [ref]):
        return None
    try:
        return json.loads((pipeline_root / ref["relative_path"]).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
