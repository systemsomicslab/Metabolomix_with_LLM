"""r2 の 11: 試料の表を尋ねる・run の中へ写す・処理し直し・完了の点検。

- 受付は省いた `sample_manifest` を黙って既定の表で埋めず、尋ねる（`SAMPLE_MANIFEST_REQUIRED` →
  公開層の `needs_input`）。
- run は作る時にメソッドと試料の表を自分の中（`<極性>/source/`）へ写し、以後はそれだけを読む。
  保存する要求と記録は写しを指し、外の場所を残さない。
- 処理し直しは、元の run のフォルダと変える設定（`method_overrides`）だけを受ける。新しい run は元の
  run を指す（`identity.derived_from`）。
- 受領の完了の点検（`alignment_check`）は割れの組と内部標準の検出を数え、処理し直しなら元の run と並べる。
  `pipeline_status` と `load_dataset`（注記）で返す。
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from metabolomix.core.atomic_io import DomainError
from metabolomix.pipeline import alignment_check, recovery, service, session_handoff, store
from metabolomix.pipeline import receipt as receipt_mod
from tests.config_fixtures import use_config
from tests.curation_fixtures import arf2_spot_raw, arf_row, match_result, write_arf, write_arf2
from tests.pipeline_fixtures import make_source, make_two_polarity_source, write_sample_manifest

RAW_NAMES = [f"S{i}.wiff" for i in range(8)]


def _source(tmp_path, monkeypatch, *, sheet: bool = True) -> dict:
    source = make_source(tmp_path / "source")
    use_config(monkeypatch, tmp_path, {"msdial.exe": source["exe"]})
    monkeypatch.setattr("metabolomix.console.runner.probe_console_exe", lambda *a, **k: "console")
    if sheet:
        write_sample_manifest(source["root"] / "sample-manifest.tsv", source_names=RAW_NAMES)
    return source


def _escaped(path: Path) -> str:
    """JSON のテキストに現れる形のパス。"""
    return json.dumps(str(Path(path).resolve()))[1:-1]


# ---------- 省いた sample_manifest は尋ねる ----------

def test_omitted_sample_manifest_is_asked_with_the_default_sheet_and_no_sheet(tmp_path, monkeypatch):
    source = _source(tmp_path, monkeypatch)
    with pytest.raises(DomainError) as excinfo:
        service.plan_pipeline(source["root"], {"save_project": False})
    exc = excinfo.value
    assert exc.code == "SAMPLE_MANIFEST_REQUIRED"
    assert "pipeline_sample_sheet" in exc.message
    assert exc.details["units"] == [{"index": 0, "raw_dir": ".", "polarity": None,
                                     "default_sheet": "sample-manifest.tsv"}]
    values = [o["value"]["request"] for o in exc.details["options"]]
    assert values == [{"save_project": False, "sample_manifest": "sample-manifest.tsv"},
                      {"save_project": False, "sample_manifest": None}]
    # 何も作らない（尋ねる前に run を作らない）。
    assert not (source["root"] / store.RUNS_PARENT_SUBDIR).exists()
    # 選んだ要求で呼び直せる。
    planned = service.plan_pipeline(source["root"], values[0])
    assert planned["status"] == "planned"


def test_without_a_default_sheet_only_no_sheet_is_offered(tmp_path, monkeypatch):
    source = _source(tmp_path, monkeypatch, sheet=False)
    with pytest.raises(DomainError) as excinfo:
        service.plan_pipeline(source["root"])
    options = excinfo.value.details["options"]
    assert [o["value"] for o in options] == [{"request": {"sample_manifest": None}}]


def test_the_tool_turns_the_question_into_needs_input(tmp_path, monkeypatch):
    from metabolomix.tools.pipeline_tools import pipeline_plan, pipeline_run

    source = _source(tmp_path, monkeypatch)
    for tool, name in ((pipeline_plan, "pipeline_plan"), (pipeline_run, "pipeline_run")):
        body = json.loads(tool(str(source["root"])))["needs_input"]
        assert body["field"] == "sample_manifest"
        assert body["patch"] is True
        assert body["retry_tools"] == [name]
        assert body["options"][0]["value"] == {"request": {"sample_manifest": "sample-manifest.tsv"}}


def test_two_polarity_request_asks_for_each_unit(tmp_path, monkeypatch):
    source = make_two_polarity_source(tmp_path / "source")
    use_config(monkeypatch, tmp_path, {"msdial.exe": source["negative"]["exe"]})
    monkeypatch.setattr("metabolomix.console.runner.probe_console_exe", lambda *a, **k: "console")
    write_sample_manifest(source["root"] / "neg" / "sample-manifest.tsv", source_names=RAW_NAMES)
    write_sample_manifest(source["root"] / "pos" / "sample-manifest.tsv", source_names=RAW_NAMES)
    request = {"units": [{"polarity": "negative", "raw_dir": "neg"},
                         {"polarity": "positive", "raw_dir": "pos", "sample_manifest": None}]}
    with pytest.raises(DomainError) as excinfo:
        service.plan_pipeline(source["root"], request)
    details = excinfo.value.details
    assert [u["index"] for u in details["units"]] == [0]     # 明示した null は尋ねない
    first = details["options"][0]["value"]["request"]["units"]
    assert first[0]["sample_manifest"] == "neg/sample-manifest.tsv"
    assert first[1]["sample_manifest"] is None


def test_an_explicit_null_runs_without_a_sheet_even_when_the_default_exists(tmp_path, monkeypatch):
    source = _source(tmp_path, monkeypatch)
    planned = service.plan_pipeline(source["root"], {"sample_manifest": None})
    record = store.load_run(Path(planned["pipeline_path"]))
    assert record["units"]["negative"]["inputs"]["sample_manifest"] == {"path": None, "sha256": None}
    assert planned["resolved"]["units"]["negative"]["sample_manifest"] is None


# ---------- run の中の写し ----------

def test_the_run_copies_the_method_and_the_sheet_and_records_no_outside_path(tmp_path, monkeypatch):
    source = _source(tmp_path, monkeypatch)
    sheet = source["root"] / "sample-manifest.tsv"
    planned = service.plan_pipeline(source["root"], {"sample_manifest": "sample-manifest.tsv"})
    root = Path(planned["pipeline_path"])
    unit = root / "negative"
    method_copy = unit / "source" / "method" / source["method"].name
    sheet_copy = unit / "source" / "samples" / "sample-manifest.tsv"
    assert sheet_copy.read_bytes() == sheet.read_bytes()
    # メソッドの写しは相対の参照（LBM）を原本のフォルダ基準の絶対パスにする。ほかの行は原本のまま。
    copied = method_copy.read_text(encoding="ascii").splitlines()
    assert copied[:2] == source["method"].read_text(encoding="ascii").splitlines()[:2]
    assert copied[2] == f"Lbm file path: {source['lbm'].resolve()}"

    record = store.load_run(root)
    inputs = record["units"]["negative"]["inputs"]
    assert inputs["method"]["absolutized_keys"] == ["Lbm file path"]
    assert inputs["method"]["source_sha256"] == hashlib.sha256(source["method"].read_bytes()).hexdigest()
    assert inputs["method"]["sha256"] == hashlib.sha256(method_copy.read_bytes()).hexdigest()
    assert inputs["method"]["source_path"] == f"source/method/{source['method'].name}"
    assert inputs["sample_manifest"]["path"] == "source/samples/sample-manifest.tsv"
    assert inputs["sample_manifest"]["name"] == "sample-manifest.tsv"
    saved = json.loads((root / record["request"]["saved_path"]).read_text(encoding="utf-8"))
    assert saved["units"][0]["method_file"] == f"source/method/{source['method'].name}"
    assert saved["units"][0]["sample_manifest"] == "source/samples/sample-manifest.tsv"
    for text in ((root / store.RUN_FILENAME).read_text(encoding="utf-8"),
                 (root / record["request"]["saved_path"]).read_text(encoding="utf-8")):
        assert _escaped(source["method"]) not in text
        assert _escaped(sheet) not in text
    resolved = planned["resolved"]["units"]["negative"]
    assert resolved["sample_manifest"]["path"] == "source/samples/sample-manifest.tsv"
    assert resolved["method"]["source_name"] == source["method"].name


def test_a_changed_outside_sheet_makes_a_new_run_and_leaves_the_old_copy(tmp_path, monkeypatch):
    source = _source(tmp_path, monkeypatch)
    request = {"sample_manifest": "sample-manifest.tsv"}
    first = Path(service.plan_pipeline(source["root"], request)["pipeline_path"])
    before = (first / "negative" / "source" / "samples" / "sample-manifest.tsv").read_bytes()
    write_sample_manifest(source["root"] / "sample-manifest.tsv", source_names=RAW_NAMES,
                          groups=["a"] * 4 + ["b"] * 4)
    second = Path(service.plan_pipeline(source["root"], request)["pipeline_path"])
    assert second != first
    assert (first / "negative" / "source" / "samples" / "sample-manifest.tsv").read_bytes() == before


def test_resume_copies_the_corrected_sheet_into_the_run(tmp_path, monkeypatch):
    source = _source(tmp_path, monkeypatch, sheet=False)
    root = Path(service.plan_pipeline(source["root"], {"sample_manifest": None})["pipeline_path"])
    corrected = tmp_path / "elsewhere" / "fixed.tsv"
    corrected.parent.mkdir()
    write_sample_manifest(corrected, source_names=RAW_NAMES)
    recovery.prepare_resume(root, updates={"sample_manifest": str(corrected)})
    record = store.load_run(root)
    assert record["units"]["negative"]["inputs"]["sample_manifest"]["path"] == "source/samples/fixed.tsv"
    assert (root / "negative" / "source" / "samples" / "fixed.tsv").read_bytes() == corrected.read_bytes()
    saved = json.loads((root / record["request"]["saved_path"]).read_text(encoding="utf-8"))
    assert saved["units"][0]["sample_manifest"] == "source/samples/fixed.tsv"
    assert _escaped(corrected) not in (root / store.RUN_FILENAME).read_text(encoding="utf-8")

    # 同じ名前で中身の違う表は、前の写しを残して別の名前で写す。
    write_sample_manifest(corrected, source_names=RAW_NAMES, groups=["a"] * 4 + ["b"] * 4)
    recovery.prepare_resume(root, updates={"sample_manifest": str(corrected)})
    path = store.load_run(root)["units"]["negative"]["inputs"]["sample_manifest"]["path"]
    assert path.startswith("source/samples/fixed-") and path.endswith(".tsv")
    assert (root / "negative" / "source" / "samples" / "fixed.tsv").is_file()


def test_resume_with_a_missing_sheet_changes_nothing(tmp_path, monkeypatch):
    source = _source(tmp_path, monkeypatch, sheet=False)
    root = Path(service.plan_pipeline(source["root"], {"sample_manifest": None})["pipeline_path"])
    before = store.load_run(root)
    with pytest.raises(DomainError) as excinfo:
        recovery.prepare_resume(root, updates={"sample_manifest": "nowhere.tsv"})
    assert excinfo.value.code == "SAMPLE_MANIFEST_NOT_FOUND"
    assert store.load_run(root)["request"] == before["request"]


# ---------- 処理し直し ----------

def _origin(tmp_path, monkeypatch, request=None):
    source = _source(tmp_path, monkeypatch)
    planned = service.plan_pipeline(source["root"], {"sample_manifest": "sample-manifest.tsv",
                                                     **(request or {})})
    return source, Path(planned["pipeline_path"])


def test_reprocess_takes_only_overrides_and_points_to_the_origin(tmp_path, monkeypatch):
    source, origin = _origin(tmp_path, monkeypatch)
    # 元の run を作った後に外のメソッドと表を書き換えても、処理し直しは元の run の写しを使う。
    origin_method = (origin / "negative" / "source" / "method" / source["method"].name).read_bytes()
    origin_sheet = (origin / "negative" / "source" / "samples" / "sample-manifest.tsv").read_bytes()
    source["method"].write_text(source["method"].read_text(encoding="ascii") + "Extra: 1\n",
                                encoding="ascii")
    write_sample_manifest(source["root"] / "sample-manifest.tsv", source_names=RAW_NAMES,
                          groups=["a"] * 4 + ["b"] * 4)

    planned = service.plan_pipeline(origin, {"method_overrides": {"Minimum peak height": 50000}})
    derived = Path(planned["pipeline_path"])
    assert derived != origin
    assert derived.parent == origin.parent                     # 同じ生データのフォルダの runs/
    record = store.load_run(derived)
    origin_record = store.load_run(origin)
    assert record["identity"]["derived_from"] == {
        "pipeline_id": origin_record["identity"]["pipeline_id"], "pipeline_path": str(origin)}
    assert record["identity"]["source_root"] == origin_record["identity"]["source_root"]
    assert (derived / "negative" / "source" / "method" / source["method"].name).read_bytes() == origin_method
    assert (derived / "negative" / "source" / "samples" / "sample-manifest.tsv").read_bytes() == origin_sheet
    method = planned["resolved"]["units"]["negative"]["method"]
    assert method["user_overrides"] == {"Minimum peak height": {"from": None, "to": "50000"}}
    assert recovery.read_status(derived)["derived_from"]["pipeline_id"] == (
        origin_record["identity"]["pipeline_id"])
    # pipeline-run.json を渡しても同じ。同じ上書きの再送は同じ run。
    again = service.plan_pipeline(origin / store.RUN_FILENAME,
                                  {"method_overrides": {"Minimum peak height": 50000}})
    assert Path(again["pipeline_path"]) == derived
    other = service.plan_pipeline(origin, {"method_overrides": {"Minimum peak height": 80000}})
    assert Path(other["pipeline_path"]) not in (derived, origin)


def test_reprocess_refuses_other_keys_and_empty_overrides(tmp_path, monkeypatch):
    _source_, origin = _origin(tmp_path, monkeypatch)
    for request in ({"sample_manifest": None}, {"library_mode": "msp_only"},
                    {"units": {"negative": {"sample_manifest": None}}}, {}, None,
                    {"method_overrides": {}}, {"units": {"positive": {"method_overrides": {"x": 1}}}}):
        with pytest.raises(DomainError) as excinfo:
            service.plan_pipeline(origin, request)
        assert excinfo.value.code == "PIPELINE_REQUEST_INVALID", request
        assert excinfo.value.details["accepted"] == ["method_overrides", "units"]


def test_reprocess_inherits_overrides_and_null_removes_one(tmp_path, monkeypatch):
    _source_, origin = _origin(tmp_path, monkeypatch,
                               {"method_overrides": {"Minimum peak height": 50000}})
    planned = service.plan_pipeline(origin, {"units": {"negative": {"method_overrides": {
        "minimum peak height": None, "N percent detected in one group": 50}}}})
    overrides = planned["resolved"]["units"]["negative"]["method"]["user_overrides"]
    assert set(overrides) == {"N percent detected in one group"}
    kept = service.plan_pipeline(origin, {"method_overrides": {"N percent detected in one group": 50}})
    overrides = kept["resolved"]["units"]["negative"]["method"]["user_overrides"]
    assert set(overrides) == {"Minimum peak height", "N percent detected in one group"}


def test_reprocess_of_a_run_without_copies_checks_the_outside_files(tmp_path, monkeypatch):
    """写しを持たない古い run は外の原本を読む。run を作った後に書き換えられていれば断る。"""
    source, origin = _origin(tmp_path, monkeypatch)
    record = store.load_run(origin)
    inputs = record["units"]["negative"]["inputs"]
    inputs["method"]["source_path"] = str(source["method"].resolve())
    inputs["method"]["sha256"] = inputs["method"].pop("source_sha256")
    for key in ("source_name", "absolutized_keys"):
        inputs["method"].pop(key)
    inputs.pop("sample_manifest")
    store.save_run(origin, record, expected_revision=record["state_revision"])
    saved = origin / record["request"]["saved_path"]
    request = json.loads(saved.read_text(encoding="utf-8"))
    request["units"][0]["sample_manifest"] = "sample-manifest.tsv"
    saved.write_text(json.dumps(request), encoding="utf-8")

    ok = service.plan_pipeline(origin, {"method_overrides": {"Minimum peak height": 50000}})
    assert Path(ok["pipeline_path"]) != origin
    source["method"].write_text(source["method"].read_text(encoding="ascii") + "Extra: 1\n",
                                encoding="ascii")
    with pytest.raises(DomainError) as excinfo:
        service.plan_pipeline(origin, {"method_overrides": {"Minimum peak height": 60000}})
    assert excinfo.value.code == "PIPELINE_SOURCE_CHANGED"
    assert excinfo.value.details["which"] == "メソッド"


# ---------- 完了の点検 ----------

def _analysis_folder(folder: Path, specs) -> Path:
    """`specs`: [(名前, m/z, RT, [試料ごとの gap_filled])]。PeakProperties の .arf を返す。"""
    folder.mkdir(parents=True, exist_ok=True)
    write_arf2(folder / "AlignmentResult_x.arf2", [
        arf2_spot_raw(spot_id=i, name=name, mz=mz, rt=rt,
                      matches=[match_result({0: name, 14: 0, 27: "lib_1"})], representative_file_id=0)
        for i, (name, mz, rt, _gaps) in enumerate(specs)])
    return write_arf(folder / "AlignmentResult_x_PeakProperties.arf", [
        [arf_row(file_id=f, mz=mz, rt=rt, height=1000.0 * (f + 1), gap_filled=gaps[f])
         for f in range(len(gaps))] for (_name, mz, rt, gaps) in specs])


IS_NAME = "PC 15:0_18:1(d7)"


def test_check_unit_counts_split_pairs_and_internal_standard_detection(tmp_path):
    arf = _analysis_folder(tmp_path / "input", [
        (IS_NAME, 753.6134, 10.0, [False, False, True]),
        ("PC 34:1", 760.5851, 12.1, [False, True, True])])
    check = alignment_check.check_unit(arf, None)
    assert check["split_pairs"]["n_pairs"] == 0
    assert check["split_pairs"]["injection_order_source"] == "filename"
    standards = check["internal_standards"]
    assert standards["n"] == 1 and standards["n_samples"] == 3
    assert standards["standards"] == [{"feature_id": "0", "name": IS_NAME, "basis": "isotope_label",
                                       "n_detected": 2}]
    assert standards["n_not_detected"] == 0 and standards["n_detected_in_all"] == 0
    assert alignment_check.check_unit(tmp_path / "nothing.arf", None) == {"error": "ALIGNMENT_NOT_FOUND"}


def test_compare_with_origin_lists_lost_gained_and_fewer_standards():
    def check(pairs, standards):
        return {"split_pairs": {"n_pairs": pairs, "n_mergeable_pairs": 0, "n_merge_groups": 0},
                "internal_standards": {"standards": [{"name": n, "n_detected": d}
                                                     for n, d in standards.items()]}}

    origin = check(5, {"A(d7)": 8, "B(d9)": 8, "C(d5)": 0, "D(d7)": 8})
    now = check(2, {"A(d7)": 0, "B(d9)": 6, "C(d5)": 4, "D(d7)": 8})
    versus = alignment_check.compare_with_origin(now, origin, "abc")
    assert versus["pipeline_id"] == "abc"
    assert versus["split_pairs"]["n_pairs"] == {"origin": 5, "now": 2}
    standards = versus["internal_standards"]
    assert standards["lost"] == ["A(d7)"]
    assert standards["gained"] == ["C(d5)"]
    assert standards["fewer"] == [{"name": "B(d9)", "origin": 8, "now": 6}]
    assert standards["more"] == []
    assert alignment_check.compare_with_origin({"error": "X"}, origin, "abc")["error"] == "X"


def test_compact_keeps_the_least_detected_standards():
    many = {"internal_standards": {"n": 30, "standards": [{"name": f"S{i}", "n_detected": i}
                                                          for i in range(30)]}}
    out = alignment_check.compact(many)
    assert len(out["internal_standards"]["standards"]) == alignment_check.MAX_LISTED
    assert out["internal_standards"]["truncated"] is True
    assert len(many["internal_standards"]["standards"]) == 30     # 元は変えない


def _validate(root: Path, specs) -> dict:
    """run の単位を検証済みにし、解析フォルダを置いて受領を書く（Console の代わり）。"""
    record = store.load_run(root)
    for handler in store.UNIT_HANDLERS:
        record["stages"][store.unit_stage_id(handler, "negative")]["status"] = "succeeded"
    record["units"]["negative"]["outputs"] = {
        "mztab": None, "alignment": {"arf": "AlignmentResult_x_PeakProperties.arf",
                                     "arf2": "AlignmentResult_x.arf2"}, "gui_project": None}
    record["units"]["negative"]["upstream"]["console_job_path"] = (
        "negative/console/attempt-0001/analysis-job.json")
    store.save_run(root, record, expected_revision=record["state_revision"])
    _analysis_folder(root / "negative" / "input", specs)
    receipt, ref = receipt_mod.write_receipt(store.load_run(root), root)
    record = store.load_run(root)
    record["results"] = list(record.get("results") or []) + [ref]
    store.save_run(root, record, expected_revision=record["state_revision"])
    return receipt


def test_the_receipt_compares_a_reprocessed_run_with_its_origin(tmp_path, monkeypatch):
    _source_, origin = _origin(tmp_path, monkeypatch)
    gaps = [False] * 8
    origin_receipt = _validate(origin, [(IS_NAME, 753.6134, 10.0, gaps),
                                        ("PC 34:1", 760.5851, 12.1, gaps)])
    held = origin_receipt["units"]["negative"]["alignment_check"]
    assert held["internal_standards"]["n_detected_in_all"] == 1
    assert "versus_origin" not in held

    derived = Path(service.plan_pipeline(
        origin, {"method_overrides": {"Minimum peak height": 50000}})["pipeline_path"])
    receipt = _validate(derived, [(IS_NAME, 753.6134, 10.0, [True] * 8),
                                  ("PC 34:1", 760.5851, 12.1, gaps)])
    assert receipt["derived_from"]["pipeline_path"] == str(origin)
    versus = receipt["units"]["negative"]["alignment_check"]["versus_origin"]
    assert versus["internal_standards"]["lost"] == [IS_NAME]
    assert versus["split_pairs"]["n_pairs"] == {"origin": 0, "now": 0}

    status = recovery.read_status(derived)
    assert status["receipt"]["alignment_check"]["negative"]["versus_origin"] == versus
    unit = session_handoff.resolve_unit(derived, "negative")
    line = next(n for n in unit.notes if n.startswith("run の完了の点検（negative）"))
    assert "割れたスポットの組 0" in line and IS_NAME in line



def test_reprocess_refuses_when_the_library_or_the_console_changed(tmp_path, monkeypatch):
    """PM レビューの 6: 処理し直しは LBM・MSP・Console の実行体を今の設定から解くので、元の run と中身が違えば断る
    （違いが method_overrides のせいに見えないように）。何が違うかを、ライブラリは sha256 の先頭 12 桁だけ（ファイル名も
    出さない）、実行体はファイル名で返し、run を作らない。"""
    source, origin = _origin(tmp_path, monkeypatch)
    runs_before = sorted(p.name for p in origin.parent.iterdir())
    lbm = source["root"] / "fake.lbm2"
    original = lbm.read_bytes()
    lbm.write_bytes(b"another-lbm-library")
    with pytest.raises(DomainError) as excinfo:
        service.plan_pipeline(origin, {"method_overrides": {"Minimum peak height": 50000}})
    exc = excinfo.value
    assert exc.code == "PIPELINE_SOURCE_CHANGED"
    import hashlib
    [lbm_change] = exc.details["changed"]
    assert (lbm_change["polarity"], lbm_change["which"]) == ("negative", "lbm")
    assert lbm_change["origin_sha256"] == hashlib.sha256(original).hexdigest()[:12]
    assert lbm_change["current_sha256"] == hashlib.sha256(b"another-lbm-library").hexdigest()[:12]
    # PM レビューの 6 の追い: 研究室のライブラリはパスもファイル名も出さない
    assert "origin_file" not in lbm_change and "current_file" not in lbm_change
    assert str(source["root"]) not in json.dumps(exc.details) and "fake.lbm2" not in json.dumps(exc.details)
    assert "fake.lbm2" not in exc.message
    assert sorted(p.name for p in origin.parent.iterdir()) == runs_before        # run を作らない
    lbm.write_bytes(original)
    exe = Path(source["exe"])
    exe.write_bytes(exe.read_bytes() + b"-rebuilt")
    with pytest.raises(DomainError) as excinfo:
        service.plan_pipeline(origin, {"method_overrides": {"Minimum peak height": 50000}})
    [exe_change] = excinfo.value.details["changed"]
    assert exe_change["which"] == "exe" and exe_change["origin_file"] == exe_change["current_file"] == exe.name
    exe.write_bytes(exe.read_bytes()[: -len(b"-rebuilt")])
    planned = service.plan_pipeline(origin, {"method_overrides": {"Minimum peak height": 50000}})
    assert Path(planned["pipeline_path"]) != origin



def test_an_unexpected_error_in_the_check_does_not_stop_the_receipt(tmp_path, monkeypatch):
    """PM レビューの 8: 完了の点検で想定外の例外が出ても、受領の工程を落とさず、単位に {"error": 型} を書いて続ける。"""
    _source_, origin = _origin(tmp_path, monkeypatch)
    gaps = [False] * 8

    def broken(ds):
        raise RuntimeError("数え方の誤り")

    original = alignment_check._split_summary
    monkeypatch.setattr(alignment_check, "_split_summary", broken)
    receipt = _validate(origin, [(IS_NAME, 753.6134, 10.0, gaps)])
    assert receipt["units"]["negative"]["status"] == "validated"
    assert receipt["units"]["negative"]["alignment_check"] == {"error": "RuntimeError"}
    assert (origin / receipt_mod.RECEIPT_RELATIVE_PATH).is_file()

    # 元の run との比べで落ちても、その単位の点検は残し、比べにだけ error を書く
    monkeypatch.setattr(alignment_check, "_split_summary", original)
    derived = Path(service.plan_pipeline(
        origin, {"method_overrides": {"Minimum peak height": 50000}})["pipeline_path"])

    def broken_compare(now, origin_check, origin_id):
        raise KeyError("x")

    monkeypatch.setattr(alignment_check, "compare_with_origin", broken_compare)
    receipt = _validate(derived, [(IS_NAME, 753.6134, 10.0, gaps)])
    check = receipt["units"]["negative"]["alignment_check"]
    assert check["internal_standards"]["n"] == 1
    assert check["versus_origin"]["error"] == "KeyError"



def test_library_paths_stay_out_of_the_options_and_the_saved_request(tmp_path, monkeypatch):
    """PM レビューの 13: 試料の表を尋ねる選択肢と保存する要求に、絶対パスのライブラリを載せない（ファイル名だけ）。
    処理し直しは元の run の記録から同じライブラリ（場所と sha256）に戻す。"""
    source = _source(tmp_path, monkeypatch)
    lab = tmp_path / "lab-library"                      # 生データのフォルダの外（名前だけでは見つからない）
    lab.mkdir()
    lbm = lab / "lab.lbm2"
    lbm.write_bytes(source["lbm"].read_bytes())
    with pytest.raises(DomainError) as excinfo:
        service.plan_pipeline(source["root"], {"lbm_file": str(lbm)})
    exc = excinfo.value
    assert exc.code == "SAMPLE_MANIFEST_REQUIRED"
    text = json.dumps(exc.details, ensure_ascii=False) + exc.message
    assert str(lab) not in text and _escaped(lab) not in text
    assert exc.details["libraries_omitted"] == [{"index": 0, "key": "lbm_file", "file": "lab.lbm2"}]
    assert "lab.lbm2" in exc.message
    assert all("lbm_file" not in o["value"]["request"] for o in exc.details["options"])

    planned = service.plan_pipeline(source["root"], {"lbm_file": str(lbm), "sample_manifest": None})
    root = Path(planned["pipeline_path"])
    record = store.load_run(root)
    saved = (root / record["request"]["saved_path"]).read_text(encoding="utf-8")
    assert _escaped(lab) not in saved and json.loads(saved)["units"][0]["lbm_file"] == "lab.lbm2"
    inputs = store.absolutize_unit_inputs(record["units"]["negative"]["inputs"], root / "negative")
    assert Path(inputs["lbm"]["path"]) == lbm.resolve()

    derived = Path(service.plan_pipeline(root, {"method_overrides": {"Minimum peak height": 50000}})["pipeline_path"])
    again = store.load_run(derived)
    derived_inputs = store.absolutize_unit_inputs(again["units"]["negative"]["inputs"], derived / "negative")
    assert Path(derived_inputs["lbm"]["path"]) == lbm.resolve()
    assert derived_inputs["lbm"]["sha256"] == inputs["lbm"]["sha256"]
