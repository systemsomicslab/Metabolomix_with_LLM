# tests/test_pathway_tools.py
import json
import sys
from pathlib import Path

import pytest
from mcp.server.fastmcp import Image

from metabolomix.core import session_state
from metabolomix.pathway import bridge, tools

from tests.pymupdf_guard import require_pymupdf
from tests.test_pathway_jsonld import B, _graph  # 小さな JSON-LD 組み立て器を再利用


@pytest.fixture
def lipid_arf(monkeypatch, tmp_path):
    """統計エンジンの行列を作れるデータセット（脂質アッセイ）を持つセッション。

    名前は旧 ARF 経路の名残（テストの本数が多いので変えない）。中身は `load_dataset` で
    開いたデータセットと同じ `DatasetState`（C0_r0 C1_r0 / P0_r0 P1_r0 の 2 群 × 2 個体。f0・f1 だけが脂質注釈）。"""
    from tests.test_stats_results import _ds

    s = session_state.AnalysisSession()
    monkeypatch.setattr(session_state, "session", s)
    ds = _ds(groups=("C", "P"), per_group=2, reps=1, n_qc=0)
    ds.assay_kind = "lipid"   # 種別はデータセット（ハンドル）ごと
    ds.analysis_dir = str(tmp_path)   # 記録（run）の置き場所の基準: <tmp>/reports/pathway
    ds.feature_annotations = {"f0": {"name": "PC 34:1", "ontology": "PC"},
                              "f1": {"name": "LPC 18:1", "ontology": "LPC"}}
    s.dataset = ds
    return s


#: 2 群の指定（群はサンプル名のリスト。群名はラベルが決める）
_GROUPS = {"group_a": ["C0_r0", "C1_r0"], "group_b": ["P0_r0", "P1_r0"],
           "group_a_label": "C", "group_b_label": "P"}
_RUN_SAMPLES = {"C0_r0": "C", "C1_r0": "C", "P0_r0": "P", "P1_r0": "P"}


def with_run_samples(doc, values=(10.0, 12.0, 30.0, 33.0)):
    """`_graph` の JSON-LD の試料を、pathway_project が書く mzTab-M の試料名（4 注入）に差し替える。
    PC の whole スコープと 18:0 の鎖スコープに値を付ける（鎖は群に差が無い値）。"""
    items = [x for x in doc["@graph"]
             if not (x["@type"] == "mslm:Sample" or x["@type"] == "mslm:SampleMeasurement")]
    for i, (name, group) in enumerate(_RUN_SAMPLES.items(), start=1):
        items.append({"@id": f"{B}rs/{i}", "@type": "mslm:Sample", "identifier": name, "sampleGroup": group})
        for scope, v in (("n/PC/scope/whole", values[i - 1]), ("n/PC/scope/acyl-18%3A0", 5.0 + i % 2)):
            items.append({"@id": f"{B}rm/{scope}/{i}", "@type": "mslm:SampleMeasurement",
                          "measuredEntity": {"@id": B + scope}, "inSample": {"@id": f"{B}rs/{i}"},
                          "value": v})
    return {**doc, "@graph": items}


#: fake_measure が JSON-LD に足す要素（テストごとに差し替える）
_EXTRA: list = []


@pytest.fixture
def fake_measure(monkeypatch):
    """run_bridge を差し替え、measure で JSON-LD を書く。"""
    calls = []
    monkeypatch.setattr(sys.modules[__name__], "_EXTRA", [])

    def run(request, run_dir, *, timeout_s=300.0):
        calls.append(request)
        out = {}
        for p in request["pathways"]:
            path = run_dir / f"{p}-measurements.json"
            doc = with_run_samples(_graph(extra=_EXTRA))
            path.write_text(json.dumps(doc), encoding="utf-8")
            out[p] = str(path)
        return {"status": "ok", "outputs": out, "mapped_nodes": {},
                "package_version": "0.1", "package_sha": "abc123"}

    monkeypatch.setattr(bridge, "run_bridge", run)
    return calls


def _bridge_without_outputs(monkeypatch):
    """ブリッジは済むが JSON-LD の出力が無い（`MSLM_OUTPUT_INVALID`）。行列を決めた後の失敗を起こす。"""
    monkeypatch.setattr(bridge, "run_bridge", lambda request, run_dir, **_: {"status": "ok", "outputs": {}})


@pytest.mark.parametrize("kind", ["metabolite", "unknown"])
def test_runs_without_a_lipid_assay_and_says_what_it_assumes(lipid_arf, fake_measure, tmp_path, kind):
    """assay_kind が lipid でなくても止めない（C1）。名前の文法が前提であることを notes で返す。"""
    lipid_arf.assay_kind = kind
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert "error" not in body, body
    note = body["notes"]["assay_kind"]
    assert kind in note and "名前" in note and "dropped_" in note
    manifest = json.loads((tmp_path / "reports" / "pathway" / body["run_id"] / "manifest.json")
                          .read_text(encoding="utf-8"))
    assert manifest["notes"]["assay_kind"] == note


def test_lipid_assay_has_no_assay_note(lipid_arf, fake_measure):
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert "assay_kind" not in body["notes"]


def test_assay_note_reads_the_passed_handle_not_the_current_one(lipid_arf, fake_measure, tmp_path):
    """注意（notes.assay_kind）は渡したハンドルの種別で決まる（直近のハンドルの種別ではない）。"""
    from tests.test_stats_results import _ds

    handle_lipid = lipid_arf.current_handle_id
    other = _ds(groups=("C", "P"), per_group=2, reps=1, n_qc=0)
    other.assay_kind = "metabolite"
    other.analysis_dir = str(tmp_path)
    other.feature_annotations = {"f0": {"name": "PC 34:1", "ontology": "PC"},
                                 "f1": {"name": "LPC 18:1", "ontology": "LPC"}}
    lipid_arf.dataset = other                       # 直近は metabolite のハンドル
    handle_other = lipid_arf.current_handle_id
    assert handle_other != handle_lipid and lipid_arf.assay_kind == "metabolite"

    passed = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"],
                                              dataset_handle=handle_lipid))
    assert "error" not in passed, passed
    assert "assay_kind" not in passed["notes"]
    current = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert "error" not in current, current
    assert "metabolite" in current["notes"]["assay_kind"]


def test_unknown_matrix_id_is_missing_state_stat_matrix(lipid_arf, fake_measure):
    body = json.loads(tools.pathway_project(**_GROUPS, matrix_id="nope"))
    assert body["error"]["code"] == "missing_state"
    assert body["error"]["state"] == "stat_matrix"
    assert body["error"]["required_tools"] == ["dataset_preprocess"]
    assert fake_measure == []


def test_requires_a_dataset(monkeypatch, fake_measure):
    s = session_state.AnalysisSession()
    s.assay_kind = "lipid"
    monkeypatch.setattr(session_state, "session", s)
    body = json.loads(tools.pathway_project(**_GROUPS))
    assert body["error"]["required_tools"] == ["load_dataset"]


def test_pathway_has_no_arf_source():
    """旧 ARF 経路（`source="arf"`）は消えた。`pathway_project` はデータセットだけを読む。"""
    import inspect
    assert "source" not in inspect.signature(tools.pathway_project).parameters
    assert not hasattr(tools, "_build_arf")
    assert not hasattr(tools, "_arf2_catalog")
    assert not hasattr(tools, "_pick_source")


def test_unknown_pathway_is_bad_request(lipid_arf, fake_measure):
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["nope"]))
    assert body["error"]["code"] == "PATHWAY_BAD_REQUEST"


def test_project_writes_run_and_returns_tables(lipid_arf, fake_measure, tmp_path):
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    run_id = body["run_id"]
    run_dir = tmp_path / "reports" / "pathway" / run_id
    assert (run_dir / "input.mztab").is_file()
    assert (run_dir / "nodes.tsv").is_file()
    manifest = json.loads((run_dir / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["upstream_commit"] == "abc123"
    assert manifest["schema_version"] == "2.0.0"
    assert manifest["mapped_nodes"] == {"remodeling": body["pathways"]["remodeling"]["mapped_nodes"]}
    assert manifest["groups"] == {"C": 2, "P": 2}
    assert body["pathways"]["remodeling"]["nodes_tsv"].startswith(
        "node\tscope\tn_features\tmean_a\tmean_b\tlog2fc\tq\tcall")
    assert body["pathways"]["remodeling"]["unmatched_subclasses"] == ["TG"]
    assert "not curated reactions" in body["notes"]["adjacency"] or "反応" in body["notes"]["adjacency"]
    assert manifest["notes"]["adjacency"] == body["notes"]["adjacency"]
    assert manifest["notes"].get("handoff") == body["notes"].get("handoff")
    pairs = manifest["opposite_pairs"]["remodeling"]
    assert pairs["undeterminable"] == body["pathways"]["remodeling"]["undeterminable_pairs"]
    assert len(pairs["rows"]) == len(body["pathways"]["remodeling"]["opposite_pairs_tsv"].splitlines()[1:])
    assert lipid_arf.pathway.last_run_id == run_id
    req = fake_measure[0]
    assert req["mode"] == "measure" and req["networks"]["remodeling"] == "remodeling_lipidonly.cyjs"


def test_finite_turns_nonfinite_floats_into_none():
    out = tools._finite({"a": [float("nan"), 1.5, float("inf")], "b": {"c": float("-inf")}})
    assert out == {"a": [None, 1.5, None], "b": {"c": None}}
    json.dumps(out, allow_nan=False)


def _empty_scope_items(node, scope):
    """上流の空スコープ（memberFeature: []、値は全部 null）。"""
    sid = f"{B}n/{node}/scope/{scope}"
    chains = [] if scope == "whole" else [scope.removeprefix("acyl-")]
    return [{"@id": sid, "@type": "mslm:LipidMeasurementScope", "onPathwayNode": {"@id": f"{B}n/{node}"},
             "scopeType": "subclass" if scope == "whole" else "acyl_subset",
             "acylChainSignature": chains, "memberFeature": []},
            {"@id": sid + "/m1", "@type": "mslm:SampleMeasurement", "measuredEntity": {"@id": sid},
             "inSample": {"@id": f"{B}s/1"}, "value": None}]


def test_handoff_note_counts_dropped_rows_by_reason_and_kept_rows_by_route():
    note = tools._handoff_note({"dropped_unannotated": 0, "dropped_unparsable_name": 7, "dropped_no_formula": 120,
                                "kept_by_route": {"as_is": 200, "name": 60, "class_formula": 45}, "n_kept": 300})
    assert "127" in note and "組成式が無い 120" in note and "読めない 7" in note
    assert "200" in note and "60" in note and "45" in note and "300" in note
    assert "unannotated" not in note and "msp_then_lbm" not in note and "除かれ" not in note
    # 落とした行が無ければ注意は出さない
    zero = {f"dropped_{r}": 0 for r in ("unannotated", "unparsable_name", "isotope_label", "ambiguous_class",
                                        "ambiguous_ontology", "unmapped_ontology", "class_name_conflict",
                                        "no_formula", "formula_mismatch")}
    assert tools._handoff_note({**zero, "kept_by_route": {"as_is": 300, "name": 0, "class_formula": 0},
                                "n_kept": 300}) is None
    assert tools._handoff_note({}) is None


def test_handoff_note_names_the_new_reasons_and_duplicate_names():
    from metabolomix.pathway import handoff
    assert {f"dropped_{k}" for k in tools._DROP_LABELS} == {
        k for k in handoff._new_report("dataset") if k.startswith("dropped_")}
    note = tools._handoff_note({"dropped_isotope_label": 3, "dropped_class_name_conflict": 2,
                                "dropped_name_head": 1,
                                "kept_by_route": {"as_is": 10, "name": 0, "class_formula": 0}, "n_kept": 10})
    assert "計 6 件" in note and "同位体の標識 3" in note and "頭部" in note and "`(` 始まり" in note
    assert "同名" not in note
    # 同名の行を絞っただけでも注意を出す（脂質の理由とは別に述べる）。件数は落とした行の数
    note = tools._handoff_note({"dropped_duplicate_names": 4,
                                "kept_by_route": {"as_is": 10, "name": 0, "class_formula": 0}, "n_kept": 6})
    assert "同名の重複で 4 行を落とした" in note and "計" not in note
    # 2 行が 1 行になったとき「1 件を 1 行に絞った」と読ませない
    note = tools._handoff_note({"dropped_duplicate_names": 1, "kept_by_route": {"as_is": 2}, "n_kept": 1})
    assert "同名の重複で 1 行を落とした" in note and "1 行を残す" in note


def test_project_returns_handoff_counts_at_top_level(lipid_arf, fake_measure):
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    for key in ("kept_by_route", "dropped_unannotated", "dropped_unparsable_name", "dropped_ambiguous_class",
                "dropped_unmapped_ontology", "dropped_ambiguous_ontology", "dropped_no_formula",
                "dropped_formula_mismatch", "dropped_isotope_label", "dropped_class_name_conflict", "n_kept"):
        assert key in body["handoff"]


def test_mapped_nodes_counts_nonempty_whole_over_lipid_nodes(lipid_arf, fake_measure, monkeypatch):
    # PE はノードがあるがデータに無い（空の whole スコープ）。分母は脂質ノード
    # （PC/PE/LPC/DG）だけで、PathwayEntity（PA）と接合ノードは数えない
    monkeypatch.setattr(sys.modules[__name__], "_EXTRA", _empty_scope_items("PE", "whole"))
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    res = body["pathways"]["remodeling"]
    assert res["mapped_nodes"] == "1/4"
    assert {l.split("\t")[0] for l in res["nodes_tsv"].splitlines()[1:]} == {"PC"}   # PE は行にならない


def test_requested_chain_absent_everywhere_keeps_the_finished_run(lipid_arf, fake_measure, monkeypatch,
                                                                   tmp_path):
    """どのパスウェイにも分子種の無い鎖を指定しても、済んだブリッジの run を捨てない（R35）。

    その鎖のスコープが行にならないだけで、ほかのスコープ（BH はパスウェイ×スコープ種別ごと）は
    その鎖を指定しなかった run と同じ値になる。無かった鎖は missing_chains と notes に書く。"""
    # 22:6 は上流が空スコープとして出すだけ（どのパスウェイにも分子種が無い）
    monkeypatch.setattr(sys.modules[__name__], "_EXTRA", _empty_scope_items("PC", "acyl-22:6"))
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"],
                                            acyl_chains=["18:0", "22:6"]))
    assert "error" not in body, body
    assert len(fake_measure) == 1                        # ブリッジは 1 回だけ（呼び直しが要らない）
    assert body["missing_chains"] == ["22:6"]
    assert "22:6" in body["notes"]["acyl_chains"] and "BH" in body["notes"]["acyl_chains"]
    run_dir = tmp_path / "reports" / "pathway" / body["run_id"]
    manifest = json.loads((run_dir / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["missing_chains"] == ["22:6"] and manifest["acyl_chains"] == ["18:0", "22:6"]
    assert manifest["notes"]["acyl_chains"] == body["notes"]["acyl_chains"]
    assert (run_dir / "nodes.tsv").is_file()
    tsv = body["pathways"]["remodeling"]["nodes_tsv"]
    scopes = {line.split("	")[1] for line in tsv.splitlines()[1:]}
    assert scopes == {"whole", "18:0"}                   # 22:6 の空スコープは行にならない
    # その鎖を指定しなかった run と同じ行（同じ p・q）。無い鎖はほかのスコープの検定に入らない
    ok = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"],
                                          acyl_chains=["18:0"]))
    assert "missing_chains" not in ok and "acyl_chains" not in ok["notes"]
    assert ok["pathways"]["remodeling"]["nodes_tsv"] == tsv


def test_same_groups_are_bad_request(lipid_arf, fake_measure):
    body = json.loads(tools.pathway_project(group_a=["a"], group_b=["b"],
                                            group_a_label="X", group_b_label="X"))
    assert body["error"]["code"] == "PATHWAY_BAD_REQUEST"
    assert fake_measure == []


def test_bridge_error_becomes_envelope(lipid_arf, monkeypatch, tmp_path):
    def boom(*a, **k):
        raise bridge.BridgeError("MSLM_NOT_CONFIGURED", "設定して", {"setting": "x"})
    monkeypatch.setattr(bridge, "run_bridge", boom)
    body = json.loads(tools.pathway_project(**_GROUPS))
    assert body["error"]["code"] == "MSLM_NOT_CONFIGURED"
    # 失敗しても run のディレクトリ（remote-job-<mode>.json・bridge.log の置き場）を辿れる（B11-T44）
    run_dir = Path(body["error"]["details"]["run_dir"])
    assert run_dir.parent == tmp_path / "reports" / "pathway" and (run_dir / "input.mztab").is_file()


def test_project_notes_say_node_values_are_not_class_totals(lipid_arf, fake_measure, tmp_path):
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert "クラスの総量ではない" in body["notes"]["values"]
    manifest = json.loads((tmp_path / "reports" / "pathway" / body["run_id"] / "manifest.json")
                          .read_text(encoding="utf-8"))
    assert manifest["notes"]["values"] == body["notes"]["values"]


def test_project_takes_the_same_tests_as_dataset_compare(lipid_arf, fake_measure, monkeypatch, tmp_path):
    """検定は dataset_compare の method と同じ値を受ける（A8-V72）。"""
    seen = []
    real = tools.compare.compare_scopes
    monkeypatch.setattr(tools.compare, "compare_scopes",
                        lambda *a, **k: (seen.append(k.get("test")), real(*a, **k))[1])
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"], method="welch"))
    assert "error" not in body, body
    assert seen == ["welch"] and body["method"] == "welch" and "welch" in body["notes"]["values"]
    manifest = json.loads((tmp_path / "reports" / "pathway" / body["run_id"] / "manifest.json")
                          .read_text(encoding="utf-8"))
    assert manifest["test"] == "welch"
    default = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert seen[-1] == "moderated_t" and default["method"] == "moderated_t"


def test_backend_text_names_the_failed_server_job():
    text = tools._backend_text({"backend": {"kind": "local_r"},
                                "remote_fallback": {"api_url": "http://lab", "code": "MSLM_RUN_FAILED",
                                                    "message": "落ちた", "job_id": "job_9"}})
    assert "job job_9" in text and "MSLM_RUN_FAILED" in text


# --- pathway_plot ---

def _write_pdf(path):
    fitz = require_pymupdf()
    doc = fitz.open()
    doc.new_page(width=842, height=595).insert_text((72, 72), "PC")
    doc.save(path)


def test_plot_without_run_is_missing_state(lipid_arf):
    body = json.loads(tools.pathway_plot())
    assert body["error"]["required_tools"] == ["pathway_project"]


def _render_stub(monkeypatch, seen):
    def render(request, run_dir, *, timeout_s=300.0):
        seen.append(request)
        out = {}
        for p in request["pathways"]:
            pdf = run_dir / f"{p}.pdf"
            _write_pdf(pdf)
            out[p] = str(pdf)
        return {"status": "ok", "outputs": out, "mapped_nodes": {}}

    monkeypatch.setattr(bridge, "run_bridge", render)


def test_plot_returns_paths_and_summary_by_default(lipid_arf, fake_measure, monkeypatch):
    run_id = json.loads(tools.pathway_project(**_GROUPS,
                                              pathways=["remodeling", "ceramide"]))["run_id"]
    seen = []
    _render_stub(monkeypatch, seen)
    out = tools.pathway_plot(pathways=["ceramide"])
    assert isinstance(out, str)
    body = json.loads(out)
    manifest = json.loads((tools._run_dir(run_id, session_state.session) / "manifest.json").read_text(encoding="utf-8"))
    [figure] = body["figures"]
    assert figure["pathway"] == "ceramide"
    assert figure["pdf"].endswith("ceramide.pdf") and Path(figure["png"]).is_file()
    assert figure["png"].endswith("ceramide.png")
    assert figure["mapped_nodes"] == manifest["mapped_nodes"]["ceramide"]
    assert body["run_id"] == run_id and body["group_a"] == "C" and body["group_b"] == "P"
    assert body["note"] == tools._FIGURE_NOTE and len(out) < 2000
    assert seen[0]["mode"] == "render" and seen[0]["x_order"] == ["C", "P"]
    assert seen[0]["mztab"].endswith("input.mztab")
    assert run_id in seen[0]["out_dir"]


def test_plot_inline_image_keeps_the_old_payload(lipid_arf, fake_measure, monkeypatch):
    json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling", "ceramide"]))
    _render_stub(monkeypatch, [])
    out = tools.pathway_plot(pathways=["ceramide"], inline_image=True)
    assert isinstance(out, list) and isinstance(out[0], str) and isinstance(out[1], Image)
    assert len(out) == 2
    assert json.loads(out[0])["figures"][0]["pathway"] == "ceramide"


def test_plot_inline_image_must_be_bool(lipid_arf, fake_measure):
    json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    body = json.loads(tools.pathway_plot(inline_image="yes"))
    assert body["error"]["code"] == "PATHWAY_BAD_REQUEST"


def test_plot_pathway_not_in_run_is_bad_request(lipid_arf, fake_measure):
    json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    body = json.loads(tools.pathway_plot(pathways=["global"]))
    assert body["error"]["code"] == "PATHWAY_BAD_REQUEST"


def test_render_failure_envelope(lipid_arf, fake_measure, monkeypatch):
    json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))

    def fail(*a, **k):
        raise bridge.BridgeError("PATHWAY_RENDER_FAILED", "Chromium がありません")
    monkeypatch.setattr(bridge, "run_bridge", fail)
    body = json.loads(tools.pathway_plot())
    assert body["error"]["code"] == "PATHWAY_RENDER_FAILED"
    assert Path(body["error"]["details"]["run_dir"]).name == session_state.session.pathway.last_run_id


def test_missing_pdf_becomes_render_failed_with_run_dir(lipid_arf, fake_measure, monkeypatch):
    """ブリッジが成功を返しても PDF が無ければ PATHWAY_RENDER_FAILED で、run のディレクトリを添える。"""
    run_id = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))["run_id"]
    monkeypatch.setattr(bridge, "run_bridge", lambda request, run_dir, *, timeout_s=300.0:
                        {"status": "ok", "outputs": {}})
    err = json.loads(tools.pathway_plot())["error"]
    assert err["code"] == "PATHWAY_RENDER_FAILED" and err["details"]["pathway"] == "remodeling"
    assert err["details"]["run_dir"] == str(tools._run_dir(run_id, session_state.session))


def test_unreadable_pdf_becomes_render_failed(lipid_arf, fake_measure, monkeypatch):
    """PDF が壊れている（0 ページ・読めない）なら例外を漏らさず PATHWAY_RENDER_FAILED。"""
    run_id = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))["run_id"]

    def render(request, run_dir, *, timeout_s=300.0):
        pdf = run_dir / "remodeling.pdf"
        pdf.write_bytes(b"not a pdf")
        return {"status": "ok", "outputs": {"remodeling": str(pdf)}}

    monkeypatch.setattr(bridge, "run_bridge", render)
    body = json.loads(tools.pathway_plot())
    assert body["error"]["code"] == "PATHWAY_RENDER_FAILED"
    assert "remodeling" in body["error"]["message"]
    assert body["error"]["details"]["run_dir"] == str(tools._run_dir(run_id, session_state.session))


@pytest.mark.parametrize("bad", ["../..", r"..\..", "pw_x", "pw_20261014_120000_abcdef/../x"])
def test_plot_rejects_malformed_run_id(lipid_arf, bad):
    body = json.loads(tools.pathway_plot(run_id=bad))
    assert body["error"]["code"] == "PATHWAY_BAD_REQUEST"


def test_corrupt_manifest_is_output_invalid(lipid_arf, fake_measure):
    run_id = json.loads(tools.pathway_project(**_GROUPS,
                                              pathways=["remodeling"]))["run_id"]
    (tools._run_dir(run_id, session_state.session) / "manifest.json").write_text("{not json", encoding="utf-8")
    body = json.loads(tools.pathway_plot(run_id=run_id))
    assert body["error"]["code"] == "MSLM_OUTPUT_INVALID"


# --- 統計エンジンの行列から作る（Task 8） ---------------------------------------------------

def _sml_row(run_dir, name):
    for line in (run_dir / "input.mztab").read_text(encoding="utf-8").splitlines():
        cols = line.split("\t")
        if cols[0] == "SML" and cols[7] == name:
            return cols
    raise AssertionError(f"{name} の SML 行がありません")


def test_pathway_project_default_matrix_and_missing_as_zero_in_mztab(lipid_arf, fake_measure, tmp_path):
    import numpy as np
    ds = lipid_arf.dataset
    ds.feature_matrix[0, ds.sample_names.index("C0_r0")] = np.nan      # f0（PC 34:1）の欠測
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert "error" not in body, body
    run_dir = tmp_path / "reports" / "pathway" / body["run_id"]
    row = _sml_row(run_dir, "PC 34:1")
    assert row[14] == "0.0"                      # 欠測は 0（MSLipidMapper の約束）。null ではない
    assert float(row[15]) > 0 and "null" not in row[14:18]
    # 既定の行列は登録され、前処理の記録が 1 件書かれて manifest がその ID を持つ
    from metabolomix.analysis import stats_results
    assert stats_results.get_matrix(ds, body["matrix_id"]) is not None
    manifest = json.loads((run_dir / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["matrix_id"] == body["matrix_id"] and manifest["test"] == "moderated_t"
    assert body["preprocess_record"]["written"] is True
    assert manifest["preprocess_record_id"] == body["preprocess_record"]["record_id"]
    assert manifest["normalization"].startswith(f"stats-engine matrix {body['matrix_id']}")
    # ノード表に新しい欄
    header = body["pathways"]["remodeling"]["nodes_tsv"].splitlines()[0].split("\t")
    assert header[-4:] == ["p", "ci_low", "ci_high", "verdict"]


def test_pathway_project_uses_registered_matrix_id(lipid_arf, fake_measure):
    from metabolomix.tools.stats_tools import dataset_preprocess
    pre = json.loads(dataset_preprocess(blank_min_ratio=None, detection_min_rate=None,
                                        max_qc_rsd=None, max_d_ratio=None))
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"], matrix_id=pre["matrix_id"]))
    assert "error" not in body, body
    assert body["matrix_id"] == pre["matrix_id"] and body["matrix_source"] == "matrix_id"


def test_pathway_project_without_matrix_id_uses_latest_preprocess(lipid_arf, fake_measure, tmp_path):
    """matrix_id を省くと dataset_compare / dataset_pca と同じく、このハンドルで dataset_preprocess が最後に作った
    行列を使う（既定の前処理を回さず、前処理の記録も足さない）。出所は戻り値と manifest の matrix_source。"""
    from metabolomix.tools.stats_tools import dataset_preprocess
    first = json.loads(dataset_preprocess(blank_min_ratio=None, detection_min_rate=None,
                                          max_qc_rsd=None, max_d_ratio=None))
    second = json.loads(dataset_preprocess(blank_min_ratio=None, detection_min_rate=None,
                                           max_qc_rsd=None, max_d_ratio=None, normalize="median"))
    assert first["matrix_id"] != second["matrix_id"]
    records = _stats_records(tmp_path)
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert "error" not in body, body
    assert body["matrix_id"] == second["matrix_id"] and body["matrix_source"] == "latest_preprocess"
    assert "preprocess_record" not in body and _stats_records(tmp_path) == records
    manifest = json.loads((tmp_path / "reports" / "pathway" / body["run_id"] / "manifest.json")
                          .read_text(encoding="utf-8"))
    assert manifest["matrix_id"] == second["matrix_id"] and manifest["matrix_source"] == "latest_preprocess"
    assert manifest["preprocess_record_id"] == second["record"]["record_id"]
    # 名指しは名指しのまま
    named = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"], matrix_id=first["matrix_id"]))
    assert named["matrix_id"] == first["matrix_id"] and named["matrix_source"] == "matrix_id"


def test_pathway_project_default_matrix_reports_its_source(lipid_arf, fake_measure, tmp_path):
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert "error" not in body, body
    assert body["matrix_source"] == "default"
    manifest = json.loads((tmp_path / "reports" / "pathway" / body["run_id"] / "manifest.json")
                          .read_text(encoding="utf-8"))
    assert manifest["matrix_source"] == "default"
    # 既定の行列は dataset_preprocess の行列ではない（次の呼び出しも既定の行列を使い直す）
    again = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert again["matrix_id"] == body["matrix_id"] and again["matrix_source"] == "default"


def test_error_after_latest_preprocess_names_the_matrix_and_its_source(lipid_arf, fake_measure, monkeypatch):
    from metabolomix.tools.stats_tools import dataset_preprocess
    pre = json.loads(dataset_preprocess(blank_min_ratio=None, detection_min_rate=None,
                                        max_qc_rsd=None, max_d_ratio=None))
    _bridge_without_outputs(monkeypatch)              # ブリッジの後の失敗（JSON-LD が無い）
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert body["error"]["code"] == "MSLM_OUTPUT_INVALID"
    details = body["error"]["details"]
    assert details["matrix_id"] == pre["matrix_id"] and details["matrix_source"] == "latest_preprocess"
    assert "dataset_preprocess" in details["matrix_note"]
    named = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"],
                                             matrix_id=pre["matrix_id"]))
    assert "matrix_source" not in named["error"]["details"]         # 名指しの行列は呼び手が知っている


def test_handoff_error_after_latest_preprocess_names_the_matrix(lipid_arf, fake_measure):
    """受け渡しの検査（サブクラス注釈の付いた特徴の数）も使った行列の足切りで決まるので、直近の前処理の
    行列を黙って使ったなら、その行列と出所をエラーに添える。"""
    from metabolomix.tools.stats_tools import dataset_preprocess
    ds = lipid_arf.dataset
    ds.detected_mask[1, :] = False                     # f1（LPC 18:1）はどの注入でも検出されない
    pre = json.loads(dataset_preprocess(blank_min_ratio=None, detection_min_rate=0.5,
                                        max_qc_rsd=None, max_d_ratio=None))
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    err = body["error"]
    assert err["code"] == "PATHWAY_BAD_REQUEST" and "1 件" in err["message"]
    assert err["details"]["matrix_id"] == pre["matrix_id"]
    assert err["details"]["matrix_source"] == "latest_preprocess" and "matrix_note" in err["details"]
    assert fake_measure == []


def test_drift_held_by_default_is_reported_in_return_and_manifest(monkeypatch, tmp_path, fake_measure):
    """drift=auto が補正を当てなかった行列（換算済み）なら、dataset_pca と同じく warnings に
    drift_not_applied_by_default（理由と呼び直し方）を戻り値と manifest に添える（行列は matrix_id を省いて
    使った直近の前処理。足切りは外す——乱数のデータでは QC の D-ratio がすべての特徴を落とす）。"""
    from metabolomix.tools.stats_tools import dataset_preprocess
    from tests.test_stats_results import _ds
    from tests.test_stats_tools_preprocess import _interspersed_qc
    s = session_state.AnalysisSession()
    monkeypatch.setattr(session_state, "session", s)
    ds = _ds(groups=("C", "P"), per_group=2, reps=1, n_qc=6)
    ds.assay_kind = "lipid"
    ds.analysis_dir = str(tmp_path)
    ds.feature_annotations = {"f0": {"name": "PC 34:1", "ontology": "PC"},
                              "f1": {"name": "LPC 18:1", "ontology": "LPC"}}
    _interspersed_qc(ds)
    ds.quant_state = {"normalized": True, "method": "is_ratio", "unit": "ratio", "record_id": "q1"}
    s.dataset = ds
    pre = json.loads(dataset_preprocess(drift_mode="auto", blank_min_ratio=None, detection_min_rate=None,
                                        max_qc_rsd=None, max_d_ratio=None))
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert "error" not in body, body
    assert body["matrix_id"] == pre["matrix_id"] and body["matrix_source"] == "latest_preprocess"
    (held,) = body["warnings"]
    assert held["code"] == "drift_not_applied_by_default" and held["reasons"] == ["quant_normalized"]
    assert held["suggestion"] == {"preprocess.drift.mode": "on"}
    manifest = json.loads((tmp_path / "reports" / "pathway" / body["run_id"] / "manifest.json")
                          .read_text(encoding="utf-8"))
    assert manifest["warnings"] == body["warnings"]


def test_no_drift_warning_when_nothing_was_held(lipid_arf, fake_measure, tmp_path):
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert "error" not in body, body
    assert "warnings" not in body
    manifest = json.loads((tmp_path / "reports" / "pathway" / body["run_id"] / "manifest.json")
                          .read_text(encoding="utf-8"))
    assert "warnings" not in manifest


def _qc_session(monkeypatch, tmp_path, **kw):
    """QC 4 本つきのデータセット（脂質アッセイ）。"""
    from tests.test_stats_results import _ds
    s = session_state.AnalysisSession()
    monkeypatch.setattr(session_state, "session", s)
    ds = _ds(groups=("C", "P"), per_group=2, reps=1, n_qc=4, **kw)
    ds.assay_kind = "lipid"   # 種別はデータセット（ハンドル）ごと
    ds.analysis_dir = str(tmp_path)
    ds.feature_annotations = {"f0": {"name": "PC 34:1", "ontology": "PC"},
                              "f1": {"name": "LPC 18:1", "ontology": "LPC"}}
    s.dataset = ds
    return ds


def _stats_records(tmp_path):
    d = tmp_path / "reports" / "stats"
    return sorted(d.glob("*.json")) if d.is_dir() else []   # 記録（隣の表は数えない）


def test_samples_outside_the_matrix_are_rejected(monkeypatch, tmp_path, fake_measure):
    ds = _qc_session(monkeypatch, tmp_path)
    body = json.loads(tools.pathway_project(group_a=["C0_r0", "QC0"], group_b=["P0_r0", "P1_r0"],
                                            group_a_label="C", group_b_label="P"))
    assert body["error"]["code"] == "PATHWAY_BAD_REQUEST"
    assert body["error"]["details"]["absent"] == ["QC0"]
    assert fake_measure == []
    assert not getattr(ds, "stat_matrices", None) and _stats_records(tmp_path) == []   # 行列も記録も残さない


def test_pathway_project_registers_default_matrix_once_and_reuses_it(lipid_arf, fake_measure, tmp_path):
    from metabolomix.analysis import stats_results
    first = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    ds = lipid_arf.dataset
    assert stats_results.get_matrix(ds, first["matrix_id"]) is not None
    records = _stats_records(tmp_path)
    assert len(records) == 1
    second = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert second["matrix_id"] == first["matrix_id"] and "preprocess_record" not in second
    assert _stats_records(tmp_path) == records                       # 新しい前処理の記録は無い
    manifest = json.loads((tmp_path / "reports" / "pathway" / second["run_id"] / "manifest.json")
                          .read_text(encoding="utf-8"))
    assert manifest["preprocess_record_id"] == first["preprocess_record"]["record_id"]
    # 返った ID はそのまま渡せる
    third = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"], matrix_id=first["matrix_id"]))
    assert "error" not in third and third["matrix_id"] == first["matrix_id"]


@pytest.mark.parametrize("kwargs", [{"aggregation": "max"}, {"q_threshold": 0.0}, {"q_threshold": 1.5},
                                    {"q_threshold": float("nan")}, {"q_threshold": True},
                                    {"pathways": ["nope"]}, {"method": "anova"}])
def test_bad_request_leaves_no_matrix_no_record_no_run(lipid_arf, fake_measure, tmp_path, kwargs):
    body = json.loads(tools.pathway_project(**_GROUPS, **kwargs))
    assert body["error"]["code"] == "PATHWAY_BAD_REQUEST"
    assert fake_measure == [] and not getattr(lipid_arf.dataset, "stat_matrices", None)
    assert _stats_records(tmp_path) == [] and not (tmp_path / "reports" / "pathway").exists()


def test_too_few_units_leaves_no_matrix_no_record(monkeypatch, tmp_path, fake_measure):
    from tests.test_stats_results import _ds
    s = session_state.AnalysisSession()
    monkeypatch.setattr(session_state, "session", s)
    ds = _ds(groups=("C", "P"), per_group=1, reps=2, n_qc=0)
    ds.assay_kind = "lipid"   # 種別はデータセット（ハンドル）ごと
    ds.analysis_dir = str(tmp_path)
    ds.feature_annotations = {"f0": {"name": "PC 34:1", "ontology": "PC"},
                              "f1": {"name": "LPC 18:1", "ontology": "LPC"}}
    s.dataset = ds
    body = json.loads(tools.pathway_project(group_a=["C0_r0", "C0_r1"], group_b=["P0_r0", "P0_r1"],
                                            group_a_label="C", group_b_label="P"))
    assert body["error"]["code"] == "PATHWAY_BAD_REQUEST"
    assert not getattr(ds, "stat_matrices", None) and _stats_records(tmp_path) == []


def test_error_after_implicit_matrix_carries_matrix_id(lipid_arf, fake_measure, tmp_path, monkeypatch):
    _bridge_without_outputs(monkeypatch)
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert body["error"]["code"] == "MSLM_OUTPUT_INVALID"
    from metabolomix.analysis import stats_results
    assert stats_results.get_matrix(lipid_arf.dataset, body["error"]["details"]["matrix_id"]) is not None


def test_bridge_error_after_implicit_matrix_carries_matrix_id(lipid_arf, monkeypatch):
    def boom(*a, **k):
        raise bridge.BridgeError("MSLM_NOT_CONFIGURED", "設定して", {"setting": "x"})
    monkeypatch.setattr(bridge, "run_bridge", boom)
    body = json.loads(tools.pathway_project(**_GROUPS))
    assert body["error"]["code"] == "MSLM_NOT_CONFIGURED" and body["error"]["details"]["setting"] == "x"
    assert body["error"]["details"]["matrix_id"]


def test_absent_samples_details_are_cut_with_a_count(monkeypatch, tmp_path, fake_measure):
    _qc_session(monkeypatch, tmp_path)
    many = [f"ghost{i:02d}" for i in range(25)]
    body = json.loads(tools.pathway_project(group_a=many, group_b=["P0_r0", "P1_r0"],
                                            group_a_label="C", group_b_label="P"))
    assert len(body["error"]["details"]["absent"]) == 20 and body["error"]["details"]["absent_n_more"] == 5


def test_normalized_data_with_qc_does_not_ask(monkeypatch, tmp_path, fake_measure):
    """既定の前処理は drift=auto を尋ねない（換算済み・QC ありでも行列を作って進む。2026-11-14 の C3）。"""
    ds = _qc_session(monkeypatch, tmp_path)
    ds.quant_state = {"normalized": True, "method": "is_ratio", "unit": "ratio", "record_id": "q1"}
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    # 尋ねずに既定の前処理へ進む（この小さな fixture では既定の足切りで注釈の付いた特徴が落ちるので、
    # 投影そのものは足切りを切った行列で確かめる）
    assert "needs_input" not in body
    assert "drift" not in json.dumps(body.get("error") or {}, ensure_ascii=False)
    from metabolomix.tools.stats_tools import dataset_preprocess
    pre = json.loads(dataset_preprocess(drift_mode="off", blank_min_ratio=None, detection_min_rate=None,
                                        max_qc_rsd=None, max_d_ratio=None))
    ok = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"], matrix_id=pre["matrix_id"]))
    assert "error" not in ok, ok


def test_normalization_text_reports_resolved_method_and_drift(monkeypatch, tmp_path, fake_measure):
    ds = _qc_session(monkeypatch, tmp_path)
    from metabolomix.tools.stats_tools import dataset_preprocess
    pre = json.loads(dataset_preprocess(drift_mode="off", blank_min_ratio=None, detection_min_rate=None,
                                        max_qc_rsd=None, max_d_ratio=None, normalize="auto"))
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"], matrix_id=pre["matrix_id"]))
    text = body["normalization"]
    assert "normalize=pqn" in text and "normalize=auto" not in text      # 解いた方法（QC があれば pqn）
    assert "drift=skipped (mode_off)" in text
    assert (tmp_path / "reports" / "pathway" / body["run_id"] / "input.mztab").read_text(
        encoding="utf-8").count("normalize=pqn") == 1


def test_nonpositive_values_are_written_as_zero_in_mztab(lipid_arf, fake_measure, tmp_path):
    ds = lipid_arf.dataset
    ds.feature_matrix[0, ds.sample_names.index("C0_r0")] = -5.0      # 0 以下は欠測（エンジンの定義）
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"]))
    assert "error" not in body, body
    assert _sml_row(tmp_path / "reports" / "pathway" / body["run_id"], "PC 34:1")[14] == "0.0"


def test_tool_subject_of_collapses_replicates_in_compare_scopes(monkeypatch, tmp_path, fake_measure):
    """反復注入（1 個体 × 2 反復）が個体にまとまる: tool が compare_scopes へ渡す subject_of を捕まえる。"""
    from tests.test_stats_results import _ds
    s = session_state.AnalysisSession()
    monkeypatch.setattr(session_state, "session", s)
    ds = _ds(groups=("C", "P"), per_group=3, reps=2, n_qc=0)
    ds.assay_kind = "lipid"   # 種別はデータセット（ハンドル）ごと
    ds.analysis_dir = str(tmp_path)
    ds.feature_annotations = {"f0": {"name": "PC 34:1", "ontology": "PC"},
                              "f1": {"name": "LPC 18:1", "ontology": "LPC"}}
    s.dataset = ds
    seen = []
    real = tools.compare.compare_scopes
    monkeypatch.setattr(tools.compare, "compare_scopes",
                        lambda *a, **k: (seen.append(k.get("subject_of")), real(*a, **k))[1])
    groups = {"group_a": ["C0_r0", "C0_r1", "C1_r0", "C1_r1", "C2_r0", "C2_r1"],
              "group_b": ["P0_r0", "P0_r1", "P1_r0", "P1_r1", "P2_r0", "P2_r1"],
              "group_a_label": "C", "group_b_label": "P"}
    body = json.loads(tools.pathway_project(**groups, pathways=["remodeling"]))
    assert "error" not in body, body
    mapping = seen[0]
    assert mapping["C0_r0"] == mapping["C0_r1"] != mapping["C1_r0"]
    assert len({v for k, v in mapping.items() if k.startswith("C")}) == 3


def test_qc_injections_never_reach_the_mztab(monkeypatch, tmp_path, fake_measure):
    _qc_session(monkeypatch, tmp_path)
    from metabolomix.tools.stats_tools import dataset_preprocess
    pre = json.loads(dataset_preprocess(drift_mode="off", blank_min_ratio=None, detection_min_rate=None,
                                        max_qc_rsd=None, max_d_ratio=None, normalize="none"))
    assert pre["n_qc"] == 4
    body = json.loads(tools.pathway_project(**_GROUPS, pathways=["remodeling"], matrix_id=pre["matrix_id"]))
    assert "error" not in body, body
    text = (tmp_path / "reports" / "pathway" / body["run_id"] / "input.mztab").read_text(encoding="utf-8")
    assert "QC" not in text
    assert text.count("assay[") >= 4


def test_group_with_too_few_units_after_collapse_is_bad_request(monkeypatch, tmp_path, fake_measure):
    from tests.test_stats_results import _ds
    s = session_state.AnalysisSession()
    monkeypatch.setattr(session_state, "session", s)
    ds = _ds(groups=("C", "P"), per_group=1, reps=2, n_qc=0)     # 各群 1 個体 × 2 反復
    ds.assay_kind = "lipid"   # 種別はデータセット（ハンドル）ごと
    ds.analysis_dir = str(tmp_path)
    ds.feature_annotations = {"f0": {"name": "PC 34:1", "ontology": "PC"},
                              "f1": {"name": "LPC 18:1", "ontology": "LPC"}}
    s.dataset = ds
    body = json.loads(tools.pathway_project(group_a=["C0_r0", "C0_r1"], group_b=["P0_r0", "P0_r1"],
                                            group_a_label="C", group_b_label="P"))
    assert body["error"]["code"] == "PATHWAY_BAD_REQUEST"
    assert body["error"]["details"]["n_units"] == 1
    assert fake_measure == []


def _replicate_session(monkeypatch, tmp_path):
    from tests.test_stats_results import _ds
    s = session_state.AnalysisSession()
    monkeypatch.setattr(session_state, "session", s)
    s.assay_kind = "lipid"
    ds = _ds(groups=("C", "P"), per_group=3, reps=2, n_qc=0)
    ds.analysis_dir = str(tmp_path)
    ds.feature_annotations = {"f0": {"name": "PC 34:1", "ontology": "PC"},
                              "f1": {"name": "LPC 18:1", "ontology": "LPC"}}
    s.dataset = ds
    return {"group_a": ["C0_r0", "C0_r1", "C1_r0", "C1_r1", "C2_r0", "C2_r1"],
            "group_b": ["P0_r0", "P0_r1", "P1_r0", "P1_r1", "P2_r0", "P2_r1"],
            "group_a_label": "C", "group_b_label": "P"}


def test_units_follow_the_matrix_not_a_fixed_collapse(monkeypatch, tmp_path, fake_measure):
    """反復のまとめは行列の units に従う: collapse_replicates=False の行列なら注入ごと（A8-V60）。"""
    groups = _replicate_session(monkeypatch, tmp_path)
    seen = []
    real = tools.compare.compare_scopes
    monkeypatch.setattr(tools.compare, "compare_scopes",
                        lambda *a, **k: (seen.append(k.get("subject_of")), real(*a, **k))[1])
    from metabolomix.tools.stats_tools import dataset_preprocess
    pre = json.loads(dataset_preprocess(collapse_replicates=False, blank_min_ratio=None,
                                        detection_min_rate=None, max_qc_rsd=None, max_d_ratio=None))
    body = json.loads(tools.pathway_project(**groups, pathways=["remodeling"], matrix_id=pre["matrix_id"]))
    assert "error" not in body, body
    assert body["n_units"] == {"C": 6, "P": 6} and body["groups"] == {"C": 6, "P": 6}
    assert seen[-1]["C0_r0"] != seen[-1]["C0_r1"]
    # matrix_id を省けば直近の dataset_preprocess の行列（まとめない行列）のまま
    latest = json.loads(tools.pathway_project(**groups, pathways=["remodeling"]))
    assert latest["matrix_source"] == "latest_preprocess" and latest["n_units"] == {"C": 6, "P": 6}
    pre = json.loads(dataset_preprocess(collapse_replicates=True, blank_min_ratio=None,
                                        detection_min_rate=None, max_qc_rsd=None, max_d_ratio=None))
    collapsed = json.loads(tools.pathway_project(**groups, pathways=["remodeling"]))
    assert collapsed["matrix_id"] == pre["matrix_id"]
    assert collapsed["n_units"] == {"C": 3, "P": 3}
    assert seen[-1]["C0_r0"] == seen[-1]["C0_r1"]
