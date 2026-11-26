"""特性化テスト（安全網）: server の MCP 登録面を固定する。

server.py の分割リファクタ中、ツール/リソースの登録漏れや名前変化を即検出するための
スナップショット。挙動は変えない前提なので、ここが赤くなったら「外形が壊れた」合図。
`import server` が例外を出さないこと自体も回帰対象（循環 import 等の早期検出）。
"""
import asyncio

import server


# MCP 登録ツールの正準スナップショット（sorted）。
# EIC ツールは eicaef_* → eic_* に改称、eicaef_top_peak_tops は強度基準の
# eic_rank_by_max_intensity に置換。PAI2 の PCA 依存 2 ツール
# （pai2_get_top_metabolites / pai2_update_analysis_filter）は撤去。
# arf_re_pca は arf_parser（min_intensity/annotation_keyword を吸収）へ統合し撤去。
# pai2_inspect_metabolite_details は peak 語彙へ統一し pai2_inspect_peak に改称。
# Task18: 生データフォルダ起点の pipeline_plan/run/status/resume/cancel を追加(56→61)。
# v2メタボロミクス Task13: dataset_statistic を追加(61→62)。
# 対話経路S1: pipeline を経ずに解析行列を作る dataset_build_matrix を追加(62→63)。
# Task10: 参照ライブラリの MS/MS 照合 3 本を追加(63→66)。
# 配布更新: 通知だけでなく適用まで行う server_update を追加(66→67)。
# アラインメントのキュレーション: curation_review/submit/flags/view_data を追加(67→71)。
# キュレーションの候補付け: curation_suggest を追加(71→72)。
# 群別強度プロット: arf_plot_group_intensity を追加(72→73)。
# 群別強度プロットの保存: save_group_intensity_figure を追加(73→74)。
# 図の保存の一本化: save_figure に統合し旧 4 ツールを撤去(74→71)。
# 分子種ごとの図: arf_plot_species を追加(71→72)。
# 分子種 PCA: arf_pca_species を追加(72→73)。
# PCA のローディング図: plot_pca_loadings を追加(73→74)。
# パスウェイ投影: pathway_project / pathway_plot を追加(74→76)。
# EIC 検索の統合: eic_search_by_mz_range / eic_search_by_rt_range /
# eic_rank_by_max_intensity を spot ID 検索も持つ eic_search に統合(76→74)。
# DatasetState の特徴検索と目的の物質の判定: dataset_feature_search を追加(74→75)。
# 再解析のデータセットのハンドル: load_dataset / list / close を追加(77→80)。
# 照合の詳細: library_search / dcl_spot_spectrum を追加(80→82)。
# 再解析の統計の spec: dataset_analysis_run を追加(82→83)。
# 再解析の合否・同族列・関係・証拠の束・質量精度・新しい知見の候補と診断イオン(83→90)。
# 割れたアライメントスポットの検出: dataset_alignment_qc を追加(90→91)。
# 動かす道具と作る道具を分ける: server_update を撤去（更新は配布の写しのスクリプト。58→57）。
# B-2b Task 8: 旧 ARF / ARF2 / PAI2 / EIC のツール 26 本を撤去（82→56。計画の決めたこと 1）。
# B-2b Task 2: 入口を load_dataset 1 本にまとめ（旧 ARF の load_dataset・dataset_load・
# dataset_handle_open を統合）、dataset_handle_list / close を dataset_list / dataset_close へ改名（82→80）。
# B-3: 定量の 4 ツール（dataset_quant_preview / dataset_quant_apply / dataset_merge_polarities /
# dataset_select_features）を追加（統合時 56→60）。
# C 配線 Task 4: 統計エンジンの比較 dataset_compare を追加（60→61）。Task 9: 旧 v1 の 3 ツール（2 群比較・v2 統計・解析行列）を撤去（61→58）。
# D: 旧 Console 6 ツール（旧 Console 計画ほか）を pipeline へ吸収（59→53）。
# A: 最初の概観 dataset_overview を追加（58→59）。
# 枠組みの見直し A1: 長い読み込みの受付番号を引く dataset_load_status を追加（53→54）。
# 棚卸し D2: ISA / mwTab から raw フォルダの sample-manifest.v2 を作る pipeline_sample_sheet を追加（56→57）。
# 棚卸しの直し（担当 8）: 長い道具の受付番号を引く job_status を追加（統合時 57→58）。
EXPECTED_TOOLS = sorted([
    "list_data_files",
    "load_dataset",
    "dataset_load_status",
    "job_status",
    "dataset_list",
    "dataset_close",
    "dataset_status",
    "dataset_set_sample_metadata",
    "dataset_exclude",
    "dataset_quant_preview",
    "dataset_quant_apply",
    "dataset_merge_polarities",
    "dataset_select_features",
    "curation_review",
    "curation_suggest",
    "curation_submit",
    "curation_flags",
    "curation_view_data",
    "dataset_preprocess",
    "dataset_compare",
    "dataset_pca",
    "dataset_overview",
    "dataset_analysis_run",
    "dataset_export_differential",
    "dataset_export_evidence_bundle",
    "dataset_feature_search",
    "dataset_feature_relations",
    "dataset_claim_evidence",
    "dataset_alignment_qc",
    "dataset_mass_accuracy",
    "dataset_homolog_check",
    "dataset_novel_candidates",
    "dataset_sample_peaks",
    "dcl_spot_spectrum",
    "dcl_diagnostic_ions",
    "dcl_find_msms",
    "library_load",
    "library_match_feature",
    "library_msms_qualify",
    "library_plot_mirror",
    "library_search",
    "dataset_plot",
    "save_figure",
    "pathway_project",
    "pathway_plot",
    "record_objective",
    "write_report",
    "read_report",
    "pipeline_plan",
    "pipeline_run",
    "pipeline_status",
    "pipeline_resume",
    "pipeline_cancel",
    "pipeline_sample_sheet",
    "console_method_candidates",
    "console_method_template",
    "docs_read",
])

EXPECTED_RESOURCES = sorted([
    "lipidmix://docs/output-format",
    "ui://ms-data-parser/curation-viewer",
])

EXPECTED_TEMPLATES = sorted([
    "lipidmix://docs/output-format/{topic}",
])


def test_tool_count_is_stable():
    # ツール数の正準は EXPECTED_TOOLS。ここに数値リテラルを置くと、
    # ツール追加時に EXPECTED_TOOLS だけ更新されて数値が取り残される
    # （f981cf3 で実際に起きた）。
    tools = asyncio.run(server.mcp.list_tools())
    assert len(tools) == len(EXPECTED_TOOLS)


def test_registered_tool_set_is_b2_surface():
    tools = asyncio.run(server.mcp.list_tools())
    assert sorted(t.name for t in tools) == EXPECTED_TOOLS


def test_static_resources_snapshot():
    resources = asyncio.run(server.mcp.list_resources())
    assert sorted(str(r.uri) for r in resources) == EXPECTED_RESOURCES


def test_resource_templates_snapshot():
    templates = asyncio.run(server.mcp.list_resource_templates())
    assert sorted(t.uriTemplate for t in templates) == EXPECTED_TEMPLATES


def test_import_server_does_not_raise():
    # import server 自体が副作用で例外を出さないことの回帰（循環 import の早期検出）。
    import importlib

    importlib.reload(server)
