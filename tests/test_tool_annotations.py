"""全ツールが MCP 標準 annotations を宣言していることの回帰テスト。

汎用 MCP クライアントは annotations だけを見て承認要否とリプレイ安全性を決める。
annotations の無いツールはクライアント側で UNKNOWN 扱いになり、毎回承認待ちで
止まる。新しいツールを足したらここにも足すこと。

readOnlyHint の解釈: True は「何も変えない」＝ファイル・ネットワークを変更せず、
後の呼び出しの結果を変えるセッション状態（データセットのハンドルの開閉・除外・試料の表・
登録する行列・結果・図）も変えない。どれかを変えるツールは False にして、クライアントが
承認を求められるようにする（Use-LLLM は `load_dataset` などの承認をこの値で決めている）。
読んだ結果の控え（`library_match_feature` が `library.last_match` に置く直近の照合など、
次の読み取りの既定になるだけのもの）は変更に数えない。
状態の**前提**（何を先に呼ぶか）は missing_state の封筒で伝え、annotations では表さない。
"""
import asyncio
import unittest

import server

READ_ONLY = {"readOnlyHint": True}
LOCAL_WRITE = {"readOnlyHint": False, "destructiveHint": False, "idempotentHint": True}
# ファイルを書き、かつ冪等でない（同じ引数の再実行で結果が積み増される）。
# record_objective(add_subquestions=...) は既存 Q の最大+1 で採番して小問を追記する。
LOCAL_WRITE_APPEND = {"readOnlyHint": False, "destructiveHint": False, "idempotentHint": False}
# ネットワークへ出たうえでローカルを書き換える。二度目は「最新です」で止まる → 冪等。
REMOTE_WRITE = {"readOnlyHint": False, "destructiveHint": False,
                "idempotentHint": True, "openWorldHint": True}
# ファイルを消すが、二度目は何も残っていないので同じ状態に落ち着く → 冪等。
LOCAL_DELETE = {"readOnlyHint": False, "destructiveHint": True, "idempotentHint": True}
# 追記に加えて外部アプリのファイルを書き換える（curation_submit は flags.jsonl に追記し、
# MS-DIAL の _tags.xml の Misannotation を付け外しする。clear で外しうる）→ destructive・非冪等。
APPEND_AND_REWRITE = {"readOnlyHint": False, "destructiveHint": True, "idempotentHint": False}
# ネットワークへ出たうえでローカルに追記する（pathway_project は研究室サーバへ中間 mzTab-M を送り、
# 呼ぶたびに新しい run を作る）→ 非冪等・open world。
REMOTE_WRITE_APPEND = {"readOnlyHint": False, "destructiveHint": False,
                       "idempotentHint": False, "openWorldHint": True}

EXPECTED_ANNOTATIONS = {
    "dataset_export_evidence_bundle": LOCAL_WRITE,
    # --- データセット入口 ---
    "list_data_files": READ_ONLY,
    "dataset_status": READ_ONLY,
    # --- DatasetState 解析層 ---
    # readOnlyHint はファイル・ネットワーク・後の呼び出しを変えるセッション状態の変更の有無
    # （このファイル冒頭の規約）。
    # 前処理の記録を reports/stats/ に 1 件追記する（呼ぶたびに新しい記録＝非冪等。書き先が
    # 無ければ書かず、前処理は成功する）。行列は ds.stat_matrices へ置く。
    "dataset_preprocess": LOCAL_WRITE_APPEND,
    "dataset_compare": LOCAL_WRITE_APPEND,    # 比較の記録を 1 件追記する（dataset_preprocess と同じ）
    "dataset_pca": LOCAL_WRITE_APPEND,       # PCA の記録を 1 件追記する（dataset_compare と同じ）
    # 最初の概観。前処理と概観の記録を reports/stats/ に追記する（呼ぶたびに新しい記録＝非冪等）。
    "dataset_overview": LOCAL_WRITE_APPEND,
    # ファイルを書き、同じ引数なら同じ内容で上書きする → 冪等
    "dataset_export_differential": LOCAL_WRITE,
    # シートを読み検証してからセッション状態を一括反映する。外部副作用はセッション
    # 状態の更新のみ（ファイル書き込みは無い）が、同じシートの再送は同じ状態に
    # 落ち着く → destructive ではなく idempotent。
    "dataset_set_sample_metadata": LOCAL_WRITE,
    # 除外の足し引きはセッション状態だけを変える（ファイルは書かない）。同じ引数の再実行は同じ状態に
    # 落ち着く（add は理由を置き換えるだけ）→ 冪等。除外は可逆なので destructive ではない。
    "dataset_exclude": LOCAL_WRITE,
    # 特徴の検索と目標の判定。session も外界も書き換えない。
    "dataset_feature_search": READ_ONLY,
    # --- 再解析のハンドル（サーバのプロセス内の状態だけを変える） ---
    # open は呼ぶたびに新しいハンドルを作る → 非冪等。close はハンドルの状態を捨てる。
    "load_dataset": LOCAL_WRITE_APPEND,
    # 受付番号の読み込みを引くだけ（ハンドルの登録と直近の切り替えは読み込みが終わるときに済んでいる）。
    "dataset_load_status": READ_ONLY,
    "job_status": READ_ONLY,
    "dataset_list": READ_ONLY,
    "dataset_close": LOCAL_DELETE,
    # 再解析の spec のツール。output_path を渡したときだけ JSON を書く（同じ spec なら同じ内容）。
    # 統計を出すもの（analysis_run・novel_candidates・mass_accuracy）は呼ぶたびに reports/stats/ へ記録と全行の表を
    # 1 件足す（dataset_compare と同じ）→ 非冪等。
    "dataset_analysis_run": LOCAL_WRITE_APPEND,
    "dataset_claim_evidence": LOCAL_WRITE_APPEND,      # 呼ぶたびに統計の記録を 1 件書く（PM レビューの 19）
    "dataset_novel_candidates": LOCAL_WRITE_APPEND,
    "dataset_alignment_qc": LOCAL_WRITE,
    # 呼ぶたびに統計の記録（step sample_peaks）と全行の表を 1 件書く → 非冪等。output_path を渡せば TSV の写しも書く。
    "dataset_sample_peaks": LOCAL_WRITE_APPEND,
    # 定量: preview は読むだけ。apply / merge / select は呼ぶたびに新しい記録とハンドルを足す（追記）。
    "dataset_quant_preview": READ_ONLY,
    "dataset_quant_apply": LOCAL_WRITE_APPEND,
    "dataset_merge_polarities": LOCAL_WRITE_APPEND,
    "dataset_select_features": LOCAL_WRITE_APPEND,
    # spot_id で判定すると、その特徴の同定の証拠の水準をデータセットに置き換える（同じ規則なら同じ状態＝冪等）
    "library_msms_qualify": LOCAL_WRITE,
    "dataset_homolog_check": READ_ONLY,
    "dataset_feature_relations": READ_ONLY,
    "dataset_mass_accuracy": LOCAL_WRITE_APPEND,
    "docs_read": READ_ONLY,
    "dcl_diagnostic_ions": READ_ONLY,
    # --- Console のメソッドファイル（計画・実行・状態は pipeline 系） ---
    # メソッドファイルを作る。同じ引数なら同じ結果 → 冪等
    "console_method_template": LOCAL_WRITE,
    # 読み取り専用だが、同じ入力なら結果は変わらない（idempotent）ことも明示している。
    "console_method_candidates": {"readOnlyHint": True, "destructiveHint": False, "idempotentHint": True},
    # --- pipeline系（生データフォルダ起点、Task18）。statusだけ読取専用。
    # 他4件は同一request_idの再送・二重cancelが同じ結果に落ち着くためidempotent。
    "pipeline_plan": LOCAL_WRITE,
    "pipeline_run": LOCAL_WRITE,
    "pipeline_status": READ_ONLY,
    "pipeline_resume": LOCAL_WRITE,
    "pipeline_cancel": LOCAL_WRITE,
    # ISA / mwTab を sample-manifest.v2 にして raw フォルダへ書く。既存は overwrite=True が要り、同じ引数の再実行は同じ表になる。
    "pipeline_sample_sheet": LOCAL_WRITE,
    # --- DCL ---
    "dcl_find_msms": READ_ONLY,
    # --- 参照ライブラリ（MS/MS スペクトル照合） ---
    # library_load は SQLite キャッシュを書くので唯一 False。同じ元ファイルなら
    # 同じ store になる（sha256 キー）→ idempotent。
    "library_load": LOCAL_WRITE,
    "library_match_feature": READ_ONLY,
    "library_plot_mirror": READ_ONLY,
    "library_search": READ_ONLY,
    "dcl_spot_spectrum": READ_ONLY,
    # --- 読み取り系 ---
    "read_report": READ_ONLY,
    # --- ローカル書き出し（同じ引数なら同じパスへ上書き＝idempotent） ---
    "record_objective": LOCAL_WRITE_APPEND,  # add_subquestions が追記で積み増す
    "write_report": LOCAL_WRITE,
    "save_figure": LOCAL_WRITE,
    "dataset_plot": LOCAL_WRITE_APPEND,  # ds.figures と species_pca の結果をメモリに登録する（ファイルは save_figure）
    # --- キュレーション。review は呼ぶたびに新しい review-<id>.json/.html を作る（pipeline_run と同じ「毎回新しい成果物を生む」性質なので idempotent ではない）。
    # submit は flags.jsonl に追記する。 ---
    "curation_review": LOCAL_WRITE_APPEND,
    "curation_submit": APPEND_AND_REWRITE,
    "curation_flags": READ_ONLY,
    "curation_view_data": READ_ONLY,
    "curation_suggest": LOCAL_WRITE_APPEND,
    # --- パスウェイ投影（MSLipidMapper）。project は呼ぶたびに新しい run を作る（非冪等）。
    # 両方とも [mslipidmapper] mslipidmapper_api_url の研究室サーバへ出うる。plot は run 内の PDF を
    # 同じパスへ上書きし、ローカルの描画でも unpkg.com へ出る。 ---
    "pathway_project": REMOTE_WRITE_APPEND,
    "pathway_plot": REMOTE_WRITE,
}


def actual_annotations():
    tools = asyncio.run(server.mcp.list_tools())
    out = {}
    for tool in tools:
        ann = tool.annotations
        out[tool.name] = (
            None
            if ann is None
            else ann.model_dump(mode="json", by_alias=True, exclude_none=True)
        )
    return out


class ToolAnnotationTests(unittest.TestCase):
    def test_expectation_covers_every_registered_tool(self):
        self.assertEqual(set(actual_annotations()), set(EXPECTED_ANNOTATIONS))

    def test_every_tool_declares_annotations(self):
        missing = [name for name, ann in actual_annotations().items() if not ann]
        self.assertEqual(missing, [], f"annotations 未宣言のツール: {missing}")

    def test_annotations_match_the_expected_table(self):
        actual = actual_annotations()
        for name, expected in EXPECTED_ANNOTATIONS.items():
            self.assertEqual(actual[name], expected, name)

    def test_tools_that_write_to_a_given_path_are_not_read_only(self):
        """書き出し先の引数（`output_path` など）を持つツールは、渡せばファイルを書く（既存を置き換えうる）。
        readOnlyHint=True だと、読み取り専用を承認なしで通すクライアントが黙って上書きを許す。"""
        writers = {"output_path", "output_dir", "output_file", "out_path", "save_path"}
        tools = asyncio.run(server.mcp.list_tools())
        offenders = sorted(t.name for t in tools
                           if writers & set((t.inputSchema or {}).get("properties", {}))
                           and t.annotations is not None and t.annotations.readOnlyHint)
        self.assertEqual(offenders, [], f"書き出し先の引数を持つのに readOnlyHint=True: {offenders}")

    def test_external_network_tools_also_declare_open_world(self):
        """openWorldHint が無いと汎用クライアントがネットワークゲートを迂回する。"""
        actual = actual_annotations()
        for name in ("pathway_project", "pathway_plot"):
            with self.subTest(tool=name):
                self.assertIs(actual[name]["openWorldHint"], True)


if __name__ == "__main__":
    unittest.main()
