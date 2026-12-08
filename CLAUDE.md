# CLAUDE.md

このファイルは、このリポジトリで作業する Claude 向けの地図。**全体スキャンの代わりに読む**。

## このリポジトリは何か

MS-DIAL（LC-MS リピドミクス／メタボロミクス解析ソフト）の出力を読み、LLM から使える形で
公開する **MCP サーバ `ms-data-parser`**。ツール 57・リソース 2・リソーステンプレート 1。
GUI の外では読めない圧縮 MessagePack と独自バイナリを解し、解析そのものをサーバ側で回して
要約だけを返す（生の行列を LLM の文脈に載せない）。

**入口は 2 つで、合流点は「MS-DIAL の解析フォルダ」**（全体設計 `docs/superpowers/specs/2026-11-06-overhaul-overview-design.md`
§2）。GUI で解析済みのフォルダを読む入口（`list_data_files` → `load_dataset` → 同定 / キュレーション /
前処理 / 比較）と、生データから MS-DIAL Console を回してそのフォルダを作る入口（`pipeline_*`。メソッドファイルの
用意は `console_method_*`）を**対等に扱う**（2026-10 の「主経路と補助」は改めた）。どちらから来ても、その先は同じ 1 本の鎖を通る。
`MCP_INSTRUCTIONS` の ENTRY POINT の判定は変えない: まずフォルダに MS-DIAL を動かした形跡（`.arf` 等の出力）が
あるかを確かめ、あれば下流へ進み、無ければ `pipeline_run` で Console を回す（判定はユーザー判断 2026-10-07）。
Console の前の許可は指示にも道具の説明にも書かない（利用者の存在や同意を前提にした文言は 2026-11-16 に除いた。
利用者の決定。`tests/test_instructions_text.py` が "PERMISSION"・"consent"・"the user" の不在を縛る）。
Console の入口が作るのは極性ごとの解析フォルダと受領で、`pipeline_status` が `completed` / `partial` になったら
`load_dataset(pipeline_path=…, polarity=…)` で GUI の入口と同じ鎖へ合流する（D 段 2026-11-09）。
ASSAY KIND（脂質か一般代謝物か）は `load_dataset` の後に `record_objective(assay_kind=...)` で確定する
（記録は読み込み済みのデータセットが要るため）。意味論の要約は `load_dataset` の戻り値の `caveat`。

**読む形式** — `.arf`（アライン後・サンプル別ピーク。サンプル間比較の主データ源）/
`.arf2`（スポット代表カタログと注釈）/ `.dcl`（デコンボリュー
ション済み MS/MS。MessagePack ではない独自バイナリ）/ `.EIC.aef`（クロマトグラム）/
**mzTab-M 2.0**（標準交換形式。Console 経路が産み、`DatasetState` の正準入力になる）。
サイドカー（`*_tags.xml` `.mddata` `.mdproject`）はタグと試料クラスの取得に読む。
生の測定ファイル（`.wiff`/`.raw` 等）のスペクトルは解さない。取得時刻のメタデータだけ読み（`metabolomix/rawmeta/`。取得順・群と取得順の重なり・試料の表の注入順）、本体は MS-DIAL Console への入力として扱う。
MSLipidMapper（R）が書く**パスウェイ測定 JSON-LD**も読む（`pathway_project`）。

**やること** — (a) **統計エンジン**（`metabolomix/analysis/stats/`）による前処理/QC（ブランク・検出率・QC RSD・D-ratio の足切り、
QC の LOESS ドリフト補正、正規化、反復注入の個体へのまとめ）・PCA（QC は投影）・moderated t（既定。Welch ほかも）による
2 群・多群・2 因子の比較と、`changed` / `unchanged` / `inconclusive` の判定（「有意でない」は「変わっていない」ではない）・BH-FDR、(b) 同定の標準化と裏取り（GOSLIN 正規化・RefMet/LIPID MAPS
ID・MSI レベル・`.dcl` の実スペクトル照合）、(c) EIC の描画（`dataset_plot`）、(d) **生データ起点の統括（対等なもう一方の入口）**
——raw を run の中へ配置して極性ごとに MS-DIAL Console を回し、解析フォルダを mzTab-M と照合して受領
（`results/receipt.json`）を書くまでを永続 run として自動で進める（`pipeline_run`。中断・訂正をまたいで冪等）。
pipeline は統計を計算しない（前処理・PCA・比較・品質レポートの工程と v1 の統計の鎖は D 段で消した。2026-11）。

差次的エクスポートの列定義は別リポジトリ（massbank-context）との契約を兼ねる。加えて、
目的（objective）とレポートはツール経由で**解析フォルダ配下の `reports/`** に読み書きする
（文献検索と知識の蓄積の層は 2026-11 に消した。種ノートは vault の `archived-knowledge/` へ移した）。
**システム調整以外のデータ解析の記録は、生データと同じ解析フォルダ側の `reports/` に置く契約**で、
リポジトリ側には書かない（旧 `analyses/` はバグとして廃止。2026-10-09）。

クライアントは Claude Desktop / Claude Code と、別リポの WebUI（下記「関連リポジトリ」）。

## コマンド

```bash
./setup.ps1 -Dev                                   # 初回のみ（pwsh）。.venv を作り pytest も入れる
.venv/Scripts/python.exe -m pytest tests -q
```

- **リポジトリルートから `pytest` で実行する**。`-m unittest discover -s tests -t .` は
  これより少なく拾う（`test_dataset_state.py` `test_console_runner.py` `test_mztab_tools.py` 等、
  pytest 関数形式で書かれたファイルは `unittest.TestCase` を継承しないため拾えない）。
  **テストの数はここに書かない**。pytest の出力が正準（写しだけが腐るため）。
- MCP サーバ起動: `.venv/Scripts/python.exe server.py`（既定 stdio）。
- パーサ単体の CLI: `python -m metabolomix.arf.reader --file <path> --export <csv>` など（`docs/cli.md`）。
- パスウェイ投影（`pathway_*`）を使うときだけ、初回に `Rscript r/setup.R`（renv の仮想環境 `r/` を
  `r/renv.lock` から復元。R 本体のライブラリには入れない）。上流 MSLipidMapper の版を上げるときは
  `r/` で `renv::install("systemsomicslab/MSLipidMapper@<commit>")` → `renv::snapshot()` し、
  `renv.lock` をコミットする（`r/renv/settings.json` の `snapshot.type` は `all`。この仮想環境は
  専用なので、ライブラリにあるものをそのまま記録する）。

**Python は `.venv` の Python を使う**（`./setup.ps1 -Dev` が作る。実行ポリシーで止まるときは
`powershell -ExecutionPolicy Bypass -File setup.ps1 -Dev`。uv があれば `uv.lock` どおり、無ければ標準 venv + `requirements-dev.lock.txt`。
spec 2026-10-15）。依存を変えるときは `pyproject.toml` を直し `uv lock` → `pyproject.toml` 冒頭
コメントにある `uv export` → コミット（`tests/test_dependency_lock.py` が書き出し忘れを捕まえる）。
`PyMuPDF` に上限を付けてあるのは、1.28.2 が Windows / py3.14 で `import mupdf` に失敗するため。
`[tool.uv] package = false` は外さない（editable install が worktree に main のコードを掴ませる）。
**開発者は setup を `-Dev` 付きで再実行する**（付けずに再実行すると `uv sync --no-dev` が
ぴったり同期するので pytest が `.venv` から消え、全ツリーで pre-commit が壊れる）。
worktree は自前の `.venv` を持たず main ツリーの `.venv` を共有する（pre-commit と
`new-worktree.sh` がそれを選ぶ）。worktree でのテストは main ツリーの `.venv` で回す
（`<main>/.venv/Scripts/python.exe -m pytest tests -q`）。Claude Code 用の `.mcp.json` は追跡外（`.gitignore`）で、
setup が無ければ作る。追跡されている `.vscode/mcp.json` も `.venv` を指す（VS Code から使うには
先に setup を済ませておく）。

環境変数（すべて任意。起動ごとに変わるものだけを残す。spec 2026-11-06 §7.4）:
`LIPIDMIX_CONFIG`（下記の設定ファイルの場所の上書き。worktree とテストが使う）/
`LIPIDMIX_TRANSPORT` `LIPIDMIX_HOST` `LIPIDMIX_PORT`（HTTP 待受）/
`LIPIDMIX_PLOT_OUTPUT`（描画系ツールの戻り値。既定 `image`。Plotly で自分で描く
クライアント＝Use-LLLM は `payload` を置く）。
置き場所とサーバの振る舞いは環境変数でなく設定ファイルに書く: `[paths] reports_dir`（解析フォルダ
配下 `reports/` より先に試す記録の書き込み先。未指定が既定で、そのとき記録は直近のデータセットの
解析フォルダ（`DatasetState.analysis_dir`）配下 `reports/` だけに書く。設定も無く、データセットも
無ければ `missing_state("dataset", ["load_dataset"])`）`[paths] library_cache`（照合用 SQLite キャッシュの置き場所。既定は
**設定ファイルのフォルダ**の `data/.library-cache`）
`[server] max_dataset_handles`（データセットのハンドルの上限。既定 8）`[server] caveat_mode`
（意味論ダイジェスト。`digest` 既定 / `off`。他の値は `CONFIG_INVALID`）
`[output] max_table_rows`（戻り値の中の表に残す行数。未指定が既定で、そのとき戻り値は変わらない。文脈の小さい
クライアント向け。`core/output_limits.py` が `handle_dispatch.install` の包みの中で全ツールの戻り値に掛ける。
`read_report` には掛けない）`[output] max_read_chars`（`read_report` が 1 回に返す表の行の文字数の上限。既定 20,000）
`[msdial] min_free_commit_gb`（Console を起こす前に測る commit の空きの下限。既定 8、0 で測らない。
下回っても止めず `LOW_COMMIT_MEMORY` の警告だけ）。
設定ファイルが読めないとき、記録・ハンドル・ライブラリのツールは `CONFIG_INVALID` の封筒を返し
（`mcp_errors.config_invalid_as_envelope`）、ダイジェストだけは送出せず `digest` で続けて問題を 1 行添える。

**外部資産の場所は設定ファイルだけで指す**（spec 2026-10-06・2026-11-06 §7.4。資産の場所の
環境変数は読まない）。リポジトリ直下の `lipidmix.local.toml`（追跡外。雛形 `lipidmix.example.toml`）の
`[msdial] exe` と `[library] msp_positive` `msp_negative` `lbm` と
`[mslipidmapper] rscript` `browser` `mslipidmapper_api_url` `api_token`。脂質ライブラリ（`.lbm2`）の
キーは `[library] lbm` の 1 つで、Console の LBM の自動解決（メソッドの宣言 → MsdialWorkbench の
ビルド生成物 → この設定 → 実行体のフォルダ）と pipeline の `library_mode="msp_then_lbm"`（ここ**だけ**を
読む）の両方が読む。旧 `[msdial] lbm` が残っていれば `CONFIG_INVALID`（`[library] lbm` へ移すよう案内する）。
`[library] lbm` から採った LBM は、どの経路の戻り値・エラー・receipt でもファイル名だけを示す
（保存する run の記録は絶対パスのまま）。キーと値の種類（`path` / `text` / `int`）の正準は
`user_config.SETTINGS` で、`text` と `int` はパスとして解かない（`user_config.NON_PATH_SETTINGS`）。
`pathway_*` は `mslipidmapper_api_url` の研究室サーバを先に使い、使えなければローカルの R へ回す（`pathway/bridge.py` `run_bridge`）。読むのは `metabolomix/core/user_config.py`
の `get_setting` だけで、各リゾルバは `os.environ` を直に読まない。設定ファイルは呼ばれる
たびに読むので再起動は要らない。テストは conftest が `LIPIDMIX_CONFIG` をテストごとの tmp の中の
存在しないパスへ向けている（手元の設定ファイルを掴ませず、既定のキャッシュをリポジトリに作らない）。
設定が要るテストは `tests/config_fixtures.py` の `use_config`（`unittest.TestCase` は `config_env`）で
tmp に書いて指す。

**研究室の参照ライブラリは外部流出禁止**。本体はリポジトリの外に置いて設定ファイルで指し、
パスを追跡対象の文書・テストに書かない。本体とキャッシュの拡張子は `.gitignore` が
置き場所を問わず無視し、`tests/test_gitignore_library.py` がその網を縛っている。
照合の上位候補（化合物名・スコア）がツール戻り値に出るのは許容されている。

## 構成と、触るときの鉄則

ルート直下の `.py` は `server.py` と `check.py` の 2 つだけ。実装は `metabolomix/` にある。

**パッケージ名は `metabolomix`（2026-10-06 に `lipidmix` から改名）だが、外部契約は旧名のまま**:
環境変数 `LIPIDMIX_*`、MCP リソース URI `lipidmix://`、描画データの形式名
`lipidmix.<名前>.vN`（Use-LLLM が読む）、設定ファイル `lipidmix.local.toml`。
これらを `metabolomix` に揃えるのは将来の検討事項で、変えるなら移行期間と下流の同時更新が要る。
新しく足すものもこの規則に合わせる（新しい環境変数も `LIPIDMIX_` で始める）。

```
metabolomix/core/      FastMCP インスタンス・設定・セッション状態・パス解決・共通ヘルパ（依存グラフの leaf）。
                    極性の別名（pos / + など）の正規化は polarity_names.py の 1 か所
metabolomix/msdial/    MS-DIAL 固有サイドカー（*_tags.xml / .mddata）・同定・ピーク検証・サンプル因子
metabolomix/analysis/  入力形式に依存しない数値処理（前処理/QC・PCA・差次的解析・エクスポート契約）。
                    統計エンジンの結果の登録と読み替えは stats_results.py（`as_two_group` が compare の記録の 1 対比を
                    2 群の形にして、書き出し・図・特徴検索に渡す）、記録は stats_records.py、`dataset_analysis_run` v2 の要約は stats_run_summary.py。
                    最初の概観（`dataset_overview`。既定の `load_dataset` は返さず、`overview=True` のときだけ読み込みの最後にも返す）の事実の組み立ては overview.py、品質の純計算は stats/quality.py。
                    `dataset_compare(output_path=...)` の全行の表（差次的エクスポートの契約とは別物）は compare_table.py。
                    v1 の外部の表（MAF・mwTab・xlsx）と correlate の読み取りは external_tables.py
metabolomix/analysis/stats/  統計エンジン（MCP にもセッションにも依存しない純計算。data（StudyData）・preprocess・design・
                    limma（moderated t）・compare・composition・pca・plsda（PLS-DA と VIP。spec v2 の解析の種類。交差検証と並べ替えは独立な単位〔design.block / subject_id〕でまとめる）・confounding・
                    spec_v2（analysis-spec.v2 の正規化と実行）・external）。
                    `core.session_state` / `core.mcp_core` / `tools.*` を import しない。MCP の入口は tools/stats_tools.py
                    （dataset_preprocess / dataset_compare / dataset_pca）。行列の登録と前処理の記録は共有の非ツール部品
                    tools/_matrix_store.py（pathway_project も同じものを通る）
metabolomix/plots/     描画 payload の組み立てと matplotlib 描画（volcano / eic / render）
metabolomix/{arf,arf2,pai2,dcl,eic}/   形式ごとの reader.py（パーサ）。MCP ツールを持つのは dcl/tools.py だけ
metabolomix/mztab/     mzTab-M リーダ・DatasetState 構築
metabolomix/dataset/   MS-DIAL 解析フォルダ（.arf / .arf2 ほか）から DatasetState を作る adapter の部品（まずファイルの選択）。
                    データセットを開く入口は opening.open_dataset だけ（load_dataset が呼ぶ）
metabolomix/library/   参照ライブラリ（.dbs / .msp）の読み取りと永続 store。
                    形式ごとに分けないのは、2 つが同じレコード形と同じ store を
                    共有する 2 つの入口にすぎないため（spec 2026-09-19）
metabolomix/console/   MS-DIAL Console 実行層（job_manager / runner / execution / method_file / output_collector）。
                    機械全体で Console を 1 本にするロック（machine_slot.py。設定ファイルのフォルダの
                    `data/.msdial-console.lock`。待つ間 `pipeline_status` は `waiting`）、mzML の切れの検査（raw_integrity.py）、
                    失敗の見立て（failure_diagnosis.py。msdial.log から原因と疑わしいファイル）、
                    `-i` に渡す試料の表（input_csv.py。実験情報シートの群・役割・注入順の CSV。フォルダを渡すと
                    Console は各ファイルを別の群にする）、
                    Console が読むメソッドのキーと型の照合表（method_keys.py。pipeline の要求の `method_overrides` を
                    検査する。上流の ConfigParser.cs から写したもので、上流を上げたら照らし直す。現用の Console の
                    ビルドが読まないキーは `NOT_IN_CURRENT_BUILD` で断る。Console を作り直したら照らし直す）。
                    MCP の入口は pipeline と tools/console_tools.py（メソッドファイルの候補と雛形）
metabolomix/rawmeta/   raw の取得時刻のメタデータ（.wiff の OLE・mzML・Thermo .raw・Bruker .d・Agilent .d の AcqData/Contents.xml・.wiff2 は同じ幹の .wiff。読めないファイルがあっても読めた分の取得順は残す。スペクトルは解さない。stdlib と core/atomic_io だけに依存）と、
                    ISA / mwTab の試料の表から因子の列付きの sample-manifest.v2 を組む部品。MCP の入口は
                    list_data_files(all_files=True) と tools/sample_sheet_tools.py（pipeline_sample_sheet）
metabolomix/pipeline/  生データフォルダ起点の統括（受付 request/inputs/store・独立 worker が回す engine・
                    工程 handler の service・再開/取消の recovery・受領の receipt と完了の点検 alignment_check・
                    load_dataset へ渡す session_handoff）。run は作る時にメソッドと試料の表を `<極性>/source/` へ写し、
                    以後は写しだけを読む。run のフォルダを `pipeline_run` に渡すと処理し直し（`derived_from`。r2 の 11）
metabolomix/handoff/   Console 成果物の受け渡しスキーマ（analysis-job.json）
metabolomix/curation/  アラインメントのキュレーション（証拠収集・機械判別・フラグ記録・ビューア HTML）
metabolomix/pathway/   MSLipidMapper 連携（最小 mzTab-M の受け渡し・Rscript ブリッジ・JSON-LD 読み取り・隣接比較）
metabolomix/quant/     定量（内部標準の正規化・極性の統合・特徴の選別）。規則は任意のプラグイン `[quant] rules`（docs/quant-rules-plugin.md）
metabolomix/tools/     形式に紐づかない MCP 公開層（入口・試料・目的・レポート・リソース）
```

- **`server.py` は薄いファサード**。import 副作用で `@mcp.tool` を登録し、`from ... import *`
  （各モジュールの `__all__` ＝そのモジュールのツール名）で公開面を再エクスポートするだけ。
  新しいツールを足すときは、実体を該当モジュールに書き `__all__` に載せる。
- **`server.py` をルートから動かさない**。`.mcp.json` / `.vscode/mcp.json` が絶対パスで指している。
- **可変状態の正準は `metabolomix.core.session_state`（`session`）**。`server.<name>` は
  スナップショット束縛にすぎないので、差し替え・モンキーパッチは必ず正準モジュール側に当てる。
  **データの探索先（旧 `DATA_DIR`・`LIPIDMIX_DATA_DIR`）は無い**（B-2b で消した。
  `tests/test_no_asset_env_vars.py` が固定している）: `list_data_files` は `directory` 必須で、
  パスを省いたツール（`dcl_*`・`library_*`）は直近のデータセット（または `dataset_handle`）が覚えた
  `.arf2` / `.dcl` を使う（`dataset/artifacts.py` `artifact_path` と `tools/_holder.py` `alignment_paths`）。
  直近が無い・閉じたなら `missing_state("dataset", ["load_dataset"])`で、`data/` や開いている
  別のハンドルへは落ちない。記録（objective・レポート・図・パスウェイ）の置き場所は
  `mcp_core._report_dir_candidates(holder)`（設定の `[paths] reports_dir` → データセットの
  `analysis_dir` 配下 `reports/`。`holder` は呼び出し側が渡す）。例外は定量の記録（`reports/quant/`）で、
  再開（`quant/resume.py`）が読み直す鎖なので、設定によらずいつも解析フォルダ側に書く。キュレーション
  （`.arf2` の隣の `curation/`。`curation/flags.py` `curation_dir`）も同じ例外: 判断の記録は次の `load_dataset` が
  `.arf2` の隣から読み戻す鎖で、レビューと候補の保存先もそこに付く。**`reports_dir` を設定しても解析フォルダに
  書かれる**ので、解析フォルダを使い回す評価は、回ごとに `curation/` に増えたファイルを片付ける。
- **`metabolomix.core.mcp_core` は leaf**。ここから `metabolomix.<形式>.tools` や `metabolomix.tools.*` を
  import してはならない（循環）。
- **セッションにパーサ別のスロットは無い**（旧 `session.arf` / `.arf2` / `.pai2` / `.eic` は B-2b で
  消した。`tests/test_session_namespaces.py` が固定している）。読み込んだものはすべて `DatasetState` として
  ハンドルの登録簿に住む。共有の無修飾スロットを作らない（別の読み込みが進行中の解析を無言で消すため）。
- **読み込んだデータセットはすべて `metabolomix/core/handles.py` の登録簿にハンドルとして
  住み、対話のセッションは直近のハンドルを指すだけ**（spec 2026-10-22・2026-11-06 §5）。
  `session.dataset` / `session.library` は `current_handle_id` のハンドルを読む property で、
  `session.dataset = ds` は `ds` を新しいハンドル（`source.kind="session"`）として足して直近に
  する（同じ実体の代入し直しは何もしない）。**入力から開いたハンドルは読み込みの指定（入力・試料の表・
  除外・前処理の手順・比較と PCA の指定）として設定ファイルのフォルダの `data/handles/` に残り**
  （`tools/_handle_store.py`。r2 の 8）、データセット・行列・結果はそのキャッシュ。上限
  （`max_dataset_handles`）はメモリに置くデータセットの数で、超えたら古く使ったものを追い出し
  （`DatasetHandle.evict`）、次に `handle.dataset` を読むときに記録から読み直す（入力が変わっていれば
  `DATASET_HANDLE_STALE`）。再起動の後も ID を渡せば記録から開き直す（`registry.get` / `peek`）。
  記録の無いハンドル（`session.dataset = ds`・定量の派生）は追い出さない。定量の派生は上限に数えない
  （`counts_toward_limit`。数えると、ほかのチャットに自分のハンドルを閉じさせる）。空けられなければ
  `DATASET_HANDLE_LIMIT`（待つか上限を上げる。閉じる勧めもハンドルの一覧も出さない）。ほかのハンドルを覗くだけの処理は `handle.loaded_dataset`（読み直さない）を読む。
  直近のハンドルが閉じられたら `session.dataset` は `None`
  （`missing_state`）で、開いている別のハンドルへ黙って落とさない。`handles.registry` は
  module 修飾で読む（conftest がテストごとに差し替える）。
  `dataset_handle` を受けるツールは `metabolomix/tools/_holder.py` の `resolve_holder` が返した
  ものを読み、`session_state.session` を直に読まない（閉じたハンドルを対話のセッションへ
  黙って落とさない）。**すべての同期のツールは `core/handle_dispatch.py` の `install` が包み、
  受付（`pending_loads.jobs`）のスレッドで回す**（イベントループで道具を呼ばない。r2 の 10）。
  引数に `dataset_handle` を持つツールは、ハンドルを渡した呼び出しはそのハンドルの、**渡さない
  呼び出しも直近のハンドルがあればそのロックの下で**回す（同じデータセットへの対話と
  再解析の呼び出しが重ならない）。**MCP 経由でハンドルを省けるのは、開いているハンドルが 1 つで
  それが直近のときだけ**で、2 つ以上なら `needs_input`（`dataset_handle` を尋ねる。r2 の 8）。
  呼び出しの後はロックの下でハンドルの記録を書き直す（`handles.persist`）。渡さない呼び出しは `session_state.pinned_handle` で
  ロックを取ったハンドルに固定され、途中で直近が切り替わっても別のハンドルを触らない。
  ハンドルが無ければ受付のスレッドでそのまま動く。ロックを待つ間に直近のハンドルが
  閉じられたら、ツールを呼ばずに `missing_state` を返す。新しく `dataset_handle` を足す
  ツールもこれに従う。**`dataset_handle` を持たないのに `session.dataset` / `.library` を
  （ヘルパー経由でも）読むツールは `handle_dispatch.SESSION_READERS` に載せる**——載せないと
  ロックを取らずに読み、別のスレッドの `library_load` が閉じた store や書き換え
  途中の行列を掴む。自身のソースで読むものは `tests/test_session_handle_unification.py` が
  捕まえるが、ヘルパー経由の読み取りは捕まらない。スレッドに縛られる資源（sqlite3 の接続
  など）はスレッドをまたいで使える形で持ち、閉じるのと使うのはハンドルのロックで直列にする。
  `library_load` → `load_dataset` の順なら、セッション自身のライブラリは新しいハンドルへ
  移る（写さない。閉じたあと古いライブラリへ落ちない）。
- **解釈規則の選択軸はハンドルごとのアッセイ種別 `DatasetState.assay_kind`**（`lipid` / `metabolite` /
  `unknown`、既定 `unknown`）。`session.assay_kind` は直近（または固定中）のハンドルの値を読む
  property にすぎない。`record_objective(assay_kind=...)` は直近か渡したハンドルへ書き、
  `load_dataset` は解析フォルダの目的ファイルから読み戻す。データセットを開く前に記録した種別は、
  最初に直近になるハンドルへ引き継ぐ。脂質名文法は脂質アッセイでしか成り立たないので、
  ダイジェスト（`assay_digest()`）がここで分岐する。**`caveat_emitted` の bool だけに
  戻さない**——ダイジェストは種別ごとに 1 回（`caveat_emitted_kinds`）。`load_dataset` が（種別の確定より
  先に）まず `unknown` で出し、`record_objective(assay_kind=...)` が確定した種別のものを 1 回だけ届ける。
  `pathway_project` は種別で止めない（`lipid` でなければ `notes.assay_kind` に前提を書くだけ）。
- **どのツールも 20 秒（`handle_dispatch.CALL_WAIT_SECONDS`）で終わらなければ受付番号を返す**（r2 の 10）。
  `_wrap_call` が `job_…` の受付番号を返し、結果は `job_status(job_id=...)` で引く（`core/pending_loads.py` の
  `PendingJobs`。`load_dataset` の `load_id` と `dataset_load_status` と同じ形。引く側は最長
  `pending_loads.POLL_WAIT_SECONDS` 待つ）。**待つ秒数の引数（旧 `wait_seconds`）を足さない**——待ちは道具が
  決める（古い呼び出しの `wait_seconds` は `core/retired_arguments.py` が外して `notes` に書く）。受付と待ちを
  自分でする道具は `handle_dispatch.OWN_WAIT`（`load_dataset` / `dataset_load_status` / `job_status`）。
  仕事はハンドルのロックを終わるまで持つ（`DatasetHandle.running_job` に受付番号）。**ほかの呼び出しの
  ロック待ちは `handle_dispatch.HANDLE_LOCK_WAIT`（15 秒。呼び出しの待ちより短い）で打ち切り、ツールを呼ばずに
  `HANDLE_BUSY`**（走っている仕事を名指す）を返す——上限なく待つと、クライアントが諦めた呼び出しが後から
  黙って効く。長くかかると分かっているツール（`handle_dispatch.LONG_RUNNING`。`pathway_project`
  `dataset_homolog_check`）だけはロックが空くまで待つ（受付番号を返してあるので）。2 つのハンドルを取る
  ツールは `acquire_all` で同じ上限を使う。
- **`MCP_INSTRUCTIONS` は 4,000 字以内**（Claude Code はサーバの指示を 4,096 字で切り、後半は届かない。
  `tests/test_instructions_text.py` が縛る）。入口の判定・種別・記録の置き場所・並列の作法のように
  ツールをまたぐ規則だけを置き、1 つのツールの細部はそのツールの説明と output-format へ書く。
- **前提状態が無いときは例外でなく機械可読な封筒を返す**:
  `{"error": {"code": "missing_state", "state": ..., "required_tools": [...], "message": ...}}`
  （`metabolomix/core/mcp_errors.py` の `missing_state`）。クライアントはこれを読んでリプレイする契約。
- **reader の MessagePack Key インデックスの正解表は `docs/schema/*.md`**（MS-DIAL の C# クラス
  `[Key(N)]` から抽出した Key 番号表。上流のコミットと欠番も記載してある）。
  インデックス定数を変える前に必ず参照する。推測で直さない。
- **PCA の正準は統計エンジンの `metabolomix/analysis/stats/pca.py`（`dataset_pca`）**。計算本体は
  `metabolomix/analysis/pca.py` の `run_pca_fit_subset`（`dataset_plot(kind="species_pca")` も使う）。v1 の `run_pca` と
  `.arf` から行列を組む `build_pca_matrix` は D 段で消えた（`tests/test_analysis_pca.py` が `arf/reader.py` に束縛を残さないことを固定）。
- **対話の統計の結果は `ds.stat_matrices`（行列）と `ds.results`（`kind` が `compare` / `stat_pca`）に住む**。消費側
  （書き出し・根拠バンドル・図・特徴検索）は `compare` の記録を直に読まず、`stats_results.as_two_group` で対比を 1 つ選んだ
  2 群の形で読む（`contrast_id`、または特徴検索が出す `result_id#contrast_id`。省いて読める対比が複数なら
  `as_two_group` の `CONTRAST_REQUIRED` を `tools/_contrast_choice.py` の `contrast_envelope` が `needs_input` にする。
  交互作用を差の差として読むのは書き出しだけ＝`allow_interaction=True`）。行列・結果は除外・試料の表の更新・データの
  入れ替えで古くなる（`dataset_exclude` は行列も捨てる）。`dataset_analysis_run` の v2 は状態を持たず、spec だけで再現する自己完結の実行。
  利用者に尋ねる問いは `mcp_errors.needs_input`（エラーではない封筒。`retry_tools` は答えを入れて呼び直せるツール:
  `argument` があればその引数に、無ければ `field` の spec の路に `value` を入れ、`patch: true` なら `value` の
  「引数名 → 値」の dict のとおりに引数を置き換える〔null は外し、ほかはそのまま〕。正準は `docs/output_format/core.md`）。
  v1 の前処理・2 群比較（`dataset_service` / `differential.two_group_test`）と pipeline からの結果の引き継ぎは D 段で消した
  （`differential.py` に残るのは volcano の点列だけ）。
- **差次的エクスポートの列定義は `metabolomix/analysis/export_contract.py` が唯一の正準**。
  `dataset_export_differential` がここを使い、**別リポジトリ（massbank-context）との契約**でもある。列の追加・改名・並べ替えは
  `CONTRACT_VERSION` の引き上げと下流の同時更新なしにやってはいけない（統計エンジンの結果だけは、列を変えずに
  `stats_meta_lines` のメタ行を足す。`unit` は `subject` / `injection` / `mixed`）。
- **ツールの戻り値を肥大させない**。戻り値はそのまま LLM の文脈を占め、結論が埋没する。
  守るべき決まりごと:
  - JSON は `metabolomix.core.serialization.json_payload()` で返す（`json.dumps(..., indent=2)`
    を書かない。実測で戻り値の 15〜57% が空白だった）。
  - 行が並ぶ一覧は `arf2/reader.py format_spots_as_table()` の TSV（列名 1 回）。
  - float は丸めてから返す（既定 repr は 17 桁出る）。座標点列は `round_floats()`。
  - 全ツールに `structured_output=False` を付ける。付けないと FastMCP が outputSchema を
    導出し、MCP が同じ内容を content と structuredContent の**両方**で送る（＝2 倍）。
  - 座標配列など巨大な中間データは payload から外してセッションに保持する
    （図保存ツールがそこから読む）。
  - 図は座標を LLM に渡すより**サーバで描いて画像で返す**ほうが 2 桁安い
    （volcano 実測: 点列 183,578 字 ≒数万トークン → PNG 327 画像トークン）。
    画像トークンは `幅×高さ/750` なので dpi は上げない（`plots/render.py`）。
- **`metabolomix/pipeline/` は独立 worker プロセスが回す層**。守るべき決まりごと:
  - **`pipeline/{engine,worker,service,recovery,store,receipt}.py` はグローバル session を import しない**
    （`metabolomix.core.session_state` / `metabolomix.core.mcp_core` / `metabolomix.tools.*`。
    `tests/test_pipeline_engine.py` の AST テストが固定している）。進行状況は
    `pipeline-run.json` だけに住む。
  - **`core/atomic_io.py` と `core/process_control.py` と `core/user_config.py` は stdlib だけの leaf**。
    別プロセスの worker が最初に import するので、重い依存を持ち込まない。
    `core/detach_relay.py`（`launch_detached` が起こす中継。worker を起こしてすぐ終わる）も
    この leaf だけを import する。
  - **run record の `results` は追記専用**（`store._assert_results_append_only` が
    既存要素の書換えを拒否する）。永続化する pipeline 内のパスは `pipeline_root` 相対
    （ただし単位の `inputs` は単位の根 `unit_root` 相対。`store.relativize_unit_inputs`）。
  - **`pipeline_status` は読取専用**。生存確認 probe の失敗を「死んでいる」と読まない。
  - **Console の自動再試行は行わない**。やり直しは `rerun_upstream=true` の明示が要り、
    そのときは新しい attempt ディレクトリを作る（前回の終了証跡・ログを上書きしない）。
  - 工程の実行順の正準は `engine.build_stages` の計画順（`record["stages"]` の挿入順ではない）。
    単位（極性）ごとの `prepare_input:<p>` → `upstream:<p>` → `validate_outputs:<p>` を要求の順に並べ、
    受領 `receipt` は必ず最後。ある単位の失敗は他の単位を止めない（run は `partial`）。
  - **旧 v1 の run（`pipeline-run.v1`）は読むだけ**。`pipeline_status` と `load_dataset` は読め、`pipeline_resume` /
    `pipeline_cancel` は `PIPELINE_RUN_LEGACY` で断る（engine に旧形式の分岐を持たせない）。
  - **受領・戻り値・エラーで研究室の参照ライブラリはファイル名と sha256 だけ**（run の記録の `inputs` は絶対パスのまま）。
  - `store`（`_patch_request_id_with_retry`）と `recovery`（`prepare_resume`）は
    それぞれ自分の保存経路を `STATE_REVISION_CONFLICT` の有限回リトライで覆う。
    `engine` は長い区間を跨ぐ保存（`mark_stage_running` /
    `commit_stage_outcome`、`_save_with_retry`）だけをリトライで覆い、
    それ以外の `save_run` 直呼び出しは読み直しを挟まずコンフリクトを
    そのまま伝播する——ただしいずれも load してすぐ save するだけの
    短い区間なので、伝播した先は worker が死に、次の resume が状態を
    作り直すことで自己修復する。

## ドキュメントの地図（用途別に読み分ける）

| 知りたいこと | 見る場所 |
|---|---|
| ツールの引数・用途（`tests/test_readme_links.py` が一覧と件数を実登録と突き合わせている） | `USAGE.md` |
| 出力フィールドの**意味**（行の粒度・脂質名文法・必須注意） | `docs/output_format/core.md` ＋ トピック別（`dataset` `dcl` `eic` `identity` `mztab` `library` `curation` `pathway` `reanalysis` `quant`）。MCP リソース `lipidmix://docs/output-format[/{topic}]` としても配信 |
| ツールが**どのファイルのどの関数をどの順に呼ぶか** | `docs/workflow/`（対象範囲の線引きと内訳は `index.md` が正準。`tests/test_workflow_docs.py` が実登録と突き合わせている）。行番号は書かない規約 |
| **生データ → Console → 解析フォルダ → 前処理・比較**の一気通貫の順序 | `docs/workflow/pipeline.md`（上流と受領）→ `docs/workflow/dataset.md`（`load_dataset(pipeline_path=…, polarity=…)`）→ `docs/workflow/dataset_analysis.md`。旧設計の [docs/superpowers/specs/2026-09-03-end-to-end-pipeline-design.md](docs/superpowers/specs/2026-09-03-end-to-end-pipeline-design.md) は昇格させない過去の記録（上流は D、下流は B/C/A で置き換えた。同文書 §9） |
| MessagePack の Key 番号 | `docs/schema/*.md` |
| パーサ単体の CLI（フラグ一覧と実行例） | `docs/cli.md` |
| 文献由来の設計候補（採択済み） | [docs/research-backlog.md](docs/research-backlog.md)（正準は vault 側。仕組みは spec 2026-09-14） |
| 設計判断の経緯・調査で判明した事実・完了した作業の記録 | `docs/HISTRY.md`（綴りはこのまま。**追跡外＝ローカル専用ログ**） |
| 未完了のタスク | `docs/task.md`（**追跡外**。未完了だけを置く。ステータス = TODO/DOING/HOLD/BLOCKED） |
| 過去の設計書・計画書 | `docs/superpowers/{specs,plans,notes}/` |
| **利用者から見た**入口の分岐と、経路ごとの強制順序／オプション分岐の全体像 | `C:\Users\yuu18\Documents\KnowledgeVault\30_Projects\ms-data-parser\ms-data-parser-flow.md`（**リポジトリ外**・Obsidian vault。維持義務は「作業の記録と Git」） |

## テストの規約

- 腐敗防止テストが効いている。壊すと落ちる:
  - `tests/test_workflow_docs.py` — `docs/workflow/` が挙げるパス・関数名を AST で実在検証し、
    対象ツール数を実登録数と突き合わせる。
  - `tests/test_removed_tools_not_mentioned.py` — 消したツールの名前が入口の文書（README / USAGE / DEPLOY /
    CLAUDE / `docs/workflow` / `docs/output_format` / `docs/cli.md`）と `metabolomix/` の文字列・コメントに
    単語として残らないことを縛る（`docs/superpowers/**` と `docs/schema/**` は対象外）。ツールを消したら、
    `REMOVED_TOOLS` に足して文面を直す。
  - `tests/test_instructions_text.py` — `MCP_INSTRUCTIONS` と意味論の要約が、登録されたツールの名前だけを語る。
  - `tests/test_package_layout.py` — 移動で静かに壊れる `BASE_DIR` 起点の解決と、
    ルート直下の `.py` が `server.py` `check.py` だけであることを縛る。
  - `tests/test_readme_links.py` — 入口文書（`README.md` `USAGE.md` `DEPLOY.md` `CLAUDE.md`）の
    相対リンクが実在するか、`USAGE.md` のツール集合・宣言件数が実登録と一致するか、
    CLAUDE.md 冒頭の規模表記が実登録と一致するかを検証する。
    加えて **README.md / CLAUDE.md に数量表現を書かせない**（正準は別文書にあり、
    写しだけが腐るため）。README は詳細を他文書へ委譲した要約なので、
    ポインタが切れると案内そのものが壊れる。
- `tests/test_server_registration.py` がツール/リソースの登録数と `ToolAnnotations` を検証する。
- **fixture はテスト自身が作る**。解析フォルダの `reports/` の実ファイルに依存させない
  （追跡外なのでユーザ環境依存の不安定テストになる。tmp に作った解析フォルダを `load_dataset(directory=...)` で開く流儀）。

## 作業の記録と Git

- 調査・実装をしたら `docs/HISTRY.md` に追記し、`docs/task.md` を更新する。
- **`docs/HISTRY.md` は追記専用**。日付見出しで区切って末尾に足し、既存の節は書き換えない。
  完了した作業の経緯はここに残す。
- **`docs/task.md` は未完了のタスクだけを置く**。完了したら HISTRY に記録して task.md からは
  消す（DONE の行を残さない）。後の作業で閉じた項目・前提が消えた項目も同様に消す。
  新しい残課題は該当する区分に足す。
- どちらも追跡外で git が競合を検出しないため、複数のエージェントが同時に走ると
  書き換えは後勝ちで静かに消える。**task.md の既存項目の書き換え・削除は、並列の
  エージェントがいないときに行う**。並列中は末尾への追記だけにとどめ、整理は後で行う。
- **フローが変わったら vault 側の流れ図も同じ作業の中で直す**。反映先は
  `C:\Users\yuu18\Documents\KnowledgeVault\30_Projects\ms-data-parser\ms-data-parser-flow.md`。
  対象は「利用者から見て何がどの順に起きるか」が変わる改修——入口の判定規則
  （`metabolomix/core/mcp_core.py` の `MCP_INSTRUCTIONS` の ENTRY POINT / ASSAY KIND）、
  pipeline の stage 列（`pipeline/engine.py` `build_stages`）、前提状態の連鎖（どのツールが
  どのツールを `missing_state` で要求するか）、経路の増減（新しい入口・新しい解析枝）、
  既定値の変更。**ツールの引数だけの変更は対象外**（正準は `USAGE.md`）。
  直したら末尾の出典行の日付も書き直す。
- この流れ図は**追跡外かつリポジトリ外**で、テストも git も腐敗を検出しない。
  後回しにすると、次のエージェントが古い流れ図を正しいものとして読む。
- `check.py` はスクラッチ（疑似ワークスペース）。一時検証コードをここに書き、通ったら適切な
  モジュールへ移して中身を消す。何もここに依存させない。
- **コミット時に全テストが自動で走る**（`.githooks/pre-commit`）。**所要は全テストの
  実行時間そのもので、数分かかる**。エージェントの既定コマンドタイムアウトを超えるので、
  自動化された `git commit` は最初からバックグラウンド実行にし、出力をファイルへ
  落として `FAILED` を後から引けるようにする。フックは index ではなく**作業ツリー**を
  検証するので、実行中にファイルを編集しない（その編集がそのテスト実行に混ざる）。
  クローン直後は `git config core.hooksPath .githooks` を 1 度実行して有効化する。
  迂回は `git commit --no-verify`（緊急時のみ）。
- `main` へのマージは `--no-ff`、`Merge <branch>: <日本語の要約>` 形式のマージコミット。
- マージ済みブランチは**ローカルのみ削除**し `origin` 側は残す。`push` は指示があっても都度確認する。

## 並列でエージェントを走らせるとき

作業ツリーを共有すると、片方の未コミット変更がもう片方のテスト結果に混ざり、HEAD も
断りなく動く。**エージェント 1 体につき worktree 1 本**に分ける。

```bash
sh scripts/new-worktree.sh <branch>    # .worktrees/ 配下に作る（/ は - に潰す）
git worktree remove .worktrees/<slug>  # 片付け
```

- **追跡外のものは worktree に来ない**: `data/` `.mcp.json`
  `docs/HISTRY.md` `docs/task.md`。テストはこれらに依存しない規約なので、
  新品の worktree でもテストは全数緑になる（実測で確認済み）。
- スクリプトが worktree 専用の `.mcp.json` を生成する。`command` は main ツリーの `.venv` の Python。`server.py` は**その worktree の
  もの**を指す（main を指すと、worktree のコードを編集しながら main の実装を試すことに
  なり、最も気づきにくい形で嘘をつく）。設定ファイル（`LIPIDMIX_CONFIG`。main ツリーの
  `lipidmix.local.toml` を、まだ無くても指す）は **main ツリー**を向けて分裂させない（データの探索先の環境変数は無い）。参照ライブラリのキャッシュは
  設定ファイルのフォルダに付くので、これで main ツリーのものを共有する。記録の書き込み先は
  指さない（記録は解析フォルダ側に付いて回る）。
- **記録は main ツリー側の `docs/HISTRY.md` / `docs/task.md` へ書く**（task.md は並列中なので末尾への追記だけ）。
  worktree には存在しない。
- `core.hooksPath` は worktree 間で共有され `.githooks/` は追跡対象なので、
  pre-commit は worktree でもそのまま効く。
- **`git stash` を使わない**。stash スタックは main チェックアウトと全 worktree で
  共有されており、別のエージェントの退避を pop しうる。退避が要るなら WIP コミットにする。
- 統合は main ツリーで直列に行う。

## 踏みやすい罠

- `.gitignore` に `*.txt` があるため、**新規の .txt は無言で追跡漏れする**（`git add -f` が要る）。
  例外は `requirements*.txt`（依存のロック）だけ。
- `r/renv/library/` は追跡外なので worktree には来ない。worktree で `pathway_*` を実機で試すときは、
  その worktree でも `Rscript r/setup.R` を実行する（renv のグローバルキャッシュから入るので速い）。
- `docs/HISTRY.md` `docs/task.md` `data/` `analysis/` `archives/` は追跡外。
  クリーンチェックアウトに無い前提で書く。
- `archives/` は 2026-07 に退避したローカル LLM エージェント・解釈精度評価のコード置き場
  （`local_llm_agent/` `interp_eval/` ほか）。**ライブ側からの参照はゼロ**。動かすには
  ルート＋当該フォルダを `PYTHONPATH` に載せる必要がある参照用の退避物。現行開発では触らない。
- `.arf` は同一フォルダに `DriftSpots.arf` と `PeakProperties.arf` が併存しうる。リゾルバは
  `PeakProperties.arf` を自動選択し、複数バッチが混在する場合はファイル名の
  `AlignmentResult_<timestamp>` で最新バッチを選ぶ。

## 関連リポジトリ

`Use-LLLM`（本リポジトリと同じ親ディレクトリに置く別クローン） — このサーバをローカル LLM ＋ WebUI から操作する**別リポの独立システム**。
本体の変更では基本的に触らない。往復（`missing_state` 封筒の解釈やツールカタログ）を疑うときだけ、
そちらのメモリ（`use-lllm-*`）を参照する。
