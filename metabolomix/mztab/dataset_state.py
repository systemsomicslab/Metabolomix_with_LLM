"""DatasetState: mzTab-M を読んだ後の正準モデル。spec §11 参照。

解析フォルダで読んだものも mzTab-M で読んだものも同じ形で、ハンドルの登録簿に住む（`session.dataset` は直近のハンドルを読む）。
"""
from __future__ import annotations

import re
import uuid
from pathlib import Path

import numpy as np

from metabolomix.core import file_digest
from metabolomix.mztab import identity as mztab_identity
from metabolomix.mztab import msp_inchikey
from metabolomix.mztab.identity import _INCHIKEY_RE, derive_inchikey
from metabolomix.mztab.reader import extract_abundance_matrix
from metabolomix.mztab.validator import detect_quantification_measure, validate_mztab

# assay メタデータ MTD 行のキーパターン。`assay[N]-<suffix>`（ms_run_ref 等）と、
# 表示名を運ぶ素の `assay[N]` を区別する。
_ASSAY_BARE_RE = re.compile(r"^assay\[(\d+)\]$")
_ASSAY_SUFFIX_RE = re.compile(r"^assay\[(\d+)\]-(.+)$")
# abundance 列名から assay 番号を取り出す（reader.py の _ABUNDANCE_RE と同じ規則）。
_ABUNDANCE_ASSAY_RE = re.compile(r"abundance_assay\[(\d+)\]", re.IGNORECASE)
# assay[N]-custom[M] が運ぶ CV term（MS-DIAL の実出力形式）。
_CV_TERM_RE = re.compile(r"^\[([^\]]*)\]$")
_ACCESSION_INJECTION_ORDER = "MS:4000089"
_ACCESSION_BATCH = "MS:4000088"
# `MTD id_confidence_measure[N]` の宣言行パターン。N は固定順が既定だが、
# `manualAssigned` があると上流（MztabFormatExport.cs `SetIdConfidenceMeasure`）が
# 9本目を追加するため、列を N の位置決め打ちで読んではいけない——ここで宣言行から
# 名前を引き、対応表でキーへ変換する。
_MEASURE_DECLARATION_RE = re.compile(r"^id_confidence_measure\[(\d+)\]$")

#: 宣言名 → スネークケースキーの対応表。[1] の総合スコアは best_id_confidence_value /
#: best_id_confidence_measure で既に持っているので、ここでは "total_score" として
#: 識別だけしておき、_extract_confidence_measures 側で除外する。
_CONFIDENCE_MEASURE_NAMES: dict[str, str] = {
    "MS-DIAL algorithm matching score": "total_score",
    "Retention time similarity": "retention_time_similarity",
    "Retention index similarity": "retention_index_similarity",
    "m/z similarity": "mz_similarity",
    "Simple dot product": "simple_dot_product",
    "Weighted dot product": "weighted_dot_product",
    "Reverse dot product": "reverse_dot_product",
    "Matched peaks count": "matched_peaks_count",
    "Matched peaks percentage": "matched_peaks_percentage",
    "CCS similarity": "ccs_similarity",
}


def _parse_cv_term(value: str | None) -> tuple[str | None, str | None]:
    """`[CV,ACCESSION,name,value]` から accession と値を取り出す。"""
    m = _CV_TERM_RE.match((value or "").strip())
    if not m:
        return None, None
    parts = [part.strip() for part in m.group(1).split(",")]
    if len(parts) < 4:
        return None, None
    return parts[1], parts[3]


def _parse_measure_declaration_name(value: str | None) -> str | None:
    """`MTD id_confidence_measure[N]` の値 `[,, X, ]` から宣言名 X を取り出す。

    `_parse_cv_term` と構文は同じ `[a, b, c, d]` 形だが、拾う位置が違う
    （こちらは name が 3 番目=index 2。`_parse_cv_term` は accession/value 用）ので
    専用に持つ。
    """
    m = _CV_TERM_RE.match((value or "").strip())
    if not m:
        return None
    parts = [part.strip() for part in m.group(1).split(",")]
    if len(parts) < 3:
        return None
    return parts[2] or None


def _snake_case(name: str) -> str:
    """未知の measure 宣言名をスネークケース化する（対応表に無い名前を落とさないため）。

    英数字以外の連続をアンダースコアに畳み、小文字化するだけの単純な変換。
    ``"CCS similarity"`` → ``"ccs_similarity"`` のような既知の対応表エントリと
    同じ形に揃う程度で十分（厳密な自然言語処理はしない）。
    """
    return re.sub(r"[^0-9a-zA-Z]+", "_", name.strip()).strip("_").lower()


def _build_confidence_measure_key_map(metadata: dict) -> dict[str, str]:
    """`MTD id_confidence_measure[N]` の宣言群から `{N(str): スネークケースキー}` を作る。

    宣言が無い（`id_confidence_measure[N]` 行が無い、または名前を取り出せない）
    index は対応表に含めない——値があっても引けないので無視される。
    """
    key_map: dict[str, str] = {}
    for key, value in metadata.items():
        m = _MEASURE_DECLARATION_RE.match(key)
        if not m:
            continue
        name = _parse_measure_declaration_name(value)
        if not name:
            continue
        key_map[m.group(1)] = _CONFIDENCE_MEASURE_NAMES.get(name, _snake_case(name))
    return key_map


def _extract_confidence_measures(evidence: dict, measure_key_map: dict[str, str]) -> dict[str, float]:
    """SME 行（`evidence`）から `id_confidence_measure[2..]` のサブスコアを回収する。

    `[1]`（total_score）は `best_id_confidence_value` / `best_id_confidence_measure`
    が既に持っているので、ここでは含めない。値が `null`（パーサが None に正規化
    済み）の列も含めない——「取得したが空」と「無い」を区別する必要が無いぶんの
    単純化（この dict 自体が「取れたものだけ」を表す）。
    """
    if not evidence or not measure_key_map:
        return {}
    measures: dict[str, float] = {}
    for index, key in measure_key_map.items():
        if key == "total_score":
            continue
        value = _to_float(evidence.get(f"id_confidence_measure[{index}]"))
        if value is None:
            continue
        measures[key] = value
    return measures


class DatasetState:
    """mzTab-M 読み込み後の正準モデル。多変量解析の共通入口。"""

    def __init__(self):
        self.source_format: str = "mztab"
        # assay_kind: 脂質（lipid）か一般代謝物（metabolite）か、未確定（unknown）か。解釈規則の選択軸。
        # `record_objective(assay_kind=...)` が書き、`load_dataset` が解析フォルダの目的ファイル
        # （reports/*.objective.md）から読み戻す。派生（quant の複製）は親の値を引き継ぐ。指紋には入れない。
        self.assay_kind: str = "unknown"
        self.source_files: dict[str, str] = {}          # path -> sha256
        self.quantification_measure: str | None = None  # peak_height | peak_area_above_zero
        self.quantification_confidence: str | None = None
        self.feature_matrix: np.ndarray | None = None   # shape (n_features, n_samples)
        self.sample_names: list[str] = []                # assay 表示名（無ければ abundance 列名にフォールバック）
        self.sample_assay_ids: list[str] = []            # sample_names と同じ列順の assay ID
        self.feature_ids: list[str] = []                # SMF_ID 列
        self.assay_metadata: dict = {}                  # assay_id -> MTD 情報
        self.feature_metadata: dict = {}                # smf_id -> {name, mz, rt, inchikey, ...}
        # feature_candidates: smf_id -> [SME候補, ...]（rank昇順）。
        # feature_metadata が持つのは rank 最上位の1件だけ。dataset_feature_search の
        # 目標照合と同定の確かめは rank 1 以外の候補（別の adduct・別の化合物）も
        # 照らすので、候補を捨てずに持つ——最上位だけを残すと、狙った adduct と違う
        # 候補が最上位に付いた特徴を「同定なし」としか言えなくなる。
        self.feature_candidates: dict = {}
        # feature_annotations: smf_id -> SML 由来のラベル。
        # **証拠ではない。** MS-DIAL は Text DB 由来の同定を SME に書かない
        # （MztabFormatExport.cs `ShouldWriteSmeLine` が
        # `IsTextDbBasedRepresentative` を除外する）ので、Text DB 運用では
        # SML が唯一の同定情報源になる。
        # feature_metadata / feature_candidates とは**別スロット**に隔離する——
        # ここへ混ぜると、MS1 注釈だけで同定の証拠があるように読まれる。
        self.feature_annotations: dict = {}
        self.sml_rows: list[dict] | None = None
        self.sme_rows: list[dict] | None = None
        self.validation_result: dict = {}
        self.inchikey_coverage: dict = {}
        # evidence sidecar（spec §10.1）。mzTab-M は非ゼロ値が実測か gap-fill かを
        # 区別しないので、隣接 `.arf` から (特徴 × サンプル) の検出状態を補う。
        # 42,840 セル規模になるため dict ではなく bool 行列で持ち、戻り値には出さない。
        # feature_matrix と同じ (n_features, n_samples) の並び。取り込めなかった場合は
        # None のまま残し、feature_qc に理由を書く（0 件と混同させない）。
        self.detected_mask = None
        self.feature_qc: dict = {}
        # per_sample_mz: 特徴 ID → {試料名: その試料で**検出された**（gap-fill でない）セルの m/z}。
        # 隣接 `.arf` の注入ごとの実測 m/z（`evidence.apply_evidence` が載せる）。質量精度の
        # 注入順の傾向（`dataset_mass_accuracy` の `injection_trend`）の材料。指紋には入れない
        # （検出マスクと違い入力ではなく付随の証拠。`result_state.dataset_fingerprint`）。
        # 取り込めなかった場合は None（空の辞書と混同させない）。
        self.per_sample_mz: dict[str, dict[str, float]] | None = None
        # per_sample_rt: 試料ごとのピークの RT（分）の (n_features, n_samples) float 行列
        # （feature_matrix と同じ並び。gap-fill のセルも .arf の値。セルが無ければ NaN）。
        # 解析フォルダ（.arf）から読んだデータセットと、mzTab-M を隣の `.arf` と照合できた
        # データセット（`evidence.apply_evidence`）が持つ。`dataset_sample_peaks` の材料。
        # 指紋には入れない。照合できなかった mzTab-M は None（値が無い。0 行列と混同させない）。
        self.per_sample_rt: np.ndarray | None = None

        # --- ジョブ由来フィールド（load_dataset(job_path=...) で設定） ---
        # job_path: analysis-job.json の絶対パス。mzTab-M を直接指定した場合は None。
        self.job_path: str | None = None
        # artifact_paths: role -> [絶対パス, ...] のマップ。
        # Console 出力の ARF / DCL / EIC へのルックアップに使う。
        self.artifact_paths: dict[str, list[str]] = {}

        # --- 解析状態フィールド（dataset_preprocess / dataset_pca / dataset_compare が設定） ---
        # 統計エンジンの行列と結果は stat_matrices と results に住む。
        # roles: {sample_name: "sample"|"qc"|"blank"}。試料の表と根拠バンドルの役割。
        self.roles: dict[str, str] = {}
        # sample_meta: {sample_name: {role, batch, batch_source, run_order}}。
        # 根拠バンドルの試料表（注入順）と試料の表示の材料。
        self.sample_meta: dict = {}
        # last_pca / last_differential: 直近結果の全量。戻り値には要約だけを載せ、
        # 全量はここに置く（CLAUDE.md の戻り値肥大禁止）。
        # 読むのは dataset_export_differential と dataset_plot（pca / loadings / volcano）。
        self.last_pca = None
        self.last_differential = None
        # figures: dataset_plot の kind -> 最後に作った図の記録
        # {"kind", "payload", "title", "result_id", "result"（volcano の全点。描画用）, "caption"}。
        # save_figure(kind=...) がここから描く。**指紋に含めない**（派生物であって入力ではない）。
        # 結果から作った図（pca / loadings / volcano）は、その結果が古くなったとき
        # `result_state.invalidate_results` が捨てる。
        self.figures: dict[str, dict] = {}
        # discarded_figures: `invalidate_results` が捨てた図の kind -> 捨てた理由（変わったもの。`exclusion` や
        # 試料の表の列名）。save_figure が「描いたことが無い」（missing_state）と「古くなって捨てた」
        # （STALE_FIGURE と理由）を見分ける印で、dataset_plot が同じ kind を描き直すと消える。指紋に含めない。
        self.discarded_figures: dict[str, list[str]] = {}

        # --- 同一性と来歴（metabolomix/analysis/result_state.py が読み書きする） ---
        # dataset_id: この DatasetState 実体の ID。結果の provenance が指す先で、
        # 「別のデータセットで計算した結果」を持ち込ませないための鍵になる。
        self.dataset_id: str = f"ds_{uuid.uuid4().hex}"
        # metadata_revision: 実験情報（サンプルメタデータ）を適用するたびに増える。
        self.metadata_revision: int = 0
        # sample_metadata_rows: 明示的に与えられた実験情報シートの行（Task 9）。
        # 無いうちは None で、役割・バッチはサンプル名からの推定に頼る。
        self.sample_metadata_rows = None
        # sample_ids: sample_metadata_rowsのsample_id列を、sample_namesと同じ順で
        # 保持する安定ID。apply_metadataだけが書く。表示名（sample_names）は
        # 上書きしない——比較定義・出力はsample_idsを、表示・群選択の見た目は
        # 引き続きsample_namesを使い分けられるようにするための別スロット。
        self.sample_ids: list[str] = []
        # results: result_id -> 結果全量。図・エクスポートが「どの結果か」を
        # 名指しで選べるようにする（last_* は現在の既定を指すだけの別名）。
        self.results: dict = {}

        # --- 出所の信用度（metabolomix/mztab/loading.py が設定する） ---
        # source_verification: verified（終了証跡と hash で裏取り済み）/
        # legacy_unverified（ジョブ経由だが証跡が無い・一致しない）/
        # direct_unverified（.mzTab を直接読んだ）。pipeline は verified だけを受ける。
        self.source_verification: str = "direct_unverified"
        # exploratory_only: 完了していない実行（または検証を通っていない pipeline の単位）の出力。
        # 比較も書き出しもできるが、欠けた検体を「その群に無い」と読み違えうるので、書き出しと図に
        # 探索専用の印を付ける。exploratory_reason はその理由（書き出しのメタ行に載る 1 行）。
        self.exploratory_only: bool = False
        self.exploratory_reason: str | None = None
        # assay_sources: {abundance 列名: 実行時に予定した raw のパス}。
        # 完了ゲート（console/validation.map_assays）と同じ対応関係。
        self.assay_sources: dict = {}

        # --- MS-DIAL 解析フォルダ由来（metabolomix/dataset/msdial_adapter.py が設定する） ---
        # msdial_samples: 試料ごとの {file_id, name, arf_file_name, group, role, file_type,
        # batch, injection_order}（.mddata を読めたときだけ。無ければ None）。
        self.msdial_samples: list[dict] | None = None
        # sample_raw_paths: sample_names と同じ順の raw のパス（job / pipeline の解析フォルダが、
        # 正準 mzTab-M の `ms_run[N]-location` から与える。無ければ None。試料名で引けなかった
        # 試料は None）。`.mddata` が無い Console の出力でも対応表と結べるようにする。
        self.sample_raw_paths: list[str | None] | None = None
        # ion_mode_majority: .arf2 の ion_mode の多数（positive / negative。決められなければ None）。
        self.ion_mode_majority: str | None = None
        # artifact_sha256: 読んだ成果物のパス -> sha256。
        self.artifact_sha256: dict[str, str] = {}
        # analysis_dir: 解析の記録（レポート）の置き場所を決める基準のフォルダ。`dataset.opening` が
        # 読み込みで入れる——解析フォルダのアダプタは選んだ `.arf` のフォルダ、mzTab-M のアダプタは
        # mzTab-M のフォルダ。指紋（`result_state.dataset_fingerprint`）には入れない
        # （入力ではなく置き場所なので、データを動かしても結果が古くならない）。
        self.analysis_dir: str | None = None
        # library_record: 同定に使った参照ライブラリの記録（Task 6）。
        self.library_record: dict | None = None
        # feature_tags / curation_flags: 特徴ごとのタグとキュレーションのフラグ（Task 5）。
        self.feature_tags: dict[str, list[str]] = {}
        self.curation_flags: dict | None = None
        # load_notes: 読み込み時に分かった注記（.mddata が無い等）。
        self.load_notes: list[str] = []
        # theoretical_mz_source: SME の theoretical_mass_to_charge の出所。`mztab`（mzTab-M の SME の値。
        # job / pipeline を解析フォルダで読んだときは照合した mzTab-M から写したもの）/ `formula_adduct`
        # （mzTab-M と照合しない解析フォルダ。注釈の組成式と付加体から計算した値。`dataset.opening`）/
        # `mixed`（出所の違う 2 極性を統合したもの）。SME の候補のキーは mzTab-M の経路と同じ集合に
        # 保つので、出所は候補ではなくここに置く。指紋には入れない。
        self.theoretical_mz_source: str = "mztab"
        # theoretical_mz_computed: SME（rank 1）の理論 m/z を組成式と付加体から計算して入れた特徴 ID
        # （`dataset.opening._fill_formula_theoretical_mz`。統合は `positive:<id>` へ付け替える）。根拠バンドルが
        # その候補の `theoretical_mass_to_charge` を写さない（mzTab-M の値と混ぜない）ために特徴ごとに持つ。
        self.theoretical_mz_computed: set[str] = set()
        # excluded_samples / excluded_features: `dataset_exclude` が持つ除外（名前または特徴 ID -> 理由）。
        # 解析の状態であって入力ではないので指紋（`result_state.dataset_fingerprint`）には入れない
        # （`sample_meta` の編集と同じ扱い）。前処理（`dataset_analysis`）が行列から外す。
        self.excluded_samples: dict[str, str] = {}
        self.excluded_features: dict[str, str] = {}
        # identity_requalified: 特徴 ID -> `library_msms_qualify` で判定し直した同定（`analysis.identity_evidence.
        # record_requalification`。`{verdict, rule_hash}`）。同定の証拠の水準を MS-DIAL の判定より先に決める
        # （今の同定と同じ物質を目標にした判定だけ。名前と InChIKey は MS-DIAL のまま）。
        self.identity_requalified: dict[str, dict] = {}
        # quant_state: 定量の工程（metabolomix/quant）が置く受け渡し。統計側は normalized / method / unit と、統合した
        # データセットの polarity_runs / source_sample_names を読む（読み手の一覧は docs/output_format/quant.md §3）。
        self.quant_state: dict | None = None
        # stat_matrices: matrix_id -> 統計エンジンの前処理済み行列（`PreparedMatrix`）と、その設定・群の上書き・
        # 除外・指紋・metadata_revision（`analysis/stats_results.register_matrix`）。古さは `get_matrix` が見る。
        # 前処理の入力の変更（除外を含む）で `result_state.invalidate_results` が空にする。指紋には入れない。
        self.stat_matrices: dict = {}


def _sha256(path: str | Path) -> str:
    return file_digest.sha256_of(path)


#: `msp_inchikey.lookup` の結果 → `inchikey_coverage["msp_lookup"]` の数のキー。
_MSP_LOOKUP_COUNTERS = {"resolved": "resolved", "conflicting": "conflicting_names",
                        "unmatched": "unmatched"}


def _resolve_inchikey(database_identifier, inchi, smiles, msp_table, msp_counts: dict,
                      flags: dict | None = None):
    """InChIKey 形の識別子 → 研究室 MSP の表 → RDKit の順で解決する。

    MSP を RDKit より前に置くのは、研究室が整備した値をそのまま使い、RDKit の有無
    （機械のアプリケーション制御）で結果を変えないため（spec §3.2）。`derive_inchikey`
    はモジュール属性として呼ぶ（既存テストがここを差し替えて RDKit 不在を再現する）。
    `flags` を渡すと、MSP の表で同じ名前に別の InChIKey があり決めず、構造（InChI / SMILES）からも
    導けずに InChIKey が空のまま残ったとき `flags["name_conflict"] = True` を書く（特徴単位の曖昧の印
    `inchikey_name_conflict` の材料）。構造から導けたなら、その InChIKey は名前に依らないので印を付けない。
    """
    text = str(database_identifier or "").strip()
    if text and _INCHIKEY_RE.match(text):
        return text, "database_identifier"
    name_conflict = False
    if msp_table is not None:
        inchikey, outcome = msp_inchikey.lookup(msp_table, database_identifier)
        counter = _MSP_LOOKUP_COUNTERS.get(outcome)
        if counter is not None:
            msp_counts[counter] += 1
        if inchikey:
            return inchikey, "msp_library"
        name_conflict = outcome == "conflicting"
    inchikey, source = derive_inchikey(database_identifier, inchi, smiles)
    if name_conflict and inchikey is None and flags is not None:
        flags["name_conflict"] = True
    return inchikey, source


def build_dataset_state(
    parse_result: dict,
    filename: str,
    source_path: str | Path,
    *,
    msp_table: "msp_inchikey.MspInchikeyTable | None" = None,
) -> DatasetState:
    """parse_mztab() の戻り値から DatasetState を構築する。

    `msp_table` は Console に渡した研究室 MSP の名前 → InChIKey 表（`mztab/loading.py`
    がジョブの実効メソッドから作る）。あれば `MspDB:<名前>` の同定に MSP の InChIKey を付ける。
    """
    ds = DatasetState()

    # ファイルハッシュ
    p = Path(source_path)
    if p.is_file():
        ds.source_files[str(p)] = _sha256(p)

    # バリデーション
    ds.validation_result = validate_mztab(parse_result)

    # 定量種別
    measure, confidence = detect_quantification_measure(parse_result, filename)
    ds.quantification_measure = measure
    ds.quantification_confidence = confidence

    # abundance 行列
    matrix, sample_names, feature_ids = extract_abundance_matrix(parse_result)
    ds.feature_matrix = matrix
    ds.sample_names = sample_names
    ds.feature_ids = feature_ids

    # SMF メタデータ + InChIKey 導出
    #
    # mzTab-M 2.0.0-M では **構造・名称は SME セクションにしか無い**。SMF が持つのは
    # SMF_ID / SME_ID_REFS / exp_mass_to_charge / retention_time_in_seconds /
    # abundance_assay[N] で、database_identifier・smiles・inchi・chemical_name は
    # SME 専用の列である。SMF 行からこれらを読もうとすると常に None になり、
    # 「この測定には同定が無い」と誤読される（実データで InChIKey 0/714 になっていた）。
    smf_rows = parse_result["sections"].get("SMF", {}).get("rows", [])
    sme_by_id = _index_sme_rows(parse_result["sections"].get("SME", {}).get("rows", []))
    by_source: dict[str, int] = {"database_identifier": 0, "msp_library": 0,
                                 "inchi_derived": 0, "smiles_derived": 0, "none": 0}
    msp_counts = {"resolved": 0, "conflicting_names": 0, "unmatched": 0}
    derivable_but_missing = 0
    # `id_confidence_measure[N]` の宣言 → スネークケースキー。SME 行が持つ個別
    # スコアを後で feature_annotations（SML 由来）へ合流させるため、fid ごとに
    # 拾っておく（feature_annotations は SML 行だけから作られるので、SME の
    # サブスコアはここで一旦拾って後段でマージする）。
    measure_key_map = _build_confidence_measure_key_map(parse_result.get("metadata", {}))
    confidence_measures_by_fid: dict[str, dict[str, float]] = {}
    confidence_value_by_fid: dict[str, float] = {}
    for row in smf_rows:
        fid = row.get("SMF_ID", "")
        candidates = _all_candidates(row.get("SME_ID_REFS"), sme_by_id,
                                     msp_table=msp_table)
        ds.feature_candidates[fid] = candidates
        evidence = _best_evidence(row.get("SME_ID_REFS"), sme_by_id)
        resolve_flags: dict = {}
        ik, src = _resolve_inchikey(
            evidence.get("database_identifier"),
            evidence.get("inchi"),
            evidence.get("smiles"),
            msp_table, msp_counts, resolve_flags,
        )
        ds.feature_metadata[fid] = {
            "name": evidence.get("chemical_name"),
            "mz": _to_float(row.get("exp_mass_to_charge")),
            # mzTab-M は RT を**秒**で持つ。ARF 経路は分で持ち、両者は同じ
            # エクスポート契約の rt 列を共有するので、ここで分へ揃える。
            "rt": _seconds_to_minutes(_to_float(row.get("retention_time_in_seconds"))),
            "inchikey": ik,
            "inchikey_source": src,
            "smiles": evidence.get("smiles"),
            "inchi": evidence.get("inchi"),
        }
        if resolve_flags.get("name_conflict"):
            # 名前から InChIKey を引こうとして、研究室 MSP に同じ名前の別の InChIKey があった
            # （どれかに決めない）。書き出しの列は変えず、同定の欄（特徴検索など）で知らせる。
            ds.feature_metadata[fid]["inchikey_name_conflict"] = True
        by_source[src] = by_source.get(src, 0) + 1
        # RDKit があれば拾えたはずの取りこぼし。構造が無い行は RDKit の有無に
        # 関係なく InChIKey を持てないので、ここには数えない。
        if ik is None and (evidence.get("smiles") or evidence.get("inchi")):
            derivable_but_missing += 1

        measures = _extract_confidence_measures(evidence, measure_key_map)
        if measures:
            confidence_measures_by_fid[fid] = measures
        total_value = _to_float(evidence.get("best_id_confidence_value")) if evidence else None
        if total_value is not None:
            confidence_value_by_fid[fid] = total_value

    with_ik = sum(v for k, v in by_source.items() if k != "none")
    has_rdkit = mztab_identity.rdkit_available()
    ds.inchikey_coverage = {
        "total_features": len(smf_rows),
        "with_inchikey": with_ik,
        "by_source": by_source,
        "rdkit_available": has_rdkit,
    }

    # SML / SME 行
    ds.sml_rows = parse_result["sections"].get("SML", {}).get("rows")
    ds.sme_rows = parse_result["sections"].get("SME", {}).get("rows")

    # SML 由来のラベル（証拠ではない）。証拠スロットの構築が終わってから作る。
    ds.feature_annotations, annotation_warnings = _build_feature_annotations(
        ds.sml_rows, set(ds.feature_ids), msp_table=msp_table, msp_counts=msp_counts)
    if annotation_warnings:
        existing = ds.validation_result.setdefault("warnings", [])
        ds.validation_result["warnings"] = [*existing, *annotation_warnings]

    # SME の個別スコアを SML 由来の注釈へ合流させる。**既存の読み取りは変えない**
    # ——SML 行が自前で best_id_confidence_value を持っていればそれを優先し、
    # 欠けているときだけ（実 mzTab で稀ではない: Text DB 経由でない同定は
    # スコアが SME 側にしかない）SME 側の total を補う。曖昧（ambiguous）な
    # 注釈は「どれが正しいか決められない」ので触らない。
    for fid, annotation in ds.feature_annotations.items():
        if annotation.get("ambiguous"):
            continue
        measures = confidence_measures_by_fid.get(fid)
        if measures:
            annotation["confidence_measures"] = measures
        if annotation.get("confidence_value") is None:
            fallback = confidence_value_by_fid.get(fid)
            if fallback is not None:
                annotation["confidence_value"] = fallback

    ds.inchikey_coverage["msp_lookup"] = {
        "status": "used" if msp_table is not None else "not_applicable",
        "file": msp_table.file_name if msp_table is not None else None,
        **msp_counts,
    }

    # 同定の出所内訳。MS1 注釈を MS/MS 裏付けと取り違えないために分けて数える。
    sme_named = sum(1 for m in ds.feature_metadata.values() if m.get("name"))
    sml_only = sum(
        1 for fid, a in ds.feature_annotations.items()
        if a.get("name") and not (ds.feature_metadata.get(fid) or {}).get("name"))
    ds.inchikey_coverage["identified_by"] = {
        "sme": sme_named,
        "sml_only": sml_only,
        "none": len(ds.feature_ids) - sme_named - sml_only,
    }
    # SME が InChIKey を出せなかった特徴を SML が補ったぶんを足す。
    # by_source は全特徴で 1 回ずつ数える不変条件を保つため、'none' から移す。
    for fid, a in ds.feature_annotations.items():
        if not a.get("inchikey"):
            continue
        if (ds.feature_metadata.get(fid) or {}).get("inchikey"):
            continue
        src = a.get("inchikey_source") or "none"
        ds.inchikey_coverage["by_source"]["none"] -= 1
        ds.inchikey_coverage["by_source"][src] = (
            ds.inchikey_coverage["by_source"].get(src, 0) + 1)
        ds.inchikey_coverage["with_inchikey"] += 1

    # assay メタデータ
    # `assay[N]-<suffix>` 形式（ms_run_ref 等）に加え、素の `assay[N]` 行も拾う。
    # 素の行が MS-DIAL の表示名（例: 20220901_RAW_control_0h_1_NEG）を持つ唯一の場所で、
    # これを取りこぼすと sample_names が abundance_assay[N] という不透明な列識別子の
    # ままになり、群選択（dataset_compare）と QC/blank ロール検出
    # （detect_sample_roles はサンプル名のトークンを見る）が機能しなくなる。
    meta = parse_result.get("metadata", {})
    for k, v in meta.items():
        m = _ASSAY_SUFFIX_RE.match(k)
        if m:
            aid = f"assay[{m.group(1)}]"
            suffix = m.group(2)
            ds.assay_metadata.setdefault(aid, {})[suffix] = v
            if suffix.startswith("custom["):
                accession, term_value = _parse_cv_term(v)
                if accession == _ACCESSION_INJECTION_ORDER:
                    try:
                        ds.assay_metadata[aid]["run_order"] = int(str(term_value).strip())
                    except (TypeError, ValueError):
                        ds.assay_metadata[aid]["run_order"] = None
                elif accession == _ACCESSION_BATCH:
                    ds.assay_metadata[aid]["batch"] = term_value
            continue
        m = _ASSAY_BARE_RE.match(k)
        if m:
            aid = f"assay[{m.group(1)}]"
            # "name" キーで保持する。dataset_status など将来の呼び出し元は
            # assay_metadata[aid]["name"] を見れば表示名に到達できる。
            ds.assay_metadata.setdefault(aid, {})["name"] = v

    # abundance 列 → assay 表示名の解決。feature_matrix の列順（assay 番号昇順）は
    # extract_abundance_matrix が既に確定させているので、ここでは並べ替えず
    # 1:1 で置き換えるだけにする（列順を変えると全サンプルが黙って誤ラベルされる）。
    ds.sample_names, ds.sample_assay_ids, name_warnings = _resolve_sample_names(
        ds.sample_names, ds.assay_metadata)
    # **RDKit が実際に取り逃がした件数がある場合だけ**警告する。無条件に出すと、
    # database_identifier が InChIKey を持つ実データ（実測 162/271）でも
    # 「InChIKey は 0 件になる」と断言してしまい、同じ payload の
    # inchikey_coverage と矛盾する。警告の先頭スロットは実問題のために空けておく。
    # 件数は SML 補完の**後**の値を出す（`with_ik` は SME だけの数。MSP 表で SML が
    # 補う分を含めないと、payload の with_inchikey と食い違う。実データで 1,024 対 27,146）。
    if not has_rdkit and derivable_but_missing:
        name_warnings.insert(0, (
            f"RDKit が利用できないため、SMILES / InChI を持つ {derivable_but_missing} 件の"
            f"特徴量で InChIKey を導出できていません（InChIKey 付きは "
            f"{ds.inchikey_coverage['with_inchikey']}/"
            f"{len(smf_rows)} 件）。この {derivable_but_missing} 件は『同定が無い』のではなく"
            "『導出できていない』状態で、dataset_export_differential の書き出し対象から"
            "外れます（InChIKey が 0 件なら書き出し自体を拒否します）。"))
    if name_warnings:
        # **先頭に差す**。パーサ層の良性 warning（末尾空列の除去など）は実データで
        # 数百件になり得るので、後ろに append すると件数を絞って表示する
        # load_dataset の要約に載る余地がなくなる。表示されない warning は
        # 無いのと同じで、群選択が黙って誤るのを止められない。
        existing = ds.validation_result.setdefault("warnings", [])
        ds.validation_result["warnings"] = [*name_warnings, *existing]

    return ds


def _resolve_sample_names(abundance_cols: list[str], assay_metadata: dict) -> tuple[list[str], list[str], list[str]]:
    """abundance_assay[N] 列名を assay[N] の表示名へ解決する。

    表示名が無い assay（既存フィクスチャは全てこれに該当。現実のファイルでも
    起こり得る）は列識別子のままフォールバックする——意味のある名前が無いより、
    一意で追跡可能な旧識別子を残すほうが安全。

    表示名が複数 assay で重複する不正ファイルは、置き換え自体は行いつつ
    warning を返す（例外にはしない。読み込み自体を止めるほどではなく、
    群選択が曖昧になり得ることだけ呼び出し元に伝えれば足りる）。
    """
    resolved: list[str] = []
    assay_ids: list[str] = []
    cols_by_name: dict[str, list[str]] = {}
    for col in abundance_cols:
        m = _ABUNDANCE_ASSAY_RE.search(col)
        name = None
        aid = ""
        if m:
            aid = f"assay[{m.group(1)}]"
            name = (assay_metadata.get(aid) or {}).get("name")
        resolved_name = name if name else col
        resolved.append(resolved_name)
        assay_ids.append(aid)
        cols_by_name.setdefault(resolved_name, []).append(col)

    warnings = [
        f"assay 表示名が重複しています（{name!r}）: {', '.join(cols)}。"
        "sample_names での群選択が意図しないアッセイを指す恐れがあります。"
        for name, cols in cols_by_name.items() if len(cols) > 1
    ]
    return resolved, assay_ids, warnings

def _seconds_to_minutes(value: float | None) -> float | None:
    """mzTab-M の秒表記 RT を分へ揃える。"""
    return None if value is None else value / 60.0


def _index_sme_rows(sme_rows) -> dict:
    """SME 行を SME_ID で引けるようにする。"""
    return {str(r.get("SME_ID")): r for r in (sme_rows or []) if r.get("SME_ID") is not None}


def _sme_rank(row: dict) -> tuple[int, int]:
    """rank の昇順キー。rank が無い/数値でない証拠は最後に回す。

    mzTab-M の rank は 1 が最上位。同一特徴に複数の候補が付くのは常態なので、
    どれを採るかを暗黙にしない。
    """
    raw = row.get("rank")
    try:
        return (0, int(str(raw).strip()))
    except (TypeError, ValueError):
        return (1, 0)


def _best_evidence(refs, sme_by_id: dict) -> dict:
    """SME_ID_REFS が指す SME 行のうち、rank が最上位のものを返す。

    参照が無い（SMF_ID だけあって同定が付かなかった）特徴では空 dict を返す。
    呼び出し側はこれを「同定を取得していない」として扱う。
    """
    if not refs:
        return {}
    candidates = []
    for ref in str(refs).split("|"):
        row = sme_by_id.get(ref.strip())
        if row is not None:
            candidates.append(row)
    if not candidates:
        return {}
    return min(candidates, key=_sme_rank)


#: SME 行からそのまま写す識別・スコア列。mzTab-M 2.0.0-M の列名で、
#: MS-DIAL の出力で実際に埋まるものだけを並べる（無い列は None のまま残す
#: ——「取得していない」と「無い」を区別するため、キー自体は落とさない）。
_SME_TEXT_FIELDS = {
    "chemical_name": "chemical_name",
    "database_identifier": "database_identifier",
    "inchi": "inchi",
    "smiles": "smiles",
    "adduct": "adduct_ion",
    "identification_method": "identification_method",
    "confidence_measure": "best_id_confidence_measure",
    "spectra_ref": "spectra_ref",
}


def _all_candidates(refs, sme_by_id: dict, *, msp_table=None) -> list[dict]:
    """SME_ID_REFS が指す全候補を rank 昇順で返す（同定が無ければ空リスト）。

    `_best_evidence` は最上位1件しか返さない。dataset_feature_search の目標照合と
    同定の確かめは rank 1 以外の候補も照らすので、候補を捨てずに持つ。
    順序は rank 昇順（`_sme_rank` と同じ規則）で、
    rank が無い候補は末尾に回す。

    候補ごとに自分の InChIKey（`inchikey` / `inchikey_source`）も解決して持つ。
    特徴単位の `feature_metadata[fid]["inchikey"]` は最良証拠 1 件の値で、候補の
    同定を判定する側（dataset_feature_search）が rank 1 以外の候補も照らせるようにする。
    MSP 照合の計数は捨てる別の dict で受け、`inchikey_coverage`（特徴単位の被覆）
    を動かさない。
    """
    if not refs:
        return []
    rows = []
    for ref in str(refs).split("|"):
        row = sme_by_id.get(ref.strip())
        if row is not None:
            rows.append(row)
    candidates = []
    for row in sorted(rows, key=_sme_rank):
        rank_key = _sme_rank(row)
        candidate = {
            "sme_id": str(row.get("SME_ID")),
            "rank": rank_key[1] if rank_key[0] == 0 else None,
            "charge": _to_int(row.get("charge")),
            "exp_mass_to_charge": _to_float(row.get("exp_mass_to_charge")),
            "theoretical_mass_to_charge": _to_float(
                row.get("theoretical_mass_to_charge")),
            "confidence_value": _to_float(row.get("best_id_confidence_value")),
        }
        for key, column in _SME_TEXT_FIELDS.items():
            candidate[key] = row.get(column)
        resolve_flags: dict = {}
        candidate["inchikey"], candidate["inchikey_source"] = _resolve_inchikey(
            candidate["database_identifier"], candidate["inchi"], candidate["smiles"],
            msp_table, {"resolved": 0, "conflicting_names": 0, "unmatched": 0}, resolve_flags)
        if resolve_flags.get("name_conflict"):
            candidate["inchikey_name_conflict"] = True
        candidates.append(candidate)
    return candidates


#: SML 行からそのまま写す列（mzTab-M 2.0.0-M の列名）。
#: `inchi` は含めない——MS-DIAL は常に "null" を書く（MztabFormatExport.cs:393）。
_SML_TEXT_FIELDS = {
    "name": "chemical_name",
    "database_identifier": "database_identifier",
    "chemical_formula": "chemical_formula",
    "smiles": "smiles",
    "adduct": "adduct_ions",
    "reliability": "reliability",
    "confidence_measure": "best_id_confidence_measure",
    # MS-DIAL の SML 拡張列。脂質サブクラス（パスウェイ投影の照合キー）。
    "ontology": "opt_global_Ontology",
}

#: SML の MS-DIAL 拡張列のうち真偽で持つもの。`spectrum_matched` は、その特徴の MS/MS が
#: 参照スペクトル（研究室 MSP でも LBM でも）に照合されたこと——質量精度を MS/MS で照合した
#: 同定に絞る材料（`analysis/mass_accuracy.py`）。列が無い mzTab では None（偽ではなく不明）。
_SML_FLAG_FIELDS = {
    "ms2_presence": "opt_global_ms2_presence",
    "spectrum_matched": "opt_global_spectrum_matched",
}


def _build_feature_annotations(sml_rows, known_feature_ids: set, *,
                               msp_table=None, msp_counts: dict | None = None
                               ) -> tuple[dict, list[str]]:
    """SML 行を feature_id（SMF_ID）ごとのラベルへ畳む。

    戻り値は `(annotations, warnings)`。警告は**種類**で集約する（行ごとに積むと
    実データで数百件になり、表示制限で重要な警告が埋もれる）。
    """
    if msp_counts is None:
        msp_counts = {"resolved": 0, "conflicting_names": 0, "unmatched": 0}
    by_feature: dict[str, list[dict]] = {}
    unknown_refs = 0
    for row in sml_rows or []:
        if not (row.get("chemical_name") or row.get("database_identifier")):
            continue
        for ref in str(row.get("SMF_ID_REFS") or "").split("|"):
            fid = ref.strip()
            if not fid:
                continue
            if fid not in known_feature_ids:
                unknown_refs += 1
                continue
            entry = {"sml_id": str(row.get("SML_ID")), "ambiguous": False}
            for key, column in _SML_TEXT_FIELDS.items():
                entry[key] = row.get(column)
            entry["confidence_value"] = _to_float(row.get("best_id_confidence_value"))
            for key, column in _SML_FLAG_FIELDS.items():
                entry[key] = _to_flag(row.get(column))
            # inchi は保持しないが、導出の材料としては渡す（他実装が書く余地を残す）。
            resolve_flags: dict = {}
            ik, src = _resolve_inchikey(row.get("database_identifier"),
                                        row.get("inchi"), row.get("smiles"),
                                        msp_table, msp_counts, resolve_flags)
            entry["inchikey"] = ik
            entry["inchikey_source"] = src
            if resolve_flags.get("name_conflict"):
                entry["inchikey_name_conflict"] = True
            by_feature.setdefault(fid, []).append(entry)

    annotations: dict[str, dict] = {}
    ambiguous = 0
    for fid, entries in by_feature.items():
        if len(entries) == 1:
            annotations[fid] = entries[0]
            continue
        ambiguous += 1
        # 名前は選ばないが、当たった行の InChIKey は残す（解決できたものだけ・
        # 重複なし・SML 行の出現順）。`inchikey` キーは持たない——書き出しは
        # 曖昧な注釈を未注釈として扱い、単一の InChIKey を前提にしているため。
        inchikeys = list(dict.fromkeys(e["inchikey"] for e in entries if e["inchikey"]))
        # どの SML 行の同定が正しいかは決めないが、MS/MS の有無・照合はどれかが真なら真
        # （全部が不明なら不明）。
        flags = {key: _any_flag([e[key] for e in entries]) for key in _SML_FLAG_FIELDS}
        annotations[fid] = {"ambiguous": True,
                            "sml_ids": [e["sml_id"] for e in entries],
                            "name": None,
                            "inchikeys": inchikeys,
                            **flags,
                            **({"inchikey_name_conflict": True}
                               if any(e.get("inchikey_name_conflict") for e in entries) else {})}

    warnings: list[str] = []
    if ambiguous:
        warnings.append(
            f"1 つの特徴に複数の SML 注釈が当たっています（{ambiguous} 件）。"
            "どれが正しいか決められないため名前を付けていません。")
    if unknown_refs:
        warnings.append(
            f"SML の SMF_ID_REFS が存在しない特徴を指しています（{unknown_refs} 件）。")
    return annotations, warnings


def _to_int(v) -> int | None:
    try:
        return int(str(v).strip())
    except (TypeError, ValueError, AttributeError):
        return None


def _to_flag(v) -> bool | None:
    """mzTab の真偽の文字列（MS-DIAL は `True` / `False`）。読めない・null は None。"""
    text = str(v).strip().casefold() if v is not None else ""
    if text in ("true", "1"):
        return True
    if text in ("false", "0"):
        return False
    return None


def _any_flag(values: list[bool | None]) -> bool | None:
    if any(v is True for v in values):
        return True
    return False if any(v is False for v in values) else None


def _to_float(v: str | None) -> float | None:
    if v is None:
        return None
    try:
        return float(v)
    except (ValueError, TypeError):
        return None
