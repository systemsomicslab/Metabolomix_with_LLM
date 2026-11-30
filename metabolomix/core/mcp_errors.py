"""クライアント非依存のエラーエンベロープ。

MCP クライアントが「どのツールを先に呼べばよいか」を、サーバ固有の日本語文面を
解釈せずに機械的に判断できるようにする。汎用クライアント（Use-LLLM 等）は
本文を JSON として読み、`error.code` が `missing_state` なら
`error.required_tools` を再実行して状態を復元できる。

なぜ本文の JSON なのか: 使用中の MCP SDK では `isError=true` を作る経路
（lowlevel/server.py の _make_error_result）がテキストのみを返して
structuredContent を捨てる。さらに FastMCP は戻り値アノテーションから
outputSchema を導出するため、`-> str` のツールが失敗時だけ dict を返すこともできない。
機械可読なエラーはテキストに載せるしかない。

もう 1 つの封筒 `needs_input`（`{"needs_input": {field, reason, options, argument?, retry_tools}}`）は
**エラーではない**（`error` キーを持たない）。既定を決めずに利用者へ尋ねる問い（例: 2 極性の run で
読む極性・対比が複数ある結果のどの対比を読むか）で、クライアントは `options` を利用者に示し、選ばれた
`value` を `argument`（無ければ spec の `field`）に入れて `retry_tools` のどれかを呼び直す。

このモジュールは依存グラフの leaf（stdlib と同じく leaf の
metabolomix.core.serialization と metabolomix.core.atomic_io のみ）。tools_* / server を import しない。
"""
import functools

from metabolomix.core.atomic_io import DomainError
from metabolomix.core.serialization import json_payload

MISSING_STATE = "missing_state"


def missing_state(state: str, required_tools: list[str], message: str) -> str:
    """前提となるセッション状態が無いことを、契約どおりのエンベロープで返す。

    引数:
        state: 欠けている状態の識別子（例 "preprocessed_matrix"）。クライアントは
            これを不透明な文字列として扱い、解釈しない。開示とログのためにある。
        required_tools: その状態を作れるツール名の**代替候補（OR）**。サーバ名は
            含めない（クライアント側の名前空間はクライアントが決める）。先頭ほど優先。
        message: LLM と人間が読む説明。既存の日本語文面をそのまま渡すこと。
            エンベロープを解釈しないクライアントではこれだけが見える。

    3つとも欠かせない。復旧の手掛かりが無いエンベロープを無言で出すと、
    クライアントは「状態不足だが何もできない」状態に陥り、原因究明を誤らせる。
    """
    if not state:
        raise ValueError("state は必須です（欠けている状態の識別子）。")
    if not required_tools:
        raise ValueError("required_tools は必須です（状態を作れるツールの候補）。")
    if not message:
        raise ValueError("message は必須です（LLM と人間が読む説明）。")
    return json_payload({
            "error": {
                "code": MISSING_STATE,
                "state": state,
                "required_tools": list(required_tools),
                "message": message,
            }
        })


NEEDS_INPUT = "needs_input"


def needs_input(field: str, reason: str, options: list[dict], *, argument: str | None = None,
                patch: bool = False, retry_tools: list[str]) -> str:
    """利用者に尋ねてから呼び直す封筒を返す（エラーではない）。

    引数:
        field: 答えが入る設定の欄（引数名か spec の路。例 "contrast_id"・"statistics.result_id"）。
            `patch=True` では問いの主題（答えは各選択肢の `value` が名指す引数に入る）。
        reason: なぜ尋ねるのか（LLM と人間が読む説明）。
        options: 選択肢 `[{"value", "label"}, ...]`。`value` を引数に入れて呼び直す。
        argument: 呼び直すツールの引数名（例 "contrast_id"）。spec で答える経路
            （`dataset_novel_candidates` の `statistics.result_id`）では渡さず、封筒にも載せない
            （`field` が答えの場所）。
        patch: True なら答えが 1 つの引数に収まらない問い（選択肢ごとに替える引数が違う）。各選択肢の
            `value` は「引数名 → 値」の dict で、呼び直しはその dict のとおりに引数を置き換え（値が null の
            引数は外す）、ほかの引数はそのまま渡す。封筒に `"patch": true` を載せ、`argument` は持たない。
        retry_tools: 答えを入れて呼び直せるツール名の候補（OR）。

    `missing_state` と同じく、復旧の手掛かりが欠けた封筒は出さない（ValueError）。
    """
    if not field:
        raise ValueError("field は必須です（答えが入る設定の欄）。")
    if not reason:
        raise ValueError("reason は必須です（尋ねる理由）。")
    if not options or any(not isinstance(o, dict) or "value" not in o or "label" not in o
                          for o in options):
        raise ValueError("options は value と label を持つ選択肢の 1 つ以上のリストです。")
    if not retry_tools:
        raise ValueError("retry_tools は必須です（答えを入れて呼び直せるツールの候補）。")
    if patch:
        if argument:
            raise ValueError("patch の封筒は argument を持たない（選択肢の value が替える引数を名指す）。")
        if any(not isinstance(o["value"], dict) or not o["value"]
               or any(not isinstance(k, str) or not k for k in o["value"]) for o in options):
            raise ValueError("patch の選択肢の value は「引数名 → 値」の空でない dict です。")
    body: dict = {"field": field, "reason": reason, "options": [dict(o) for o in options]}
    if argument:
        body["argument"] = argument
    if patch:
        body["patch"] = True
    body["retry_tools"] = list(retry_tools)
    return json_payload({NEEDS_INPUT: body})


CONSOLE_ERROR_CODES = frozenset({
    "MSDIAL_EXE_NOT_FOUND",
    # 設定ファイル（lipidmix.local.toml）が読めない。
    "CONFIG_INVALID",
    "JOB_NOT_PLANNED",
    "METHOD_FILE_NOT_FOUND",
    # MS-DIAL Console が読む ASCII の key/value テキストではない場合。
    "METHOD_FILE_NOT_TEXT",
    # [msdial] exe が Console ではなく GUI を指している場合。
    "MSDIAL_EXE_NOT_CONSOLE",
    # Console の起動検査（--help）が時間切れを繰り返した場合。Console でないとは
    # 判定できていない（冷間起動の遅れでも起きる）ので NOT_CONSOLE と分ける。
    "MSDIAL_EXE_PROBE_TIMEOUT",
    # MS-DIAL が対象とする計測拡張子が混在する、または 0 種類の場合。
    "MIXED_RAW_FORMATS",
    # method_file 省略時に、使えるパラメータファイルが見つからなかった場合。
    "METHOD_FILE_NOT_GIVEN",
    # 脂質ライブラリ（.lbm2）を解決できない／候補が 1 件に絞れない場合。
    # 空のまま実行すると MS-DIAL は警告なしで同定 0 件のまま完走する。
    "LBM_NOT_FOUND",
    "LBM_AMBIGUOUS",
    # pipeline の library_mode="msp_then_lbm" で `[library] lbm` が未設定の場合（v8）。
    "LBM_NOT_CONFIGURED",
    # console_method_candidates / console_method_template の polarity が positive / negative（pos・neg・+・- も可）
    # として読めない（黙って「どの候補とも一致しない」・極性なしにしない）。
    "POLARITY_INVALID",
    # pipeline_run の受付・prepare_input で、mzML / mzXML が途中で切れている・小さすぎる・読めない
    # （Console はそこで落ちるので先に名指しして断る。details.files / n_files / min_bytes / reasons）。
    "PIPELINE_INPUT_INVALID",
})


def console_error(code: str, message: str, details: dict | None = None,
                  required_tools: list[str] | None = None) -> str:
    """Console 実行層固有のエラーを機械可読エンベロープで返す。

    `required_tools` は missing_state と同じ意味の**代替候補（OR）**で、
    「このエラーを解消できるツール」を指す。文面がいくら正しくても、
    MCP クライアントに実行できない手順（フォルダを作る等）を指示していては
    復旧できない。封筒が自分の直し方を機械可読に指すためにある。
    """
    if not code or not message:
        raise ValueError("code と message は必須です。")
    payload: dict = {"code": code, "message": message}
    if details is not None:
        payload["details"] = details
    if required_tools:
        payload["required_tools"] = list(required_tools)
    return json_payload({"error": payload})


MZTAB_ERROR_CODES = frozenset({
    "MZTAB_NOT_FOUND",
    "MZTAB_STRUCTURE_INVALID",
    "QUANTIFICATION_CONFLICT",
    "AMBIGUOUS_PRIMARY_MZTAB",
    "COMPANION_ARTIFACT_MISSING",
    "POLARITY_MISMATCH",
    # DatasetState 解析層の引数エラー。missing_state と違い、別のツールを先に
    # 呼んでも直らない（引数を直して呼び直すしかない）。
    "DATASET_BAD_REQUEST",
    # v2 の matrix recipe が schema に合わない。DATASET_BAD_REQUEST と分けるのは、
    # 直す場所が recipe の中だと一目で分かるようにするため。
    "MATRIX_RECIPE_INVALID",
    # キュレーションのフラグ記録（curation/flags.jsonl）に読めない行がある。
    # wrong を黙って落とさないよう、差次的エクスポートを書き出さずに止める。
    "CURATION_FLAGS_INVALID",
    # dataset_feature_search の引数エラー（どれも引数を直して呼び直すしかない）。
    # 目標の形・値が不正（details に target_id と field）。
    "FEATURE_TARGET_INVALID",
    # 極性が決まらず、目標にも polarity・adduct_tiers・(expected_mz と adduct) が無い。
    "POLARITY_UNKNOWN",
    # 窓検索の条件が 1 つも無い（全特徴を黙って列挙しない）。
    "FEATURE_SEARCH_EMPTY_QUERY",
    # 窓の下限が上限より大きい。
    "FEATURE_SEARCH_BAD_RANGE",
    # `.arf` が大きすぎて読めない（伸長後の大きさの見積もりが空きメモリを超える、または読む途中で
    # メモリが尽きた）。details に path_name / estimated_bytes / available_bytes / remedy。
    "ARF_TOO_LARGE",
    # dataset_plot(output_path=...) が指したファイルに書けない（書く段だけ。図の置き場は変えない）。
    "FIGURE_SAVE_FAILED",
    # save_figure が保存しようとした図が古い（試料の情報の更新後・元の結果が今の状態から出たものでない。除外・
    # 試料の表の更新が図ごと捨てた図も。そのときは details.reason に変わったもの）。details.required_tools は
    # dataset_plot（描き直す）。kind=species_pca で名指しした result_id が置き場の図の結果と違うときも
    # （details.held_result_id と違いの種類 details.mismatch: settings / stale / input。名指しした結果の指定が
    # 置き場の図と違うときだけ details.settings と required_tools。stale と input は描き直しても戻らない）。
    "STALE_FIGURE",
    # job_status: 知らない受付番号・走っている受付が上限・道具が DomainError 以外で止まった。
    "JOB_NOT_FOUND",
    "JOB_LIMIT",
    "JOB_FAILED",
    # ハンドルのロックが handle_dispatch.HANDLE_LOCK_WAIT 秒待っても空かなかった（別の仕事か呼び出しが
    # 持っている）。何もしていない。`handle_busy` で返る（走っている仕事があれば details.job_id / tool と
    # required_tools=["job_status"]）。
    "HANDLE_BUSY",
    # dataset_analysis_run（spec v2 の plsda）: 指定の誤り・欠測がある（補完しない）・値の変わる特徴が 2 未満。
    "PLSDA_SPECIFICATION_INVALID",
    "PLSDA_MISSING_VALUES",
    "PLSDA_TOO_FEW_FEATURES",
    # pipeline_sample_sheet: 試料の表・引数が読めない／合わない、同じ名前のシートが既にある（overwrite=False）。
    "SAMPLE_TABLE_INVALID",
    "SAMPLE_SHEET_EXISTS",
})


def mztab_error(code: str, message: str, details: dict | None = None) -> str:
    """mzTab-M 処理固有のエラーを機械可読エンベロープで返す。

    code は MZTAB_ERROR_CODES の値を使う。missing_state とは用途が異なる:
    こちらはバリデーション失敗・契約違反のような確定エラーで、
    「前提状態が無い」という復旧可能な状態不足とは意味が異なる。
    """
    if not code or not message:
        raise ValueError("code と message は必須です。")
    payload: dict = {"code": code, "message": message}
    if details is not None:
        payload["details"] = details
    return json_payload({"error": payload})


HANDLE_BUSY = "HANDLE_BUSY"


def handle_busy(dataset_handle: str, waited_s: float, job: dict | None = None) -> str:
    """ハンドルのロックを待ちきれなかった呼び出しの封筒（何もしていない）。

    `job` はそのハンドルのロックを持っている呼び出し（受付のスレッドで回る道具の仕事。`{"job_id", "tool",
    "running_s"}`。分からなければ None）。あれば `details` に載せ、`required_tools=["job_status"]`（その仕事の終わりを待てる）と
    `details.next` を付ける。無ければ別の呼び出しがロックを持っているので、少し待って呼び直す。
    """
    waited = round(float(waited_s), 1)
    details: dict = {"dataset_handle": dataset_handle, "waited_s": waited}
    done_nothing = ("この呼び出しは何もしていません（待つのをやめたので、後からロックが空いても黙って"
                    "効くことはありません）。")
    if job and job.get("job_id"):
        job_id, tool = job["job_id"], job.get("tool")
        details.update({"job_id": job_id, **({"tool": tool} if tool else {}),
                        **({"running_s": job["running_s"]} if job.get("running_s") is not None else {}),
                        "next": f'job_status(job_id="{job_id}")'})
        message = (f"ハンドル {dataset_handle} では別の仕事（{tool or '道具'}、受付番号 {job_id}）が"
                   f"ロックを持っていて、{waited:g} 秒待っても空きませんでした。{done_nothing}"
                   f"job_status(job_id=\"{job_id}\") でその仕事が終わるのを待ってから、同じ呼び出しを"
                   "し直してください。")
        payload = {"code": HANDLE_BUSY, "message": message, "details": details,
                   "required_tools": ["job_status"]}
    else:
        message = (f"ハンドル {dataset_handle} では別の呼び出しがロックを持っていて、{waited:g} 秒待っても"
                   f"空きませんでした。{done_nothing}少し待ってから同じ呼び出しをし直してください。")
        payload = {"code": HANDLE_BUSY, "message": message, "details": details}
    return json_payload({"error": payload})


PATHWAY_ERROR_CODES = frozenset({
    # [mslipidmapper] rscript が未設定、または指す先が無い（mslipidmapper_api_url も無いか使えないとき）。
    "MSLM_NOT_CONFIGURED",
    # MSLipidMapper（R パッケージ）か、その公開関数が無い。自動インストールはしない。
    "MSLM_R_PACKAGES_MISSING",
    # MSLipidMapper は入っているが R が読み込めない（message に loadNamespace の本文）。
    "MSLM_R_PACKAGE_LOAD_FAILED",
    # [mslipidmapper] mslipidmapper_api_url のサーバに届かない・生存確認が通らない・API が 404/5xx を返した
    # （ローカルの R も使えなかったときだけ表に出る。使えればそちらへ回る）。
    "MSLM_REMOTE_UNAVAILABLE",
    # Rscript が非ゼロ終了した（stderr 末尾を details に、全文は run の bridge.log）。
    "MSLM_RUN_FAILED",
    # Rscript が制限時間内に終わらなかった（プロセスツリーごと終了済み）。
    "MSLM_TIMEOUT",
    # JSON-LD が無い・壊れている・schemaVersion が想定外（上流の仕様変更の検知）。
    "MSLM_OUTPUT_INVALID",
    # PDF 描画だけが失敗した（ブラウザ不在・unpkg 不達）。pathway_project の結果は有効。
    "PATHWAY_RENDER_FAILED",
    # 引数を直して呼び直すしかない誤り（未知のパスウェイ名・群が小さい）。データに無い鎖は誤りにせず missing_chains。
    "PATHWAY_BAD_REQUEST",
})


def pathway_error(code: str, message: str, details: dict | None = None) -> str:
    """パスウェイ投影（MSLipidMapper 連携）固有の確定エラーを返す。"""
    if code not in PATHWAY_ERROR_CODES:
        raise ValueError(f"未知のパスウェイエラーコード: {code!r}")
    if not message:
        raise ValueError("message は必須です。")
    payload: dict = {"code": code, "message": message}
    if details is not None:
        payload["details"] = details
    return json_payload({"error": payload})


def config_invalid_as_envelope(fn):
    """記録の置き場所を決めるときの `DomainError` を、ツールの封筒にして返す。

    記録の置き場所（`[paths] reports_dir` と、データセットの解析フォルダ配下 `reports/`）を
    読むツール（レポート・objective・図の保存・パスウェイ）が対象。
    - `CONFIG_INVALID`（設定ファイルが読めない）: そのままの封筒。以前は例外のまま落ちていた。
    - `NO_REPORT_DIR`（設定の置き場所が無く、データセットも無い）: `missing_state("dataset",
      ["load_dataset"])`。
    - `RECORD_TAG_UNSUPPORTED`（記録のタグを付けたハンドルで統計の記録のほかを書こうとした。
      `mcp_core._resolve_report_dir`）: そのままの封筒。
    ほかのコードの DomainError はそのまま送出する。`@mcp.tool` の内側に付ける
    （`functools.wraps` が引数の形と docstring を保つ）。
    """
    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except DomainError as exc:
            if exc.code == "NO_REPORT_DIR":
                return missing_state("dataset", ["load_dataset"], exc.message)
            if exc.code not in ("CONFIG_INVALID", "RECORD_TAG_UNSUPPORTED"):
                raise
            return json_payload({"error": {"code": exc.code, "message": exc.message,
                                           "details": exc.details}})
    return wrapper
