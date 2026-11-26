"""廃止した引数（r2 の直し）を、渡されても黙って捨てずに戻り値の `notes` に書く。

ツールの引数を消すと、FastMCP は知らない引数を黙って捨てる（引数のモデルが余分なキーを無視する）。古い手順書や
クライアントが渡し続けると、効いたつもりで結果を読む。ここに載せた引数は、ツールを呼ぶ前に外し、戻り値の JSON の
`notes` に「使っていない・なぜ要らないか」を足す（誤りにはしない。ツールはコードで LLM を縛らない）。

`install(mcp)` は全ツールの登録の後（server.py の末尾）に 1 回呼ぶ。ツールの関数を直に呼ぶ経路（テスト）は通らない。
"""
from __future__ import annotations

import functools
import json

__all__ = ["RETIRED", "install", "annotate"]

#: ツール名 → 廃止した引数 → 要らなくなった理由（notes にそのまま書く）
_WAIT = ("どの道具も 20 秒で終わらなければ仕事を続けたまま受付番号を返し、受付を引く道具は終わるのを最長 20 秒待つ。"
         "待つ秒数は道具が決める（r2 の 10）")
RETIRED: dict[str, dict[str, str]] = {
    "dataset_feature_search": {
        "ppm_offset": "質量の窓の中心と幅は、読み込んだデータの質量のずれの較正（極性・m/z の帯ごと）で決まる（r2 の 4）",
    },
    **{tool: {"wait_seconds": _WAIT} for tool in ("load_dataset", "dataset_load_status", "job_status",
                                                   "pathway_project", "dataset_homolog_check")},
}


def annotate(result, notes: list[str]):
    """戻り値（JSON の文字列）の `notes` に足す。JSON の辞書でなければそのまま返す。"""
    if not notes or not isinstance(result, str):
        return result
    try:
        payload = json.loads(result)
    except ValueError:
        return result
    if not isinstance(payload, dict):
        return result
    from metabolomix.core.serialization import json_payload

    existing = payload.get("notes")
    if isinstance(existing, list):
        payload["notes"] = [*existing, *notes]
    elif isinstance(existing, str):
        payload["notes"] = [existing, *notes]
    else:
        payload["notes"] = list(notes)
    return json_payload(payload)


def install(mcp) -> bool:
    """`mcp` のツールの呼び出しを包む（2 回目は何もしない）。包んだら True。"""
    manager = mcp._tool_manager
    if getattr(manager, "_retired_arguments_installed", False):
        return False
    original = manager.call_tool

    @functools.wraps(original)
    async def call_tool(name, arguments, context=None, convert_result=False):
        retired = RETIRED.get(name) or {}
        hits = [key for key in (arguments or {}) if key in retired]
        if not hits:
            return await original(name, arguments, context=context, convert_result=convert_result)
        kept = {key: value for key, value in arguments.items() if key not in retired}
        result = await original(name, kept, context=context, convert_result=False)
        result = annotate(result, [f"引数 {key} は廃止したので使っていない（{retired[key]}）。" for key in hits])
        if convert_result:
            result = manager.get_tool(name).fn_metadata.convert_result(result)
        return result

    manager.call_tool = call_tool
    manager._retired_arguments_installed = True
    return True
