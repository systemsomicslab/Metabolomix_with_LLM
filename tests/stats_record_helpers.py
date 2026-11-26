"""統計の記録の隣に書いた全行の表を、テストから読む手段（`stats_records` の書き方に合わせる）。"""
from __future__ import annotations

import json
from pathlib import Path


def table_path(out: dict, name: str, fmt: str = "tsv") -> Path:
    """ツールの戻り値の `record` から、表 `name` のファイルの場所。"""
    record = out["record"]
    return Path(record["path"]).parent / f"{record['record_id']}.{name}.{fmt}"


def _strict(constant):
    raise AssertionError(f"non-strict constant {constant}")


def result_json(out: dict, name: str = "result") -> dict:
    """全量の JSON の表（厳密な JSON として読む）。"""
    return json.loads(table_path(out, name, "json").read_text(encoding="utf-8"), parse_constant=_strict)


def table_rows(out: dict, name: str = "rows") -> tuple[dict, list[dict]]:
    """TSV の表の前提の行（`# キー: 値`）と、行の dict。"""
    meta: dict[str, str] = {}
    body: list[str] = []
    for line in table_path(out, name).read_text(encoding="utf-8").splitlines():
        if not body and line.startswith("# "):
            key, _sep, value = line[2:].partition(": ")
            meta[key] = value
        else:
            body.append(line)
    head = body[0].split("\t")
    return meta, [dict(zip(head, line.split("\t"))) for line in body[1:]]
