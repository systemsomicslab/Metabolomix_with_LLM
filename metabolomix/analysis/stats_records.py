"""統計の工程の記録（1 工程 1 ファイル、解析フォルダ配下の `reports/stats/`）と、その隣の全行の表。

前処理・比較・PCA・概観の対話ツール、`dataset_analysis_run`（`analysis_run`。spec・戻り値・ハンドル）、
質量精度（`mass_accuracy`）と新しい知見の候補（`novel_candidates`）、主張の証拠の束（`claim_evidence`）、試料ごとのピークの値
（`sample_peaks`。統計の計算ではないが、報告の数字の出どころになるので残す）が、何をどの設定で計算したかを残す。
記録は追記専用（`atomic_io.write_new_json`。同名があれば `STATS_RECORD_EXISTS`）で、リポジトリ側には書かない。
数値は `json_safe` を通してから `allow_nan=False` で書く（無限大は `"inf"`、NaN は null。
厳密な JSON の読み手が止まらない）。定量の記録（`quant/records.py`）と同じ形の別系統。

**全行の表**: 呼び出しの行（比較なら全特徴 × 全対比）は戻り値に載せきれないので、記録の隣に
`<record_id>.<表の名前>.tsv`（結果の全量の JSON は `.json`）として書き、記録の `tables` がそれを指す
（`file`・`format`・`n_rows`・`sha256`）。TSV の先頭は `# キー: 値` の行（`schema`・`record_id`・`step` と、
呼び出し側の添える正規化・補正の母集団などの前提）、続いて列名の行と値の行。値の書き方は `cell`
（数は有効 10 桁、真偽は `true` / `false`、無い値は空欄、一覧は `,` で結ぶ、無限大は `inf`）。
チャットは `read_report(analysis_id=<record_id>, table=...)` で読み戻す（`read_record` / `read_table`）。
表は記録の JSON より先に書き、どれかが書けなければ記録も書かない（指す先の無い記録を残さない）。

**記録のタグ**（`tag`。ハンドルの `record_tag`、`load_dataset(record_tag=...)`）: 同じ解析フォルダに別の目的の記録（例: 研究を
またぐ回し直し）を置くときの印。記録の ID の末尾に `_<タグ>` を付け（`s_<時刻>_<乱数>_<タグ>`）、表のファイル名も記録の ID から
作るので、タグはファイル名・記録の `record_id`・TSV の前提の行 `record_id` のどれにも同じ形で残る（名前を後から替えない）。
記録には `tag` の欄も付く（タグの無い記録には欄が無い）。区切りを `_` にするのは、表のファイル（`<record_id>.<表の名前>.json`）と
見分けるため。タグは英小文字で始まる英小文字・数字・`-` の 32 文字まで（`RECORD_TAG`）。
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import uuid
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

from metabolomix.core.atomic_io import DomainError, write_new_bytes, write_new_json
from metabolomix.core.serialization import json_safe
from metabolomix.core.version import build_stamp

__all__ = ["RECORD_SCHEMA", "RECORD_TAG", "STEPS", "TABLE_SCHEMA", "RecordTable", "cell", "check_tag",
           "find_record", "json_table", "list_records", "read_table", "record_dir", "record_id_tag",
           "tsv_table", "write_stats_record", "written_info"]

RECORD_SCHEMA = "lipidmix.stats-record.v1"
TABLE_SCHEMA = "lipidmix.stats-table.v1"
STEPS = ("preprocess", "compare", "pca", "overview", "analysis_run", "mass_accuracy",
         "novel_candidates", "claim_evidence", "sample_peaks")
#: 記録のタグの形（英小文字で始まる英小文字・数字・`-`、32 文字まで）。
RECORD_TAG = re.compile(r"^[a-z][a-z0-9-]{0,31}$")
_RECORD_ID = re.compile(r"^s_\d{8}T\d{6}Z_[0-9a-f]{8}(?:_(?P<tag>[a-z][a-z0-9-]{0,31}))?$")
_TABLE_NAME = re.compile(r"[^A-Za-z0-9_.-]")


def record_dir(reports_dir: Path) -> Path:
    """記録の置き場所。`reports_dir` は記録の置き場所の基準（例 `<解析フォルダ>/reports`）。"""
    return Path(reports_dir) / "stats"


def check_tag(tag) -> str | None:
    """記録のタグを確かめて返す（None はタグなし）。形が違えば DomainError(`RECORD_TAG_INVALID`)。"""
    if tag is None:
        return None
    if not isinstance(tag, str) or not RECORD_TAG.match(tag):
        raise DomainError("RECORD_TAG_INVALID",
                          f"記録のタグは英小文字で始まる英小文字・数字・- の 32 文字まで: {tag!r}",
                          {"field": "record_tag"})
    return tag


def record_id_tag(record_id: str) -> str | None:
    """記録の ID のタグ（無ければ None。記録の ID の形でなくても None）。"""
    found = _RECORD_ID.match(record_id) if isinstance(record_id, str) else None
    return found.group("tag") if found else None


def _new_record_id(tag: str | None = None) -> str:
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    return f"s_{stamp}_{uuid.uuid4().hex[:8]}" + (f"_{tag}" if tag else "")


def cell(value) -> str:
    """表の 1 つの値の書き方（数は有効 10 桁、真偽は true / false、None は空欄、一覧は `,` で結ぶ）。"""
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if math.isinf(value):
            return "inf" if value > 0 else "-inf"
        return format(value, ".10g") if math.isfinite(value) else ""
    if isinstance(value, (list, tuple)):
        return ",".join(cell(v) for v in value)
    if isinstance(value, dict):
        return json.dumps(json_safe(value), ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")


@dataclass(frozen=True)
class RecordTable:
    """記録の隣に書く表 1 つ。`body` は TSV なら列名の行と値の行（前提の行は書くときに足す）、JSON なら全体。"""
    name: str
    body: bytes
    n_rows: int | None
    format: str = "tsv"
    meta: dict = field(default_factory=dict)


def tsv_table(name: str, columns, rows, *, meta: dict | None = None) -> RecordTable:
    """行（dict の列）から TSV の表を作る。`meta` は先頭の `# キー: 値` の行（値は `cell` で書く）。"""
    lines = ["\t".join(columns)]
    lines.extend("\t".join(cell(row.get(c)) for c in columns) for row in rows)
    return RecordTable(name=name, body=("\n".join(lines) + "\n").encode("utf-8"), n_rows=len(rows),
                       meta=dict(meta or {}))


def json_table(name: str, body: bytes) -> RecordTable:
    """結果の全量の JSON（行の表にならない欄も含む）。"""
    return RecordTable(name=name, body=body, n_rows=None, format="json")


def _table_name(name: str) -> str:
    return _TABLE_NAME.sub("_", name) or "table"


def _meta_lines(record_id: str, step: str, meta: dict) -> bytes:
    lines = [f"# schema: {TABLE_SCHEMA}", f"# record_id: {record_id}", f"# step: {step}"]
    lines.extend(f"# {key}: {cell(value)}" for key, value in meta.items() if value is not None)
    return ("\n".join(lines) + "\n").encode("utf-8")


def write_stats_record(reports_dir: Path, step: str, *, inputs: dict, parent_ids: list[str],
                       settings: dict, summary: dict, tables=(), tag: str | None = None) -> dict:
    """記録を 1 件 `<reports_dir>/stats/<record_id>.json` に書き、その内容（と `path`）を返す。

    `reports_dir` は解析フォルダ配下の `reports/`（解析フォルダそのものではない。
    `mcp_core._resolve_report_dir(holder)` の戻り値を渡す）。
    `inputs` は入力の識別（データの指紋・行列 ID など）、`parent_ids` は前の工程の記録 ID、
    `settings` は効いた設定、`summary` は要約。`server` は起動の時に測ったサーバの版
    （`version.build_stamp`。コミットと未コミットの変更の有無）。`path` は返すだけでファイルには書かない
    （解析フォルダを動かしても記録の中身は変わらない）。
    `tables`（`RecordTable` の並び）は記録の隣に `<record_id>.<name>.<format>` として先に書き、記録の `tables` に
    `{name: {file, format, n_rows, sha256}}` を載せる（表が無ければ欄ごと無い）。
    `tag`（呼び出し側はハンドルの `record_tag` を渡す）は記録の ID の末尾 `_<タグ>` と記録の `tag` の欄になる
    （形が違えば `RECORD_TAG_INVALID`）。
    """
    if step not in STEPS:
        raise DomainError("STATS_RECORD_STEP_INVALID", f"未知の工程: {step}",
                          {"step": step, "steps": list(STEPS)})
    tag = check_tag(tag)
    record_id = _new_record_id(tag)
    directory = record_dir(reports_dir)
    files: dict[str, dict] = {}
    for table in tables:
        name = _table_name(table.name)
        data = (table.body if table.format == "json"
                else _meta_lines(record_id, step, table.meta) + table.body)
        fname = f"{record_id}.{name}.{table.format}"
        try:
            write_new_bytes(directory / fname, data)
        except FileExistsError:
            raise DomainError("STATS_RECORD_EXISTS",
                              f"同名の表が既にある（上書きしない）: {fname}",
                              {"record_id": record_id}) from None
        files[name] = {"file": fname, "format": table.format, "n_rows": table.n_rows,
                       "sha256": hashlib.sha256(data).hexdigest()}
    record = json_safe({
        "schema": RECORD_SCHEMA,
        "record_id": record_id,
        **({"tag": tag} if tag else {}),
        "step": step,
        "created_at": datetime.now(timezone.utc).isoformat(),
        "server": build_stamp(),
        "inputs": dict(inputs),
        "parent_ids": list(parent_ids),
        "settings": settings,
        "summary": summary,
        **({"tables": files} if files else {}),
    })
    path = directory / f"{record_id}.json"
    try:
        write_new_json(path, record)
    except FileExistsError:
        raise DomainError("STATS_RECORD_EXISTS",
                          f"同名の記録が既にある（上書きしない）: {path.name}",
                          {"record_id": record_id}) from None
    return {**record, "path": str(path)}


def written_info(written: dict) -> dict:
    """ツールの戻り値の `record` 欄: 記録の ID・場所と、表の名前ごとの行数（JSON の表は null）。"""
    tables = written.get("tables") or {}
    return {"written": True, "record_id": written["record_id"], "path": written["path"],
            **({"tables": {name: info.get("n_rows") for name, info in tables.items()}} if tables else {})}


def find_record(reports_dirs, record_id: str) -> Path | None:
    """記録の ID から記録の JSON を探す（置き場所の候補の順。形の合わない ID は None）。"""
    if not isinstance(record_id, str) or not _RECORD_ID.match(record_id):
        return None
    for base in reports_dirs:
        path = record_dir(base) / f"{record_id}.json"
        if path.is_file():
            return path
    return None


def list_records(reports_dirs, limit: int) -> tuple[list[dict], int]:
    """新しい順に `limit` 件の記録の索引（`record_id`・`step`・`created_at`・表の行数）と、記録の総数。"""
    paths: dict[str, Path] = {}
    for base in reports_dirs:
        directory = record_dir(base)
        if not directory.is_dir():
            continue
        for path in directory.glob("s_*.json"):
            if _RECORD_ID.match(path.stem):
                paths.setdefault(path.stem, path)
    out = []
    for record_id in sorted(paths, reverse=True)[:limit]:
        try:
            record = json.loads(paths[record_id].read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        out.append({"record_id": record_id, "step": record.get("step"),
                    "created_at": record.get("created_at"),
                    "tables": {name: info.get("n_rows")
                               for name, info in (record.get("tables") or {}).items()}})
    return out, len(paths)


def _tsv_parts(lines: list[str], feature_ids) -> tuple[dict, list[str], list[str]]:
    """TSV の表を、前提の行（`meta`）・列名・行（`feature_ids` で絞った後）に分ける。"""
    meta: dict[str, str] = {}
    body = []
    for line in lines:
        if not body and line.startswith("# "):
            key, _sep, value = line[2:].partition(": ")
            meta[key] = value
        else:
            body.append(line)
    columns = body[0].split("\t") if body else []
    rows = body[1:]
    if feature_ids is not None and "feature_id" in columns:
        wanted = {str(f) for f in feature_ids}
        index = columns.index("feature_id")
        rows = [r for r in rows if (r.split("\t") + [""] * len(columns))[index] in wanted]
    return meta, columns, rows


#: `count_table` が返す組の数の上限（値の種類が多い列＝数値や ID を渡したとき、戻り値を肥大させない）。
COUNT_GROUP_LIMIT = 100
#: 数値の列を符号で数える書き方（`count_by=["verdict", "log2fc:sign"]`）。
SIGN_SUFFIX = ":sign"


def _sign(text: str) -> str:
    try:
        value = float(text)
    except ValueError:
        return ""
    return "+" if value > 0 else "-" if value < 0 else "0"


def count_table(record_path: Path, record: dict, name: str, by: list[str], *, feature_ids=None) -> dict:
    """記録の表の行を、列の値の組ごとに数える（行は返さない）。全行（`feature_ids` で絞った後）が対象。

    `by` の要素は列名か `<列名>:sign`（数値の列を符号 `+` / `-` / `0` で数える。数でない値・空欄は空）。
    戻り値は `{name, format: "counts", meta, n_rows, count_by, counts, n_groups, truncated}`。`counts` は TSV
    （`by` の列と `n`。多い順）で、組が `COUNT_GROUP_LIMIT` を超えたら多い順にそこまで（`truncated`）。
    無い表は `STATS_TABLE_NOT_FOUND`、JSON の表・無い列は `STATS_TABLE_BAD_COUNT`（`details.columns` に表の列名）。
    """
    tables = record.get("tables") or {}
    if name not in tables:
        raise DomainError("STATS_TABLE_NOT_FOUND", f"記録 {record.get('record_id')} に表 {name!r} はありません",
                          {"tables": sorted(tables)})
    info = tables[name]
    if info.get("format") == "json":
        raise DomainError("STATS_TABLE_BAD_COUNT", f"表 {name!r} は JSON なので、列で数えられません", {"table": name})
    lines = (Path(record_path).parent / info["file"]).read_text(encoding="utf-8").splitlines()
    meta, columns, rows = _tsv_parts(lines, feature_ids)
    picks = []
    for item in by:
        column, sign = (item[:-len(SIGN_SUFFIX)], True) if item.endswith(SIGN_SUFFIX) else (item, False)
        if column not in columns:
            raise DomainError("STATS_TABLE_BAD_COUNT", f"表 {name!r} に列 {column!r} はありません",
                              {"table": name, "columns": columns})
        picks.append((columns.index(column), sign))
    counts: dict[tuple, int] = {}
    for row in rows:
        cells = row.split("\t") + [""] * len(columns)
        key = tuple(_sign(cells[i]) if sign else cells[i] for i, sign in picks)
        counts[key] = counts.get(key, 0) + 1
    ordered = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    shown = ordered[:COUNT_GROUP_LIMIT]
    return {"name": name, "format": "counts", "meta": meta, "n_rows": len(rows), "count_by": list(by),
            "counts": "\n".join(["\t".join([*by, "n"]), *("\t".join([*key, str(n)]) for key, n in shown)]),
            "n_groups": len(ordered), "truncated": len(ordered) > len(shown)}


def read_table(record_path: Path, record: dict, name: str, *, offset: int = 0, limit: int = 100,
               feature_ids=None) -> dict:
    """記録の表 1 つを読む。TSV は前提の行（`meta`）と、`feature_ids` で絞った行の `offset` から `limit` 行。

    戻り値は `{name, format, meta, columns, n_rows, offset, rows (TSV), truncated, next_offset}`。JSON の表は
    `{name, format, n_bytes, text}`（行の範囲は無い。`offset` / `limit` は行の数で JSON の行を切る）。
    無い表は DomainError(`STATS_TABLE_NOT_FOUND`。`details.tables` に記録の表の名前）。
    """
    tables = record.get("tables") or {}
    if name not in tables:
        raise DomainError("STATS_TABLE_NOT_FOUND", f"記録 {record.get('record_id')} に表 {name!r} はありません",
                          {"tables": sorted(tables)})
    info = tables[name]
    path = Path(record_path).parent / info["file"]
    text = path.read_text(encoding="utf-8")
    lines = text.splitlines()
    if info.get("format") == "json":
        shown = lines[offset:offset + limit]
        return {"name": name, "format": "json", "n_lines": len(lines), "offset": offset,
                "text": "\n".join(shown), "truncated": offset + len(shown) < len(lines),
                "next_offset": offset + len(shown) if offset + len(shown) < len(lines) else None}
    meta, columns, rows = _tsv_parts(lines, feature_ids)
    shown = rows[offset:offset + limit]
    more = offset + len(shown) < len(rows)
    return {"name": name, "format": "tsv", "meta": meta, "columns": columns, "n_rows": len(rows),
            "offset": offset, "rows": "\n".join(["\t".join(columns), *shown]),
            "truncated": more, "next_offset": offset + len(shown) if more else None}
