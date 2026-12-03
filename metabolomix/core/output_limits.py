"""戻り値の大きさの上限（設定ファイルの `[output]`）。依存は stdlib と `core.user_config` だけ。

文脈の小さいクライアント（手元の小型モデル）は、要約に添えた表の行で文脈が埋まる。そこで、置き場所の設定と同じく
設定ファイルで上限を選べるようにする。**書かなければ今までどおり**で、既存のクライアントの戻り値は変わらない。

- `[output] max_table_rows`（整数）: ツールの戻り値（JSON）の中の表（タブ区切りの文字列）を、見出し行と最初の
  その行数だけにし、最後に省いた行数の行（`# ほか N 行は省略…`）を足す。0 以下・未設定は切らない。
  行の範囲を呼び出しが自分で指定するツール（`EXPLICIT_TABLE_READERS`）には掛けない: 掛けると、表を読みに行った
  クライアントが何度読んでも同じ数行しか得られず、読み続ける（MALM の測定 2026-11-30）。
- `[output] max_read_chars`（整数）: `read_report` が 1 回に返す表の行の文字数の上限（既定 `DEFAULT_READ_CHARS`）。
  超える手前の行で切り、`truncated` と `next_offset` で続きを示す。

設定ファイルが読めないときはここでは何も切らない（設定の誤りは、記録・ハンドル・ライブラリのツールが
`CONFIG_INVALID` の封筒で返す）。
"""
import json

from metabolomix.core import user_config

MAX_TABLE_ROWS_SETTING = "output.max_table_rows"
MAX_READ_CHARS_SETTING = "output.max_read_chars"

#: `read_report` が 1 回に返す表の行の文字数の上限の既定。全列 × 500 行は 24 万字を超え、クライアントの
#: 戻り値の上限（Claude Code は 25,000 トークン）にも文脈にも収まらない。
DEFAULT_READ_CHARS = 20_000

#: 行の範囲を呼び出しが指定するツール。`max_table_rows` を掛けない（文字数の上限は自分で守る）。
EXPLICIT_TABLE_READERS = frozenset({"read_report"})


def _int_setting(key: str) -> int | None:
    try:
        setting = user_config.get_setting(key)
    except user_config.ConfigInvalidError:
        return None
    return setting.value if setting is not None and type(setting.value) is int else None


def max_table_rows() -> int | None:
    """表に残す行数。未設定・0 以下は None（切らない）。"""
    value = _int_setting(MAX_TABLE_ROWS_SETTING)
    return value if value is not None and value > 0 else None


def max_read_chars() -> int:
    """`read_report` が 1 回に返す表の行の文字数の上限。未設定・0 以下は既定。"""
    value = _int_setting(MAX_READ_CHARS_SETTING)
    return value if value is not None and value > 0 else DEFAULT_READ_CHARS


def omitted_line(n_omitted: int, n_rows: int) -> str:
    return f"# ほか {n_omitted} 行は省略（[output] max_table_rows={n_rows}）"


def cap_table_text(text: str, n_rows: int) -> str:
    """タブ区切りの表（文字列）を、見出し行と最初の `n_rows` 行にする。`#` で始まる行と空行はそのまま残す。
    表でない文字列（タブが無い）・行が足りている表はそのまま返す。"""
    if "\t" not in text:
        return text
    kept, seen, omitted = [], 0, 0
    for line in text.split("\n"):
        if not line or line.startswith("#"):
            kept.append(line)
        elif seen <= n_rows:        # 見出し行 + n_rows 行
            kept.append(line)
            seen += 1
        else:
            omitted += 1
    if not omitted:
        return text
    return "\n".join([*kept, omitted_line(omitted, n_rows)])


def _cap(value, n_rows: int):
    if isinstance(value, dict):
        return {key: _cap(item, n_rows) for key, item in value.items()}
    if isinstance(value, list):
        return [_cap(item, n_rows) for item in value]
    if isinstance(value, str):
        return cap_table_text(value, n_rows)
    return value


def apply(tool_name: str, payload):
    """ツールの戻り値に `max_table_rows` を掛ける。JSON の文字列でない戻り値（画像・素の文章）、
    設定が無いとき、`EXPLICIT_TABLE_READERS` のツールはそのまま返す。"""
    if not isinstance(payload, str) or tool_name in EXPLICIT_TABLE_READERS:
        return payload
    n_rows = max_table_rows()
    if n_rows is None or "\\t" not in payload:   # JSON の中のタブは \t と書かれる
        return payload
    try:
        data = json.loads(payload)
    except ValueError:
        return payload
    capped = _cap(data, n_rows)
    if capped == data:
        return payload
    return json.dumps(capped, ensure_ascii=False, separators=(",", ":"))


def cap_rows_by_chars(rows: str, limit: int) -> tuple[str, int | None]:
    """見出し行つきの行の文字列を、`limit` 字を超える手前の行で切る（少なくとも 1 行は返す）。
    戻り値は（切った文字列, 残した行数。切らなければ None）。"""
    if len(rows) <= limit:
        return rows, None
    lines = rows.split("\n")
    kept, used = [lines[0]], len(lines[0])
    for line in lines[1:]:
        if len(kept) > 1 and used + 1 + len(line) > limit:
            break
        kept.append(line)
        used += 1 + len(line)
    n_kept = len(kept) - 1
    if n_kept >= len(lines) - 1:
        return rows, None
    return "\n".join(kept), n_kept
