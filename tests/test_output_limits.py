"""戻り値の大きさの上限（`[output]`）、記録の表の件数の集計、入口の取り違えの案内、説明文の最初の段落。

文脈の小さいクライアント（手元の小型モデル）向けの直し（MALM の多段の測定 2026-11）。fixture はテスト自身が tmp に作る。
"""
from __future__ import annotations

import asyncio
import json

import pytest

import server
from metabolomix.analysis import stats_records
from metabolomix.core import handle_dispatch, output_limits, session_state, user_config
from metabolomix.core.atomic_io import DomainError
from metabolomix.dataset import opening
from metabolomix.tools.reports import read_report
from metabolomix.tools.stats_tools import dataset_compare, dataset_preprocess
from tests.config_fixtures import use_config
from tests.test_stats_results import _ds

TABLE = "\n".join(["# note: kept", "a\tb", *(f"{i}\t{i * 2}" for i in range(10))])


# --- 表の行数（[output] max_table_rows） -------------------------------------------------

def test_cap_table_text_keeps_header_and_n_rows_and_says_how_many_were_dropped():
    out = output_limits.cap_table_text(TABLE, 3).split("\n")
    assert out[:5] == ["# note: kept", "a\tb", "0\t0", "1\t2", "2\t4"]
    assert out[5] == output_limits.omitted_line(7, 3) and len(out) == 6
    assert output_limits.cap_table_text("a\tb\n1\t2", 3) == "a\tb\n1\t2"       # 足りている表はそのまま
    assert output_limits.cap_table_text("タブの無い文章\n2 行目", 1) == "タブの無い文章\n2 行目"


def test_apply_does_nothing_without_the_setting():
    payload = json.dumps({"top": TABLE})
    assert output_limits.max_table_rows() is None
    assert output_limits.apply("dataset_compare", payload) == payload


def test_apply_caps_nested_tables_only_when_configured(tmp_path, monkeypatch):
    use_config(monkeypatch, tmp_path, {"output.max_table_rows": 2})
    payload = json.dumps({"status": "success", "top": TABLE, "nested": {"members": TABLE, "n": 5},
                          "facts": ["表でない文字列"]}, ensure_ascii=False)
    out = json.loads(output_limits.apply("dataset_compare", payload))
    assert out["top"].split("\n")[-1] == output_limits.omitted_line(8, 2)
    assert out["nested"]["members"] == out["top"] and out["nested"]["n"] == 5
    assert out["facts"] == ["表でない文字列"] and out["status"] == "success"
    # 行の範囲を呼び出しが指定するツールには掛けない（掛けると、何度読んでも同じ数行しか返らない）
    assert output_limits.apply("read_report", payload) == payload
    # JSON でない戻り値・文字列でない戻り値はそのまま
    assert output_limits.apply("list_data_files", TABLE) == TABLE
    assert output_limits.apply("dataset_plot", [1, 2]) == [1, 2]


@pytest.mark.parametrize("value", [0, -1])
def test_non_positive_setting_means_no_cap(tmp_path, monkeypatch, value):
    use_config(monkeypatch, tmp_path, {"output.max_table_rows": value, "output.max_read_chars": value})
    assert output_limits.max_table_rows() is None
    assert output_limits.max_read_chars() == output_limits.DEFAULT_READ_CHARS


def test_installed_tools_pass_through_the_cap(tmp_path, monkeypatch):
    """包み（handle_dispatch.install）を通った戻り値に上限が掛かる。"""
    use_config(monkeypatch, tmp_path, {"output.max_table_rows": 1})

    async def runner(**_kwargs):
        return json.dumps({"rows": TABLE})

    limited = handle_dispatch._limit_output(runner, "dataset_compare")
    out = json.loads(asyncio.run(limited()))
    assert out["rows"].split("\n")[-1] == output_limits.omitted_line(9, 1)
    for name in ("dataset_compare", "read_report", "load_dataset"):
        assert server.mcp._tool_manager._tools[name].is_async


# --- read_report: 件数の集計と文字数の上限 -------------------------------------------------

def _record_with_table(tmp_path, rows: list[str]):
    path = tmp_path / "s_test.json"
    (tmp_path / "s_test.rows.tsv").write_text(
        "\n".join(["# normalization: none", "feature_id\tverdict\tlog2fc", *rows]) + "\n", encoding="utf-8")
    record = {"record_id": "s_test", "tables": {"rows": {"file": "s_test.rows.tsv", "format": "tsv", "n_rows": len(rows)},
                                                "result": {"file": "s_test.result.json", "format": "json"}}}
    (tmp_path / "s_test.result.json").write_text("{}", encoding="utf-8")
    return path, record


def test_count_table_counts_value_combinations_and_signs(tmp_path):
    path, record = _record_with_table(tmp_path, [
        "f1\tchanged\t1.5", "f2\tchanged\t-2", "f3\tchanged\t0.3", "f4\tinconclusive\t", "f5\tinconclusive\t0"])
    out = stats_records.count_table(path, record, "rows", ["verdict", "log2fc:sign"])
    assert out["format"] == "counts" and out["n_rows"] == 5 and out["n_groups"] == 4 and not out["truncated"]
    assert out["meta"] == {"normalization": "none"}
    lines = [line.split("\t") for line in out["counts"].split("\n")]
    assert lines[0] == ["verdict", "log2fc:sign", "n"] and lines[1] == ["changed", "+", "2"]
    assert sorted(map(tuple, lines[2:])) == [("changed", "-", "1"), ("inconclusive", "", "1"), ("inconclusive", "0", "1")]
    only = stats_records.count_table(path, record, "rows", ["verdict"], feature_ids=["f1", "f4"])
    assert only["n_rows"] == 2 and only["counts"].split("\n")[1:] == ["changed\t1", "inconclusive\t1"]


def test_count_table_rejects_unknown_columns_and_json_tables(tmp_path):
    path, record = _record_with_table(tmp_path, ["f1\tchanged\t1"])
    with pytest.raises(DomainError) as missing:
        stats_records.count_table(path, record, "rows", ["no_such"])
    assert missing.value.code == "STATS_TABLE_BAD_COUNT"
    assert missing.value.details["columns"] == ["feature_id", "verdict", "log2fc"]
    with pytest.raises(DomainError) as as_json:
        stats_records.count_table(path, record, "result", ["verdict"])
    assert as_json.value.code == "STATS_TABLE_BAD_COUNT"
    with pytest.raises(DomainError) as no_table:
        stats_records.count_table(path, record, "nope", ["verdict"])
    assert no_table.value.code == "STATS_TABLE_NOT_FOUND"


def test_count_table_truncates_many_groups(tmp_path):
    n = stats_records.COUNT_GROUP_LIMIT + 5
    path, record = _record_with_table(tmp_path, [f"f{i}\tchanged\t{i}" for i in range(n)])
    out = stats_records.count_table(path, record, "rows", ["feature_id"])
    assert out["n_groups"] == n and out["truncated"]
    assert len(out["counts"].split("\n")) == stats_records.COUNT_GROUP_LIMIT + 1


def test_cap_rows_by_chars_cuts_before_the_limit_and_keeps_one_row():
    rows = "\n".join(["h1\th2", *(f"{i:04d}\t{'x' * 20}" for i in range(50))])
    cut, kept = output_limits.cap_rows_by_chars(rows, 200)
    assert kept is not None and 1 <= kept < 50 and len(cut) <= 200
    assert cut.split("\n")[0] == "h1\th2" and len(cut.split("\n")) == kept + 1
    assert output_limits.cap_rows_by_chars(rows, 10 ** 6) == (rows, None)
    one, kept_one = output_limits.cap_rows_by_chars(rows, 5)       # 上限より長い行でも 1 行は返す
    assert kept_one == 1 and one.split("\n")[1].startswith("0000")


@pytest.fixture
def compared(tmp_path):
    state = _ds()
    state.analysis_dir = str(tmp_path / "analysis")
    session_state.session.dataset = state
    flat = dict(drift_mode="off", blank_min_ratio=None, detection_min_rate=None, max_qc_rsd=None, max_d_ratio=None,
                normalize="none")
    matrix_id = json.loads(dataset_preprocess(**flat))["matrix_id"]
    return json.loads(dataset_compare(reference_group="C", test_group="T", matrix_id=matrix_id))


def test_contrast_summary_carries_the_direction_counts(compared):
    """「何件が増え、何件が減ったか」を、対比の要約で読める（全行の表を数えに行かせない）。"""
    contrast = compared["contrasts"][0]
    direction = contrast["changed_direction"]
    assert set(direction) == {"up", "down"}
    assert direction["up"] + direction["down"] == contrast["verdicts"]["changed"] >= 3
    used = compared["normalization_sensitivity"]["used"]
    by_method = compared["normalization_sensitivity"]["by_contrast"][contrast["contrast_id"]][used]
    assert (direction["up"], direction["down"]) == (by_method["n_up"], by_method["n_down"])


def test_read_report_counts_rows_without_returning_them(compared):
    rid = compared["record"]["record_id"]
    contrast = compared["contrasts"][0]
    out = json.loads(read_report(analysis_id=rid, table="rows", count_by=["verdict", "log2fc:sign"]))
    assert out["format"] == "counts" and "rows" not in out and out["record_id"] == rid
    counts = {tuple(line.split("\t")[:2]): int(line.split("\t")[2]) for line in out["counts"].split("\n")[1:]}
    assert counts.get(("changed", "+"), 0) == contrast["changed_direction"]["up"]
    assert counts.get(("changed", "-"), 0) == contrast["changed_direction"]["down"]
    assert sum(counts.values()) == out["n_rows"] == sum(contrast["verdicts"].values())
    bad = json.loads(read_report(analysis_id=rid, table="rows", count_by=["no_such_column"]))
    assert bad["error"]["code"] == "STATS_TABLE_BAD_COUNT"
    assert json.loads(read_report(analysis_id=rid, table="rows", count_by=[]))["error"]["code"] == "DATASET_BAD_REQUEST"
    assert "count_by" in json.loads(read_report(analysis_id=rid))["next"]


def test_read_report_cuts_rows_at_the_character_limit(compared, tmp_path, monkeypatch):
    rid = compared["record"]["record_id"]
    whole = json.loads(read_report(analysis_id=rid, table="rows"))
    assert whole["truncated"] is False and "notes" not in whole
    n_rows = whole["n_rows"]
    use_config(monkeypatch, tmp_path, {"output.max_read_chars": 600})
    first = json.loads(read_report(analysis_id=rid, table="rows"))
    kept = len(first["rows"].split("\n")) - 1
    assert 1 <= kept < n_rows and first["truncated"] is True and first["next_offset"] == kept
    assert "600 字の上限" in first["notes"][0] and "count_by" in first["notes"][0]
    # 続きを next_offset から読めば、全行がちょうど 1 回ずつ出る
    seen, offset = first["rows"].split("\n")[1:], first["next_offset"]
    while offset is not None:
        page = json.loads(read_report(analysis_id=rid, table="rows", offset=offset))
        seen += page["rows"].split("\n")[1:]
        offset = page["next_offset"]
    assert seen == whole["rows"].split("\n")[1:]
    narrow = json.loads(read_report(analysis_id=rid, table="rows", columns=["feature_id", "verdict"]))
    assert narrow["truncated"] is False and len(narrow["rows"].split("\n")) - 1 == n_rows


# --- load_dataset: 入口の取り違え -----------------------------------------------------------

def test_wrong_entry_is_named_before_reading(tmp_path):
    folder = tmp_path / "analysis"
    folder.mkdir()
    (folder / "AlignResult.arf2").write_bytes(b"\x00\x01\xff")
    (folder / "AlignResult.arf").write_bytes(b"\x00")
    for kind, target in (("mztab_path", folder / "AlignResult.arf2"), ("mztab_path", folder),
                         ("pipeline_path", folder), ("job_path", folder)):
        with pytest.raises(DomainError) as raised:
            opening._reject_wrong_entry(kind, target)
        assert raised.value.code == "DATASET_BAD_REQUEST"
        assert raised.value.details["use"] == "directory"
        assert raised.value.details["directory"] == str(folder)
        assert "directory" in raised.value.message
    with pytest.raises(DomainError) as via_tool:
        opening.open_dataset(mztab_path=str(folder / "AlignResult.arf2"))
    assert via_tool.value.details["use"] == "directory"


def test_right_entries_are_not_rejected(tmp_path):
    folder = tmp_path / "analysis"
    folder.mkdir()
    (folder / "AlignResult.arf2").write_bytes(b"\x00")
    opening._reject_wrong_entry("directory", folder)
    opening._reject_wrong_entry("mztab_path", tmp_path / "result.mzTab")       # 無いファイルは読む側が断る
    run = tmp_path / "run"
    run.mkdir()
    (run / "pipeline-run.json").write_text("{}", encoding="utf-8")
    (run / "x.arf").write_bytes(b"\x00")
    opening._reject_wrong_entry("pipeline_path", run)                           # 記録があれば run として読む
    empty = tmp_path / "empty"
    empty.mkdir()
    opening._reject_wrong_entry("pipeline_path", empty)                         # 出力も無ければ「見つからない」に任せる
    opening._reject_wrong_entry("job_path", tmp_path / "analysis-job.json")


# --- 設定ファイルの指し先が無いとき ---------------------------------------------------------

def test_missing_override_notice_names_the_resolved_path(tmp_path, monkeypatch):
    monkeypatch.delenv(user_config.CONFIG_ENV, raising=False)
    assert user_config.missing_override_notice() is None            # 上書きしていなければ何も言わない
    present = tmp_path / "lipidmix.local.toml"
    present.write_text("", encoding="utf-8")
    monkeypatch.setenv(user_config.CONFIG_ENV, str(present))
    assert user_config.missing_override_notice() is None
    monkeypatch.setenv(user_config.CONFIG_ENV, str(tmp_path / "nowhere.toml"))
    absolute = user_config.missing_override_notice()
    assert str(tmp_path / "nowhere.toml") in absolute and "相対パス" not in absolute
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv(user_config.CONFIG_ENV, "runs/x/lipidmix.eval.toml")
    relative = user_config.missing_override_notice()
    assert str(tmp_path / "runs" / "x" / "lipidmix.eval.toml") in relative and "相対パス" in relative


# --- 説明文の最初の段落 ---------------------------------------------------------------------

#: 最初の段落（最初の空行まで）の長さの上限。文脈の小さいクライアントは、定義を「最初の段落＋引数の名前と型」に
#: 縮めて渡す。引数の説明が空行なしで続くと、縮めた定義にそれが全部入る。
SUMMARY_PARAGRAPH_LIMIT = 320


def test_every_tool_description_starts_with_a_short_summary_paragraph():
    too_long = {name: len(first) for name, tool in server.mcp._tool_manager._tools.items()
                if len(first := (tool.description or "").strip().split("\n\n")[0]) > SUMMARY_PARAGRAPH_LIMIT}
    assert not too_long, f"最初の段落が長い（要約の後に空行を入れる）: {too_long}"
