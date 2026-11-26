"""質量のずれの較正（r2 の 4）。

ST002901 の r2 では、陰イオンの低 m/z が +11〜12 ppm ずれているのを知りながら ±8 ppm で探し、コハク酸の単量体・ウラシル・
N-アセチルグリシンを「無い」とした。較正は読み込みの後に 1 度、極性・m/z の帯ごとに中心と幅を測り、目標照合・主張の根拠・
新しい知見の候補・キュレーションの質量の帯・ライブラリの ppm の絞り込みに自動で当てる。`ppm` と `ppm_offset` の引数は無い。
"""
from __future__ import annotations

import json

import anyio
import pytest

from metabolomix.analysis import mass_calibration as cal
from metabolomix.analysis.feature_search import match_target, normalize_targets
from metabolomix.analysis.feature_search import rule_hash as search_rule_hash
from metabolomix.analysis.mass_accuracy import normalize_novel_spec, novel_candidates, rule_hash
from metabolomix.core.atomic_io import DomainError
from tests.test_feature_search import MH, _candidate, _dataset, _gaba, _shift


def _calibration(center: float, width: float, polarity: str = "positive") -> dict:
    """どの帯も同じ中心と幅の較正（`measure` と同じ形）。"""
    bands = [{"min_mz": low, "max_mz": high, "n": 20, "center_ppm": center, "width_ppm": width, "basis": "band"}
             for low, high in zip((None, *cal.BAND_EDGES), (*cal.BAND_EDGES, None))]
    return {"schema": cal.SCHEMA, "by_polarity": {polarity: {"n": 80, "bands": bands}}}


class _Sme:
    """SME の rank 1 の同定だけを持つ最小のデータセット（`mass_accuracy.sme_ppm` が読む欄）。"""

    def __init__(self, rows):
        self.feature_ids = [str(i) for i in range(len(rows))]
        self.feature_metadata = {fid: {"rt": 1.0} for fid in self.feature_ids}
        self.feature_candidates = {
            fid: [{"rank": 1, "theoretical_mass_to_charge": theo, "exp_mass_to_charge": theo * (1 + ppm / 1e6),
                   "adduct": adduct, "chemical_name": f"c{fid}", "inchikey": None}]
            for fid, (theo, ppm, adduct) in zip(self.feature_ids, rows)}


def _rows(n, theo, center, adduct, spread=1.0):
    # 中心のまわりに ±spread で散らす（MAD は spread の半分程度）
    return [(theo + i * 0.1, center + spread * ((i % 5) - 2) / 2, adduct) for i in range(n)]


def test_measure_fits_each_polarity_and_band():
    ds = _Sme(_rows(30, 117.0, 11.5, "[M-H]-") + _rows(30, 450.0, 1.0, "[M-H]-")
              + _rows(4, 250.0, -3.0, "[M-H]-") + _rows(5, 300.0, -2.0, "[M+H]+"))
    got = cal.measure(ds)
    neg = got["by_polarity"]["negative"]
    low, mid, high, top = neg["bands"]
    assert low["basis"] == "band" and low["center_ppm"] == pytest.approx(11.5, abs=0.01)
    assert low["width_ppm"] >= cal.MIN_WIDTH_PPM
    assert mid["basis"] == "polarity" and mid["n"] == 4      # 帯の同定が少なければ極性の全体
    assert high["basis"] == "band" and high["center_ppm"] == pytest.approx(1.0, abs=0.01)
    assert top["n"] == 0 and top["basis"] == "polarity"
    # 同定が少ない極性は中心 0・既定の幅
    assert {b["basis"] for b in got["by_polarity"]["positive"]["bands"]} == {"default"}
    assert cal.window(got, 117.5, "negative")["center_ppm"] == pytest.approx(11.5, abs=0.01)
    assert cal.window(got, 300.0, "positive") == {"center_ppm": 0.0, "width_ppm": cal.DEFAULT_WIDTH_PPM,
                                                 "basis": "default"}


def test_width_follows_the_spread():
    tight = cal.measure(_Sme(_rows(30, 150.0, 0.0, "[M+H]+", spread=0.2)))
    wide = cal.measure(_Sme(_rows(30, 150.0, 0.0, "[M+H]+", spread=6.0)))
    assert tight["by_polarity"]["positive"]["bands"][0]["width_ppm"] == cal.MIN_WIDTH_PPM
    assert wide["by_polarity"]["positive"]["bands"][0]["width_ppm"] > 10


def test_window_without_polarity_uses_the_only_one_and_defaults_without_calibration():
    only = _calibration(-4.0, 5.0, "negative")
    assert cal.window(only, 150.0, None)["center_ppm"] == -4.0
    assert cal.window(None, 150.0, "positive") == {"center_ppm": 0.0, "width_ppm": cal.DEFAULT_WIDTH_PPM,
                                                  "basis": "default"}
    assert "測れない" in cal.summary_line({"by_polarity": {}})
    assert "negative" in cal.summary_line(only) and "-4.0±5" in cal.summary_line(only)


def test_calibration_is_measured_once_per_dataset():
    ds = _Sme(_rows(20, 150.0, 2.0, "[M+H]+"))
    first = cal.calibration_of(ds)
    assert cal.calibration_of(ds) is first
    ds.feature_candidates = dict(ds.feature_candidates)        # 同定が入れ替われば測り直す
    assert cal.calibration_of(ds) is not first


def test_target_matching_is_centered_on_the_calibration():
    ds = _dataset({"20": {"mz": _shift(MH, -12.0), "rt": 2.0, "candidates": [_candidate()]}})
    [plain] = normalize_targets([_gaba(rt_min=2.0)], dataset_polarity="positive")
    [calibrated] = normalize_targets([_gaba(rt_min=2.0, ppm=1)], dataset_polarity="positive",
                                     calibration=_calibration(-11.0, 3.0))
    assert plain["mz_window"]["[M+H]+"] == {"center_ppm": 0.0, "width_ppm": cal.DEFAULT_WIDTH_PPM,
                                            "basis": "default"}
    assert "ppm" not in calibrated                             # 目標の ppm は使わない
    assert match_target(ds, plain, max_results=5)["counts"]["mass"] == 0
    out = match_target(ds, calibrated, max_results=5)
    assert out["status"] == "resolved"
    row = out["candidates"][0]
    assert row["ppm"] == pytest.approx(-12.0, abs=1e-6)
    assert row["ppm_calibrated"] == pytest.approx(-1.0, abs=1e-6)
    assert search_rule_hash([plain]) != search_rule_hash([calibrated])


def test_scan_width_keeps_the_calibrated_center():
    [wide] = normalize_targets([_gaba()], dataset_polarity="positive", calibration=_calibration(-11.0, 3.0),
                               width_ppm=20)
    assert wide["mz_window"]["[M+H]+"] == {"center_ppm": -11.0, "width_ppm": 20.0, "basis": "scan"}


def test_novel_candidates_use_the_calibration():
    ds = _Sme([(150.0, -12.0, "[M+H]+")])
    stats = {"0": {"log2fc_test_over_ref": 1.0, "p": 0.001, "q": 0.001}}
    base = {"statistics": {"result_id": "r"}}
    plain = normalize_novel_spec(base)
    shifted = normalize_novel_spec(base, calibration=_calibration(-11.0, 3.0))
    assert novel_candidates(ds, plain, stats, group_ref="A", group_test="B") == []
    [row] = novel_candidates(ds, shifted, stats, group_ref="A", group_test="B")
    assert row["ppm"] == pytest.approx(-12.0) and row["ppm_calibrated"] == pytest.approx(-1.0)
    assert rule_hash(plain) != rule_hash(shifted)              # 較正は規則に入る
    with pytest.raises(DomainError):                           # 道具の層が外す前の ppm は形の誤り
        normalize_novel_spec({**base, "ppm": {"default": 5}})


def test_novel_tool_drops_the_retired_mass_settings_with_a_note():
    from metabolomix.tools.reanalysis_tools import _drop_retired_novel_settings

    notes: list[str] = []
    spec = {"statistics": {"result_id": "r"}, "ppm": {"default": 5}, "ppm_offset": {"default": -3}}
    assert _drop_retired_novel_settings(spec, notes) == {"statistics": {"result_id": "r"}}
    assert len(notes) == 1 and "ppm, ppm_offset" in notes[0]


def test_curation_mass_band_reads_the_calibrated_error():
    from metabolomix.curation import judge

    th = judge.resolve_thresholds(None)
    assert judge._mz({"ppm": 12.0}, th)["band"] == "FAIL"
    assert judge._mz({"ppm": 12.0, "ppm_calibrated": 0.5}, th)["band"] == "PASS"


def test_retired_argument_is_noted_not_dropped_silently(monkeypatch):
    from mcp.server.fastmcp import FastMCP

    from metabolomix.core import retired_arguments

    app = FastMCP("retired-test")

    @app.tool(structured_output=False)
    def probe(a: int = 1) -> str:
        return json.dumps({"a": a, "notes": ["既存"]})

    monkeypatch.setitem(retired_arguments.RETIRED, "probe", {"old": "要らなくなった"})
    assert retired_arguments.install(app) is True and retired_arguments.install(app) is False

    async def call(arguments):
        return await app.call_tool("probe", arguments)

    def text(result):
        blocks = result[0] if isinstance(result, tuple) else result
        return json.loads(blocks[0].text)

    out = text(anyio.run(call, {"a": 2, "old": 5}))
    assert out["a"] == 2 and out["notes"][0] == "既存"
    assert "old" in out["notes"][1] and "要らなくなった" in out["notes"][1]
    assert text(anyio.run(call, {"a": 3})) == {"a": 3, "notes": ["既存"]}


def test_feature_search_no_longer_takes_ppm_offset():
    import inspect

    from metabolomix.core import retired_arguments
    from metabolomix.tools.dataset_analysis_tools import dataset_feature_search

    assert "ppm_offset" not in inspect.signature(dataset_feature_search).parameters
    assert "ppm_offset" in retired_arguments.RETIRED["dataset_feature_search"]



def _annotated(rows, matched):
    """`_Sme` に MS-DIAL の判定（`matched[i]` が偽なら MS/MS はあるが一致していない＝低スコア）を付ける。"""
    ds = _Sme(rows)
    ds.feature_annotations = {fid: {"spectrum_matched": bool(m), "ms2_presence": True}
                              for fid, m in zip(ds.feature_ids, matched)}
    return ds


def test_calibration_uses_msms_matched_identifications_first():
    """PM レビューの 4: 低スコアの同定（取り違えを含む）で幅を広げない。帯に一致が足りれば一致だけで測る。"""
    good = _rows(12, 150.0, 2.0, "[M+H]+", spread=0.4)
    loose = [(150.0 + i * 0.1, (-1) ** i * 25.0, "[M+H]+") for i in range(30)]     # 低スコア: ±25 ppm に散る
    ds = _annotated(good + loose, [True] * 12 + [False] * 30)
    band = cal.measure(ds)["by_polarity"]["positive"]["bands"][0]
    assert band["basis"] == "band" and band["evidence"] == "msms_matched"
    assert band["n"] == 42 and band["n_matched"] == 12
    assert band["center_ppm"] == pytest.approx(2.0, abs=0.2) and band["width_ppm"] <= 5
    assert "notes" not in cal.measure(ds)
    # 一致が足りない帯は低スコア込みで測り、印と注記を付ける。幅は上限で切る
    few = _annotated(good[:3] + loose, [True] * 3 + [False] * 30)
    got = cal.measure(few)
    band = got["by_polarity"]["positive"]["bands"][0]
    assert band["evidence"] == "all_rank1" and band["width_ppm"] == cal.MAX_WIDTH_PPM
    assert band["capped_from_ppm"] > cal.MAX_WIDTH_PPM
    assert len(got["notes"]) == 2
    win = cal.window(got, 150.0, "positive")
    assert win["evidence"] == "all_rank1" and win["capped_from_ppm"] == band["capped_from_ppm"]
    line = cal.summary_line(got)
    assert "(低スコア込み)" in line and "(上限)" in line and "MS/MS 一致 3 件" in line


def test_calibration_ignores_requalification():
    """較正は読み込みの後に 1 度測るので、判定し直し（library_msms_qualify）を見ない。"""
    rows = _rows(12, 150.0, 2.0, "[M+H]+", spread=0.4)
    ds = _annotated(rows, [False] * 12)
    ds.identity_requalified = {fid: {"verdict": "qualified", "rule_hash": "h"} for fid in ds.feature_ids}
    band = cal.measure(ds)["by_polarity"]["positive"]["bands"][0]
    assert band["n_matched"] == 0 and band["evidence"] == "all_rank1"



def test_a_known_polarity_does_not_borrow_the_other_polaritys_calibration():
    """PM レビューの 15: 較正が陰だけのとき、陽の目標は既定の窓（陰の中心と幅を借りない）。極性が分からないとき
    （None・較正が unknown だけ）だけ、ただ 1 つの較正を使う。"""
    negative = _calibration(-4.0, 5.0, "negative")
    assert cal.window(negative, 150.0, "positive") == {"center_ppm": 0.0, "width_ppm": cal.DEFAULT_WIDTH_PPM,
                                                      "basis": "default"}
    assert cal.window(negative, 150.0, "negative")["center_ppm"] == -4.0
    assert cal.window(negative, 150.0, None)["center_ppm"] == -4.0
    unknown = _calibration(3.0, 4.0, "unknown")
    assert cal.window(unknown, 150.0, "positive")["center_ppm"] == 3.0
