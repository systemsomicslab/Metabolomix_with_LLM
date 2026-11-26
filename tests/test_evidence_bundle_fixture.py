"""massbank-context が写して読む見本のバンドル v4 が、今の書き出しと一致し続けること（v3 の見本は固定）。"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from tests.evidence_bundle_fixture import build_fixture_bundle

FIXTURE = Path(__file__).parent / "fixtures" / "evidence_bundle_v4"
#: v3 の見本（massbank-context が v3 も読み続ける）。書き出しはもう v3 を作らないので、作り直さずに残す。
FIXTURE_V3 = Path(__file__).parent / "fixtures" / "evidence_bundle_v3"
VOLATILE = ("exported_at", "source_analysis_id", "provenance")


def _tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def test_fixture_matches_current_exporter(tmp_path):
    build_fixture_bundle(tmp_path / "b")
    for name in ("features.tsv", "annotations.tsv", "spectrum_links.tsv",
                 "samples.tsv", "intensities.tsv"):
        assert (tmp_path / "b" / name).read_bytes() == (FIXTURE / name).read_bytes(), name
    fresh = json.loads((tmp_path / "b" / "manifest.json").read_text(encoding="utf-8"))
    kept = json.loads((FIXTURE / "manifest.json").read_text(encoding="utf-8"))
    # 書き出したサーバの版は、書き出したときのコードで変わる（見本には書かない）
    for manifest in (fresh, kept):
        manifest["exporter"].pop("code_version", None)
    assert {k: v for k, v in fresh.items() if k not in VOLATILE} == \
           {k: v for k, v in kept.items() if k not in VOLATILE}


def test_fixture_covers_the_cases_massbank_context_reads():
    rows = _tsv(FIXTURE / "intensities.tsv")
    assert {r["detected"] for r in rows} == {"true", "false"}
    assert any(r["value"] == "" for r in rows)
    samples = _tsv(FIXTURE / "samples.tsv")
    assert "" in {r["group"] for r in samples}
    assert all(r["injection_order"].isdigit() for r in samples)
    adducts = {r["adduct"] for r in _tsv(FIXTURE / "features.tsv")}
    assert "" in adducts and adducts - {""}
    manifest = json.loads((FIXTURE / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["contract_version"] == 4 and manifest["comparison"]["polarity"] == "positive"
    assert manifest["exporter"]["version"] == "evidence-v4"
    features = _tsv(FIXTURE / "features.tsv")
    assert {r["quantity_judgeable"] for r in features} == {"true", "false"}
    blank = next(r for r in features if r["quantity_judgeable"] == "false")
    assert blank["log2fc"] == blank["p_value"] == blank["q_value"] == "" and blank["detected_b"] == "0"
    levels = {r["id_evidence"] for r in _tsv(FIXTURE / "annotations.tsv")}
    assert {"msms_matched", "msms_low_score"} <= levels


def test_v3_fixture_is_kept_unchanged():
    manifest = json.loads((FIXTURE_V3 / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["contract_version"] == 3 and manifest["exporter"]["version"] == "evidence-v3"
    assert "quantity_judgeable" not in (FIXTURE_V3 / "features.tsv").read_text(encoding="utf-8")


def test_fixture_has_no_local_paths():
    text = "".join(p.read_text(encoding="utf-8") for d in (FIXTURE, FIXTURE_V3) for p in d.iterdir())
    assert ":\\" not in text and ":/" not in text.replace("file:///", "")
