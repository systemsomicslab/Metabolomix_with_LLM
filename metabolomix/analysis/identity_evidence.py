"""同定を「名前と証拠の水準の組」として持つ（r2 の 12）。

MS-DIAL の注釈は、確かな名前（MS/MS がライブラリと閾値を超えて一致）と、弱い一致（`low score:`）・MS/MS を
使わない m/z と RT だけの一致（`no MS2:` / `w/o MS2:`）が同じ「名前」の欄に並ぶ。mzTab-M では印は SML の名前に
だけ付き、SME の名前には付かない。さらに脂質（研究室 MSP と LBM）の注釈は、弱い一致でも名前に印を付けない
（r2 の MTBLS6965: `Cer 12:1;O3/18:2(2OH)` は MS/MS があるが一致していない）。そこで水準は名前の印ではなく、
MS-DIAL の判定の欄（SML の `opt_global_ms2_presence` / `opt_global_spectrum_matched`、`.arf2` の代表の
`is_spectrum_match`）から先に決め、欄が無いときだけ名前の印を読む。

水準（`LEVELS`。差の書き出しの契約 v2 の `id_evidence` と同じ値。注釈なしは内部だけ）:

- `msms_matched`: MS/MS がライブラリと閾値を超えて一致した。
- `msms_low_score`: MS/MS はあるが一致が弱い（MS-DIAL の `low score:`、脂質の印の無い不一致）。
- `ms1_only`: MS/MS を使わず m/z と RT だけで合わせた（`no MS2:` / `w/o MS2:`）。
- `curated`: キュレーションで置き換えた（`curation.apply.identity_for`）。
- `unannotated`: 名前が無い（内部だけ。書き出しの行には出ない）。

`library_msms_qualify` で判定し直したもの（`record_requalification`）があれば、それを先に使う（`qualified` →
`msms_matched`、`not_qualified` → `msms_low_score`）。判定し直しは今の同定と同じ物質を目標にしたときだけ残り、水準だけを
変える（名前と InChIKey は MS-DIAL のまま。別の物質を確かな同定に格上げしない）。

表で名前を出すときは `display_name`: `msms_matched` と `curated` は名前そのもの、それに届かない名前は
`m/z@RT（候補 X、MS1 のみ）` の形にして、確かな名前と取り違えさせない。
"""
from __future__ import annotations

import re

__all__ = ["LEVELS", "CONTRACT_LEVELS", "LEVEL_TEXT", "split_marker", "feature_evidence", "feature_inchikey",
           "id_evidence", "display_name", "record_requalification", "level_counts"]

LEVELS = ("msms_matched", "msms_low_score", "ms1_only", "curated", "unannotated")
#: 差の書き出しの契約 v2 の `id_evidence` がとる値（注釈なしの行は書き出さない）。
CONTRACT_LEVELS = ("msms_matched", "msms_low_score", "ms1_only", "curated")
#: 表の候補の書き方（`display_name`）。
LEVEL_TEXT = {"msms_low_score": "MS/MS の一致が弱い", "ms1_only": "MS1 のみ"}

#: MS-DIAL の名前の確からしさの印。`msdial/lipid_identity._MSDIAL_QUALIFIER_RE` と同じ広さ（`w/o MS1:`・`unsettled:`・
#: 空白の有無の違いも外す。PM レビューの 19）。
_MARKER = re.compile(r"^\s*(low\s*score|no\s*ms2|w/?o\s*ms[12]|unsettled)\s*:\s*", re.IGNORECASE)
#: 印（小文字にして空白と `/` を除いたもの）→ 水準。`unsettled:`（構造が決まらない）と `w/o MS1:` は MS/MS の側の注釈だが
#: 確かな一致とは読まない（`msms_low_score`）。
_MARKER_LEVEL = {"lowscore": "msms_low_score", "noms2": "ms1_only", "woms2": "ms1_only",
                 "woms1": "msms_low_score", "unsettled": "msms_low_score"}
#: 判定し直しの結果の置き場（DatasetState の属性 `identity_requalified`）。
_REQUALIFIED_ATTR = "identity_requalified"


def split_marker(name) -> tuple[str | None, str | None]:
    """MS-DIAL の名前の確からしさの印を外す。`(印の水準, 印を外した名前)`。印が無ければ `(None, 名前)`。"""
    if name is None:
        return None, None
    text = str(name).strip()
    if not text or text.lower() == "null":
        return None, None
    match = _MARKER.match(text)
    if not match:
        return None, text
    rest = text[match.end():].strip()
    return _MARKER_LEVEL[re.sub(r"[\s/]", "", match.group(1).lower())], rest or None


def _level_from_flags(annotation: dict) -> str | None:
    """MS-DIAL の判定の欄（mzTab の SML 拡張列・`.arf2` の代表）から。欄が無ければ None。"""
    matched = annotation.get("spectrum_matched")
    presence = annotation.get("ms2_presence")
    if matched is True:
        return "msms_matched"
    if matched is False:
        return "msms_low_score" if presence is True else "ms1_only" if presence is False else None
    return None


def record_requalification(ds, feature_id, *, verdict: str, rule_hash: str | None) -> None:
    """`library_msms_qualify` の判定をデータセットに残す（同じ特徴は後の判定で置き換える）。

    `qualified` / `not_qualified` だけを残す（`not_evaluable` は MS-DIAL の判定のまま）。水準だけを残し、名前と InChIKey は
    持たない（今の同定と同じ物質を目標にした判定だけを残すので、名前は MS-DIAL のものと同じ。表の名前と InChIKey が
    食い違わない）。"""
    if verdict not in ("qualified", "not_qualified"):
        return
    store = getattr(ds, _REQUALIFIED_ATTR, None)
    if store is None:
        store = {}
        setattr(ds, _REQUALIFIED_ATTR, store)
    store[str(feature_id)] = {"verdict": verdict, "rule_hash": rule_hash}


def feature_evidence(ds, fid, *, curated: dict | None = None, requalified: bool = True) -> dict:
    """特徴 1 つの同定の組 `{level, name, source}`。

    `name` は印を外した名前（無ければ None）。`source` は水準を決めた根拠: `curation` / `requalified` /
    `msdial_flags` / `msdial_marker` / `sme`（判定の欄も印も無く、SME の同定がある）/ `name_only` /
    `inchikey_only`（名前が無く InChIKey だけ）/ `none`。名前が無くても InChIKey（最良証拠・曖昧でない SML・SME の
    1 位）があれば同定はある（差の書き出しは InChIKey のある行を出すので、その行の水準は空にならない）。
    `curated` はキュレーションで置き換えた同定（`{name, inchikey}`。書き出しと根拠バンドルが渡す）。
    `requalified=False` は `library_msms_qualify` の判定し直しを見ない（MS-DIAL の判定だけ。質量の較正が使う）。
    """
    key = str(fid)
    if curated is not None:
        return {"level": "curated", "name": curated.get("name"), "source": "curation"}
    meta = (getattr(ds, "feature_metadata", None) or {}).get(fid) or {}
    annotation = (getattr(ds, "feature_annotations", None) or {}).get(fid) or {}
    marker, sml_name = split_marker(annotation.get("name"))
    _, sme_name = split_marker(meta.get("name"))
    candidates = (getattr(ds, "feature_candidates", None) or {}).get(fid) or []
    # 名前は最良証拠（feature_metadata）→ SML → SME の 1 位の順（SME の名前には印が付かない）
    top = min(candidates, key=lambda c: (c.get("rank") is None, c.get("rank") or 0)) if candidates else {}
    _, candidate_name = split_marker(top.get("chemical_name"))
    name = sme_name or sml_name or candidate_name
    inchikey = _inchikey(meta, annotation, top)
    requalified = (getattr(ds, _REQUALIFIED_ATTR, None) or {}).get(key) if requalified else None
    if requalified is not None:
        level = "msms_matched" if requalified["verdict"] == "qualified" else "msms_low_score"
        return {"level": level, "name": name, "source": "requalified"}
    if not name and not inchikey and not annotation.get("ambiguous"):
        return {"level": "unannotated", "name": None, "source": "none"}
    flagged = _level_from_flags(annotation)
    if flagged is not None:
        return {"level": flagged, "name": name, "source": "msdial_flags"}
    if marker is not None:
        return {"level": marker, "name": name, "source": "msdial_marker"}
    if candidates:
        return {"level": "msms_matched", "name": name, "source": "sme"}
    if not name and not inchikey:
        return {"level": "unannotated", "name": None, "source": "none"}
    return {"level": "ms1_only", "name": name, "source": "name_only" if name else "inchikey_only"}


def feature_inchikey(ds, fid) -> str:
    """特徴の同定の InChIKey（`_inchikey` と同じ順。無ければ空）。"""
    meta = (getattr(ds, "feature_metadata", None) or {}).get(fid) or {}
    annotation = (getattr(ds, "feature_annotations", None) or {}).get(fid) or {}
    candidates = (getattr(ds, "feature_candidates", None) or {}).get(fid) or []
    top = min(candidates, key=lambda c: (c.get("rank") is None, c.get("rank") or 0)) if candidates else {}
    return _inchikey(meta, annotation, top)


def _inchikey(meta: dict, annotation: dict, top: dict) -> str:
    """同定の InChIKey（最良証拠 → 曖昧でない SML → SME の 1 位。差の書き出しが行を選ぶ順と同じ）。無ければ空。"""
    for source in (meta, {} if annotation.get("ambiguous") else annotation, top):
        key = str(source.get("inchikey") or "").strip()
        if key:
            return key
    return ""


def id_evidence(ds, fid, *, curated: dict | None = None) -> str:
    """特徴 1 つの水準（`LEVELS` のどれか）。"""
    return feature_evidence(ds, fid, curated=curated)["level"]


def _fmt(value, spec: str) -> str | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return format(number, spec) if number == number else None


def display_name(ds, fid, *, curated: dict | None = None) -> str:
    """表に出す名前。`msms_matched` と `curated` は名前そのもの、それに届かない名前は
    `m/z@RT（候補 X、MS1 のみ）`（RT は分。m/z か RT が無ければ `候補 X（MS1 のみ）`）。名前が無ければ空。"""
    evidence = feature_evidence(ds, fid, curated=curated)
    name = evidence["name"] or ""
    if evidence["level"] in ("msms_matched", "curated") or not name:
        return name
    meta = (getattr(ds, "feature_metadata", None) or {}).get(fid) or {}
    mz, rt = _fmt(meta.get("mz"), ".4f"), _fmt(meta.get("rt"), ".2f")
    if mz is None or rt is None:
        return f"候補 {name}（{LEVEL_TEXT[evidence['level']]}）"
    return f"{mz}@{rt}（候補 {name}、{LEVEL_TEXT[evidence['level']]}）"


def level_counts(ds, feature_ids=None) -> dict[str, int]:
    """水準ごとの特徴の数（`LEVELS` の順。0 も並べる）。"""
    counts = dict.fromkeys(LEVELS, 0)
    for fid in (ds.feature_ids if feature_ids is None else feature_ids):
        counts[id_evidence(ds, fid)] += 1
    return counts
