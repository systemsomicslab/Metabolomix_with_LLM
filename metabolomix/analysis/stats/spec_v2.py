"""analysis-spec.v2 の正規化と実行（統計エンジン spec §8・§12）。

宣言的な入口: 前処理を 1 回だけ回し、spec の順に compare / composition / pca / plsda を実行して
**全部**を載せて返す（選んだものだけにしない）。`primary` は報告の主役を指すだけ（どの解析でもよい。省けば compare /
composition が 1 つのときそれ）。
丸めはここでは行わない（配線層の仕事）。v1（analysis_spec）とは独立で、v1 の schema は拒否する。
"""
from __future__ import annotations

import copy
import math
import re

from metabolomix.analysis.stats.compare import (BH_POPULATIONS, EFFECT_SIZES, P_ADJUST_METHODS, TESTS,
                                                compare)
from metabolomix.analysis.stats.composition import composition
from metabolomix.analysis.stats.data import StudyData, from_dataset
from metabolomix.analysis.stats.pca import pca
from metabolomix.analysis.stats.plsda import IMPUTES as _PLSDA_IMPUTE
from metabolomix.analysis.stats.plsda import SCALINGS as _PLSDA_SCALING
from metabolomix.analysis.stats.plsda import plsda
from metabolomix.analysis.stats.preprocess import (PreparedMatrix, normalize_preprocess_config,
                                                   preprocess)
from metabolomix.core.atomic_io import DomainError, canonical_hash

ANALYSIS_SCHEMA_V2 = "analysis-spec.v2"
RESULT_SCHEMA_V2 = "analysis-result.v2"
_INVALID = "ANALYSIS_SPEC_INVALID"
_ID_RE = re.compile(r"^[A-Za-z0-9_.\-]+$")
_KINDS = ("compare", "composition", "pca", "plsda")
#: primary を省いたときに主役に数える解析（検定の行を持つもの）。名指しならどの解析でもよい（primary は印にすぎない。
#: r2 の MTBLS6039 で plsda を主役に書けなかった）。
_STAT_KINDS = ("compare", "composition")
_PCA_SCALING = ("autoscale", "pareto")
_PCA_IMPUTE = ("half_min", "knn", "none")
_VERDICT_DEFAULT = {"q": 0.05, "equivalence_fc": 1.2}
#: 補正の方法の既定。既定のときは正規化した spec に書かない（書けば rule_hash が変わり、補正の方法を
#: 選べる前の spec と同じ規則なのに hash が食い違う）。読む側は無ければ BH（`stats_results.p_adjust_method`）。
_P_ADJUST_DEFAULT = "bh"
#: PLS-DA の並べ替え検定の回数の上限（超えた値はここまで下げて notes に書く。計算を止めない）。
_MAX_PERMUTATIONS = 10000


def _fail(message: str, **details) -> DomainError:
    return DomainError(_INVALID, message, details)


def _keys(value, allowed: set, required: set, path: str) -> dict:
    if not isinstance(value, dict):
        raise _fail(f"{path} は辞書で指定する", field=path)
    unknown = sorted(set(value) - allowed)
    if unknown:
        raise _fail(f"{path} の未知のキー: {unknown}", field=path, unknown=unknown)
    lacking = sorted(required - set(value))
    if lacking:
        raise _fail(f"{path} に必須のキーが無い: {lacking}", field=path, missing=lacking)
    return value


def _ident(value, path: str) -> str:
    if not isinstance(value, str) or not _ID_RE.match(value):
        raise _fail(f"{path} は英数字と _ . - の文字列", field=path, value=repr(value))
    return value


#: 記録の表の名前として予約したもの（結果の全量の JSON の表）。
RESERVED_ANALYSIS_IDS = ("result",)


def check_table_names(aids, fail) -> None:
    """解析 ID は記録の表の名前になる（`<解析 ID>`・`<解析 ID>.ftests`・`<解析 ID>.clr` など）。`result`（結果の全量の表）、
    大文字小文字だけが違う ID（Windows では同じファイル）、別の解析 ID に `.` でつながる ID（`x` と `x.ftests`）は表の
    名前がぶつかって片方を上書きするので断る（PM レビューの 19）。`fail(message, field)` が例外を作る。"""
    folded = [a.casefold() for a in aids]
    reserved = [a for a in aids if a.casefold() in RESERVED_ANALYSIS_IDS]
    if reserved:
        raise fail(f"analysis_id に {reserved} は使えない（記録の表 result と同じ名前）", "analyses")
    if len(set(folded)) != len(folded):
        raise fail(f"analysis_id が大文字小文字の違いだけで重なる（記録の表の名前がぶつかる）: {aids}", "analyses")
    clash = sorted({b for a in aids for b in aids if b != a and b.casefold().startswith(a.casefold() + ".")})
    if clash:
        raise fail(f"analysis_id {clash} は別の解析 ID に「.」でつながり、記録の表の名前がぶつかる", "analyses")


def _check_table_names(aids) -> None:
    check_table_names(aids, lambda message, field: _fail(message, field=field))


def _text(value, path: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise _fail(f"{path} は空でない文字列で指定する", field=path, value=repr(value))
    return value


def _number(value, path: str, ok) -> float:
    if (isinstance(value, bool) or not isinstance(value, (int, float))
            or not math.isfinite(value) or not ok(value)):
        raise _fail(f"{path} の値が範囲の外", field=path, value=repr(value))
    return float(value)


def _design(raw) -> dict:
    d = _keys({} if raw is None else raw, {"factors", "covariates", "block"}, set(), "design")
    factors = d.get("factors", ["group"])
    if (not isinstance(factors, list) or not factors
            or any(not isinstance(f, str) or not f for f in factors)
            or len(set(factors)) != len(factors)):
        raise _fail("design.factors は重複のない文字列の 1 つ以上のリスト", field="design.factors")
    covs = d.get("covariates", [])
    if not isinstance(covs, list):
        raise _fail("design.covariates はリスト", field="design.covariates")
    out_cov = []
    for i, c in enumerate(covs):
        path = f"design.covariates[{i}]"
        c = _keys(c, {"name", "type", "reference"}, {"name", "type"}, path)
        if c["type"] not in ("numeric", "categorical"):
            raise _fail(f"{path}.type は numeric / categorical", field=path + ".type")
        item = {"name": _text(c["name"], path + ".name"), "type": c["type"]}
        if "reference" in c:
            item["reference"] = _text(c["reference"], path + ".reference")
        out_cov.append(item)
    block = d.get("block")
    if block is not None:
        block = _text(block, "design.block")
    return {"factors": list(factors), "covariates": out_cov, "block": block}


def _comparison(raw, i: int, factors: list[str]) -> dict:
    path = f"comparisons[{i}]"
    if isinstance(raw, dict) and raw.get("kind") == "interaction":
        c = _keys(raw, {"id", "kind", "factors", "levels"}, {"id", "kind", "factors", "levels"}, path)
        fa, lv = c["factors"], c["levels"]
        if not (isinstance(fa, list) and len(fa) == 2 and all(isinstance(f, str) for f in fa)):
            raise _fail(f"{path}.factors は 2 因子のリスト", field=path + ".factors")
        if any(f not in factors for f in fa):
            raise _fail(f"{path}.factors が design.factors に無い", field=path + ".factors")
        if not isinstance(lv, dict) or set(lv) != set(fa) or any(
                not (isinstance(v, list) and len(v) == 2 and all(isinstance(x, str) for x in v))
                for v in lv.values()):
            raise _fail(f"{path}.levels は各因子の [基準, 比較]", field=path + ".levels")
        return {"id": _ident(c["id"], path + ".id"), "kind": "interaction", "factors": list(fa),
                "levels": {f: list(lv[f]) for f in fa}}
    c = _keys(raw, {"id", "factor", "reference", "test", "at"}, {"id", "factor", "reference", "test"},
              path)
    if c["factor"] not in factors:
        raise _fail(f"{path}.factor が design.factors に無い", field=path + ".factor",
                    value=repr(c["factor"]))
    out = {"id": _ident(c["id"], path + ".id"), "factor": c["factor"],
           "reference": _text(c["reference"], path + ".reference"),
           "test": _text(c["test"], path + ".test")}
    if "at" in c:
        at = c["at"]
        if not isinstance(at, dict) or any(not isinstance(k, str) or not isinstance(v, str)
                                           for k, v in at.items()):
            raise _fail(f"{path}.at は 因子 → 水準 の辞書", field=path + ".at")
        out["at"] = dict(sorted(at.items()))
    return out


def _analysis(raw, i: int, notes: list[str]) -> dict:
    path = f"analyses[{i}]"
    if not isinstance(raw, dict):
        raise _fail(f"{path} は辞書で指定する", field=path)
    kind = raw.get("kind")
    if kind not in _KINDS:
        raise _fail(f"{path}.kind は {list(_KINDS)} のどれか", field=path + ".kind", value=repr(kind))
    aid = _ident(raw.get("analysis_id"), path + ".analysis_id")
    if kind == "pca":
        a = _keys(raw, {"analysis_id", "kind", "scaling", "n_components", "impute"},
                  {"analysis_id", "kind"}, path)
        scaling, impute = a.get("scaling", "autoscale"), a.get("impute", "half_min")
        if scaling not in _PCA_SCALING:
            raise _fail(f"{path}.scaling は {list(_PCA_SCALING)}", field=path + ".scaling")
        if impute not in _PCA_IMPUTE:
            raise _fail(f"{path}.impute は {list(_PCA_IMPUTE)}", field=path + ".impute")
        n = a.get("n_components", 5)
        if isinstance(n, bool) or not isinstance(n, int) or n < 1:
            raise _fail(f"{path}.n_components は 1 以上の整数", field=path + ".n_components")
        return {"analysis_id": aid, "kind": kind, "scaling": scaling, "n_components": n,
                "impute": impute}
    if kind == "plsda":
        return _plsda_analysis(raw, aid, path, notes)
    a = _keys(raw, {"analysis_id", "kind", "test", "effect_size", "bh_population",
                    "reported_feature_ids", "verdict", "min_detected_fraction",
                    "allow_confounded", "p_adjust"}, {"analysis_id", "kind"}, path)
    test, eff = a.get("test", "moderated_t"), a.get("effect_size", "log2_mean_difference")
    bh = a.get("bh_population", "matrix")
    method = a.get("p_adjust", _P_ADJUST_DEFAULT)
    for name, val, allowed in (("test", test, TESTS), ("effect_size", eff, EFFECT_SIZES),
                               ("bh_population", bh, BH_POPULATIONS),
                               ("p_adjust", method, P_ADJUST_METHODS)):
        if val not in allowed:
            raise _fail(f"{path}.{name} は {list(allowed)} のどれか", field=f"{path}.{name}",
                        value=repr(val))
    ids = a.get("reported_feature_ids")
    if bh == "reported":
        if (not isinstance(ids, list) or not ids
                or any(not isinstance(x, str) for x in ids)):
            raise _fail(f"{path}: bh_population=reported には reported_feature_ids（文字列の"
                        "空でないリスト）が要る", field=path + ".reported_feature_ids")
    elif ids is not None:
        # 効かない引数: 誤りにせず、使わずに notes に書く（正規化した spec にも書かない＝rule_hash は省いた spec と同じ）
        notes.append(f"{path}.reported_feature_ids は bh_population={bh} では効かず、使っていない"
                     "（bh_population=reported のときだけ補正の母集団に使う）")
        ids = None
    verdict = _keys(a.get("verdict", {}), {"q", "equivalence_fc"}, set(), path + ".verdict")
    q = _number(verdict.get("q", _VERDICT_DEFAULT["q"]), path + ".verdict.q",
                lambda v: 0 < v <= 1)
    fc = _number(verdict.get("equivalence_fc", _VERDICT_DEFAULT["equivalence_fc"]),
                 path + ".verdict.equivalence_fc", lambda v: v > 1)
    mdf = _number(a.get("min_detected_fraction", 0.5), path + ".min_detected_fraction",
                  lambda v: 0 <= v <= 1)
    conf = a.get("allow_confounded", True)
    if not isinstance(conf, bool):
        raise _fail(f"{path}.allow_confounded は真偽値", field=path + ".allow_confounded")
    # allow_confounded は既定（true）でも書く: 既定を false から true へ変えたのは規則の変更（完全交絡を
    # 止めずに比べる）なので hash も変わるべきで、明示した true / false の spec の hash は前と同じに保つ。
    out = {"analysis_id": aid, "kind": kind, "test": test, "effect_size": eff,
           "bh_population": bh, "verdict": {"q": q, "equivalence_fc": fc},
           "min_detected_fraction": mdf, "allow_confounded": conf}
    if method != _P_ADJUST_DEFAULT:
        out["p_adjust"] = method
    if ids is not None:
        out["reported_feature_ids"] = list(ids)
    return out


def _int_at_least(value, low: int, path: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < low:
        raise _fail(f"{path} は {low} 以上の整数", field=path, value=repr(value))
    return value


def _plsda_analysis(raw: dict, aid: str, path: str, notes: list[str]) -> dict:
    """PLS-DA の解析（クラスは design.factors の水準の組。`classes` で cell を絞れる）。

    `n_permutations` が `_MAX_PERMUTATIONS` を超えたら上限まで下げて notes に書く（正規化した spec と
    rule_hash は実際に回した回数）。PLS-DA は spec v2 で新しく足した解析なので、既定の値も書く（PCA と同じ）。
    """
    a = _keys(raw, {"analysis_id", "kind", "classes", "n_components", "scaling", "impute",
                    "cv_folds", "n_permutations", "seed"}, {"analysis_id", "kind"}, path)
    scaling, impute = a.get("scaling", "autoscale"), a.get("impute", "half_min")
    if scaling not in _PLSDA_SCALING:
        raise _fail(f"{path}.scaling は {list(_PLSDA_SCALING)}", field=path + ".scaling")
    if impute not in _PLSDA_IMPUTE:
        raise _fail(f"{path}.impute は {list(_PLSDA_IMPUTE)}", field=path + ".impute")
    out = {"analysis_id": aid, "kind": "plsda", "scaling": scaling, "impute": impute,
           "n_components": _int_at_least(a.get("n_components", 2), 1, path + ".n_components"),
           "cv_folds": _int_at_least(a.get("cv_folds", 7), 2, path + ".cv_folds"),
           "n_permutations": _int_at_least(a.get("n_permutations", 200), 1,
                                           path + ".n_permutations"),
           "seed": _int_at_least(a.get("seed", 0), 0, path + ".seed")}
    if out["n_permutations"] > _MAX_PERMUTATIONS:
        notes.append(f"{path}.n_permutations={out['n_permutations']} は上限の {_MAX_PERMUTATIONS} に下げて"
                     f"回した（並べ替えの p の最小は 1/{_MAX_PERMUTATIONS + 1}）")
        out["n_permutations"] = _MAX_PERMUTATIONS
    classes = a.get("classes")
    if classes is not None:
        if (not isinstance(classes, list) or len(classes) < 2
                or any(not isinstance(c, str) or not c for c in classes)
                or len(set(classes)) != len(classes)):
            raise _fail(f"{path}.classes は重複のない 2 つ以上の cell 名（因子の水準を : で結ぶ）",
                        field=path + ".classes")
        out["classes"] = list(classes)
    return out


def _input(raw) -> dict:
    """input の既定（source=dataset・除外なし・割れをまとめない）を埋める。試料・特徴は順序を保って重複を落とす。

    `merge_split`（既定 false）が真なら、割れた 2 スポットを前処理の前に 1 列にまとめる（`_merge_split`）。既定の false は
    正規化した spec に書かない（書けば、この口の前の spec と同じ規則なのに rule_hash が食い違う）。"""
    inp = _keys({"source": "dataset"} if raw is None else raw,
                {"source", "exclude_samples", "exclude_features", "group_overrides", "merge_split"}, set(),
                "input")
    if inp.get("source", "dataset") != "dataset":
        raise _fail("input.source は dataset だけ", field="input.source")
    out = {"source": "dataset"}
    for key in ("exclude_samples", "exclude_features"):
        items = inp.get(key, [])
        if (not isinstance(items, list)
                or any(not isinstance(x, str) or not x.strip() for x in items)):
            raise _fail(f"input.{key} は空でない文字列のリスト", field=f"input.{key}")
        out[key] = list(dict.fromkeys(items))
    over = inp.get("group_overrides", {})
    if (not isinstance(over, dict)
            or any(not isinstance(k, str) or not k.strip() or not isinstance(v, str)
                   or not v.strip() for k, v in over.items())):
        raise _fail("input.group_overrides は 試料 → 群 の辞書（どちらも空でない文字列）",
                    field="input.group_overrides")
    out["group_overrides"] = dict(sorted((k.strip(), v.strip()) for k, v in over.items()))
    merge = inp.get("merge_split", False)
    if not isinstance(merge, bool):
        raise _fail("input.merge_split は true / false", field="input.merge_split")
    if merge:
        out["merge_split"] = True
    return out


def normalize_spec_v2(spec, *, notes: list[str] | None = None) -> dict:
    """spec を検証して既定を埋めた正準の dict にする。未知のキーは ANALYSIS_SPEC_INVALID。

    書いても効かない設定（bh_population=reported 以外の `reported_feature_ids`・前処理の効かないキー）は
    誤りにせず捨て、上限を超えた `n_permutations` は上限に下げて、`notes`（渡せば）に理由を足す。捨てた設定は
    正規化した spec にも rule_hash にも入らない。後から足したキー（`p_adjust`）は既定の値なら書かない。
    """
    notes = [] if notes is None else notes
    spec = _keys(spec, {"schema", "input", "preprocess", "design", "comparisons", "analyses",
                        "primary"}, {"schema", "comparisons", "analyses"}, "spec")
    if spec["schema"] != ANALYSIS_SCHEMA_V2:
        raise _fail(f"schema は {ANALYSIS_SCHEMA_V2}（v1 は analysis_spec.run_spec の担当）",
                    field="schema", value=repr(spec["schema"]))
    inp = _input(spec.get("input"))
    pre_notes: list[dict] = []
    try:
        pre = normalize_preprocess_config(spec.get("preprocess"), notes=pre_notes)
    except DomainError as e:
        raise _fail(f"preprocess が不正: {e.message}",
                    **{**e.details, "field": "preprocess." + str(e.details.get("field", ""))}) from e
    notes.extend(f"preprocess: {n['message']}" for n in pre_notes)
    design = _design(spec.get("design"))
    comps = spec["comparisons"]
    if not isinstance(comps, list) or not comps:
        raise _fail("comparisons は 1 つ以上のリスト", field="comparisons")
    comparisons = [_comparison(c, i, design["factors"]) for i, c in enumerate(comps)]
    cids = [c["id"] for c in comparisons]
    if len(set(cids)) != len(cids):
        raise _fail(f"comparisons の id が重複している: {cids}", field="comparisons")
    alist = spec["analyses"]
    if not isinstance(alist, list) or not alist:
        raise _fail("analyses は 1 つ以上のリスト", field="analyses")
    analyses = [_analysis(a, i, notes) for i, a in enumerate(alist)]
    aids = [a["analysis_id"] for a in analyses]
    if len(set(aids)) != len(aids):
        raise _fail(f"analysis_id が重複している: {aids}", field="analyses")
    _check_table_names(aids)
    stat_ids = [a["analysis_id"] for a in analyses if a["kind"] in _STAT_KINDS]
    primary = spec.get("primary")
    if primary is None:
        if len(stat_ids) >= 2:
            raise _fail("compare / composition の解析が 2 つ以上あるので primary が要る",
                        field="primary", candidates=stat_ids)
        primary = stat_ids[0] if stat_ids else None
    elif primary not in aids:
        raise _fail("primary は analyses の analysis_id", field="primary",
                    value=repr(primary), candidates=aids)
    return {"schema": ANALYSIS_SCHEMA_V2, "input": inp, "preprocess": pre,
            "design": design, "comparisons": comparisons, "analyses": analyses,
            "primary": primary}


def rule_hash_v2(normalized: dict) -> str:
    """正規化済み spec の hash（実行のたびに変わる値を含まない）。"""
    return canonical_hash(normalized)


def _sample_table_hash(study) -> str:
    rows = [{"id": s.sample_id, "role": s.role, "group": s.group, "batch": s.batch,
             "injection_order": s.injection_order, "subject_id": s.subject_id,
             "include": s.include, "attributes": dict(sorted(s.attributes.items()))}
            for s in study.samples]
    if not study.polarity_runs:
        return canonical_hash(rows)
    # 陽陰を統合したデータセットは、陰イオンの測定（バッチ・注入順）も入力（前処理が極性ごとに読む）
    return canonical_hash({"samples": rows, "polarity_runs": study.polarity_runs})


def _study_of(normalized: dict, source) -> StudyData:
    """`source` が StudyData ならそのまま使う（spec の input の除外・上書き・割れのまとめは**再適用しない**。
    作った側がすでに反映している前提）。DatasetState 相当なら input の除外・上書きを当てて作り、
    `input.merge_split` が真なら割れをまとめる（`_merge_split`）。"""
    return _study_and_merge(normalized, source)[0]


def _study_and_merge(normalized: dict, source) -> tuple[StudyData, dict | None]:
    """`(StudyData, 割れのまとめの記述)`。記述は `input.merge_split` が真のときだけ（偽なら None）。"""
    inp = normalized["input"]
    if isinstance(source, StudyData):
        if not inp.get("merge_split"):
            return source, None
        # 作った側がまとめる（`feature_search.retest_merged` と同じ）。ここでは足さない
        groups = [list(g) for g in source.feature_merges]
        return source, {"enabled": False, "source": "study_data", "groups": groups,
                        "groups_hash": canonical_hash(groups), "skipped": []}
    study = from_dataset(source, exclude_samples=inp["exclude_samples"],
                         exclude_features=inp["exclude_features"],
                         group_overrides=inp["group_overrides"])
    if not inp.get("merge_split"):
        return study, None
    return _merge_split(source, study)


def _merge_split(ds, study: StudyData) -> tuple[StudyData, dict]:
    """割れた 2 スポットを、前処理の前に試料ごとの大きい方の値の 1 列にまとめる（v1 の `features.merge_split` と同じ組）。

    まとめるのは `alignment_qc.find_split_pairs` の `merge_groups` の mergeable な組のうち、行列（除いた特徴の後）に
    2 つ以上そろうものだけ（`alignment_qc.usable_merge_groups`。相補の検出・互いに最も近い・注釈の両立を確かめた組）。
    組はデータセットの全試料から見つける（比べる群によらない）。前処理の前にまとめるのは、割れの少数側が検出の足切りで
    落ちてまとめを打ち消すのと、正規化が 1 つの物質を 1 列として見るため。まとめた列の検出状態は「どちらかで検出」、
    残す ID は受け持ちの多い側（`merge_groups` の `keep`）。"""
    from metabolomix.analysis import alignment_qc
    from metabolomix.analysis.stats.data import merge_feature_columns

    qc = alignment_qc.find_split_pairs(ds)
    usable, skipped = alignment_qc.usable_merge_groups(qc, study.feature_ids)
    merged = merge_feature_columns(study, usable)
    groups = [list(g) for g in merged.feature_merges[len(study.feature_merges):]]
    return merged, {"enabled": True, "source": "find_split_pairs", "groups": groups,
                    "groups_hash": canonical_hash(groups), "skipped": [list(g) for g in skipped]}


def prepare_spec_v2(normalized: dict, source) -> PreparedMatrix:
    """StudyData を作り（`source` が DatasetState 相当のとき）、spec の前処理設定で前処理する。

    `source` が StudyData のときはそれをそのまま使い、spec の `input`（除外・群の上書き・割れのまとめ）は
    再適用しない。結果は `run_spec_v2(..., prepared=)` へ渡して前処理のやり直しを省ける。
    """
    return preprocess(_study_of(normalized, source), normalized["preprocess"])


def run_spec_v2(normalized: dict, source, *, assay_kind: str = "unknown",
                prepared: PreparedMatrix | None = None) -> dict:
    """正規化済み spec を実行する。前処理は 1 回で、全解析が同じ行列を読む。

    `source` は DatasetState 相当か StudyData（`prepare_spec_v2` と同じ扱い）。`prepared` を渡すと
    前処理をやり直さずそれを使う（同じ spec・同じ source から `prepare_spec_v2` が返したものを
    呼び出し側が保証する）。前処理は利用者に尋ねない（drift=auto が補正を当てなかったときは
    `preprocess.warnings` の `drift_not_applied_by_default`）。どれかの解析が DomainError を出したら
    全体を失敗させる（一部だけ載せた analysis-result.v2 は「全解析を報告する」契約を壊すので返さない）。
    """
    spec = copy.deepcopy(normalized)
    rule_hash = rule_hash_v2(spec)
    study, merge = _study_and_merge(spec, source)
    if prepared is None:
        prepared = preprocess(study, spec["preprocess"])
    design = spec["design"]
    common = dict(factors=design["factors"], comparisons=spec["comparisons"])
    results = []
    for a in spec["analyses"]:
        kind = a["kind"]
        if kind == "pca":
            res = pca(prepared, scaling=a["scaling"], n_components=a["n_components"],
                      impute=a["impute"])
        elif kind == "plsda":
            res = plsda(prepared, factors=design["factors"], classes=a.get("classes"),
                        n_components=a["n_components"], scaling=a["scaling"], impute=a["impute"],
                        cv_folds=a["cv_folds"], n_permutations=a["n_permutations"], seed=a["seed"],
                        block=design["block"])
        else:
            kw = dict(common, covariates=design["covariates"], block=design["block"],
                      test=a["test"], effect_size=a["effect_size"],
                      bh_population=a["bh_population"],
                      reported_feature_ids=a.get("reported_feature_ids"),
                      q_threshold=a["verdict"]["q"], equivalence_fc=a["verdict"]["equivalence_fc"],
                      min_detected_fraction=a["min_detected_fraction"],
                      allow_confounded=a["allow_confounded"],
                      p_adjust=a.get("p_adjust", _P_ADJUST_DEFAULT))
            res = (compare(prepared, **kw) if kind == "compare"
                   else composition(prepared, assay_kind=assay_kind, **kw))
        results.append({"analysis_id": a["analysis_id"], "kind": kind, "result": res})
    out = {"schema": RESULT_SCHEMA_V2, "spec": spec, "rule_hash": rule_hash,
           "input_fingerprint": {"dataset_hash": prepared.dataset_hash,
                                 "sample_table_hash": _sample_table_hash(study)},
           "matrix_id": prepared.matrix_id,
           "preprocess": {"steps": prepared.steps, "warnings": prepared.warnings,
                          "subject_source": prepared.subject_source},
           "primary": spec["primary"], "analyses": results}
    if merge is not None:
        out["merge_split"] = merge
    return out
