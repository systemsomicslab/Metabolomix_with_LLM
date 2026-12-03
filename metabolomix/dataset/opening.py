"""データセットを開く 1 つの入口（解析フォルダ・mzTab-M・Console の job・pipeline の run）。

`load_dataset`（対話も再解析も）はここを呼ぶ。入口は 4 つのうちちょうど 1 つで、読むアダプタは `source` で決まる:

| 入口 | `auto`（既定） | `folder` | `mztab` |
|---|---|---|---|
| `directory`（解析フォルダ、またはその中の `.arf` / `.arf2`） | 解析フォルダ | 解析フォルダ | 拒否 |
| `mztab_path` | mzTab-M | 拒否 | mzTab-M |
| `job_path` / `pipeline_path` | 解析フォルダ | 解析フォルダ | mzTab-M（今までの経路そのまま） |

job / pipeline を解析フォルダで読むときも、ジョブの門（`mztab.loading.job_gate`）は
mzTab-M で読むときと同じものを通る——未完了のジョブを既定で拒否し、出所の裏取りと
探索専用の印を同じ規則で書く。読む `.arf` は、正準 mzTab-M の隣（pipeline は run の
`input/` も）の候補のうち、mzTab-M のアダプタが検出状態を取り込むときと同じ検証
（`mztab.evidence.matching_arfs`。特徴数・m/z・試料名）を通ったちょうど 1 本。通るものが
無ければ `ALIGNMENT_NOT_FOUND`、2 本以上なら `ALIGNMENT_AMBIGUOUS` で止め、mzTab-M へ黙って
切り替えない（どちらで読んだかで数字の出どころが変わるため）。

読み込んだ基はハンドルの登録簿（`core.handles.registry`）に覚え、同じ入力を開き直したときは
読み直さない。「同じ」は、読み込みが読んだファイルと探したファイル（後から現れうる `.arf`
の候補など）の size と更新時刻がすべて同じこと（`_signature`）。返す `dataset` は毎回その
複製で、呼び出し側どうしで状態は共有しない。
"""
from __future__ import annotations

import copy
import dataclasses
import math
import threading
import time
import uuid
from dataclasses import dataclass, field
from pathlib import Path

from metabolomix.core.polarity_names import canonical_polarity
from metabolomix.core import handles
from metabolomix.core.atomic_io import DomainError
from metabolomix.dataset.alignment_files import (
    AlignmentSelection, arf2_batches_newest_first, select_alignment,
)
from metabolomix.mztab.dataset_state import DatasetState

__all__ = ["KINDS", "SOURCES", "OpenedDataset", "open_dataset", "pipeline_arf2",
           "pipeline_arf2_candidates"]

#: 入口の引数名（`kind`）。
KINDS = ("directory", "mztab_path", "job_path", "pipeline_path")
#: `source` に渡せる値。
SOURCES = ("auto", "folder", "mztab")
#: mzTab-M のアダプタが受ける `measure`（mzTab-M の定量種別はファイルとジョブの宣言で決まる）。
_MZTAB_MEASURE = "peak_height"
#: 解析フォルダが見つからないときの案内。
_MZTAB_HINT = ("mzTab-M のアダプタで読むなら source=\"mztab\" を指定してください"
               "（解析フォルダが決まらないときに mzTab-M へ黙って切り替えることはしない）。")
#: ジョブの正準 mzTab-M を読めず、解析フォルダの経路がバッチを選べないときの案内。
_BROKEN_MZTAB_HINT = ("解析フォルダの経路は、どのバッチの .arf を読むかを正しい mzTab-M との照合で"
                      "決める。ジョブの検査（出所の裏取り・探索専用の印）なしで解析フォルダを"
                      "開くなら directory=<run の msdial フォルダ> を渡してください。")


@dataclass
class OpenedDataset:
    """開いた結果。`dataset` は呼び出し側のもの（基の複製）。

    kind: `directory` / `mztab_path` / `job_path` / `pipeline_path`
    path: 入口に渡されたパスの絶対パス
    adapter: `msdial_folder`（`.arf` / `.arf2` を直接）/ `mztab`（mzTab-M）
    selection: 解析フォルダのアダプタが選んだ `.arf` 一式（mzTab-M のアダプタは None）
    notes: どう開いたかの注記（読み込み自体の注記は `dataset.load_notes`）
    reused_base: 読み込み済みの基を使い回したか
    mztab_path: `.arf` と照合した正準 mzTab-M（mzTab-M のアダプタと、job / pipeline を
        解析フォルダで読んだとき。基の指紋が今の `.arf` の候補を数えるのに使う）
    polarity: `pipeline_path` で開いた run の極性の単位（`polarity` を省いて 1 単位に決まったときも）。
        他の入口は None
    run_root: `directory` で開いた解析フォルダが pipeline の run の中にあり、その run の試料の対応表と
        ライブラリの記録を当てたときの run の根（基の指紋が run の記録と受領を数えるのに使う）
    method_params: run の単位が Console に渡した実効メソッドの主なキー（`receipt.unit_method_params`。
        run の外の解析フォルダ・旧 v1 の run・mzTab-M の直接指定では None）
    """

    dataset: DatasetState
    kind: str
    path: str
    adapter: str
    selection: AlignmentSelection | None
    notes: list[str] = field(default_factory=list)
    reused_base: bool = False
    mztab_path: str | None = None
    polarity: str | None = None
    run_root: str | None = None
    method_params: dict | None = None


def _unit_method_params(unit) -> dict | None:
    """run の単位の実効メソッドの主なキー（旧 v1 の run と、まだ書いていない単位は None）。"""
    if unit is None or unit.legacy:
        return None
    from metabolomix.pipeline import receipt as receipt_mod
    from metabolomix.pipeline import store

    record_unit = store.run_units(unit.record).get(unit.polarity) or {}
    return receipt_mod.unit_method_params(unit.unit_root, record_unit.get("inputs") or {},
                                          record_unit.get("upstream"))


def open_dataset(*, directory=None, mztab_path=None, job_path=None, pipeline_path=None,
                 polarity: str | None = None, source: str = "auto",
                 measure: str = "peak_height",
                 allow_incomplete: bool = False) -> OpenedDataset:
    """4 つの入口のちょうど 1 つを、`source` で決まるアダプタで開く（モジュールの説明の表）。

    measure: 解析フォルダのアダプタが値に使う `.arf` の欄（`peak_height` / `peak_area_above_zero`）。
        mzTab-M のアダプタは既定の `peak_height` だけを受ける（定量種別はファイルで決まる）。
    allow_incomplete: 完了していないジョブ・run の出力を探索専用として読む（どちらのアダプタでも）。
    polarity: `pipeline_path` のときだけ。run の極性の単位を選ぶ（単位が 1 つなら省ける。2 つ以上で
        省くと `PIPELINE_POLARITY_REQUIRED`）。ほかの入口で渡すと `PIPELINE_POLARITY_NOT_APPLICABLE`。

    エラーは `DomainError`（`DATASET_BAD_REQUEST` / `ALIGNMENT_NOT_FOUND` / `ALIGNMENT_INCOMPLETE` /
    `INCOMPLETE_ANALYSIS_JOB` / `MZTAB_NOT_FOUND` / `PIPELINE_POLARITY_REQUIRED` /
    `PIPELINE_POLARITY_NOT_FOUND` / `PIPELINE_UNIT_NOT_VALIDATED` など）。
    """
    polarity = canonical_polarity(polarity)   # pos / neg / + / - も同じ極性に読む
    from metabolomix.dataset.msdial_adapter import MEASURES

    if type(allow_incomplete) is not bool:
        # 真偽値以外を真偽として読むと、"false" という文字列が True になる。
        raise DomainError("DATASET_BAD_REQUEST",
                          f"allow_incomplete は bool です: {allow_incomplete!r}",
                          {"allow_incomplete": repr(allow_incomplete)})
    if source not in SOURCES:
        raise DomainError("DATASET_BAD_REQUEST",
                          f"source は {' / '.join(SOURCES)} のどれかです: {source!r}",
                          {"field": "source"})
    given = {kind: value for kind, value in zip(
        KINDS, (directory, mztab_path, job_path, pipeline_path)) if value}
    if len(given) != 1:
        raise DomainError(
            "DATASET_BAD_REQUEST",
            "directory / mztab_path / job_path / pipeline_path のどれか 1 つを指定してください"
            "（directory: MS-DIAL の解析フォルダ。mztab_path: .mzTab への直接パス。"
            "job_path: analysis-job.json。pipeline_path: pipeline-run.json かその親）。",
            {"given": sorted(given)})
    kind, raw = next(iter(given.items()))
    if polarity == "":
        polarity = None
    if polarity is not None and kind != "pipeline_path":
        raise DomainError(
            "PIPELINE_POLARITY_NOT_APPLICABLE",
            f"polarity は pipeline_path のときだけ使えます（{kind} で渡されました）。"
            "ジョブ・解析フォルダ・mzTab-M の極性は、そのファイルの宣言から決まります。",
            {"field": "polarity", "kind": kind})
    adapter = _adapter(kind, source)
    if measure not in MEASURES:
        raise DomainError("DATASET_BAD_REQUEST",
                          f"measure は {' / '.join(MEASURES)} のどちらかです: {measure!r}",
                          {"field": "measure"})
    if adapter == "mztab" and measure != _MZTAB_MEASURE:
        raise DomainError(
            "DATASET_BAD_REQUEST",
            f"measure={measure} は解析フォルダのアダプタだけが使います。mzTab-M の定量種別は"
            "ファイル（ジョブの宣言）で決まるので、別の値を読むなら解析フォルダで読んでください。",
            {"field": "measure", "adapter": adapter})

    input_path = Path(str(raw)).expanduser().resolve()
    _reject_wrong_entry(kind, input_path)
    key = f"{kind}:{adapter}:{measure}:{allow_incomplete}:{polarity or ''}:{input_path}"
    cached = handles.registry.cached_base(key)
    if cached is not None and _signature(cached[0]) == cached[1]:
        return _copy(cached[0], reused=True)
    # 同じ入力の同時の読み込みは 1 回にする: キーのロックを取ってから基のキャッシュを見直し、
    # 無ければ読む。待っていた側は先に読んだ側の基を使う。別の入力はロックが別なので並ぶ。
    with _inflight_lock(key):
        cached = handles.registry.cached_base(key)
        if cached is not None and _signature(cached[0]) == cached[1]:
            return _copy(cached[0], reused=True)
        # 読み込みの間に更新された依存があれば、基は古い中身かもしれないので覚えない
        # （結果は返す）。読む前の時刻と、読んだ後の依存の更新時刻だけを比べる——どの経路・
        # どのパスの綴りでも効く。読む直前に書かれたファイルは覚えられないだけで、安全側。
        started = time.time_ns()
        base = _open(kind, str(raw), str(input_path), adapter, measure, allow_incomplete,
                     polarity)
        signature = _signature(base)
        if _changed_during_load(started, signature):
            base.notes.append("読み込みの間に入力が変わった（読み込みの開始後に更新された"
                              "ファイルがある）ので、この基は覚えない。次の読み込みは読み直す。")
        else:
            handles.registry.put_base(key, base, signature)
    return _copy(base, reused=False)


#: MS-DIAL の解析フォルダの出力の拡張子（小文字）。入口の取り違えの案内に使う。
_FOLDER_OUTPUT_SUFFIXES = (".arf", ".arf2", ".dcl", ".mddata")
#: 入口 → そのフォルダにあるはずの記録のファイル名。
_ENTRY_RECORD = {"job_path": "analysis-job.json", "pipeline_path": "pipeline-run.json"}


def _has_folder_output(folder: Path) -> bool:
    try:
        return any(p.suffix.lower() in _FOLDER_OUTPUT_SUFFIXES for p in folder.iterdir())
    except OSError:
        return False


def _reject_wrong_entry(kind: str, input_path: Path) -> None:
    """入口の取り違えを、読み始める前に名指しで断る（どの入口で開き直すかを `details.use` に書く）。

    解析フォルダ（やその `.arf2`）を別の入口の引数で渡す呼び出しが多い（MALM の多段の測定 2026-11: ツールの
    エラーの半分が load_dataset）。断らないと、`mztab_path` は `.arf2` を文章として読もうとして UnicodeDecodeError で
    落ち、`job_path` / `pipeline_path` は「記録が見つからない」としか言わない。
    """
    if kind == "mztab_path":
        folder = input_path if input_path.is_dir() else input_path.parent
        if input_path.is_dir() or input_path.suffix.lower() in _FOLDER_OUTPUT_SUFFIXES:
            raise DomainError(
                "DATASET_BAD_REQUEST",
                "mztab_path は .mzTab ファイルです（渡されたのは"
                f"{'フォルダ' if input_path.is_dir() else ' ' + input_path.suffix}）。"
                "MS-DIAL の解析フォルダとその .arf / .arf2 は directory で開きます。",
                {"field": "mztab_path", "use": "directory", "directory": str(folder)})
        return
    record_name = _ENTRY_RECORD.get(kind)
    if record_name is None or not input_path.is_dir():
        return
    if (input_path / record_name).exists() or not _has_folder_output(input_path):
        return
    raise DomainError(
        "DATASET_BAD_REQUEST",
        f"{kind} のフォルダに {record_name} がありません。このフォルダには MS-DIAL の出力（.arf / .arf2）が"
        "あるので、解析フォルダとして directory で開きます（polarity は渡さない）。",
        {"field": kind, "use": "directory", "directory": str(input_path)})


def _changed_during_load(started_ns: int, signature: tuple) -> bool:
    """読み込みの開始後に更新された依存があるか（更新時刻が開始時刻以降）。"""
    return any(mtime is not None and mtime >= started_ns for _path, _size, mtime in signature)


#: 基のキャッシュのキーごとの「読み込み中」ロック。辞書は `_INFLIGHT_GUARD` で守る。
#: キーは入力のパスと読み方の組なので、増える数は開いた入力の数まで（ロックは軽い）。
_INFLIGHT: dict[str, threading.Lock] = {}
_INFLIGHT_GUARD = threading.Lock()


def _inflight_lock(key: str) -> threading.Lock:
    """基のキャッシュのキーごとのロック（同じキーには同じロックを返す）。"""
    with _INFLIGHT_GUARD:
        lock = _INFLIGHT.get(key)
        if lock is None:
            lock = _INFLIGHT[key] = threading.Lock()
        return lock


def _adapter(kind: str, source: str) -> str:
    if kind == "directory":
        if source == "mztab":
            raise DomainError("DATASET_BAD_REQUEST",
                              "directory は解析フォルダのアダプタでしか読めません"
                              "（source=\"mztab\" を使うなら mztab_path / job_path / pipeline_path）。",
                              {"field": "source", "kind": kind})
        return "msdial_folder"
    if kind == "mztab_path":
        if source == "folder":
            raise DomainError("DATASET_BAD_REQUEST",
                              "mztab_path は mzTab-M のアダプタでしか読めません"
                              "（解析フォルダで読むなら directory）。",
                              {"field": "source", "kind": kind})
        return "mztab"
    return "mztab" if source == "mztab" else "msdial_folder"


def _copy(base: OpenedDataset, *, reused: bool) -> OpenedDataset:
    """基の複製を返す。`dataset_id` は DatasetState の実体ごとの ID なので振り直す。"""
    ds = copy.deepcopy(base.dataset)
    ds.dataset_id = f"ds_{uuid.uuid4().hex}"
    return dataclasses.replace(base, dataset=ds, notes=list(base.notes), reused_base=reused)


def _signature(base: OpenedDataset) -> tuple:
    """基の指紋。読み込みが読んだファイルと探したファイルの (パス, size, mtime)。

    中身が変われば基を使い回さない。無いファイルは「無い」と数えるので、後から現れたら
    読み直す（mzTab-M の隣に後から置かれた `.arf` は検出状態を変え、解析フォルダに後から
    置かれた `.dcl` やライブラリはハンドルの照合を変える）。探したファイルの一覧（`.arf` の
    候補など）は呼ばれるたびに今のフォルダから数え直す。

    フォルダ（解析フォルダ・pipeline の run）は在るか無いかだけを数え、更新時刻は入れない。中で効く
    ファイルは上の一覧と付随ファイルが個別に数えており、フォルダの更新時刻は記録（`reports/`）が
    できただけでも変わる（読み込みの最初の概観がそこへ書く）ので、基を無駄に捨てる。
    """
    out = []
    for path in sorted(_dependencies(base)):
        try:
            stat = Path(path).stat()
            if Path(path).is_dir():
                out.append((path, 0, 0))
                continue
            out.append((path, stat.st_size, stat.st_mtime_ns))
        except OSError:
            out.append((path, None, None))
    return tuple(out)


def _dependencies(base: OpenedDataset) -> set[str]:
    """読み込みが読んだ・探したファイル（`_signature` の材料）。"""
    ds = base.dataset
    paths = {base.path, *(getattr(ds, "source_files", None) or {})}
    record_path = (getattr(ds, "library_record", None) or {}).get("path")
    if record_path:
        paths.add(str(record_path))
    if getattr(ds, "source_format", None) == "msdial_folder":
        paths.update(_folder_sidecars(ds))
    join = ((getattr(ds, "feature_qc", None) or {}).get("join") or {}).get("path")
    if join:
        paths.add(str(join))
    if base.mztab_path:
        from metabolomix.mztab import evidence

        # 正準 mzTab-M そのもの（解析フォルダの経路も `.arf` の照合と出所の裏取りに読む）。
        paths.add(str(base.mztab_path))
        paths.update(str(p) for p in evidence.arf_candidates(base.mztab_path,
                                                             ds.artifact_paths))
    if base.selection is not None:
        paths.update(_folder_listing(base.selection.arf.parent))
    if getattr(ds, "job_path", None):
        paths.update(_job_files(Path(ds.job_path)))
    if base.run_root:
        from metabolomix.pipeline.receipt import RECEIPT_RELATIVE_PATH

        paths.add(str(Path(base.run_root) / "pipeline-run.json"))
        paths.add(str(Path(base.run_root) / RECEIPT_RELATIVE_PATH))
    if base.kind == "pipeline_path":
        from metabolomix.pipeline.receipt import RECEIPT_RELATIVE_PATH
        from metabolomix.pipeline.recovery import normalize_pipeline_root

        root = normalize_pipeline_root(Path(base.path))
        paths.add(str(root / "pipeline-run.json"))
        paths.add(str(root / RECEIPT_RELATIVE_PATH))
        paths.update(str(p) for p in arf2_batches_newest_first(
            _unit_input_dir(root, base.polarity)))
    return paths


def _folder_sidecars(ds) -> list[str]:
    """`.arf2` ごとに、解析フォルダのアダプタが読む・探す同じバッチの付随ファイル。

    タグ（`_tags.xml`）・キュレーションのフラグ（`curation/flags.jsonl`）・`.dcl`・
    `.EIC.aef`。無くても数える（後から現れたら読み直す）。
    """
    from metabolomix.curation.flags import FLAGS_FILENAME, curation_dir
    from metabolomix.msdial.alignment_spot import alignment_stem, find_by_name
    from metabolomix.msdial.tags import alignment_tag_path

    out = []
    for path in getattr(ds, "source_files", None) or {}:
        if not path.lower().endswith(".arf2"):
            continue
        out += [str(alignment_tag_path(path)), str(curation_dir(path) / FLAGS_FILENAME)]
        stem = alignment_stem(path)
        if stem is not None:
            for suffix in (".dcl", ".EIC.aef"):
                # 大文字小文字違いの綴りで実在するものはその名前で数える（無ければ標準の綴り）。
                found = find_by_name(stem.parent, stem.name + suffix)
                out.append(str(found or stem.with_name(stem.name + suffix)))
    return out


def _folder_listing(folder: Path) -> list[str]:
    """`select_alignment` が探すもの: フォルダの `.arf` と `*_Loaded.*.dbs` と `.mddata` / `.mdproject`（今の一覧）。

    `.mddata` は後から現れうる（試料の役割・群・バッチの宣言元で、2 本目が現れて選択が変わることも
    ある）ので、無かった基を使い回さない。`.mdproject` は `.mddata` が無いときの宣言元（`msdial/classes.py`）。
    フォルダの更新時刻は指紋に入れないので、ここに載らない種類は後から現れても気づかない。"""
    try:
        return [str(p) for p in folder.iterdir()
                if p.is_file() and (p.name.lower().endswith((".arf", ".mddata", ".mdproject"))
                                    or p.match("*_Loaded.*.dbs"))]
    except OSError:
        return []


def _job_files(job_path: Path) -> list[str]:
    """ジョブ経由の読み込みが読むファイル: ジョブの記録・実効メソッド・それが宣言する MSP・
    終了証跡（呼ばれるたびに今の記録から数え直す。記録を読めなければ記録だけ）。"""
    from metabolomix.console.execution import receipt_path
    from metabolomix.handoff.schema import AnalysisJob
    from metabolomix.mztab import loading

    out = [str(job_path)]
    try:
        job = AnalysisJob.load(job_path)
    except (OSError, ValueError, KeyError, TypeError):
        return out
    method = (getattr(job, "method_file", "") or "").strip()
    if method:
        out.append(method)
    msp = loading.effective_method_msp(job)
    if msp is not None:
        out.append(str(msp))
    out.append(str(receipt_path(Path(job.run_dir))))
    return out


# ---------- 読み込み ----------

def _open(kind: str, raw: str, path: str, adapter: str, measure: str,
          allow_incomplete: bool, polarity: str | None = None) -> OpenedDataset:
    from metabolomix.dataset import library_memory

    selection = None
    notes: list[str] = []
    mztab_path = None
    unit = None
    if kind == "pipeline_path":
        from metabolomix.pipeline import session_handoff

        unit = session_handoff.resolve_unit(raw, polarity, allow_incomplete=allow_incomplete)
        polarity = unit.polarity
    if adapter == "mztab":
        ds = _load(kind, raw, allow_incomplete, polarity)
        # 直接指定なら入力そのもの（mzTab-M の読み取りは拡張子を問わない）。job / pipeline は
        # 読み込んだ mzTab-M（この経路の source_files は mzTab-M だけ）。
        mztab_path = path if kind == "mztab_path" else next(
            (p for p in ds.source_files if p.lower().endswith(".mztab")),
            next(iter(ds.source_files), None))
    elif kind == "directory":
        from metabolomix.dataset.msdial_adapter import load_msdial_folder

        selection = select_alignment(Path(raw).expanduser())
        ds = load_msdial_folder(selection, measure=measure)
        # mzTab-M と照合しないので、SME の理論 m/z は注釈の組成式と付加体から計算する。
        _fill_formula_theoretical_mz(ds)
        # pipeline の run の中の解析フォルダなら、run の試料の対応表（実験情報シートと受領）を当てる。
        unit = _enclosing_run_unit(Path(selection.arf).parent)
        if unit is not None:
            notes.extend(_apply_run_rows(ds, unit))
    elif kind == "job_path":
        ds, selection, gate = _folder_via_job(Path(raw).expanduser(), measure=measure,
                                              allow_incomplete=allow_incomplete)
        notes.append(_folder_note(gate, "ジョブ"))
        mztab_path = str(gate.mztab_path)
    else:
        ds, selection, gate, notes = _folder_via_run(unit, measure=measure,
                                                     allow_incomplete=allow_incomplete)
        mztab_path = str(gate.mztab_path)

    if kind == "directory":
        record = library_memory.remember_from_folder(selection)
        if unit is not None:
            # run の中の解析フォルダは、run が固定したライブラリ（sha256 つき）を先に使う。
            run_record = library_memory.remember_from_run(unit.pipeline_root, unit.polarity)
            if run_record.get("status") in ("known", "lbm_only"):
                record = run_record
    elif kind == "job_path":
        record = library_memory.remember_from_job(Path(raw).expanduser())
    elif kind == "pipeline_path":
        record = library_memory.remember_from_run(unit.pipeline_root, unit.polarity)
    else:
        record = library_memory.unknown_record()
    ds.library_record = record
    # 記録の置き場所の基準: 解析フォルダは選んだ `.arf` のフォルダ（job / pipeline もここ）、
    # mzTab-M は mzTab-M のフォルダ。
    if selection is not None:
        ds.analysis_dir = str(Path(selection.arf).parent)
    elif mztab_path:
        ds.analysis_dir = str(Path(mztab_path).parent)
    if unit is not None:
        # 探索専用の印は単位の状態を見る。`directory` が run の中の解析フォルダを開いたときも、その単位の
        # 試料の対応表とライブラリを当てるので、検証を通っていない単位なら同じ印を付ける（断らない。
        # 理由には run の名前も書く——どの run の単位かは入口からは分からないため）。
        _mark_unvalidated_unit(ds, unit, name_run=kind == "directory")
    if unit is not None and adapter == "mztab":
        notes.extend(unit.notes)
    if unit is not None and unit.legacy and kind == "pipeline_path":
        notes.append("旧 v1 の run なので、run が計算した差次的結果は戻していない（比較は dataset_compare でやり直す）。")
    return OpenedDataset(dataset=ds, kind=kind, path=path, adapter=adapter,
                         selection=selection, notes=notes, mztab_path=mztab_path,
                         polarity=polarity,
                         run_root=str(unit.pipeline_root) if unit is not None else None,
                         method_params=_unit_method_params(unit))


#: 解析フォルダから pipeline の run の根（`pipeline-run.json` のあるフォルダ）を探す深さ
#: （`<run>/<単位>/input/` と旧 v1 の `<run>/input/`）。
_RUN_SEARCH_DEPTH = 3


def _same_dir(a: Path, b: Path) -> bool:
    try:
        return a.resolve() == b.resolve()
    except OSError:
        return False


def _enclosing_run_unit(folder: Path):
    """解析フォルダを含む pipeline の run の極性の単位（`session_handoff.UnitRun`）。無ければ None。

    フォルダから上へ `_RUN_SEARCH_DEPTH` 段まで `pipeline-run.json` を探し、run の単位のうち解析フォルダが
    このフォルダのものを選ぶ（検証を通っていない単位も、試料の対応表を当てるためだけに読む）。
    run の記録が読めない・どの単位とも合わないときは None（解析フォルダだけで開く）。
    """
    from metabolomix.pipeline import session_handoff, store

    folder = Path(folder)
    for root in [folder, *folder.parents][:_RUN_SEARCH_DEPTH + 1]:
        if not (root / "pipeline-run.json").is_file():
            continue
        try:
            units = store.run_units(store.load_run(root))
        except (DomainError, OSError, ValueError):
            return None
        for polarity in units:
            try:
                unit = session_handoff.resolve_unit(root, polarity, allow_incomplete=True)
            except (DomainError, OSError, ValueError):
                continue
            if _same_dir(unit.analysis_dir, folder):
                return unit
        return None
    return None


def _apply_run_rows(ds, unit) -> list[str]:
    """run の試料の対応表を、解析フォルダで読んだデータセットへ当てる。注記を返す。

    試料は対応表の行の `source_file`（raw）の名前（拡張子を除く）か `sample_id` で結ぶ。全試料が結べた
    ときだけ当てる（読み込みの一部なので `metadata_revision` は進めない）。
    """
    from metabolomix.analysis import sample_manifest

    rows = unit.manifest_rows
    where = f"pipeline の run（{unit.pipeline_root.name}・{unit.polarity}）"
    if not rows:
        return [f"解析フォルダは {where} の中にあるが、run の受領に試料の対応表が無いので当てていない"
                "（群は dataset_set_sample_metadata で与える）。"]
    by_key: dict[str, dict] = {}
    for row in rows:
        source = row.get("source_file")
        for key in (Path(str(source)).stem if source else None, row.get("sample_id")):
            if key:
                by_key.setdefault(str(key).strip().casefold(), row)
    matched = [by_key.get(str(name or "").strip().casefold()) for name in ds.sample_names]
    missing = [name for name, row in zip(ds.sample_names, matched) if row is None]
    if missing:
        return [f"解析フォルダは {where} の中にあるが、試料 {missing[:5]} を run の試料の対応表と"
                "結べないので、対応表は当てていない（群は dataset_set_sample_metadata で与える）。"]
    previous = ds.sample_raw_paths
    ds.sample_raw_paths = [row.get("source_file") for row in matched]
    revision = ds.metadata_revision
    try:
        sample_manifest.apply_defaults_and_inputs(ds, sample_manifest.resolve_metadata(ds, rows))
    except DomainError as exc:
        ds.sample_raw_paths = previous
        return [f"解析フォルダは {where} の中にあるが、run の試料の対応表を当てられなかった"
                f"（{exc.code}）。群は dataset_set_sample_metadata で与える。"]
    ds.metadata_revision = revision
    return [f"解析フォルダは {where} の中にあるので、群と役割は run の試料の対応表（実験情報シートと"
            "受領）から当てた（.mddata の宣言より先）。"]


def _mark_unvalidated_unit(ds, unit, *, name_run: bool = False) -> None:
    """検証を通っていない pipeline の単位を探索専用にする。

    `pipeline_path`（`allow_incomplete=True`）で開いた単位と、`directory` が run の中の解析フォルダを
    開いたときに引いた単位（`_enclosing_run_unit`）の両方に当てる。ジョブが completed でも、単位の検証
    （`validate_outputs`）が済んでいなければ出力は確かめられていない。印はジョブの status だけでなく
    単位の状態も見る（理由は書き出しのメタ行に載る）。印は情報で、何も断らない。
    `name_run` なら理由に run のフォルダの名前も書く（`directory` の入口は run を名指ししないため）。
    """
    from metabolomix.pipeline import store

    if unit.legacy:
        return
    status = store.unit_status(unit.record, unit.polarity)
    if status == "validated":
        return
    ds.exploratory_only = True
    where = (f"pipeline の run {unit.pipeline_root.name} の単位 {unit.polarity}" if name_run
             else f"pipeline の単位 {unit.polarity}")
    reason = f"{where} が検証を通っていない（{status}）"
    ds.exploratory_reason = "; ".join(r for r in (getattr(ds, "exploratory_reason", None), reason) if r)


def _load(kind: str, path: str, allow_incomplete: bool, polarity: str | None = None):
    """mzTab-M のアダプタ（今までの読み込みそのまま）。"""
    if kind == "pipeline_path":
        from metabolomix.pipeline import session_handoff
        return session_handoff.load_run_dataset(path, polarity=polarity,
                                                allow_incomplete=allow_incomplete)
    from metabolomix.mztab.loading import load_dataset_state
    return load_dataset_state(
        mztab_path=Path(path) if kind == "mztab_path" else None,
        job_path=Path(path) if kind == "job_path" else None,
        allow_incomplete=allow_incomplete)


def _folder_via_job(job_path: Path, *, measure: str, allow_incomplete: bool,
                    analysis_dir: Path | None = None):
    """ジョブの門を通し、正準 mzTab-M と同じアラインメントの解析フォルダを読む。(ds, selection, gate)。

    読む `.arf` は `_matching_arf` が mzTab-M との照合で選ぶ。ジョブが記録した付随
    アーティファクトは mzTab-M のアダプタと同じく `ds.artifact_paths` に載せる。
    """
    from metabolomix.analysis import sample_manifest
    from metabolomix.dataset.msdial_adapter import load_msdial_folder
    from metabolomix.mztab import loading

    gate = loading.job_gate(job_path, allow_incomplete=allow_incomplete)
    artifact_paths = loading.job_artifact_paths(gate.job)
    target, raw_by_name, meta_by_name, scan, theo_by_fid = _matching_arf(gate, artifact_paths,
                                                                         analysis_dir)
    try:
        selection = select_alignment(target)
    except DomainError as exc:
        raise _with_hint(exc) from exc

    # 照合に読んだ `.arf` をそのまま使う（同じファイルを 2 度なめない）。
    ds = load_msdial_folder(selection, measure=measure, scan=scan)
    _fill_theoretical_mz(ds, theo_by_fid)
    # 試料ごとの raw のパスは正準 mzTab-M（`ms_run[N]-location`）から。`.mddata` が無い
    # Console の出力でも、run の試料対応表と結べる。
    raws = [raw_by_name.get((name or "").strip()) for name in ds.sample_names]
    ds.sample_raw_paths = raws if any(raws) else None
    # バッチと注入順も同じ mzTab-M の MTD から（`.mddata` が宣言した値は勝つ）。`.mddata` が無い
    # Console の出力では、ここで引き継がないと注入順が無いことになりドリフト補正が使えない。
    ds.assay_metadata = {
        assay_id: dict(meta_by_name[name.strip()])
        for assay_id, name in zip(ds.sample_assay_ids, ds.sample_names)
        if name.strip() in meta_by_name}
    # raw のパスもバッチも既定の行に入るので、読み込み時に作った行を作り直す（読み込みの
    # 一部なので metadata_revision は進めない）。
    revision = ds.metadata_revision
    sample_manifest.apply_defaults_and_inputs(ds, sample_manifest.resolve_metadata(ds, None))
    ds.metadata_revision = revision
    for role, paths in artifact_paths.items():
        known = ds.artifact_paths.setdefault(role, [])
        known.extend(p for p in paths if p not in known)
    ds.job_path = str(job_path)
    ds.exploratory_only = gate.exploratory_only
    ds.exploratory_reason = gate.exploratory_reason
    ds.source_verification = "verified" if gate.verified else "legacy_unverified"
    if gate.incomplete_warning:
        ds.load_notes.insert(0, gate.incomplete_warning)
    if gate.unverified_warning:
        ds.load_notes.append(gate.unverified_warning)
    return ds, selection, gate


def _fill_theoretical_mz(ds, theo_by_fid: dict[str, float]) -> None:
    """解析フォルダの SME（rank 1）に、正準 mzTab-M の同じスポット ID の理論 m/z を写す。

    `.arf2` は上流の Reference m/z（照合した参照のプリカーサー m/z。mzTab-M の SME の
    `theoretical_mass_to_charge`）を持たないので、アダプタの SME は None になる。それでは質量精度
    （`dataset_mass_accuracy`）と新しい知見の候補が 0 件になる。job / pipeline の入口は同じ
    アラインメントだと照合した mzTab-M を読んでいるので、その値を使う（SMF_ID == スポット ID）。
    mzTab-M に無い・0 以下の値は写さない（上流は参照が無いと "0" を書く）。
    """
    for fid, candidates in (ds.feature_candidates or {}).items():
        theo = theo_by_fid.get(str(fid))
        if theo is None:
            continue
        for candidate in candidates or []:
            if candidate.get("rank") == 1 and candidate.get("theoretical_mass_to_charge") is None:
                candidate["theoretical_mass_to_charge"] = theo


def _fill_formula_theoretical_mz(ds) -> dict[str, int]:
    """mzTab-M と照合しない解析フォルダ（`directory` の入口）の SME（rank 1）に、理論 m/z を計算して入れる。

    `.arf2` は上流の Reference m/z を持たず、この入口は正準 mzTab-M も読まないので、写す値が無い
    （空のままだと質量精度と新しい知見の候補が 0 件になる）。注釈の組成式（`.arf2` の Formula。
    `feature_metadata` の `formula`）と付加体（AdductType。SME の `adduct`）のモノアイソトピックの m/z
    （特徴検索と同じ `feature_search.theoretical_mz`）を入れる。値は注釈が表す m/z で、ライブラリの記録の
    プリカーサー m/z ではない。既に値のある候補（mzTab-M から写したもの）は触らない。組成式か付加体が無い・
    読めない（未知の元素を含む）候補は None のまま。出所は `ds.theoretical_mz_source`（`formula_adduct`）と
    読み込みの注記（件数）に残す——SME の候補のキーは mzTab-M の経路と同じ集合のまま（欄を足さない）。
    計算して入れた特徴 ID は `ds.theoretical_mz_computed` に足す（根拠バンドルはその値を写さない）。

    戻り値は {"computed": 入れた数, "not_computable": 入れられなかった数}。
    """
    from metabolomix.analysis.feature_search import theoretical_mz

    computed = not_computable = 0
    metadata = ds.feature_metadata or {}
    for fid, candidates in (ds.feature_candidates or {}).items():
        formula = (metadata.get(fid) or {}).get("formula")
        for candidate in candidates or []:
            if candidate.get("rank") != 1 or candidate.get("theoretical_mass_to_charge") is not None:
                continue
            value = theoretical_mz(formula, candidate.get("adduct"))
            if value is not None and math.isfinite(value) and value > 0:
                candidate["theoretical_mass_to_charge"] = value
                ds.theoretical_mz_computed.add(fid)
                computed += 1
            else:
                not_computable += 1
    ds.theoretical_mz_source = "formula_adduct"
    if computed or not_computable:
        ds.load_notes.append(
            f"SME の理論 m/z は、mzTab-M と照合しない解析フォルダなので注釈の組成式と付加体から計算した"
            f"（{computed} 件。組成式か付加体が無い・読めない {not_computable} 件は空のままで、質量精度と"
            "新しい知見の候補に入らない）。ライブラリの記録のプリカーサー m/z ではない。")
    return {"computed": computed, "not_computable": not_computable}


def _matching_arf(gate, artifact_paths: dict[str, list[str]],
                  analysis_dir: Path | None):
    """正準 mzTab-M と同じアラインメントの `.arf` をちょうど 1 本選ぶ。

    戻り値は (その `.arf`, 試料名（strip 済み） -> raw のパス, 試料名 -> {batch, run_order},
    その `.arf` を照合に読んだ `ArfScan`（解析フォルダのアダプタが読み直さずに使う。
    定量値は `MEASURES` の両方を持つ）, SMF_ID -> SME（rank 1）の理論 m/z（正の値だけ）)。
    raw のパスは照合に読んだ mzTab-M の `ms_run[N]-location`、バッチと注入順は同じ mzTab-M の
    MTD（`MS:4000088` / `MS:4000089`。どちらも読み直さずに使う）。

    候補は mzTab-M のアダプタの evidence と同じ順（`arf_candidates`。handoff の
    `peak_matrix_source` → 隣の `*PeakProperties.arf` → 隣のその他）。どれも検証
    （`matching_arfs`。特徴数・m/z・試料名）を通らず pipeline の run なら、その単位の解析フォルダ
    （`<単位>/input/`。`analysis_dir`）の `.arf2` と同じバッチの `.arf` も同じ検証にかける。
    名前の順で先頭を取らない——同じフォルダに別のバッチが居るのは普通で、名前の古い
    バッチを「同じアラインメント」と呼んでしまう。
    """
    from metabolomix.dataset.msdial_adapter import MEASURES
    from metabolomix.mztab import evidence, loading

    axes: list = []
    raw_by_name: dict[str, str] = {}
    meta_by_name: dict[str, dict] = {}
    theo_by_fid: dict[str, float] = {}

    def verify(paths: list[Path]):
        if not axes:
            try:
                state, parsed = loading.read_mztab_parsed(gate.mztab_path)
            except DomainError as exc:
                message = exc.message if exc.message.endswith("。") else f"{exc.message}。"
                reason = (f"読めなかった理由: {exc.code}。この mzTab-M 自体が読めないので、"
                          "source=\"mztab\" でも読めない。")
                raise DomainError(exc.code, f"{message}{reason}{_BROKEN_MZTAB_HINT}",
                                  exc.details) from exc
            axes.extend(evidence.join_axes(state))
            for fid, candidates in (state.feature_candidates or {}).items():
                for candidate in candidates or []:
                    theo = candidate.get("theoretical_mass_to_charge")
                    if (candidate.get("rank") == 1 and isinstance(theo, (int, float))
                            and not isinstance(theo, bool) and theo > 0):
                        theo_by_fid[str(fid)] = float(theo)
                        break
            raw_by_name.update(
                (name.strip(), raw) for name, raw in zip(
                    state.sample_names, loading.sample_raw_paths(gate.job, state, parsed))
                if raw)
            for name, assay_id in zip(state.sample_names, state.sample_assay_ids):
                meta = (state.assay_metadata or {}).get(assay_id) or {}
                if meta.get("batch") is not None or meta.get("run_order") is not None:
                    meta_by_name[name.strip()] = {"batch": meta.get("batch"),
                                                  "run_order": meta.get("run_order")}
        return evidence.matching_arfs(paths, feature_mz=axes[0], sample_names=axes[1],
                                      measures=tuple(MEASURES.values()))

    def fallbacks():
        # 解析フォルダのバッチを新しい順に（`first_matching_arfs` が合うまで 1 本ずつ試す）。
        if analysis_dir is None:
            return
        for arf2 in arf2_batches_newest_first(analysis_dir):
            try:
                yield select_alignment(arf2).arf
            except DomainError as exc:
                raise _with_hint(exc) from exc

    passed, rejected, scan, candidates = evidence.first_matching_arfs(
        gate.mztab_path, artifact_paths, verify, fallbacks())

    details = {"mztab": gate.mztab_path.name, "candidates": [p.name for p in candidates],
               "source_hint": "mztab"}
    if len(passed) == 1:
        return passed[0], raw_by_name, meta_by_name, scan, theo_by_fid
    if passed:
        # directory で開くとジョブの門を通らない。未完了のジョブでそれを勧めると、探索専用の
        # 印が外れたまま比較まで進めてしまうので、そのときは mzTab-M だけを案内する。
        way_out = _MZTAB_HINT if gate.exploratory_only else (
            "どれを読むかは directory に .arf を直接渡して決められるが、その読み方はジョブの検査"
            "（出所の裏取り・探索専用の印）を通らない。" + _MZTAB_HINT)
        raise DomainError(
            "ALIGNMENT_AMBIGUOUS",
            f"ジョブの mzTab-M（{gate.mztab_path.name}）と同じアラインメントだと検証できた .arf が"
            f"複数あります（{', '.join(p.name for p in passed)}）。{way_out}",
            {**details, "matching": [p.name for p in passed]})
    if not candidates:
        where = (f"ジョブの mzTab-M（{gate.mztab_path.name}）の隣"
                 + ("にも run の解析フォルダ（input/）にも" if analysis_dir is not None else "に"))
        raise DomainError(
            "ALIGNMENT_NOT_FOUND",
            f"{where} MS-DIAL のアラインメント（.arf）が見つかりません。{_MZTAB_HINT}", details)
    listed = ", ".join(f"{name}（{reason}）" for name, reason in rejected.items())
    raise DomainError(
        "ALIGNMENT_NOT_FOUND",
        f"ジョブの mzTab-M（{gate.mztab_path.name}）と同じアラインメントの .arf がありません"
        f"（特徴数・m/z・試料名で照合して、どの候補も合わなかった: {listed}）。{_MZTAB_HINT}",
        {**details, "rejected": rejected})


def _with_hint(exc: DomainError) -> DomainError:
    """`select_alignment` のエラーに `source="mztab"` の案内を足す。"""
    message = exc.message if exc.message.endswith("。") else f"{exc.message}。"
    return DomainError(exc.code, f"{message}{_MZTAB_HINT}",
                       {**(exc.details or {}), "source_hint": "mztab"})


def _folder_via_run(unit, *, measure: str, allow_incomplete: bool):
    """pipeline の run の極性の単位（`session_handoff.UnitRun`）を解析フォルダで読む。
    run から引き継ぐのは解決済みの試料対応表だけ。

    対応表の行は mzTab-M のアダプタと同じ `session_handoff.bind_manifest_rows` で試料へ結んで当てる
    （raw のパス、結べなければ raw の名前か sample_id。roles / sample_meta も組み直す）。全試料を結べ
    なければ読み込みは止めず、当てずに `ds.load_notes` に注記を残す。"""
    from metabolomix.pipeline import session_handoff

    ds, selection, gate = _folder_via_job(unit.job_path, measure=measure,
                                          allow_incomplete=allow_incomplete,
                                          analysis_dir=unit.analysis_dir)
    if unit.manifest_rows is not None:
        session_handoff.bind_manifest_rows(ds, unit.manifest_rows)
    notes = [*unit.notes, _folder_note(gate, "run"),
             "run の解析行列は読んでいない（解析フォルダのアダプタが run から引き継ぐのは"
             "解決済みの試料対応表だけ）。"]
    return ds, selection, gate, notes


def _folder_note(gate, where: str) -> str:
    return (f"{where}の mzTab-M（{gate.mztab_path.name}）と同じアラインメントの解析フォルダを"
            "読んだ。mzTab-M を読むなら source=\"mztab\"。")


def _unit_input_dir(root: Path, polarity: str | None) -> Path:
    """run の極性の単位の解析フォルダ（`<単位>/input/`。旧 v1 の run は run 直下の `input/`）。

    記録が読めない・単位が決まらない（極性を省いて 2 単位以上）ときは run 直下の `input/`。
    """
    from metabolomix.pipeline import store

    try:
        units = store.run_units(store.load_run(root))
    except (DomainError, OSError, ValueError):
        units = {}
    unit = units.get(polarity) if polarity else (
        next(iter(units.values())) if len(units) == 1 else None)
    return root / ((unit or {}).get("unit_root") or ".") / "input"


def pipeline_arf2_candidates(pipeline_path, polarity: str | None = None) -> list[Path]:
    """pipeline の run の極性の単位の `input/*.arf2` を、名前の新しい順に並べる。

    run では mzTab が `console/attempt-*/msdial/` の下、`.arf`・`.arf2`・`.dcl` が
    `<極性>/input/` にあるので、mzTab の隣を探す既定の経路では見つからない。バッチが複数あるときは
    名前の降順（決定的にするため。`AlignResult-<日時など>` は名前の順が新しさの順になる）。
    探すパターンは `pipeline.service` の検証と同じ共有の規則（`arf2_batches_newest_first`）。
    `pipeline_path` は `pipeline-run.json` でもその親でもよい。`polarity` を省いて単位が複数なら
    決められないので空。
    """
    from metabolomix.pipeline.recovery import normalize_pipeline_root

    root = normalize_pipeline_root(Path(pipeline_path))
    return arf2_batches_newest_first(_unit_input_dir(root, polarity))


def pipeline_arf2(pipeline_path, polarity: str | None = None) -> Path | None:
    """pipeline の run の極性の単位でスポットの照合に使う `.arf2`。無ければ None。

    受領が照合したバッチ（`units.<極性>.alignment.arf2`）があればそれ——`rerun_upstream` の
    後は前の実行のバッチも同じフォルダに残り、名前の順では照合したバッチを指せない。受領に
    無い（照合できなかった・受領が無い・旧 v1 の run）ときだけ、`input/*.arf2` のうち名前が
    最も新しいもの。
    """
    verified = _receipt_arf2(pipeline_path, polarity)
    if verified is not None:
        return verified
    return next(iter(pipeline_arf2_candidates(pipeline_path, polarity)), None)


def _receipt_arf2(pipeline_path, polarity: str | None) -> Path | None:
    """受領が照合した `.arf2`（単位の解析フォルダに実在するときだけ）。"""
    from metabolomix.pipeline import receipt as receipt_mod
    from metabolomix.pipeline import store
    from metabolomix.pipeline.recovery import normalize_pipeline_root

    try:
        root = normalize_pipeline_root(Path(pipeline_path))
        record = store.load_run(root)
        if store.is_legacy(record):
            return None
        units = (receipt_mod.read_receipt(root, record) or {}).get("units") or {}
    except (DomainError, OSError, ValueError):
        return None
    unit = units.get(polarity) if polarity else (
        next(iter(units.values())) if len(units) == 1 else None)
    if not isinstance(unit, dict):
        return None
    name = (unit.get("alignment") or {}).get("arf2")
    if not name or not unit.get("analysis_dir"):
        return None
    candidate = root / unit["analysis_dir"] / name
    return candidate if candidate.is_file() else None
