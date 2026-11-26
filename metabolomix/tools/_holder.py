"""ツールが状態を読む先（対話のセッションかハンドル）を決める共通ヘルパ。

`dataset_handle=None` なら `session_state.session`、そうでなければそのハンドル
（`core.handles`）。開いていないハンドルは `DATASET_HANDLE_NOT_FOUND` の封筒を返し、
対話のセッションへ黙って落とさない。
"""
from __future__ import annotations

import json

from metabolomix.core import handles
from metabolomix.core.atomic_io import DomainError
from metabolomix.core.mcp_errors import missing_state, mztab_error

__all__ = ["resolve_holder", "identity", "identity_caption"]


def resolve_holder(dataset_handle: str | None):
    """`.dataset` / `.library` を持つもの、または封筒（str）。

    追い出したハンドルはここで読み直す（読み直せなければ `DATASET_HANDLE_STALE` などの封筒。ツールの中で
    例外にしない）。"""
    try:
        holder = handles.holder_for(dataset_handle)
        if getattr(holder, "evicted", False):
            holder.dataset
        return holder
    except DomainError as exc:
        return mztab_error(exc.code, exc.message, exc.details or None)


def _handle_of(holder):
    """`holder` が指すハンドル（ハンドルそのもの・固定中・直近。無ければ None）。読み直さない。"""
    from metabolomix.core import session_state

    if getattr(holder, "handle_id", None):
        return holder
    handle_id = session_state.pinned_handle_id() or getattr(holder, "current_handle_id", None)
    return handles.registry.peek(handle_id) if handle_id else None


def identity(holder) -> dict:
    """記録（報告・目的）と図の見出しに書くハンドルの身元: `{dataset_handle, input, polarity}`（パスは書かない。
    無い欄は省く。ハンドルが無ければ空）。r2 の 8: 陽の報告が陰のフォルダに入っても、見出しで気づけるように。"""
    handle = _handle_of(holder)
    if handle is None:
        return {}
    return {key: value for key, value in (("dataset_handle", handle.handle_id), ("input", handle.input_name),
                                          ("polarity", handle.polarity)) if value}


def identity_caption(holder) -> str | None:
    """図の見出しの 1 行（`<入力> (<極性>) · <ハンドル>`。ハンドルが無ければ None）。"""
    ident = identity(holder)
    if not ident:
        return None
    name = ident.get("input") or ""
    name = f"{name} ({ident['polarity']})" if ident.get("polarity") else name
    return " · ".join(part for part in (name, ident.get("dataset_handle")) if part)


def alignment_paths(holder, dataset_handle: str | None, arf2_path: str | None,
                    dcl_file: str | None, *, need: tuple = ("arf2", "dcl")):
    """スポットの照合に使う `.arf2` / `.dcl` と、足りないときの封筒（dict。足りていれば None）。

    明示（`arf2_path` / `dcl_file`）があればそれを使い、無いものはデータセット（ハンドル、
    省略時は直近のハンドル）の `.arf2` / `.dcl` を使う。**データフォルダは探さない**
    （B-2b。探すと別のデータセットの同じ spot_id のスペクトルを黙って読む——`_spot_query` は
    `.arf2` と `.dcl` の一致しか確かめない）。要るものが明示で足りていればデータセットが
    無くてもよい。データセットが無い（直近が無い・閉じた）なら `missing_state("dataset")`、
    データセットにそのファイルが無ければ `no_alignment_files`。
    """
    from metabolomix.dataset.artifacts import artifact_path

    wanted = {"arf2": arf2_path, "dcl": dcl_file}
    if all(wanted[name] for name in need):
        return arf2_path, dcl_file, None
    ds = getattr(holder, "dataset", None)
    if ds is None:
        return arf2_path, dcl_file, json.loads(missing_state(
            "dataset", ["load_dataset"],
            "先に load_dataset を実行してください（スポットの照合に使う .arf2 / .dcl は、"
            "直近のデータセットのものを使います。データフォルダは探しません）。"))
    if not arf2_path:
        found = getattr(holder, "arf2_path", None) or artifact_path(ds, "arf2")
        arf2_path = str(found) if found else None
    if not dcl_file:
        found = getattr(holder, "dcl_path", None) or artifact_path(ds, "dcl")
        dcl_file = str(found) if found else None
    lacking = [name for name, value in (("arf2", arf2_path), ("dcl", dcl_file))
               if name in need and not value]
    if not lacking:
        return arf2_path, dcl_file, None
    return arf2_path, dcl_file, {
        "status": "no_alignment_files",
        "message": ("このデータセットにはスポットの照合に要る "
                    + " / ".join("." + name for name in lacking)
                    + " が見つかりません（load_dataset の arf2_path で指定するか、"
                    "arf2_path / dcl_file を渡してください）。データフォルダは探しません。"),
    }
