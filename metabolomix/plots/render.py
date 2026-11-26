"""matplotlib の Figure を PNG バイト列にする共通処理。

MCP は画像を content ブロック（`ImageContent`）として返せる。座標点列を LLM の
文脈へ流し込むより桁違いに安く、実測で volcano は 183,578 字（≒数万トークン）に
対し PNG は約 470 画像トークンだった。画像トークンはおおよそ `幅×高さ/750` なので、
**dpi を上げるとトークンが二乗で増える**点に注意（既定 100 を保つこと）。返す画像（`render_png`）は
さらに画素数を `MAX_IMAGE_PIXELS` で抑え、大きな図（重ね描きの EIC・格子の群別強度・対向プロットなど）は
dpi を `MIN_IMAGE_DPI` まで下げて収める（文字が読める範囲で小さく）。

図の保存（`save_figure` / `dataset_plot(output_path=...)` の `render_files`。画素数の上限は掛けない）と
画像返し（`dataset_plot` / `library_plot_mirror` の `render_png`）の両方がここを通る。
"""
from __future__ import annotations

import io
import math
import os
import tempfile
import threading
from pathlib import Path

import matplotlib

# ヘッドレスで描く。pyplot を読む前に 1 度だけ指定する（描画ごとには指定しない）。
matplotlib.use("Agg")

#: 既定のフォント（DejaVu Sans）に無い字（日本語の題名・軸名など）を拾うフォールバックの候補。この順に探し、
#: 入っている最初の 1 つを `font.family` の後ろに足す（matplotlib は字ごとに前から探す。英数字の見た目は変わらない）。
#: 足さないと、日本語は豆腐（□）に化ける（r2 の MTBLS5071）。
CJK_FALLBACK_FONTS = (
    "Yu Gothic", "Meiryo", "BIZ UDGothic", "MS Gothic",                        # Windows
    "Hiragino Sans", "Hiragino Kaku Gothic ProN",                              # macOS
    "Noto Sans CJK JP", "Noto Sans JP", "Source Han Sans JP",                  # 配布の
    "IPAexGothic", "IPAGothic", "TakaoGothic", "VL Gothic",                     # Linux
)


def pick_fallback_font(installed) -> str | None:
    """入っているフォント名の集まりから、`CJK_FALLBACK_FONTS` の順で最初の 1 つ（無ければ None）。"""
    names = set(installed)
    return next((name for name in CJK_FALLBACK_FONTS if name in names), None)


def install_font_fallback() -> str | None:
    """日本語を描けるフォントを `font.family` の後ろに足し、その名前を返す（見つからなければ何もしない）。

    モジュールを読むときに 1 度だけ呼ぶ（図を作る前。題名の `FontProperties` は作るときの rcParams を読む）。
    """
    from matplotlib import font_manager

    name = pick_fallback_font(entry.name for entry in font_manager.fontManager.ttflist)
    if name is not None:
        families = list(matplotlib.rcParams["font.family"])
        if name not in families:
            matplotlib.rcParams["font.family"] = [*families, name]
    return name


#: 足したフォールバックのフォント（無ければ None。日本語は豆腐になる）。
FALLBACK_FONT = install_font_fallback()

# 描画系ツールの戻り値の形。
IMAGE = "image"
PAYLOAD = "payload"

# クライアント単位の既定（起動ごとに変わるので設定ファイルでなく環境変数）。チャット系クライアント
# （Claude Desktop / Claude Code）は画像を表示できるので既定は image。Plotly で
# 対話的に描く Use-LLLM 側は、MCP サーバ起動時の env に
# `LIPIDMIX_PLOT_OUTPUT=payload` を置いて点列を受け取る。
PLOT_OUTPUT_ENV = "LIPIDMIX_PLOT_OUTPUT"


def resolve_plot_output(requested: str | None) -> str:
    """ツール引数 > 環境変数 > 既定(image) の順で戻り値の形を決める。"""
    value = requested if requested is not None else os.getenv(PLOT_OUTPUT_ENV, IMAGE)
    value = str(value).strip().lower()
    if value not in (IMAGE, PAYLOAD):
        raise ValueError(
            f"output は {IMAGE!r} か {PAYLOAD!r} を指定してください（受け取った値: {requested!r}）。"
        )
    return value

# 画像トークンは画素数に比例する。1000x750 で約 1,000 トークン。ツール戻り値として
# 妥当な上限をこのあたりに置き、既定 dpi は上げない。
DEFAULT_IMAGE_DPI = 100

#: 返す画像の画素数の上限（≒ 530 画像トークン）。図の大きさ（インチ）から dpi を下げてこの中に収める
#: （`bbox_inches="tight"` で余白を詰めるので、出来上がりはおおむねこれ以下）。
MAX_IMAGE_PIXELS = 400_000
#: 画素数を抑えるときも dpi はこれより下げない（既定の 10pt の文字が 10 画素ほどで読める下限）。
MIN_IMAGE_DPI = 72


def image_dpi(fig, dpi: int = DEFAULT_IMAGE_DPI) -> int:
    """返す画像の dpi。`dpi` を上限に、画素数が `MAX_IMAGE_PIXELS` を超えないところまで下げる（下限 `MIN_IMAGE_DPI`）。"""
    width, height = fig.get_size_inches()
    area = float(width) * float(height)
    if not area > 0:
        return int(dpi)
    fitted = math.sqrt(MAX_IMAGE_PIXELS / area)
    return int(max(MIN_IMAGE_DPI, min(float(dpi), fitted)))


# matplotlib の pyplot は図の登録簿（gcf）などの大域状態を持ち、スレッドセーフでない。
# ツールはワーカースレッドから呼ばれるので、図の生成から破棄までを 1 本のロックで直列にする。
# RLock なのは、描画関数の中から別の描画の部品が入れ子で呼ばれてもデッドロックしないため。
PLOT_LOCK = threading.RLock()


def figure_to_png(fig, dpi: int = DEFAULT_IMAGE_DPI) -> bytes:
    """Figure を PNG バイト列にして Figure を閉じる。このモジュールの中だけで使う（外からは `render_png`）。"""
    import matplotlib.pyplot as plt

    buffer = io.BytesIO()
    try:
        fig.savefig(buffer, format="png", dpi=dpi, bbox_inches="tight")
    finally:
        plt.close(fig)
    return buffer.getvalue()


def render_png(build, /, *args, dpi: int = DEFAULT_IMAGE_DPI, **kwargs) -> bytes:
    """`build(*args, **kwargs)` が返す Figure を PNG にする。生成から破棄までを `PLOT_LOCK` の下で行う。

    ツールの戻り値に載る画像なので、画素数を `MAX_IMAGE_PIXELS` に抑える（`image_dpi`）。
    """
    with PLOT_LOCK:
        fig = build(*args, **kwargs)
        return figure_to_png(fig, image_dpi(fig, dpi))


def render_files(build, paths: dict[str, Path], /, *args, dpi: int = DEFAULT_IMAGE_DPI,
                 atomic: bool = False, caption: str | None = None, **kwargs) -> None:
    """`build(*args, **kwargs)` が返す Figure を、形式（"png" / "svg" ...）ごとに `paths` へ保存する。

    `save_figure` と報告書用の図が使う。`atomic=True` は同じ親ディレクトリの一時ファイルへ
    書いてから置換する（描画の途中で落ちても、既にある図を壊れたファイルで置き換えない）。
    `caption` は図の上端の外に入れる 1 行（どのデータの図か。`bbox_inches="tight"` が枠に含める）。
    """
    import matplotlib.pyplot as plt

    with PLOT_LOCK:
        fig = build(*args, **kwargs)
        if caption:
            fig.text(0.0, 1.0, caption, ha="left", va="bottom", fontsize=7, color="#555555",
                     transform=fig.transFigure)
        try:
            for fmt, path in paths.items():
                path = Path(path)
                if not atomic:
                    fig.savefig(path, format=fmt, dpi=dpi, bbox_inches="tight")
                    continue
                fd, tmp_name = tempfile.mkstemp(prefix=path.name + ".", suffix=".tmp",
                                                dir=str(path.parent))
                os.close(fd)
                tmp = Path(tmp_name)
                try:
                    fig.savefig(tmp, format=fmt, dpi=dpi, bbox_inches="tight")
                    os.replace(tmp, path)
                except BaseException:
                    tmp.unlink(missing_ok=True)
                    raise
        finally:
            plt.close(fig)
