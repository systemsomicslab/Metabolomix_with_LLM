"""日本語の題名を豆腐にしない（r2 の MTBLS5071: `dataset_plot` の日本語の題名が化けた）。"""
import warnings

import matplotlib
import pytest

matplotlib.use("Agg")

from metabolomix.plots import render


def test_pick_fallback_font_takes_the_first_installed_candidate():
    assert render.pick_fallback_font({"DejaVu Sans", "MS Gothic", "Meiryo"}) == "Meiryo"
    assert render.pick_fallback_font({"IPAexGothic"}) == "IPAexGothic"
    assert render.pick_fallback_font({"DejaVu Sans"}) is None


def test_the_fallback_font_follows_the_default_family():
    if render.FALLBACK_FONT is None:
        pytest.skip("日本語を描けるフォントが入っていない")
    families = list(matplotlib.rcParams["font.family"])
    # 英数字は既定のフォントのまま（フォールバックは後ろ）
    assert families[-1] == render.FALLBACK_FONT
    assert families.index(render.FALLBACK_FONT) > 0


def test_a_japanese_title_renders_without_missing_glyphs():
    if render.FALLBACK_FONT is None:
        pytest.skip("日本語を描けるフォントが入っていない")
    import matplotlib.pyplot as plt

    def build():
        fig, ax = plt.subplots(figsize=(4, 3))
        ax.set_title("火山図（陽イオン）")
        ax.set_xlabel("log2 倍率")
        return fig

    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*[Gg]lyph.*missing.*")
        png = render.render_png(build)
    assert png[:8] == b"\x89PNG\r\n\x1a\n"
