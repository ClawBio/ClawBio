"""Shared figure style (microbiome_cohort_stats_figstyle.py) across all five figures: clean axes,
one group-colour mapping, italic species legends, nothing clipped, byte-identical PNGs.

Figures are inspected as matplotlib objects from build_figures(res) (no PNG parsing), on the
SYNTHETIC demo cohort.
"""
from __future__ import annotations

import pytest
from matplotlib.colors import to_hex
from matplotlib.legend import Legend

from pathlib import Path

DEMO = Path(__file__).resolve().parents[1] / "demo"

ALL_FIGURES = {"alpha_by_group.png", "pcoa.png", "differential_abundance.png", "composition_by_sample.png",
               "composition_by_group.png"}


@pytest.fixture(scope="module")
def demo_figures(mcs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    res = mcs.analyse(DEMO / "bracken", DEMO / "sample_sheet.csv")
    rep = mcs._load_sibling("microbiome_cohort_stats_report", "microbiome_cohort_stats_report.py")
    figs = rep.build_figures(res)
    yield res, figs
    for f in figs.values():
        plt.close(f)


def _data_axes(fig):
    return [ax for ax in fig.get_axes() if ax.get_label() != "<colorbar>" and ax.axison
            and ax.get_gid() != "secondary"]


def test_every_demo_figure_is_built(demo_figures):
    _, figs = demo_figures
    assert set(figs) == ALL_FIGURES


def test_no_top_or_right_spine(demo_figures):
    _, figs = demo_figures
    for name, fig in figs.items():
        axes = _data_axes(fig)
        assert axes, name
        for ax in axes:
            assert not ax.spines["top"].get_visible(), name
            assert not ax.spines["right"].get_visible(), name


def _group_colours(fig) -> dict[str, str]:
    out = {}
    for art in fig.findobj(lambda a: str(a.get_gid() or "").startswith("group:")):
        g = art.get_gid().split(":", 1)[1]
        fc = art.get_facecolor()
        fc = fc[0] if getattr(fc, "ndim", 1) == 2 else fc
        out.setdefault(g, to_hex(fc))
    return out


def test_one_group_colour_mapping_across_alpha_and_pcoa(demo_figures):
    res, figs = demo_figures
    alpha, pcoa = _group_colours(figs["alpha_by_group.png"]), _group_colours(figs["pcoa.png"])
    assert set(pcoa) == set(res["tested"])
    for g in pcoa:
        assert alpha[g] == pcoa[g], g
    assert len(set(alpha.values())) == len(alpha)


def test_group_colours_differ_in_greyscale(mcs):
    style = mcs._load_sibling("microbiome_cohort_stats_figstyle", "microbiome_cohort_stats_figstyle.py")
    from matplotlib.colors import to_rgb
    cols = style.group_colours(["a", "b", "c", "d"])

    def lum(c):
        r, g, b = to_rgb(c)
        return 0.299 * r + 0.587 * g + 0.114 * b

    ls = sorted(lum(c) for c in cols.values())
    assert min(b - a for a, b in zip(ls, ls[1:])) >= 0.08


def test_da_bar_colour_is_the_group_called_higher(demo_figures):
    res, figs = demo_figures
    colours = _group_colours(figs["alpha_by_group.png"])
    da = _group_colours(figs["differential_abundance.png"])
    assert da and all(da[g] == colours[g] for g in da)


@pytest.mark.parametrize("name", ["composition_by_sample.png", "composition_by_group.png"])
def test_species_legend_is_italic_with_other_last(demo_figures, name):
    _, figs = demo_figures
    fig = figs[name]
    legends = fig.findobj(Legend)
    assert len(legends) == 1
    texts = legends[0].get_texts()
    labels = [t.get_text() for t in texts]
    assert labels[-1] == "Other species"
    assert texts[-1].get_fontstyle() == "normal"
    assert all(t.get_fontstyle() == "italic" for t in texts[:-1])


def test_composition_legend_and_colours_match_between_the_two_figures(demo_figures):
    _, figs = demo_figures

    def legend_map(fig):
        leg = fig.findobj(Legend)[0]
        return {t.get_text(): to_hex(h.get_facecolor()) for t, h in zip(leg.get_texts(), leg.legend_handles)}

    assert legend_map(figs["composition_by_sample.png"]) == legend_map(figs["composition_by_group.png"])


def test_no_text_is_clipped(demo_figures):
    """Everything drawn (tick labels, legends, titles) lies inside the figure canvas, before the tight save."""
    _, figs = demo_figures
    for name, fig in figs.items():
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        fb = fig.bbox_inches
        tb = fig.get_tightbbox(r)
        assert tb.x0 >= fb.x0 - 0.01 and tb.y0 >= fb.y0 - 0.01, (name, tb, fb)
        assert tb.x1 <= fb.x1 + 0.01 and tb.y1 <= fb.y1 + 0.01, (name, tb, fb)
        for leg in fig.findobj(Legend):
            for t in leg.get_texts():
                bb = t.get_window_extent(r)
                assert fig.bbox.x0 - 1 <= bb.x0 and bb.x1 <= fig.bbox.x1 + 1, (name, t.get_text())


@pytest.mark.slow
def test_two_runs_give_identical_png_bytes(cli, tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    assert cli("--demo", "--output", a) == 0 and cli("--demo", "--output", b) == 0
    names = sorted(p.name for p in (a / "figures").glob("*.png"))
    assert set(names) == ALL_FIGURES
    for n in names:
        assert (a / "figures" / n).read_bytes() == (b / "figures" / n).read_bytes(), n
