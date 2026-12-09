"""One figure style for every microbiome-cohort-stats figure: fonts, clean axes, a bold left-aligned
title with a lighter subtitle, one group-colour mapping, DPI and saving.

Presentation only: nothing here computes or changes a number. Deterministic: PNGs carry no software
or date metadata, so two runs give identical bytes.
"""
from __future__ import annotations

from pathlib import Path

DPI = 120
TITLE_SIZE = 11
SUBTITLE_SIZE = 9
LABEL_SIZE = 9
TICK_SIZE = 8
LEGEND_SIZE = 8
TEXT_COLOUR = "#1f2933"
SUBTLE_COLOUR = "#52606d"
ZERO_LINE_COLOUR = "#c3c9d0"
HEADER_INCHES = 0.62          # height of the title + subtitle band above the plot
SAVE_META = {"Software": None}  # no version string in the PNG: byte-identical between runs

# Group colours: Okabe & Ito (2008) colour-blind-safe palette, ordered so that neighbouring groups also
# differ in lightness (the first four stay distinguishable in greyscale: luminance about 0.34, 0.64, 0,
# 0.47): blue, orange, black, vermillion, then sky blue, reddish purple, bluish green, yellow.
GROUP_PALETTE = ("#0072B2", "#E69F00", "#000000", "#D55E00", "#56B4E9", "#CC79A7", "#009E73", "#F0E442")

# Species colours for the composition figures: matplotlib tab10 (10 distinct hues), in rank order.
SPECIES_PALETTE = ("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f",
                   "#bcbd22", "#17becf")
OTHER_COLOUR = "#bdb3a4"      # neutral grey-brown for "Other species"

RC = {"font.size": TICK_SIZE, "axes.labelsize": LABEL_SIZE, "xtick.labelsize": TICK_SIZE,
      "ytick.labelsize": TICK_SIZE, "legend.fontsize": LEGEND_SIZE, "axes.edgecolor": "#3e4c59",
      "axes.labelcolor": TEXT_COLOUR, "xtick.color": "#3e4c59", "ytick.color": "#3e4c59",
      "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
      "text.parse_math": False,  # names are data: a '$' in a group, sample or species name is not mathtext
      "hatch.linewidth": 0.8}


def group_colours(groups) -> dict[str, str]:
    """{group: colour} over the groups in sorted order (the order used everywhere in the report)."""
    return {g: GROUP_PALETTE[i % len(GROUP_PALETTE)] for i, g in enumerate(sorted(groups))}


def species_colours(species: list[str], other: str | None = None) -> dict[str, str]:
    """{species: colour} in rank order (tab10), plus the neutral colour for `other`."""
    out = {sp: SPECIES_PALETTE[i % len(SPECIES_PALETTE)] for i, sp in enumerate(species)}
    if other is not None:
        out[other] = OTHER_COLOUR
    return out


def new_figure(width: float, height: float, title: str, subtitle: str | None = None):
    """(figure, body) where body is the sub-figure that holds the axes. The title band is its own
    sub-figure of fixed height, so a long axis label never runs into the title."""
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(width, height + HEADER_INCHES), layout="constrained")
    head, body = fig.subfigures(2, 1, height_ratios=[HEADER_INCHES, height])
    head.text(0.012, 0.62, title, ha="left", va="center", fontsize=TITLE_SIZE, fontweight="bold",
              color=TEXT_COLOUR)
    if subtitle:
        head.text(0.012, 0.18, subtitle, ha="left", va="center", fontsize=SUBTITLE_SIZE, color=SUBTLE_COLOUR)
    return fig, body


def clean_axes(ax, *, grid_y: bool = False) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(length=3, width=0.8)
    if grid_y:
        ax.yaxis.grid(True, color="#eef0f2", linewidth=0.8)
        ax.set_axisbelow(True)


def species_legend(where, handles, labels: list[str], other: str | None, **kw):
    """Legend outside on the right, no frame; species in italics, `other` upright. A leading '_' would hide
    a label in matplotlib, so it is shielded with a zero-width space (display only)."""
    shown = [("​" + lab) if lab.startswith("_") else lab for lab in labels]
    leg = where.legend(handles, shown, loc="outside right upper", frameon=False, fontsize=LEGEND_SIZE,
                       title=kw.pop("title", None), alignment="left", **kw)
    for t, lab in zip(leg.get_texts(), labels):
        t.set_fontstyle("normal" if lab == other else "italic")
    return leg


def save(fig, path: Path) -> Path:
    import matplotlib.pyplot as plt

    fig.savefig(path, dpi=DPI, metadata=SAVE_META, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)
    return path
