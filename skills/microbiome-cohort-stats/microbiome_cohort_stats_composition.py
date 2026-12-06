"""Taxonomic composition for microbiome-cohort-stats: species-level relative abundance per passing sample
and per group, drawn as stacked bars. Descriptive only: no test, no p-value, no threshold.

Per sample: a species' share = its count / the sample's summed count, in percent, on UNRAREFIED counts
(Bracken new_est_reads; MetaPhlAn: the table's relative abundances renormalised to 100% over species rows).
A "Homo sapiens" row, if present, is left out first. Per group: the mean of the per-sample percentages
(mean of proportions, not pooled reads). Deterministic and independent of input file order.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# Display choice, not a scientific threshold: how many species get their own colour in the composition
# figures (the rest are summed as OTHER). Ten is the number of distinct colours in the tab10 palette.
TOP_N_SPECIES = 10
OTHER = "Other species"
HOST_ROW = "Homo sapiens"
RANK_DECIMALS = 9  # means are compared after rounding, so float noise never breaks a tie by name

DENOMINATOR = {
    "bracken": ("each species' Bracken new_est_reads / the sample's summed new_est_reads over species rows, "
                "in percent, on unrarefied counts, after removal of the Homo sapiens row"),
    "metaphlan": ("the MetaPhlAn table's relative abundances renormalised to 100% over species rows "
                  "(marker-based estimates, not read shares)"),
}


def relative_abundance(counts: pd.DataFrame) -> pd.DataFrame:
    """Rows = samples. Each row as percent of its total. Rows with no reads (or a non-finite total) are
    dropped, never returned as NaN."""
    vals = counts.to_numpy(dtype=float)
    tot = vals.sum(axis=1)
    keep = np.isfinite(tot) & (tot > 0)
    pct = vals[keep] / tot[keep, None] * 100.0
    return pd.DataFrame(pct, index=counts.index[keep], columns=counts.columns)


def rank_species(pct: pd.DataFrame) -> list[str]:
    """Species seen in at least one sample, by mean percent across samples (highest first), ties by name."""
    present = [sp for sp in pct.columns if (pct[sp] > 0).any()]
    means = pct[present].mean(axis=0) if present else pd.Series(dtype=float)
    return sorted(present, key=lambda sp: (-round(float(means[sp]), RANK_DECIMALS), sp))


def compute_composition(counts: pd.DataFrame, sample_groups: dict[str, str], group_order: list[str],
                        below_min: set[str], n_top: int = TOP_N_SPECIES, kind: str = "bracken") -> dict:
    """Composition of the samples in `sample_groups` (passing samples only; the caller excludes controls
    and gated samples). Samples are ordered by group (group_order), then sample_id."""
    order = {g: i for i, g in enumerate(group_order)}
    ids = sorted((s for s in counts.index if s in sample_groups),
                 key=lambda s: (order.get(sample_groups[s], len(order)), s))
    sub = counts.loc[ids, sorted(counts.columns)].astype(float)
    host_rows = 0
    if HOST_ROW in sub.columns:
        host_rows = int((sub[HOST_ROW] > 0).sum())
        sub = sub.drop(columns=[HOST_ROW])
    pct = relative_abundance(sub)
    dropped = [s for s in ids if s not in pct.index]
    ranked = rank_species(pct)
    pct = pct[ranked]
    shown, rest = ranked[:n_top], ranked[n_top:]
    shown_matrix = pct[shown].copy()
    if rest:
        shown_matrix[OTHER] = pct[rest].sum(axis=1)
    groups_present = [g for g in group_order if any(sample_groups[s] == g for s in pct.index)]
    group_means = {}
    for g in groups_present:
        gid = [s for s in pct.index if sample_groups[s] == g]
        m = shown_matrix.loc[gid].mean(axis=0)
        group_means[g] = {"n": len(gid), "below_min": g in below_min,
                          "percent": {c: float(m[c]) for c in shown_matrix.columns}}
    return {"status": "described", "kind": kind, "top_n": n_top, "species_shown": shown,
            "other_included": bool(rest), "n_species": len(ranked), "per_sample": pct,
            "shown_matrix": shown_matrix, "sample_groups": {s: sample_groups[s] for s in pct.index},
            "group_order": groups_present, "group_means": group_means,
            "mean_all": {c: float(shown_matrix[c].mean()) for c in shown_matrix.columns},
            "dropped_no_reads": dropped, "host_rows_removed": host_rows,
            "denominator": DENOMINATOR.get(kind, DENOMINATOR["bracken"])}


def composition_tables(comp: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(long table of every species > 0 per sample, group-mean table of the shown species and Other)."""
    pct, groups = comp["per_sample"], comp["sample_groups"]
    shown = set(comp["species_shown"])
    rows = []
    for s in pct.index:  # already in (group, sample_id) order
        r = pct.loc[s]
        r = r[r > 0]
        for sp in sorted(r.index, key=lambda x: (-float(r[x]), x)):
            rows.append({"sample_id": s, "group": groups[s], "species": sp,
                         "relative_abundance_percent": float(r[sp]), "shown_in_figure": sp in shown})
    long = pd.DataFrame(rows, columns=["sample_id", "group", "species", "relative_abundance_percent",
                                       "shown_in_figure"])
    gm = pd.DataFrame([{"group": g, "n": v["n"], "species": sp, "mean_relative_abundance_percent": p}
                       for g, v in comp["group_means"].items() for sp, p in v["percent"].items()],
                      columns=["group", "n", "species", "mean_relative_abundance_percent"])
    return long.reset_index(drop=True), gm.reset_index(drop=True)


def composition_data(comp: dict) -> dict:
    """result.json data.composition."""
    if comp.get("status") != "described":
        return {"status": comp.get("status")}
    return {"status": "described (no statistical test)", "top_n": comp["top_n"],
            "top_n_basis": "display choice, not a scientific threshold",
            "species_shown": comp["species_shown"], "other_species_included": comp["other_included"],
            "n_species": comp["n_species"], "n_samples": len(comp["per_sample"]),
            "n_by_group": {g: v["n"] for g, v in comp["group_means"].items()},
            "groups_below_min_group_size": [g for g, v in comp["group_means"].items() if v["below_min"]],
            "group_mean_percent": {g: {sp: round(p, 6) for sp, p in v["percent"].items()}
                                   for g, v in comp["group_means"].items()},
            "mean_percent_all_samples": {sp: round(p, 6) for sp, p in comp["mean_all"].items()},
            "denominator": comp["denominator"],
            "group_mean_method": "mean of the per-sample percentages (not pooled reads)",
            "samples_dropped_no_reads": comp["dropped_no_reads"],
            "homo_sapiens_rows_removed": comp["host_rows_removed"]}


# --------------------------------------------------------------------------- figures

BAR_WIDTH = 0.7
EDGE = {"edgecolor": "white", "linewidth": 0.6}
MAX_WIDTH_IN = 20.0


def _legend(style, where, comp: dict):
    from matplotlib.patches import Patch

    cols = style.species_colours(comp["species_shown"], OTHER)
    labels = list(comp["shown_matrix"].columns)
    handles = [Patch(facecolor=cols[c], edgecolor="white", linewidth=0.6) for c in labels]
    return style.species_legend(where, handles, labels, OTHER)


def _y_axis(ax, comp: dict) -> None:
    ax.set_ylim(0, 100)
    ax.set_yticks(range(0, 101, 20))
    ax.set_ylabel("Relative abundance (%)")


def figure_by_sample(comp: dict, style):
    """One stacked bar per sample, grouped by group with a gap between groups."""
    m = comp["shown_matrix"]
    groups, order = comp["sample_groups"], comp["group_order"]
    xs, x, centres, last = [], 0.0, {}, None
    for s in m.index:
        if last is not None and groups[s] != last:
            x += 1.0  # empty gap between groups
        xs.append(x)
        centres.setdefault(groups[s], []).append(x)
        last = groups[s]
        x += 1.0
    n = len(xs)
    width = min(MAX_WIDTH_IN, max(6.5, 2.6 + 0.26 * (n + len(order))))
    tick_size = 8 if n <= 24 else 7 if n <= 40 else 6
    subtitle = " | ".join(f"{g} (n={comp['group_means'][g]['n']})" for g in order)
    fig, body = style.new_figure(width, 4.6, "Species-level composition per sample", subtitle)
    ax = body.subplots()
    cols = style.species_colours(comp["species_shown"], OTHER)
    bottom = np.zeros(n)
    for c in m.columns:
        v = m[c].to_numpy(dtype=float)
        ax.bar(xs, v, bottom=bottom, width=BAR_WIDTH, color=cols[c], **EDGE)
        bottom += v
    style.clean_axes(ax)
    _y_axis(ax, comp)
    ax.set_xlim(min(xs) - 0.6, max(xs) + 0.6)
    ax.set_xticks(xs)
    ax.set_xticklabels(list(m.index), rotation=90, fontsize=tick_size)
    sec = ax.secondary_xaxis("bottom")
    sec.set_gid("secondary")
    sec.set_xticks([float(np.mean(v)) for v in centres.values()])
    sec.set_xticklabels(list(centres), fontsize=style.LABEL_SIZE, fontweight="bold")
    sec.tick_params(length=0)
    sec.spines["bottom"].set_visible(False)
    longest = max(len(str(s)) for s in m.index)
    sec.spines["bottom"].set_position(("outward", 10 + 0.62 * tick_size * longest))
    _legend(style, body, comp)
    return fig


def figure_by_group(comp: dict, style):
    """One stacked bar per group = mean of the per-sample percentages; groups below the minimum group size
    are hatched and labelled."""
    gm, order = comp["group_means"], comp["group_order"]
    cols = style.species_colours(comp["species_shown"], OTHER)
    labels = list(comp["shown_matrix"].columns)
    width = max(6.0, 3.4 + 1.15 * len(order))
    fig, body = style.new_figure(width, 4.6, "Species-level composition per group",
                                 "Mean relative abundance across samples in each group")
    ax = body.subplots()
    xs = np.arange(len(order), dtype=float)
    bottom = np.zeros(len(order))
    for c in labels:
        v = np.array([gm[g]["percent"][c] for g in order])
        for i, g in enumerate(order):
            hatch = {"hatch": "//"} if gm[g]["below_min"] else {}
            ax.bar(xs[i], v[i], bottom=bottom[i], width=BAR_WIDTH, color=cols[c], **EDGE, **hatch)
        bottom += v
    for i, g in enumerate(order):  # dashed outline: below the minimum group size, descriptive only
        if gm[g]["below_min"]:
            ax.bar(xs[i], 100, width=BAR_WIDTH, fill=False, edgecolor="#3e4c59", linewidth=1.0, linestyle="--")
    style.clean_axes(ax)
    _y_axis(ax, comp)
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{g} (n={gm[g]['n']})" + ("\nbelow minimum\ngroup size" if gm[g]["below_min"] else "")
                        for g in order], fontsize=style.TICK_SIZE)
    _legend(style, body, comp)
    return fig
