"""Output writers for microbiome-cohort-stats: tables, figures, result.json, report.md,
report.html and the reproducibility bundle (written last, checksums over every output).

Nothing here computes a statistic: every number comes from the `res` dict built by
microbiome_cohort_stats.analyse(). Paths in report.md / report.html / result.json are file
names only (never an absolute input path); reproducibility/commands.sh is the exception.
"""
from __future__ import annotations

import base64
import html
import importlib.metadata
import math
import shlex
from pathlib import Path

import numpy as np
import pandas as pd

from clawbio.common.html_report import HtmlReportBuilder, write_html_report
from clawbio.common.report import DISCLAIMER, generate_report_footer, write_result_json
from clawbio.common.reproducibility import (
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

SKILL_NAME = "microbiome-cohort-stats"
TITLE = "Microbiome Cohort Stats Report"
# Inline label for a working default that is not yet signed off. Each such item is listed once, with its
# value, in "Defaults awaiting sign-off" (the developer marker TODO(science-lead) stays in code and SKILL.md).
PROPOSED = "proposed default"
DEFAULTS_TITLE = "Defaults awaiting sign-off"
DEFAULTS_BASIS_TITLE = "Defaults with a stated basis"
DEFAULTS_INTRO = ("These are working defaults chosen by the team, not published thresholds, pending review by a "
                  "domain expert.")


def _fmt(x, nd: int = 3) -> str:
    if x is None:
        return "-"
    if isinstance(x, (int, np.integer)):
        return f"{int(x)}"
    if math.isnan(x):
        return "NaN"
    return f"{x:.{nd}f}" if abs(x) >= 10 ** (-nd) or x == 0 else f"{x:.2e}"


def _p(x) -> str:
    return "-" if x is None else f"{x:.3f}" if x >= 0.001 else f"{x:.1e}"


def _pct(x: float) -> str:
    """A fraction as a percentage without trailing zeros (0.1 -> '10%')."""
    return f"{x * 100:g}%"


NC_PLACEHOLDER_NOTE = ("Some classified reads in a negative control are normal, so the placeholder rule will flag "
                       "almost every real control. A flag is a prompt to look, not a pass/fail judgement.")
# Stated once in Methods (report.md and report.html) and in SKILL.md.
NO_AI_LINE = ("No AI model is used at run time. Every sentence in this report is fixed text in the skill's code; "
              "every number is computed from the input files.")


def nc_section_text() -> str:
    """The paragraph above the negative-control table (report.md and report.html)."""
    return (f"Failure limit not yet set. Until it is, a placeholder rule ({PROPOSED}) flags any negative control "
            f"with classified reads. {NC_PLACEHOLDER_NOTE} A flag gives a batch-level warning only and never "
            "excludes biological samples. Controls are kept out of all statistics.")


def median_sample_depth(res: dict) -> int | None:
    d = [r["depth"] for r in res["records"] if r["status"] == "passed" and r["depth"] is not None]
    return int(np.median(d)) if d else None


def nc_reads_text(res: dict, nc: dict) -> str:
    med = median_sample_depth(res)
    base = f"{int(nc['total']):,} classified reads"
    if med:
        return f"{base} vs median passing-sample depth {med:,} ({nc['total'] / med:.1%})"
    return base


def spread_caveat(flag: dict) -> str:
    """Caveat for alpha / DA when PERMDISP fired for the compared groups (science review r1)."""
    return (f"Groups differ in spread (PERMDISP p = {_p(flag['permdisp_p'])}). Alpha-diversity and CLR differences "
            "can arise from a difference in spread alone, such as more dominance and more zeros in one group. They "
            "do not show that the typical species proportions differ. When the shapes differ, the Wilcoxon rank-sum "
            "test compares whole distributions, not medians.")


def same_direction_note(res: dict) -> str:
    pc = res["params"]["clr_pseudocount"]
    return ("All significant species shift in the same direction. In CLR space this often reflects a change in the "
            f"geometric-mean reference (zeros + pseudocount {pc:g}), not a change in these species.")


def zero_share_text(da: dict) -> str:
    return "Share of zero cells in the CLR input (before the pseudocount): " + ", ".join(
        f"{g} {v:.1%}" for g, v in da["zero_share_by_group"].items()) + " (tables/clr_zero_share.csv)."


def observed_ceiling_note(res: dict) -> str | None:
    """When a tested group's median observed richness equals the number of species in the table."""
    a, t = res["alpha"], res["alpha_table"]
    if t is None or "group_medians" not in a:
        return None
    n_species = int(res["profiles"].shape[1])
    at = [g for g, m in a["group_medians"].items()
          if res["groups"].get(g, {}).get("status") == "tested" and m["observed_species"] >= n_species]
    if not at:
        return None
    note = (f"Observed species: the median of {', '.join(at)} equals the {n_species} species in the table "
            "(richness at the table's ceiling), so this metric is uninformative here")
    obs = next((x for x in a.get("tests", []) if x["metric"] == "observed_species"), None)
    if obs and obs["test"].startswith("Wilcoxon") and obs["method"] != "exact":
        note += "; ties forced the normal approximation"
    return note + "."


# --------------------------------------------------------------------------- warnings and lists

def warnings_list(res: dict, summary: dict) -> list[str]:
    w: list[str] = []
    excluded = [r for r in res["records"] if r["status"] == "excluded"]
    if excluded:
        w.append(f"{len(excluded)} sample(s) excluded: " +
                 "; ".join(f"{r['sample_id']}: {r['reason']}" for r in excluded))
    for nc in res["controls"]:
        if not nc["passed"]:
            w.append(f"Negative control {nc['sample_id']} flagged by the placeholder rule ({PROPOSED}), no failure "
                     f"limit set yet. It has {nc_reads_text(res, nc)}. Top species: {nc['top_species']}. "
                     "Batch-level warning only. No samples were excluded because of it")
    if not summary["negative_controls_provided"]:
        w.append("Negative controls not provided; contamination not assessed")
    if res["gated"]["sheet_only"]:
        w.append(f"{len(res['gated']['sheet_only'])} sample(s) in the sample sheet have no profile: "
                 + ", ".join(res["gated"]["sheet_only"]))
    w += profile_only_warnings(res)
    if res["gated"]["gate_not_applied"]:
        w.append("Read-depth gate not applied (no read_count) for: " + ", ".join(res["gated"]["gate_not_applied"]))
    w += small_group_warnings(res)
    w += design_warnings(res)
    if res["pairing"]:
        all_pairs = sorted({p for v in res["pairing"].values() for p in v})
        w.append(f"Pairing ignored in {summary['comparisons_with_ignored_pairing']} comparison(s). "
                 f"{len(all_pairs)} pair_id pair(s) link samples across compared groups. {PAIRING_TEXT}")
    w += beta_abstain_warnings(res)
    if radicand_warning(summary["permdisp_negative_radicand"]):
        w.append(radicand_warning(summary["permdisp_negative_radicand"]))
    if summary.get("species_insufficient_evidence_zero_guard"):
        w.append(f"Differential abundance abstained on {summary['species_insufficient_evidence_zero_guard']} of "
                 f"{summary['species_q_below_threshold']} species with q < {res['params']['q_threshold']:g}. "
                 f"Insufficient evidence, because the difference rests on zeros. Zero guard {zero_guard_k_text(res)} "
                 f"({PROPOSED})")
    w += coverage_warnings(res)
    pos = [r["sample_id"] for r in res["records"] if r["sample_type"] == "positive_control"]
    if pos:
        w.append(f"Positive control(s) listed, not evaluated ({PROPOSED}): " + ", ".join(pos))
    return w


# Each warning below is also printed in the report as a run-triggered bullet in Limitations or Not assessed
# (team decision, 6 Dec 2026: no DATA QUALITY WARNING block; result.json data.warnings keeps the full list).

def profile_only_warnings(res: dict) -> list[str]:
    po = res["gated"]["profile_only"]
    return [f"{len(po)} profile(s) have no row in the sample sheet (not analysed): " + ", ".join(po)] if po else []


def small_group_warnings(res: dict) -> list[str]:
    return [f'Group "{g}" has {v["n_passing"]} passing samples (< {res["min_group_size"]}): '
            "insufficient evidence, left out of all tests" for g, v in res["groups"].items() if v["status"] != "tested"]


def design_warnings(res: dict) -> list[str]:
    if not res["design_abstain"]:
        return []
    return [("insufficient evidence: paired/repeated design not supported in v0.1. subject_id repeats among "
            f"the compared samples: {', '.join(res['repeats'])}. No comparison was tested, and no sample was "
            "dropped to keep one per subject")]


def beta_abstain_warnings(res: dict) -> list[str]:
    w = []
    for t in [res["beta"].get("global", {}), *res["beta"].get("pairwise", [])]:
        grp = " vs ".join(t.get("groups", []))
        if t.get("abstain_reason") == "dispersion":
            w.append(f"Beta diversity ({grp}): {t['verdict']} (PERMDISP p = {_p(t['permdisp_p'])}). Alpha diversity "
                     "and differential abundance are still reported, with a spread caveat")
        elif t.get("abstain_reason") == "no_within_group_variation":
            w.append(f"Beta diversity ({grp}): {t['verdict']}")
    return w


def radicand_warning(n: int) -> str | None:
    if not n:
        return None
    return (f"PERMDISP: {n} distance(s) to the spatial median had a negative radicand and were set to 0 "
            "(vegan betadisper behaviour)")


def record_problem_warnings(res: dict) -> list[str]:
    """Profiling-record problems with no table of their own: a record written by another skill, missing keys."""
    rec = res.get("profiler_record")
    if not rec:
        return []
    w = []
    if rec.get("foreign"):
        w.append(f"Profiling record {rec['file']} was written by {rec['skill']}, not microbiome-read-profiler. "
                 "Its datasets were not used as the profiler database. Check that the right result.json was given")
    if rec["missing"]:
        w.append(f"Profiling record {rec['file']}: missing " + "; ".join(rec["missing"]))
    return w


PAIRING_TEXT = ("Samples within a pair are not independent, so unpaired p-values are approximate and probably too "
                "small.")
COVERAGE_TEXT = "database coverage differs between groups"
NO_RECORD_TEXT = "classified share not provided; unequal database coverage not assessed"
CLASSIFIED_ONLY_TEXT = ("Results describe classified reads only. A group with a lower classified share has less "
                        "complete profiles.")


def zero_guard_k_text(res: dict) -> str:
    return ", ".join(f"k = {v} for {g}" for g, v in res["da"].get("zero_guard_k", {}).items())


def share_range_text(res: dict) -> str:
    return "; ".join(f"{g} {v['min']:.1%}–{v['max']:.1%} (median {v['median']:.1%}, "
                     f"{v['n']}/{v.get('n_passing', v['n'])} passing samples in the record)"
                     for g, v in res.get("classified_share_ranges", {}).items())


def coverage_warnings(res: dict) -> list[str]:
    rec = res.get("profiler_record")
    if not rec:
        return []
    foreign, missing = [], []
    for x in record_problem_warnings(res):
        (foreign if x.endswith("Check that the right result.json was given") else missing).append(x)
    w = list(foreign)
    if res.get("coverage_differs"):
        w.append(f"Median classified shares are {res['params']['coverage_gap_pp']:g} or more percentage points "
                 f"apart ({PROPOSED}), so {COVERAGE_TEXT}. See Classified share in the header. Sizes of differences "
                 "are biased, so read directions only")
    w += missing
    if res.get("record_samples_missing"):
        w.append(f"{len(res['record_samples_missing'])} passing sample(s) have no classified share in "
                 f"{rec['file']}: " + ", ".join(res["record_samples_missing"]))
    return w


TRANSMISSION_TEXT = ("Species-level profiles cannot show transmission or strain sharing between related people. A "
                     "species shared within a family is not evidence of transmission.")
UNRAREFIED_DA_TEXT = ("Differential abundance uses unrarefied counts, so deeper samples detect more low-count species. "
                      "Low-count calls in the deeper or better-classified group are the most exposed.")
ZERO_GUARD_TEXT = ("Sparse table. An absent group gets a zero-floor CLR value ranked by its other zeros, so the zero "
                   f"guard abstains on species seen in few samples. See {DEFAULTS_TITLE}.")
PRESENCE_ABSENCE_TEXT = "Presence/absence calls report detection only. The gap between CLR medians is not an effect size."
PERMDISP_TEXTS = (("PERMDISP abstention (p < {p:g}) is a conservative team rule, not a published one (basis: Anderson & "
                  "Walsh 2013). With small groups, a non-significant PERMDISP does not show equal spread."),
                  ("PERMDISP blocks only the PERMANOVA verdict. Alpha-diversity and CLR results can still differ "
                  "because of a spread difference alone."))
# Method limits that hold on every run are documented once in SKILL.md ("Method limits (apply to every run)"),
# not printed in each report (team decision, 5 Dec 2026); what no run assesses is listed in the run guide,
# docs/microbiome-cohort-stats.md "Not assessed in any run" (6 Dec 2026; SKILL.md is at its 500-line limit).
# The report's Methods section points to both.
METHOD_LIMITS_POINTER = ("Limits and exclusions that apply to every run of this method are listed in the skill's "
                         "SKILL.md and in docs/microbiome-cohort-stats.md.")


def limitations(res: dict, is_demo: bool, db_name: str | None = None) -> list[str]:
    """Only the limitations this run's data triggered, one caveat per bullet. Empty when none applies
    (the report then has no Limitations section)."""
    prm = res["params"]
    lim: list[str] = []
    if res["pairing"]:
        lim.append(f"Pairing ignored. {PAIRING_TEXT}")
        lim.append(TRANSMISSION_TEXT)
    if res.get("classified_share_ranges"):
        lim.append(f"{CLASSIFIED_ONLY_TEXT} See Classified share in the header.")
    lim += [w for w in coverage_warnings(res) if COVERAGE_TEXT in w]
    if res["da"].get("status") == "tested" and res.get("coverage_differs"):
        lim.append(UNRAREFIED_DA_TEXT)
    if res["da"].get("abstained_zero_guard"):
        lim.append(ZERO_GUARD_TEXT)
    if res["da"].get("n_called_presence_absence"):
        lim.append(PRESENCE_ABSENCE_TEXT)
    if len(res["tested"]) > 2:
        lim.append("Kruskal-Wallis p-values use scipy's chi-square approximation, which is rough at about 5 "
                   "per group.")
    if not res["has_subject"]:
        lim.append("Samples assumed independent. There is no subject_id column, so repeated samples of one "
                   "person could not be checked.")
    if res["alpha"].get("dispersion_differs") or res["da"].get("dispersion_differs"):
        lim += [PERMDISP_TEXTS[0].format(p=prm["permdisp_abstain_p"]), PERMDISP_TEXTS[1]]
    if any(r["sample_type"] == "negative_control" for r in res["records"]):
        lim.append(NC_PLACEHOLDER_NOTE)
    lim += record_problem_warnings(res)
    if radicand_warning(res["counts"]["permdisp_negative_radicand"]):
        lim.append(radicand_warning(res["counts"]["permdisp_negative_radicand"]))
    if res.get("sheet_label"):
        lim.append(f"Sample sheet label: {res['sheet_label']}. Communities are illustrative, and no finding "
                   "applies to real people.")
    elif is_demo:
        lim.append("Demo communities are SYNTHETIC and illustrative. No finding applies to real people.")
    return lim


def not_assessed(res: dict, summary: dict) -> list[str]:
    """Only what this run's data or arguments left out, each bullet under its own condition; [] means the report
    has no Not assessed section. What no run assesses is in docs/microbiome-cohort-stats.md (6 Dec 2026)."""
    na = ["Contaminant removal (decontam is out of scope). Negative controls only flag the batch"
          if summary["negative_controls_provided"] else
          "Contamination: negative controls not provided"]
    if res["has_pair"] or res["repeats"]:  # a pair_id column, or a subject_id repeated among compared samples
        na.append("Paired tests not offered in v0.1. A repeated subject_id abstains, and pair_id pairs such as "
                  "mother-infant are tested unpaired with a warning")
    if res["kind"] == "metaphlan":
        na.append("Alpha diversity: not assessed for MetaPhlAn input (percentages are not read counts)")
        na.append("Differential abundance: not assessed for MetaPhlAn input (Bracken counts only in v0.1)")
    if not res.get("profiler_record"):
        na.append(f"Classified share: {NO_RECORD_TEXT} (give --profiler-record)")
    if res["pairing"]:  # pair_id links samples in a compared group pair
        na.append("Transmission and strain sharing between related people (species-level profiles cannot show "
                  "them)")
    if any(r["sample_type"] == "positive_control" for r in res["records"]):
        na.append(f"Positive controls: listed, not evaluated ({PROPOSED})")
    # run-triggered: what this run could not test (the same sentences are in result.json data.warnings)
    na += small_group_warnings(res) + design_warnings(res) + beta_abstain_warnings(res)
    na += profile_only_warnings(res)
    return na


# --------------------------------------------------------------------------- tables

def write_tables(out: Path, res: dict, data: dict) -> list[Path]:
    tdir = out / "tables"
    tdir.mkdir(parents=True, exist_ok=True)
    written = []
    qc = pd.DataFrame([{k: r.get(k) for k in ("sample_id", "group", "sample_type", "status", "reason", "depth",
                                              "read_count", "classified_share")} for r in res["records"]])
    qc = qc.rename(columns={"depth": "gated_depth"})
    qc.to_csv(tdir / "sample_qc.csv", index=False)
    written.append(tdir / "sample_qc.csv")
    if res["alpha_table"] is not None:
        res["alpha_table"][["sample_id", "group", "shannon", "gini_simpson", "observed_species"]].to_csv(
            tdir / "alpha_diversity.csv", index=False, float_format="%.10g")
        written.append(tdir / "alpha_diversity.csv")
    beta = res["beta"]
    if beta.get("status") == "tested":
        rows = [{"test": "global", "groups": ";".join(beta["global"]["groups"]), "permanova_q": None,
                 **{k: beta["global"][k] for k in ("permanova_f", "permanova_p", "permdisp_f", "permdisp_p",
                                                    "permdisp_negative_radicand", "verdict")}}]
        for p in beta["pairwise"]:
            rows.append({"test": "pairwise", "groups": ";".join(p["groups"]), "permanova_q": p.get("permanova_q"),
                         **{k: p[k] for k in ("permanova_f", "permanova_p", "permdisp_f", "permdisp_p",
                                              "permdisp_negative_radicand", "verdict")}})
        pd.DataFrame(rows).to_csv(tdir / "beta_tests.csv", index=False, float_format="%.10g")
        written.append(tdir / "beta_tests.csv")
        coords = res["coords"]
        pc = pd.DataFrame(coords[:, :2] if coords.shape[1] >= 2 else coords,
                          index=res["beta_ids"]).rename(columns=lambda i: f"PCo{i + 1}")
        pc.insert(0, "group", [next(r["group"] for r in res["records"] if r["sample_id"] == s) for s in pc.index])
        pc.index.name = "sample_id"
        pc.to_csv(tdir / "pcoa_coordinates.csv", float_format="%.10g")
        written.append(tdir / "pcoa_coordinates.csv")
    da = res["da"]
    if da.get("status") == "tested":
        pd.DataFrame(da["results"]).drop(columns=["higher_in"], errors="ignore").to_csv(
            tdir / "differential_abundance.csv", index=False, float_format="%.10g")
        written.append(tdir / "differential_abundance.csv")
        pd.DataFrame([{"group": g, "n_samples": da["n_samples"][g], "n_species": da["species_in_compared_samples"],
                       "zero_cells": da["zero_cells_by_group"][g], "zero_share": da["zero_share_by_group"][g]}
                      for g in da["groups"]]).to_csv(tdir / "clr_zero_share.csv", index=False, float_format="%.10g")
        written.append(tdir / "clr_zero_share.csv")
    comp = res.get("composition", {})
    if comp.get("status") == "described":
        long, gm = _composition_module().composition_tables(comp)
        long.to_csv(tdir / "composition_relative_abundance.csv", index=False, float_format="%.10g")
        gm.to_csv(tdir / "composition_group_mean.csv", index=False, float_format="%.10g")
        written += [tdir / "composition_relative_abundance.csv", tdir / "composition_group_mean.csv"]
    return written


# --------------------------------------------------------------------------- figures

DA_FIGURE_MAX = 40  # called species drawn in figures/differential_abundance.png (smallest q first)
PCOA_NOT_DRAWN = ("PCoA not drawn: all distances are 0 (every compared sample has the same composition), so "
                  "there is no axis to plot.")


def pcoa_not_drawn(res: dict) -> bool:
    return res["coords"] is not None and res["coords"].shape[1] == 0


def da_figure_rows(res: dict) -> tuple[list[dict], int]:
    """Called species drawn in the DA figure (smallest q first, at most DA_FIGURE_MAX) and how many
    more called species are left out."""
    called = [r for r in res["da"].get("results", []) if r.get("significant")]  # results are in (q, species) order
    return called[:DA_FIGURE_MAX], max(0, len(called) - DA_FIGURE_MAX)


def da_figure_note(res: dict) -> str | None:
    if res["da"].get("status") != "tested":
        return None
    drawn, rest = da_figure_rows(res)
    if not drawn:
        return (f"Differential-abundance figure not drawn: no species called at q < "
                f"{res['params']['q_threshold']:g}.")
    if rest:
        return (f"figures/differential_abundance.png shows the {len(drawn)} called species with the smallest q; "
                f"{rest} more called species are not drawn (every tested species is in "
                "tables/differential_abundance.csv).")
    return None


def _style():
    import importlib.util
    import sys

    name = "microbiome_cohort_stats_figstyle"
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, Path(__file__).resolve().parent / f"{name}.py")
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        spec.loader.exec_module(mod)
    return sys.modules[name]


def _composition_module():
    import sys

    return sys.modules["microbiome_cohort_stats_composition"]  # loaded by microbiome_cohort_stats.py


def write_figures(out: Path, res: dict) -> list[Path]:
    import matplotlib
    matplotlib.use("Agg")

    style = _style()
    fdir = out / "figures"
    fdir.mkdir(parents=True, exist_ok=True)
    # names are data, never mathtext: a '$' in a group, sample or species name must not be parsed
    with matplotlib.rc_context(style.RC):
        figs = build_figures(res)
        return [style.save(fig, fdir / name) for name, fig in figs.items()]


def build_figures(res: dict) -> dict:
    """{file name: matplotlib Figure} for this run, in the order they are written. Presentation only."""
    import matplotlib

    style = _style()
    with matplotlib.rc_context(style.RC):
        figs = {}
        t = res["alpha_table"]
        if t is not None and len(t):
            figs["alpha_by_group.png"] = _alpha_figure(res, style)
        if res["coords"] is not None and not pcoa_not_drawn(res):
            figs["pcoa.png"] = _pcoa_figure(res, style)
        drawn, rest = da_figure_rows(res) if res["da"].get("status") == "tested" else ([], 0)
        if drawn:
            figs["differential_abundance.png"] = _da_figure(res, style, drawn, rest)
        comp = res.get("composition", {})
        if comp.get("status") == "described":
            cm = _composition_module()
            figs["composition_by_sample.png"] = cm.figure_by_sample(comp, style)
            figs["composition_by_group.png"] = cm.figure_by_group(comp, style)
        return figs


def _group_tick(res: dict, g: str, n: int) -> str:
    return f"{g}\n(n={n})" if res["groups"][g]["status"] == "tested" else f"{g}\n(n={n}, not tested)"


def _alpha_figure(res: dict, style):
    t = res["alpha_table"]
    colours = style.group_colours(res["groups"])
    present = [g for g in sorted(res["groups"]) if (t["group"] == g).any()]
    width = max(9.0, 3.0 + 3 * (0.9 + 0.55 * len(present)))
    fig, body = style.new_figure(width, 3.6, "Alpha diversity by group",
                                 f"Rarefied to {res['alpha']['rarefaction_depth']:,} reads "
                                 f"(one draw, seed {res['params']['seed']}); box = median and quartiles, "
                                 "points = samples")
    axes = body.subplots(1, 3)
    rng = np.random.default_rng(res["params"]["seed"])  # fixed jitter: identical PNG bytes between runs
    for ax, (m, label) in zip(axes, [("shannon", "Shannon (ln)"), ("gini_simpson", "Gini-Simpson"),
                                     ("observed_species", "Observed species")]):
        vals = [t.loc[t["group"] == g, m].to_numpy(dtype=float) for g in present]
        bp = ax.boxplot(vals, showfliers=False, widths=0.55, patch_artist=True,
                        medianprops={"color": style.TEXT_COLOUR, "linewidth": 1.4},
                        whiskerprops={"color": "#7b8794"}, capprops={"color": "#7b8794"})
        for box, g in zip(bp["boxes"], present):
            box.set_facecolor(colours[g] + "33")
            box.set_edgecolor(colours[g])
        for i, (g, v) in enumerate(zip(present, vals), start=1):
            sc = ax.scatter(i + rng.uniform(-0.13, 0.13, len(v)), v, s=22, color=colours[g], edgecolor="white",
                            linewidth=0.6, zorder=3)
            sc.set_gid(f"group:{g}")
        ax.set_xticks(range(1, len(present) + 1))
        ax.set_xticklabels([_group_tick(res, g, len(v)) for g, v in zip(present, vals)])
        ax.set_title(label, fontsize=style.LABEL_SIZE, loc="left", color=style.TEXT_COLOUR)
        style.clean_axes(ax, grid_y=True)
    return fig


def _pcoa_figure(res: dict, style):
    coords = res["coords"]
    pc = res["beta"]["pcoa"]["percent_explained_axes_1_2"]
    x = coords[:, 0]
    y = coords[:, 1] if coords.shape[1] > 1 else np.zeros(len(x))
    group_of = {r["sample_id"]: r["group"] for r in res["records"]}
    labels = [group_of[s] for s in res["beta_ids"]]
    colours = style.group_colours(res["groups"])
    fig, body = style.new_figure(6.6, 4.8, "PCoA of Bray-Curtis distances",
                                 f"{len(labels)} compared samples; axes show % of positive eigenvalues")
    ax = body.subplots()
    ax.axhline(0, color=style.ZERO_LINE_COLOUR, linewidth=0.8, zorder=0)
    ax.axvline(0, color=style.ZERO_LINE_COLOUR, linewidth=0.8, zorder=0)
    for g in sorted(set(labels)):
        idx = [i for i, lab in enumerate(labels) if lab == g]
        sc = ax.scatter(x[idx], y[idx], label=f"{g} (n={len(idx)})", color=colours[g], s=60, edgecolor="white",
                        linewidth=0.9, zorder=3)
        sc.set_gid(f"group:{g}")
    if len(labels) <= 20:
        ax.set_aspect("equal", adjustable="datalim")
        _place_point_labels(fig, ax, list(res["beta_ids"]), x, y, style)
    ax.set_xlabel(f"PCo1 ({pc[0]:.1f}% of positive eigenvalues)" if pc else "PCo1")
    ax.set_ylabel(f"PCo2 ({pc[1]:.1f}% of positive eigenvalues)" if len(pc) > 1 else "PCo2")
    ax.set_aspect("equal", adjustable="datalim")
    style.clean_axes(ax)
    body.legend(loc="outside right upper", frameon=False, title="Group", alignment="left")
    return fig


# Label positions tried in turn (offset in points, alignment); the first that overlaps no placed label and no
# other marker is used. Deterministic: points are visited in sample_id order.
_LABEL_SLOTS = ((5, 4, "left", "bottom"), (5, -4, "left", "top"), (-5, 4, "right", "bottom"),
                (-5, -4, "right", "top"), (0, 7, "center", "bottom"), (0, -7, "center", "top"))


def _place_point_labels(fig, ax, ids: list[str], x, y, style, marker_pt: float = 4.5) -> None:
    fig.canvas.draw()  # settle the layout so display coordinates are final enough to test overlaps
    r = fig.canvas.get_renderer()
    pts = ax.transData.transform(np.column_stack([x, y]))
    rad = marker_pt * fig.dpi / 72
    placed = []

    def hits_marker(bb, i):
        for j, (px, py) in enumerate(pts):
            if j == i:
                continue
            cx, cy = min(max(px, bb.x0), bb.x1), min(max(py, bb.y0), bb.y1)
            if (cx - px) ** 2 + (cy - py) ** 2 < rad ** 2:
                return True
        return False

    for i in sorted(range(len(ids)), key=lambda k: ids[k]):
        chosen = None
        for dx, dy, ha, va in _LABEL_SLOTS:
            t = ax.annotate(ids[i], (x[i], y[i]), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va,
                            fontsize=6.5, color=style.SUBTLE_COLOUR)
            bb = t.get_window_extent(r)
            if not any(bb.overlaps(o) for o in placed) and not hits_marker(bb, i):
                chosen = (t, bb)
                break
            t.remove()
        if chosen is None:  # every slot taken: first slot, accepted overlap
            dx, dy, ha, va = _LABEL_SLOTS[0]
            t = ax.annotate(ids[i], (x[i], y[i]), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va,
                            fontsize=6.5, color=style.SUBTLE_COLOUR)
            chosen = (t, t.get_window_extent(r))
        placed.append(chosen[1])


def _da_figure(res: dict, style, drawn: list[dict], rest: int):
    from matplotlib.patches import Patch

    da = res["da"]
    a, b = da["groups"]
    colours = style.group_colours(res["groups"])
    rows = sorted(drawn, key=lambda r: (r[f"median_clr_{b}"] - r[f"median_clr_{a}"], r["species"]))
    diff = [r[f"median_clr_{b}"] - r[f"median_clr_{a}"] for r in rows]
    height = max(2.6, 0.24 * len(rows) + 1.6)
    sub = f"{a} vs {b}; bar = median CLR {b} minus median CLR {a}; colour = group with the higher CLR"
    if rest:
        sub += f"; {len(drawn)} with the smallest q drawn, {rest} more called species not drawn"
    fig, body = style.new_figure(7.4, height, f"Called species (q < {res['params']['q_threshold']:g})", sub)
    ax = body.subplots()
    for i, (r, d) in enumerate(zip(rows, diff)):
        g = r["higher_in"]
        if r["status"] == "called_presence_absence":
            bar = ax.barh(i, d, height=0.7, color="white", edgecolor=colours[g], hatch="///", linewidth=0.9)
        else:
            bar = ax.barh(i, d, height=0.7, color=colours[g], edgecolor="white", linewidth=0.6)
        bar.patches[0].set_gid(f"group:{g}" if r["status"] != "called_presence_absence" else None)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r["species"] for r in rows], fontsize=7.5, fontstyle="italic")
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.axvline(0, color=style.TEXT_COLOUR, linewidth=0.8)
    ax.set_xlabel(f"median CLR {b} minus median CLR {a}")
    style.clean_axes(ax)
    handles = [Patch(color=colours[g], label=f"higher CLR in {g}") for g in (a, b)]
    if any(r["status"] == "called_presence_absence" for r in rows):
        handles.append(Patch(facecolor="white", edgecolor="#52606d", hatch="///",
                             label="presence/absence call\n(zero-floor value,\nnot an effect size)"))
    body.legend(handles=handles, loc="outside right upper", frameon=False, alignment="left")
    return fig


# --------------------------------------------------------------------------- taxonomic composition text

COMP_TITLE = "Taxonomic composition"
COMP_DESCRIPTIVE = "Descriptive only. No statistical test is applied to this figure."
COMP_DENOMINATOR = {
    "bracken": ("Percentages are shares of reads classified to species, after removal of the Homo sapiens row. "
                "Unclassified reads are not shown."),
    "metaphlan": ("Percentages are MetaPhlAn relative abundances, renormalised to 100% over species rows. They "
                  "are not read shares."),
}
COMP_RELATIVE = "A species' share can rise because another falls. Shares are relative, not absolute amounts."
COMP_COVERAGE = ("Classified share differs between groups, so the bars cover different fractions of each group's "
                 "reads. See Classified share in the header.")


def composition_caveats(res: dict) -> list[str]:
    comp = res["composition"]
    out = [COMP_DESCRIPTIVE, COMP_DENOMINATOR.get(comp["kind"], COMP_DENOMINATOR["bracken"]), COMP_RELATIVE]
    if res.get("coverage_differs"):
        out.append(COMP_COVERAGE)
    return out


def composition_intro(res: dict) -> list[str]:
    comp = res["composition"]
    n, top, k = len(comp["per_sample"]), comp["top_n"], len(comp["species_shown"])
    how = ("A sample's bar shows each species' Bracken new_est_reads as a percent of the sample's summed "
           "new_est_reads, on unrarefied counts." if comp["kind"] == "bracken" else
           "A sample's bar shows its MetaPhlAn species values, renormalised to 100% over species rows.")
    if comp["other_included"]:
        shown = (f"The {top} species with the highest mean share across all passing samples have their own "
                 f"colour. The other {comp['n_species'] - k} are summed as Other species. {top} is a display "
                 "choice, not a scientific threshold.")
    else:
        shown = (f"All {k} species have their own colour (no more than {top}, the display choice), so there is "
                 "no Other species bar.")
    lines = [(f"Species-level relative abundance in the {n} passing samples. Controls and excluded samples are "
             f"left out. {how} {shown} A group bar is the mean of its samples' percentages (mean of proportions, "
             "not pooled reads).")]
    small = [g for g, v in comp["group_means"].items() if v["below_min"]]
    if small:
        lines.append("Below the minimum group size, described only and hatched in the group figure: "
                     + ", ".join(f"{g} (n={comp['group_means'][g]['n']})" for g in small) + ".")
    if comp["host_rows_removed"]:
        lines.append(f"A Homo sapiens row was removed in {comp['host_rows_removed']} sample(s) before the "
                     "percentages were computed.")
    if comp["dropped_no_reads"]:
        lines.append("Left out, no species reads: " + ", ".join(comp["dropped_no_reads"]) + ".")
    return lines


def composition_table(res: dict) -> tuple[list[str], list[list[str]]]:
    """Shown species (and Other) by mean percent: all passing samples, then each group."""
    comp = res["composition"]
    gm = comp["group_means"]

    def head(g):
        v = gm[g]
        return f"{g} (n={v['n']}, below minimum group size)" if v["below_min"] else f"{g} (n={v['n']})"

    headers = ["Species", (f"All passing samples (n={len(comp['per_sample'])})")] + [head(g) for g in gm]
    def pct(v: float) -> str:  # present but below the display precision is not shown as absent
        return "<0.1%" if 0 < v < 0.05 else f"{v:.1f}%"

    rows = [[sp, pct(comp["mean_all"][sp])] + [pct(gm[g]["percent"][sp]) for g in gm]
            for sp in comp["shown_matrix"].columns]
    return headers, rows


COMP_FIG_CAPTIONS = {
    "composition_by_sample.png": "Species-level composition per sample, grouped by group. Species beyond the top "
                                 "{top} (a display choice) are summed as Other species.",
    "composition_by_group.png": "Species-level composition per group: the mean of the per-sample percentages, not "
                                "pooled reads. A hatched bar marks a group below the minimum group size.",
}


def composition_markdown(res: dict) -> list[str]:
    comp = res["composition"]
    L = ["", f"## {COMP_TITLE}", ""]
    if comp.get("status") != "described":
        return L + [(f"Taxonomic composition: {comp['status']}.")]
    for line in composition_intro(res):
        L += [line, ""]
    L += [f"- {c}" for c in composition_caveats(res)] + [""]
    L += _md_table(*composition_table(res)) + [""]
    for name, cap in COMP_FIG_CAPTIONS.items():
        L += [(f"![{cap.format(top=comp['top_n'])}](figures/{name})"), ""]
    L.append("Every species per sample: tables/composition_relative_abundance.csv. Group means: "
             "tables/composition_group_mean.csv.")
    return L


# --------------------------------------------------------------------------- report.md

def header_items(res: dict, summary: dict, input_path: Path, sheet_path: Path, checksum: str,
                 datasets, is_demo: bool) -> dict[str, str]:
    if res["kind"] == "bracken":
        n_files = len(res["profiles"])
        inp = f"{input_path.name}/ (Bracken, {n_files} files) + {sheet_path.name}"
    else:
        inp = f"{input_path.name} (merged MetaPhlAn) + {sheet_path.name}"
    ds = datasets[0]
    prm = res["params"]
    if (is_demo or res.get("sheet_label")) and ds.version == "database not stated":
        db = "not applicable (synthetic counts; database not stated)"
    elif ds.version == "database not stated":
        db = "database not stated"
    elif res["kind"] == "metaphlan":
        db = f"{ds.version} (from the #mpa_v header line)"
    elif res.get("db_source") == "record":
        db = f"{ds.name}, version {ds.version} (from the profiling record)"
    else:
        db = f"{ds.name}, version {ds.version} (as stated by the user)"
    if res["kind"] == "bracken":
        gate = f"summed new_est_reads >= {prm['min_reads']:,} (adapted from Ferretti 2018, post-QC reads)"
    elif res["gated"]["gate_not_applied"]:
        gate = "read-depth gate not applied (no read_count in the sample sheet)"
    else:
        gate = f"read_count >= {prm['min_reads']:,} (adapted from Ferretti 2018, post-QC reads)"
    groups = ", ".join(f"{g} (n={v['n_passing']})" for g, v in res["groups"].items() if v["status"] == "tested")
    small = ", ".join(f"{g} (n={v['n_passing']})" for g, v in res["groups"].items() if v["status"] != "tested")
    items = {
        "Input": inp,
        "Input SHA-256": checksum,
        "Profiler database": db,
        "Samples": (f"{summary['samples_in_sheet']} in sheet · {summary['samples_passed']} passed · "
                    f"{summary['samples_excluded']} excluded · {summary['controls_total']} controls"),
        "Read-depth gate": gate,
        "Groups tested": (groups or "none") + (f"; insufficient evidence: {small}" if small else ""),
    }
    rec = res.get("profiler_record")
    if rec:
        tools = ", ".join(f"{k} {_stated(v)}" for k, v in sorted(rec["tools"].items())) or "tool versions not stated"
        params = ", ".join(f"{k} {_stated(v)}" for k, v in rec["parameters"].items()
                           if k in ("confidence", "bracken_threshold", "bracken_level", "read_length", "subsampling")) \
            or "settings not stated"
        dsets = ", ".join(f"{d['name']} ({d.get('version') or 'version not stated'})" for d in rec["datasets"]) \
            or "datasets not stated"
        if rec.get("foreign"):
            dsets += " (not used: record written by another skill)"
        ver = f"v{rec['version']}" if rec.get("version") not in (None, "") else "version not stated"
        items["Profiling record"] = (f"{rec['file']} ({rec.get('skill') or 'skill not stated'} "
                                     f"{ver}): {tools}; {params}; datasets: {dsets}")
        items["Classified share"] = share_range_text(res) or "not available for the passing samples"
    else:
        items["Classified share"] = NO_RECORD_TEXT
    if res.get("cohort_note"):
        items["Cohort note (stated by the user)"] = res["cohort_note"]
    if res.get("sheet_label"):
        items["Data label"] = f"{res['sheet_label']} (first line of {sheet_path.name})"
    if is_demo:
        items["Demo cohort"] = (
            "SYNTHETIC, illustrative communities, not from any person. Planted here: 3 differing species, "
            "centroid shift with equal spread, 1 low-depth sample (A07, 30,000 reads), 1 dirty negative control, "
            "1 group of 2. Unequal spread (PERMDISP abstention): see examples/unequal_spread/")
    return items


def _stated(v) -> str:
    return "not stated" if v is None or v == "" else str(v)


def _md_note(text: str) -> str:
    """Free text for one markdown line: newlines collapsed, raw HTML neutralised."""
    return " ".join(str(text).split()).replace("<", "&lt;").replace(">", "&gt;")


def _md_cell(c) -> str:
    """A markdown table cell: '|' escaped, newlines collapsed."""
    return " ".join(str(c).split()).replace("|", "\\|")


def sample_qc_table(res: dict) -> tuple[list[str], list[list[str]]]:
    """Sample QC headers and rows; a Classified share column when a profiling record was given."""
    with_share = bool(res.get("profiler_record"))
    headers = ["Sample", "Group", "Type", "Status", "Gated depth"] + (["Classified share"] if with_share else []) \
        + ["Reason"]
    rows = []
    for r in res["records"]:
        row = [r["sample_id"], r["group"], r["sample_type"], r["status"],
               f"{r['depth']:,}" if r["depth"] is not None else "-"]
        if with_share:
            row.append(f"{r['classified_share']:.1%}" if r.get("classified_share") is not None else "not in record")
        rows.append(row + [r["reason"] or "-"])
    return headers, rows


def _md_table(headers: list[str], rows: list[list[str]]) -> list[str]:
    out = ["| " + " | ".join(headers) + " |", "|" + "|".join("---" for _ in headers) + "|"]
    out += ["| " + " | ".join(_md_cell(c) for c in r) + " |" for r in rows]
    return out


def alpha_rows(res: dict) -> list[list[str]]:
    rows = []
    med = res["alpha"].get("group_medians", {})
    for g, v in res["groups"].items():
        if v["status"] != "tested":
            rows.append([g, v["n_passing"], "insufficient evidence", "insufficient evidence", "insufficient evidence"])
        elif g in med:
            m = med[g]
            rows.append([g, m["n"], _fmt(m["shannon"]), _fmt(m["gini_simpson"]), _fmt(m["observed_species"], 1)])
    return rows


def beta_rows(res: dict) -> list[list[str]]:
    b = res["beta"]
    if b.get("status") != "tested":
        return []
    g = b["global"]
    rows = [["Global", ", ".join(g["groups"]), _fmt(g["permanova_f"]), _p(g["permanova_p"]), "-",
             _fmt(g["permdisp_f"]), _p(g["permdisp_p"]), g["verdict"]]]
    for p in b["pairwise"]:
        rows.append(["Pairwise", " vs ".join(p["groups"]), _fmt(p["permanova_f"]), _p(p["permanova_p"]),
                     _p(p.get("permanova_q")), _fmt(p["permdisp_f"]), _p(p["permdisp_p"]), p["verdict"]])
    return rows


ZERO_FLOOR_MARK = "†"
ZERO_FLOOR_NOTE = (f"{ZERO_FLOOR_MARK} Zero-floor value. The species was observed in at most half the samples of "
                   "that group, so its median CLR is the pseudocount over the sample's geometric mean, or is pulled "
                   "towards it. It is not an abundance. For a presence/absence call, the gap between the two medians "
                   "is not an effect size.")


def at_zero_floor(r: dict, g: str, n: int) -> bool:
    """The group's median CLR is a zero-floor value: observed in at most half its samples."""
    return r[f"n_observed_{g}"] <= n / 2


def da_rows(res: dict, only_significant: bool = True) -> tuple[list[str], list[list[str]]]:
    """DA table rows. only_significant: species with q below the threshold (called AND zero-guard
    abstentions), in q order; otherwise every tested species."""
    da = res["da"]
    a, b = da["groups"]
    headers = ["Species", "Prevalence", f"Observed {a}", f"Observed {b}", f"Median CLR {a}", f"Median CLR {b}",
               "Test", "p", "q", "Result"]
    rows = []
    for r in da["results"]:
        if only_significant and not r["q_value"] < res["params"]["q_threshold"]:
            continue
        method = "exact" if r["method"] == "exact" else "normal approx., continuity-corrected"
        mark = {g: f" {ZERO_FLOOR_MARK}" if at_zero_floor(r, g, da["n_samples"][g]) else "" for g in (a, b)}
        rows.append([r["species"], f"{r['prevalence']:.0%}", f"{r[f'n_observed_{a}']}/{da['n_samples'][a]}",
                     f"{r[f'n_observed_{b}']}/{da['n_samples'][b]}", _fmt(r[f"median_clr_{a}"]) + mark[a],
                     _fmt(r[f"median_clr_{b}"]) + mark[b], f"Wilcoxon ({method})", _p(r["p_value"]),
                     _p(r["q_value"]), r["result"]])
    return headers, rows


def rarefaction_depth_text(res: dict) -> str:
    return (f"Rarefaction depth = the smallest depth over all {len(res['alpha_table'])} passing samples"
            + (", including groups left out of the tests." if any(
                v["status"] != "tested" and v["n_passing"] for v in res["groups"].values()) else "."))


def beta_notes(res: dict, summary: dict) -> list[str]:
    """Notes under the beta table (pairwise note, per-pair abstention, PERMDISP settings)."""
    b, prm = res["beta"], res["params"]
    notes = []
    if b.get("pairwise_note"):
        notes.append(b["pairwise_note"].capitalize() + ".")
    if len(res["tested"]) > 2:
        notes.append("Each pairwise test runs its own PERMANOVA and PERMDISP and abstains on its own when its "
                     f"PERMDISP p < {prm['permdisp_abstain_p']:g}; BH across pairs.")
    notes.append("PERMDISP: distance to the spatial median, vegan betadisper defaults. Negative-eigenvalue axes "
                 f"subtracted, no sqrt or additive constant. Small-sample bias adjustment off ({PROPOSED}). "
                 f"{summary['permdisp_negative_radicand']} distance(s) set to 0 (negative radicand). "
                 f"{prm['permutations']} permutations each, seed {prm['seed']}.")
    return notes


def da_intro_text(res: dict) -> str:
    da, prm = res["da"], res["params"]
    k = zero_guard_k_text(res)
    return (f"{da['species_tested']} species tested, with prevalence > {_pct(prm['min_prevalence_strict'])} of the "
            f"{sum(da['n_samples'].values())} compared samples. CLR over the {da['species_in_compared_samples']} "
            f"species seen in them, pseudocount {prm['clr_pseudocount']:g}, unrarefied counts. "
            f"{da['species_q_below_threshold']} with q < {prm['q_threshold']:g} (BH over all tested species). "
            f"{len(da['significant'])} called: {da['n_called_clr_shift']} observed in both groups, "
            f"{da['n_called_presence_absence']} presence/absence. {len(da['abstained_zero_guard'])} insufficient "
            f"evidence (difference rests on zeros). Zero guard{': ' + k if k else ''}; {PROPOSED} (rule in "
            f"{DEFAULTS_TITLE}). {zero_share_text(da)}")


def methods_items(res: dict) -> list[str]:
    prm = res["params"]
    return [NO_AI_LINE,
            f"Read-depth gate {prm['min_reads']:,} reads (adapted from Ferretti et al. 2018), minimum group size "
            f"{prm['min_group_size']} ({PROPOSED})",
            f"Rarefaction: one draw without replacement, seed {prm['seed']} (Weiss et al. 2017), to the smallest "
            "depth over all passing samples",
            "Beta diversity: Bray-Curtis. PCoA by eigendecomposition of the Gower-centred matrix, negative "
            "eigenvalues reported, no Lingoes/Cailliez correction",
            "PERMANOVA (Anderson 2001) and PERMDISP (Anderson 2006), vegan betadisper defaults, spatial median, "
            f"{prm['permutations']} permutations each, seed {prm['seed']}",
            f"PERMDISP p < {prm['permdisp_abstain_p']:g} gives \"insufficient evidence\". Conservative team rule "
            "(basis: Anderson & Walsh 2013)",
            "Differential abundance: simplified CLR over the species seen in at least one compared sample, then "
            "Wilcoxon rank-sum (scipy mannwhitneyu, method recorded per test) and Benjamini & Hochberg 1995",
            "CLR rationale: Gloor et al. 2017. Related to ALDEx2 (Fernandes et al. 2014), not ALDEx2",
            f"Prevalence filter: > {_pct(prm['min_prevalence_strict'])} of compared samples, strict (MaAsLin2 "
            "default)",
            f"Differential abundance zero guard: team rule from the first real run, 5 Dec 2026 ({PROPOSED}). Rule "
            f"and this run's k in {DEFAULTS_TITLE}. A called species never observed in the other group is labelled "
            "presence/absence",
            f"Classified-share coverage warning: group medians {prm['coverage_gap_pp']:g} or more percentage points "
            f"apart ({PROPOSED}). Needs --profiler-record",
            f"Negative-control failure limit: not yet set. Placeholder rule ({PROPOSED}): any classified reads, a "
            "prompt to look",
            f"Taxonomic composition: descriptive, no test. Per-sample percentages on unrarefied counts; group bar "
            f"= mean of per-sample percentages. Top {res.get('composition', {}).get('top_n', 10)} species shown "
            "is a display choice, not a threshold",
            METHOD_LIMITS_POINTER]


def defaults_groups(res: dict) -> tuple[list[dict], list[dict]]:
    """(open items, items with a stated basis) from res["defaults_awaiting_signoff"]."""
    items = res.get("defaults_awaiting_signoff", [])
    return [d for d in items if not d["basis"]], [d for d in items if d["basis"]]


def defaults_item_text(d: dict) -> tuple[str, str]:
    """(name, rest) for one sign-off item; rest = value, plus the basis when there is one."""
    return d["name"], d["value"] + (f"; basis: {d['basis']}" if d["basis"] else "")


def defaults_markdown(res: dict) -> list[str]:
    open_items, with_basis = defaults_groups(res)
    L = [f"## {DEFAULTS_TITLE}", "", DEFAULTS_INTRO, ""]
    L += [f"- **{n}**: {v}" for n, v in map(defaults_item_text, open_items)]
    if with_basis:
        L += ["", f"### {DEFAULTS_BASIS_TITLE}", ""]
        L += [f"- **{n}**: {v}" for n, v in map(defaults_item_text, with_basis)]
    return L


def render_markdown(res: dict, summary: dict, items: dict, is_demo: bool,
                    version: str, db_name: str | None = None) -> str:
    from datetime import datetime, timezone

    prm = res["params"]
    L = [f"# {TITLE}", "", (f"**Date**: {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}"),
         f"**Skill**: {SKILL_NAME} v{version}"]
    L += [f"**{k}**: {_md_note(v) if k.startswith('Cohort note') else v}" for k, v in items.items()]
    L += ["", "## Sample QC", ""]
    L += _md_table(*sample_qc_table(res))
    if res["gated"]["profile_only"]:
        L += ["", "Profiles with no sample-sheet row (not analysed): " + ", ".join(res["gated"]["profile_only"])]

    L += ["", "## Negative controls", ""]
    if not summary["negative_controls_provided"]:
        L.append("Negative controls not provided; contamination not assessed.")
    else:
        L.append(nc_section_text())
        L.append("")
        L += _md_table(["Control", "Flagged", "Reads", "Top species"],
                       [[nc["sample_id"], "yes" if not nc["passed"] else "no", nc_reads_text(res, nc),
                         nc["top_species"]] for nc in res["controls"]])

    L += composition_markdown(res)

    # alpha
    a = res["alpha"]
    if res["kind"] == "metaphlan":
        L += ["", "## Alpha diversity", "", ("Alpha diversity: not assessed (MetaPhlAn percentages are not read "
              "counts and cannot be rarefied; v0.1).")]
    elif "rarefaction_depth" in a:
        L += ["", f"## Alpha diversity (rarefied to {a['rarefaction_depth']:,} reads, one draw, seed {prm['seed']}; "
              "Gini-Simpson = 1 − Σp²)", "", rarefaction_depth_text(res), ""]
        L += _md_table(["Group", "n", "Shannon (median)", "Gini-Simpson (median)", "Observed (median)"], alpha_rows(res))
        L.append("")
        if a.get("status") == "tested":
            t0 = a["tests"][0]
            how = ("Wilcoxon rank-sum" if t0["test"].startswith("Wilcoxon") else
                   "Kruskal-Wallis (scipy chi-square approximation, rough at about 5 per group)")

            def _m(t):
                if not t["test"].startswith("Wilcoxon"):
                    return ""
                return " (exact)" if t["method"] == "exact" else " (normal approx., continuity-corrected)"

            L.append(f"{how}, groups {', '.join(a['groups_tested'])}, BH over 3 metrics: " + " · ".join(
                f"{t['metric'].replace('_', '-')} p {_p(t['p_value'])}{_m(t)}, q {_p(t['q_value'])}"
                for t in a["tests"]))
            ceiling = observed_ceiling_note(res)
            if ceiling:
                L += ["", ceiling]
            if a.get("dispersion_differs"):
                L += ["", f"> **Spread caveat**: {spread_caveat(a)}"]
        else:
            L.append(f"Alpha diversity group test: {a['status']}.")
    else:
        L += ["", "## Alpha diversity", "", (f"Alpha diversity: {a['status']}.")]

    # beta
    b = res["beta"]
    L += [""]
    if b.get("status") == "tested":
        pc = b["pcoa"]
        axes = " / ".join(f"{v:.1f}%" for v in pc["percent_explained_axes_1_2"]) or "none (all distances 0)"
        L += [(f"## Beta diversity (Bray-Curtis; PCoA axes 1-2: {axes} of positive eigenvalues; "
              f"{pc['n_negative_eigenvalues']} negative eigenvalues)"), ""]
        L += _md_table(["Test", "Groups", "PERMANOVA pseudo-F", (f"p ({prm['permutations']} perm.)"), "BH q",
                        "PERMDISP F", "PERMDISP p (spatial median)", "Verdict"], beta_rows(res))
        L.append("")
        L += beta_notes(res, summary)
        if pcoa_not_drawn(res):
            L += ["", PCOA_NOT_DRAWN]
    else:
        L += ["## Beta diversity", "", (f"Beta diversity (PERMANOVA, PERMDISP; {prm['permutations']} permutations, "
              f"seed {prm['seed']}, spatial median): {b['status']}.")]

    # differential abundance
    da = res["da"]
    L += [""]
    if da.get("status") == "tested":
        ga, gb = da["groups"]
        L += [f"## Differential abundance ({ga} vs {gb}; simplified CLR + Wilcoxon + BH, q < {prm['q_threshold']:g})",
              "", da_intro_text(res), ""]
        if da.get("dispersion_differs"):
            L += [f"> **Spread caveat**: {spread_caveat(da)}", ""]
        if da.get("all_significant_same_direction"):
            L += [same_direction_note(res), ""]
        headers, rows = da_rows(res)
        if rows:
            L += _md_table(headers, rows)
            if any(ZERO_FLOOR_MARK in c for r in rows for c in r[4:6]):
                L += ["", ZERO_FLOOR_NOTE]
        else:
            L.append(f"No species reached q < {prm['q_threshold']:g}.")
        L += ["", "All tested species with observed counts, p, q and status: tables/differential_abundance.csv."]
        if da_figure_note(res):
            L += ["", da_figure_note(res)]
    else:
        L += ["## Differential abundance", "", (f"Differential abundance: {da['status']}.")]

    L += ["", "## Methods and settings", ""] + [f"- {x}" for x in methods_items(res)]
    L += [""] + defaults_markdown(res)
    lim = limitations(res, is_demo, db_name)
    if lim:
        L += ["", "## Limitations", ""] + [f"- {x}" for x in lim]
    missing = not_assessed(res, summary)
    if missing:
        L += ["", "## Not assessed", ""] + [f"- {x}" for x in missing]
    return "\n".join(L) + "\n" + generate_report_footer()


# --------------------------------------------------------------------------- report.html
#
# Built on HtmlReportBuilder (shell, base CSS, disclaimer top and bottom, footer) with this skill's own
# CSS (extra_css) and markup/JS (add_raw_html). Self-contained: no external request, figures embedded as
# data URIs, inline vanilla JS for sorting / filtering / pagination. Without JS, and when printing, every
# table row is visible. Every number and status shown is taken from the same `res` / `summary` values
# that feed report.md and result.json.

PAGE_MIN_ROWS = 10  # tables with more rows than this are paginated client-side
HTML_SECTIONS = [("overview", "Overview"), ("sample-qc", "Sample QC"), ("composition", "Composition"),
                 ("alpha", "Alpha"), ("beta", "Beta"),
                 ("differential-abundance", "Differential abundance"), ("methods", "Methods"),
                 ("defaults", "Sign-off"), ("limitations", "Limitations"), ("not-assessed", "Not assessed"),
                 ("reproducibility", "Reproducibility")]
PD_TITLE = "working default chosen by the team, not a published threshold; listed in Defaults awaiting sign-off"

# badge tone per status word: ok = passed, bad = excluded, warn = flagged / warning,
# na = insufficient evidence / not assessed / neutral, sig = significant (accent)
_TONE = {"passed": "ok", "excluded": "bad", "flagged": "warn", "warning": "warn", "caveat": "warn",
         "control": "na", "not flagged": "na", "insufficient evidence": "na", "not assessed": "na",
         "not evaluated": "na", "significant": "sig"}

_HTML_CSS = r"""
:root {
  --m-bg:#f3f6fb; --m-surface:#ffffff; --m-text:#0f172a; --m-muted:#475569; --m-border:#d6deea;
  --m-band:#0b3d4a; --m-band-2:#24135f; --m-band-k:#a5f3fc;
  --m-nav:rgba(255,255,255,.94); --m-link:#0f5f73; --m-active-bg:#0b3d4a; --m-active:#ffffff;
  --m-th:#e6edf7; --m-th-text:#1e293b; --m-hover:#eef4ff;
  --m-ok-bg:#dcfce7; --m-ok:#166534; --m-ok-strong:#15803d;
  --m-bad-bg:#fee2e2; --m-bad:#991b1b; --m-bad-strong:#b91c1c;
  --m-warn-bg:#fef3c7; --m-warn:#92400e; --m-warn-strong:#b45309; --m-warn-panel:#fffbeb; --m-warn-edge:#d97706;
  --m-na-bg:#e2e8f0; --m-na:#334155; --m-na-strong:#475569;
  --m-sig-bg:#ede9fe; --m-sig:#5b21b6; --m-sig-strong:#6d28d9;
  --m-teal:#0f766e; --m-sky:#0369a1; --m-pink:#be185d;
  --m-pd:#9a3412; --m-pd-bg:#fff7ed;
  --m-disc-bg:#fff7ed; --m-disc:#7c2d12; --m-disc-border:#fdba74;
  --cb-bg:var(--m-bg); --cb-surface:var(--m-surface); --cb-text:var(--m-text);
  --cb-text-secondary:var(--m-muted); --cb-border:var(--m-border);
}
@media (prefers-color-scheme: dark) {
  :root {
    --m-bg:#0b1120; --m-surface:#111a2e; --m-text:#e5e9f0; --m-muted:#a9b4c6; --m-border:#2a3652;
    --m-nav:rgba(17,26,46,.94); --m-link:#7dd3fc; --m-active-bg:#5eead4; --m-active:#0b1120;
    --m-th:#1a2540; --m-th-text:#e5e9f0; --m-hover:#18233b;
    --m-ok-bg:#14532d; --m-ok:#dcfce7; --m-ok-strong:#4ade80;
    --m-bad-bg:#7f1d1d; --m-bad:#fee2e2; --m-bad-strong:#f87171;
    --m-warn-bg:#78350f; --m-warn:#fef3c7; --m-warn-strong:#fbbf24; --m-warn-panel:#271c08; --m-warn-edge:#f59e0b;
    --m-na-bg:#334155; --m-na:#e2e8f0; --m-na-strong:#a5b4c8;
    --m-sig-bg:#4c1d95; --m-sig:#ede9fe; --m-sig-strong:#c4b5fd;
    --m-teal:#5eead4; --m-sky:#7dd3fc; --m-pink:#f9a8d4;
    --m-pd:#fdba74; --m-pd-bg:#2b1a0d;
    --m-disc-bg:#2b1a0d; --m-disc:#fed7aa; --m-disc-border:#9a3412;
  }
}
body { max-width:1200px; padding:20px 24px 48px; background:var(--m-bg); color:var(--m-text); }
h2 { color:var(--m-text); } h3 { color:var(--m-text); font-size:1.05em; }
a { color:var(--m-link); }
.report-header { background:var(--m-band); border-radius:16px 16px 0 0; margin:0; padding:26px 32px 14px; }
.report-header .header-logo { opacity:.10; }
.report-header .subtitle { opacity:1; color:var(--m-band-k); font-weight:600; letter-spacing:.02em; }
.mcs-band { position:relative; overflow:hidden; background:var(--m-band); color:#ffffff;
  border-radius:0 0 16px 16px; padding:6px 32px 26px; margin:0 0 14px;
  display:grid; grid-template-columns:repeat(auto-fit,minmax(260px,1fr)); gap:10px 28px; }
.mcs-band::after { content:""; position:absolute; left:0; right:0; bottom:0; height:6px;
  background:linear-gradient(90deg,#14b8a6,#6d28d9 50%,#f59e0b); }
.mcs-band .k { display:block; font-size:.72em; font-weight:700; text-transform:uppercase; letter-spacing:.09em;
  color:var(--m-band-k); }
.mcs-band .v { display:block; font-weight:600; overflow-wrap:anywhere; }
.mcs-nav { position:sticky; top:0; z-index:20; display:flex; flex-wrap:wrap; gap:4px; padding:7px;
  margin:0 0 14px; background:var(--m-nav); border:1px solid var(--m-border); border-radius:12px;
  box-shadow:0 4px 14px rgba(15,23,42,.08); }
.mcs-nav a { color:var(--m-link); text-decoration:none; font-weight:650; font-size:.86em; padding:6px 12px;
  border-radius:999px; transition:background .15s, color .15s; }
.mcs-nav a:hover, .mcs-nav a:focus-visible { background:var(--m-th); }
.mcs-nav a.active { background:var(--m-active-bg); color:var(--m-active); }
.disclaimer { background:var(--m-disc-bg); color:var(--m-disc); border:1px solid var(--m-disc-border);
  border-radius:10px; padding:8px 14px; font-size:.85em; }
.mcs-sec { background:var(--m-surface); border:1px solid var(--m-border); border-radius:14px;
  padding:4px 24px 20px; margin:0 0 18px; scroll-margin-top:72px; --bar:var(--m-teal); }
.mcs-sec > h2 { display:flex; align-items:center; gap:10px; font-size:1.35em; margin:18px 0 10px; }
.mcs-sec > h2::before { content:""; flex:none; width:7px; height:1.15em; border-radius:4px; background:var(--bar); }
#alpha { --bar:var(--m-sky); } #beta { --bar:var(--m-sig-strong); } #differential-abundance { --bar:var(--m-pink); }
#limitations { --bar:var(--m-warn-edge); } #not-assessed, #methods { --bar:var(--m-na-strong); }
#defaults { --bar:var(--m-pd); }
ul.mcs-list { list-style:none; padding:0; margin:0; }
ul.mcs-list li { display:flex; gap:12px; align-items:baseline; padding:7px 0; border-top:1px dashed var(--m-border); }
ul.mcs-list li:first-child { border-top:none; }
ul.mcs-list li > .mb { flex:none; min-width:7.5em; text-align:center; }
.mb { display:inline-block; padding:1px 10px; border-radius:999px; font-size:.72em; font-weight:750; line-height:1.7;
  letter-spacing:.05em; text-transform:uppercase; white-space:nowrap; vertical-align:baseline; }
.mb-ok { background:var(--m-ok-bg); color:var(--m-ok); } .mb-bad { background:var(--m-bad-bg); color:var(--m-bad); }
.mb-warn { background:var(--m-warn-bg); color:var(--m-warn); } .mb-na { background:var(--m-na-bg); color:var(--m-na); }
.mb-sig { background:var(--m-sig-bg); color:var(--m-sig); }
.mb-pd { background:var(--m-pd-bg); color:var(--m-pd); border:1px solid currentColor; text-transform:none;
  letter-spacing:.01em; }
.mcs-legend { font-size:.85em; color:var(--m-muted); margin:6px 0 14px; }
.mcs-cards { display:grid; grid-template-columns:repeat(4,minmax(0,1fr)); gap:14px; margin:8px 0 18px; }
.mcs-card { background:var(--m-surface); border:1px solid var(--m-border); border-top:6px solid var(--tone);
  border-radius:12px; padding:14px 16px 12px; transition:transform .15s, box-shadow .15s; }
.mcs-card:hover { transform:translateY(-2px); box-shadow:0 8px 18px rgba(15,23,42,.10); }
.mcs-card .count { display:block; font-size:2.3em; font-weight:800; line-height:1.1; color:var(--tone);
  font-variant-numeric:tabular-nums; }
.mcs-card .count.text { font-size:1.15em; line-height:1.3; padding:6px 0 4px; }
.mcs-card .label { display:block; margin-top:4px; font-size:.76em; font-weight:750; text-transform:uppercase;
  letter-spacing:.07em; color:var(--m-muted); }
.mcs-card .sub { list-style:none; margin:8px 0 0; padding:8px 0 0; border-top:1px solid var(--m-border);
  font-size:.82em; color:var(--m-muted); }
.mcs-card .sub b { color:var(--m-text); font-variant-numeric:tabular-nums; }
.tone-ok { --tone:var(--m-ok-strong); } .tone-bad { --tone:var(--m-bad-strong); } .tone-warn { --tone:var(--m-warn-strong); }
.tone-na { --tone:var(--m-na-strong); } .tone-sig { --tone:var(--m-sig-strong); } .tone-teal { --tone:var(--m-teal); }
dl.mcs-meta { display:grid; grid-template-columns:max-content 1fr; gap:6px 18px; margin:10px 0; font-size:.92em; }
dl.mcs-meta dt { font-weight:700; color:var(--m-muted); } dl.mcs-meta dd { margin:0; overflow-wrap:anywhere; }
.mcs-tablebox { margin:14px 0; }
.table-wrap { border:1px solid var(--m-border); border-radius:10px; overflow-x:auto; margin:0; }
.mcs-tablebox table { margin:0; font-size:.86em; }
.mcs-tablebox th, .mcs-tablebox td { padding:7px 9px; }
th { background:var(--m-th); color:var(--m-th-text); border-bottom:2px solid var(--m-border); padding:9px 12px;
  vertical-align:bottom; }
td { padding:7px 12px; border-bottom:1px solid var(--m-border); vertical-align:top; }
tr:nth-child(even) { background:transparent; } tbody tr:hover { background:var(--m-hover); }
td.num { text-align:right; white-space:nowrap; font-variant-numeric:tabular-nums; }
td.sp { font-style:italic; min-width:10em; }
td.nw { white-space:nowrap; } td.w10 { min-width:6.5em; } td.res { min-width:260px; }
tr.is-sig td:first-child { box-shadow:inset 5px 0 0 var(--m-sig-strong); }
tr.is-ie td:first-child { box-shadow:inset 5px 0 0 var(--m-na-strong); }
td .quiet { color:var(--m-muted); }
th.sortable { cursor:pointer; user-select:none; }
th.sortable::after { content:"\2195"; margin-left:6px; opacity:.45; font-size:.85em; }
th[aria-sort="ascending"]::after { content:"\2191"; opacity:1; } th[aria-sort="descending"]::after { content:"\2193"; opacity:1; }
.mcs-tools, .mcs-pager { display:flex; flex-wrap:wrap; align-items:center; gap:10px 18px; margin:10px 0; font-size:.88em; }
.mcs-tools[hidden], .mcs-pager[hidden] { display:none; }
.mcs-tools input[type="search"], .mcs-tools select { font:inherit; padding:6px 10px; border:1px solid var(--m-border);
  border-radius:8px; background:var(--m-surface); color:var(--m-text); }
.mcs-tools input[type="search"] { min-width:260px; }
.mcs-btn { font:inherit; font-weight:650; padding:6px 14px; border-radius:8px; border:1px solid var(--m-teal);
  background:var(--m-surface); color:var(--m-link); cursor:pointer; transition:background .15s; }
.mcs-btn:hover:not(:disabled) { background:var(--m-th); } .mcs-btn:disabled { opacity:.45; cursor:default; }
.mcs-range { color:var(--m-muted); font-variant-numeric:tabular-nums; }
.mcs-callout { background:var(--m-warn-panel); border-left:6px solid var(--m-warn-edge); border-radius:10px;
  padding:10px 16px; margin:12px 0; }
figure.mcs-fig { margin:18px 0; background:#ffffff; border:1px solid var(--m-border); border-radius:12px; padding:14px; }
figure.mcs-fig img { display:block; max-width:100%; height:auto; margin:0 auto; }
figure.mcs-fig figcaption { color:#334155; font-size:.86em; margin-top:10px; text-align:center; }
.mcs-figscroll { max-height:780px; overflow:auto; }
.mcs-na { display:grid; gap:0; background:var(--m-hover); border:1px solid var(--m-border); border-radius:12px; padding:6px 16px; }
code { background:var(--m-th); border-radius:5px; padding:1px 5px; font-size:.9em; }
.report-footer .footer-brand { color:var(--m-teal); }
@media (max-width: 900px) { .mcs-cards { grid-template-columns:repeat(2,minmax(0,1fr)); } }
@media (max-width: 640px) {
  body { padding:10px; } dl.mcs-meta { grid-template-columns:1fr; }
  .mcs-tools input[type="search"] { min-width:0; width:100%; } .mcs-sec { padding:4px 14px 14px; }
}
@media print {
  body { background:#ffffff; color:#000000; max-width:none; padding:0; }
  .mcs-nav, .mcs-tools, .mcs-pager { display:none !important; }
  tbody tr[hidden] { display: table-row !important; }
  .mcs-figscroll { max-height:none; overflow:visible; }
  .mcs-sec { border:none; padding:0; }
  .report-header, .mcs-band, .mb, .mcs-card {
    -webkit-print-color-adjust:exact; print-color-adjust:exact; }
}
"""

_HTML_JS = r"""<script>
(function () {
  "use strict";
  function num(s) {
    var t = s.replace(/,/g, "").replace(/%$/, "");
    return /^[-+]?(\d+\.?\d*|\.\d+)(e[-+]?\d+)?$/i.test(t) ? parseFloat(t) : null;
  }
  function missing(s) { return s === "" || s === "-"; }
  function setup(box) {
    var table = box.querySelector("table"), tbody = table.tBodies[0];
    var rows = Array.prototype.slice.call(tbody.rows);
    rows.forEach(function (r, i) { r.setAttribute("data-i", i); });
    var paged = box.getAttribute("data-paged") === "1";
    var st = { page: 0, size: 10, q: "", sig: false, col: -1, dir: 1 };
    var tools = box.querySelector(".mcs-tools"), pager = box.querySelector(".mcs-pager");
    var prev = box.querySelector(".mcs-prev"), next = box.querySelector(".mcs-next");
    var range = box.querySelector(".mcs-range"), filter = box.querySelector(".mcs-filter");
    var size = box.querySelector(".mcs-size"), sig = box.querySelector(".mcs-sig");
    var ths = table.tHead.rows[0].cells;
    function text(r, i) { return r.cells[i] ? r.cells[i].textContent.trim() : ""; }
    function render() {
      if (!paged) return;
      var vis = rows.filter(function (r) {
        return (!st.sig || r.classList.contains("is-sig")) &&
               (!st.q || r.textContent.toLowerCase().indexOf(st.q) !== -1);
      });
      var n = vis.length, per = st.size > 0 ? st.size : Math.max(n, 1);
      var pages = Math.max(1, Math.ceil(n / per));
      if (st.page > pages - 1) st.page = pages - 1;
      var start = st.page * per, end = Math.min(start + per, n);
      rows.forEach(function (r) { r.hidden = true; });
      for (var k = start; k < end; k++) vis[k].hidden = false;
      range.textContent = n ? "rows " + (start + 1) + "–" + end + " of " + n +
        (n < rows.length ? " (filtered from " + rows.length + ")" : "") : "no rows match (of " + rows.length + ")";
      prev.disabled = st.page === 0;
      next.disabled = st.page >= pages - 1;
    }
    function sortBy(i) {
      st.dir = st.col === i ? -st.dir : 1;
      st.col = i;
      rows.sort(function (a, b) {
        var x = text(a, i), y = text(b, i), c;
        if (missing(x) !== missing(y)) return missing(x) ? 1 : -1;
        var nx = num(x), ny = num(y);
        if (nx !== null && ny !== null) c = (nx - ny) * st.dir;
        else if (nx !== null || ny !== null) c = nx !== null ? -1 : 1;
        else c = x.localeCompare(y) * st.dir;
        return c || (a.getAttribute("data-i") - b.getAttribute("data-i"));
      });
      rows.forEach(function (r) { tbody.appendChild(r); });
      Array.prototype.forEach.call(ths, function (th, j) {
        th.setAttribute("aria-sort", j === i ? (st.dir > 0 ? "ascending" : "descending") : "none");
      });
      st.page = 0;
      render();
    }
    Array.prototype.forEach.call(ths, function (th, i) {
      th.classList.add("sortable");
      th.tabIndex = 0;
      th.title = "Sort by this column";
      th.setAttribute("aria-sort", "none");
      th.addEventListener("click", function () { sortBy(i); });
      th.addEventListener("keydown", function (e) {
        if (e.key === "Enter" || e.key === " ") { e.preventDefault(); sortBy(i); }
      });
    });
    if (!paged) return;
    tools.hidden = false;
    pager.hidden = false;
    filter.addEventListener("input", function () { st.q = filter.value.trim().toLowerCase(); st.page = 0; render(); });
    size.addEventListener("change", function () { st.size = parseInt(size.value, 10); st.page = 0; render(); });
    if (sig) sig.addEventListener("change", function () { st.sig = sig.checked; st.page = 0; render(); });
    prev.addEventListener("click", function () { st.page -= 1; render(); });
    next.addEventListener("click", function () { st.page += 1; render(); });
    render();
  }
  Array.prototype.forEach.call(document.querySelectorAll(".mcs-tablebox"), setup);
  var links = document.querySelectorAll(".mcs-nav a"), byId = {};
  Array.prototype.forEach.call(links, function (a) { byId[a.getAttribute("href").slice(1)] = a; });
  if ("IntersectionObserver" in window) {
    var io = new IntersectionObserver(function (entries) {
      entries.forEach(function (e) {
        if (!e.isIntersecting || !byId[e.target.id]) return;
        Array.prototype.forEach.call(links, function (l) { l.classList.remove("active"); });
        byId[e.target.id].classList.add("active");
      });
    }, { rootMargin: "-15% 0px -75% 0px" });
    Array.prototype.forEach.call(document.querySelectorAll("section.mcs-sec"), function (s) { io.observe(s); });
  }
})();
</script>"""


class _Raw(str):
    """A table cell that is already HTML (escaped by the caller)."""


def _e(x) -> str:
    return html.escape(str(x))


def _pd_badge() -> str:
    return f'<span class="mb mb-pd" title="{_e(PD_TITLE)}">{PROPOSED}</span>'


def _rich(text) -> str:
    """Escaped text with every "proposed default" shown as a badge (the words stay verbatim)."""
    return _e(text).replace(PROPOSED, _pd_badge())


def _badge(word: str, tone: str | None = None) -> str:
    return f'<span class="mb mb-{tone or _TONE.get(word.lower(), "na")}">{_e(word)}</span>'


def _status_html(text: str) -> str:
    """A status string with its leading status word as a badge; the rest of the text is kept verbatim."""
    low = text.lower()
    for key in ("insufficient evidence", "not assessed", "excluded", "passed", "control"):
        if low.startswith(key):
            rest = text[len(key):]
            return _badge(text[:len(key)], _TONE[key]) + (_rich(rest) if rest else "")
    return _rich(text)


def _not_assessed_word(x: str) -> str:
    low = x.lower()
    if "not evaluated" in low:
        return "not evaluated"
    return "insufficient evidence" if "insufficient evidence" in low else "not assessed"


def _badged_list(items: list[str], word_for) -> str:
    return '<ul class="mcs-list">' + "".join(
        f"<li>{_badge(word_for(x))}<span>{_rich(x)}</span></li>" for x in items) + "</ul>"


def _p_html(text: str) -> str:
    return f"<p>{_rich(text)}</p>"


def _table(tid: str, headers: list[str], rows: list[list], *, num_cols: tuple[int, ...] = (),
           cell_class: dict[int, str] | None = None, row_classes: list[str] | None = None,
           extra_tools: str = "") -> str:
    """A sortable table; with more than PAGE_MIN_ROWS rows also filter, page size and previous / next controls.
    Controls are `hidden` until the inline JS runs, and no row is ever hidden in the markup."""
    classes = {i: "num" for i in num_cols} | (cell_class or {})
    head = "".join(f'<th scope="col">{_e(h)}</th>' for h in headers)
    body = []
    for i, row in enumerate(rows):
        rc = f' class="{row_classes[i]}"' if row_classes and row_classes[i] else ""
        cells = "".join((f'<td class="{classes[j]}">' if j in classes else "<td>")
                        + (c if isinstance(c, _Raw) else _rich(c)) + "</td>" for j, c in enumerate(row))
        body.append(f"<tr{rc}>{cells}</tr>")
    paged = len(rows) > PAGE_MIN_ROWS
    tools = pager = ""
    if paged:
        opts = "".join(f'<option value="{v}"{" selected" if v == "10" else ""}>{lab}</option>'
                       for v, lab in (("10", "10"), ("25", "25"), ("50", "50"), ("0", "all")))
        tools = (f'<div class="mcs-tools" hidden><label>Filter <input type="search" class="mcs-filter" '
                 f'placeholder="type to filter rows" aria-controls="{tid}"></label>{extra_tools}'
                 f'<label>Rows per page <select class="mcs-size" aria-controls="{tid}">{opts}</select></label></div>')
        pager = (f'<div class="mcs-pager" hidden><button type="button" class="mcs-btn mcs-prev" '
                 f'aria-controls="{tid}">Previous</button><span class="mcs-range" aria-live="polite"></span>'
                 f'<button type="button" class="mcs-btn mcs-next" aria-controls="{tid}">Next</button></div>')
    return (f'<div class="mcs-tablebox" data-paged="{1 if paged else 0}">{tools}<div class="table-wrap">'
            f'<table id="{tid}"><thead><tr>{head}</tr></thead><tbody>{"".join(body)}</tbody></table></div>'
            f"{pager}</div>")


_DA_NUMERIC = ("Prevalence", "Observed ", "Median CLR ", "p", "q")


def _cols(headers: list[str], names: tuple[str, ...]) -> tuple[int, ...]:
    """Indices of the columns whose header equals a name, or starts with one ending in a space."""
    return tuple(i for i, h in enumerate(headers)
                 if any(h == n or (n.endswith(" ") and h.startswith(n)) for n in names))


def _col_classes(headers: list[str], by_name: dict[str, str]) -> dict[int, str]:
    return {i: by_name[h] for i, h in enumerate(headers) if h in by_name}


def _figure(path: Path, caption: str, tall: bool = False) -> str:
    data = base64.b64encode(path.read_bytes()).decode()
    img = f'<img alt="{_e(caption)}" src="data:image/png;base64,{data}">'
    if tall:
        img = f'<div class="mcs-figscroll">{img}</div>'
    return (f'<figure class="mcs-fig">{img}<figcaption>{_rich(caption)} '
            f"<code>figures/{_e(path.name)}</code></figcaption></figure>")


def _section(sid: str, title: str, body: str) -> str:
    return f'<section class="mcs-sec" id="{sid}"><h2>{_e(title)}</h2>{body}</section>'


def html_nav(skip: tuple[str, ...] = ()) -> str:
    return ('<nav class="mcs-nav" aria-label="Report sections">'
            + "".join(f'<a href="#{sid}">{_e(lab)}</a>' for sid, lab in HTML_SECTIONS if sid not in skip)
            + "</nav>")


def html_band(items: dict) -> str:
    """The second half of the header band: input and database (title, skill and date are in report-header)."""
    keep = [("Input", items.get("Input")), ("Profiler database", items.get("Profiler database"))]
    return '<div class="mcs-band">' + "".join(
        f'<div><span class="k">{_e(k)}</span><span class="v">{_e(v)}</span></div>' for k, v in keep if v) + "</div>"


def summary_cards_html(summary: dict, q_threshold: float) -> str:
    """Cards whose numbers are the result.json `summary` values (data-key names the key); no derived totals."""
    def n(key: str) -> str:
        return f'<span class="count" data-key="{key}">{int(summary[key])}</span>'

    def sub(pairs: list[tuple[str, str]]) -> str:
        return '<ul class="sub">' + "".join(
            f'<li><b data-key="{k}">{int(summary[k])}</b> {_e(lab)}</li>' for k, lab in pairs if k in summary) + "</ul>"

    def card(tone: str, count: str, label: str, extra: str = "") -> str:
        return f'<div class="mcs-card tone-{tone}">{count}<span class="label">{_e(label)}</span>{extra}</div>'

    cards = [card("ok", n("samples_passed"), "Samples passed", sub([("samples_in_sheet", "in the sample sheet")])),
             card("bad", n("samples_excluded"), "Samples excluded",
                  sub([("excluded_reads_below_gate", "below the read-depth gate")]))]
    if summary.get("negative_controls_provided"):
        cards.append(card("warn", n("negative_controls_flagged"), "Negative controls flagged",
                          sub([("controls_total", "controls in the sheet")])))
    else:
        cards.append(card("na", '<span class="count text">not provided</span>', "Negative controls",
                          '<ul class="sub"><li>contamination not assessed</li></ul>'
                          + sub([("controls_total", "controls in the sheet")])))
    if "groups_tested" in summary:
        cards.append(card("teal", n("groups_tested"), "Groups tested"))
    cards.append(card("teal", n("comparisons_tested"), "Comparisons tested",
                      sub([("comparisons_with_ignored_pairing", "run unpaired (pairing ignored)")])))
    cards.append(card("teal", n("species_tested"), "Species tested"))
    cards.append(card("sig", n("species_significant"), "Species significant",
                      f'<ul class="sub"><li>at q &lt; {q_threshold:g}</li></ul>' + sub([
                          ("species_called_clr_shift", "CLR shift"),
                          ("species_called_presence_absence", "presence / absence")])))
    cards.append(card("na", '<span class="count text">insufficient evidence</span>', "Abstentions, by reason", sub([
        ("insufficient_evidence_group_size", "group size"),
        ("insufficient_evidence_dispersion", "unequal spread (PERMDISP)"),
        ("insufficient_evidence_paired_design", "paired / repeated design"),
        ("insufficient_evidence_no_within_group_variation", "no within-group variation"),
        ("analyses_not_assessed", "analyses not assessed"),
        ("species_insufficient_evidence_zero_guard", "species: difference rests on zeros")])))
    return '<div class="mcs-cards">' + "".join(cards) + "</div>"


def _html_overview(res: dict, summary: dict, items: dict) -> str:
    legend = (f'<p class="mcs-legend">{_pd_badge()} marks a working default or placeholder rule, not yet signed '
              f'off (listed in <a href="#defaults">{DEFAULTS_TITLE}</a>). Status badges: '
              + " ".join(_badge(w) for w in ("passed", "excluded", "flagged", "insufficient evidence",
                                              "not assessed", "significant")) + "</p>")
    meta = '<dl class="mcs-meta">' + "".join(f"<dt>{_e(k)}</dt><dd>{_rich(v)}</dd>" for k, v in items.items()) + "</dl>"
    return _section("overview", "Overview",
                    summary_cards_html(summary, res["params"]["q_threshold"]) + legend + meta)


def _html_defaults(res: dict) -> str:
    """The sign-off panel: same items and words as report.md "Defaults awaiting sign-off"."""
    open_items, with_basis = defaults_groups(res)

    def lst(items: list[dict], badge: str) -> str:
        return '<ul class="mcs-list">' + "".join(
            f"<li>{badge}<span><strong>{_e(n)}</strong>: {_e(v)}</span></li>"
            for n, v in map(defaults_item_text, items)) + "</ul>"

    body = f"<p>{_e(DEFAULTS_INTRO)}</p>" + '<div class="mcs-na">' + lst(open_items, _pd_badge()) + "</div>"
    if with_basis:
        body += (f"<h3>{_e(DEFAULTS_BASIS_TITLE)}</h3>" + '<div class="mcs-na">'
                 + lst(with_basis, _badge("stated basis", "na")) + "</div>")
    return _section("defaults", DEFAULTS_TITLE, body)


def _html_sample_qc(res: dict, summary: dict) -> str:
    headers, rows = sample_qc_table(res)  # same columns as report.md (Classified share with a profiling record)
    qc = _table("t-qc", headers, [r[:3] + [_Raw(_status_html(r[3]))] + r[4:] for r in rows],
                num_cols=_cols(headers, ("Gated depth", "Classified share")))
    parts = [qc]
    if res["gated"]["profile_only"]:
        parts.append(_p_html("Profiles with no sample-sheet row (not analysed): "
                             + ", ".join(res["gated"]["profile_only"])))
    parts.append("<h3>Negative controls</h3>")
    if not summary["negative_controls_provided"]:
        parts.append(f"<p>{_badge('not assessed')} Negative controls not provided; contamination not assessed.</p>")
    else:
        parts.append(_p_html(nc_section_text()))
        parts.append(_table("t-nc", ["Control", "Flagged", "Reads", "Top species"],
                            [[nc["sample_id"], _Raw(_badge("flagged") if not nc["passed"] else _badge("not flagged")),
                              nc_reads_text(res, nc), nc["top_species"]] for nc in res["controls"]]))
    return _section("sample-qc", "Sample QC", "".join(parts))


def _html_composition(res: dict, figs: dict[str, Path]) -> str:
    comp = res["composition"]
    if comp.get("status") != "described":
        return _section("composition", COMP_TITLE, f"<p>Taxonomic composition: {_status_html(comp['status'])}</p>")
    parts = [_p_html(x) for x in composition_intro(res)]
    parts.append('<div class="mcs-callout">' + _badge("caveat") + "<ul>"
                 + "".join(f"<li>{_rich(c)}</li>" for c in composition_caveats(res)) + "</ul></div>")
    headers, rows = composition_table(res)
    parts.append(_table("t-comp", headers, rows, num_cols=tuple(range(1, len(headers)))))
    for name, cap in COMP_FIG_CAPTIONS.items():
        if name in figs:
            parts.append(_figure(figs[name], cap.format(top=comp["top_n"])))
    parts.append('<p>Every species per sample: <a href="tables/composition_relative_abundance.csv">'
                 'tables/composition_relative_abundance.csv</a>. Group means: '
                 '<a href="tables/composition_group_mean.csv">tables/composition_group_mean.csv</a>.</p>')
    return _section("composition", COMP_TITLE, "".join(parts))


def _html_alpha(res: dict, figs: dict[str, Path]) -> str:
    a, prm = res["alpha"], res["params"]
    parts = []
    if "rarefaction_depth" in a:
        parts.append(_p_html(f"Rarefied to {a['rarefaction_depth']:,} reads, one draw, seed {prm['seed']}; "
                             f"Gini-Simpson = 1 − Σp². {rarefaction_depth_text(res)}"))
        rows = [[c if not (isinstance(c, str) and c == "insufficient evidence") else _Raw(_badge(c)) for c in r]
                for r in alpha_rows(res)]
        parts.append(_table("t-alpha", ["Group", "n", "Shannon (median)", "Gini-Simpson (median)",
                                        "Observed (median)"], rows, num_cols=(1, 2, 3, 4)))
        if a.get("status") == "tested":
            parts.append(_p_html(f"Group tests, groups {', '.join(a['groups_tested'])}, BH over 3 metrics:"))
            parts.append(_table("t-alpha-tests", ["Metric", "Test", "Method", "p", "BH q"],
                                [[t["metric"], t["test"], t["method"], _p(t["p_value"]), _p(t["q_value"])]
                                 for t in a["tests"]], num_cols=(3, 4)))
            ceiling = observed_ceiling_note(res)
            if ceiling:
                parts.append(_p_html(ceiling))
            if a.get("dispersion_differs"):
                parts.append(f'<div class="mcs-callout">{_badge("caveat")} <strong>Spread caveat</strong>: '
                             f"{_rich(spread_caveat(a))}</div>")
        else:
            parts.append(f"<p>Alpha diversity group test: {_status_html(a['status'])}</p>")
    else:
        parts.append(f"<p>Alpha diversity: {_status_html(a['status'])}</p>")
    if "alpha_by_group.png" in figs:
        parts.append(_figure(figs["alpha_by_group.png"],
                             f"Alpha diversity by group, rarefied to {a['rarefaction_depth']:,} reads "
                             f"(seed {prm['seed']})."))
    return _section("alpha", "Alpha diversity", "".join(parts))


def _html_beta(res: dict, summary: dict, figs: dict[str, Path]) -> str:
    b, prm = res["beta"], res["params"]
    parts = []
    if b.get("status") == "tested":
        pc = b["pcoa"]
        axes = " / ".join(f"{v:.1f}%" for v in pc["percent_explained_axes_1_2"]) or "none (all distances 0)"
        parts.append(_p_html(f"Bray-Curtis; PCoA axes 1-2: {axes} of positive eigenvalues; "
                             f"{pc['n_negative_eigenvalues']} negative eigenvalues."))
        rows = [r[:-1] + [_Raw(_status_html(r[-1]))] for r in beta_rows(res)]
        parts.append(_table("t-beta", ["Test", "Groups", "PERMANOVA pseudo-F", (f"p ({prm['permutations']} perm.)"),
                                       "BH q", "PERMDISP F", "PERMDISP p (spatial median)", "Verdict"], rows,
                            num_cols=(2, 3, 4, 5, 6), cell_class={1: "nw", 7: "res"}))
        parts += [_p_html(x) for x in beta_notes(res, summary)]
        if pcoa_not_drawn(res):
            parts.append(_p_html(PCOA_NOT_DRAWN))
    else:
        parts.append(f"<p>Beta diversity (PERMANOVA, PERMDISP; {prm['permutations']} permutations, seed "
                     f"{prm['seed']}, spatial median): {_status_html(b['status'])}</p>")
    if "pcoa.png" in figs:
        axes = b.get("pcoa", {}).get("percent_explained_axes_1_2", [])
        parts.append(_figure(figs["pcoa.png"], "PCoA of Bray-Curtis distances"
                             + (f"; axes 1-2: {' / '.join(f'{v:.1f}%' for v in axes)} of positive eigenvalues."
                                if axes else ".")))
    return _section("beta", "Beta diversity", "".join(parts))


def _html_da(res: dict, figs: dict[str, Path]) -> str:
    da, prm = res["da"], res["params"]
    parts = []
    if da.get("status") == "tested":
        ga, gb = da["groups"]
        parts.append(_p_html(f"{ga} vs {gb}; simplified CLR + Wilcoxon + BH, q < {prm['q_threshold']:g}. "
                             + da_intro_text(res)))
        if da.get("dispersion_differs"):
            parts.append(f'<div class="mcs-callout">{_badge("caveat")} <strong>Spread caveat</strong>: '
                         f"{_rich(spread_caveat(da))}</div>")
        if da.get("all_significant_same_direction"):
            parts.append(_p_html(same_direction_note(res)))
        if not da["significant"]:
            parts.append(_p_html(f"No species reached q < {prm['q_threshold']:g}."))
        headers, rows = da_rows(res, only_significant=False)
        # every tested species, significant (called) first; within each block the results order (q, species)
        res_rows = da["results"]
        order = sorted(range(len(rows)), key=lambda i: not res_rows[i]["significant"])
        out_rows, classes = [], []
        for i in order:
            row, r = list(rows[i]), res_rows[i]
            if r["significant"]:
                pa = _badge("presence/absence", "na") + " " if r.get("status") == "called_presence_absence" else ""
                row[-1] = _Raw(f"{_badge('significant')} {pa}{_rich(row[-1])}")
                classes.append("is-sig")
            elif str(r.get("status", "")).startswith("insufficient_evidence"):
                row[-1] = _Raw(_status_html(row[-1]))
                classes.append("is-ie")
            else:
                row[-1] = _Raw(f'<span class="quiet">{_rich(row[-1])}</span>')
                classes.append("")
            out_rows.append(row)
        toggle = '<label><input type="checkbox" class="mcs-sig"> significant only</label>'
        parts.append(f"<h3>All {da['species_tested']} tested species</h3>")
        parts.append(_table("t-da", headers, out_rows, num_cols=_cols(headers, _DA_NUMERIC),
                            cell_class=_col_classes(headers, {"Species": "sp", "Test": "w10", "Result": "res"}),
                            row_classes=classes, extra_tools=toggle))
        if any(ZERO_FLOOR_MARK in str(c) for r in rows for c in r[4:6]):
            parts.append(_p_html(ZERO_FLOOR_NOTE))
        parts.append('<p>All tested species with observed counts, p, q and status: '
                     '<a href="tables/differential_abundance.csv">tables/differential_abundance.csv</a>.</p>')
    else:
        parts.append(f"<p>Differential abundance: {_status_html(da['status'])}</p>")
    note = da_figure_note(res)
    if "differential_abundance.png" in figs:
        a, b = da["groups"]
        parts.append(_figure(figs["differential_abundance.png"],
                             f"Called species (simplified CLR), {a} vs {b}: median CLR {b} minus median CLR {a}; "
                             "solid bars: CLR shift, hatched bars: presence/absence (zero-floor value, not an "
                             "effect size)." + (f" {note}" if note else "")))
    elif note:
        parts.append(_p_html(note))
    return _section("differential-abundance", "Differential abundance", "".join(parts))


def _html_reproducibility(items: dict, version: str, tables: list[Path]) -> str:
    files = [("reproducibility/commands.sh", "replays this run: bash reproducibility/commands.sh"),
             ("reproducibility/environment.yml", "Python package versions used"),
             ("reproducibility/checksums.sha256", ("SHA-256 of every output file; verify with "
              "cd <output folder> && sha256sum -c reproducibility/checksums.sha256"))]
    files += [(f"tables/{p.name}", "table") for p in sorted(tables, key=lambda p: p.name)]
    rows = "".join(f'<li><a href="{_e(f)}"><code>{_e(f)}</code></a> {_e(d)}</li>' for f, d in files)
    meta = (f'<dl class="mcs-meta"><dt>Skill</dt><dd>{_e(SKILL_NAME)} v{_e(version)}</dd>'
            f'<dt>Input SHA-256</dt><dd><code>{_e(items.get("Input SHA-256", "-"))}</code></dd></dl>')
    return _section("reproducibility", "Reproducibility", meta + f"<ul>{rows}</ul>")


def render_html(res: dict, summary: dict, items: dict, is_demo: bool, version: str,
                figures: list[Path], db_name: str | None = None, tables: list[Path] | None = None) -> str:
    from datetime import datetime, timezone

    figs = {p.name: p for p in figures}
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    b = HtmlReportBuilder(TITLE, f"{SKILL_NAME} v{version}", extra_css=_HTML_CSS)
    b.add_header_block(TITLE, f"{SKILL_NAME} v{version} · {now}")
    b.add_raw_html(html_band(items))
    b.add_raw_html(html_nav(tuple(k for k, shown in (("limitations", limitations(res, is_demo, db_name)),
                                                     ("not-assessed", not_assessed(res, summary))) if not shown)))
    b.add_disclaimer()
    b.add_raw_html(_html_overview(res, summary, items))
    b.add_raw_html(_html_sample_qc(res, summary))
    b.add_raw_html(_html_composition(res, figs))
    b.add_raw_html(_html_alpha(res, figs))
    b.add_raw_html(_html_beta(res, summary, figs))
    b.add_raw_html(_html_da(res, figs))
    b.add_raw_html(_section("methods", "Methods and settings",
                            "<ul>" + "".join(f"<li>{_rich(x)}</li>" for x in methods_items(res)) + "</ul>"))
    b.add_raw_html(_html_defaults(res))
    lim = limitations(res, is_demo, db_name)
    if lim:
        b.add_raw_html(_section("limitations", "Limitations",
                                "<ul>" + "".join(f"<li>{_rich(x)}</li>" for x in lim) + "</ul>"))
    missing = not_assessed(res, summary)
    if missing:
        b.add_raw_html(_section("not-assessed", "Not assessed",
                                '<div class="mcs-na">' + _badged_list(missing, _not_assessed_word) + "</div>"))
    b.add_raw_html(_html_reproducibility(items, version, tables or []))
    b.add_raw_html(_HTML_JS)
    b.add_footer_block(SKILL_NAME, version)
    return b.render()


# --------------------------------------------------------------------------- orchestration

def _pkg_version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "unknown"


def write_repro_bundle(out: Path, args, input_path: Path, sheet_path: Path, script_path: Path,
                       repo_root: Path, checksum: str, outputs: list[Path]) -> list[Path]:
    """commands.sh + environment.yml, then checksums.sha256 over every output (written last)."""
    out = out.resolve()
    if args.demo:
        cli: list = ["--demo"]
    else:
        cli = ["--input", ReproPath(input_path.resolve(), anchor="repo_root"),
               "--metadata", ReproPath(sheet_path.resolve(), anchor="repo_root")]
        if args.compare:
            cli += ["--compare", shlex.quote(args.compare)]
    # write_portable_commands_sh emits plain-string arguments verbatim: shell-quote free text here
    if args.database_name:
        cli += ["--database-name", shlex.quote(args.database_name)]
    if args.database_version:
        cli += ["--database-version", shlex.quote(args.database_version)]
    if getattr(args, "profiler_record", None):
        cli += ["--profiler-record", ReproPath(Path(args.profiler_record).resolve(), anchor="repo_root")]
    if getattr(args, "cohort_note", None):
        cli += ["--cohort-note", shlex.quote(args.cohort_note)]
    cli += ["--output", ReproPath(out, anchor="output_dir")]
    commands = write_portable_commands_sh(out, ReproCommand(
        script_path=script_path.relative_to(repo_root), args=cli,
        comment=f"Reproduce this ClawBio microbiome-cohort-stats report. Input SHA-256: {checksum}"),
        repo_root=repo_root)
    env = write_environment_yml(out, "clawbio-microbiome-cohort-stats", pip_deps=[
        f"{p}=={_pkg_version(p)}" for p in ("numpy", "scipy", "pandas", "matplotlib")])
    # resolve every path so labels are relative to the output directory even for a relative --output
    checks = write_checksums([Path(p).resolve() for p in (*outputs, commands, env)], out, anchor=out)
    return [commands, env, checks]


def write_outputs(*, output_dir: Path, res: dict, summary: dict, data: dict, datasets, input_path: Path,
                  sheet_path: Path, checksum: str, version: str, args, script_path: Path, repo_root: Path,
                  is_demo: bool) -> list[Path]:
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    figures = write_figures(out, res)
    written += figures
    tables = write_tables(out, res, data)
    written += tables
    # Warnings live in result.json only (data.warnings); the report shows their content in Limitations,
    # Not assessed and the Sample QC / Negative controls tables (no DATA QUALITY WARNING block).
    data = {**data, "warnings": warnings_list(res, summary)}
    written.append(write_result_json(out, SKILL_NAME, version, summary, data, input_checksum=checksum,
                                     datasets=datasets))
    items = header_items(res, summary, input_path, sheet_path, checksum, datasets, is_demo)
    db_name = getattr(args, "database_name", None)
    (out / "report.md").write_text(render_markdown(res, summary, items, is_demo, version, db_name))
    written.append(out / "report.md")
    written.append(write_html_report(out, "report.html",
                                     render_html(res, summary, items, is_demo, version, figures, db_name,
                                                 tables)))
    written += write_repro_bundle(out, args, input_path, sheet_path, script_path, repo_root, checksum, written)
    return written


def print_summary(res: dict, summary: dict, written: list[Path], out: Path, is_demo: bool = False,
                  db_name: str | None = None) -> None:
    print("ClawBio Microbiome Cohort Stats")
    print("===============================")
    if is_demo and not db_name:
        print("Profiler database: not applicable (synthetic counts)")
    elif res["kind"] == "metaphlan":
        print(f"Profiler database: {res['db_version']} (from the #mpa_v header line)")
    else:
        print(f"Profiler database: {db_name or 'database not stated'}")
    if res.get("cohort_note"):
        print(f"Cohort note (stated by the user): {res['cohort_note']}")
    print("Classified share: " + (share_range_text(res) or "not available") if res.get("profiler_record")
          else f"Classified share: {NO_RECORD_TEXT}")
    print(f"Samples: {summary['samples_in_sheet']} in sheet, {summary['samples_passed']} passed, "
          f"{summary['samples_excluded']} excluded, {summary['controls_total']} controls "
          f"({summary['negative_controls_flagged']} negative control(s) flagged)")
    if res.get("sheet_label"):
        print(f"Data label: {res['sheet_label']}")
    print("Groups: " + ", ".join(f"{g} n={v['n_passing']} ({'tested' if v['status'] == 'tested' else 'insufficient evidence'})"
                                 for g, v in res["groups"].items()))
    g = res["beta"].get("global", {})
    if g.get("permanova_p") is not None:
        print(f"Beta (global): PERMANOVA p = {_p(g['permanova_p'])}, PERMDISP p = {_p(g['permdisp_p'])} -> {g['verdict']}")
    else:
        print(f"Beta: {res['beta'].get('status')}")
    a = res["alpha"]
    if a.get("status") == "tested":
        print("Alpha: " + "; ".join(f"{t['metric']} p = {_p(t['p_value'])}, q = {_p(t['q_value'])}" for t in a["tests"]))
    else:
        print(f"Alpha: {a.get('status')}")
    da = res["da"]
    if da.get("status") == "tested":
        print(f"Differential abundance ({' vs '.join(da['groups'])}): {da['species_tested']} tested, "
              f"{da['species_q_below_threshold']} with q < {res['params']['q_threshold']:g}: "
              f"{len(da['significant'])} called ({da['n_called_clr_shift']} observed in both groups, "
              f"{da['n_called_presence_absence']} presence/absence), {len(da['abstained_zero_guard'])} "
              "insufficient evidence (rests on zeros)")
    else:
        print(f"Differential abundance: {da['status']}")
    print("\nFiles written:")
    for p in written:
        try:
            print(f"  {p.resolve().relative_to(out.resolve())}")
        except ValueError:
            print(f"  {p}")
    print(f"\nOutput directory: {out}")
    print(f"\n{DISCLAIMER}")
