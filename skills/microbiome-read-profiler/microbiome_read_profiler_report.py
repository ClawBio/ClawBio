"""Report, result.json, tables and reproducibility bundle for microbiome-read-profiler.

Shared outputs (report.md, report.html, result.json, tables/, fastp/) carry file and directory names
only, never absolute paths; reproducibility/commands.sh is the exception (replay needs paths).
"""
from __future__ import annotations

import html
import math
import re
import shlex
import shutil
import sys
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version as _pkg_version_of
from pathlib import Path

import pandas as pd

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from clawbio.common.html_report import HtmlReportBuilder, write_html_report  # noqa: E402
from clawbio.common.report import DISCLAIMER, write_result_json  # noqa: E402
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

SKILL_NAME = "microbiome-read-profiler"
TITLE = "Microbiome Read Profiler Report"
# Inline label for a working default without a confirmed source. Each such item is listed once, with the value
# this run used, in "Defaults awaiting sign-off" (the developer marker TODO(science-lead) stays in code and SKILL.md;
# same convention as microbiome-cohort-stats).
PROPOSED = "proposed default"
DEFAULTS_TITLE = "Defaults awaiting sign-off"
DEFAULTS_INTRO = ("These are working defaults chosen by the team, not published thresholds, pending review by a "
                  "domain expert.")
DEFAULTS_HEADERS = ["Default", "Value used in this run", "Basis"]
COHORT_SCRIPT = "skills/microbiome-cohort-stats/microbiome_cohort_stats.py"
CLAWBIO_ROOT = Path(__file__).resolve().parents[2]
NO_BRACKEN_TABLE = "Not available: no Bracken table was written."
COHORT_NOT_INSTALLED = ("Not available: microbiome-cohort-stats, which compares groups from these Bracken tables, "
                        "is not installed in this ClawBio checkout.")
PLACEHOLDER_TEXT = "quality scores are placeholders: quality filtering is not meaningful for this sample"
HS_KRAKEN = "Homo sapiens reads (Kraken2 estimate)"
HS_BRACKEN = "Homo sapiens reads (Bracken new_est_reads, removed from bracken/)"
PROCESSING_NOT_RUN = ("Hostile host-read removal not run (host-read removal was not run by this skill). "
                      "Not deduplicated.")
SUMMARY_COLUMNS = ["sample_id", "layout", "files", "reads_scanned", "read_length_measured", "quality_placeholder",
                   "quality_scores",
                   "read_qc", "fragments_before_qc", "fragments_after_qc", "fragments_passing_qc_pct",
                   "mean_length_before_qc", "mean_length_after_qc", "read_length_after_qc", "deduplicated",
                   "polyg_trimming", "fastp_json", "read_length_bracken", "kmer_distrib",
                   "reads_shorter_than_kmer_distrib_pct", "total_fragments", "classified", "classified_pct",
                   "unclassified", "unclassified_pct", "host_reads_measured",
                   "host_reads_kraken2_estimate", "host_pct",
                   "bracken_host_reads_removed", "bracken_species", "species_taxa_kraken2", "species_taxa_bracken",
                   "bracken_reads_after_host_removal", "host_warning", "low_reads_warning", "confidence", "database",
                   "database_version", "subsampling", "status", "reason_code", "reason"]


def _pkg_version(name: str) -> str:
    try:
        return _pkg_version_of(name)
    except PackageNotFoundError:
        return "unknown"


def _n(x) -> str:
    return "-" if x is None else (f"{x:,}" if isinstance(x, int) and not isinstance(x, bool) else str(x))


def _pct(x) -> str:
    return "-" if x is None else f"{x:.2f}"


def _tool_line(info: dict, name: str) -> str:
    t = info[name]
    if not t["found"]:
        return f"{name} not found"
    pkg = f" (install package {t['package_version']})" if t.get("package_version") else ""
    return f"{name} {t['version']}{pkg}"


# TODO(science-lead): at most 4 distinct quality characters = "binned". A team choice from the binned
# F/:/, scores seen in SRR38402476 (5 Dec 2026), not from an Illumina document; bin-to-Q mapping unverified.
BINNED_MAX_CHARS = 4


def quality_label(chars: str | None) -> str:
    """'placeholder' (one character), 'binned (n characters: ...)' (2-4), 'varied' (more), '-' (unknown)."""
    if not chars:
        return "-"
    if len(chars) == 1:
        return "placeholder"
    if len(chars) <= BINNED_MAX_CHARS:
        return f"binned ({len(chars)} characters: {' '.join(chars)})"
    return "varied"


def status_text(res: dict, summary: dict) -> str:
    """Run status for people: 'completed' alone would hide that no sample was profiled (result.json keeps
    res['status'] unchanged)."""
    if res["status"] == "completed" and summary["samples_profiled"] == 0:
        return "completed, no sample profiled"
    return res["status"]


def read_qc_line(res: dict) -> str:
    """What read QC did in this run: the planned status, unless fastp was planned but completed on no sample."""
    if res["read_qc_status"] == "run" and not any(r.get("read_qc") == "fastp" for r in res["records"]):
        if any(r.get("reason_code") == "fastp_failed" for r in res["records"]):
            return "fastp did not complete on any sample (see exclusion reasons)"
        return "fastp not run on any sample: no sample passed the input checks"
    return read_qc_text(res["read_qc_status"])


def read_qc_text(status: str) -> str:
    if status == "run":
        return "fastp run with fastp's own defaults (see Read QC settings)"
    if status.startswith("not run: "):
        return f"read QC (fastp) not run: {status[len('not run: '):]}"
    return "read QC (fastp) planned, not run"


# --------------------------------------------------------------------------- content

def header_items(res: dict, summary: dict, checksum: str, is_demo: bool, version: str | None = None) -> dict[str, str]:
    db = res["database"]
    p = res["params"]
    if db["name"] and db["exists"]:
        db_text = f"{db['name']} (version {db['version']}; inspect.txt SHA-256 {db['inspect_sha256'] or 'not present'})"
        if db["problems"]:
            db_text += "; problems: " + "; ".join(db["problems"])
    elif db["name"]:
        db_text = f"{db['name']}: not found"
    else:
        db_text = "not given (--kraken2-db, or $KRAKEN2_DB outside --demo)"
    sheet = res["sample_sheet"]
    items = {
        "Date": datetime.now(timezone.utc).strftime("%Y-%m-%d"),
        "Skill": f"{SKILL_NAME} {version or 'unknown'}",
        "Status": status_text(res, summary),
        "Input": f"{res['input_label']}/ ({res['n_files']} FASTQ file(s))" if res["input_is_dir"]
                 else f"{res['records'][0]['files'][0] if res['records'] else ''} (1 FASTQ file)",
        "Input SHA-256": checksum,
        "Sample sheet": sheet["file"] if sheet else "not given",
        "Subsampling": p["subsampling"],
        "Kraken2 database": db_text,
        "Tools": " · ".join(_tool_line(res["tools"], t) for t in ("kraken2", "bracken", "fastp")),
        "Read QC (fastp)": read_qc_line(res),
        "Kraken2 confidence": f"{p['confidence']} ({'Kraken2 default; ' if p['confidence'] == 0 else ''}{PROPOSED})",
        "Bracken": f"level {p['bracken_level']}, threshold -t {p['bracken_threshold']} ({PROPOSED}); read length "
                   + (f"{p['read_length']} (requested)" if p["read_length"] else
                      "most common length (after fastp when it ran), nearest kmer_distrib, ties to the shorter ("
                      + PROPOSED + ")"),
        "Samples": f"{summary['samples_found']} found · {summary['samples_profiled']} profiled · "
                   f"{summary['samples_excluded']} excluded · {summary['samples_not_run']} not run",
        "Processing not run": PROCESSING_NOT_RUN,
    }
    if is_demo:
        items["Demo"] = ("SYNTHETIC random reads, not from any organism or person; results illustrate the "
                         "pipeline only")
    return items


PLANNED_BELOW = " Planned commands are listed below."


def not_run_sentence(res: dict) -> str | None:
    """First sentence of the not-run warning (the report's Not assessed repeats it, word for word)."""
    if res["state"] == "run":
        return None
    if res["state"].startswith("check"):
        return "Check only: no tool was run."
    return f"Not run: {'; '.join(res['missing'])}."


def sheet_not_in_warnings(res: dict) -> list[str]:
    sheet = res.get("sample_sheet")
    if not sheet or not sheet["not_in_sheet"]:
        return []
    return ["Samples with reads but not in the sample sheet: " + ", ".join(sheet["not_in_sheet"])]


def sheet_only_warnings(res: dict) -> list[str]:
    sheet = res.get("sample_sheet")
    if not sheet or not sheet["sheet_only"]:
        return []
    return ["Sample-sheet rows with no reads found: " + ", ".join(sheet["sheet_only"])]


NOTHING_PROFILED = "No sample was profiled: no Bracken table was written for the next skill."


def nothing_profiled_warnings(res: dict, summary: dict) -> list[str]:
    return [NOTHING_PROFILED] if res["state"] == "run" and summary["samples_profiled"] == 0 else []


def confidence_warnings(res: dict) -> list[str]:
    p = res["params"]
    if p["confidence"] == 0:
        return []
    return [(f"Kraken2 confidence {p['confidence']} differs from Kraken2's default 0; on a capped "
            "database this can discard most reads. Check the classified share column.")]


def housekeeping_notices(res: dict) -> list[str]:
    """Notices about the output folder, with no scientific meaning: terminal and result.json only."""
    w = []
    if res.get("leftover_temp_folders"):
        w.append("Leftover temporary folder(s) from an earlier interrupted run were left in place. They may hold "
                 "uncompressed trimmed reads, so delete them by hand: " + ", ".join(res["leftover_temp_folders"]))
    if res.get("removed_previous"):
        w.append(f"{len(res['removed_previous'])} file(s) from an earlier run of this skill in this output folder "
                 "were removed, so no stale table reaches the next skill.")
    return w


def warnings_list(res: dict, summary: dict) -> list[str]:
    """Every warning, in order. Kept in result.json data.warnings; the report has no warning block (team
    decision, 6 Dec 2026) and shows each one in Limitations, Not assessed or a table Status column."""
    w = []
    p = res["params"]
    if res["state"] != "run":
        w.append(not_run_sentence(res) + PLANNED_BELOW)
    if res["read_qc_status"].startswith("not run"):
        w.append(read_qc_text(res["read_qc_status"]) + "; reads were profiled untrimmed.")
    for r in res["records"]:
        sid = r["sample_id"]
        if r["status"] == "excluded":
            extra = f" ({r['detail']})" if r.get("detail") else ""
            w.append(f"{sid} excluded: {r['reason']}{extra}")
        if r["quality_placeholder"]:
            w.append(f"{sid}: {PLACEHOLDER_TEXT}")
        if r["host_warning"]:
            w.append(f"{sid}: mostly human: {HS_KRAKEN} {r['host_pct']:.2f}% > {p['host_warn_pct']:g}% "
                     f"(warn-only read QC gate, {PROPOSED})")
        if r["low_reads_warning"]:
            w.append(f"{sid}: too few reads. Bracken reads after host removal {r['bracken_reads_after_host_removal']:,} "
                     f"< {p['min_bracken_reads_warn']:,} (warn-only read QC gate, {PROPOSED}). microbiome-cohort-stats "
                     "excludes such a sample")
    w += sheet_not_in_warnings(res) + sheet_only_warnings(res)
    w += nothing_profiled_warnings(res, summary)
    w += confidence_warnings(res)
    w += housekeeping_notices(res)
    return w


QC_HEADERS = ["Sample", "Layout", "Pairs/reads scanned", "Read QC", "Pairs before fastp", "Pairs after fastp",
              "% pairs passing", "Mean length before", "Mean length after", "Most common length used",
              "kmer_distrib (bp)", "% reads shorter than kmer_distrib", "Quality scores"]
CLASS_HEADERS = ["Sample", "Fragments (Kraken2)", "Classified %", "Unclassified %", HS_KRAKEN,
                 "Homo sapiens % (Kraken2 estimate)", "Species-level taxa: Kraken2 / kept by Bracken -t (incl. Homo sapiens)",
                 "Bracken reads after host removal", "Status"]


def qc_rows(res: dict) -> list[list[str]]:
    rows = []
    for r in res["records"]:
        used = r["read_length_after_qc"] if r["read_qc"] == "fastp" else r["read_length_measured"]
        qual = r.get("quality_scores") or "-"
        rows.append([r["sample_id"], r["layout"], _n(r["reads_scanned"]), r["read_qc"], _n(r["fragments_before_qc"]),
                     _n(r["fragments_after_qc"]), _pct(r["fragments_passing_qc_pct"]), _n(r["mean_length_before_qc"]),
                     _n(r["mean_length_after_qc"]), _n(used), _n(r["read_length_bracken"]),
                     _pct(r["reads_shorter_than_kmer_distrib_pct"]), qual])
    return rows


def class_rows(res: dict) -> list[list[str]]:
    rows = []
    for r in res["records"]:
        status = r["status"] if r["status"] != "excluded" else f"excluded: {r['reason_code']}"
        # warn-only read QC gates, shown per sample (labels as on the summary cards)
        status += "; mostly human (warn)" if r.get("host_warning") else ""
        status += "; too few reads (warn)" if r.get("low_reads_warning") else ""
        taxa = "-" if r["species_taxa_kraken2"] is None else \
            f"{r['species_taxa_kraken2']:,} / {_n(r['species_taxa_bracken'])}"
        rows.append([r["sample_id"], _n(r["total_fragments"]), _pct(r["classified_pct"]), _pct(r["unclassified_pct"]),
                     _n(r["host_reads_measured"]), _pct(r["host_pct"]), taxa,
                     _n(r["bracken_reads_after_host_removal"]), status])
    return rows


def class_notes(res: dict) -> list[str]:
    notes = [f"{HS_KRAKEN} = Kraken2 clade count for taxid 9606 over the fragments Kraken2 saw"
             + (" (after fastp)" if res["read_qc_status"] == "run" else "") + ". "
             f"{HS_BRACKEN} is a different count (Bracken re-estimates): column bracken_host_reads_removed "
             "in tables/read_summary.csv.",
             "fraction_total_reads in bracken/ = share of the non-host, species-level Bracken reads, not of total "
             "reads (column name kept for compatibility); bracken_raw/ keeps Bracken's own values.",
             "Bracken reads after host removal = sum of new_est_reads in bracken/<id>.bracken: the count the "
             "\"too few reads\" gate here and microbiome-cohort-stats' 50,000 gate use."]
    if any(r["status"] == "profiled" for r in res["records"]):
        notes.append("Bracken tables for the next skill (Homo sapiens row removed): `bracken/<sample_id>.bracken`.")
    return notes


GROUP_NOTE = ("Unequal database coverage between groups can create or hide differences in diversity and "
              "composition. Compare groups with this in mind.")
# Last line of Methods: limits and Not assessed items true of every run are not repeated in each report (team
# decisions, 5 and 6 Dec 2026).
SKILL_MD_POINTER = "Limits and exclusions that apply to every run of this method are listed in the skill's SKILL.md."
# Stated once in Methods (report.md and report.html) and in SKILL.md.
NO_AI_LINE = ("No AI model is used at run time. Every sentence in this report is fixed text in the skill's code; "
              "every number is computed from the input files.")


def group_rows(res: dict) -> list[list[str]]:
    return [[g, str(v["n"]), _pct(v["min"]), _pct(v["max"]), _pct(v["median"])]
            for g, v in res["classified_pct_by_group"].items()]


def gate_rows(data: dict) -> list[list[str]]:
    return [[g["gate"], f"{g['threshold']:,}" if isinstance(g["threshold"], int) else f"{g['threshold']:g}%",
             g["count_used"], g["action"], str(g["samples_flagged"]), g["status"]] for g in data["qc_gates"]]


def settings_rows(data: dict) -> list[list[str]]:
    return [[s["setting"], s["value"], s["label"], s["note"]] for s in data["read_qc"]["settings"]]


def cohort_stats_installed() -> bool:
    """Whether the skill the next step would run is in this checkout."""
    return (CLAWBIO_ROOT / COHORT_SCRIPT).is_file()


def next_step_unavailable(summary: dict) -> str:
    """Why no next-step command is offered."""
    return NO_BRACKEN_TABLE if summary["samples_profiled"] == 0 else COHORT_NOT_INSTALLED


def next_step(res: dict, summary: dict, out_label: str) -> str | None:
    if summary["samples_profiled"] == 0 or not cohort_stats_installed():
        return None
    sheet = f"{out_label}/sample_sheet.csv" if res["sample_sheet"] else "<sample_sheet.csv with sample_id, group, sample_type>"
    return (f"uv run python {COHORT_SCRIPT} --input {out_label}/bracken --metadata {sheet} "
            f"--profiler-record {out_label}/result.json --output out/microbiome-cohort-stats")


def _classified(res: dict) -> list[dict]:
    """Samples Kraken2 reported on in this run."""
    return [r for r in res["records"] if r.get("total_fragments") is not None]


def _fastp_ran(res: dict) -> list[dict]:
    """Samples fastp completed on in this run."""
    return [r for r in res["records"] if r.get("read_qc") == "fastp"]


def confidence_caveats(res: dict) -> list[str]:
    """Kraken2 confidence and Bracken threshold caveats, only for what this run triggered."""
    if not _classified(res):
        return []
    p = res["params"]
    t = p["bracken_threshold"]
    if p["confidence"] == 0:
        out = [(f"Kraken2 confidence 0 (Kraken2's default; {PROPOSED}). No minimum share of a read's k-mers has to "
               "support the assigned taxon."),
               ("The classified share is an upper bound that includes misassigned reads, and species with few "
               "reads are the most likely false positives.")]
    else:
        out = [(f"Kraken2 confidence {p['confidence']}, set by the user (the {PROPOSED} is 0).")]
    ran = [r for r in res["records"] if r["species_taxa_kraken2"] is not None and r["species_taxa_bracken"] is not None]
    removed = [r for r in ran if r["species_taxa_kraken2"] > r["species_taxa_bracken"]]
    if len(ran) == 1 and removed:
        r = ran[0]
        out.append(f"Bracken -t {t} removed {r['species_taxa_kraken2'] - r['species_taxa_bracken']} of "
                   f"{r['species_taxa_kraken2']} species-level taxa in {r['sample_id']}.")
    elif removed:
        where = "every sample" if len(removed) == len(ran) else f"{len(removed)} of {len(ran)} samples"
        out.append(f"Bracken -t {t} removed species-level taxa in {where}. The Classification table shows the "
                   "counts before and after.")
    return out


def groups_differ(res: dict) -> bool:
    """At least two sample-sheet groups with a finite median classified share, and those medians not all equal.
    A group with no median (None) or a NaN/infinite one is ignored: it cannot show a difference."""
    finite = [m for v in res["classified_pct_by_group"].values()
              if isinstance(m := v.get("median"), (int, float)) and math.isfinite(m)]
    return len(finite) >= 2 and len(set(finite)) > 1


def _polyg_counts(res: dict) -> str:
    """The per-run polyG outcome without the rule, which the Read QC settings table already gives."""
    text = res["polyg_summary"]
    _, sep, tail = text.partition(": enabled in ")
    return f"enabled in {tail}" if sep else text


def limitations(res: dict) -> list[str]:
    """One caveat per bullet, only those this run's data or settings triggered. Statements that hold for every
    run are in SKILL.md "Method limits (apply to every run)"; [] means the report has no Limitations section."""
    out: list[str] = []
    classified = _classified(res)
    if classified and res["read_qc_status"] != "run":
        text = read_qc_text(res["read_qc_status"])
        out.append(f"{text[0].upper()}{text[1:]}. Adapters and low-quality bases were not trimmed before "
                   "classification.")
    out += confidence_caveats(res)
    if groups_differ(res):
        out.append("Unequal database coverage between groups can create or hide differences. See Classified "
                   "share by group.")
    qc = _fastp_ran(res)
    if qc:
        n_binned = sum(str(r.get("quality_scores") or "").startswith("binned") for r in qc)
        if n_binned:
            out.append(f"Quality scores are binned in {n_binned} sample(s). fastp's quality filter (-q 15, -u 40) "
                       "is coarse on binned scores.")
            out.append(f"The bin-to-Q mapping is unverified, and the binned cut-off is a {PROPOSED}.")
        if any(r.get("quality_placeholder") for r in qc):
            out.append("Where quality scores are placeholders, fastp's quality filter is not meaningful.")
        out += [(f"fastp ran with its own defaults. Its minimum read length of 15 (fastp default, {PROPOSED}) is "
                "below the k-mer length of standard Kraken2 builds."),
                f"polyG trimming {_polyg_counts(res)}. fastp's rule is in Read QC settings."]
        if any(r.get("total_fragments") is not None for r in qc):
            out.append("The Homo sapiens estimate is computed after fastp and depends on read QC.")
    out += confidence_warnings(res) + sheet_not_in_warnings(res)
    return out


def not_assessed(res: dict, summary: dict) -> list[str]:
    """Only what this run did not do (word for word as in result.json data.warnings); [] means the report has no
    Not assessed section. What no run assesses is listed in SKILL.md "Not assessed in any run" (6 Dec 2026)."""
    extra = [not_run_sentence(res)] if not_run_sentence(res) else []
    return extra + sheet_only_warnings(res) + nothing_profiled_warnings(res, summary)


def defaults_rows(data: dict) -> list[list[str]]:
    return [[d["name"], d["value"], d["basis"] or "no source yet"] for d in data["defaults_awaiting_signoff"]]


def defaults_markdown(data: dict) -> list[str]:
    """One compact section: each open default once, with the value used in this run."""
    L = [f"## {DEFAULTS_TITLE}", "", DEFAULTS_INTRO, ""]
    L += [f"- **{d['name']}**: {d['value']}" + (f"; basis: {d['basis']}" if d["basis"] else "")
          for d in data["defaults_awaiting_signoff"]]
    return L


def _md_table(headers: list[str], rows: list[list[str]]) -> list[str]:
    def cell(c: str) -> str:
        return c.replace("|", "\\|")
    return (["| " + " | ".join(headers) + " |", "|" + "---|" * len(headers)]
            + ["| " + " | ".join(cell(c) for c in r) + " |" for r in rows])


COMMANDS_NOTE = ("`$KRAKEN2_DB` = the database directory above; read paths are shown relative to the input folder; "
                 "`.tmp_mrp/` = a temporary folder under --output, removed after each sample; `READ_LENGTH` = "
                 "chosen from the trimmed reads after fastp.")
# report.html only: long reference records (the command list, the fastp settings table) are collapsed in a
# native <details> block, closed on screen, expanded for printing. report.md keeps them in full.
DETAILS_CSS = """
details.record-details { margin: 8px 0 16px; border: 1px solid #d0d7de; border-radius: 8px; padding: 6px 12px; }
details.record-details > summary { cursor: pointer; font-weight: 600; }
@media print {
  details.record-details > *, details.record-details::details-content { display: block; content-visibility: visible; }
}
"""
# Opens every collapsed record before printing and restores it after (CSS alone cannot open <details> in
# every browser). Presentation only; no content is added or removed.
PRINT_OPEN_JS = ("<script>(function(){var o=[];addEventListener('beforeprint',function(){"
                 "document.querySelectorAll('details.record-details:not([open])').forEach(function(d){"
                 "d.open=true;o.push(d);});});addEventListener('afterprint',function(){"
                 "o.forEach(function(d){d.open=false;});o=[];});})();</script>")


def _plural(n: int, word: str) -> str:
    return f"{n} {word}" + ("" if n == 1 else "s")


def _code_html(text: str) -> str:
    return re.sub(r"`([^`]+)`", r"<code>\1</code>", html.escape(text, quote=False))


def _table_html(headers: list[str], rows: list[list[str]]) -> str:
    return ('<div class="table-wrap"><table><thead><tr>' + "".join(f"<th>{html.escape(h)}</th>" for h in headers)
            + "</tr></thead><tbody>" + "".join("<tr>" + "".join(f"<td>{html.escape(str(c))}</td>" for c in r)
                                               + "</tr>" for r in rows) + "</tbody></table></div>")


def _details_html(summary: str, inner: str) -> str:
    return f'<details class="record-details"><summary>{html.escape(summary)}</summary>{inner}</details>'


def render_markdown(res: dict, summary: dict, data: dict, items: dict, out_label: str) -> str:
    L = [f"# {TITLE}", ""]
    L += [f"**{k}**: {v}  " for k, v in items.items()]
    L.append("")
    L += ["## Read QC (fastp)", "", f"Status: {read_qc_line(res)}. Not deduplicated.", ""]
    L += _md_table(QC_HEADERS, qc_rows(res)) + [""]
    L += [("Pairs are read pairs (reads for single-end). fastp keeps a pair only when both mates pass. The Bracken "
          "kmer_distrib is chosen from the read lengths after trimming when fastp ran."), ""]
    if data["read_qc"]["settings"]:
        L += ["### Read QC settings", ""] + _md_table(["Setting", "Value", "Label", "Note"], settings_rows(data)) + [""]
    L += ["## Classification (Kraken2 + Bracken)", ""] + _md_table(CLASS_HEADERS, class_rows(res)) + [""]
    L += [f"- {x}" for x in class_notes(res)] + [""]
    if res["classified_pct_by_group"]:
        L += ["## Classified share by group", ""]
        L += _md_table(["Group", "Samples", "Min classified %", "Max classified %", "Median classified %"],
                       group_rows(res)) + ["", GROUP_NOTE, ""]
    L += ["## Read QC gates (warn-only)", ""]
    L += _md_table(["Gate", "Threshold", "Count used", "Action", "Samples flagged", "Status"], gate_rows(data)) + [""]
    L += ["## Commands" + (" run" if res["state"] == "run" else " planned (not run)"), "",
          COMMANDS_NOTE, "", "```bash"]
    for sid, cmds in res["plans"].items():
        L += [f"# {sid}"] + cmds
    if not res["plans"]:
        L.append("# no sample passed the input checks")
    L += ["```", ""]
    L += ["## Next step", ""]
    nxt = next_step(res, summary, out_label)
    L += [f"```bash\n{nxt}\n```" if nxt else next_step_unavailable(summary), ""]
    L += ["## Methods", "", f"- {NO_AI_LINE}", f"- {SKILL_MD_POINTER}", ""]
    L += defaults_markdown(data) + [""]
    lims = limitations(res)
    if lims:
        L += ["## Limitations", ""] + [f"- {x}" for x in lims] + [""]
    missing = not_assessed(res, summary)
    if missing:
        L += ["## Not assessed", ""] + [f"- {x}" for x in missing] + [""]
    L += ["## Disclaimer", "", f"*{DISCLAIMER}*", ""]
    return "\n".join(L)


def render_html(res: dict, summary: dict, data: dict, items: dict, version: str,
                out_label: str) -> str:
    b = HtmlReportBuilder(TITLE, f"{SKILL_NAME} v{version}", extra_css=DETAILS_CSS)
    b.add_header_block(TITLE, f"Status: {status_text(res, summary)}")
    b.add_metadata(items)

    def level(n: int, bad: str) -> str:
        return bad if n else "standard"

    b.add_summary_cards([
        ("Samples found", summary["samples_found"], "indeterminate"),
        ("Profiled", summary["samples_profiled"], "standard"),
        ("Excluded", summary["samples_excluded"], level(summary["samples_excluded"], "avoid")),
        ("Not run", summary["samples_not_run"], level(summary["samples_not_run"], "caution")),
        ("Read QC by fastp", summary["samples_read_qc_fastp"], "indeterminate"),
        ("Placeholder qualities", summary["quality_placeholder_samples"],
         level(summary["quality_placeholder_samples"], "caution")),
        ("Too few reads (warn)", summary["low_reads_warning_samples"], level(summary["low_reads_warning_samples"], "caution")),
        ("Mostly human (warn)", summary["host_warning_samples"], level(summary["host_warning_samples"], "caution")),
    ])
    b.add_section("Read QC (fastp)")
    b.add_paragraph(f"Status: {read_qc_line(res)}. Not deduplicated.")
    b.add_table(QC_HEADERS, qc_rows(res))
    if data["read_qc"]["settings"]:
        b.add_section("Read QC settings", level=3)
        rows = settings_rows(data)
        b.add_raw_html(_details_html(f"Read QC settings ({_plural(len(rows), 'setting')}) - show",
                                     _table_html(["Setting", "Value", "Label", "Note"], rows)))
    b.add_section("Classification (Kraken2 + Bracken)")
    b.add_table(CLASS_HEADERS, class_rows(res))
    for x in class_notes(res):
        b.add_paragraph(x)
    if res["classified_pct_by_group"]:
        b.add_section("Classified share by group")
        b.add_table(["Group", "Samples", "Min classified %", "Max classified %", "Median classified %"], group_rows(res))
        b.add_paragraph(GROUP_NOTE)
    b.add_section("Read QC gates (warn-only)")
    b.add_table(["Gate", "Threshold", "Count used", "Action", "Samples flagged", "Status"], gate_rows(data))
    b.add_section("Commands" + (" run" if res["state"] == "run" else " planned (not run)"))
    cmds = [[sid, c] for sid, cs in res["plans"].items() for c in cs]
    label = "Commands run" if res["state"] == "run" else "Commands planned, not run"
    b.add_raw_html(_details_html(
        f"{label} ({_plural(len(cmds), 'command')}) - show",
        f"<p>{_code_html(COMMANDS_NOTE)}</p>"
        + _table_html(["Sample", "Command ($KRAKEN2_DB = database above; .tmp_mrp/ = temporary folder)"],
                      cmds or [["-", "no sample passed the input checks"]])))
    b.add_section("Next step")
    b.add_paragraph(next_step(res, summary, out_label) or next_step_unavailable(summary))
    b.add_section("Methods")
    b.add_paragraph(NO_AI_LINE)
    b.add_paragraph(SKILL_MD_POINTER)
    b.add_section(DEFAULTS_TITLE)
    b.add_paragraph(DEFAULTS_INTRO)
    b.add_table(DEFAULTS_HEADERS, defaults_rows(data))
    lims = limitations(res)
    if lims:
        b.add_section("Limitations")
        for x in lims:
            b.add_paragraph(x)
    missing = not_assessed(res, summary)
    if missing:
        b.add_section("Not assessed")
        for x in missing:
            b.add_paragraph(x)
    b.add_disclaimer()
    b.add_footer_block(SKILL_NAME, version)
    b.add_raw_html(PRINT_OPEN_JS)
    return b.render()


# --------------------------------------------------------------------------- files

def write_summary_table(out: Path, res: dict) -> Path:
    (out / "tables").mkdir(parents=True, exist_ok=True)
    rows = [{**{k: r.get(k) for k in SUMMARY_COLUMNS}, "files": ";".join(r["files"])} for r in res["records"]]
    path = out / "tables" / "read_summary.csv"
    pd.DataFrame(rows, columns=SUMMARY_COLUMNS).to_csv(path, index=False, lineterminator="\n")
    return path


def write_repro_bundle(out: Path, args, input_path: Path, sheet_path: Path | None, db: Path | None, res: dict,
                       script_path: Path, repo_root: Path, checksum: str, outputs: list[Path]) -> list[Path]:
    out = out.resolve()
    cli: list = ["--demo"] if args.demo else ["--input", ReproPath(input_path.resolve(), anchor="repo_root")]
    if sheet_path is not None and (args.metadata or not args.demo):
        cli += ["--metadata", ReproPath(Path(sheet_path).resolve(), anchor="repo_root")]
    if db is not None:
        cli += ["--kraken2-db", ReproPath(Path(db).resolve(), anchor="repo_root")]
    p = res["params"]
    cli += ["--confidence", str(p["confidence"]), "--bracken-threshold", str(p["bracken_threshold"]),
            "--threads", str(p["threads"])]
    if p["read_length"]:
        cli += ["--read-length", str(p["read_length"])]
    if p["skip_fastp"]:
        cli.append("--skip-fastp")
    if p["subsampling"] != "not stated":  # free text: the helper writes plain strings verbatim
        cli += ["--subsample-note", shlex.quote(p["subsampling"])]
    if args.check:
        cli.append("--check")
    cli += ["--output", ReproPath(out, anchor="output_dir")]
    db_info = res["database"]
    preflight = ["# " + "; ".join(_tool_line(res["tools"], t) for t in ("kraken2", "bracken", "fastp")),
                 f"# Read QC: {read_qc_line(res)}",
                 f"# Kraken2 database: {db_info['name'] or 'not given'} (version {db_info['version']}; "
                 f"inspect.txt SHA-256 {db_info['inspect_sha256'] or 'not present'})"]
    commands = write_portable_commands_sh(out, ReproCommand(
        script_path=script_path.relative_to(repo_root), args=cli, preflight=preflight,
        comment=f"Reproduce this ClawBio microbiome-read-profiler run. Input SHA-256: {checksum}"),
        repo_root=repo_root)
    conda = []
    for t in ("kraken2", "bracken", "fastp"):
        info = res["tools"][t]
        if t == "fastp" and not res["use_fastp"]:
            continue
        ver = info.get("package_version") or (info["version"] if info["found"] and info["version"] != "not stated"
                                              else None)
        conda.append(f"{t}={ver}" if ver else t)
    env = write_environment_yml(out, "clawbio-microbiome-read-profiler",
                                pip_deps=[(f"pandas=={_pkg_version('pandas')}")], conda_deps=conda,
                                channels=["conda-forge", "bioconda"])
    checks = write_checksums([Path(x).resolve() for x in (*outputs, commands, env)], out, anchor=out)
    return [commands, env, checks]


def write_outputs(*, out: Path, res: dict, summary: dict, data: dict, datasets, checksum: str, version: str,
                  args, input_path: Path, sheet_path: Path | None, db: Path | None, script_path: Path,
                  repo_root: Path, is_demo: bool) -> list[Path]:
    """Writes every output. Lists (and checksums) only the files this run wrote: res['run_files']."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    out_label = out.name
    written: list[Path] = [out / rel for rel in res["run_files"] if rel != "sample_sheet.csv"]
    if sheet_path is not None:
        shutil.copyfile(sheet_path, out / "sample_sheet.csv")
        written.append(out / "sample_sheet.csv")
    written.append(write_summary_table(out, res))
    # Warnings live in result.json (data.warnings), not in a report block (team decision, 6 Dec 2026).
    data = {**data, "warnings": warnings_list(res, summary)}
    written.append(write_result_json(out, SKILL_NAME, version, summary, data, input_checksum=checksum,
                                     datasets=datasets, status=res["status"], ok=res["state"] == "run"))
    items = header_items(res, summary, checksum, is_demo, version)
    (out / "report.md").write_text(render_markdown(res, summary, data, items, out_label))
    written.append(out / "report.md")
    written.append(write_html_report(out, "report.html",
                                     render_html(res, summary, data, items, version, out_label)))
    written += write_repro_bundle(out, args, input_path, sheet_path, db, res, script_path, repo_root, checksum,
                                  written)
    return written


def print_summary(res: dict, summary: dict, written: list[Path], out: Path) -> None:
    print("ClawBio Microbiome Read Profiler")
    print("================================")
    print(f"Status: {status_text(res, summary)}")
    print(f"Database: {res['database']['name'] or 'not given'} (version {res['database']['version']}) · "
          + " · ".join(_tool_line(res["tools"], t) for t in ("kraken2", "bracken", "fastp")))
    print(f"Read QC: {read_qc_line(res)}. Not deduplicated.")
    print(f"Confidence {res['params']['confidence']} · Bracken -t {res['params']['bracken_threshold']} "
          f"({PROPOSED}) · subsampling: {res['params']['subsampling']}")
    print(f"Samples: {summary['samples_found']} found, {summary['samples_profiled']} profiled, "
          f"{summary['samples_excluded']} excluded, {summary['samples_not_run']} not run")
    for r in res["records"]:
        qc = (f"fastp {_n(r['fragments_before_qc'])} -> {_n(r['fragments_after_qc'])} pairs, "
              if r["read_qc"] == "fastp" else "")
        flag = " [placeholder qualities]" if r["quality_placeholder"] else ""
        if r["total_fragments"] is not None:
            print(f"  {r['sample_id']}: {r['layout']}, {qc}{_n(r['total_fragments'])} fragments, classified "
                  f"{_pct(r['classified_pct'])}%, Homo sapiens (Kraken2 estimate) {_pct(r['host_pct'])}%, "
                  f"Bracken reads after host removal {_n(r['bracken_reads_after_host_removal'])}, {r['status']}"
                  + (f" ({r['reason_code']})" if r["reason_code"] else "") + flag)
        else:
            print(f"  {r['sample_id']}: {r['layout']}, {qc}{r['status']}"
                  + (f": {r['reason_code']}" if r["reason_code"] else f" ({r['reason']})" if r["reason"] else "")
                  + flag)
    for g, v in res["classified_pct_by_group"].items():
        print(f"  group {g}: classified {_pct(v['min'])}-{_pct(v['max'])}% (n={v['n']})")
    if res["plans"] and res["state"] != "run":
        print("\nPlanned commands (not run; $KRAKEN2_DB = the database directory):")
        for sid, cmds in res["plans"].items():
            for c in cmds:
                print(f"  {c}")
    print(PROCESSING_NOT_RUN)
    for notice in housekeeping_notices(res):
        print(f"Notice: {notice}")
    print("\nFiles written:")
    for p in written:
        try:
            print(f"  {Path(p).resolve().relative_to(out.resolve())}")
        except ValueError:
            print(f"  {p}")
    print(f"\nOutput directory: {out}")
    if summary["samples_profiled"] and cohort_stats_installed():
        sheet = str((out / "sample_sheet.csv")) if res["sample_sheet"] else "<sample_sheet.csv>"
        print("\nNext step:\n  uv run python " + COHORT_SCRIPT + f" --input {out / 'bracken'} --metadata {sheet} "
              f"--profiler-record {out / 'result.json'} --output out/microbiome-cohort-stats")
    else:
        print(f"\nNext step: {next_step_unavailable(summary)}")
    print(f"\n{DISCLAIMER}")
