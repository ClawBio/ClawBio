#!/usr/bin/env python3
"""ClawBio microbiome-read-profiler: shotgun FASTQ -> fastp -> Kraken2 -> Bracken -> one species table per sample.

Input: a directory of FASTQ files (paired, interleaved or single-end) or one FASTQ file, an
optional sample sheet, and a Kraken2 database with Bracken kmer_distrib files. Output: report.md,
report.html, result.json, tables/read_summary.csv, fastp/, kreports/, bracken_raw/, bracken/ (input
for microbiome-cohort-stats), sample_sheet.csv (copy) and reproducibility/ under --output.

Method, defaults and sources: SKILL.md. Values marked TODO(science-lead) are proposed defaults,
not yet signed off; the report says so. Deterministic; no network access.

Usage:
    uv run python skills/microbiome-read-profiler/microbiome_read_profiler.py --demo --output out/mrp
    uv run python skills/microbiome-read-profiler/microbiome_read_profiler.py \
        --input <fastq_dir/> --kraken2-db <db_dir> --output <dir> [--metadata sheet.csv] [--check]
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import io
import os
import shlex
import shutil
import statistics
import sys
import tempfile
from pathlib import Path

import pandas as pd

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from clawbio.common.checksums import sha256_file  # noqa: E402
from clawbio.common.report import Dataset, skill_version  # noqa: E402


def _load_sibling(module_name: str, file_name: str):
    if module_name in sys.modules:
        return sys.modules[module_name]
    spec = importlib.util.spec_from_file_location(module_name, SKILL_DIR / file_name)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = mod
    try:
        spec.loader.exec_module(mod)
    except BaseException:
        sys.modules.pop(module_name, None)
        raise
    return mod


fq = _load_sibling("microbiome_read_profiler_fastq", "microbiome_read_profiler_fastq.py")
tools = _load_sibling("microbiome_read_profiler_tools", "microbiome_read_profiler_tools.py")
fastp = _load_sibling("microbiome_read_profiler_fastp", "microbiome_read_profiler_fastp.py")
outdir = _load_sibling("microbiome_read_profiler_outdir", "microbiome_read_profiler_outdir.py")
report = _load_sibling("microbiome_read_profiler_report", "microbiome_read_profiler_report.py")

SKILL_NAME = "microbiome-read-profiler"
DEMO_DIR = SKILL_DIR / "demo"
TMP_PREFIX = ".tmp_mrp_"        # temporary folder under --output, created new by each run (mkdtemp)
TMP_SHOWN = ".tmp_mrp"          # how that folder is shown in planned commands

# --------------------------------------------------------------------------- parameters
# TODO(science-lead): Kraken2 confidence. 0.0 = Kraken2's own default (`kraken2 --help`, 2.17.x).
# claw-metagenomics uses 0.2, which classified 1.15% of a real run on Standard-8 (SKILL.md Gotchas).
DEFAULT_CONFIDENCE = 0.0
# TODO(science-lead): Bracken minimum reads. 10 = Bracken README default for -t, and the value the
# bracken 3.1 script sets (THRESHOLD=10, Homebrew bracken 3.1 line 30), although its usage text says 0.
DEFAULT_BRACKEN_THRESHOLD = 10
# TODO(science-lead): "mostly human" read QC gate, warn-only, never excludes. 90% = "max % human
# (proposed 90%)" in the team spec (knowledge/microbiome-skill-spec.md, Half 1); no published source.
# Count used: Homo sapiens reads (Kraken2 estimate) / Kraken2 fragments.
HOST_WARN_PCT = 90.0
# TODO(science-lead): "too few reads" read QC gate, warn-only here. 50,000 = microbiome-cohort-stats'
# MIN_READS gate (adapted from Ferretti et al. 2018, whose cut was on post-QC reads), applied to the
# same quantity that skill gates on: summed Bracken new_est_reads after the Homo sapiens row is removed.
MIN_BRACKEN_READS_WARN = 50_000
# TODO(science-lead): unclassified-share limit. Not set: the share is always reported, never gated.
UNCLASSIFIED_WARN_PCT: float | None = None

# Reason codes beyond those in the fastq / tools modules
KRAKEN2_FAILED = "kraken2_failed"
BRACKEN_FAILED = "bracken_failed"
NO_BRACKEN_OUTPUT = "no_bracken_output"
EMPTY_BRACKEN_OUTPUT = "empty_bracken_output"
NO_READS_CLASSIFIED = "no_reads_classified"
FASTP_FAILED = "fastp_failed"
NO_READS_AFTER_QC = "no_reads_after_qc"

REASON_TEXT = {
    **fq.REASON_TEXT,
    tools.NO_KMER_DISTRIB: "no Bracken kmer_distrib file for the requested or any read length",
    tools.READ_LENGTH_UNKNOWN: "read length could not be measured",
    KRAKEN2_FAILED: "Kraken2 exited with an error or wrote no readable report",
    BRACKEN_FAILED: "Bracken exited with an error",
    NO_BRACKEN_OUTPUT: "Bracken wrote no species table (e.g. too few reads classified at species level)",
    EMPTY_BRACKEN_OUTPUT: "Bracken species table has no species rows",
    NO_READS_CLASSIFIED: "Kraken2 classified no reads; Bracken not run (it stops with 'no reads found')",
    FASTP_FAILED: "fastp exited with an error or wrote no readable JSON report",
    NO_READS_AFTER_QC: "no read (pair) passed fastp's filters",
}
ALL_REASON_CODES = sorted(REASON_TEXT)
SAMPLE_TYPES = {"sample", "negative_control", "positive_control"}
PLACEHOLDER_TEXT = "quality scores are placeholders: quality filtering is not meaningful for this sample"


class InputError(ValueError):
    """Invalid user input: the run stops with a message naming the problem."""


# --------------------------------------------------------------------------- inputs

def read_sample_sheet(path: Path) -> pd.DataFrame:
    """Sample sheet CSV as microbiome-cohort-stats reads it: '#' lines are comments;
    sample_id, group, sample_type required; sample_type in the three allowed values."""
    lines = [ln for ln in Path(path).read_text().splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        raise InputError(f"{path.name}: sample sheet is empty")
    df = pd.read_csv(io.StringIO("\n".join(lines)), dtype=str, keep_default_na=False)
    df.columns = [str(c).strip() for c in df.columns]
    missing = [c for c in ("sample_id", "group", "sample_type") if c not in df.columns]
    if missing:
        raise InputError(f"{path.name}: missing required column(s): {', '.join(missing)}")
    df = df.apply(lambda col: col.str.strip())
    if (df["sample_id"] == "").any():
        raise InputError(f"{path.name}: a row has an empty sample_id")
    bad = sorted(set(df["sample_type"]) - SAMPLE_TYPES)
    if bad:
        raise InputError(f"{path.name}: invalid sample_type value(s) {bad}; allowed: {', '.join(sorted(SAMPLE_TYPES))}")
    dups = sorted(df.loc[df["sample_id"].duplicated(), "sample_id"].unique())
    if dups:
        raise InputError(f"{path.name}: duplicate sample_id(s): {', '.join(dups)}")
    return df


def sheet_label(path: Path | None) -> str | None:
    if path is None:
        return None
    first = Path(path).read_text().splitlines()[:1]
    return first[0].lstrip("#").strip() if first and first[0].upper().startswith("# SYNTHETIC") else None


def input_checksum(files: list[Path], sheet: Path | None) -> str:
    """SHA-256 over '<sha256>  <file name>' lines of every FASTQ (sorted by name) and the sheet."""
    lines = [f"{sha256_file(p)}  {p.name}" for p in sorted(files, key=lambda p: p.name)]
    if sheet is not None:
        lines.append(f"{sha256_file(sheet)}  {sheet.name}")
    return hashlib.sha256("\n".join(lines).encode()).hexdigest()


def resolve_database(arg: str | None, *, use_env: bool = True) -> tuple[Path | None, str]:
    """--kraken2-db, else $KRAKEN2_DB (not for --demo: the demo must not depend on the machine)."""
    if arg:
        return Path(arg).expanduser(), "--kraken2-db"
    env = os.environ.get("KRAKEN2_DB", "").strip() if use_env else ""
    if env:
        return Path(env).expanduser(), "$KRAKEN2_DB"
    return None, "not given"


def read_qc_plan(tool_info: dict, skip: bool) -> tuple[bool, str]:
    """(fastp will be used, run-level read-QC status)."""
    if skip:
        return False, "not run: --skip-fastp"
    if not tool_info["fastp"]["found"]:
        return False, "not run: fastp not found"
    return True, "run"


# --------------------------------------------------------------------------- per-sample steps

def new_record(s, params: dict, db_info: dict, read_qc: str) -> dict:
    return {"sample_id": s.sample_id, "layout": "paired" if s.layout == "paired" else "unknown",
            "files": [p.name for p in s.files], "reads_scanned": None, "read_length_measured": None,
            "quality_placeholder": None, "quality_characters": None, "quality_scores": None, "read_qc": read_qc, "fragments_before_qc": None,
            "fragments_after_qc": None, "fragments_passing_qc_pct": None, "mean_length_before_qc": None,
            "mean_length_after_qc": None, "read_length_after_qc": None, "deduplicated": False,
            "polyg_trimming": "fastp not run",
            "fastp_json": None, "read_length_bracken": None, "kmer_distrib": None,
            "reads_shorter_than_kmer_distrib_pct": None, "total_fragments": None, "classified": None,
            "classified_pct": None, "unclassified": None, "unclassified_pct": None, "host_reads_measured": None,
            "host_reads_kraken2_estimate": None, "host_pct": None, "bracken_host_reads_removed": None, "bracken_species": None,
            "species_taxa_kraken2": None, "species_taxa_bracken": None, "bracken_reads_after_host_removal": None,
            "host_warning": False, "low_reads_warning": False, "confidence": params["confidence"],
            "database": db_info["name"], "database_version": db_info["version"],
            "subsampling": params["subsampling"], "status": "pending", "reason_code": None, "reason": None,
            "detail": None}


def exclude(rec: dict, code: str, detail: str | None = None) -> dict:
    rec.update(status="excluded", reason_code=code, reason=REASON_TEXT.get(code, code), detail=detail)
    return rec


def scan_sample(s, rec: dict) -> dict[int, int]:
    """Integrity scan and layout. Sets rec layout, reads_scanned, read_length_measured,
    quality_placeholder; returns the read-length distribution."""
    if s.problem:
        exclude(rec, s.problem)
        return {}
    if s.layout == "paired":
        res = fq.scan_pair(*s.files)
    elif fq.detect_interleaved(s.files[0]):
        rec["layout"] = "interleaved"
        res = fq.scan_interleaved(s.files[0])
    else:
        rec["layout"] = "single-end"
        res = fq.scan_file(s.files[0])
    rec["reads_scanned"] = res.records
    rec["read_length_measured"] = fq.modal_length(res.lengths)
    if not res.ok:
        exclude(rec, res.reason, res.detail)
        return res.lengths
    chars = fq.quality_characters(s.files)
    rec["quality_characters"] = chars
    rec["quality_placeholder"] = len(chars) == 1   # same rule as fq.quality_is_placeholder
    rec["quality_scores"] = report.quality_label(chars)
    return res.lengths


def _scrub(text: str, paths: list[Path | None]) -> str:
    """Remove absolute paths from tool messages kept in shared outputs."""
    for p in paths:
        if p is not None:
            text = text.replace(str(Path(p).resolve()), Path(p).name).replace(str(p), Path(p).name)
    return text.replace(str(Path.home()), "~")


def read_files_for(s, rec: dict, tmp: Path) -> tuple[list[Path], bool, bool]:
    """(absolute read files, paired, gzip) as the tools will see them; interleaved files are split
    into `tmp`. Absolute paths: a file named '-x.fastq' can never be read as an option."""
    if rec["layout"] == "interleaved":
        r1, r2 = tmp / f"{s.sample_id}_1.fastq", tmp / f"{s.sample_id}_2.fastq"
        fq.deinterleave(s.files[0], r1, r2)
        return [r1.resolve(), r2.resolve()], True, False
    files = [Path(p).resolve() for p in s.files]
    return files, rec["layout"] == "paired", all(fq.is_gzip(p) for p in files)


def choose_length(rec: dict, lengths: dict[int, int], available: list[int], requested: int | None) -> bool:
    """Set the Bracken read length from a length distribution; False (sample excluded) if impossible."""
    length, why = tools.choose_read_length(fq.modal_length(lengths), available, requested)
    if why:
        exclude(rec, why)
        return False
    rec["read_length_bracken"] = length
    rec["kmer_distrib"] = f"database{length}mers.kmer_distrib"
    rec["reads_shorter_than_kmer_distrib_pct"] = tools.reads_shorter_pct(lengths, length)
    return True


def run_fastp(s, rec: dict, reads: list[Path], paired: bool, sdir: Path, out: Path, params: dict,
              scrub_paths: list) -> list[Path] | None:
    """fastp on one sample; returns the trimmed read files, or None when the sample is excluded."""
    sid = s.sample_id
    outs = [sdir / f"{sid}_qc_1.fastq", sdir / f"{sid}_qc_2.fastq"] if paired else [sdir / f"{sid}_qc.fastq"]
    jpath, hpath = sdir / f"{sid}.fastp.json", sdir / f"{sid}.fastp.html"
    try:
        tools.run_command(fastp.fastp_command(reads, outs, jpath, hpath, params["threads"]), f"fastp {sid}",
                          critical=True)
        parsed = fastp.parse_fastp_json(jpath, paired=paired)
    except (RuntimeError, OSError, ValueError) as exc:
        exclude(rec, FASTP_FAILED, _scrub(str(exc), scrub_paths))
        return None
    (out / "fastp").mkdir(exist_ok=True)
    known = [*reads, *outs, jpath, hpath, sdir, *(Path(p).resolve() for p in scrub_paths if p is not None)]
    fastp.write_scrubbed_json(jpath, out / "fastp" / f"{sid}.json", paths=known)
    rec.update(read_qc="fastp", fastp_json=f"fastp/{sid}.json",
               polyg_trimming=fastp.polyg_status(fq.first_read_name(reads[0])),
               fragments_before_qc=parsed["fragments_before"],
               fragments_after_qc=parsed["fragments_after"], fragments_passing_qc_pct=parsed["passing_pct"],
               mean_length_before_qc=parsed["mean_length_before"], mean_length_after_qc=parsed["mean_length_after"])
    if not parsed["fragments_after"]:
        exclude(rec, NO_READS_AFTER_QC)
        return None
    if not all(p.is_file() for p in outs):  # fastp exited 0 and counted passing reads, but wrote none
        exclude(rec, FASTP_FAILED, "no trimmed reads written")
        return None
    return outs


def classify(s, rec: dict, reads: list[Path], paired: bool, gz: bool, db: Path, out: Path, params: dict,
             scrub_paths: list, bracken_lengths: set) -> dict:
    """Kraken2 -> Bracken -> Homo sapiens row, on reads already checked (and trimmed, if fastp ran)."""
    sid = s.sample_id
    kdir, rawdir, bdir = (out / d for d in ("kreports", "bracken_raw", "bracken"))
    for d in (kdir, rawdir, bdir):
        d.mkdir(exist_ok=True)
    kreport = (kdir / f"{sid}.kreport").resolve()
    try:
        tools.run_command(tools.kraken2_command(db.resolve(), params["threads"], params["confidence"], reads,
                                                paired=paired, gz=gz, report=kreport),
                          f"Kraken2 {sid}", critical=True)
    except RuntimeError as exc:
        return exclude(rec, KRAKEN2_FAILED, _scrub(str(exc), scrub_paths))
    if not kreport.is_file():
        return exclude(rec, KRAKEN2_FAILED, "no report file")
    try:
        k = tools.parse_kreport(kreport)
    except ValueError as exc:
        return exclude(rec, KRAKEN2_FAILED, _scrub(str(exc), scrub_paths))
    rec.update(total_fragments=k["total"], classified=k["classified"], classified_pct=k["classified_pct"],
               unclassified=k["unclassified"], unclassified_pct=k["unclassified_pct"],
               host_reads_measured=k["host"], host_reads_kraken2_estimate=k["host"], host_pct=k["host_pct"], species_taxa_kraken2=k["species_taxa"])
    rec["host_warning"] = k["host_pct"] is not None and k["host_pct"] > HOST_WARN_PCT
    if not k["classified"]:
        return exclude(rec, NO_READS_CLASSIFIED)

    raw = (rawdir / f"{sid}.bracken").resolve()
    bracken_lengths.add(rec["read_length_bracken"])
    try:
        tools.run_command(tools.bracken_command(db.resolve(), kreport, raw, (kdir / f"{sid}.bracken.kreport").resolve(),
                                                rec["read_length_bracken"], params["bracken_threshold"]),
                          f"Bracken {sid}", critical=True)
    except RuntimeError as exc:
        return exclude(rec, BRACKEN_FAILED, _scrub(str(exc), scrub_paths))
    if not raw.is_file():
        return exclude(rec, NO_BRACKEN_OUTPUT)
    clean = bdir / f"{sid}.bracken"
    try:
        rec["bracken_host_reads_removed"] = tools.strip_host_row(raw, clean)
        rec["species_taxa_bracken"] = tools.bracken_totals(raw)[0]
        species, kept_reads = tools.bracken_totals(clean)
    except ValueError as exc:
        return exclude(rec, BRACKEN_FAILED, str(exc))
    rec.update(bracken_species=species, bracken_reads_after_host_removal=kept_reads,
               low_reads_warning=kept_reads < MIN_BRACKEN_READS_WARN)
    if species == 0:
        clean.unlink()
        return exclude(rec, EMPTY_BRACKEN_OUTPUT)
    rec.update(status="profiled", reason=None)
    return rec


def run_sample(s, rec: dict, lengths: dict[int, int], db: Path, db_lengths: list[int], out: Path,
               tmp_root: Path, params: dict, use_fastp: bool, scrub_paths: list, bracken_lengths: set) -> dict:
    """fastp (optional) -> Kraken2 -> Bracken for one sample that passed the scan. The sample's
    temporary folder is removed afterwards, also on failure."""
    sdir = tmp_root / s.sample_id
    sdir.mkdir()
    try:
        reads, paired, gz = read_files_for(s, rec, sdir)
        if use_fastp:
            trimmed = run_fastp(s, rec, reads, paired, sdir, out, params, scrub_paths)
            if trimmed is None:
                return rec
            reads, gz = [p.resolve() for p in trimmed], False
            lengths = fq.length_counts(trimmed)
            rec["read_length_after_qc"] = fq.modal_length(lengths)
        if not choose_length(rec, lengths, db_lengths, params["read_length"]):
            return rec
        return classify(s, rec, reads, paired, gz, db, out, params, scrub_paths, bracken_lengths)
    finally:
        shutil.rmtree(sdir, ignore_errors=True)


def sample_outputs(sid: str, out: Path) -> list[str]:
    """Per-sample files this run wrote for `sid` (relative to --output)."""
    cands = [f"fastp/{sid}.json", f"kreports/{sid}.kreport", f"kreports/{sid}.bracken.kreport",
             f"bracken_raw/{sid}.bracken", f"bracken/{sid}.bracken"]
    return [c for c in cands if (out / c).is_file() and not (out / c).is_symlink()]


# --------------------------------------------------------------------------- planned commands

def _show(cmd: list[str], keep: set[str]) -> str:
    return " ".join(a if a in keep else shlex.quote(a) for a in cmd)


def planned_commands(s, rec: dict, params: dict, input_label: str, use_fastp: bool) -> list[str]:
    """fastp, Kraken2 and Bracken commands for one sample, shown without absolute paths."""
    sid = s.sample_id
    db_shown = Path("$KRAKEN2_DB")
    if rec["layout"] == "interleaved":
        reads = [Path(f"{TMP_SHOWN}/{sid}_1.fastq"), Path(f"{TMP_SHOWN}/{sid}_2.fastq")]
        paired, gz = True, False
    else:
        reads = [Path(f"{input_label}/{p.name}") for p in s.files]
        paired, gz = rec["layout"] == "paired", all(fq.is_gzip(p) for p in s.files)
    cmds = []
    if use_fastp:
        outs = ([Path(f"{TMP_SHOWN}/{sid}_qc_1.fastq"), Path(f"{TMP_SHOWN}/{sid}_qc_2.fastq")] if paired
                else [Path(f"{TMP_SHOWN}/{sid}_qc.fastq")])
        cmds.append(fastp.fastp_command(reads, outs, Path(f"{TMP_SHOWN}/{sid}.fastp.json"),
                                        Path(f"{TMP_SHOWN}/{sid}.fastp.html"), params["threads"]))
        reads, gz = outs, False
    length = str(rec["read_length_bracken"] or "READ_LENGTH")
    cmds.append(tools.kraken2_command(db_shown, params["threads"], params["confidence"], reads, paired=paired,
                                      gz=gz, report=Path(f"kreports/{sid}.kreport")))
    cmds.append(tools.bracken_command(db_shown, Path(f"kreports/{sid}.kreport"), Path(f"bracken_raw/{sid}.bracken"),
                                      Path(f"kreports/{sid}.bracken.kreport"), length, params["bracken_threshold"]))
    return [_show(c, {"$KRAKEN2_DB", length}) for c in cmds]


# --------------------------------------------------------------------------- orchestration

def run_state(tool_info: dict, db_info: dict, check: bool) -> tuple[str, list[str]]:
    missing = []
    for t in tools.TOOLS:
        if not tool_info[t]["found"]:
            missing.append(f"{t} not found")
    if not db_info["given"] or not db_info["exists"]:
        missing.append("Kraken2 database not found")
    elif db_info["problems"]:
        missing.append("Kraken2 database incomplete")
    if check:
        return "check only: not run", missing
    if missing:
        return "not run: " + " / ".join(missing), missing
    return "run", missing


def plan_length(rec: dict, lengths: dict, db_info: dict, params: dict, use_fastp: bool) -> None:
    """Before any tool runs: choose the Bracken length from the raw reads, unless fastp will run
    (then it is chosen from the trimmed reads). A requested length without its file excludes now."""
    can_choose = db_info["exists"] and not db_info["problems"]
    if not can_choose:
        rec["read_length_bracken"] = params["read_length"]
        return
    if use_fastp and params["read_length"] is None:
        return
    if params["read_length"] is not None and params["read_length"] not in db_info["kmer_distrib_lengths"]:
        exclude(rec, tools.NO_KMER_DISTRIB)
        return
    if not use_fastp:
        choose_length(rec, lengths, db_info["kmer_distrib_lengths"], params["read_length"])


def group_shares(recs: list[dict], sheet_df: pd.DataFrame | None) -> dict:
    """Classified % per sample-sheet group: n, min, max, median over samples Kraken2 reported on."""
    if sheet_df is None:
        return {}
    group_of = dict(zip(sheet_df["sample_id"], sheet_df["group"]))
    by: dict[str, list[float]] = {}
    for r in recs:
        if r["classified_pct"] is not None and r["sample_id"] in group_of:
            by.setdefault(group_of[r["sample_id"]], []).append(r["classified_pct"])
    return {g: {"n": len(v), "min": min(v), "max": max(v), "median": round(statistics.median(v), 2)}
            for g, v in sorted(by.items())}


def analyse(*, input_path: Path, files: list[Path], sheet_path: Path | None, db: Path | None, db_source: str,
            out: Path, params: dict, check: bool) -> dict:
    tool_info = tools.find_tools()
    db_info = tools.database_info(db)
    state, missing = run_state(tool_info, db_info, check)
    use_fastp, qc_status = read_qc_plan(tool_info, params["skip_fastp"])
    if use_fastp and state != "run":
        qc_status = "planned (not run)"
    input_label = input_path.name if input_path.is_dir() else input_path.parent.name
    samples = fq.discover(files)
    records, plans = [], {}
    for s in samples:
        rec = new_record(s, params, db_info, "planned (not run)" if use_fastp else qc_status)
        lengths = scan_sample(s, rec)
        if rec["status"] == "pending":
            plan_length(rec, lengths, db_info, params, use_fastp)
        records.append((s, rec, lengths))

    scrub_paths = [db, input_path, out, input_path.parent, out.resolve()]
    run_files: list[str] = []
    bracken_lengths: set[int] = set()
    if state == "run":
        tmp_root = Path(tempfile.mkdtemp(prefix=TMP_PREFIX, dir=out))
        scrub_paths.append(tmp_root)
        try:
            for s, rec, lengths in records:
                if rec["status"] == "pending":
                    run_sample(s, rec, lengths, db, db_info["kmer_distrib_lengths"], out, tmp_root, params,
                               use_fastp, scrub_paths, bracken_lengths)
                run_files += sample_outputs(s.sample_id, out)
        finally:
            shutil.rmtree(tmp_root, ignore_errors=True)
    else:
        for _s, rec, _l in records:
            if rec["status"] == "pending":
                rec.update(status="not run", reason="check only" if check else "; ".join(missing))
    for s, rec, _l in records:
        if rec["status"] in ("pending", "not run", "profiled") or rec["total_fragments"] is not None \
                or rec["read_qc"] == "fastp":
            plans[s.sample_id] = planned_commands(s, rec, params, input_label, use_fastp)

    recs = [r for _s, r, _l in records]
    sheet, sheet_df = None, None
    found_ids = [r["sample_id"] for r in recs]
    if sheet_path is not None:
        sheet_df = read_sample_sheet(sheet_path)
        ids = list(sheet_df["sample_id"])
        sheet = {"file": sheet_path.name, "rows": len(ids), "label": sheet_label(sheet_path),
                 "not_in_sheet": sorted(set(found_ids) - set(ids)),
                 "sheet_only": sorted(set(ids) - set(found_ids))}
    qc_recs = [r["polyg_trimming"] for r in recs if r["read_qc"] == "fastp"]
    return {"state": state, "status": "completed" if state == "run" else state, "missing": missing,
            "polyg_summary": fastp.polyg_summary(qc_recs) if use_fastp else "fastp not run",
            "tools": tool_info, "database": db_info, "database_source": db_source, "records": recs,
            "plans": plans, "sample_sheet": sheet, "input_label": input_label,
            "input_is_dir": input_path.is_dir(), "n_files": len(files), "params": params,
            "read_qc_status": qc_status, "use_fastp": use_fastp, "run_files": sorted(run_files),
            "bracken_lengths": sorted(bracken_lengths), "classified_pct_by_group": group_shares(recs, sheet_df)}


def build_summary(res: dict) -> dict:
    recs = res["records"]
    excluded = [r for r in recs if r["status"] == "excluded"]
    with_report = [r for r in recs if r["total_fragments"]]
    sheet = res["sample_sheet"] or {"not_in_sheet": [], "sheet_only": []}

    def med(key):
        vals = [r[key] for r in with_report if r[key] is not None]
        return round(statistics.median(vals), 2) if vals else None

    return {
        "status": res["status"],
        "samples_found": len(recs),
        "samples_profiled": sum(r["status"] == "profiled" for r in recs),
        "samples_excluded": len(excluded),
        **{f"excluded_{c}": sum(r["reason_code"] == c for r in excluded) for c in ALL_REASON_CODES},
        "samples_not_run": sum(r["status"] == "not run" for r in recs),
        "samples_not_in_sheet": len(sheet["not_in_sheet"]),
        "samples_in_sheet_only": len(sheet["sheet_only"]),
        "read_qc_status": res["read_qc_status"],
        "samples_read_qc_fastp": sum(r["read_qc"] == "fastp" for r in recs),
        "quality_placeholder_samples": sum(bool(r["quality_placeholder"]) for r in recs),
        "host_warning_samples": sum(r["host_warning"] for r in recs),
        "low_reads_warning_samples": sum(r["low_reads_warning"] for r in recs),
        "classified_pct_median": med("classified_pct"),
        "unclassified_pct_median": med("unclassified_pct"),
        "host_pct_median": med("host_pct"),
        "defaults_awaiting_signoff": len(defaults_awaiting_signoff(res)),
    }


def qc_gates(recs: list[dict]) -> list[dict]:
    status = "proposed default (listed in Defaults awaiting sign-off)"  # TODO(science-lead): both thresholds
    return [
        {"gate": "too few reads", "threshold": MIN_BRACKEN_READS_WARN,
         "count_used": "Bracken reads after host removal (sum of new_est_reads in bracken/<id>.bracken); the same "
                       "quantity and value as microbiome-cohort-stats' 50,000 gate",
         "action": "warn-only (never excludes)", "status": status,
         "samples_flagged": sum(r["low_reads_warning"] for r in recs)},
        {"gate": "mostly human", "threshold": HOST_WARN_PCT,
         "count_used": "Homo sapiens reads (Kraken2 estimate): Kraken2 clade count of taxid 9606 / Kraken2 "
                       "fragments; not an alignment-based (Hostile) count",
         "action": "warn-only (never excludes)", "status": status,
         "samples_flagged": sum(r["host_warning"] for r in recs)},
    ]


UNDER_REPRESENTATION = ("reference genomes under-represent infant, maternal/vaginal and non-Western (including "
                        "Middle Eastern) microbiomes: team statement, no source yet")  # TODO(science-lead): source


def defaults_awaiting_signoff(res: dict) -> list[dict]:
    """Working defaults without a confirmed source, each once, with the value this run used (arguments and
    constants read at call time). basis None = no source; otherwise the stated basis, still awaiting sign-off.
    Every item here is a TODO(science-lead) in the code and SKILL.md; reports list them as "proposed default"."""
    p = res["params"]
    fp = {r["setting"]: r["value"] for r in fastp.settings_record(p["threads"])}
    fastp_note = "" if res["read_qc_status"] == "run" else f"; {report.read_qc_text(res['read_qc_status'])}"
    conf = p["confidence"]
    unclassified = ("none: the classified share is reported, no sample is gated on it"
                    if UNCLASSIFIED_WARN_PCT is None else f"warn above {UNCLASSIFIED_WARN_PCT:g}% unclassified")
    read_len = (f"fixed by --read-length {p['read_length']} (rule not used)" if p["read_length"] else
                "most common read length (after fastp when it ran) -> nearest database<N>mers.kmer_distrib, "
                "ties to the shorter")
    items = [
        ("Kraken2 confidence", f"{conf}" + (f" (set by --confidence; skill default {DEFAULT_CONFIDENCE})"
                                            if conf != DEFAULT_CONFIDENCE else ""),
         "Kraken2's own default (kraken2 --help); value choice not signed off"),
        ("Bracken threshold", f"-t {p['bracken_threshold']}" + (f" (set by --bracken-threshold; skill default "
                                                                f"{DEFAULT_BRACKEN_THRESHOLD})"
                                                                if p["bracken_threshold"] != DEFAULT_BRACKEN_THRESHOLD
                                                                else ""),
         "Bracken README default for -t; value choice not signed off"),
        ("Bracken read-length rule", read_len, None),
        ("Mostly human warning share", f"> {HOST_WARN_PCT:g}% Homo sapiens reads (Kraken2 estimate), warn-only",
         None),
        ("Too few reads warning", f"< {MIN_BRACKEN_READS_WARN:,} Bracken reads after host removal, warn-only",
         "same value as microbiome-cohort-stats' gate, adapted from Ferretti et al. 2018 (a different quantity)"),
        ("Unclassified-share limit", unclassified, None),
        ("fastp minimum read length", f"{fp['length_required']} (fastp default){fastp_note}", None),
        ("fastp polyG trimming", f"fastp auto-detection only, -g not passed{fastp_note}", None),
        ("fastp adapter detection for pairs and low-complexity filter",
         f"detect_adapter_for_pe {fp['detect_adapter_for_pe']}, low_complexity_filter "
         f"{fp['low_complexity_filter']} (fastp defaults){fastp_note}", None),
        ("Quality-binning cut-off", f"2 to {report.BINNED_MAX_CHARS} distinct quality characters = binned; "
                                    "bin-to-Q mapping unverified", None),
        ("Fraction renormalisation", "fraction_total_reads in bracken/ recomputed over the non-host, "
                                     "species-level Bracken reads", None),
        ("Reference under-representation statement", UNDER_REPRESENTATION, None),
    ]
    return [{"name": n, "value": v, "basis": b} for n, v, b in items]


def build_data(res: dict) -> dict:
    db = res["database"]
    fp_tool = res["tools"]["fastp"]
    return {
        "status": res["status"],
        "not_run_reasons": res["missing"] if res["state"] != "run" else [],
        "samples": res["records"],
        "sample_sheet": res["sample_sheet"],
        "classified_pct_by_group": res["classified_pct_by_group"],
        "tools": res["tools"],
        "database": {"name": db["name"], "version": db["version"], "inspect_sha256": db["inspect_sha256"],
                     "kmer_distrib_lengths": db["kmer_distrib_lengths"], "problems": db["problems"],
                     "source": res["database_source"]},
        "parameters": res["params"],
        "read_qc": {"tool": "fastp", "status": res["read_qc_status"],
                    "version": fp_tool["version"] if fp_tool["found"] else None,
                    "settings": fastp.settings_record(res["params"]["threads"]) if res["use_fastp"] else [],
                    "polyg_trimming": res["polyg_summary"],
                    "deduplicated": False},
        "qc_gates": qc_gates(res["records"]),
        "defaults_awaiting_signoff": defaults_awaiting_signoff(res),
        "planned_commands": res["plans"],
        "run_files": res["run_files"],
        "leftover_temp_folders": res.get("leftover_temp_folders", []),
        "processing_not_run": ["Hostile host-read removal not run (host-read removal was not run by this skill)",
                               "reads were not deduplicated"]
                              + ([] if res["read_qc_status"] == "run" else [report.read_qc_text(res["read_qc_status"])]),
        "proposed_defaults_not_signed_off": {
            "confidence": DEFAULT_CONFIDENCE, "bracken_threshold": DEFAULT_BRACKEN_THRESHOLD,
            "host_warn_pct": HOST_WARN_PCT, "min_bracken_reads_warn": MIN_BRACKEN_READS_WARN,
            "unclassified_warn_pct": UNCLASSIFIED_WARN_PCT,
            "fastp_length_required": "15 (fastp default)",
            "renormalised_fraction_total_reads": "share of the non-host, species-level Bracken reads",
            "read_length_rule": "nearest kmer_distrib to the most common read length (after fastp when it runs), "
                                "ties to the shorter"},
    }


def build_datasets(res: dict) -> list[Dataset]:
    db = res["database"]
    if not db["name"]:
        return [Dataset("file://localhost", "kraken2-database", "not found")]
    version = db["version"] if db["exists"] else "not found"
    ds = [Dataset("file://localhost", db["name"], version)]
    for L in res["bracken_lengths"]:  # only lengths Bracken was actually called with
        ds.append(Dataset("file://localhost", f"{db['name']}/database{L}mers.kmer_distrib", version))
    return ds


# --------------------------------------------------------------------------- CLI

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="ClawBio microbiome-read-profiler: shotgun FASTQ -> fastp -> Kraken2 -> "
                                            "Bracken species tables per sample, with a read summary.")
    p.add_argument("--input", help="Directory of FASTQ files, or one FASTQ file")
    p.add_argument("--output", required=True, help="Output directory")
    p.add_argument("--demo", action="store_true",
                   help="Run on the bundled SYNTHETIC demo reads (threads 1; $KRAKEN2_DB ignored, pass --kraken2-db)")
    p.add_argument("--metadata", help="Optional sample sheet CSV (sample_id, group, sample_type, ...)")
    p.add_argument("--kraken2-db", help="Kraken2 database directory (default: $KRAKEN2_DB, not for --demo)")
    p.add_argument("--confidence", type=float, default=DEFAULT_CONFIDENCE,
                   help="Kraken2 --confidence (default 0.0 = Kraken2's default; proposed default, not signed off)")
    p.add_argument("--read-length", type=int, help="Bracken read length (default: measured, nearest kmer_distrib)")
    p.add_argument("--bracken-threshold", type=int, default=DEFAULT_BRACKEN_THRESHOLD,
                   help="Bracken -t minimum reads (default 10; proposed default, not signed off)")
    p.add_argument("--threads", type=int, help="Kraken2 and fastp threads (default: CPUs - 1; 1 for --demo)")
    p.add_argument("--skip-fastp", action="store_true", help="Do not run fastp read QC (profile the raw reads)")
    p.add_argument("--subsample-note", help="How the reads were subsampled, recorded per sample "
                                            "(e.g. 'first 200,000 read pairs per run'); default 'not stated'")
    p.add_argument("--check", action="store_true",
                   help="Validate inputs, tools and database and print the planned commands; run or delete nothing")
    return p


def _error(msg: str) -> int:
    print(f"Error: {msg}", file=sys.stderr)
    return 2


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.demo:
        input_path = DEMO_DIR
        sheet_path = Path(args.metadata) if args.metadata else DEMO_DIR / "sample_sheet.csv"
        print("Demo mode: SYNTHETIC random reads (not from any organism or person)\n")
    else:
        if not args.input:
            return _error("--input is required (or use --demo)")
        input_path = Path(args.input).expanduser()
        sheet_path = Path(args.metadata).expanduser() if args.metadata else None
        if not input_path.exists():
            return _error(f"input not found: {input_path.name}")
    if sheet_path is not None and not sheet_path.is_file():
        return _error(f"sample sheet not found: {sheet_path.name}")
    if not 0.0 <= args.confidence <= 1.0:
        return _error("--confidence must be between 0 and 1")
    if args.read_length is not None and args.read_length <= 0:
        return _error("--read-length must be positive")
    if args.bracken_threshold < 0:
        return _error("--bracken-threshold must be 0 or more")
    if args.threads is not None and args.threads <= 0:
        return _error("--threads must be positive")
    files = fq.list_fastq(input_path)
    if not files:
        return _error(f"no FASTQ files (.fastq, .fq, optionally .gz) found in {input_path.name}")

    out = Path(args.output)
    try:
        if sheet_path is not None:
            read_sample_sheet(sheet_path)  # validate before any work
        to_delete = outdir.prepare_output_dir(out, SKILL_NAME, check=args.check)
        out.mkdir(parents=True, exist_ok=True)
        removed = [] if args.check else outdir.delete_recorded(out, to_delete)
    except (InputError, outdir.OutputDirError) as exc:
        return _error(str(exc))

    # A run killed mid-sample leaves its .tmp_mrp_* folder (trimmed reads); it is reported, never deleted.
    leftover = sorted(p.name for p in out.iterdir() if p.name.startswith(TMP_PREFIX))
    db, db_source = resolve_database(args.kraken2_db, use_env=not args.demo)
    threads = args.threads if args.threads else (1 if args.demo else tools.detect_threads())
    note = (args.subsample_note or "").strip()
    params = {"confidence": float(args.confidence), "bracken_threshold": int(args.bracken_threshold),
              "bracken_level": tools.BRACKEN_LEVEL, "read_length": args.read_length, "threads": int(threads),
              "host_warn_pct": HOST_WARN_PCT, "min_bracken_reads_warn": MIN_BRACKEN_READS_WARN,
              "unclassified_warn_pct": UNCLASSIFIED_WARN_PCT, "skip_fastp": bool(args.skip_fastp),
              "subsampling": note or "not stated"}
    res = analyse(input_path=input_path, files=files, sheet_path=sheet_path, db=db, db_source=db_source,
                  out=out, params=params, check=args.check)
    res["removed_previous"] = removed
    res["leftover_temp_folders"] = leftover
    if sheet_path is not None:  # copied by write_outputs; recorded so a later run may replace it
        res["run_files"] = sorted(res["run_files"] + ["sample_sheet.csv"])
    summary = build_summary(res)
    written = report.write_outputs(
        out=out, res=res, summary=summary, data=build_data(res), datasets=build_datasets(res),
        checksum=input_checksum(files, sheet_path), version=skill_version(__file__), args=args,
        input_path=input_path, sheet_path=sheet_path, db=db, script_path=Path(__file__).resolve(),
        repo_root=REPO_ROOT, is_demo=args.demo)
    report.print_summary(res, summary, written, out)

    if args.demo or args.check:
        return 0
    if res["state"] != "run" or summary["samples_profiled"] == 0:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
