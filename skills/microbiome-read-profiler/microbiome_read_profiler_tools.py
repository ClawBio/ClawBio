"""Kraken2 / Bracken commands, database checks and output parsing for microbiome-read-profiler.

Tool calls go through claw-metagenomics' `run_command` (argument lists, no shell). Its
`run_kraken2` / `run_bracken` are not reused: they keep per-read output, use fixed file names
and confidence 0.2, and a missing Bracken output only prints a warning (see SKILL.md).
"""
from __future__ import annotations

import importlib.util
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from clawbio.common.checksums import sha256_file  # noqa: E402

HOST_TAXID = 9606                    # Homo sapiens (NCBI Taxonomy)
HOST_NAME = "Homo sapiens"
BRACKEN_LEVEL = "S"                  # species
BRACKEN_COLUMNS = ["name", "taxonomy_id", "taxonomy_lvl", "kraken_assigned_reads",
                   "added_reads", "new_est_reads", "fraction_total_reads"]
DB_REQUIRED_FILES = ("hash.k2d", "opts.k2d", "taxo.k2d")
KMER_DISTRIB_RE = re.compile(r"^database(\d+)mers\.kmer_distrib$")
DB_DATE_RE = re.compile(r"(?<!\d)(20\d{2})(\d{2})(\d{2})(?!\d)")
TOOLS = ("kraken2", "bracken")              # required: the run stops ("not run") without them
OPTIONAL_TOOLS = ("fastp",)                 # optional: missing -> read QC "not run", profiling continues
VERSION_ARGS = {"kraken2": ["kraken2", "--version"], "bracken": ["bracken", "-v"],
                "fastp": ["fastp", "--version"]}

# Reason codes
NO_KMER_DISTRIB = "no_kmer_distrib"
READ_LENGTH_UNKNOWN = "read_length_unknown"


# ----------------------------------------------------------------- claw-metagenomics reuse

def _load_claw_metagenomics():
    name = "mrp_claw_metagenomics_profiler"
    if name in sys.modules:
        return sys.modules[name]
    path = SKILL_DIR.parent / "claw-metagenomics" / "metagenomics_profiler.py"
    if not path.is_file():
        raise ModuleNotFoundError("skills/claw-metagenomics/metagenomics_profiler.py is required "
                                  "(provides run_command, check_tool, detect_threads, parse_bracken_output)")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    try:
        spec.loader.exec_module(mod)
    except BaseException:
        sys.modules.pop(name, None)
        raise
    return mod


_cm = _load_claw_metagenomics()
run_command = _cm.run_command              # module attribute so tests can replace it
detect_threads = _cm.detect_threads
parse_bracken_output = _cm.parse_bracken_output
check_tool = _cm.check_tool
which = shutil.which


# ----------------------------------------------------------------- tools

def parse_version(text: str) -> str | None:
    m = re.search(r"(?:version\s+|\bv|^[A-Za-z0-9_-]+\s+)(\d+(?:\.\d+)+)", text or "",
                  flags=re.IGNORECASE | re.MULTILINE)
    return m.group(1) if m else None


def package_version_from_path(resolved: str) -> str | None:
    """Version folder of a Homebrew/Linuxbrew install path (.../Cellar/<tool>/<version>/...)."""
    m = re.search(r"/Cellar/[^/]+/([^/]+)/", resolved or "")
    return m.group(1) if m else None


def tool_version(name: str) -> str:
    """The tool's own version output (first line)."""
    try:
        res = subprocess.run(VERSION_ARGS[name], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired) as exc:
        return f"version not available ({exc.__class__.__name__})"
    text = (res.stdout or "") + (res.stderr or "")
    return text.strip().splitlines()[0] if text.strip() else "version not available"


def find_tools() -> dict:
    """{tool: {found, version, version_output, package_version}}; paths are never recorded."""
    out = {}
    for name in (*TOOLS, *OPTIONAL_TOOLS):
        path = which(name)
        if not path:
            out[name] = {"found": False, "version": None, "version_output": None, "package_version": None}
            continue
        raw = tool_version(name)
        out[name] = {"found": True, "version": parse_version(raw) or "not stated", "version_output": raw,
                     "package_version": package_version_from_path(str(Path(path).resolve()))}
    return out


# ----------------------------------------------------------------- database

def kmer_distrib_lengths(db: Path) -> list[int]:
    db = Path(db)
    if not db.is_dir():
        return []
    return sorted(int(m.group(1)) for p in db.iterdir() if (m := KMER_DISTRIB_RE.match(p.name)))


def database_version(name: str) -> str:
    """ISO date parsed from a YYYYMMDD in the directory name, else 'not stated'."""
    m = DB_DATE_RE.search(name)
    if not m:
        return "not stated"
    y, mo, d = m.groups()
    if not (1 <= int(mo) <= 12 and 1 <= int(d) <= 31):
        return "not stated"
    return f"{y}-{mo}-{d}"


def database_info(db: Path | None) -> dict:
    """Name (directory name only), version, inspect.txt SHA-256, kmer_distrib lengths, problems."""
    if db is None:
        return {"given": False, "exists": False, "name": None, "version": "not stated", "inspect_sha256": None,
                "kmer_distrib_lengths": [], "problems": ["no database given (--kraken2-db or $KRAKEN2_DB)"]}
    db = Path(db).expanduser()
    info = {"given": True, "exists": db.is_dir(), "name": db.name, "version": database_version(db.name),
            "inspect_sha256": None, "kmer_distrib_lengths": [], "problems": []}
    if not db.is_dir():
        info["problems"].append(f"database directory not found: {db.name}")
        return info
    missing = [f for f in DB_REQUIRED_FILES if not (db / f).is_file()]
    if missing:
        info["problems"].append("missing database file(s): " + " ".join(missing))
    if (db / "inspect.txt").is_file():
        info["inspect_sha256"] = sha256_file(db / "inspect.txt")
    info["kmer_distrib_lengths"] = kmer_distrib_lengths(db)
    if not info["kmer_distrib_lengths"]:
        info["problems"].append("no Bracken database<N>mers.kmer_distrib file")
    return info


def choose_read_length(measured: int | None, available: list[int],
                       requested: int | None) -> tuple[int | None, str | None]:
    """Bracken read length. Requested -> that exact file; else nearest to measured (ties -> shorter).

    The nearest/ties rule is a proposed default (TODO(science-lead)).
    """
    if not available:
        return None, NO_KMER_DISTRIB
    if requested is not None:
        return (requested, None) if requested in available else (None, NO_KMER_DISTRIB)
    if measured is None:
        return None, READ_LENGTH_UNKNOWN
    return min(available, key=lambda L: (abs(L - measured), L)), None


# ----------------------------------------------------------------- commands

def kraken2_command(db: Path, threads: int, confidence: float, reads: list[Path], *, paired: bool,
                    gz: bool, report: Path) -> list[str]:
    """Kraken2 with per-read output suppressed (`--output -`, kraken2 --help)."""
    cmd = ["kraken2", "--db", str(db), "--threads", str(threads), "--confidence", str(float(confidence))]
    if paired:
        cmd.append("--paired")
    if gz:
        cmd.append("--gzip-compressed")
    cmd += ["--report", str(report), "--output", "-"]
    return cmd + [str(r) for r in reads]


def bracken_command(db: Path, kreport: Path, out: Path, out_report: Path, read_length: int,
                    threshold: int) -> list[str]:
    return ["bracken", "-d", str(db), "-i", str(kreport), "-o", str(out), "-w", str(out_report),
            "-r", str(read_length), "-l", BRACKEN_LEVEL, "-t", str(threshold)]


# ----------------------------------------------------------------- outputs

def parse_kreport(path: Path) -> dict:
    """Totals from a Kraken2 report (6 columns, or 8 with --report-minimizer-data).

    total = unclassified + root clade counts; host = clade count of taxid 9606; species_taxa = rows
    of rank "S" (species-level taxa Kraken2 reported, before Bracken's -t filter).
    Shares are percentages rounded to 2 decimals, None when total is 0. Raises ValueError on a
    line that is not a Kraken2 report line.
    """
    unclassified = root = host = species = 0
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) not in (6, 8):
            raise ValueError(f"{Path(path).name}: not a Kraken2 report line: {line[:60]!r}")
        clade = int(cols[1])
        taxid = int(cols[-2])
        if cols[-3].strip() == "S":
            species += 1
        if taxid == 0:
            unclassified = clade
        elif taxid == 1:
            root = clade
        elif taxid == HOST_TAXID:
            host = clade
    total = unclassified + root

    def pct(x: int) -> float | None:
        return round(100.0 * x / total, 2) if total else None

    return {"total": total, "classified": root, "unclassified": unclassified, "host": host,
            "species_taxa": species,
            "classified_pct": pct(root), "unclassified_pct": pct(unclassified), "host_pct": pct(host)}


def strip_host_row(src: Path, dst: Path) -> int:
    """Copy a Bracken table without the Homo sapiens row; renormalise fraction_total_reads
    over the remaining rows (5 decimals, as Bracken writes them). Returns the removed reads."""
    df = pd.read_csv(src, sep="\t")
    if list(df.columns) != BRACKEN_COLUMNS:
        raise ValueError(f"{Path(src).name}: unexpected Bracken columns {list(df.columns)}")
    is_host = (df["taxonomy_id"] == HOST_TAXID) | (df["name"] == HOST_NAME)
    host_reads = int(df.loc[is_host, "new_est_reads"].sum())
    kept = df.loc[~is_host].copy()
    total = kept["new_est_reads"].sum()
    kept["fraction_total_reads"] = (kept["new_est_reads"] / total).round(5) if total else 0.0
    kept.to_csv(dst, sep="\t", index=False, float_format="%.5f", lineterminator="\n")
    return host_reads


def bracken_totals(path: Path) -> tuple[int, int]:
    """(rows, sum of new_est_reads) of a Bracken species table."""
    df = pd.read_csv(path, sep="\t")
    if "new_est_reads" not in df.columns:
        raise ValueError(f"{Path(path).name}: no new_est_reads column")
    return len(df), int(df["new_est_reads"].sum())


def reads_shorter_pct(lengths: dict[int, int], length: int) -> float | None:
    """Percentage of reads shorter than `length` (2 decimals); None when there are no reads."""
    total = sum(lengths.values())
    if not total:
        return None
    return round(100.0 * sum(n for L, n in lengths.items() if L < length) / total, 2)
