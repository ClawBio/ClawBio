"""fastp read QC for microbiome-read-profiler: command, settings record and JSON parsing.

Defaults are fastp's own. Sources: `fastp --help` (fastp 1.4.0, read 5 Dec 2026), the fastp README
(https://github.com/OpenGene/fastp) and Chen et al. 2018, fastp, Bioinformatics 34(17):i884. Which defaults to keep: science-critic
ruling 6 (.claude/handover/reviews/science_microbiome-read-profiler_r1.json). Values marked
TODO(science-lead) are kept at fastp's default until the science lead signs them off.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

FASTP_DEFAULT = "fastp default"
SET_BY_SKILL = "set by this skill"
SOURCE = "fastp --help 1.4.0; fastp README; Chen et al. 2018"

# polyG trimming. fastp switches it on by itself only when the FIRST read name of R1 starts with one of
# these two-colour instrument prefixes (exact list and starts_with test copied from fastp
# src/evaluator.cpp, Evaluator::isTwoColorSystem, https://github.com/OpenGene/fastp, master read
# 5 Dec 2026; comments there: @FS iSeq 100, @MN/@SH MiniSeq, @NS/@NB NextSeq 500/550, @NDX NextSeq 550DX,
# @VL/@VH NextSeq 1000/2000, @A/@NA NovaSeq 6000, @LH NovaSeq X). fastp writes no polyG field to its JSON
# (checked 5 Dec 2026, fastp 1.4.0), so the skill re-applies the same test. Reads renamed by
# fasterq-dump/fastq-dump start with @SRR, so auto-detection does not fire for them.
TWO_COLOR_PREFIXES = ("@FS", "@MN", "@SH", "@NS", "@NB", "@NDX", "@VL", "@VH", "@A", "@NA", "@LH")
POLYG_SOURCE = "fastp src/evaluator.cpp, isTwoColorSystem"
POLYG_RULE = ("automatic only when the first read name starts with a NextSeq/NovaSeq/iSeq/MiniSeq instrument "
              f"prefix ({POLYG_SOURCE})")


def polyg_status(first_name: bytes | str | None) -> str:
    """Whether fastp enabled polyG trimming for a sample, from R1's first read name (with '@')."""
    name = first_name.decode(errors="replace") if isinstance(first_name, bytes) else (first_name or "")
    for prefix in TWO_COLOR_PREFIXES:  # fastp's order; the first match wins, as in fastp
        if name.startswith(prefix):
            return f"enabled by fastp auto-detection (read name starts with {prefix})"
    return (f"not enabled: first read name starts with {name[:4] or '(none)'}, not an instrument prefix fastp "
            "recognises; -g not passed (proposed default)")  # TODO(science-lead): force -g when platform known


def polyg_summary(statuses: list[str]) -> str:
    """Run-level polyG line: how many samples had polyG trimming enabled, with the rule and its source."""
    on = sum(s.startswith("enabled") for s in statuses)
    off_prefixes = sorted({s.split("starts with ", 1)[1].split(",", 1)[0] for s in statuses
                           if s.startswith("not enabled")})
    text = f"{POLYG_RULE}: enabled in {on} sample(s), not enabled in {len(statuses) - on}"
    if off_prefixes:
        text += (f" (first read names start with {', '.join(off_prefixes)}; -g not passed, "
                 "proposed default)")  # TODO(science-lead)
    return text


# (setting, value, label, note). Values: `fastp --help` 1.4.0. Notes shown in reports say "proposed default";
# TODO(science-lead): detect_adapter_for_pe, length_required, low_complexity_filter and -g await sign-off.
_SETTINGS = [
    ("adapter_trimming", "on (paired-end: overlap analysis; single-end: adapter auto-detected)", FASTP_DEFAULT, ""),
    ("detect_adapter_for_pe", "off", FASTP_DEFAULT, "off = proposed default"),
    ("quality_filtering", "on", FASTP_DEFAULT, ""),
    ("qualified_quality_phred", "15", FASTP_DEFAULT, "-q"),
    ("unqualified_percent_limit", "40", FASTP_DEFAULT, "-u"),
    ("n_base_limit", "5", FASTP_DEFAULT, "-n"),
    ("average_qual", "0 (no requirement)", FASTP_DEFAULT, "-e"),
    ("length_required", "15", FASTP_DEFAULT,
     "15 = proposed default; below the k-mer length of Kraken2 standard builds (read it from the "
     "database's inspect/opts, not from memory)"),
    ("deduplication", "off", FASTP_DEFAULT, "reads were not deduplicated: duplicates in a metagenome can be real "
                                            "abundance"),
    ("cut_front", "off", FASTP_DEFAULT, ""),
    ("cut_tail", "off", FASTP_DEFAULT, ""),
    ("low_complexity_filter", "off", FASTP_DEFAULT, "off = proposed default"),
    ("trim_poly_g", POLYG_RULE, FASTP_DEFAULT,
     "-g not passed (proposed default, also when the platform is known from metadata); per-sample outcome "
     "in polyg_trimming"),
    ("trim_poly_x", "off", FASTP_DEFAULT, ""),
]


def settings_record(threads: int) -> list[dict]:
    """Every fastp setting of this run, labelled 'fastp default' or 'set by this skill'."""
    rows = [{"setting": s, "value": v, "label": lab, "note": note, "source": SOURCE} for s, v, lab, note in _SETTINGS]
    rows += [
        {"setting": "threads", "value": str(threads), "label": SET_BY_SKILL, "note": "-w, same as --threads",
         "source": "this skill"},
        {"setting": "paired_input", "value": "-i/-I and -o/-O (interleaved files are split first)",
         "label": SET_BY_SKILL, "note": "only pairs where both mates pass are kept", "source": "this skill"},
        {"setting": "output", "value": "uncompressed temporary FASTQ under --output, removed after the sample",
         "label": SET_BY_SKILL, "note": "", "source": "this skill"},
        {"setting": "reports", "value": "JSON kept as fastp/<sample_id>.json (paths in 'command' replaced by file "
                                        "names); HTML not kept", "label": SET_BY_SKILL, "note": "", "source": "this skill"},
    ]
    return rows


def fastp_command(inputs: list[Path], outputs: list[Path], json_path: Path, html_path: Path,
                  threads: int) -> list[str]:
    """fastp with its defaults; only file names, reports and threads are given."""
    cmd = ["fastp", "-i", str(inputs[0])]
    if len(inputs) == 2:
        cmd += ["-I", str(inputs[1])]
    cmd += ["-o", str(outputs[0])]
    if len(outputs) == 2:
        cmd += ["-O", str(outputs[1])]
    return cmd + ["-j", str(json_path), "-h", str(html_path), "-w", str(threads)]


def _num(d: dict, *keys):
    for k in keys:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    return d


def parse_fastp_json(path: Path, *, paired: bool) -> dict:
    """Counts from a fastp JSON report. Fragments = pairs for paired input (reads / 2), reads otherwise.

    fastp keeps a pair only when both mates pass, so pairs after = reads after / 2.
    Raises ValueError when the summary block is missing.
    """
    data = json.loads(Path(path).read_text())
    before = _num(data, "summary", "before_filtering")
    after = _num(data, "summary", "after_filtering")
    if not isinstance(before, dict) or not isinstance(after, dict) or "total_reads" not in before:
        raise ValueError(f"{Path(path).name}: not a fastp JSON report (no summary.before_filtering)")
    div = 2 if paired else 1
    fb, fa = int(before["total_reads"]) // div, int(after.get("total_reads", 0)) // div

    def mean_len(block: dict) -> float | None:
        vals = [block.get(k) for k in ("read1_mean_length", "read2_mean_length") if block.get(k) is not None]
        vals = vals if paired else vals[:1]
        return round(sum(vals) / len(vals), 2) if vals else None

    filt = data.get("filtering_result") or {}
    return {
        "fastp_version": _num(data, "summary", "fastp_version"),
        "sequencing": _num(data, "summary", "sequencing"),
        "fragments_before": fb,
        "fragments_after": fa,
        "passing_pct": round(100.0 * fa / fb, 2) if fb else None,
        "mean_length_before": mean_len(before),
        "mean_length_after": mean_len(after),
        "low_quality_reads": filt.get("low_quality_reads"),
        "too_many_N_reads": filt.get("too_many_N_reads"),
        "too_short_reads": filt.get("too_short_reads"),
        "adapter_trimmed_reads": _num(data, "adapter_cutting", "adapter_trimmed_reads"),
        "duplication_rate": _num(data, "duplication", "rate"),
    }


_PATH_TOKEN = re.compile(r"(?<!\S)(/\S+)")


def scrub_command(command: str, paths: list[Path] | None = None) -> str:
    """Absolute paths in a fastp command line reduced to file names. Known paths (input files, the temporary
    folder) are replaced whole, longest first, so folder names with spaces leave nothing behind; any other
    token starting with '/' is then cut to its last part."""
    known = sorted({str(p) for p in (paths or []) if p is not None}, key=len, reverse=True)
    for k in known:
        command = command.replace(k + "/", "").replace(k, Path(k).name)
    return _PATH_TOKEN.sub(lambda m: Path(m.group(1)).name, command).strip()


def write_scrubbed_json(src: Path, dst: Path, paths: list[Path] | None = None) -> Path:
    """Copy fastp's JSON with every absolute path in its `command` replaced by the file name.
    `paths`: the files and folders this run handed to fastp (see scrub_command)."""
    data = json.loads(Path(src).read_text())
    if isinstance(data.get("command"), str):
        data["command"] = scrub_command(data["command"], paths)
    Path(dst).write_text(json.dumps(data, indent=1, sort_keys=False) + "\n")
    return Path(dst)
