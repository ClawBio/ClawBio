#!/usr/bin/env python3
"""ClawBio microbiome-cohort-stats: QC-gated group statistics on species profiles.

Input: a directory of per-sample Bracken species files, or one merged MetaPhlAn table
(first line `#mpa_v...`), plus a sample sheet CSV. Output: report.md, report.html,
result.json, figures/, tables/ and reproducibility/ under --output.

Method, thresholds and sources: SKILL.md (Algorithm / Methodology). Values marked
TODO(science-lead) are proposed defaults that are not yet signed off; the report says so.
Deterministic: every random step uses the fixed SEED. No network access.

Usage:
    uv run python skills/microbiome-cohort-stats/microbiome_cohort_stats.py --demo --output out/mcs
    uv run python skills/microbiome-cohort-stats/microbiome_cohort_stats.py \
        --input <bracken_dir/> --metadata <sample_sheet.csv> --output <dir> [--compare A,B]
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import io
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from clawbio.common.checksums import sha256_file  # noqa: E402
from clawbio.common.report import Dataset, skill_version  # noqa: E402


def _load_by_path(module_name: str, path: Path):
    """Load a module by file path (ClawBio convention: no package structure). A module that fails
    to load is removed from sys.modules again, so a later import does not see a half-built one."""
    if module_name in sys.modules:
        return sys.modules[module_name]
    if not path.is_file():
        raise ModuleNotFoundError(f"required module not found: {path.parent.name}/{path.name}")
    spec = importlib.util.spec_from_file_location(module_name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = mod
    try:
        spec.loader.exec_module(mod)
    except BaseException:
        sys.modules.pop(module_name, None)
        raise
    return mod


def _load_sibling(module_name: str, file_name: str):
    return _load_by_path(module_name, SKILL_DIR / file_name)


_methods = _load_sibling("microbiome_cohort_stats_methods", "microbiome_cohort_stats_methods.py")
_composition = _load_sibling("microbiome_cohort_stats_composition", "microbiome_cohort_stats_composition.py")

# Public maths API (re-exported; see tests/test_mcs_known_answers.py).
shannon = _methods.shannon
gini_simpson = _methods.gini_simpson
observed_species = _methods.observed_species
rarefy = _methods.rarefy
bray_curtis_matrix = _methods.bray_curtis_matrix
pcoa = _methods.pcoa
permanova = _methods.permanova
permdisp = _methods.permdisp
clr = _methods.clr
bh_adjust = _methods.bh_adjust
wilcoxon_rank_sum = _methods.wilcoxon_rank_sum
kruskal_wallis = _methods.kruskal_wallis

SKILL_NAME = "microbiome-cohort-stats"
DEMO_DIR = SKILL_DIR / "demo"

# --------------------------------------------------------------------------- parameters
# Each value: its source as named in SKILL.md (Algorithm / Methodology), pending science-lead
# verification. TODO(science-lead) = proposed default, not yet signed off.

# Adapted from Ferretti et al. 2018 Cell Host Microbe (their cut was on post-QC reads); applied
# here to summed Bracken new_est_reads, a different quantity (proposed default).
MIN_READS = 50_000
# TODO(science-lead): minimum passing samples per group. Supporting fact (spec): a two-sided
# Wilcoxon rank-sum 3 vs 3 cannot reach p < 0.05.
MIN_GROUP_SIZE = 5
# TODO(science-lead): negative-control failure limit. PLACEHOLDER used until it is set: a negative
# control with any classified reads (Bracken) / any species-level profile (MetaPhlAn) is flagged.
# Consequence is only a batch-level warning, never an exclusion (team rule).
NEG_CONTROL_PLACEHOLDER_RULE = "any classified reads in the control (placeholder until TODO(science-lead) sets a limit)"
SEED = 42                       # rarefaction, PERMANOVA and PERMDISP permutations
PERMUTATIONS = 999              # Anderson 2001 / 2006; proposed default
ALPHA_LEVEL = 0.05              # global significance level (gates pairwise tests)
PERMDISP_ABSTAIN_P = 0.05       # conservative team rule, basis Anderson & Walsh 2013 Ecol Monogr
CLR_PSEUDOCOUNT = 0.5           # proposed default
MIN_PREVALENCE = 0.10           # MaAsLin2 default min_prevalence = 0.1, strict >
DA_Q = 0.05                     # Benjamini & Hochberg 1995
# DA zero guard. TODO(science-lead): team rule from the first real run (science review ferretti-slice r1,
# 5 Dec 2026), proposed default, not yet signed off. After BH (over all tested species), a species with
# q < DA_Q is CALLED only if count > 0 in at least k = max(MIN_GROUP_SIZE, ceil(n_higher / 2)) samples
# of the group called higher; otherwise "insufficient evidence: difference rests on zeros". k is computed
# by zero_guard_k() at call time from MIN_GROUP_SIZE.
# Classified-share coverage warning. TODO(science-lead): proposed default, not yet signed off. Warn when
# the median classified share of two compared groups differs by >= this many percentage points.
COVERAGE_GAP_PP = 10.0
# TODO(science-lead): positive-control handling. Positive controls are listed, kept out of all statistics
# and not evaluated against an expected composition (no mock-community check in v0.1).
POSITIVE_CONTROL_HANDLING = "listed, kept out of all statistics, not evaluated"
# TODO(science-lead): PERMDISP small-sample bias adjustment sqrt(n/(n-1)). Off, as vegan betadisper's default
# (bias.adjust = FALSE); methods.permdisp() has no adjustment, so this constant only labels the report.
PERMDISP_BIAS_ADJUST = False

# Per-species DA statuses (tables/differential_abundance.csv `status`; counted in result.json summary).
DA_NOT_SIGNIFICANT = "not_significant"
DA_ZEROS = "insufficient_evidence_zeros"
DA_PRESENCE_ABSENCE = "called_presence_absence"
DA_CLR_SHIFT = "called_clr_shift"

# Reason codes for excluded samples (counted in result.json summary by code, never by message text).
REASON_BELOW_GATE = "below_read_depth_gate"
REASON_NO_PROFILE = "no_profile"
REASON_EMPTY_PROFILE = "no_species_profile"
REASON_CONTROL = "control"
REASON_GATE_NOT_APPLIED = "gate_not_applied"
NO_VARIATION_VERDICT = ("insufficient evidence: no within-group variation, PERMANOVA/PERMDISP undefined "
                        "(every sample in a group has the same composition)")
SYNTHETIC_LABEL_PREFIX = "# SYNTHETIC"
PROFILER_SKILL = "microbiome-read-profiler"  # the skill whose result.json --profiler-record expects

SAMPLE_TYPES = {"sample", "negative_control", "positive_control"}
CONTROL_TYPES = {"negative_control", "positive_control"}
BRACKEN_SUFFIXES = {".bracken", ".tsv"}


class InputError(ValueError):
    """Invalid user input: the run stops with a message naming the problem."""


# --------------------------------------------------------------------------- parsers

def sheet_label(path) -> str | None:
    """The sample sheet's first line when it is a `# SYNTHETIC ...` label (without the '#'), else None.
    The report echoes it; it is never invented when absent."""
    with Path(path).open() as fh:
        first = fh.readline().strip()
    return first.lstrip("#").strip() if first.upper().startswith(SYNTHETIC_LABEL_PREFIX) else None


def current_parameters() -> dict:
    """Parameter values at run time (the report formats every threshold from these)."""
    return {"min_reads": MIN_READS, "min_group_size": MIN_GROUP_SIZE, "seed": SEED,
            "permutations": PERMUTATIONS, "alpha_level": ALPHA_LEVEL, "permdisp_abstain_p": PERMDISP_ABSTAIN_P,
            "clr_pseudocount": CLR_PSEUDOCOUNT, "min_prevalence_strict": MIN_PREVALENCE, "q_threshold": DA_Q,
            "zero_guard_rule": "k = max(min_group_size, ceil(n_higher / 2)) samples with count > 0 in the "
                               "group called higher (TODO(science-lead))",
            "coverage_gap_pp": COVERAGE_GAP_PP}


def read_sample_sheet(path) -> pd.DataFrame:
    """Sample sheet CSV; lines starting '#' are comments. Extra columns are kept."""
    path = Path(path)
    lines = [ln for ln in path.read_text().splitlines() if not ln.lstrip().startswith("#") and ln.strip()]
    if not lines:
        raise ValueError(f"{path.name}: sample sheet is empty")
    df = pd.read_csv(io.StringIO("\n".join(lines)), dtype=str, keep_default_na=False)
    df.columns = [str(c).strip() for c in df.columns]
    missing = [c for c in ("sample_id", "group", "sample_type") if c not in df.columns]
    if missing:
        raise ValueError(f"{path.name}: missing required column(s): {', '.join(missing)}")
    for col in df.columns:
        df[col] = df[col].astype(str).str.strip()
    if (df["sample_id"] == "").any():
        raise ValueError(f"{path.name}: a row has an empty sample_id")
    bad = sorted(set(df["sample_type"]) - SAMPLE_TYPES)
    if bad:
        raise ValueError(f"{path.name}: invalid sample_type value(s) {bad}; allowed: "
                         f"{', '.join(sorted(SAMPLE_TYPES))}")
    dups = sorted(df.loc[df["sample_id"].duplicated(), "sample_id"].unique())
    if dups:
        raise ValueError(f"{path.name}: duplicate sample_id(s): {', '.join(dups)}")
    return df.reset_index(drop=True)


_profiler = None


def _parse_bracken_output():
    """`parse_bracken_output` from claw-metagenomics, loaded by path (reused, not copied)."""
    global _profiler
    if _profiler is None:
        try:
            _profiler = _load_by_path("mcs_claw_metagenomics_profiler",
                                      SKILL_DIR.parent / "claw-metagenomics" / "metagenomics_profiler.py")
        except Exception as exc:
            raise InputError("cannot read Bracken files: the claw-metagenomics skill (its "
                             "metagenomics_profiler.py provides parse_bracken_output) is missing or failed "
                             f"to load ({exc}); restore skills/claw-metagenomics/") from exc
    return _profiler.parse_bracken_output


def bracken_files(path: Path) -> list[Path]:
    """Bracken files in a directory, sorted; dotfiles (e.g. macOS `._A01.bracken`, `.DS_Store`) skipped."""
    return sorted(p for p in Path(path).iterdir()
                  if p.is_file() and not p.name.startswith(".") and p.suffix in BRACKEN_SUFFIXES)


def load_bracken_dir(path) -> pd.DataFrame:
    """Per-sample Bracken species files -> DataFrame (index sample_id, columns species,
    values new_est_reads). Sample ID = file name without extension. Unreadable files,
    missing columns and invalid counts raise ValueError naming the file."""
    path = Path(path)
    if not path.is_dir():
        raise ValueError(f"{path.name}: not a directory of Bracken files")
    files = bracken_files(path)
    if not files:
        raise ValueError(f"{path.name}/: no Bracken files (*.bracken, *.tsv) found")
    parse = _parse_bracken_output()
    series: dict[str, pd.Series] = {}
    for f in files:
        sid = f.stem
        if sid in series:
            raise ValueError(f"{f.name}: two files give sample_id {sid}")
        try:
            df = parse(f)
        except (pd.errors.EmptyDataError, pd.errors.ParserError, UnicodeDecodeError) as exc:
            raise ValueError(f"{f.name} (sample {sid}): empty or not a Bracken table ({exc})") from exc
        if "name" not in df.columns or "new_est_reads" not in df.columns:
            raise ValueError(f"{f.name} (sample {sid}): missing Bracken column 'name' or 'new_est_reads'")
        reads = pd.to_numeric(df["new_est_reads"], errors="coerce")
        bad = reads.isna() | ~np.isfinite(reads.astype(float)) | (reads < 0) | (reads != np.round(reads))
        if bad.any() or df["name"].isna().any():
            raise ValueError(f"{f.name} (sample {sid}): new_est_reads must be whole numbers >= 0 "
                             f"(and every row needs a species name)")
        s = pd.Series(reads.to_numpy(dtype=float), index=df["name"].astype(str).to_numpy())
        series[sid] = s.groupby(level=0).sum()
    table = pd.concat(series, axis=1).fillna(0.0).T if any(len(s) for s in series.values()) else \
        pd.DataFrame(index=list(series), dtype=float)
    table = table.reindex(index=sorted(series)).fillna(0.0)
    table = table.reindex(columns=sorted(table.columns))
    table.index.name = "sample_id"
    return table


def load_metaphlan_table(path) -> tuple[pd.DataFrame, str]:
    """Merged MetaPhlAn table -> (species PROPORTIONS (% / 100), database version string).

    Only rows whose last rank is a species (s__) are kept; strain (t__) and higher ranks
    are dropped. The `#mpa_v...` first line is the database version."""
    path = Path(path)
    lines = path.read_text().splitlines()
    if not lines or not lines[0].startswith("#mpa_v"):
        raise ValueError(f"{path.name}: not a merged MetaPhlAn table (first line must start with #mpa_v)")
    version = lines[0].lstrip("#").strip()
    body = [ln for ln in lines[1:] if ln.strip()]
    if not body:
        raise ValueError(f"{path.name}: MetaPhlAn table has no rows")
    body[0] = body[0].lstrip("#")
    body = [body[0]] + [ln for ln in body[1:] if not ln.startswith("#")]
    df = pd.read_csv(io.StringIO("\n".join(body)), sep="\t", dtype=str)
    clade_col = df.columns[0]
    df = df.drop(columns=[c for c in ("NCBI_tax_id", "clade_taxid") if c in df.columns])
    last_rank = df[clade_col].astype(str).str.split("|").str[-1]
    df = df.loc[last_rank.str.startswith("s__")].copy()
    if df.empty:
        raise ValueError(f"{path.name}: no species-level (s__) rows")
    species = df[clade_col].astype(str).str.split("|").str[-1].str[3:].str.replace("_", " ")
    values = df.drop(columns=[clade_col]).apply(pd.to_numeric, errors="coerce")
    if values.isna().any().any() or (values < 0).any().any():
        raise ValueError(f"{path.name}: non-numeric or negative MetaPhlAn values")
    values.index = species.to_numpy()
    values = values.groupby(level=0).sum() / 100.0
    out = values.T
    out = out.reindex(index=sorted(out.index), columns=sorted(out.columns))
    out.index.name = "sample_id"
    return out, version


def detect_input(path: Path) -> str:
    if path.is_dir():
        return "bracken"
    if path.is_file():
        with path.open() as fh:
            first = fh.readline()
        if first.startswith("#mpa_v"):
            return "metaphlan"
        raise InputError(f"{path.name}: not a directory of Bracken files and not a merged MetaPhlAn "
                         f"table (first line #mpa_v...)")
    raise InputError(f"input not found: {path.name}")


def input_checksum(input_path: Path, sheet_path: Path) -> str:
    """SHA-256 over the profile file(s) and the sample sheet (sorted file names + digests)."""
    h = hashlib.sha256()
    files = bracken_files(input_path) if input_path.is_dir() else [input_path]
    for f in files + [sheet_path]:
        h.update(f"{sha256_file(f)}  {f.name}\n".encode())
    return h.hexdigest()


# --------------------------------------------------------------------------- profiling record

def _share(sample: dict, key: str) -> float | None:
    """A share as a fraction: `<key>_share` (fraction, minimal layout) or `<key>_pct` (percent, the
    microbiome-read-profiler layout). None when absent or not a finite number in [0, 1]."""
    if sample.get(f"{key}_share") is not None:
        v = _num(sample[f"{key}_share"])
    elif sample.get(f"{key}_pct") is not None:
        v = _num(sample[f"{key}_pct"])
        v = None if v is None else v / 100.0
    else:
        return None
    return v if v is not None and 0.0 <= v <= 1.0 else None


def load_profiler_record(path) -> dict:
    """The result.json of microbiome-read-profiler (or the minimal layout in SKILL.md). Missing keys are
    tolerated and listed in `missing`; only the file name is kept, never the path."""
    path = Path(path)
    try:
        raw = json.loads(path.read_text())
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise InputError(f"{path.name}: --profiler-record is not a readable JSON file ({exc.__class__.__name__})") from exc
    if not isinstance(raw, dict):
        raise InputError(f"{path.name}: --profiler-record must be a JSON object (a result.json)")
    data = raw.get("data") if isinstance(raw.get("data"), dict) else {}
    missing = [k for k in ("skill", "version", "datasets") if k not in raw]
    if not data:
        missing.append("data")
    params = data.get("parameters") if isinstance(data.get("parameters"), dict) else {}
    if not params:
        missing.append("data.parameters")
    tools = data.get("tools") if isinstance(data.get("tools"), dict) else {}
    samples_in = data.get("samples") if isinstance(data.get("samples"), list) else []
    if not samples_in:
        missing.append("data.samples")
    samples: dict[str, dict] = {}
    no_share = []
    for s in samples_in:
        if not isinstance(s, dict) or not s.get("sample_id"):
            continue
        sid = str(s["sample_id"])
        rec = {"classified_share": _share(s, "classified"), "unclassified_share": _share(s, "unclassified"),
               "host_share": _share(s, "host"),
               "reads_in": _num(s.get("reads_in", s.get("total_fragments")))}
        if rec["classified_share"] is None:
            no_share.append(sid)
        samples[sid] = rec
    if no_share:
        missing.append(f"classified share (classified_share or classified_pct) for {len(no_share)} sample(s): "
                       + ", ".join(sorted(no_share)))
    datasets = [d for d in raw.get("datasets", []) if isinstance(d, dict) and d.get("name")] \
        if isinstance(raw.get("datasets"), list) else []
    tool_versions = {k: (v.get("version") if isinstance(v, dict) else v) for k, v in tools.items()}
    skill = raw.get("skill")
    return {"file": path.name, "skill": skill, "version": raw.get("version"), "datasets": datasets,
            "parameters": params, "tools": tool_versions, "samples": samples, "missing": missing,
            "foreign": skill is not None and skill != PROFILER_SKILL}


def classified_share_by_group(records: list[dict], groups: list[str]) -> dict:
    """{group: {n, n_passing, min, median, max}} of classified share over passing samples with a share
    (n of n_passing passing samples are covered by the record)."""
    out = {}
    for g in groups:
        passing = [r for r in records if r["group"] == g and r["status"] == "passed"]
        v = [r["classified_share"] for r in passing if r.get("classified_share") is not None]
        if v:
            out[g] = {"n": len(v), "n_passing": len(passing), "min": float(min(v)),
                      "median": float(np.median(v)), "max": float(max(v))}
    return out


def coverage_differs(ranges: dict) -> bool:
    """True when two groups' median classified shares differ by >= COVERAGE_GAP_PP percentage points."""
    med = [v["median"] for v in ranges.values()]
    return len(med) >= 2 and (max(med) - min(med)) * 100 >= COVERAGE_GAP_PP - 1e-9


# --------------------------------------------------------------------------- QC and design

def _num(value) -> float | None:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    return v if np.isfinite(v) else None


def gate_samples(sheet: pd.DataFrame, profiles: pd.DataFrame, kind: str) -> dict:
    """Match profiles to the sheet, apply the read-depth gate and set each sample's status."""
    sheet_ids, prof_ids = set(sheet["sample_id"]), set(profiles.index)
    profile_only = sorted(prof_ids - sheet_ids)
    sheet_only = sorted(sheet_ids - prof_ids)
    has_rc = "read_count" in sheet.columns
    records, gate_not_applied = [], []
    for _, row in sheet.sort_values("sample_id").iterrows():
        sid = row["sample_id"]
        rec = {"sample_id": sid, "group": row["group"], "sample_type": row["sample_type"],
               "read_count": _num(row["read_count"]) if has_rc else None,
               "subject_id": row.get("subject_id", "") or "", "pair_id": row.get("pair_id", "") or "",
               "depth": None, "status": "", "reason": "", "reason_code": ""}
        if sid not in prof_ids:
            rec.update(status="excluded", reason="no profile in input (sample sheet only)",
                       reason_code=REASON_NO_PROFILE)
            records.append(rec)
            continue
        total = float(profiles.loc[sid].sum())
        if kind == "bracken":
            rec["depth"] = int(round(total))
        else:
            rec["depth"] = int(rec["read_count"]) if rec["read_count"] is not None else None
        if row["sample_type"] in CONTROL_TYPES:
            rec.update(status="control", reason=f"{row['sample_type']}: kept out of all statistics",
                       reason_code=REASON_CONTROL)
        elif total <= 0 and kind == "metaphlan":
            rec.update(status="excluded", reason="no species-level profile (all values 0)",
                       reason_code=REASON_EMPTY_PROFILE)
        elif rec["depth"] is None:
            gate_not_applied.append(sid)
            rec.update(status="passed", reason="read-depth gate not applied (no read_count)",
                       reason_code=REASON_GATE_NOT_APPLIED)
        elif rec["depth"] < MIN_READS:
            what = "summed new_est_reads" if kind == "bracken" else "read_count"
            rec.update(status="excluded", reason=f"reads < {MIN_READS:,} ({what} = {rec['depth']:,})",
                       reason_code=REASON_BELOW_GATE)
        else:
            rec.update(status="passed", reason="", reason_code="")
        records.append(rec)
    return {"records": records, "profile_only": profile_only, "sheet_only": sheet_only,
            "gate_not_applied": gate_not_applied}


def assess_negative_controls(records: list[dict], profiles: pd.DataFrame) -> list[dict]:
    out = []
    for r in records:
        if r["sample_type"] != "negative_control" or r["sample_id"] not in profiles.index:
            continue
        row = profiles.loc[r["sample_id"]]
        total = float(row.sum())
        if total > 0:
            top = row.sort_values(ascending=False, kind="stable")
            top = top[top > 0].iloc[:3]
            top_txt = "; ".join(f"{sp} ({v / total:.1%})" for sp, v in top.items())
        else:
            top_txt = "none (no classified reads)"
        out.append({"sample_id": r["sample_id"], "passed": not total > 0, "top_species": top_txt,
                    "total": total, "rule": NEG_CONTROL_PLACEHOLDER_RULE})
    return out


def group_gate(records: list[dict]) -> dict:
    groups: dict[str, dict] = {}
    for r in records:  # MIN_GROUP_SIZE read at call time
        if r["sample_type"] in CONTROL_TYPES:
            continue
        g = groups.setdefault(r["group"], {"n_passing": 0, "status": ""})
        if r["status"] == "passed":
            g["n_passing"] += 1
    for name, g in groups.items():
        if g["n_passing"] >= MIN_GROUP_SIZE:
            g["status"] = "tested"
        else:
            g["status"] = (f"insufficient evidence: {g['n_passing']} passing samples (< {MIN_GROUP_SIZE}; "
                           f"minimum is a proposed default, not yet signed off), left out of all tests")
    return dict(sorted(groups.items()))


def repeated_subjects(records: list[dict]) -> list[str]:
    seen: dict[str, int] = {}
    for r in records:
        if r["subject_id"]:
            seen[r["subject_id"]] = seen.get(r["subject_id"], 0) + 1
    return sorted(s for s, n in seen.items() if n > 1)


def pairs_spanning(records: list[dict], groups: list[str]) -> list[str]:
    """pair_ids linking samples in different groups among `groups`."""
    by_pair: dict[str, set] = {}
    for r in records:
        if r["pair_id"] and r["group"] in groups:
            by_pair.setdefault(r["pair_id"], set()).add(r["group"])
    return sorted(p for p, gs in by_pair.items() if len(gs) > 1)


# --------------------------------------------------------------------------- analyses

ALPHA_METRICS = ("shannon", "gini_simpson", "observed_species")


def run_alpha(counts: pd.DataFrame, passed: list[str], tested: list[str], records: dict,
              can_compare: bool) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    """Rarefy every passing sample to the smallest passing depth (one draw, seed SEED) and compute
    alpha metrics; test tested groups (Wilcoxon for 2, Kruskal-Wallis for > 2; BH over metrics)."""
    ids = sorted(passed)
    depth = int(counts.loc[ids].sum(axis=1).min())
    rng = np.random.default_rng(SEED)
    rare = pd.DataFrame(
        np.vstack([rarefy(counts.loc[s].to_numpy(), depth, seed=rng) for s in ids]),
        index=ids, columns=counts.columns)
    table = pd.DataFrame({
        "sample_id": ids,
        "group": [records[s]["group"] for s in ids],
        "shannon": [shannon(rare.loc[s].to_numpy()) for s in ids],
        "gini_simpson": [gini_simpson(rare.loc[s].to_numpy()) for s in ids],
        "observed_species": [observed_species(rare.loc[s].to_numpy()) for s in ids],
    })
    result = {"rarefaction_depth": depth, "seed": SEED, "draws": 1, "tests": [], "group_medians": {}}
    for g, sub in table.groupby("group"):
        result["group_medians"][g] = {m: round(float(sub[m].median()), 6) for m in ALPHA_METRICS} | {"n": len(sub)}
    if can_compare:
        tests = []
        for m in ALPHA_METRICS:
            vals = [table.loc[table["group"] == g, m].to_numpy(dtype=float) for g in tested]
            r = wilcoxon_rank_sum(*vals) if len(tested) == 2 else kruskal_wallis(vals)
            test_name = "Wilcoxon rank-sum" if len(tested) == 2 else "Kruskal-Wallis"
            tests.append({"metric": m, "test": test_name, "method": r["method"], "p_value": r["p_value"],
                          "continuity_correction": r.get("continuity_correction", False)})
        q = bh_adjust([t["p_value"] for t in tests])
        for t, qq in zip(tests, q):
            t["q_value"] = float(qq)
        result["tests"] = tests
        result["groups_tested"] = tested
        result["status"] = "tested"
    return result, table, rare


def _beta_verdict(perm_p: float, disp_p: float) -> str:
    if disp_p < PERMDISP_ABSTAIN_P:
        return (f"insufficient evidence: group spread (dispersion) differs, PERMDISP p < {PERMDISP_ABSTAIN_P:g}, "
                "so a PERMANOVA difference cannot be separated from a spread difference (conservative team rule)")
    if perm_p < ALPHA_LEVEL:
        return "evidence that group centroids differ (Bray-Curtis); associational"
    return f"no evidence at p < {ALPHA_LEVEL:g} that group centroids differ (Bray-Curtis)"


def _beta_test(dm: np.ndarray, labels: list[str]) -> dict:
    """PERMANOVA + PERMDISP. With no within-group variation both statistics are undefined: the test
    abstains (abstain_reason 'no_within_group_variation') instead of stopping the run."""
    try:
        pm = permanova(dm, labels, permutations=PERMUTATIONS, seed=SEED)
        pd_ = permdisp(dm, labels, permutations=PERMUTATIONS, seed=SEED)
    except ValueError as exc:
        if "undefined" not in str(exc):
            raise
        return {"permanova_f": None, "permanova_p": None, "permdisp_f": None, "permdisp_p": None,
                "permdisp_negative_radicand": 0, "verdict": NO_VARIATION_VERDICT,
                "abstain_reason": "no_within_group_variation"}
    verdict = _beta_verdict(pm["p_value"], pd_["p_value"])
    return {"permanova_f": pm["statistic"], "permanova_p": pm["p_value"],
            "permdisp_f": pd_["statistic"], "permdisp_p": pd_["p_value"],
            "permdisp_negative_radicand": pd_["n_negative_radicand"], "verdict": verdict,
            "abstain_reason": "dispersion" if pd_["p_value"] < PERMDISP_ABSTAIN_P else None}


def run_beta(matrix: pd.DataFrame, labels: list[str], tested: list[str]) -> tuple[dict, np.ndarray]:
    """Bray-Curtis, PCoA, global PERMANOVA + PERMDISP, pairwise tests when allowed."""
    dm = bray_curtis_matrix(matrix.to_numpy())
    coords, eig = pcoa(dm)
    positive = eig[eig > max(1e-7, 1e-7 * eig[0])]
    pct = [float(v / positive.sum() * 100) for v in positive[:2]] if positive.size else []
    glob = _beta_test(dm, labels) | {"groups": tested, "n_samples": len(labels)}
    beta = {"status": "tested", "global": glob, "pairwise": [],
            "pcoa": {"percent_explained_axes_1_2": pct, "n_negative_eigenvalues": int((eig < -1e-7 * max(eig[0], 1)).sum()),
                     "n_positive_eigenvalues": int(positive.size)}}
    if len(tested) > 2:
        if glob["abstain_reason"] is None and glob["permanova_p"] < ALPHA_LEVEL:
            lab = np.array(labels)
            pairs = []
            for i, a in enumerate(tested):
                for b in tested[i + 1:]:
                    idx = np.flatnonzero((lab == a) | (lab == b))
                    pairs.append({"groups": [a, b]} | _beta_test(dm[np.ix_(idx, idx)], list(lab[idx])))
            q = bh_adjust([p["permanova_p"] if p["permanova_p"] is not None else 1.0 for p in pairs])
            for p, qq in zip(pairs, q):
                p["permanova_q"] = float(qq)
                if p["abstain_reason"] is not None:
                    continue
                p["verdict"] = ("evidence that group centroids differ (Bray-Curtis); associational"
                                if qq < ALPHA_LEVEL else
                                f"no evidence at q < {ALPHA_LEVEL:g} that group centroids differ (Bray-Curtis)")
            beta["pairwise"] = pairs
        else:
            beta["pairwise_note"] = (f"pairwise tests not run: they need global PERMANOVA p < {ALPHA_LEVEL:g} "
                                     f"and global PERMDISP p >= {PERMDISP_ABSTAIN_P:g}")
    return beta, coords


def zero_guard_k(n_higher: int) -> int:
    """Observations (count > 0) needed in the group called higher for a DA call: max(MIN_GROUP_SIZE,
    ceil(n_higher / 2)). Team rule, TODO(science-lead); MIN_GROUP_SIZE is read at call time."""
    return max(MIN_GROUP_SIZE, math.ceil(n_higher / 2))


def da_call(q: float, n_obs_higher: int, n_higher: int, n_obs_lower: int) -> str:
    """Per-species DA status after BH: not significant, abstained on the zero guard, or called (as a
    presence/absence difference when the other group has no observation, else as a CLR shift)."""
    if not q < DA_Q:
        return DA_NOT_SIGNIFICANT
    if n_obs_higher < zero_guard_k(n_higher):
        return DA_ZEROS
    return DA_PRESENCE_ABSENCE if n_obs_lower == 0 else DA_CLR_SHIFT


def da_result_text(status: str, higher: str, lower: str, obs: dict, n: dict) -> str:
    if status == DA_NOT_SIGNIFICANT:
        return f"no evidence at q < {DA_Q:g}"
    if status == DA_ZEROS:
        return f"insufficient evidence: difference rests on zeros (observed in {obs[higher]}/{n[higher]} {higher})"
    if status == DA_PRESENCE_ABSENCE:
        return (f"detected in {obs[higher]}/{n[higher]} {higher} vs 0/{n[lower]} {lower}: presence/absence "
                "difference; the CLR value for the absent group is a zero-floor value, so the size of the "
                "difference is not interpretable")
    return f"higher CLR in {higher} (relative to the sample geometric mean); not an absolute abundance change"


def run_differential_abundance(counts: pd.DataFrame, ids_a: list[str], ids_b: list[str],
                               a: str, b: str) -> dict:
    """Simplified CLR (CLR_PSEUDOCOUNT, unrarefied counts) -> prevalence > MIN_PREVALENCE -> Wilcoxon -> BH
    over all tested species -> zero guard (da_call) on each species with q < DA_Q."""
    ids = sorted(ids_a + ids_b)
    sub = counts.loc[ids]
    sub = sub.loc[:, (sub > 0).any(axis=0)]  # species observed in at least one compared sample
    # share of zero cells (before the pseudocount) per group, in the CLR input
    zero_share = {g: float((sub.loc[sorted(gi)] == 0).to_numpy().mean()) for g, gi in ((a, ids_a), (b, ids_b))}
    zero_cells = {g: int((sub.loc[sorted(gi)] == 0).to_numpy().sum()) for g, gi in ((a, ids_a), (b, ids_b))}
    clr_tab = pd.DataFrame(clr(sub.to_numpy(), pseudocount=CLR_PSEUDOCOUNT), index=ids, columns=sub.columns)
    prevalence = (sub > 0).mean(axis=0)
    kept = [sp for sp in sub.columns if prevalence[sp] > MIN_PREVALENCE]
    n = {a: len(ids_a), b: len(ids_b)}
    observed = {g: (sub.loc[sorted(gi)] > 0).sum(axis=0) for g, gi in ((a, ids_a), (b, ids_b))}
    rows = []
    for sp in kept:
        xa, xb = clr_tab.loc[sorted(ids_a), sp].to_numpy(), clr_tab.loc[sorted(ids_b), sp].to_numpy()
        r = wilcoxon_rank_sum(xa, xb)
        ma, mb = float(np.median(xa)), float(np.median(xb))
        if ma == mb:
            ma, mb = float(xa.mean()), float(xb.mean())
        rows.append({"species": sp, "prevalence": float(prevalence[sp]),
                     f"n_observed_{a}": int(observed[a][sp]), f"n_observed_{b}": int(observed[b][sp]),
                     f"median_clr_{a}": float(np.median(xa)), f"median_clr_{b}": float(np.median(xb)),
                     "test": "Wilcoxon rank-sum", "method": r["method"],
                     "continuity_correction": r["continuity_correction"], "p_value": r["p_value"],
                     "higher_in": b if mb > ma else a})
    if rows:
        q = bh_adjust([r["p_value"] for r in rows])  # BH over ALL tested species, before the zero guard
        for r, qq in zip(rows, q):
            hi = r["higher_in"]
            lo = b if hi == a else a
            obs = {a: r[f"n_observed_{a}"], b: r[f"n_observed_{b}"]}
            r["q_value"] = float(qq)
            r["status"] = da_call(float(qq), obs[hi], n[hi], obs[lo])
            r["significant"] = r["status"] in (DA_PRESENCE_ABSENCE, DA_CLR_SHIFT)
            r["direction"] = ("none (abstained)" if r["status"] == DA_ZEROS
                              else f"higher CLR in {hi} (relative to the sample geometric mean)")
            r["result"] = da_result_text(r["status"], hi, lo, obs, n)
    rows.sort(key=lambda r: (r["q_value"], r["species"]))

    def brief(r):
        return {"species": r["species"], "q_value": r["q_value"], "direction": r["direction"],
                "status": r["status"], "result": r["result"]}

    sig = [brief(r) for r in rows if r["significant"]]
    abstained = [brief(r) for r in rows if r["status"] == DA_ZEROS]
    return {"status": "tested", "groups": [a, b], "n_samples": n,
            "species_in_compared_samples": int(sub.shape[1]), "species_tested": len(rows),
            "results": rows, "significant": sig, "abstained_zero_guard": abstained,
            "species_q_below_threshold": sum(r["q_value"] < DA_Q for r in rows),
            "n_called_presence_absence": sum(r["status"] == DA_PRESENCE_ABSENCE for r in rows),
            "n_called_clr_shift": sum(r["status"] == DA_CLR_SHIFT for r in rows),
            "zero_guard_k": {g: zero_guard_k(n[g]) for g in (a, b)},
            "zero_share_by_group": zero_share, "zero_cells_by_group": zero_cells,
            "all_significant_same_direction": len(sig) >= 2 and len({d["direction"] for d in sig}) == 1}


def _permdisp_for(beta: dict, groups: list[str]) -> dict | None:
    """The PERMDISP result that covers `groups`: the pairwise test for exactly these groups if one ran,
    else the global test. None when beta was not tested or PERMDISP was undefined."""
    if beta.get("status") != "tested":
        return None
    for p in beta.get("pairwise", []):
        if sorted(p["groups"]) == sorted(groups) and p["permdisp_p"] is not None:
            return p
    return beta["global"] if beta["global"].get("permdisp_p") is not None else None


def dispersion_flag(beta: dict, groups: list[str]) -> dict:
    t = _permdisp_for(beta, groups)
    p = None if t is None else t["permdisp_p"]
    return {"dispersion_differs": bool(p is not None and p < PERMDISP_ABSTAIN_P), "permdisp_p": p}


# --------------------------------------------------------------------------- orchestration

def analyse(input_path: Path, sheet_path: Path, compare: list[str] | None = None,
            profiler_record: Path | None = None, cohort_note: str | None = None) -> dict:
    """Run every step; return one dict with all results (no files written)."""
    kind = detect_input(input_path)
    record = load_profiler_record(profiler_record) if profiler_record is not None else None
    sheet = read_sample_sheet(sheet_path)
    if kind == "bracken":
        profiles, db_version = load_bracken_dir(input_path), None
    else:
        profiles, db_version = load_metaphlan_table(input_path)
    sheet_groups = sorted(set(sheet.loc[sheet["sample_type"] == "sample", "group"]))
    if compare:
        unknown = [g for g in compare if g not in sheet_groups]
        if unknown:
            raise InputError(f"--compare names group(s) not in the sample sheet: {', '.join(unknown)} "
                             f"(groups: {', '.join(sheet_groups)})")

    gated = gate_samples(sheet, profiles, kind)
    records = gated["records"]
    for r in records:  # classified share from the profiling record (None when not given / not in it)
        r["classified_share"] = (record["samples"].get(r["sample_id"], {}).get("classified_share")
                                 if record else None)
    by_id = {r["sample_id"]: r for r in records}
    controls = assess_negative_controls(records, profiles)
    groups = group_gate(records)
    tested = [g for g, v in groups.items() if v["status"] == "tested"]
    passed = [r["sample_id"] for r in records if r["status"] == "passed"]
    compared = [r for r in records if r["status"] == "passed" and r["group"] in tested]
    has_subject = "subject_id" in sheet.columns
    repeats = repeated_subjects(compared) if has_subject else []
    design_abstain = bool(repeats) and len(tested) >= 2
    can_compare = len(tested) >= 2 and not design_abstain
    design_reason = ("insufficient evidence: paired/repeated design not supported in v0.1 "
                     f"(subject_id repeated among compared samples: {', '.join(repeats)})")
    few_groups_reason = (f"insufficient evidence: fewer than two groups with >= {MIN_GROUP_SIZE} passing "
                         "samples, so there is nothing to compare")

    res: dict = {"kind": kind, "db_version": db_version, "sheet": sheet, "profiles": profiles,
                 "params": current_parameters(), "sheet_label": sheet_label(sheet_path),
                 "gated": gated, "records": records, "controls": controls, "groups": groups,
                 "tested": tested, "passed": passed, "has_subject": has_subject,
                 "has_pair": "pair_id" in sheet.columns, "repeats": repeats,
                 "design_abstain": design_abstain, "compare": compare, "min_group_size": MIN_GROUP_SIZE,
                 "counts": {"comparisons_tested": 0, "insufficient_evidence_dispersion": 0,
                            "insufficient_evidence_no_within_group_variation": 0,
                            "insufficient_evidence_paired_design": 0, "analyses_not_assessed": 0,
                            "comparisons_with_ignored_pairing": 0, "permdisp_negative_radicand": 0},
                 "pairing": {}, "profiler_record": record, "cohort_note": cohort_note or None}
    c = res["counts"]

    def note_pairing(name: str, groups_in: list[str]):
        spans = pairs_spanning(compared, groups_in)
        if spans:
            c["comparisons_with_ignored_pairing"] += 1
            res["pairing"][name] = spans

    blocked = design_reason if design_abstain else few_groups_reason

    # taxonomic composition (descriptive; passing samples only, controls and gated samples left out)
    if passed:
        res["composition"] = _composition.compute_composition(
            profiles.loc[passed], {s: by_id[s]["group"] for s in passed},
            group_order=sorted(groups), below_min={g for g, v in groups.items() if v["status"] != "tested"},
            kind=kind)
    else:
        res["composition"] = {"status": "not assessed: no sample passed the gates"}

    # alpha diversity
    rare = None
    if kind == "metaphlan":
        res["alpha"] = {"status": "not assessed: MetaPhlAn percentages are not read counts (v0.1)"}
        res["alpha_table"] = None
        c["analyses_not_assessed"] += 1
    elif not passed:
        res["alpha"] = {"status": "insufficient evidence: no sample passed the read-depth gate"}
        res["alpha_table"] = None
    else:
        alpha, table, rare = run_alpha(profiles, passed, tested, by_id, can_compare)
        if can_compare:
            c["comparisons_tested"] += 1
            note_pairing("alpha", tested)
        else:
            alpha["status"] = blocked
            if design_abstain:
                c["insufficient_evidence_paired_design"] += 1
        res["alpha"], res["alpha_table"] = alpha, table

    # beta diversity
    res["coords"], res["beta_ids"] = None, []
    if can_compare:
        ids = sorted(r["sample_id"] for r in compared)
        matrix = rare.loc[ids] if kind == "bracken" else profiles.loc[ids]
        labels = [by_id[s]["group"] for s in ids]
        beta, coords = run_beta(matrix, labels, tested)
        res["coords"], res["beta_ids"] = coords, ids
        tests = [beta["global"], *beta["pairwise"]]
        c["comparisons_tested"] += len(tests)
        c["insufficient_evidence_dispersion"] += sum(t["abstain_reason"] == "dispersion" for t in tests)
        c["insufficient_evidence_no_within_group_variation"] += sum(
            t["abstain_reason"] == "no_within_group_variation" for t in tests)
        c["permdisp_negative_radicand"] += sum(t["permdisp_negative_radicand"] for t in tests)
        note_pairing("beta_global", tested)
        for p in beta["pairwise"]:
            note_pairing(f"beta_{p['groups'][0]}_vs_{p['groups'][1]}", p["groups"])
    else:
        beta = {"status": blocked, "global": {"permanova_p": None, "permdisp_p": None, "verdict": blocked},
                "pairwise": []}
        if design_abstain:
            c["insufficient_evidence_paired_design"] += 1
    res["beta"] = beta

    # differential abundance
    if kind == "metaphlan":
        da = {"status": "not assessed: MetaPhlAn input (Bracken counts only in v0.1)", "significant": [],
              "species_tested": 0}
        c["analyses_not_assessed"] += 1
    elif design_abstain:
        da = {"status": design_reason, "significant": [], "species_tested": 0}
        c["insufficient_evidence_paired_design"] += 1
    else:
        pair = compare if compare else (tested if len(tested) == 2 else None)
        if pair is None and len(tested) > 2:
            da = {"status": "insufficient evidence: more than two groups passed the size gate; choose two "
                            "with --compare A,B", "significant": [], "species_tested": 0}
        elif pair is None:
            da = {"status": few_groups_reason, "significant": [], "species_tested": 0}
        elif any(g not in tested for g in pair):
            small = [g for g in pair if g not in tested]
            da = {"status": f"insufficient evidence: group(s) {', '.join(small)} below the group-size minimum",
                  "significant": [], "species_tested": 0}
        else:
            a, b = pair
            ids_a = [r["sample_id"] for r in compared if r["group"] == a]
            ids_b = [r["sample_id"] for r in compared if r["group"] == b]
            da = run_differential_abundance(profiles, ids_a, ids_b, a, b)
            c["comparisons_tested"] += 1
            note_pairing("differential_abundance", [a, b])
    if "rarefaction_depth" in res["alpha"]:
        res["alpha"] |= dispersion_flag(beta, tested)
    if da.get("status") == "tested":
        da |= dispersion_flag(beta, da["groups"])
    res["da"] = da
    if record is not None:
        cmp_groups = da["groups"] if da.get("status") == "tested" else tested
        res["classified_share_ranges"] = classified_share_by_group(records, sorted(res["groups"]))
        res["coverage_differs"] = coverage_differs(
            {g: v for g, v in res["classified_share_ranges"].items() if g in cmp_groups})
        res["record_samples_missing"] = sorted(r["sample_id"] for r in records
                                               if r["sample_type"] == "sample" and r["status"] == "passed"
                                               and r["classified_share"] is None)
    else:
        # not assessed: None, never False (a machine reader must not see "no difference")
        res["classified_share_ranges"], res["coverage_differs"], res["record_samples_missing"] = {}, None, []
    res["defaults_awaiting_signoff"] = defaults_awaiting_signoff(res)
    return res


def defaults_awaiting_signoff(res: dict) -> list[dict]:
    """Working defaults not yet signed off, with the value used in this run (constants read at call time).
    basis None = no published basis (TODO(science-lead) items); otherwise the stated basis, still awaiting
    sign-off. The reports list each item once in "Defaults awaiting sign-off"; result.json carries the list."""
    ks = res.get("da", {}).get("zero_guard_k", {})
    k_run = "; this run: " + ", ".join(f"k = {v} for {g}" for g, v in ks.items()) if ks else ""
    open_items = [
        ("Minimum group size", f"{MIN_GROUP_SIZE} passing samples per group"),
        ("Negative-control flag rule (placeholder)", NEG_CONTROL_PLACEHOLDER_RULE.split(" (")[0]),
        ("Positive-control handling", POSITIVE_CONTROL_HANDLING),
        ("Differential-abundance zero guard k", (f"k = max({MIN_GROUP_SIZE}, ceil(n_higher / 2)) samples with "
                                                f"count > 0 in the group called higher{k_run}")),
        ("Classified-share gap for the coverage warning", (f"{COVERAGE_GAP_PP:g} percentage points between "
                                                          "group medians")),
        ("PERMDISP small-sample bias adjustment", "on" if PERMDISP_BIAS_ADJUST else "off"),
    ]
    with_basis = [
        ("Read-depth gate", f"{MIN_READS:,} summed Bracken new_est_reads",
         "adapted from Ferretti et al. 2018 (their cut was on post-QC reads, a different quantity)"),
        ("PERMDISP abstention", f"PERMDISP p < {PERMDISP_ABSTAIN_P:g} blocks the PERMANOVA verdict",
         "Anderson & Walsh 2013 (a conservative team rule, not a published rule)"),
        ("Prevalence filter", f"> {MIN_PREVALENCE * 100:g}% of compared samples",
         "MaAsLin2 default min_prevalence = 0.1"),
    ]
    return ([{"name": n, "value": v, "basis": None} for n, v in open_items]
            + [{"name": n, "value": v, "basis": b} for n, v, b in with_basis])


def build_summary(res: dict) -> dict:
    recs = res["records"]
    controls = res["controls"]
    excluded = [r for r in recs if r["status"] == "excluded"]
    return {
        "samples_in_sheet": len(res["sheet"]),
        "samples_passed": sum(r["status"] == "passed" for r in recs),
        "samples_excluded": len(excluded),
        "excluded_reads_below_gate": sum(r["reason_code"] == REASON_BELOW_GATE for r in excluded),
        "excluded_no_profile": sum(r["reason_code"] == REASON_NO_PROFILE for r in excluded),
        "controls_total": sum(r["status"] == "control" for r in recs),
        "negative_controls_flagged": sum(not nc["passed"] for nc in controls),
        "negative_controls_provided": any(r["sample_type"] == "negative_control" for r in recs),
        "positive_controls_listed": sum(r["sample_type"] == "positive_control" for r in recs),
        "samples_in_one_input_only": len(res["gated"]["profile_only"]) + len(res["gated"]["sheet_only"]),
        "groups_tested": len(res["tested"]),
        "insufficient_evidence_group_size": sum(not v["status"] == "tested" for v in res["groups"].values()),
        "species_tested": int(res["da"].get("species_tested", 0)),
        "species_significant": len(res["da"].get("significant", [])),
        "species_q_below_threshold": int(res["da"].get("species_q_below_threshold", 0)),
        "species_called_clr_shift": int(res["da"].get("n_called_clr_shift", 0)),
        "species_called_presence_absence": int(res["da"].get("n_called_presence_absence", 0)),
        "species_insufficient_evidence_zero_guard": len(res["da"].get("abstained_zero_guard", [])),
        "profiling_record_provided": res["profiler_record"] is not None,
        "classified_share_differs_between_groups": (None if res["profiler_record"] is None
                                                    else bool(res["coverage_differs"])),
        **res["counts"],
        "defaults_awaiting_signoff": len(res["defaults_awaiting_signoff"]),
        "composition_species_shown": len(res["composition"].get("species_shown", [])),
    }


def build_data(res: dict) -> dict:
    alpha = {k: v for k, v in res["alpha"].items()}
    if res["alpha_table"] is not None:
        alpha["per_sample"] = [
            {k: (round(float(v), 10) if isinstance(v, float) else v) for k, v in row.items()}
            for row in res["alpha_table"].to_dict(orient="records")]
    return {
        "input_type": res["kind"],
        "samples": [{"sample_id": r["sample_id"], "group": r["group"], "sample_type": r["sample_type"],
                     "status": r["status"], "reason": r["reason"], "reason_code": r["reason_code"],
                     "gated_depth": r["depth"], "classified_share": r["classified_share"]}
                    for r in res["records"]],
        "groups": res["groups"],
        "profile_only_samples": res["gated"]["profile_only"],
        "sheet_only_samples": res["gated"]["sheet_only"],
        "read_depth_gate_not_applied": res["gated"]["gate_not_applied"],
        "negative_controls": [{k: nc[k] for k in ("sample_id", "passed", "top_species", "total", "rule")}
                              for nc in res["controls"]],
        "sample_sheet_label": res["sheet_label"],
        "design": {"subject_id_column": res["has_subject"], "repeated_subject_ids": res["repeats"],
                   "pair_id_column": res["has_pair"], "ignored_pairing": res["pairing"]},
        "alpha": alpha,
        "beta": res["beta"],
        "differential_abundance": res["da"],
        "parameters": res["params"],
        "cohort_note": res["cohort_note"],
        "defaults_awaiting_signoff": res["defaults_awaiting_signoff"],
        "profiling_record": None if res["profiler_record"] is None else {
            k: res["profiler_record"][k] for k in ("file", "skill", "version", "datasets", "parameters", "tools",
                                                   "missing", "foreign")}
        | {"classified_share_by_group": res["classified_share_ranges"],
           "coverage_gap_pp_rule": f">= {COVERAGE_GAP_PP:g} percentage points between group medians "
                                   "(TODO(science-lead))",
           "passing_samples_without_share": res["record_samples_missing"]},
        "composition": _composition.composition_data(res["composition"]),
    }


def profiler_datasets(res: dict) -> list[Dataset]:
    """Datasets listed in the profiling record (--profiler-record), recorded as that skill states them.
    None from a record written by another skill (it is not a profiling record; the report warns)."""
    rec = res.get("profiler_record")
    if not rec or rec.get("foreign"):
        return []
    return [Dataset(str(d.get("namespace") or "profiling-record"), str(d["name"]),
                    str(d.get("version") or "version not stated")) for d in rec["datasets"]]


def build_datasets(res: dict, db_name: str | None, db_version: str | None) -> list[Dataset]:
    """First entry: the profiler database as stated (MetaPhlAn header, user flags, or 'not stated');
    then every dataset listed in the profiling record."""
    extra = profiler_datasets(res)
    if res["kind"] == "metaphlan":
        first = Dataset("metaphlan-table-header", "MetaPhlAn database", res["db_version"])
    elif db_name or db_version:
        first = Dataset("user-stated", db_name or "profiler database (name not stated)",
                        db_version or "version not stated")
    elif extra:
        return extra
    else:
        first = Dataset("user-input", "profiler database", "database not stated")
    return [first, *extra]


# --------------------------------------------------------------------------- CLI

def database_source(res: dict, db_name: str | None, db_version: str | None) -> str:
    """Where the profiler database in datasets[0] comes from: 'metaphlan_header', 'user', 'record' or
    'not_stated' (the report labels it accordingly)."""
    if res["kind"] == "metaphlan":
        return "metaphlan_header"
    if db_name or db_version:
        return "user"
    return "record" if profiler_datasets(res) else "not_stated"


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="ClawBio microbiome-cohort-stats: QC-gated alpha/beta diversity, PERMANOVA + PERMDISP "
                    "and simplified CLR differential abundance between groups of samples.")
    p.add_argument("--input", help="Directory of Bracken species files, or a merged MetaPhlAn table")
    p.add_argument("--metadata", help="Sample sheet CSV (sample_id, group, sample_type, ...)")
    p.add_argument("--output", required=True, help="Output directory")
    p.add_argument("--demo", action="store_true", help="Run on the bundled SYNTHETIC demo cohort")
    p.add_argument("--compare", help="Two groups for differential abundance, e.g. A,B")
    p.add_argument("--database-name", help="Profiler database name (recorded, never inferred)")
    p.add_argument("--database-version", help="Profiler database version (recorded, never inferred)")
    p.add_argument("--profiler-record", help="result.json of microbiome-read-profiler (classified share per "
                                             "sample, tool versions and settings); optional")
    p.add_argument("--cohort-note", help="Free-text note on the cohort (source, scope), printed verbatim in "
                                         "the report as stated by the user; optional")
    return p


def _error(msg: str) -> int:
    print(f"Error: {msg}", file=sys.stderr)
    return 2


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.demo:
        input_path, sheet_path = DEMO_DIR / "bracken", DEMO_DIR / "sample_sheet.csv"
        print("Running in demo mode on the bundled SYNTHETIC cohort (not from any person)\n")
    else:
        if not args.input or not args.metadata:
            return _error("--input and --metadata are required (or use --demo)")
        input_path, sheet_path = Path(args.input), Path(args.metadata)
        if not input_path.exists():
            return _error(f"input not found: {input_path.name}")
        if not sheet_path.is_file():
            return _error(f"sample sheet not found: {sheet_path.name}")
    compare = None
    if args.compare:
        compare = [g.strip() for g in args.compare.split(",") if g.strip()]
        if len(compare) != 2 or compare[0] == compare[1]:
            return _error("--compare needs exactly two different groups, e.g. --compare A,B")

    try:
        if args.profiler_record and not Path(args.profiler_record).is_file():
            return _error(f"profiling record not found: {Path(args.profiler_record).name}")
        res = analyse(input_path, sheet_path, compare,
                      profiler_record=Path(args.profiler_record) if args.profiler_record else None,
                      cohort_note=args.cohort_note.strip() if args.cohort_note else None)
    except ValueError as exc:  # includes InputError
        return _error(str(exc))

    report_mod = _load_sibling("microbiome_cohort_stats_report", "microbiome_cohort_stats_report.py")
    summary = build_summary(res)
    data = build_data(res)
    datasets = build_datasets(res, args.database_name, args.database_version)
    res["db_source"] = database_source(res, args.database_name, args.database_version)
    written = report_mod.write_outputs(
        output_dir=Path(args.output), res=res, summary=summary, data=data, datasets=datasets,
        input_path=input_path, sheet_path=sheet_path, checksum=input_checksum(input_path, sheet_path),
        version=skill_version(__file__), args=args, script_path=Path(__file__).resolve(),
        repo_root=REPO_ROOT, is_demo=args.demo)
    report_mod.print_summary(res, summary, written, Path(args.output), is_demo=args.demo,
                             db_name=args.database_name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
