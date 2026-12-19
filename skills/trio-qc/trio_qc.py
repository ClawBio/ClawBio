#!/usr/bin/env python3
"""
trio_qc.py — ClawBio Trio QC skill
==================================
Validate rare disease trio samples (proband + mother + father) using Somalier
for relatedness verification, sex inference, and sample identity checking.

Usage:
    # Run trio validation pipeline
    python skills/trio-qc/trio_qc.py --ped trio.ped --somalier *.somalier --output /tmp/trio_qc

    # Run in MCP stdio server mode
    python skills/trio-qc/trio_qc.py --mode mcp

    # Run in demo mode (synthetic data)
    python skills/trio-qc/trio_qc.py --demo --output /tmp/trio_qc_demo
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
from dataclasses import dataclass, field, asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Sequence

_PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh,
)

SKILL_DIR = Path(__file__).resolve().parent
DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device "
    "and does not provide clinical diagnoses. Consult a healthcare professional "
    "before making any medical decisions."
)

THRESHOLDS = {
    "parent_child_relatedness_min": 0.40,
    "parent_child_relatedness_max": 0.60,
    "parent_child_ibs0_max": 5,  # Allow small sequencing errors
    "unrelated_relatedness_max": 0.05,
    "duplicate_relatedness_min": 0.80,
    "min_genotype_calls": 5000,
}


@dataclass
class PedSample:
    """Row from a PED file."""
    family_id: str
    sample_id: str
    father_id: str
    mother_id: str
    sex: int  # 1=male, 2=female, 0=unknown
    phenotype: int  # 0=unknown, 1=unaffected, 2=affected

    @property
    def expected_sex(self) -> str:
        return {1: "M", 2: "F"}.get(self.sex, "unknown")

    @property
    def is_proband(self) -> bool:
        return self.father_id != "0" and self.mother_id != "0"


@dataclass
class SomalierSample:
    """Row from somalier samples.tsv."""
    sample_id: str
    family_id: str = ""
    n_hom_ref: int = 0
    n_het: int = 0
    n_hom_alt: int = 0
    n_unknown: int = 0
    x_het: float = 0.0
    x_hom_ref: float = 0.0
    y_hom_ref: float = 0.0
    inferred_sex: str = "unknown"
    gt_depth_mean: float = 0.0

    @property
    def total_genotype_calls(self) -> int:
        return self.n_hom_ref + self.n_het + self.n_hom_alt


@dataclass
class SomalierPair:
    """Row from somalier pairs.tsv."""
    sample_a: str
    sample_b: str
    relatedness: float = 0.0
    ibs0: int | None = None  # None indicates missing data
    ibs2: int = 0
    hom_concordance: float = 0.0
    n: int = 0
    expected_relatedness: float = -1.0

    def involves(self, sample_id: str) -> bool:
        return self.sample_a == sample_id or self.sample_b == sample_id

    @property
    def has_ibs0(self) -> bool:
        """Check if IBS0 data is available."""
        return self.ibs0 is not None


@dataclass
class QCCheck:
    """Result of a single QC validation check."""
    name: str
    status: str  # "PASS", "FAIL", "WARN"
    expected: str
    observed: str
    details: str = ""

    @property
    def passed(self) -> bool:
        return self.status == "PASS"


@dataclass
class TrioQCResult:
    """Complete result of trio QC validation."""
    skill: str = "trio-qc"
    success: bool = True
    proband_id: str = ""
    mother_id: str = ""
    father_id: str = ""
    checks: list[QCCheck] = field(default_factory=list)
    samples: list[SomalierSample] = field(default_factory=list)
    pairs: list[SomalierPair] = field(default_factory=list)
    summary: dict[str, Any] = field(default_factory=dict)
    disclaimer: str = DISCLAIMER
    is_demo: bool = False

    @property
    def all_passed(self) -> bool:
        return all(c.passed for c in self.checks)

    @property
    def pass_count(self) -> int:
        return sum(1 for c in self.checks if c.passed)

    @property
    def fail_count(self) -> int:
        return sum(1 for c in self.checks if not c.passed)

    def to_dict(self) -> dict[str, Any]:
        return {
            "skill": self.skill, "success": self.success,
            "proband_id": self.proband_id, "mother_id": self.mother_id, "father_id": self.father_id,
            "checks": [asdict(c) for c in self.checks],
            "samples": [asdict(s) for s in self.samples],
            "pairs": [asdict(p) for p in self.pairs],
            "summary": self.summary, "disclaimer": self.disclaimer, "is_demo": self.is_demo,
        }


def check_somalier() -> str | None:
    """Check if somalier binary is available on PATH."""
    return shutil.which("somalier")


def parse_ped_file(ped_path: Path) -> list[PedSample]:
    """Parse a PED file into PedSample objects."""
    samples = []
    with ped_path.open("r", encoding="utf-8") as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 6:
                raise ValueError(f"PED file line {line_num}: expected 6 fields, got {len(fields)}")
            try:
                samples.append(PedSample(
                    family_id=fields[0], sample_id=fields[1], father_id=fields[2],
                    mother_id=fields[3], sex=int(fields[4]), phenotype=int(fields[5]),
                ))
            except ValueError as e:
                raise ValueError(f"PED file line {line_num}: {e}") from e
    return samples


def find_trio_in_ped(samples: list[PedSample]) -> tuple[PedSample, PedSample, PedSample]:
    """Find proband, mother, and father in PED samples. Returns (proband, mother, father)."""
    sample_map = {s.sample_id: s for s in samples}
    probands = [s for s in samples if s.is_proband]
    if not probands:
        raise ValueError("No proband found in PED file (sample with both parents specified)")
    proband = next((p for p in probands if p.phenotype == 2), probands[0])
    if proband.mother_id not in sample_map:
        raise ValueError(f"Mother '{proband.mother_id}' not found in PED file")
    if proband.father_id not in sample_map:
        raise ValueError(f"Father '{proband.father_id}' not found in PED file")
    return proband, sample_map[proband.mother_id], sample_map[proband.father_id]


def _infer_sex_from_xy(row: dict) -> str:
    """Infer sex from X/Y chromosome data.

    Logic based on Somalier sex inference:
    - Females: High X heterozygosity (X_het > 50), typically have two X chromosomes
    - Males: Low X heterozygosity (hemizygous X) AND significant Y chromosome calls

    Important: Check X_het first, as females may have some Y_n due to mapping artifacts.
    """
    # Check explicit sex column first
    sex = row.get("sex", "")
    if sex in ("male", "female"):
        return sex

    # Infer from X heterozygosity and Y chromosome data
    x_het = float(row.get("X_het", 0) or 0)
    y_n = float(row.get("Y_n", 0) or 0)

    # Check X_het first - high X heterozygosity indicates female (two X chromosomes)
    if x_het > 50:
        return "female"
    # Low X_het + significant Y calls indicates male
    elif x_het < 10 and y_n > 5:
        return "male"
    # Ambiguous - could be male with low Y coverage or other edge case
    return "unknown"


def parse_samples_tsv(tsv_path: Path) -> list[SomalierSample]:
    """Parse somalier samples.tsv output."""
    samples = []
    with tsv_path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            samples.append(SomalierSample(
                sample_id=row.get("#sample_id", row.get("sample_id", "")),
                family_id=row.get("family_id", ""),
                n_hom_ref=int(row.get("n_hom_ref", 0)),
                n_het=int(row.get("n_het", 0)),
                n_hom_alt=int(row.get("n_hom_alt", 0)),
                n_unknown=int(row.get("n_unknown", 0)),
                x_het=float(row.get("X_het", 0)),
                x_hom_ref=float(row.get("X_hom_ref", 0)),
                y_hom_ref=float(row.get("Y_hom_ref", 0) or 0),
                inferred_sex=_infer_sex_from_xy(row),
                gt_depth_mean=float(row.get("gt_depth_mean", 0)),
            ))
    return samples


def parse_pairs_tsv(tsv_path: Path) -> list[SomalierPair]:
    """Parse somalier pairs.tsv output."""
    pairs = []
    with tsv_path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pairs.append(SomalierPair(
                sample_a=row.get("#sample_a", row.get("sample_a", "")),
                sample_b=row.get("sample_b", ""),
                relatedness=float(row.get("relatedness", 0)),
                ibs0=int(row["ibs0"]) if "ibs0" in row and row["ibs0"] else None,
                ibs2=int(row.get("ibs2", 0)),
                hom_concordance=float(row.get("hom_concordance", 0)),
                n=int(row.get("n", 0)),
                expected_relatedness=float(row.get("expected_relatedness", -1)),
            ))
    return pairs


def _find_pair(pairs: list[SomalierPair], id1: str, id2: str) -> SomalierPair | None:
    """Find pair involving both sample IDs."""
    return next((p for p in pairs if p.involves(id1) and p.involves(id2)), None)


def _find_sample(samples: list[SomalierSample], sample_id: str) -> SomalierSample | None:
    """Find sample by ID."""
    return next((s for s in samples if s.sample_id == sample_id), None)


def check_parent_child_relatedness(proband_id: str, parent_id: str, parent_role: str,
                                    pairs: list[SomalierPair]) -> QCCheck:
    """Check parent-child relatedness is within expected range."""
    pair = _find_pair(pairs, proband_id, parent_id)
    expected = f"{THRESHOLDS['parent_child_relatedness_min']}-{THRESHOLDS['parent_child_relatedness_max']}"
    if not pair:
        return QCCheck(f"Proband-{parent_role} relatedness", "FAIL", "pair found", "pair not found",
                       "Could not find relatedness pair in somalier output")
    rel = pair.relatedness
    if THRESHOLDS["parent_child_relatedness_min"] <= rel <= THRESHOLDS["parent_child_relatedness_max"]:
        return QCCheck(f"Proband-{parent_role} relatedness", "PASS", expected, f"{rel:.3f}")
    return QCCheck(f"Proband-{parent_role} relatedness", "FAIL", expected, f"{rel:.3f}",
                   f"Relatedness {rel:.3f} outside expected range for parent-child")


def check_parent_child_ibs0(proband_id: str, parent_id: str, parent_role: str,
                            pairs: list[SomalierPair]) -> QCCheck:
    """Check parent-child IBS0 is near 0 (no Mendelian errors)."""
    pair = _find_pair(pairs, proband_id, parent_id)
    if not pair:
        return QCCheck(f"Proband-{parent_role} IBS0", "FAIL", "pair found", "pair not found")
    if not pair.has_ibs0:
        return QCCheck(f"Proband-{parent_role} IBS0", "FAIL", "IBS0 data", "missing",
                       "IBS0 column not found in pairs data - cannot validate Mendelian consistency")
    threshold = THRESHOLDS["parent_child_ibs0_max"]
    if pair.ibs0 <= threshold:
        return QCCheck(f"Proband-{parent_role} IBS0", "PASS", f"<={threshold}", str(pair.ibs0))
    return QCCheck(f"Proband-{parent_role} IBS0", "FAIL", f"<={threshold}", str(pair.ibs0),
                   f"IBS0={pair.ibs0} indicates potential sample swap or non-parent")


def check_parents_unrelated(mother_id: str, father_id: str, pairs: list[SomalierPair]) -> QCCheck:
    """Check that parents are unrelated (not consanguineous)."""
    pair = _find_pair(pairs, mother_id, father_id)
    if not pair:
        return QCCheck("Parents unrelated", "FAIL", "pair found", "pair not found")
    rel = pair.relatedness
    threshold = THRESHOLDS["unrelated_relatedness_max"]
    if rel < threshold:
        return QCCheck("Parents unrelated", "PASS", f"<{threshold}", f"{rel:.3f}")
    return QCCheck("Parents unrelated", "WARN", f"<{threshold}", f"{rel:.3f}",
                   f"Parents show elevated relatedness ({rel:.3f}), possible consanguinity")


def check_sex_concordance(sample_id: str, expected_sex: str, samples: list[SomalierSample]) -> QCCheck:
    """Check that inferred sex matches expected sex from PED."""
    sample = _find_sample(samples, sample_id)
    if not sample:
        return QCCheck(f"{sample_id} sex concordance", "FAIL", "sample found", "sample not found")
    inferred = sample.inferred_sex.upper()[0] if sample.inferred_sex else "U"
    expected = expected_sex.upper()[0] if expected_sex else "U"
    if expected in ("U", "0") or inferred == expected:
        return QCCheck(f"{sample_id} sex concordance", "PASS", expected_sex, sample.inferred_sex)
    return QCCheck(f"{sample_id} sex concordance", "FAIL", expected_sex, sample.inferred_sex,
                   f"Expected {expected_sex}, inferred {sample.inferred_sex}")


def check_sample_integrity(sample_id: str, samples: list[SomalierSample]) -> QCCheck:
    """Check sample has sufficient genotype calls."""
    sample = _find_sample(samples, sample_id)
    if not sample:
        return QCCheck(f"{sample_id} integrity", "FAIL", "sample found", "sample not found")
    calls = sample.total_genotype_calls
    threshold = THRESHOLDS["min_genotype_calls"]
    if calls >= threshold:
        return QCCheck(f"{sample_id} integrity", "PASS", f">={threshold}", str(calls))
    return QCCheck(f"{sample_id} integrity", "FAIL", f">={threshold}", str(calls),
                   f"Low genotype calls ({calls}) may indicate contamination or extraction failure")


def check_no_duplicates(
    pairs: list[SomalierPair],
    trio_ids: tuple[str, str, str] | None = None,
) -> QCCheck:
    """Check no sample pairs have relatedness indicating duplicates/swaps.

    Args:
        pairs: All pairwise comparisons from somalier.
        trio_ids: Tuple of (proband_id, mother_id, father_id). If provided, only checks
                  pairs involving trio members. If None, checks all pairs in cohort.

    Returns:
        QCCheck with PASS if no duplicates found, FAIL otherwise.
    """
    threshold = THRESHOLDS["duplicate_relatedness_min"]

    # Filter to trio-related pairs if trio_ids provided
    if trio_ids:
        trio_set = set(trio_ids)
        relevant_pairs = [p for p in pairs if p.sample_a in trio_set or p.sample_b in trio_set]
        scope = "trio-related"
    else:
        relevant_pairs = pairs
        scope = "cohort-wide"

    duplicates = [f"{p.sample_a}-{p.sample_b}: {p.relatedness:.3f}"
                  for p in relevant_pairs if p.relatedness >= threshold]

    if not duplicates:
        return QCCheck(
            f"No duplicates ({scope})",
            "PASS",
            f"all pairs <{threshold}",
            f"no duplicates found in {len(relevant_pairs)} {scope} pairs",
        )
    return QCCheck(
        f"No duplicates ({scope})",
        "FAIL",
        f"all pairs <{threshold}",
        ", ".join(duplicates),
        f"Potential sample duplicates or swaps detected ({scope})",
    )


def validate_trio(proband: PedSample, mother: PedSample, father: PedSample,
                  samples: list[SomalierSample], pairs: list[SomalierPair]) -> list[QCCheck]:
    """Run all validation checks on a trio."""
    trio_ids = (proband.sample_id, mother.sample_id, father.sample_id)
    return [
        check_parent_child_relatedness(proband.sample_id, mother.sample_id, "Mother", pairs),
        check_parent_child_relatedness(proband.sample_id, father.sample_id, "Father", pairs),
        check_parent_child_ibs0(proband.sample_id, mother.sample_id, "Mother", pairs),
        check_parent_child_ibs0(proband.sample_id, father.sample_id, "Father", pairs),
        check_parents_unrelated(mother.sample_id, father.sample_id, pairs),
        check_sex_concordance(proband.sample_id, proband.expected_sex, samples),
        check_sex_concordance(mother.sample_id, mother.expected_sex, samples),
        check_sex_concordance(father.sample_id, father.expected_sex, samples),
        check_sample_integrity(proband.sample_id, samples),
        check_sample_integrity(mother.sample_id, samples),
        check_sample_integrity(father.sample_id, samples),
        check_no_duplicates(pairs, trio_ids=trio_ids),
    ]


def run_somalier_extract(input_files: list[Path], output_dir: Path, reference: Path,
                          sites: Path) -> dict[str, Any]:
    """Run somalier extract on input BAM/CRAM/VCF files."""
    somalier_bin = check_somalier()
    if not somalier_bin:
        return {"success": False, "error": "somalier binary not found on PATH"}
    extract_dir = output_dir / "somalier_extract"
    extract_dir.mkdir(parents=True, exist_ok=True)
    cmd = [somalier_bin, "extract", "-s", str(sites), "-f", str(reference),
           "-d", str(extract_dir)] + [str(f) for f in input_files]
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        if result.returncode != 0:
            return {"success": False, "error": result.stderr, "command": " ".join(cmd)}
        return {"success": True, "output_dir": str(extract_dir),
                "somalier_files": [str(f) for f in extract_dir.glob("*.somalier")]}
    except subprocess.TimeoutExpired:
        return {"success": False, "error": "somalier extract timed out"}
    except Exception as e:
        return {"success": False, "error": str(e)}


def run_somalier_relate(somalier_files: list[Path], output_dir: Path,
                        ped_path: Path | None = None) -> dict[str, Any]:
    """Run somalier relate on extracted .somalier files."""
    somalier_bin = check_somalier()
    if not somalier_bin:
        return {"success": False, "error": "somalier binary not found on PATH"}
    relate_dir = output_dir / "somalier_relate"
    relate_dir.mkdir(parents=True, exist_ok=True)
    cmd = [somalier_bin, "relate", "-o", str(relate_dir / "somalier")]
    if ped_path:
        cmd.extend(["--ped", str(ped_path)])
    cmd.extend([str(f) for f in somalier_files])
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        if result.returncode != 0:
            return {"success": False, "error": result.stderr, "command": " ".join(cmd)}
        return {"success": True, "output_dir": str(relate_dir),
                "samples_tsv": str(relate_dir / "somalier.samples.tsv"),
                "pairs_tsv": str(relate_dir / "somalier.pairs.tsv"),
                "html": str(relate_dir / "somalier.html")}
    except subprocess.TimeoutExpired:
        return {"success": False, "error": "somalier relate timed out"}
    except Exception as e:
        return {"success": False, "error": str(e)}


def make_demo_outputs(output_dir: Path) -> tuple[list[SomalierSample], list[SomalierPair], Path]:
    """Generate synthetic somalier outputs for demo mode."""
    ped_path = output_dir / "demo_trio.ped"
    ped_path.write_text("# Demo trio PED file\n"
        "FAM001\tPROBAND_01\tFATHER_01\tMOTHER_01\t2\t2\n"
        "FAM001\tMOTHER_01\t0\t0\t2\t1\n"
        "FAM001\tFATHER_01\t0\t0\t1\t1\n", encoding="utf-8")

    samples = [
        SomalierSample("PROBAND_01", "FAM001", 8500, 6200, 2100, 200, 0.42, 0.55, 0.0, "female", 35.2),
        SomalierSample("MOTHER_01", "FAM001", 8600, 6100, 2050, 250, 0.45, 0.52, 0.0, "female", 32.8),
        SomalierSample("FATHER_01", "FAM001", 8550, 6150, 2080, 220, 0.02, 0.95, 0.90, "male", 34.1),
    ]
    pairs = [
        SomalierPair("PROBAND_01", "MOTHER_01", 0.498, 0, 12500, 0.95, 16800, 0.5),
        SomalierPair("PROBAND_01", "FATHER_01", 0.502, 0, 12480, 0.94, 16750, 0.5),
        SomalierPair("MOTHER_01", "FATHER_01", 0.001, 1850, 8200, 0.72, 16700, 0.0),
    ]

    tables_dir = output_dir / "tables"
    tables_dir.mkdir(parents=True, exist_ok=True)
    _write_samples_csv(tables_dir / "samples.csv", samples)
    _write_pairs_csv(tables_dir / "pairs.csv", pairs)
    return samples, pairs, ped_path


def _write_samples_csv(path: Path, samples: list[SomalierSample]) -> None:
    """Write samples to CSV."""
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["sample_id", "family_id", "n_hom_ref", "n_het", "n_hom_alt",
                         "n_unknown", "inferred_sex", "total_genotype_calls", "gt_depth_mean"])
        for s in samples:
            writer.writerow([s.sample_id, s.family_id, s.n_hom_ref, s.n_het, s.n_hom_alt,
                             s.n_unknown, s.inferred_sex, s.total_genotype_calls, s.gt_depth_mean])


def _write_pairs_csv(path: Path, pairs: list[SomalierPair]) -> None:
    """Write pairs to CSV."""
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["sample_a", "sample_b", "relatedness", "ibs0", "ibs2",
                         "hom_concordance", "n", "expected_relatedness"])
        for p in pairs:
            writer.writerow([p.sample_a, p.sample_b, p.relatedness,
                             p.ibs0 if p.ibs0 is not None else "",
                             p.ibs2, p.hom_concordance, p.n, p.expected_relatedness])


def write_report(result: TrioQCResult, output_dir: Path) -> str:
    """Generate markdown report."""
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    overall = "PASS" if result.all_passed else "FAIL"
    lines = [
        "# Trio QC Report", "",
        f"**Date**: {now}",
        f"**Mode**: {'Demo (synthetic data)' if result.is_demo else 'Production'}",
        f"**Overall Status**: **{overall}**", "",
        "## Trio Members", "",
        f"- **Proband**: {result.proband_id}",
        f"- **Mother**: {result.mother_id}",
        f"- **Father**: {result.father_id}", "",
        "## Validation Checks", "",
        "| Check | Status | Expected | Observed | Details |",
        "|-------|--------|----------|----------|---------|",
    ]
    for c in result.checks:
        lines.append(f"| {c.name} | {'PASS' if c.passed else 'FAIL'} | {c.expected} | {c.observed} | {c.details} |")
    lines.extend(["", "## Summary", "",
        f"- **Total checks**: {len(result.checks)}",
        f"- **Passed**: {result.pass_count}",
        f"- **Failed**: {result.fail_count}", "",
        "## Thresholds Used", "",
        "| Parameter | Value | Source |",
        "|-----------|-------|--------|",
        f"| Parent-child relatedness | {THRESHOLDS['parent_child_relatedness_min']}-{THRESHOLDS['parent_child_relatedness_max']} | Somalier docs |",
        f"| Parent-child IBS0 | <={THRESHOLDS['parent_child_ibs0_max']} | Near-zero for first-degree |",
        f"| Unrelated threshold | <{THRESHOLDS['unrelated_relatedness_max']} | Below first-cousin |",
        f"| Duplicate threshold | >={THRESHOLDS['duplicate_relatedness_min']} | Sample swap indicator |",
        f"| Min genotype calls | {THRESHOLDS['min_genotype_calls']} | Quality indicator |", "",
        "## Interpretation", "",
        "- **PASS**: All checks passed, trio relationships are confirmed.",
        "- **FAIL**: One or more checks failed. Review individual failures for details.",
        "- **Parent-child IBS0 > 0**: Indicates potential Mendelian errors or sample swap.",
        "- **Low genotype calls**: May indicate contamination, low coverage, or extraction failure.",
        "", "---", "", f"*{DISCLAIMER}*",
    ])
    content = "\n".join(lines) + "\n"
    (output_dir / "report.md").write_text(content, encoding="utf-8")
    return content


def write_outputs(result: TrioQCResult, output_dir: Path) -> None:
    """Write all output files."""
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "tables").mkdir(exist_ok=True)
    (output_dir / "reproducibility").mkdir(exist_ok=True)
    (output_dir / "result.json").write_text(json.dumps(result.to_dict(), indent=2) + "\n", encoding="utf-8")
    write_report(result, output_dir)


def write_repro_bundle(
    output_dir: Path,
    demo: bool,
    ped_path: Path | None,
    input_files: list[Path] | None = None,
    somalier_files: list[Path] | None = None,
    somalier_dir: Path | None = None,
    reference: Path | None = None,
    sites: Path | None = None,
) -> None:
    """Write reproducibility bundle with all input files needed to reproduce the analysis.

    Args:
        output_dir: Output directory for reproducibility files.
        demo: Whether this is a demo run.
        ped_path: Path to PED file.
        input_files: List of BAM/CRAM/VCF input files (--input mode).
        somalier_files: List of pre-extracted .somalier files (--somalier mode).
        somalier_dir: Directory containing somalier output (for API mode).
        reference: Reference genome FASTA (required for --input mode).
        sites: Somalier sites VCF (required for --input mode).
    """
    write_environment_yml(output_dir, "clawbio-trio-qc", pip_deps=[],
                          conda_deps=["somalier>=0.2.19"], channels=["conda-forge", "bioconda"])

    args: list[str | ReproPath] = []

    if demo:
        args.append("--demo")
    else:
        # Include PED file
        if ped_path:
            args.extend(["--ped", ReproPath(ped_path, "auto")])

        # Include input files for --input mode
        if input_files:
            args.append("--input")
            for f in input_files:
                args.append(ReproPath(f, "auto"))
            if reference:
                args.extend(["--reference", ReproPath(reference, "auto")])
            if sites:
                args.extend(["--sites", ReproPath(sites, "auto")])

        # Include somalier files for --somalier mode (CLI)
        elif somalier_files:
            args.append("--somalier")
            for f in somalier_files:
                args.append(ReproPath(f, "auto"))

        # Include somalier directory for API mode
        # Note: API users need to find .somalier files in the directory
        elif somalier_dir:
            # Find all .somalier files in the directory
            somalier_glob = list(somalier_dir.glob("*.somalier"))
            if somalier_glob:
                args.append("--somalier")
                for f in somalier_glob:
                    args.append(ReproPath(f, "auto"))

    args.extend(["--output", ReproPath(output_dir, "output_dir")])
    write_portable_commands_sh(output_dir, ReproCommand(
        script_path=Path("skills/trio-qc/trio_qc.py"), args=args,
        comment="Reproduce this trio-qc run"), repo_root=_PROJECT_ROOT)
    write_checksums([output_dir / "report.md", output_dir / "result.json",
                     output_dir / "tables" / "samples.csv", output_dir / "tables" / "pairs.csv"],
                    output_dir, anchor=output_dir)


# --------------------------------------------------------------------------- #
# Visualization
# --------------------------------------------------------------------------- #

def plot_relatedness(pairs: list[SomalierPair], trio_ids: tuple[str, str, str], output_dir: Path) -> bool:
    """Generate relatedness scatter plot. Returns True if successful."""
    try:
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        return False
    fig, ax = plt.subplots(figsize=(8, 6))
    # Filter pairs with valid IBS0 data
    valid_pairs = [p for p in pairs if p.has_ibs0]
    if not valid_pairs:
        plt.close(fig)
        return False  # No valid IBS0 data to plot
    rel = [p.relatedness for p in valid_pairs]
    ibs0 = [p.ibs0 for p in valid_pairs]
    colors = ['green' if (p.sample_a in trio_ids and p.sample_b in trio_ids) else 'gray' for p in valid_pairs]
    ax.scatter(rel, ibs0, c=colors, alpha=0.7, edgecolors='black', linewidth=0.5)
    ax.axvline(0.5, color='blue', linestyle='--', alpha=0.5, label='Parent-child (~0.5)')
    ax.axhline(THRESHOLDS['parent_child_ibs0_max'], color='red', linestyle='--', alpha=0.5, label=f'IBS0 max ({THRESHOLDS["parent_child_ibs0_max"]})')
    ax.set_xlabel('Relatedness'); ax.set_ylabel('IBS0'); ax.set_title('Trio Relatedness Plot')
    ax.legend(loc='upper right'); plt.tight_layout()
    (output_dir / "figures").mkdir(exist_ok=True)
    fig.savefig(output_dir / "figures" / "relatedness.png", dpi=150)
    plt.close(fig)
    return True


# --------------------------------------------------------------------------- #
# Batch Processing
# --------------------------------------------------------------------------- #

def process_batch(ped_files: list[Path], samples_tsv: Path, pairs_tsv: Path, output_dir: Path) -> dict:
    """Process multiple trios from multiple PED files against shared Somalier output."""
    samples = parse_samples_tsv(samples_tsv)
    pairs = parse_pairs_tsv(pairs_tsv)
    results = []
    for ped_path in ped_files:
        try:
            ped_samples = parse_ped_file(ped_path)
            proband, mother, father = find_trio_in_ped(ped_samples)
            checks = validate_trio(proband, mother, father, samples, pairs)
            results.append({"ped": str(ped_path), "proband": proband.sample_id, "passed": all(c.passed for c in checks),
                           "pass_count": sum(1 for c in checks if c.passed), "fail_count": sum(1 for c in checks if not c.passed)})
        except Exception as e:
            results.append({"ped": str(ped_path), "error": str(e), "passed": False})
    summary = {"total": len(results), "passed": sum(1 for r in results if r.get("passed")), "failed": sum(1 for r in results if not r.get("passed"))}
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "batch_results.json").write_text(json.dumps({"summary": summary, "results": results}, indent=2))
    return {"summary": summary, "results": results}


# --------------------------------------------------------------------------- #
# MCP Server Integration
# --------------------------------------------------------------------------- #

def run_mcp_server():
    """Start stdio-based Model Context Protocol (MCP) server for Trio QC."""
    try:
        from mcp.server import Server
        from mcp.server.stdio import stdio_server
        from mcp.types import Tool, TextContent
    except ImportError:
        print(
            "ERROR: mcp SDK not found in current environment.\n"
            "Please run:  pip install mcp",
            file=sys.stderr
        )
        sys.exit(1)

    import asyncio

    app = Server("trio-qc-server")

    TOOLS = [
        Tool(
            name="validate_trio",
            description="Validate a trio (proband + mother + father) using Somalier relatedness data. "
                        "Runs 12 QC checks including parent-child relatedness, IBS0, sex concordance, "
                        "sample integrity, and duplicate detection.",
            inputSchema={
                "type": "object",
                "properties": {
                    "ped_file": {
                        "type": "string",
                        "description": "Path to PED file defining family relationships"
                    },
                    "samples_tsv": {
                        "type": "string",
                        "description": "Path to Somalier samples.tsv output file"
                    },
                    "pairs_tsv": {
                        "type": "string",
                        "description": "Path to Somalier pairs.tsv output file"
                    },
                    "output_dir": {
                        "type": "string",
                        "description": "Output directory for reports (optional)"
                    }
                },
                "required": ["ped_file", "samples_tsv", "pairs_tsv"]
            }
        ),
        Tool(
            name="run_trio_qc_demo",
            description="Run Trio QC in demo mode with synthetic data. "
                        "Generates a valid trio with passing QC checks for testing.",
            inputSchema={
                "type": "object",
                "properties": {
                    "output_dir": {
                        "type": "string",
                        "description": "Output directory for demo results (default: /tmp/trio_qc_demo)"
                    }
                }
            }
        ),
        Tool(
            name="parse_ped_file",
            description="Parse a PED file and identify trio members (proband, mother, father).",
            inputSchema={
                "type": "object",
                "properties": {
                    "ped_file": {
                        "type": "string",
                        "description": "Path to PED file"
                    }
                },
                "required": ["ped_file"]
            }
        ),
        Tool(
            name="check_somalier_binary",
            description="Check if the Somalier binary is available on PATH.",
            inputSchema={
                "type": "object",
                "properties": {}
            }
        ),
        Tool(
            name="run_somalier_extract",
            description="Run Somalier extract on BAM/CRAM/VCF files to extract genotypes at informative sites.",
            inputSchema={
                "type": "object",
                "properties": {
                    "input_files": {
                        "type": "array",
                        "items": {"type": "string"},
                        "description": "List of BAM/CRAM/VCF file paths"
                    },
                    "output_dir": {
                        "type": "string",
                        "description": "Output directory for .somalier files"
                    },
                    "reference": {
                        "type": "string",
                        "description": "Path to reference genome FASTA"
                    },
                    "sites": {
                        "type": "string",
                        "description": "Path to Somalier sites VCF"
                    }
                },
                "required": ["input_files", "output_dir", "reference", "sites"]
            }
        ),
        Tool(
            name="run_somalier_relate",
            description="Run Somalier relate on extracted .somalier files to compute pairwise relatedness.",
            inputSchema={
                "type": "object",
                "properties": {
                    "somalier_files": {
                        "type": "array",
                        "items": {"type": "string"},
                        "description": "List of .somalier file paths"
                    },
                    "output_dir": {
                        "type": "string",
                        "description": "Output directory for relatedness results"
                    },
                    "ped_file": {
                        "type": "string",
                        "description": "Optional PED file for expected relationships"
                    }
                },
                "required": ["somalier_files", "output_dir"]
            }
        ),
        Tool(
            name="get_qc_thresholds",
            description="Get the QC thresholds used for trio validation.",
            inputSchema={
                "type": "object",
                "properties": {}
            }
        )
    ]

    @app.list_tools()
    async def list_tools() -> list[Tool]:
        return TOOLS

    @app.call_tool()
    async def call_tool(name: str, arguments: Any) -> Sequence[Any]:
        try:
            if name == "validate_trio":
                ped_path = Path(arguments["ped_file"])
                samples_tsv = Path(arguments["samples_tsv"])
                pairs_tsv = Path(arguments["pairs_tsv"])
                output_dir = Path(arguments.get("output_dir", "/tmp/trio_qc_mcp"))

                # Parse inputs
                ped_samples = parse_ped_file(ped_path)
                proband, mother, father = find_trio_in_ped(ped_samples)
                samples = parse_samples_tsv(samples_tsv)
                pairs = parse_pairs_tsv(pairs_tsv)

                # Run validation
                checks = validate_trio(proband, mother, father, samples, pairs)
                result = TrioQCResult(
                    success=True,
                    proband_id=proband.sample_id,
                    mother_id=mother.sample_id,
                    father_id=father.sample_id,
                    checks=checks,
                    samples=samples,
                    pairs=pairs,
                    summary={
                        "pass_count": sum(1 for c in checks if c.passed),
                        "fail_count": sum(1 for c in checks if not c.passed),
                        "total_checks": len(checks),
                        "all_passed": all(c.passed for c in checks)
                    },
                    is_demo=False
                )

                # Optionally write outputs
                if arguments.get("output_dir"):
                    output_dir.mkdir(parents=True, exist_ok=True)
                    write_outputs(result, output_dir)

                return [TextContent(type="text", text=json.dumps(result.to_dict(), indent=2))]

            elif name == "run_trio_qc_demo":
                output_dir = Path(arguments.get("output_dir", "/tmp/trio_qc_demo"))
                output_dir.mkdir(parents=True, exist_ok=True)

                samples, pairs, ped_path = make_demo_outputs(output_dir)
                ped_samples = parse_ped_file(ped_path)
                proband, mother, father = find_trio_in_ped(ped_samples)
                checks = validate_trio(proband, mother, father, samples, pairs)

                result = TrioQCResult(
                    success=True,
                    proband_id=proband.sample_id,
                    mother_id=mother.sample_id,
                    father_id=father.sample_id,
                    checks=checks,
                    samples=samples,
                    pairs=pairs,
                    summary={
                        "pass_count": sum(1 for c in checks if c.passed),
                        "fail_count": sum(1 for c in checks if not c.passed),
                        "total_checks": len(checks),
                        "all_passed": all(c.passed for c in checks)
                    },
                    is_demo=True
                )
                write_outputs(result, output_dir)
                write_repro_bundle(output_dir, demo=True, ped_path=None)

                return [TextContent(type="text", text=json.dumps({
                    "success": True,
                    "output_dir": str(output_dir),
                    "report": str(output_dir / "report.md"),
                    "all_passed": result.all_passed,
                    "summary": result.summary,
                    "disclaimer": DISCLAIMER
                }, indent=2))]

            elif name == "parse_ped_file":
                ped_path = Path(arguments["ped_file"])
                ped_samples = parse_ped_file(ped_path)
                proband, mother, father = find_trio_in_ped(ped_samples)

                return [TextContent(type="text", text=json.dumps({
                    "success": True,
                    "total_samples": len(ped_samples),
                    "trio": {
                        "proband": {
                            "sample_id": proband.sample_id,
                            "family_id": proband.family_id,
                            "expected_sex": proband.expected_sex
                        },
                        "mother": {
                            "sample_id": mother.sample_id,
                            "family_id": mother.family_id,
                            "expected_sex": mother.expected_sex
                        },
                        "father": {
                            "sample_id": father.sample_id,
                            "family_id": father.family_id,
                            "expected_sex": father.expected_sex
                        }
                    }
                }, indent=2))]

            elif name == "check_somalier_binary":
                somalier_path = check_somalier()
                return [TextContent(type="text", text=json.dumps({
                    "available": somalier_path is not None,
                    "path": somalier_path,
                    "install_hint": "conda install -c bioconda somalier" if not somalier_path else None
                }, indent=2))]

            elif name == "run_somalier_extract":
                input_files = [Path(f) for f in arguments["input_files"]]
                output_dir = Path(arguments["output_dir"])
                reference = Path(arguments["reference"])
                sites = Path(arguments["sites"])

                result = run_somalier_extract(input_files, output_dir, reference, sites)
                return [TextContent(type="text", text=json.dumps(result, indent=2))]

            elif name == "run_somalier_relate":
                somalier_files = [Path(f) for f in arguments["somalier_files"]]
                output_dir = Path(arguments["output_dir"])
                ped_path = Path(arguments["ped_file"]) if arguments.get("ped_file") else None

                result = run_somalier_relate(somalier_files, output_dir, ped_path)
                return [TextContent(type="text", text=json.dumps(result, indent=2))]

            elif name == "get_qc_thresholds":
                return [TextContent(type="text", text=json.dumps({
                    "thresholds": THRESHOLDS,
                    "descriptions": {
                        "parent_child_relatedness_min": "Minimum relatedness for parent-child (first-degree)",
                        "parent_child_relatedness_max": "Maximum relatedness for parent-child",
                        "parent_child_ibs0_max": "Maximum IBS0 sites for parent-child (allows sequencing errors)",
                        "unrelated_relatedness_max": "Maximum relatedness for unrelated samples",
                        "duplicate_relatedness_min": "Minimum relatedness indicating duplicates/swaps",
                        "min_genotype_calls": "Minimum genotype calls for sample quality"
                    }
                }, indent=2))]

            else:
                return [TextContent(type="text", text=json.dumps({"error": f"Unknown tool: {name}"}))]

        except Exception as e:
            return [TextContent(type="text", text=json.dumps({"error": str(e)}))]

    async def main_mcp():
        async with stdio_server() as (read_stream, write_stream):
            await app.run(read_stream, write_stream, app.create_initialization_options())

    asyncio.run(main_mcp())


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Trio QC — Validate trio samples using Somalier")
    parser.add_argument("--input", nargs="+", type=Path, help="BAM/CRAM/VCF files for trio members")
    parser.add_argument("--somalier", nargs="+", type=Path, help="Pre-extracted .somalier files")
    parser.add_argument("--ped", type=Path, help="Pedigree file (PED format)")
    parser.add_argument("--reference", type=Path, help="Reference genome FASTA")
    parser.add_argument("--sites", type=Path, help="Somalier sites VCF")
    parser.add_argument("--output", type=Path, default=Path("trio_qc_out"), help="Output directory")
    parser.add_argument("--demo", action="store_true", help="Run with synthetic demo data")
    parser.add_argument("--batch", nargs="+", type=Path, help="Batch mode: multiple PED files")
    parser.add_argument("--samples-tsv", type=Path, help="Somalier samples.tsv for batch mode")
    parser.add_argument("--pairs-tsv", type=Path, help="Somalier pairs.tsv for batch mode")
    parser.add_argument(
        "--mode", default="pipeline", choices=["pipeline", "mcp"],
        help="Run mode: pipeline (full QC run) or mcp (stdio MCP server for Claude integration)"
    )
    args = parser.parse_args(argv)

    # Mode: MCP Server
    if args.mode == "mcp":
        run_mcp_server()
        return 0

    # Mode: Batch Processing
    if args.batch:
        if not args.samples_tsv or not args.pairs_tsv:
            parser.error("--samples-tsv and --pairs-tsv required for batch mode")
        output_dir = args.output.resolve()
        result = process_batch(args.batch, args.samples_tsv, args.pairs_tsv, output_dir)
        print(f"  Batch complete: {result['summary']['passed']}/{result['summary']['total']} trios passed")
        print(f"  Results: {output_dir / 'batch_results.json'}")
        return 0 if result['summary']['failed'] == 0 else 1

    # Mode: Pipeline
    if args.demo:
        print("  Running Trio QC in demo mode with synthetic data...")
        output_dir = args.output.resolve()
        output_dir.mkdir(parents=True, exist_ok=True)
        samples, pairs, ped_path = make_demo_outputs(output_dir)
        ped_samples = parse_ped_file(ped_path)
        proband, mother, father = find_trio_in_ped(ped_samples)
        checks = validate_trio(proband, mother, father, samples, pairs)
        result = TrioQCResult(
            success=True, proband_id=proband.sample_id, mother_id=mother.sample_id,
            father_id=father.sample_id, checks=checks, samples=samples, pairs=pairs,
            summary={"pass_count": sum(1 for c in checks if c.passed),
                     "fail_count": sum(1 for c in checks if not c.passed),
                     "total_checks": len(checks)}, is_demo=True)
        write_outputs(result, output_dir)
        write_repro_bundle(output_dir, demo=True, ped_path=None)
        plot_relatedness(pairs, (proband.sample_id, mother.sample_id, father.sample_id), output_dir)
        print(f"  Trio QC complete. Status: {'PASS' if result.all_passed else 'FAIL'}")
        print(f"  Report: {output_dir / 'report.md'}")
        return 0

    if not args.ped:
        parser.error("--ped is required unless --demo is specified")
    if not args.input and not args.somalier:
        parser.error("Either --input or --somalier is required unless --demo is specified")
    if args.input and (not args.reference or not args.sites):
        parser.error("--reference and --sites are required when using --input")
    if not check_somalier():
        print("ERROR: somalier binary not found on PATH.", file=sys.stderr)
        print("Install with: conda install -c bioconda somalier", file=sys.stderr)
        return 1

    output_dir = args.output.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    try:
        ped_samples = parse_ped_file(args.ped)
        proband, mother, father = find_trio_in_ped(ped_samples)
    except ValueError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1

    print(f"  Trio identified: Proband={proband.sample_id}, Mother={mother.sample_id}, Father={father.sample_id}")

    if args.input:
        print("  Running somalier extract...")
        extract_result = run_somalier_extract(args.input, output_dir, args.reference, args.sites)
        if not extract_result["success"]:
            print(f"ERROR: somalier extract failed: {extract_result['error']}", file=sys.stderr)
            return 1
        somalier_files = [Path(f) for f in extract_result["somalier_files"]]
    else:
        somalier_files = args.somalier

    print("  Running somalier relate...")
    relate_result = run_somalier_relate(somalier_files, output_dir, args.ped)
    if not relate_result["success"]:
        print(f"ERROR: somalier relate failed: {relate_result['error']}", file=sys.stderr)
        return 1

    samples = parse_samples_tsv(Path(relate_result["samples_tsv"]))
    pairs = parse_pairs_tsv(Path(relate_result["pairs_tsv"]))

    figures_dir = output_dir / "figures"
    figures_dir.mkdir(exist_ok=True)
    html_src = Path(relate_result["html"])
    if html_src.exists():
        shutil.copy(html_src, figures_dir / "somalier.html")

    tables_dir = output_dir / "tables"
    tables_dir.mkdir(exist_ok=True)
    _write_samples_csv(tables_dir / "samples.csv", samples)
    _write_pairs_csv(tables_dir / "pairs.csv", pairs)

    checks = validate_trio(proband, mother, father, samples, pairs)
    result = TrioQCResult(
        success=True, proband_id=proband.sample_id, mother_id=mother.sample_id,
        father_id=father.sample_id, checks=checks, samples=samples, pairs=pairs,
        summary={"pass_count": sum(1 for c in checks if c.passed),
                 "fail_count": sum(1 for c in checks if not c.passed),
                 "total_checks": len(checks)}, is_demo=False)
    write_outputs(result, output_dir)
    write_repro_bundle(
        output_dir,
        demo=False,
        ped_path=args.ped,
        input_files=args.input,
        somalier_files=args.somalier,
        reference=args.reference,
        sites=args.sites,
    )
    if plot_relatedness(pairs, (proband.sample_id, mother.sample_id, father.sample_id), output_dir):
        print("  Generated relatedness plot: figures/relatedness.png")

    print(f"  Trio QC complete. Status: {'PASS' if result.all_passed else 'FAIL'}")
    print(f"  Report: {output_dir / 'report.md'}")
    return 0 if result.all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
