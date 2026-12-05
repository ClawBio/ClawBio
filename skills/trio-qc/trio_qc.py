#!/usr/bin/env python3
"""
trio_qc.py — ClawBio Trio QC skill
==================================
Validate rare disease trio samples (proband + mother + father) using Somalier
for relatedness, sex inference, and sample identity verification.

Usage:
    # With BAM/CRAM files
    python skills/trio-qc/trio_qc.py \
      --input proband.bam mother.bam father.bam \
      --ped family.ped \
      --reference hg38.fa \
      --sites sites.hg38.vcf.gz \
      --output /tmp/trio_qc

    # With pre-extracted .somalier files
    python skills/trio-qc/trio_qc.py \
      --somalier proband.somalier mother.somalier father.somalier \
      --ped family.ped \
      --output /tmp/trio_qc

    # Demo mode (no somalier binary needed)
    python skills/trio-qc/trio_qc.py --demo --output /tmp/trio_qc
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
from typing import Any

# Project imports
_PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

SKILL_DIR = Path(__file__).resolve().parent

DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device "
    "and does not provide clinical diagnoses. Consult a healthcare professional "
    "before making any medical decisions."
)

# Validation thresholds from Somalier documentation
THRESHOLDS = {
    "parent_child_relatedness_min": 0.40,
    "parent_child_relatedness_max": 0.60,
    "parent_child_ibs0_max": 0,
    "unrelated_relatedness_max": 0.05,
    "duplicate_relatedness_min": 0.80,
    "min_genotype_calls": 5000,
}


# --------------------------------------------------------------------------- #
# Data Classes
# --------------------------------------------------------------------------- #

@dataclass
class PedSample:
    """Represents a row from a PED file."""
    family_id: str
    sample_id: str
    father_id: str
    mother_id: str
    sex: int  # 1=male, 2=female, 0=unknown
    phenotype: int  # 0=unknown, 1=unaffected, 2=affected

    @property
    def expected_sex(self) -> str:
        """Return sex as string."""
        return {1: "M", 2: "F"}.get(self.sex, "unknown")

    @property
    def is_proband(self) -> bool:
        """Check if this sample has both parents specified (likely proband)."""
        return self.father_id != "0" and self.mother_id != "0"


@dataclass
class SomalierSample:
    """Represents a row from somalier samples.tsv."""
    sample_id: str
    family_id: str = ""
    n_hom_ref: int = 0
    n_het: int = 0
    n_hom_alt: int = 0
    n_unknown: int = 0
    p_middling: float = 0.0
    x_het: float = 0.0
    x_hom_ref: float = 0.0
    y_het: float = 0.0
    y_hom_ref: float = 0.0
    inferred_sex: str = "unknown"
    gt_depth_mean: float = 0.0
    gt_depth_sd: float = 0.0
    depth_mean: float = 0.0
    depth_sd: float = 0.0
    ab_mean: float = 0.0
    ab_std: float = 0.0
    n_snps: int = 0
    p_het_x: float = 0.0
    p_middling_x: float = 0.0

    @property
    def total_genotype_calls(self) -> int:
        """Total number of genotype calls (excluding unknown)."""
        return self.n_hom_ref + self.n_het + self.n_hom_alt


@dataclass
class SomalierPair:
    """Represents a row from somalier pairs.tsv."""
    sample_a: str
    sample_b: str
    relatedness: float = 0.0
    ibs0: int = 0
    ibs2: int = 0
    hom_concordance: float = 0.0
    hets_a: int = 0
    hets_b: int = 0
    hets_ab: int = 0
    shared_hets: int = 0
    hom_alts_a: int = 0
    hom_alts_b: int = 0
    shared_hom_alts: int = 0
    n: int = 0
    x_ibs0: int = 0
    x_ibs2: int = 0
    expected_relatedness: float = -1.0

    def involves(self, sample_id: str) -> bool:
        """Check if this pair involves the given sample."""
        return self.sample_a == sample_id or self.sample_b == sample_id

    def other_sample(self, sample_id: str) -> str:
        """Get the other sample in this pair."""
        return self.sample_b if self.sample_a == sample_id else self.sample_a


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
        return all(check.passed for check in self.checks)

    @property
    def pass_count(self) -> int:
        return sum(1 for check in self.checks if check.passed)

    @property
    def fail_count(self) -> int:
        return sum(1 for check in self.checks if not check.passed)

    def to_dict(self) -> dict[str, Any]:
        return {
            "skill": self.skill,
            "success": self.success,
            "proband_id": self.proband_id,
            "mother_id": self.mother_id,
            "father_id": self.father_id,
            "checks": [asdict(c) for c in self.checks],
            "samples": [asdict(s) for s in self.samples],
            "pairs": [asdict(p) for p in self.pairs],
            "summary": self.summary,
            "disclaimer": self.disclaimer,
            "is_demo": self.is_demo,
        }


# --------------------------------------------------------------------------- #
# Binary Detection
# --------------------------------------------------------------------------- #

def check_somalier() -> str | None:
    """Check if somalier binary is available on PATH."""
    return shutil.which("somalier")


# --------------------------------------------------------------------------- #
# PED File Parsing
# --------------------------------------------------------------------------- #

def parse_ped_file(ped_path: Path) -> list[PedSample]:
    """Parse a PED file into PedSample objects.

    PED format: family_id, sample_id, father_id, mother_id, sex, phenotype
    Fields are tab or space separated. Lines starting with # are comments.
    """
    samples = []
    with ped_path.open("r", encoding="utf-8") as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            # Split on whitespace (tab or space)
            fields = line.split()
            if len(fields) < 6:
                raise ValueError(
                    f"PED file line {line_num}: expected 6 fields, got {len(fields)}"
                )
            try:
                sample = PedSample(
                    family_id=fields[0],
                    sample_id=fields[1],
                    father_id=fields[2],
                    mother_id=fields[3],
                    sex=int(fields[4]),
                    phenotype=int(fields[5]),
                )
                samples.append(sample)
            except ValueError as e:
                raise ValueError(f"PED file line {line_num}: {e}") from e
    return samples


def find_trio_in_ped(samples: list[PedSample]) -> tuple[PedSample, PedSample, PedSample]:
    """Find proband, mother, and father in a list of PED samples.

    Returns (proband, mother, father) tuple.
    Raises ValueError if trio cannot be identified.
    """
    # Build sample ID lookup
    sample_map = {s.sample_id: s for s in samples}

    # Find proband (sample with both parents specified)
    probands = [s for s in samples if s.is_proband]

    if not probands:
        raise ValueError("No proband found in PED file (sample with both parents specified)")

    if len(probands) > 1:
        # Prefer affected proband
        affected = [p for p in probands if p.phenotype == 2]
        proband = affected[0] if affected else probands[0]
    else:
        proband = probands[0]

    # Find mother and father
    if proband.mother_id not in sample_map:
        raise ValueError(f"Mother '{proband.mother_id}' not found in PED file")
    if proband.father_id not in sample_map:
        raise ValueError(f"Father '{proband.father_id}' not found in PED file")

    mother = sample_map[proband.mother_id]
    father = sample_map[proband.father_id]

    return proband, mother, father


# --------------------------------------------------------------------------- #
# Somalier TSV Parsing
# --------------------------------------------------------------------------- #

def parse_samples_tsv(tsv_path: Path) -> list[SomalierSample]:
    """Parse somalier samples.tsv output."""
    samples = []
    with tsv_path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            sample = SomalierSample(
                sample_id=row.get("#sample_id", row.get("sample_id", "")),
                family_id=row.get("family_id", ""),
                n_hom_ref=int(row.get("n_hom_ref", 0)),
                n_het=int(row.get("n_het", 0)),
                n_hom_alt=int(row.get("n_hom_alt", 0)),
                n_unknown=int(row.get("n_unknown", 0)),
                x_het=float(row.get("X_het", 0)),
                x_hom_ref=float(row.get("X_hom_ref", 0)),
                y_het=float(row.get("Y_het", 0) or 0),
                y_hom_ref=float(row.get("Y_hom_ref", 0) or 0),
                inferred_sex=row.get("sex", "unknown"),
                gt_depth_mean=float(row.get("gt_depth_mean", 0)),
                gt_depth_sd=float(row.get("gt_depth_sd", 0)),
                depth_mean=float(row.get("depth_mean", 0)),
                depth_sd=float(row.get("depth_sd", 0)),
                n_snps=int(row.get("n_snps", 0) or 0),
            )
            samples.append(sample)
    return samples


def parse_pairs_tsv(tsv_path: Path) -> list[SomalierPair]:
    """Parse somalier pairs.tsv output."""
    pairs = []
    with tsv_path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            pair = SomalierPair(
                sample_a=row.get("#sample_a", row.get("sample_a", "")),
                sample_b=row.get("sample_b", ""),
                relatedness=float(row.get("relatedness", 0)),
                ibs0=int(row.get("ibs0", 0)),
                ibs2=int(row.get("ibs2", 0)),
                hom_concordance=float(row.get("hom_concordance", 0)),
                hets_a=int(row.get("hets_a", 0)),
                hets_b=int(row.get("hets_b", 0)),
                shared_hets=int(row.get("shared_hets", 0)),
                n=int(row.get("n", 0)),
                x_ibs0=int(row.get("x_ibs0", 0)),
                x_ibs2=int(row.get("x_ibs2", 0)),
                expected_relatedness=float(row.get("expected_relatedness", -1)),
            )
            pairs.append(pair)
    return pairs


# --------------------------------------------------------------------------- #
# Validation Checks
# --------------------------------------------------------------------------- #

def check_parent_child_relatedness(
    proband_id: str,
    parent_id: str,
    parent_role: str,
    pairs: list[SomalierPair],
) -> QCCheck:
    """Check parent-child relatedness is within expected range."""
    for pair in pairs:
        if pair.involves(proband_id) and pair.involves(parent_id):
            rel = pair.relatedness
            expected = f"{THRESHOLDS['parent_child_relatedness_min']}-{THRESHOLDS['parent_child_relatedness_max']}"
            if THRESHOLDS["parent_child_relatedness_min"] <= rel <= THRESHOLDS["parent_child_relatedness_max"]:
                return QCCheck(
                    name=f"Proband-{parent_role} relatedness",
                    status="PASS",
                    expected=expected,
                    observed=f"{rel:.3f}",
                )
            else:
                return QCCheck(
                    name=f"Proband-{parent_role} relatedness",
                    status="FAIL",
                    expected=expected,
                    observed=f"{rel:.3f}",
                    details=f"Relatedness {rel:.3f} outside expected range for parent-child",
                )
    return QCCheck(
        name=f"Proband-{parent_role} relatedness",
        status="FAIL",
        expected="pair found",
        observed="pair not found",
        details="Could not find relatedness pair in somalier output",
    )


def check_parent_child_ibs0(
    proband_id: str,
    parent_id: str,
    parent_role: str,
    pairs: list[SomalierPair],
) -> QCCheck:
    """Check parent-child IBS0 is 0 (no Mendelian errors)."""
    for pair in pairs:
        if pair.involves(proband_id) and pair.involves(parent_id):
            ibs0 = pair.ibs0
            if ibs0 == THRESHOLDS["parent_child_ibs0_max"]:
                return QCCheck(
                    name=f"Proband-{parent_role} IBS0",
                    status="PASS",
                    expected="0",
                    observed=str(ibs0),
                )
            else:
                return QCCheck(
                    name=f"Proband-{parent_role} IBS0",
                    status="FAIL",
                    expected="0",
                    observed=str(ibs0),
                    details=f"IBS0={ibs0} indicates potential sample swap or non-parent",
                )
    return QCCheck(
        name=f"Proband-{parent_role} IBS0",
        status="FAIL",
        expected="pair found",
        observed="pair not found",
    )


def check_parents_unrelated(
    mother_id: str,
    father_id: str,
    pairs: list[SomalierPair],
) -> QCCheck:
    """Check that parents are unrelated (not consanguineous)."""
    for pair in pairs:
        if pair.involves(mother_id) and pair.involves(father_id):
            rel = pair.relatedness
            if rel < THRESHOLDS["unrelated_relatedness_max"]:
                return QCCheck(
                    name="Parents unrelated",
                    status="PASS",
                    expected=f"<{THRESHOLDS['unrelated_relatedness_max']}",
                    observed=f"{rel:.3f}",
                )
            else:
                return QCCheck(
                    name="Parents unrelated",
                    status="WARN",
                    expected=f"<{THRESHOLDS['unrelated_relatedness_max']}",
                    observed=f"{rel:.3f}",
                    details=f"Parents show elevated relatedness ({rel:.3f}), possible consanguinity",
                )
    return QCCheck(
        name="Parents unrelated",
        status="FAIL",
        expected="pair found",
        observed="pair not found",
    )


def check_sex_concordance(
    sample_id: str,
    expected_sex: str,
    samples: list[SomalierSample],
) -> QCCheck:
    """Check that inferred sex matches expected sex from PED."""
    for sample in samples:
        if sample.sample_id == sample_id:
            inferred = sample.inferred_sex.upper()[0] if sample.inferred_sex else "U"
            expected = expected_sex.upper()[0] if expected_sex else "U"
            if expected in ("U", "0") or inferred == expected:
                return QCCheck(
                    name=f"{sample_id} sex concordance",
                    status="PASS",
                    expected=expected_sex,
                    observed=sample.inferred_sex,
                )
            else:
                return QCCheck(
                    name=f"{sample_id} sex concordance",
                    status="FAIL",
                    expected=expected_sex,
                    observed=sample.inferred_sex,
                    details=f"Expected {expected_sex}, inferred {sample.inferred_sex}",
                )
    return QCCheck(
        name=f"{sample_id} sex concordance",
        status="FAIL",
        expected="sample found",
        observed="sample not found",
    )


def check_sample_integrity(
    sample_id: str,
    samples: list[SomalierSample],
) -> QCCheck:
    """Check sample has sufficient genotype calls (not contaminated/failed)."""
    for sample in samples:
        if sample.sample_id == sample_id:
            calls = sample.total_genotype_calls
            threshold = THRESHOLDS["min_genotype_calls"]
            if calls >= threshold:
                return QCCheck(
                    name=f"{sample_id} integrity",
                    status="PASS",
                    expected=f">={threshold}",
                    observed=str(calls),
                )
            else:
                return QCCheck(
                    name=f"{sample_id} integrity",
                    status="FAIL",
                    expected=f">={threshold}",
                    observed=str(calls),
                    details=f"Low genotype calls ({calls}) may indicate contamination or extraction failure",
                )
    return QCCheck(
        name=f"{sample_id} integrity",
        status="FAIL",
        expected="sample found",
        observed="sample not found",
    )


def check_no_duplicates(pairs: list[SomalierPair]) -> QCCheck:
    """Check that no sample pairs have relatedness indicating duplicates/swaps."""
    threshold = THRESHOLDS["duplicate_relatedness_min"]
    duplicates = []
    for pair in pairs:
        if pair.relatedness >= threshold:
            duplicates.append(f"{pair.sample_a}-{pair.sample_b}: {pair.relatedness:.3f}")
    if not duplicates:
        return QCCheck(
            name="No duplicates",
            status="PASS",
            expected=f"all pairs <{threshold}",
            observed="no duplicates found",
        )
    else:
        return QCCheck(
            name="No duplicates",
            status="FAIL",
            expected=f"all pairs <{threshold}",
            observed=", ".join(duplicates),
            details="Potential sample duplicates or swaps detected",
        )


def validate_trio(
    proband: PedSample,
    mother: PedSample,
    father: PedSample,
    samples: list[SomalierSample],
    pairs: list[SomalierPair],
) -> list[QCCheck]:
    """Run all validation checks on a trio."""
    checks = []

    # Parent-child relatedness checks
    checks.append(check_parent_child_relatedness(
        proband.sample_id, mother.sample_id, "Mother", pairs
    ))
    checks.append(check_parent_child_relatedness(
        proband.sample_id, father.sample_id, "Father", pairs
    ))

    # IBS0 checks
    checks.append(check_parent_child_ibs0(
        proband.sample_id, mother.sample_id, "Mother", pairs
    ))
    checks.append(check_parent_child_ibs0(
        proband.sample_id, father.sample_id, "Father", pairs
    ))

    # Parents unrelated
    checks.append(check_parents_unrelated(
        mother.sample_id, father.sample_id, pairs
    ))

    # Sex concordance
    checks.append(check_sex_concordance(
        proband.sample_id, proband.expected_sex, samples
    ))
    checks.append(check_sex_concordance(
        mother.sample_id, mother.expected_sex, samples
    ))
    checks.append(check_sex_concordance(
        father.sample_id, father.expected_sex, samples
    ))

    # Sample integrity
    checks.append(check_sample_integrity(proband.sample_id, samples))
    checks.append(check_sample_integrity(mother.sample_id, samples))
    checks.append(check_sample_integrity(father.sample_id, samples))

    # Duplicate detection
    checks.append(check_no_duplicates(pairs))

    return checks


# --------------------------------------------------------------------------- #
# Somalier Execution
# --------------------------------------------------------------------------- #

def run_somalier_extract(
    input_files: list[Path],
    output_dir: Path,
    reference: Path,
    sites: Path,
) -> dict[str, Any]:
    """Run somalier extract on input BAM/CRAM/VCF files."""
    somalier_bin = check_somalier()
    if not somalier_bin:
        return {"success": False, "error": "somalier binary not found on PATH"}

    extract_dir = output_dir / "somalier_extract"
    extract_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        somalier_bin, "extract",
        "-s", str(sites),
        "-f", str(reference),
        "-d", str(extract_dir),
    ] + [str(f) for f in input_files]

    try:
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=600,
        )
        if result.returncode != 0:
            return {"success": False, "error": result.stderr, "command": " ".join(cmd)}
        somalier_files = list(extract_dir.glob("*.somalier"))
        return {
            "success": True,
            "output_dir": str(extract_dir),
            "somalier_files": [str(f) for f in somalier_files],
        }
    except subprocess.TimeoutExpired:
        return {"success": False, "error": "somalier extract timed out"}
    except Exception as e:
        return {"success": False, "error": str(e)}


def run_somalier_relate(
    somalier_files: list[Path],
    output_dir: Path,
    ped_path: Path | None = None,
) -> dict[str, Any]:
    """Run somalier relate on extracted .somalier files."""
    somalier_bin = check_somalier()
    if not somalier_bin:
        return {"success": False, "error": "somalier binary not found on PATH"}

    relate_dir = output_dir / "somalier_relate"
    relate_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        somalier_bin, "relate",
        "-o", str(relate_dir / "somalier"),
    ]
    if ped_path:
        cmd.extend(["--ped", str(ped_path)])
    cmd.extend([str(f) for f in somalier_files])

    try:
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=600,
        )
        if result.returncode != 0:
            return {"success": False, "error": result.stderr, "command": " ".join(cmd)}
        return {
            "success": True,
            "output_dir": str(relate_dir),
            "samples_tsv": str(relate_dir / "somalier.samples.tsv"),
            "pairs_tsv": str(relate_dir / "somalier.pairs.tsv"),
            "html": str(relate_dir / "somalier.html"),
        }
    except subprocess.TimeoutExpired:
        return {"success": False, "error": "somalier relate timed out"}
    except Exception as e:
        return {"success": False, "error": str(e)}


# --------------------------------------------------------------------------- #
# Demo Mode
# --------------------------------------------------------------------------- #

def make_demo_outputs(output_dir: Path) -> tuple[list[SomalierSample], list[SomalierPair], Path]:
    """Generate synthetic somalier outputs for demo mode."""
    # Create demo PED file
    ped_path = output_dir / "demo_trio.ped"
    ped_content = """# Demo trio PED file
FAM001	PROBAND_01	FATHER_01	MOTHER_01	2	2
FAM001	MOTHER_01	0	0	2	1
FAM001	FATHER_01	0	0	1	1
"""
    ped_path.write_text(ped_content, encoding="utf-8")

    # Synthetic samples
    samples = [
        SomalierSample(
            sample_id="PROBAND_01",
            family_id="FAM001",
            n_hom_ref=8500,
            n_het=6200,
            n_hom_alt=2100,
            n_unknown=200,
            x_het=0.42,
            x_hom_ref=0.55,
            inferred_sex="female",
            gt_depth_mean=35.2,
            n_snps=17000,
        ),
        SomalierSample(
            sample_id="MOTHER_01",
            family_id="FAM001",
            n_hom_ref=8600,
            n_het=6100,
            n_hom_alt=2050,
            n_unknown=250,
            x_het=0.45,
            x_hom_ref=0.52,
            inferred_sex="female",
            gt_depth_mean=32.8,
            n_snps=17000,
        ),
        SomalierSample(
            sample_id="FATHER_01",
            family_id="FAM001",
            n_hom_ref=8550,
            n_het=6150,
            n_hom_alt=2080,
            n_unknown=220,
            x_het=0.02,
            x_hom_ref=0.95,
            y_hom_ref=0.90,
            inferred_sex="male",
            gt_depth_mean=34.1,
            n_snps=17000,
        ),
    ]

    # Synthetic pairs - realistic values for a trio
    pairs = [
        SomalierPair(
            sample_a="PROBAND_01",
            sample_b="MOTHER_01",
            relatedness=0.498,
            ibs0=0,
            ibs2=12500,
            hom_concordance=0.95,
            n=16800,
            expected_relatedness=0.5,
        ),
        SomalierPair(
            sample_a="PROBAND_01",
            sample_b="FATHER_01",
            relatedness=0.502,
            ibs0=0,
            ibs2=12480,
            hom_concordance=0.94,
            n=16750,
            expected_relatedness=0.5,
        ),
        SomalierPair(
            sample_a="MOTHER_01",
            sample_b="FATHER_01",
            relatedness=0.001,
            ibs0=1850,
            ibs2=8200,
            hom_concordance=0.72,
            n=16700,
            expected_relatedness=0.0,
        ),
    ]

    # Write synthetic TSV files
    tables_dir = output_dir / "tables"
    tables_dir.mkdir(parents=True, exist_ok=True)

    # Write samples.csv
    samples_csv = tables_dir / "samples.csv"
    with samples_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "sample_id", "family_id", "n_hom_ref", "n_het", "n_hom_alt",
            "n_unknown", "inferred_sex", "total_genotype_calls", "gt_depth_mean"
        ])
        for s in samples:
            writer.writerow([
                s.sample_id, s.family_id, s.n_hom_ref, s.n_het, s.n_hom_alt,
                s.n_unknown, s.inferred_sex, s.total_genotype_calls, s.gt_depth_mean
            ])

    # Write pairs.csv
    pairs_csv = tables_dir / "pairs.csv"
    with pairs_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "sample_a", "sample_b", "relatedness", "ibs0", "ibs2",
            "hom_concordance", "n", "expected_relatedness"
        ])
        for p in pairs:
            writer.writerow([
                p.sample_a, p.sample_b, p.relatedness, p.ibs0, p.ibs2,
                p.hom_concordance, p.n, p.expected_relatedness
            ])

    return samples, pairs, ped_path


# --------------------------------------------------------------------------- #
# Output Writing
# --------------------------------------------------------------------------- #

def write_report(result: TrioQCResult, output_dir: Path) -> str:
    """Generate markdown report."""
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    overall = "PASS" if result.all_passed else "FAIL"

    lines = [
        "# Trio QC Report",
        "",
        f"**Date**: {now}",
        f"**Mode**: {'Demo (synthetic data)' if result.is_demo else 'Production'}",
        f"**Overall Status**: **{overall}**",
        "",
        "## Trio Members",
        "",
        f"- **Proband**: {result.proband_id}",
        f"- **Mother**: {result.mother_id}",
        f"- **Father**: {result.father_id}",
        "",
        "## Validation Checks",
        "",
        "| Check | Status | Expected | Observed | Details |",
        "|-------|--------|----------|----------|---------|",
    ]

    for check in result.checks:
        status_icon = "PASS" if check.passed else "FAIL"
        lines.append(
            f"| {check.name} | {status_icon} | {check.expected} | {check.observed} | {check.details} |"
        )

    lines.extend([
        "",
        "## Summary",
        "",
        f"- **Total checks**: {len(result.checks)}",
        f"- **Passed**: {result.pass_count}",
        f"- **Failed**: {result.fail_count}",
        "",
        "## Thresholds Used",
        "",
        "| Parameter | Value | Source |",
        "|-----------|-------|--------|",
        f"| Parent-child relatedness | {THRESHOLDS['parent_child_relatedness_min']}-{THRESHOLDS['parent_child_relatedness_max']} | Somalier docs |",
        f"| Parent-child IBS0 | {THRESHOLDS['parent_child_ibs0_max']} | Expected for first-degree |",
        f"| Unrelated threshold | <{THRESHOLDS['unrelated_relatedness_max']} | Below first-cousin |",
        f"| Duplicate threshold | >={THRESHOLDS['duplicate_relatedness_min']} | Sample swap indicator |",
        f"| Min genotype calls | {THRESHOLDS['min_genotype_calls']} | Quality indicator |",
        "",
        "## Interpretation",
        "",
        "- **PASS**: All checks passed, trio relationships are confirmed.",
        "- **FAIL**: One or more checks failed. Review individual failures for details.",
        "- **Parent-child IBS0 > 0**: Indicates potential Mendelian errors or sample swap.",
        "- **Low genotype calls**: May indicate contamination, low coverage, or extraction failure.",
        "",
        "---",
        "",
        f"*{DISCLAIMER}*",
    ])

    report_content = "\n".join(lines) + "\n"
    (output_dir / "report.md").write_text(report_content, encoding="utf-8")
    return report_content


def write_outputs(result: TrioQCResult, output_dir: Path, demo: bool) -> None:
    """Write all output files."""
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "tables").mkdir(exist_ok=True)
    (output_dir / "reproducibility").mkdir(exist_ok=True)

    # Write result.json
    result_dict = result.to_dict()
    (output_dir / "result.json").write_text(
        json.dumps(result_dict, indent=2) + "\n",
        encoding="utf-8"
    )

    # Write report.md
    write_report(result, output_dir)


def write_repro_bundle(output_dir: Path, demo: bool, ped_path: Path | None) -> None:
    """Write reproducibility bundle."""
    write_environment_yml(
        output_dir,
        env_name="clawbio-trio-qc",
        pip_deps=[],
        conda_deps=["somalier>=0.2.19"],
        channels=["conda-forge", "bioconda"],
    )

    args: list[str | ReproPath] = []
    if demo:
        args.append("--demo")
    elif ped_path:
        args.extend(["--ped", ReproPath(ped_path, "auto")])
    args.extend(["--output", ReproPath(output_dir, "output_dir")])

    write_portable_commands_sh(
        output_dir,
        ReproCommand(
            script_path=Path("skills/trio-qc/trio_qc.py"),
            args=args,
            comment="Reproduce this trio-qc run",
        ),
        repo_root=_PROJECT_ROOT,
    )

    write_checksums(
        [
            output_dir / "report.md",
            output_dir / "result.json",
            output_dir / "tables" / "samples.csv",
            output_dir / "tables" / "pairs.csv",
        ],
        output_dir,
        anchor=output_dir,
    )


# --------------------------------------------------------------------------- #
# Main CLI
# --------------------------------------------------------------------------- #

def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Trio QC — Validate trio samples using Somalier"
    )
    parser.add_argument(
        "--input",
        nargs="+",
        type=Path,
        help="BAM/CRAM/VCF files for trio members",
    )
    parser.add_argument(
        "--somalier",
        nargs="+",
        type=Path,
        help="Pre-extracted .somalier files for trio members",
    )
    parser.add_argument(
        "--ped",
        type=Path,
        help="Pedigree file (PED format)",
    )
    parser.add_argument(
        "--reference",
        type=Path,
        help="Reference genome FASTA (required for BAM/CRAM input)",
    )
    parser.add_argument(
        "--sites",
        type=Path,
        help="Somalier sites VCF (required for BAM/CRAM input)",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("trio_qc_out"),
        help="Output directory",
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="Run with synthetic demo data (no somalier binary needed)",
    )

    args = parser.parse_args(argv)

    # Demo mode
    if args.demo:
        print("  Running Trio QC in demo mode with synthetic data...")
        output_dir = args.output.resolve()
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
            },
            is_demo=True,
        )

        write_outputs(result, output_dir, demo=True)
        write_repro_bundle(output_dir, demo=True, ped_path=None)

        status = "PASS" if result.all_passed else "FAIL"
        print(f"  Trio QC complete. Status: {status}")
        print(f"  Report: {output_dir / 'report.md'}")
        return 0

    # Validation for non-demo mode
    if not args.ped:
        parser.error("--ped is required unless --demo is specified")

    if not args.input and not args.somalier:
        parser.error("Either --input or --somalier is required unless --demo is specified")

    if args.input and (not args.reference or not args.sites):
        parser.error("--reference and --sites are required when using --input")

    # Check somalier availability
    if not check_somalier():
        print("ERROR: somalier binary not found on PATH.", file=sys.stderr)
        print("Install with: conda install -c bioconda somalier", file=sys.stderr)
        return 1

    output_dir = args.output.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    # Parse PED file
    try:
        ped_samples = parse_ped_file(args.ped)
        proband, mother, father = find_trio_in_ped(ped_samples)
    except ValueError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1

    print(f"  Trio identified: Proband={proband.sample_id}, Mother={mother.sample_id}, Father={father.sample_id}")

    # Run somalier extract if needed
    if args.input:
        print("  Running somalier extract...")
        extract_result = run_somalier_extract(
            args.input, output_dir, args.reference, args.sites
        )
        if not extract_result["success"]:
            print(f"ERROR: somalier extract failed: {extract_result['error']}", file=sys.stderr)
            return 1
        somalier_files = [Path(f) for f in extract_result["somalier_files"]]
    else:
        somalier_files = args.somalier

    # Run somalier relate
    print("  Running somalier relate...")
    relate_result = run_somalier_relate(somalier_files, output_dir, args.ped)
    if not relate_result["success"]:
        print(f"ERROR: somalier relate failed: {relate_result['error']}", file=sys.stderr)
        return 1

    # Parse outputs
    samples = parse_samples_tsv(Path(relate_result["samples_tsv"]))
    pairs = parse_pairs_tsv(Path(relate_result["pairs_tsv"]))

    # Copy somalier HTML to figures
    figures_dir = output_dir / "figures"
    figures_dir.mkdir(exist_ok=True)
    html_src = Path(relate_result["html"])
    if html_src.exists():
        shutil.copy(html_src, figures_dir / "somalier.html")

    # Write tables
    tables_dir = output_dir / "tables"
    tables_dir.mkdir(exist_ok=True)

    # Write samples.csv
    with (tables_dir / "samples.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "sample_id", "family_id", "n_hom_ref", "n_het", "n_hom_alt",
            "n_unknown", "inferred_sex", "total_genotype_calls", "gt_depth_mean"
        ])
        for s in samples:
            writer.writerow([
                s.sample_id, s.family_id, s.n_hom_ref, s.n_het, s.n_hom_alt,
                s.n_unknown, s.inferred_sex, s.total_genotype_calls, s.gt_depth_mean
            ])

    # Write pairs.csv
    with (tables_dir / "pairs.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "sample_a", "sample_b", "relatedness", "ibs0", "ibs2",
            "hom_concordance", "n", "expected_relatedness"
        ])
        for p in pairs:
            writer.writerow([
                p.sample_a, p.sample_b, p.relatedness, p.ibs0, p.ibs2,
                p.hom_concordance, p.n, p.expected_relatedness
            ])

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
        },
        is_demo=False,
    )

    write_outputs(result, output_dir, demo=False)
    write_repro_bundle(output_dir, demo=False, ped_path=args.ped)

    status = "PASS" if result.all_passed else "FAIL"
    print(f"  Trio QC complete. Status: {status}")
    print(f"  Report: {output_dir / 'report.md'}")

    return 0 if result.all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
