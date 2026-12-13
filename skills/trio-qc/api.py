"""
api.py — Programmatic API for Trio QC skill
=============================================
Provides a `run()` function for use in pipelines and chaining.

Usage:
    from skills.trio_qc import api as trio_qc_api

    result = trio_qc_api.run(
        somalier_dir="/path/to/somalier_output",
        proband_id="PROBAND_01",
        mother_id="MOTHER_01",
        father_id="FATHER_01",
    )

    if result["all_passed"]:
        print("Trio QC passed!")
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from .trio_qc import (
    TrioQCResult,
    PedSample,
    SomalierSample,
    SomalierPair,
    parse_samples_tsv,
    parse_pairs_tsv,
    parse_ped_file,
    find_trio_in_ped,
    validate_trio,
    make_demo_outputs,
    write_outputs,
    write_repro_bundle,
    THRESHOLDS,
)


def run(
    somalier_dir: str | Path | None = None,
    ped_path: str | Path | None = None,
    proband_id: str | None = None,
    mother_id: str | None = None,
    father_id: str | None = None,
    output_dir: str | Path | None = None,
    demo: bool = False,
) -> dict[str, Any]:
    """Run trio QC validation programmatically.

    Can be used in two modes:
    1. With a PED file: Automatically identifies trio members.
    2. With explicit IDs: Provide proband_id, mother_id, father_id directly.

    Args:
        somalier_dir: Directory containing somalier output (samples.tsv, pairs.tsv).
        ped_path: Path to PED file (optional if IDs are provided directly).
        proband_id: Sample ID of proband (required if ped_path not provided).
        mother_id: Sample ID of mother (required if ped_path not provided).
        father_id: Sample ID of father (required if ped_path not provided).
        output_dir: Directory to write outputs (optional).
        demo: If True, use synthetic demo data.

    Returns:
        Dictionary with validation results:
        {
            "success": bool,
            "all_passed": bool,
            "proband_id": str,
            "mother_id": str,
            "father_id": str,
            "checks": list[dict],
            "samples": list[dict],
            "pairs": list[dict],
            "summary": dict,
            "thresholds": dict,
        }
    """
    # Demo mode
    if demo:
        if output_dir is None:
            output_dir = Path("trio_qc_demo_out")
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)

        samples, pairs, demo_ped = make_demo_outputs(output_dir)
        ped_samples = parse_ped_file(demo_ped)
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

        write_outputs(result, output_dir)
        write_repro_bundle(output_dir, demo=True, ped_path=None)

        return {
            **result.to_dict(),
            "all_passed": result.all_passed,
            "output_dir": str(output_dir),
            "thresholds": THRESHOLDS,
        }

    # Validation
    if somalier_dir is None:
        raise ValueError("somalier_dir is required unless demo=True")

    somalier_dir = Path(somalier_dir)

    # Look for somalier output files
    samples_tsv = somalier_dir / "somalier.samples.tsv"
    pairs_tsv = somalier_dir / "somalier.pairs.tsv"

    # Try alternative naming patterns
    if not samples_tsv.exists():
        candidates = list(somalier_dir.glob("*.samples.tsv"))
        if candidates:
            samples_tsv = candidates[0]

    if not pairs_tsv.exists():
        candidates = list(somalier_dir.glob("*.pairs.tsv"))
        if candidates:
            pairs_tsv = candidates[0]

    if not samples_tsv.exists():
        raise FileNotFoundError(f"samples.tsv not found in {somalier_dir}")
    if not pairs_tsv.exists():
        raise FileNotFoundError(f"pairs.tsv not found in {somalier_dir}")

    # Parse somalier outputs
    samples = parse_samples_tsv(samples_tsv)
    pairs = parse_pairs_tsv(pairs_tsv)

    # Get trio IDs from PED or parameters
    if ped_path:
        ped_samples = parse_ped_file(Path(ped_path))
        proband, mother, father = find_trio_in_ped(ped_samples)
        proband_id = proband.sample_id
        mother_id = mother.sample_id
        father_id = father.sample_id

        # Create PedSample objects
        proband_ped = proband
        mother_ped = mother
        father_ped = father
    else:
        if not all([proband_id, mother_id, father_id]):
            raise ValueError(
                "Either ped_path or all of (proband_id, mother_id, father_id) must be provided"
            )

        # Create minimal PedSample objects
        proband_ped = PedSample(
            family_id="FAM",
            sample_id=proband_id,
            father_id=father_id,
            mother_id=mother_id,
            sex=0,  # unknown
            phenotype=2,  # affected
        )
        mother_ped = PedSample(
            family_id="FAM",
            sample_id=mother_id,
            father_id="0",
            mother_id="0",
            sex=2,  # female
            phenotype=1,  # unaffected
        )
        father_ped = PedSample(
            family_id="FAM",
            sample_id=father_id,
            father_id="0",
            mother_id="0",
            sex=1,  # male
            phenotype=1,  # unaffected
        )

    # Run validation
    checks = validate_trio(proband_ped, mother_ped, father_ped, samples, pairs)

    result = TrioQCResult(
        success=True,
        proband_id=proband_id,
        mother_id=mother_id,
        father_id=father_id,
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

    # Write outputs if requested
    if output_dir:
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        write_outputs(result, output_dir)
        write_repro_bundle(
            output_dir,
            demo=False,
            ped_path=Path(ped_path) if ped_path else None,
            somalier_dir=somalier_dir,
        )

    return {
        **result.to_dict(),
        "all_passed": result.all_passed,
        "output_dir": str(output_dir) if output_dir else None,
        "thresholds": THRESHOLDS,
    }


def validate_from_tsvs(
    samples_tsv: str | Path,
    pairs_tsv: str | Path,
    proband_id: str,
    mother_id: str,
    father_id: str,
) -> dict[str, Any]:
    """Validate a trio directly from somalier TSV files.

    This is a convenience function when you already have the TSV paths
    and trio IDs.

    Args:
        samples_tsv: Path to somalier samples.tsv file.
        pairs_tsv: Path to somalier pairs.tsv file.
        proband_id: Sample ID of proband.
        mother_id: Sample ID of mother.
        father_id: Sample ID of father.

    Returns:
        Dictionary with validation results.
    """
    samples = parse_samples_tsv(Path(samples_tsv))
    pairs = parse_pairs_tsv(Path(pairs_tsv))

    # Create minimal PedSample objects
    proband = PedSample(
        family_id="FAM",
        sample_id=proband_id,
        father_id=father_id,
        mother_id=mother_id,
        sex=0,
        phenotype=2,
    )
    mother = PedSample(
        family_id="FAM",
        sample_id=mother_id,
        father_id="0",
        mother_id="0",
        sex=2,
        phenotype=1,
    )
    father = PedSample(
        family_id="FAM",
        sample_id=father_id,
        father_id="0",
        mother_id="0",
        sex=1,
        phenotype=1,
    )

    checks = validate_trio(proband, mother, father, samples, pairs)

    return {
        "success": True,
        "all_passed": all(c.passed for c in checks),
        "proband_id": proband_id,
        "mother_id": mother_id,
        "father_id": father_id,
        "checks": [
            {
                "name": c.name,
                "status": c.status,
                "expected": c.expected,
                "observed": c.observed,
                "details": c.details,
                "passed": c.passed,
            }
            for c in checks
        ],
        "summary": {
            "pass_count": sum(1 for c in checks if c.passed),
            "fail_count": sum(1 for c in checks if not c.passed),
            "total_checks": len(checks),
        },
        "thresholds": THRESHOLDS,
    }
