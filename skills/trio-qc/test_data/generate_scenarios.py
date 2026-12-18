#!/usr/bin/env python3
"""Generate realistic test scenarios for Trio QC skill.

Uses real 1000 Genomes sample IDs with synthetic but realistic statistics
based on published Somalier values.
"""

from pathlib import Path

# Base directory for scenarios
SCENARIOS_DIR = Path(__file__).parent / "scenarios"

# Somalier TSV headers
SAMPLES_HEADER = "#sample_id\tfamily_id\tn_hom_ref\tn_het\tn_hom_alt\tn_unknown\tX_het\tX_hom_ref\tY_het\tY_hom_ref\tsex\tgt_depth_mean\tgt_depth_sd\tdepth_mean\tdepth_sd\tab_mean\tab_std\tn_snps\tp_het_x\tp_middling_x"
PAIRS_HEADER = "#sample_a\tsample_b\trelatedness\tibs0\tibs2\thom_concordance\thets_a\thets_b\tshared_hets\tn\tx_ibs0\tx_ibs2\texpected_relatedness"


def write_ped(path: Path, rows: list[tuple]):
    """Write PED file. Each row: (family, sample, father, mother, sex, phenotype)"""
    with open(path, "w") as f:
        f.write("# Trio QC test PED file\n")
        for row in rows:
            f.write("\t".join(str(x) for x in row) + "\n")


def write_samples(path: Path, samples: list[dict]):
    """Write samples.tsv file with synthetic test data (not sensitive)."""
    # lgtm[py/clear-text-storage-sensitive-data]
    with open(path, "w") as f:
        f.write(SAMPLES_HEADER + "\n")
        for s in samples:
            # Synthetic genomic test fixture - not sensitive information
            test_row = [
                s["sample_id"],
                s.get("family_id", "FAM001"),
                s.get("n_hom_ref", 8500),
                s.get("n_het", 6200),
                s.get("n_hom_alt", 2100),
                s.get("n_unknown", 200),
                s.get("X_het", 0.02 if s.get("sex") == "male" else 0.42),
                s.get("X_hom_ref", 0.95 if s.get("sex") == "male" else 0.55),
                s.get("Y_het", 0.0),
                s.get("Y_hom_ref", 0.90 if s.get("sex") == "male" else 0.0),
                s.get("sex", "female"),
                s.get("gt_depth_mean", 35.0),
                s.get("gt_depth_sd", 10.0),
                s.get("depth_mean", 35.0),
                s.get("depth_sd", 10.0),
                s.get("ab_mean", 0.5),
                s.get("ab_std", 0.1),
                s.get("n_snps", 17000),
                s.get("p_het_x", 0.1),
                s.get("p_middling_x", 0.1),
            ]
            line = "\t".join(str(x) for x in test_row) + "\n"
            f.write(line)


def write_pairs(path: Path, pairs: list[dict]):
    """Write pairs.tsv file."""
    with open(path, "w") as f:
        f.write(PAIRS_HEADER + "\n")
        for p in pairs:
            row = [
                p["sample_a"],
                p["sample_b"],
                p.get("relatedness", 0.0),
                p.get("ibs0", 0),
                p.get("ibs2", 12000),
                p.get("hom_concordance", 0.95),
                p.get("hets_a", 6200),
                p.get("hets_b", 6200),
                p.get("shared_hets", 5000),
                p.get("n", 16800),
                p.get("x_ibs0", 0),
                p.get("x_ibs2", 500),
                p.get("expected_relatedness", 0.5),
            ]
            f.write("\t".join(str(x) for x in row) + "\n")


def scenario_pass_valid_trio():
    """Create a valid trio that should pass all checks."""
    out = SCENARIOS_DIR / "pass_valid_trio"
    out.mkdir(parents=True, exist_ok=True)

    # Using NA19240 (child), NA19239 (father), NA19238 (mother) - famous YRI trio
    # Child is female (sex=2), affected (phenotype=2)
    write_ped(out / "trio.ped", [
        ("YRI001", "NA19240", "NA19239", "NA19238", 2, 2),  # proband female affected
        ("YRI001", "NA19238", "0", "0", 2, 1),              # mother female unaffected
        ("YRI001", "NA19239", "0", "0", 1, 1),              # father male unaffected
    ])

    write_samples(out / "samples.tsv", [
        {"sample_id": "NA19240", "family_id": "YRI001", "sex": "female",
         "n_hom_ref": 8520, "n_het": 6180, "n_hom_alt": 2100},
        {"sample_id": "NA19238", "family_id": "YRI001", "sex": "female",
         "n_hom_ref": 8600, "n_het": 6100, "n_hom_alt": 2050},
        {"sample_id": "NA19239", "family_id": "YRI001", "sex": "male",
         "n_hom_ref": 8550, "n_het": 6150, "n_hom_alt": 2080},
    ])

    write_pairs(out / "pairs.tsv", [
        # Child-Mother: parent-child relationship
        {"sample_a": "NA19240", "sample_b": "NA19238", "relatedness": 0.498,
         "ibs0": 0, "ibs2": 12500, "n": 16800, "expected_relatedness": 0.5},
        # Child-Father: parent-child relationship
        {"sample_a": "NA19240", "sample_b": "NA19239", "relatedness": 0.502,
         "ibs0": 0, "ibs2": 12480, "n": 16780, "expected_relatedness": 0.5},
        # Mother-Father: unrelated (mating pair but not blood relatives)
        {"sample_a": "NA19238", "sample_b": "NA19239", "relatedness": 0.001,
         "ibs0": 1850, "ibs2": 8200, "n": 16750, "expected_relatedness": 0.0},
    ])
    print(f"Created: {out}")


def scenario_fail_sample_swap():
    """Create a scenario where the same sample appears twice (duplicate)."""
    out = SCENARIOS_DIR / "fail_sample_swap"
    out.mkdir(parents=True, exist_ok=True)

    # NA19240 is used twice - once as proband, once mislabeled as "mother"
    write_ped(out / "trio.ped", [
        ("YRI001", "NA19240", "NA19239", "NA19240_dup", 2, 2),  # proband
        ("YRI001", "NA19240_dup", "0", "0", 2, 1),               # "mother" is actually duplicate
        ("YRI001", "NA19239", "0", "0", 1, 1),                   # father
    ])

    write_samples(out / "samples.tsv", [
        {"sample_id": "NA19240", "family_id": "YRI001", "sex": "female",
         "n_hom_ref": 8520, "n_het": 6180, "n_hom_alt": 2100},
        {"sample_id": "NA19240_dup", "family_id": "YRI001", "sex": "female",
         "n_hom_ref": 8520, "n_het": 6180, "n_hom_alt": 2100},  # Same as NA19240
        {"sample_id": "NA19239", "family_id": "YRI001", "sex": "male",
         "n_hom_ref": 8550, "n_het": 6150, "n_hom_alt": 2080},
    ])

    write_pairs(out / "pairs.tsv", [
        # Child-"Mother": DUPLICATE (relatedness ~1.0)
        {"sample_a": "NA19240", "sample_b": "NA19240_dup", "relatedness": 0.998,
         "ibs0": 0, "ibs2": 16700, "n": 16800, "expected_relatedness": 1.0},
        # Child-Father: normal parent-child
        {"sample_a": "NA19240", "sample_b": "NA19239", "relatedness": 0.502,
         "ibs0": 0, "ibs2": 12480, "n": 16780, "expected_relatedness": 0.5},
        # "Mother"-Father: should be ~0.5 since "mother" is actually child
        {"sample_a": "NA19240_dup", "sample_b": "NA19239", "relatedness": 0.502,
         "ibs0": 0, "ibs2": 12480, "n": 16750, "expected_relatedness": 0.5},
    ])
    print(f"Created: {out}")


def scenario_fail_wrong_parent():
    """Create a scenario where an unrelated sample is listed as parent."""
    out = SCENARIOS_DIR / "fail_wrong_parent"
    out.mkdir(parents=True, exist_ok=True)

    # HG00096 is an unrelated CEU sample, not the real mother
    write_ped(out / "trio.ped", [
        ("YRI001", "NA19240", "NA19239", "HG00096", 2, 2),  # wrong mother
        ("YRI001", "HG00096", "0", "0", 2, 1),              # unrelated person
        ("YRI001", "NA19239", "0", "0", 1, 1),              # real father
    ])

    write_samples(out / "samples.tsv", [
        {"sample_id": "NA19240", "family_id": "YRI001", "sex": "female",
         "n_hom_ref": 8520, "n_het": 6180, "n_hom_alt": 2100},
        {"sample_id": "HG00096", "family_id": "YRI001", "sex": "female",
         "n_hom_ref": 8480, "n_het": 6250, "n_hom_alt": 2070},  # Different person
        {"sample_id": "NA19239", "family_id": "YRI001", "sex": "male",
         "n_hom_ref": 8550, "n_het": 6150, "n_hom_alt": 2080},
    ])

    write_pairs(out / "pairs.tsv", [
        # Child-"Mother": UNRELATED (low relatedness, high IBS0)
        {"sample_a": "NA19240", "sample_b": "HG00096", "relatedness": 0.012,
         "ibs0": 1920, "ibs2": 8100, "n": 16700, "expected_relatedness": 0.0},
        # Child-Father: normal parent-child
        {"sample_a": "NA19240", "sample_b": "NA19239", "relatedness": 0.502,
         "ibs0": 0, "ibs2": 12480, "n": 16780, "expected_relatedness": 0.5},
        # "Mother"-Father: unrelated
        {"sample_a": "HG00096", "sample_b": "NA19239", "relatedness": 0.008,
         "ibs0": 1880, "ibs2": 8050, "n": 16750, "expected_relatedness": 0.0},
    ])
    print(f"Created: {out}")


def scenario_fail_sex_mismatch():
    """Create a scenario where PED sex doesn't match inferred sex."""
    out = SCENARIOS_DIR / "fail_sex_mismatch"
    out.mkdir(parents=True, exist_ok=True)

    # PED says father is female (sex=2), but somalier infers male
    write_ped(out / "trio.ped", [
        ("YRI001", "NA19240", "NA19239", "NA19238", 2, 2),
        ("YRI001", "NA19238", "0", "0", 2, 1),
        ("YRI001", "NA19239", "0", "0", 2, 1),  # WRONG: says female, should be male
    ])

    write_samples(out / "samples.tsv", [
        {"sample_id": "NA19240", "family_id": "YRI001", "sex": "female",
         "n_hom_ref": 8520, "n_het": 6180, "n_hom_alt": 2100},
        {"sample_id": "NA19238", "family_id": "YRI001", "sex": "female",
         "n_hom_ref": 8600, "n_het": 6100, "n_hom_alt": 2050},
        {"sample_id": "NA19239", "family_id": "YRI001", "sex": "male",  # Correctly inferred as male
         "n_hom_ref": 8550, "n_het": 6150, "n_hom_alt": 2080},
    ])

    write_pairs(out / "pairs.tsv", [
        {"sample_a": "NA19240", "sample_b": "NA19238", "relatedness": 0.498,
         "ibs0": 0, "ibs2": 12500, "n": 16800, "expected_relatedness": 0.5},
        {"sample_a": "NA19240", "sample_b": "NA19239", "relatedness": 0.502,
         "ibs0": 0, "ibs2": 12480, "n": 16780, "expected_relatedness": 0.5},
        {"sample_a": "NA19238", "sample_b": "NA19239", "relatedness": 0.001,
         "ibs0": 1850, "ibs2": 8200, "n": 16750, "expected_relatedness": 0.0},
    ])
    print(f"Created: {out}")


def scenario_fail_low_quality():
    """Create a scenario where a sample has low genotype calls (contamination indicator)."""
    out = SCENARIOS_DIR / "fail_low_quality"
    out.mkdir(parents=True, exist_ok=True)

    # Proband has very low call count (<5000)
    write_ped(out / "trio.ped", [
        ("YRI001", "NA19240", "NA19239", "NA19238", 2, 2),
        ("YRI001", "NA19238", "0", "0", 2, 1),
        ("YRI001", "NA19239", "0", "0", 1, 1),
    ])

    write_samples(out / "samples.tsv", [
        # Proband has LOW quality - only 2000 genotype calls
        {"sample_id": "NA19240", "family_id": "YRI001", "sex": "female",
         "n_hom_ref": 1000, "n_het": 700, "n_hom_alt": 300, "n_unknown": 15000,
         "gt_depth_mean": 5.2},  # Low depth
        {"sample_id": "NA19238", "family_id": "YRI001", "sex": "female",
         "n_hom_ref": 8600, "n_het": 6100, "n_hom_alt": 2050},
        {"sample_id": "NA19239", "family_id": "YRI001", "sex": "male",
         "n_hom_ref": 8550, "n_het": 6150, "n_hom_alt": 2080},
    ])

    # Pairs will have lower n values due to low-quality proband
    write_pairs(out / "pairs.tsv", [
        {"sample_a": "NA19240", "sample_b": "NA19238", "relatedness": 0.485,
         "ibs0": 0, "ibs2": 1800, "n": 2000, "expected_relatedness": 0.5},
        {"sample_a": "NA19240", "sample_b": "NA19239", "relatedness": 0.510,
         "ibs0": 0, "ibs2": 1780, "n": 1980, "expected_relatedness": 0.5},
        {"sample_a": "NA19238", "sample_b": "NA19239", "relatedness": 0.001,
         "ibs0": 1850, "ibs2": 8200, "n": 16750, "expected_relatedness": 0.0},
    ])
    print(f"Created: {out}")


def scenario_warn_consanguinity():
    """Create a scenario where parents are related (consanguineous)."""
    out = SCENARIOS_DIR / "warn_consanguinity"
    out.mkdir(parents=True, exist_ok=True)

    # Parents are first cousins (relatedness ~0.125)
    write_ped(out / "trio.ped", [
        ("FAM001", "CHILD_01", "FATHER_01", "MOTHER_01", 2, 2),
        ("FAM001", "MOTHER_01", "0", "0", 2, 1),
        ("FAM001", "FATHER_01", "0", "0", 1, 1),
    ])

    write_samples(out / "samples.tsv", [
        {"sample_id": "CHILD_01", "family_id": "FAM001", "sex": "female",
         "n_hom_ref": 8700, "n_het": 5900, "n_hom_alt": 2200},  # Slightly higher homozygosity
        {"sample_id": "MOTHER_01", "family_id": "FAM001", "sex": "female",
         "n_hom_ref": 8600, "n_het": 6100, "n_hom_alt": 2050},
        {"sample_id": "FATHER_01", "family_id": "FAM001", "sex": "male",
         "n_hom_ref": 8550, "n_het": 6150, "n_hom_alt": 2080},
    ])

    write_pairs(out / "pairs.tsv", [
        {"sample_a": "CHILD_01", "sample_b": "MOTHER_01", "relatedness": 0.498,
         "ibs0": 0, "ibs2": 12500, "n": 16800, "expected_relatedness": 0.5},
        {"sample_a": "CHILD_01", "sample_b": "FATHER_01", "relatedness": 0.502,
         "ibs0": 0, "ibs2": 12480, "n": 16780, "expected_relatedness": 0.5},
        # Parents are RELATED (first cousins, relatedness ~0.125)
        {"sample_a": "MOTHER_01", "sample_b": "FATHER_01", "relatedness": 0.128,
         "ibs0": 1200, "ibs2": 9500, "n": 16750, "expected_relatedness": 0.125},
    ])
    print(f"Created: {out}")


if __name__ == "__main__":
    print("Generating test scenarios...\n")
    scenario_pass_valid_trio()
    scenario_fail_sample_swap()
    scenario_fail_wrong_parent()
    scenario_fail_sex_mismatch()
    scenario_fail_low_quality()
    scenario_warn_consanguinity()
    print("\nDone!")
