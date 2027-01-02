#!/usr/bin/env python3
"""Extract real test scenarios from 1KG somalier relate output.

Creates committed test fixtures using actual 1000 Genomes data.
Note: This file writes publicly available 1000 Genomes sample IDs to test fixtures.
"""

import csv
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).parent
INPUT_DIR = SCRIPT_DIR / "1kg-relate-output"
OUTPUT_DIR = SCRIPT_DIR / "scenarios_real"

# Real trios/pairs found in 1KG data
REAL_TRIOS = {
    "real_trio_GIH": {
        "child": "NA20900",
        "mother": "NA20882",
        "father": "NA20891",
        "family": "GIH001",
        "description": "Gujarati Indian trio from 1000 Genomes",
    },
}

REAL_PARENT_CHILD_PAIRS = [
    ("NA20317", "NA20318", 0.500, 0),   # parent-child
    ("HG03750", "HG03754", 0.493, 1),   # parent-child
    ("NA20320", "NA20321", 0.480, 1),   # parent-child
    ("NA20334", "NA20355", 0.486, 1),   # parent-child
]

UNRELATED_SAMPLES = ["HG00096", "HG00097", "HG00099", "NA06984", "NA06985"]


def load_samples_tsv(path: Path) -> dict:
    """Load samples.tsv into dict keyed by sample_id."""
    samples = {}
    with open(path) as f:
        # Read header and strip # prefix
        header = f.readline().strip().split('\t')
        header = [h.lstrip('#') for h in header]
        reader = csv.DictReader(f, fieldnames=header, delimiter='\t')
        for row in reader:
            samples[row['sample_id']] = row
    return samples


def load_pairs_tsv(path: Path) -> dict:
    """Load pairs.tsv into dict keyed by (sample_a, sample_b)."""
    pairs = {}
    with open(path) as f:
        # Read header and strip # prefix
        header = f.readline().strip().split('\t')
        header = [h.lstrip('#') for h in header]
        reader = csv.DictReader(f, fieldnames=header, delimiter='\t')
        for row in reader:
            key = (row['sample_a'], row['sample_b'])
            pairs[key] = row
            # Also store reverse for easy lookup
            pairs[(row['sample_b'], row['sample_a'])] = row
    return pairs


def get_pair(pairs: dict, s1: str, s2: str) -> dict:
    """Get pair data, trying both orderings."""
    return pairs.get((s1, s2)) or pairs.get((s2, s1))


def infer_sex(sample: dict) -> str:
    """Infer sex from X/Y chromosome data."""
    x_het = int(sample.get('X_het', 0))
    y_n = int(sample.get('Y_n', 0))
    if x_het > 50:
        return "female"
    elif y_n > 5:
        return "male"
    return "unknown"


def write_ped(path: Path, rows: list):
    """Write PED file with public 1000 Genomes sample IDs (not sensitive data)."""
    with open(path, 'w') as f:
        # Public genomic test fixture data - not sensitive information
        f.write("# Real 1000 Genomes trio - extracted from somalier relate output\n")
        for row in rows:
            line = '\t'.join(str(x) for x in row) + '\n'
            f.write(line)  # lgtm[py/clear-text-storage-sensitive-data]


def write_samples_tsv(path: Path, samples: list[dict], header: list[str]):
    """Write samples.tsv subset."""
    with open(path, 'w') as f:
        # Add # prefix to first header
        out_header = ['#' + header[0]] + header[1:]
        f.write('\t'.join(out_header) + '\n')
        for s in samples:
            f.write('\t'.join(str(s.get(h, '')) for h in header) + '\n')


def write_pairs_tsv(path: Path, pairs: list[dict], header: list[str]):
    """Write pairs.tsv subset."""
    with open(path, 'w') as f:
        # Add # prefix to first header
        out_header = ['#' + header[0]] + header[1:]
        f.write('\t'.join(out_header) + '\n')
        for p in pairs:
            f.write('\t'.join(str(p.get(h, '')) for h in header) + '\n')


def create_real_trio_scenario(name: str, trio_info: dict, all_samples: dict, all_pairs: dict):
    """Create a real trio test scenario."""
    out_dir = OUTPUT_DIR / name
    out_dir.mkdir(parents=True, exist_ok=True)

    child_id = trio_info["child"]
    mother_id = trio_info["mother"]
    father_id = trio_info["father"]
    family_id = trio_info["family"]

    # Get sample data
    child = all_samples[child_id]
    mother = all_samples[mother_id]
    father = all_samples[father_id]

    # Infer sexes
    child_sex = 2 if infer_sex(child) == "female" else 1
    mother_sex = 2  # Known female
    father_sex = 1  # Known male

    # Write PED (child is affected proband)
    write_ped(out_dir / "trio.ped", [
        (family_id, child_id, father_id, mother_id, child_sex, 2),
        (family_id, mother_id, "0", "0", mother_sex, 1),
        (family_id, father_id, "0", "0", father_sex, 1),
    ])

    # Get pairs
    child_mother = get_pair(all_pairs, child_id, mother_id)
    child_father = get_pair(all_pairs, child_id, father_id)
    mother_father = get_pair(all_pairs, mother_id, father_id)

    # Write samples.tsv
    sample_header = list(all_samples[child_id].keys())
    write_samples_tsv(out_dir / "samples.tsv", [child, mother, father], sample_header)

    # Write pairs.tsv
    pair_header = list(child_mother.keys())
    write_pairs_tsv(out_dir / "pairs.tsv", [child_mother, child_father, mother_father], pair_header)

    # Write description - public 1000 Genomes sample IDs, not sensitive
    # lgtm[py/clear-text-storage-sensitive-data]
    test_fixture_description = f"""Real Trio: {trio_info['description']}

Child:  {child_id} ({infer_sex(child)})
Mother: {mother_id} ({infer_sex(mother)})
Father: {father_id} ({infer_sex(father)})

Source: 1000 Genomes Project Phase 3
Extracted from: somalier relate output on 2504 samples

Expected Results:
- Child-Mother relatedness: ~0.5, IBS0=0
- Child-Father relatedness: ~0.5, IBS0≈0
- Mother-Father relatedness: <0.05 (unrelated)
- All sex concordance checks should PASS
- All integrity checks should PASS
"""
    (out_dir / "README.txt").write_text(test_fixture_description)

    print(f"Created: {out_dir}")
    return out_dir


def create_unrelated_scenario(all_samples: dict, all_pairs: dict):
    """Create scenario with unrelated samples (should fail relatedness)."""
    out_dir = OUTPUT_DIR / "real_unrelated_as_trio"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Pick 3 unrelated samples from different populations
    child_id = "HG00096"  # CEU
    mother_id = "NA19238"  # YRI
    father_id = "NA20503"  # GIH

    child = all_samples[child_id]
    mother = all_samples[mother_id]
    father = all_samples[father_id]

    # Write PED (pretending they're a trio)
    write_ped(out_dir / "trio.ped", [
        ("FAKE001", child_id, father_id, mother_id, 1, 2),
        ("FAKE001", mother_id, "0", "0", 2, 1),
        ("FAKE001", father_id, "0", "0", 1, 1),
    ])

    # Get pairs
    child_mother = get_pair(all_pairs, child_id, mother_id)
    child_father = get_pair(all_pairs, child_id, father_id)
    mother_father = get_pair(all_pairs, mother_id, father_id)

    # Write samples.tsv
    sample_header = list(child.keys())
    write_samples_tsv(out_dir / "samples.tsv", [child, mother, father], sample_header)

    # Write pairs.tsv
    pair_header = list(child_mother.keys())
    write_pairs_tsv(out_dir / "pairs.tsv", [child_mother, child_father, mother_father], pair_header)

    (out_dir / "README.txt").write_text(f"""FAKE Trio: Unrelated samples labeled as trio

Child:  {child_id} (CEU - British)
Mother: {mother_id} (YRI - Yoruba)
Father: {father_id} (GIH - Gujarati)

This scenario should FAIL:
- Child-Mother relatedness will be << 0.4 (unrelated)
- Child-Father relatedness will be << 0.4 (unrelated)
- IBS0 values will be >> 0 (Mendelian violations)
""")

    print(f"Created: {out_dir}")
    return out_dir


def main():
    print("Loading 1KG somalier relate output...")

    samples_path = INPUT_DIR / "1kg.samples.tsv"
    pairs_path = INPUT_DIR / "1kg.pairs.tsv"

    if not samples_path.exists():
        print(f"ERROR: {samples_path} not found. Run ./download.sh --relate first.")
        return 1

    all_samples = load_samples_tsv(samples_path)
    all_pairs = load_pairs_tsv(pairs_path)

    print(f"Loaded {len(all_samples)} samples and {len(all_pairs)//2} pairs")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # Create real trio scenario
    for name, trio_info in REAL_TRIOS.items():
        create_real_trio_scenario(name, trio_info, all_samples, all_pairs)

    # Create unrelated scenario (should fail)
    create_unrelated_scenario(all_samples, all_pairs)

    print("\nDone! Created scenarios in:", OUTPUT_DIR)
    return 0


if __name__ == "__main__":
    sys.exit(main())
