#!/usr/bin/env python3
"""Seeded generator for the SYNTHETIC microbiome-cohort-stats demo, example and fixtures.

Writes, for each cohort, per-sample Bracken species files (exact Bracken columns),
a sample sheet CSV and a README. Read counts are Dirichlet-multinomial around a
per-group community; numpy only. All seeds are fixed constants below and were
fixed BEFORE any analysis result was looked at; never tune a seed to get a wanted
p-value (if a planted answer is not recovered, change the design and record why).

Usage:  uv run python skills/microbiome-cohort-stats/microbiome_cohort_stats_make_demo.py --write
        (with no flag it prints this help and writes nothing)

Label rules: `# SYNTHETIC test data, not from any person` is the first line of every
sample sheet (the sheet reader skips `#` lines) and is in every README. It is never a
line inside a Bracken file (`parse_bracken_output` does not skip comments).
MetaPhlAn fixture: its first line is `#mpa_v...` (the database version).

Taxonomy IDs are PLACEHOLDERS (900001...), not NCBI taxonomy IDs. Species names are
real taxon names used only as labels; the starting communities are illustrative and
make no claim about real communities.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

SKILL_DIR = Path(__file__).resolve().parent
LABEL = "# SYNTHETIC test data, not from any person"

# Real taxon names used only as labels. Taxonomy IDs are placeholders.
SPECIES = [
    "Bifidobacterium longum", "Bifidobacterium breve", "Bifidobacterium bifidum",
    "Escherichia coli", "Klebsiella pneumoniae", "Enterococcus faecalis",
    "Bacteroides fragilis", "Bacteroides thetaiotaomicron", "Phocaeicola vulgatus",
    "Clostridium perfringens", "Veillonella parvula", "Streptococcus salivarius",
    "Staphylococcus epidermidis", "Akkermansia muciniphila", "Faecalibacterium prausnitzii",
    "Blautia obeum", "Mediterraneibacter gnavus", "Parabacteroides distasonis",
    "Eggerthella lenta", "Collinsella aerofaciens", "Citrobacter freundii",
    "Enterobacter cloacae", "Lacticaseibacillus rhamnosus", "Cutibacterium acnes",
]
TAXID = {s: 900001 + i for i, s in enumerate(SPECIES)}  # placeholders

# Planted truth in the demo: these 3 species truly differ between groups A and B.
PLANTED_UP_IN_B = ["Bifidobacterium breve", "Veillonella parvula"]
PLANTED_DOWN_IN_B = ["Escherichia coli"]
PLANTED = PLANTED_UP_IN_B + PLANTED_DOWN_IN_B
# Design change, recorded openly: the first design used fold 6 with the same seed; PERMDISP
# (Bray-Curtis, spatial median, scikit-bio check) then fired (p = 0.001) because under a
# Dirichlet model a large centre shift also changes the spread of the shifted species. Per the
# science review (r2), the design was changed (fold 6 -> 4), not the seed. Folds 3 and 2 and
# precision 200 were also looked at in that one check; fold 4 / precision 60 was chosen.
PLANTED_FOLD = 4.0
CONTAMINANT = "Cutibacterium acnes"  # dominates the dirty negative control (illustrative)

# Seeds (fixed before looking at any result).
SEED_COMMUNITY = 1
SEED_DEMO = 20261205
SEED_SPREAD = 20261206
SEED_FIXTURES = 20261207
SEED_PAIRED = 20261208


def base_community(species: list[str], seed: int = SEED_COMMUNITY) -> np.ndarray:
    """Illustrative starting community: fixed log-normal weights, normalised."""
    w = np.random.default_rng(seed).lognormal(mean=0.0, sigma=1.2, size=len(species))
    for s in PLANTED:  # planted species start at a clearly detectable weight
        if s in species:
            w[species.index(s)] = 2.0 * np.median(w)
    return w / w.sum()


def shift_planted(p: np.ndarray, species: list[str]) -> np.ndarray:
    """Centre-only change: planted species x/÷ PLANTED_FOLD, then renormalise."""
    q = p.copy()
    for s in PLANTED_UP_IN_B:
        q[species.index(s)] *= PLANTED_FOLD
    for s in PLANTED_DOWN_IN_B:
        q[species.index(s)] /= PLANTED_FOLD
    return q / q.sum()


def dirichlet_multinomial(rng, p: np.ndarray, precision: float, depth: int) -> np.ndarray:
    return rng.multinomial(depth, rng.dirichlet(precision * p))


def bracken_text(species: list[str], counts: np.ndarray) -> str:
    total = int(counts.sum())
    lines = ["name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads"]
    for s, c in sorted(zip(species, counts), key=lambda t: -t[1]):
        if c <= 0:
            continue  # Bracken does not list species with no reads
        kraken = int(round(0.9 * c))
        lines.append(f"{s}\t{TAXID[s]}\tS\t{kraken}\t{int(c) - kraken}\t{int(c)}\t{c / total:.5f}")
    return "\n".join(lines) + "\n"


def write_cohort(out: Path, species: list[str], samples: list[dict], readme: str) -> None:
    """samples: dicts with sample_id, group, sample_type, counts (array) and optional subject_id."""
    (out / "bracken").mkdir(parents=True, exist_ok=True)
    has_pair = any("pair_id" in s for s in samples)  # extra column only when used (older outputs unchanged)
    rows = [LABEL, "sample_id,group,sample_type,read_count,subject_id" + (",pair_id" if has_pair else "")]
    for s in samples:
        if s.get("counts") is not None:
            (out / "bracken" / f"{s['sample_id']}.bracken").write_text(bracken_text(species, s["counts"]))
        rc = int(round(1.25 * s["counts"].sum())) if s.get("counts") is not None else ""
        rows.append(f"{s['sample_id']},{s['group']},{s['sample_type']},{rc},{s.get('subject_id', '')}"
                    + (f",{s.get('pair_id', '')}" if has_pair else ""))
    (out / "sample_sheet.csv").write_text("\n".join(rows) + "\n")
    (out / "README.md").write_text(f"{LABEL}\n\n{readme}\n")


def make_samples(rng, species, centres: dict, n: dict, precision: dict, depth_range=(80_000, 160_000)):
    out = []
    for g, p in centres.items():
        for i in range(1, n[g] + 1):
            depth = int(rng.integers(*depth_range))
            out.append(dict(sample_id=f"{g}{i:02d}", group=g, sample_type="sample",
                            subject_id=f"P_{g}{i:02d}",
                            counts=dirichlet_multinomial(rng, p, precision[g], depth)))
    return out


COMMON_README = f"""Generated by `microbiome_cohort_stats_make_demo.py` (numpy only, fixed seeds).
Read counts are Dirichlet-multinomial around a per-group community.
Species names are real taxon names used only as labels; the starting communities are
ILLUSTRATIVE and make no claim about real communities. Taxonomy IDs are PLACEHOLDERS
(900001...), not NCBI taxonomy IDs. No Bracken file contains a comment line.
Sample sheet: first line is a `#` comment (skipped by the sheet reader)."""


def build_demo() -> None:
    rng = np.random.default_rng(SEED_DEMO)
    p_a = base_community(SPECIES)
    p_b = shift_planted(p_a, SPECIES)
    samples = make_samples(rng, SPECIES, {"A": p_a, "B": p_b, "C": p_a},
                           {"A": 8, "B": 8, "C": 2}, {"A": 60, "B": 60, "C": 60})
    # Planted: one sample under 50,000 summed new_est_reads (A07).
    for s in samples:
        if s["sample_id"] == "A07":
            s["counts"] = dirichlet_multinomial(rng, p_a, 60, 30_000)
    # Planted: one dirty negative control, dominated by one contaminant (illustrative).
    nc = np.full(len(SPECIES), 0.3 / (len(SPECIES) - 1))
    nc[SPECIES.index(CONTAMINANT)] = 0.7
    samples.append(dict(sample_id="NC1", group="control", sample_type="negative_control",
                        subject_id="", counts=rng.multinomial(4_000, nc)))
    readme = f"""# Demo cohort (SYNTHETIC)

{COMMON_README}

Planted answers in THIS cohort (seed {SEED_DEMO}):
- Centre-only difference between groups A and B with EQUAL Dirichlet precision (60) in
  every group, so equal spread is the planted truth. 3 species truly differ:
  {', '.join(PLANTED_UP_IN_B)} (x{PLANTED_FOLD:g} in B) and {', '.join(PLANTED_DOWN_IN_B)} (/{PLANTED_FOLD:g} in B).
- Sample A07 has 30,000 summed new_est_reads (under the 50,000 gate).
- NC1 is a dirty negative control (70% {CONTAMINANT}).
- Group C has 2 samples (below the group minimum of 5).
- Every sample has its own subject_id (no repeated design) and there is no pair_id column.
- Design note: the planted fold change (4) and Dirichlet precision (60) were chosen after
  comparing several designs (folds 6, 4, 3, 2; precision 60 and 200) so that this demo shows a
  centre-only difference with PERMDISP not firing. The seeds were never changed.
Planted answers in other cohorts: `examples/unequal_spread/` (same expected species
proportions, different spread: PERMDISP must fire) and `tests/fixtures/` (repeated subject_id, MetaPhlAn without read counts,
sample in only one input).
"""
    write_cohort(SKILL_DIR / "demo", SPECIES, samples, readme)


def build_unequal_spread() -> None:
    rng = np.random.default_rng(SEED_SPREAD)
    p = base_community(SPECIES)
    samples = make_samples(rng, SPECIES, {"A": p, "B": p}, {"A": 8, "B": 8}, {"A": 400, "B": 6})
    readme = f"""# unequal_spread example (SYNTHETIC)

{COMMON_README}

Planted answers (seed {SEED_SPREAD}): groups A and B have the same expected species proportions
(equal Dirichlet mean) but different Dirichlet precision (400 in A vs 6 in B). By design the
low-precision group B is more uneven per sample, so lower alpha diversity in B and shifted CLR
distributions are expected consequences of the spread difference and are planted, not a separate
effect. Expected outcomes:
- PERMDISP fires (p < 0.05) and the PERMANOVA verdict abstains ("insufficient evidence").
- Alpha diversity (Shannon, Gini-Simpson) is lower in B; the report carries a spread caveat.
- Some species have higher CLR in B, all in the same direction (geometric-mean reference
  shift from zeros + pseudocount); the report carries the spread and same-direction notes.
- No negative controls (the report must say contamination not assessed).
Run from the ClawBio folder:
`uv run python skills/microbiome-cohort-stats/microbiome_cohort_stats.py --input
skills/microbiome-cohort-stats/examples/unequal_spread/bracken/ --metadata
skills/microbiome-cohort-stats/examples/unequal_spread/sample_sheet.csv --output
out/microbiome-cohort-stats-unequal-spread`
"""
    write_cohort(SKILL_DIR / "examples" / "unequal_spread", SPECIES, samples, readme)


def _small(rng, species, p_a, p_b, n=6):
    return make_samples(rng, species, {"A": p_a, "B": p_b}, {"A": n, "B": n}, {"A": 60, "B": 60},
                        depth_range=(60_000, 90_000))


def build_fixtures() -> None:
    fx = SKILL_DIR / "tests" / "fixtures"
    sp = SPECIES[:11]
    p_a = base_community(sp)
    p_b = shift_planted(p_a, sp)
    rng = np.random.default_rng(SEED_FIXTURES)

    # Repeated subject_id within one group: A01 and A02 are the same person.
    s = _small(rng, sp, p_a, p_b)
    s[1]["subject_id"] = s[0]["subject_id"]
    write_cohort(fx / "repeated_within_group", sp, s,
                 f"# Fixture: subject_id repeated WITHIN group A (A01, A02)\n\n{COMMON_README}")

    # Repeated subject_id across groups: A01 and B01 are the same person.
    s = _small(rng, sp, p_a, p_b)
    s[6]["subject_id"] = s[0]["subject_id"]
    write_cohort(fx / "repeated_across_groups", sp, s,
                 f"# Fixture: subject_id repeated ACROSS groups (A01, B01)\n\n{COMMON_README}")

    # Sample in only one input: X99 has a file but no sheet row; B06 has a sheet row but no file.
    s = _small(rng, sp, p_a, p_b)
    extra = dict(sample_id="X99", group="A", sample_type="sample", subject_id="P_X99",
                 counts=dirichlet_multinomial(rng, p_a, 60, 70_000))
    write_cohort(fx / "one_input_only", sp, s,
                 f"# Fixture: X99 has a Bracken file but no sheet row; B06 has a sheet row but no file\n\n{COMMON_README}")
    (fx / "one_input_only" / "bracken" / "X99.bracken").write_text(bracken_text(sp, extra["counts"]))
    (fx / "one_input_only" / "bracken" / "B06.bracken").unlink()

    # Merged MetaPhlAn table, species + strain rows, % values, no read counts.
    s = _small(rng, sp, p_a, p_b)
    ids = [x["sample_id"] for x in s]
    pct = np.array([100.0 * x["counts"] / x["counts"].sum() for x in s]).round(5)
    lines = ["#mpa_v30_CHOCOPhlAn_201901",
             "clade_name\t" + "\t".join(ids), "k__Bacteria\t" + "\t".join("100.0" for _ in ids)]
    for j, name in enumerate(sp):
        lin = "k__Bacteria|p__Synthetic|c__Synthetic|o__Synthetic|f__Synthetic|g__{}|s__{}".format(
            name.split()[0], name.replace(" ", "_"))
        lines.append(lin + "\t" + "\t".join(f"{v:.5f}" for v in pct[:, j]))
        lines.append(lin + f"|t__SGB{j:04d}\t" + "\t".join(f"{v:.5f}" for v in pct[:, j]))
    out = fx / "metaphlan_no_read_counts"
    out.mkdir(parents=True, exist_ok=True)
    (out / "merged_metaphlan.tsv").write_text("\n".join(lines) + "\n")
    rows = [LABEL, "sample_id,group,sample_type,subject_id"] + [
        f"{x['sample_id']},{x['group']},sample,{x['subject_id']}" for x in s]
    (out / "sample_sheet.csv").write_text("\n".join(rows) + "\n")
    (out / "README.md").write_text(
        f"{LABEL}\n\n# Fixture: merged MetaPhlAn table (strain rows included, % values, no read_count column)\n\n"
        f"{COMMON_README}\nFirst line of the table is `#mpa_v...` (database version); its label is here.\n")


def build_paired_fixture() -> None:
    """Related but distinct people: each group-A sample shares a pair_id with one group-B sample
    (e.g. mother and infant); subject_ids are all distinct. Own seed: older files are unchanged."""
    sp = SPECIES[:11]
    p_a = base_community(sp)
    rng = np.random.default_rng(SEED_PAIRED)
    s = _small(rng, sp, p_a, shift_planted(p_a, sp))
    for i in range(6):
        s[i]["pair_id"] = s[6 + i]["pair_id"] = f"PAIR{i + 1:02d}"
    write_cohort(SKILL_DIR / "tests" / "fixtures" / "paired_groups", sp, s,
                 f"# Fixture: pair_id links each A sample to one B sample (related, distinct people; "
                 f"subject_ids all distinct). Unpaired tests run with a pairing-ignored warning.\n\n{COMMON_README}")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Regenerate the SYNTHETIC demo cohort, examples/unequal_spread/ and tests/fixtures/ "
                    "(fixed seeds; overwrites those files in the skill folder).")
    parser.add_argument("--write", action="store_true", help="Write the files (without it nothing is written)")
    args = parser.parse_args(argv)
    if not args.write:
        parser.print_help()
        return
    build_demo()
    build_unequal_spread()
    build_fixtures()
    build_paired_fixture()


if __name__ == "__main__":
    main()
