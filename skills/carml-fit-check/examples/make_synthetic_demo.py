#!/usr/bin/env python3
"""Regenerate the SYNTHETIC demo data for carml-fit-check (deterministic, seed 2026).

Nothing here is real: variant IDs (rsSYN...), scores, populations and frequencies are simulated.
Population frequencies follow a Balding-Nichols model with population-specific drift (F).
SYNTH_LDL_EURO mimics a European-ascertained score (variants chosen for being common in EUR_REF,
with a bias towards variants that are rarer in African-like populations). SYNTH_LDL_MULTI mimics a
multi-ancestry score (variants common in all populations). SYNTH_LDL_SMALL is a 40-variant score.

Usage: python make_synthetic_demo.py   (writes into this folder)
"""
import random
from pathlib import Path

HERE = Path(__file__).resolve().parent
rng = random.Random(2026)
POPS = {"EUR_REF": (0.02, 500), "MIDDLE_EAST": (0.03, 45), "SOUTH_ASIA": (0.05, 96),
        "WEST_AFRICA": (0.12, 108), "EAST_AFRICA": (0.11, 99)}
N = 1500
BASES = [("A", "G"), ("G", "A"), ("C", "T"), ("T", "C"), ("A", "C"), ("G", "T"), ("A", "T"), ("C", "G")]
PROBS = [.2, .2, .2, .2, .04, .04, .06, .06]


def bn(p, F):
    a, b = p * (1 - F) / F, (1 - p) * (1 - F) / F
    return min(max(rng.betavariate(a, b), 0.0), 1.0)


variants = []
for i in range(N):
    ea, oa = rng.choices(BASES, PROBS)[0]
    p0 = rng.uniform(0.01, 0.6)
    afs = {pop: bn(p0, F) for pop, (F, _) in POPS.items()}
    # African-like populations: some variants common elsewhere are nearly absent
    if rng.random() < 0.18:
        for pop in ("WEST_AFRICA", "EAST_AFRICA"):
            afs[pop] = rng.uniform(0.0, 0.008)
    variants.append({"rsid": f"rsSYN{100000 + i}", "chr": str(rng.randint(1, 22)), "pos": rng.randint(1_000_000, 200_000_000),
                     "ea": ea, "oa": oa, "af": afs})


def maf(p):
    return min(p, 1 - p)


euro_pool = [v for v in variants if maf(v["af"]["EUR_REF"]) > 0.05]
euro_pool.sort(key=lambda v: (v["af"]["EUR_REF"] - (v["af"]["EAST_AFRICA"] + v["af"]["WEST_AFRICA"]) / 2) + rng.gauss(0, 0.15), reverse=True)
euro = euro_pool[:300]
multi = [v for v in variants if all(maf(v["af"][p]) > 0.05 for p in POPS)]
rng.shuffle(multi)
multi = multi[:260]
small = rng.sample(euro_pool, 40)


def write_score(name, vs, trait="LDL cholesterol (synthetic)"):
    path = HERE / "scores" / f"{name}.txt"
    path.parent.mkdir(exist_ok=True)
    lines = ["###PGS CATALOG SCORING FILE - SYNTHETIC DEMO, NOT A REAL SCORE",
             f"#pgs_id={name}", f"#pgs_name={name}", f"#trait_reported={trait}", "#genome_build=GRCh38",
             "#weight_type=beta", "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight"]
    for v in vs:
        w = round(rng.gauss(0, 0.05), 5) or 0.001
        lines.append(f"{v['rsid']}\t{v['chr']}\t{v['pos']}\t{v['ea']}\t{v['oa']}\t{w}")
    path.write_text("\n".join(lines) + "\n")


write_score("SYNTH_LDL_EURO", euro)
write_score("SYNTH_LDL_MULTI", multi)
write_score("SYNTH_LDL_SMALL", small)

used = {v["rsid"]: v for v in euro + multi + small}
rows = ["# SYNTHETIC allele frequencies for the carml-fit-check demo. NOT gnomAD, NOT 1000 Genomes, NOT HGDP.",
        "# Population names are illustrative labels for simulated groups, not real cohorts.",
        "rsid\tpopulation\tfrequency\tallele\tn"]
for v in used.values():
    for pop, (_, n) in POPS.items():
        if rng.random() < 0.03:
            continue  # some frequencies missing, as in real tables
        # half the rows report the other allele's frequency, to exercise orientation
        if rng.random() < 0.5:
            rows.append(f"{v['rsid']}\t{pop}\t{v['af'][pop]:.4f}\t{v['ea']}\t{n}")
        else:
            rows.append(f"{v['rsid']}\t{pop}\t{1 - v['af'][pop]:.4f}\t{v['oa']}\t{n}")
(HERE / "synthetic_population_af.tsv").write_text("\n".join(rows) + "\n")

# synthetic target cohort .bim: ~92% of variants present, some on the opposite strand
comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
bim = []
for v in used.values():
    if rng.random() < 0.08:
        continue
    a1, a2 = (v["oa"], v["ea"]) if rng.random() < 0.5 else (v["ea"], v["oa"])
    if (v["ea"], v["oa"]) not in {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")} and rng.random() < 0.05:
        a1, a2 = comp[a1], comp[a2]
    bim.append(f"{v['chr']}\t{v['rsid']}\t0\t{v['pos']}\t{a1}\t{a2}")
(HERE / "synthetic_target_cohort.bim").write_text("\n".join(bim) + "\n")
print(f"wrote {len(used)} variants, {len(rows) - 3} frequency rows, {len(bim)} bim rows")
