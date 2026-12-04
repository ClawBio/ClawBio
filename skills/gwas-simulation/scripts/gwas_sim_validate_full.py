#!/usr/bin/env python3
"""Independently audit full cohort summaries and score causal recovery."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, t

from gwas_sim_association import basis
from gwas_sim_genotypes import Bed, impute
from gwas_sim_models import design
from gwas_sim_refine import ALPHA, align
from gwas_sim_simulate import hashes


def audit(simulation, results):
    report = json.loads((results / "summary.json").read_text())
    source = json.loads((simulation / "simulation_manifest.json").read_text())["source"]
    if hashes(source["prefix"]) != source["sha256"]:
        raise ValueError("Original files disagree with the simulation source hashes")
    truth = pd.read_csv(simulation / "truth" / "causal_variants.tsv", sep="\t")
    rows = []
    members = []
    for group in ("A", "B"):
        name = f"cohort_{group}"
        folder = simulation / name
        bed = Bed(folder / "genotypes")
        metadata = pd.read_csv(results / name / "variants.tsv.gz", sep="\t", dtype={"chrom": str})
        if not metadata.equals(bed.bim[metadata.columns]):
            raise ValueError(f"{name} summary marker keys or allele coding disagree with BIM")
        members.append(set(map(tuple, bed.fam[["FID", "IID"]].to_numpy())))
        cov = align(folder, "covariates.tsv", bed.fam)
        q = align(folder, "phenotype_quantitative.tsv", bed.fam)
        x = design(cov).to_numpy()
        for trait, metrics in report[name]["association"].items():
            with np.load(results / name / f"{trait}.npz") as values:
                p, passed = values["p"], values["qc_pass"]
                if len(p) != len(metadata) or int(passed.sum()) != metrics["qc_pass"]:
                    raise ValueError(f"{name} {trait} row/count mismatch")
                if np.any(passed & (~np.isfinite(p) | (p < 0) | (p > 1))):
                    raise ValueError(f"{name} {trait} invalid p values passed QC")
                binary = "z" in values
                if binary:
                    check = 2 * norm.sf(np.abs(values["z"][passed]))
                else:
                    valid = q[trait].notna().to_numpy()
                    nuisance = basis(x[valid])
                    df = valid.sum() - nuisance.shape[1] - 1
                    check = 2 * t.sf(np.abs(values["beta"][passed] / values["se"][passed]), df)
                if not np.allclose(check, p[passed], rtol=1e-10, atol=0):
                    raise ValueError(f"{name} {trait} p values disagree with test statistics")
                scenario = "binary" if binary else trait
                causal = truth[truth.scenario == scenario]
                cidx = pd.Series(np.arange(len(metadata)), index=metadata.id).loc[causal.variant_id].to_numpy()
                if list(metadata.a1.iloc[cidx]) != list(causal.effect_allele):
                    raise ValueError("Causal effect alleles disagree with GWAS A1")
                keep = passed[cidx]
                idx = cidx[keep]
                beta = causal[f"beta_{group}"].to_numpy()[keep]
                hits = np.flatnonzero(passed & (p <= ALPHA))
                direct = np.isin(idx, hits)
                proxy = np.zeros(len(idx), dtype=bool)
                proxy_signals = np.setdiff1d(hits, cidx)
                if len(proxy_signals) and len(idx):
                    calls = impute(bed.read(np.r_[idx, proxy_signals]))
                    calls -= calls.mean(axis=1, keepdims=True)
                    calls /= np.linalg.norm(calls, axis=1, keepdims=True).clip(1e-12)
                    proxy = ((calls[:len(idx)] @ calls[len(idx):].T)**2 >= .6).any(axis=1)
                row = {"cohort": name, "trait": trait, "tested": int(passed.sum()),
                       "causal_total": len(cidx), "causal_passing_qc": len(idx),
                       "causal_hits": int(direct.sum()), "causal_hits_including_ld_proxies": int((direct | proxy).sum())}
                if trait == "null":
                    row["null_p_le_0.05"] = float(np.mean(p[passed] <= .05))
                if len(idx):
                    effect = values["z" if binary else "beta"][idx]
                    row["causal_direction_concordance"] = float(np.mean(np.sign(effect) == np.sign(beta)))
                    if not binary:
                        se = values["se"][idx]
                        row["structural_beta_rmse"] = float(np.sqrt(np.mean((effect - beta)**2)))
                        row["structural_ci_coverage"] = float(np.mean(abs(effect - beta) <= t.ppf(.975, df) * se))
                rows.append(row)
    if members[0] & members[1]:
        raise ValueError("Full GWAS cohorts share participants")
    pd.DataFrame(rows).to_csv(results / "truth_audit.tsv", sep="\t", index=False, na_rep="NA")
    print(f"Validated {len(rows)} cohort/trait summaries, allele keys, p values and original source hashes.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--simulation", type=Path, required=True)
    parser.add_argument("--full-gwas", type=Path, required=True)
    args = parser.parse_args()
    audit(args.simulation, args.full_gwas)


if __name__ == "__main__":
    main()
