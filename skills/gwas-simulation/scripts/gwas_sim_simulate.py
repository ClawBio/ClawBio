#!/usr/bin/env python3
"""Build and validate a complete simulation in a fresh output directory."""
import argparse
import hashlib
import html
import json
from pathlib import Path
import platform
import tempfile

import numpy as np
import pandas as pd
import scipy
from scipy.cluster.vq import kmeans2
from scipy.stats import ks_2samp
import yaml

from gwas_sim_benchmark import run
from gwas_sim_errors import inject, write_table
from gwas_sim_genotypes import Bed, chunks, eligible, frequency, impute, king, pca, prune, unrelated
from gwas_sim_models import PCS, covariates, simulate

CONFIG = Path(__file__).resolve().parents[1] / "simulation_config.yaml"


def hashes(prefix):
    result = {}
    for extension in ("bed", "bim", "fam"):
        with open(f"{prefix}.{extension}", "rb") as source:
            result[extension] = hashlib.file_digest(source, "sha256").hexdigest()
    return result


def split(pcs, rng):
    _, clusters = kmeans2(pcs[:, :4], min(4, len(pcs) // 8), minit="++", seed=rng)
    groups = np.full(len(pcs), "A")
    offset = 0
    for cluster in np.unique(clusters):
        block = rng.permutation(np.flatnonzero(clusters == cluster))
        groups[block[(1 - offset) % 2::2]] = "B"
        offset = (offset + len(block)) % 2
    return groups, clusters


def causal_table(bed, causal_pool, dosages, raw, truth):
    frames = []
    for scenario, (selected, beta, cohort_beta, _) in truth.items():
        variants = causal_pool[selected]
        table = bed.bim.iloc[variants].rename(columns={
            "chrom": "chromosome", "pos": "position", "id": "variant_id",
            "a1": "effect_allele", "a2": "non_effect_allele"}).drop(columns="cm")
        table["scenario"] = scenario
        table["allele_frequency"] = frequency(raw[selected])
        table["beta"] = beta
        table["beta_A"], table["beta_B"] = cohort_beta
        table["genetic_variance_contribution"] = beta**2 * dosages[selected].var(axis=1)
        frames.append(table)
    return pd.concat(frames, ignore_index=True)


def report(path, manifest, benchmark, summary, cov):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import io
    import base64

    p = summary.loc[summary.qc_pass, "p"].to_numpy()
    y = -np.log10(np.clip(p, np.finfo(float).tiny, 1))
    fig, (qq, manhattan) = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    expected = -np.log10((np.arange(1, len(y) + 1) - .5) / len(y))
    qq.scatter(expected, np.sort(y)[::-1], s=5)
    qq.plot([0, expected[0]], [0, expected[0]], color="gray")
    qq.set(xlabel="Expected −log10(p)", ylabel="Observed −log10(p)", title="Null phenotype QQ")
    good = summary[summary.qc_pass].copy()
    offset = 0
    ticks = []
    for chrom, part in good.groupby("chrom", sort=True):
        positions = part.pos.to_numpy()
        manhattan.scatter(positions + offset, -np.log10(part.p.clip(lower=1e-300)), s=4,
                          color=["#326d8d", "#5b9e91"][int(chrom) % 2])
        ticks.append((offset + positions.max() / 2, chrom))
        offset += positions.max()
    manhattan.set_xticks([t[0] for t in ticks], [t[1] for t in ticks], fontsize=7)
    manhattan.set(xlabel="Chromosome", ylabel="−log10(p)", title="Null phenotype Manhattan")
    plot = io.BytesIO()
    fig.savefig(plot, format="png", dpi=140)
    plt.close(fig)
    encoded = base64.b64encode(plot.getvalue()).decode()
    ancestry = pd.DataFrame({"PC": PCS, "A–B mean difference": [
        cov.loc[cov.cohort == "A", pc].mean() - cov.loc[cov.cohort == "B", pc].mean()
        for pc in PCS], "KS statistic": [
        ks_2samp(cov.loc[cov.cohort == "A", pc], cov.loc[cov.cohort == "B", pc]).statistic
        for pc in PCS]})
    entries = {"Source and QC": manifest["source"], "Cohorts": manifest["cohorts"],
               "Phenotype model": manifest["models"], "Error diagnostics": manifest["error_diagnostics"]}
    blocks = "".join(f"<h2>{name}</h2><pre>{html.escape(json.dumps(values, indent=2))}</pre>"
                     for name, values in entries.items())
    columns = ["tested", "direct_power", "power_with_proxies", "expected_power_approx",
               "type_i_error", "tag_based_false_discovery_proportion", "marginal_ci_coverage", "lambda_gc"]
    path.write_text(f"""<!doctype html><html lang="en"><meta charset="utf-8">
<title>GWAS simulation report</title><style>body{{font:16px system-ui;margin:3rem;max-width:85rem}}
td,th{{padding:.4rem}}pre{{white-space:pre-wrap}}img{{width:min(100%,1000px)}}</style>
<h1>GWAS simulation report</h1>
<p>The two simulated cohorts derive from one source genotype dataset. They do not constitute
independent external biological replication. Phenotypes are synthetic.</p>
{blocks}<h2>Ancestry balance</h2>{ancestry.to_html(index=False, float_format='%.3g')}
<h2>Repeated reference GWAS</h2><p>Results use a genotype-only benchmark panel and a discovery threshold of p ≤ {manifest["benchmark"]["genomewide_alpha"]}.
Model draws vary by seed while participants and covariates stay fixed.
Weak recovery is expected at small sample sizes. The aggregate TSV includes Monte Carlo
standard errors based on replicate-level metrics. Empty cells represent undefined or unestimated metrics.</p>
{benchmark.reindex(columns=columns).to_html(float_format='%.4g', na_rep='—')}
<img alt="QQ and Manhattan plots for the null phenotype" src="data:image/png;base64,{encoded}">
</html>""")


def workflow(prefix, out, config):
    seed = config["seed"]
    prepare_rng, cov_rng = [np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(2)]
    qc = config["qc"]
    source_hashes = hashes(prefix)
    bed = Bed(prefix)
    if bed.fam.duplicated(["FID", "IID"]).any():
        raise ValueError("Duplicate source FID/IID keys")
    candidates, _ = eligible(bed, None, qc)
    missing = sum((bed.read(idx) < 0).sum(axis=0) for idx in chunks(candidates))
    samples = np.flatnonzero(missing / len(candidates) <= qc["max_sample_missing"])
    _, usable = eligible(bed, samples, qc)
    pruned = prune(bed, usable, samples, qc, prepare_rng)
    kinship = king(bed.read(pruned, samples))
    unrelated_samples, edges = unrelated(bed, samples, kinship, qc["kinship_cutoff"])
    if len(unrelated_samples) < 30 or len(pruned) < 10:
        raise ValueError("Too few unrelated participants or markers for covariate-adjusted benchmarking")
    _, usable = eligible(bed, unrelated_samples, qc)
    pruned = prune(bed, usable, unrelated_samples, qc, prepare_rng)
    pcs = pca(bed.read(pruned, unrelated_samples))
    groups, cluster = split(pcs, prepare_rng)
    fam = bed.fam.iloc[unrelated_samples]
    cov = covariates(fam, pcs, groups, config["covariates"], cov_rng)
    background = prepare_rng.choice(usable, min(len(usable), config["benchmark"]["panel_background"]),
                                    replace=False)
    variants = np.union1d(pruned, background)
    panel = np.searchsorted(variants, pruned)
    raw = bed.read(variants, unrelated_samples)
    dosages = impute(raw)
    models = simulate(dosages[panel], cov, config, seed)
    quantitative, binary, truth, model_report = models
    ids = cov[["FID", "IID"]]
    tables = {"covariates.tsv": cov,
              "phenotype_quantitative.tsv": pd.concat([ids, pd.DataFrame(quantitative)], axis=1),
              "phenotype_binary.tsv": pd.concat([ids, pd.DataFrame(binary)], axis=1)}
    (out / "truth").mkdir()
    causal = causal_table(bed, pruned, dosages[panel], raw[panel], truth)
    write_table(causal, out / "truth" / "causal_variants.tsv")
    (out / "causal_variants.tsv").symlink_to("truth/causal_variants.tsv")
    write_table(bed.bim.iloc[pruned], out / "pca_variants.tsv")
    related_ids = bed.fam.iloc[samples][["FID", "IID"]].to_numpy()
    pairs = pd.DataFrame([(related_ids[i, 0], related_ids[i, 1], related_ids[j, 0],
                           related_ids[j, 1], kinship[i, j]) for i, j in edges],
                         columns=["FID1", "IID1", "FID2", "IID2", "kinship"])
    write_table(pairs, out / "related_pairs.tsv")
    for filename, table in tables.items():
        write_table(table, out / filename)
    memberships = []
    for group in ("A", "B"):
        mask = groups == group
        directory = out / f"cohort_{group}"
        bed.export(directory / "genotypes", usable, unrelated_samples[mask], cov.sex[mask])
        observed = Bed(directory / "genotypes")
        for idx in chunks(np.arange(len(usable))):
            if not np.array_equal(observed.read(idx), bed.read(usable[idx], unrelated_samples[mask])):
                raise ValueError(f"Cohort {group} BED failed dosage verification")
        for filename, table in tables.items():
            write_table(table.loc[mask], directory / filename)
            written = pd.read_csv(directory / filename, sep="\t", dtype={"FID": str, "IID": str})
            if not written[["FID", "IID"]].equals(observed.fam[["FID", "IID"]]):
                raise ValueError(f"Cohort {group} FAM and {filename} keys disagree")
        memberships.append(set(map(tuple, observed.fam[["FID", "IID"]].to_numpy())))
    overlap = len(memberships[0] & memberships[1])
    if overlap or hashes(prefix) != source_hashes:
        raise ValueError("Cohort overlap or source file change detected")
    if not np.isfinite(pcs).all() or not cov.age.between(18, 80).all():
        raise ValueError("Invalid covariates")
    if any(not set(y).issubset({1, 2, -9}) for y in binary.values()):
        raise ValueError("Invalid PLINK phenotype codes")
    manifest = {
        "seed": seed, "software": {"python": platform.python_version(), "numpy": np.__version__,
                                  "scipy": scipy.__version__, "pandas": pd.__version__},
        "source": {"prefix": str(prefix), "sha256": source_hashes, "hashes_verified": True,
                   "samples": bed.n, "variants": len(bed.bim),
                   "legacy_phenotype_codes": bed.fam.legacy.value_counts().to_dict(),
                   "sex_codes": bed.fam.sex.value_counts().to_dict(),
                   "structural_autosomal_snp_candidates": len(candidates),
                   "sample_qc_retained": len(samples), "flagged_related_pairs": len(edges),
                   "related_samples_removed": len(samples) - len(unrelated_samples),
                   "cohort_variants": len(usable), "pca_variants": len(pruned)},
        "cohorts": {"sizes": dict(zip(("A", "B"), map(len, memberships))),
                    "participant_overlap": overlap,
                    "ancestry_cluster_counts": pd.crosstab(cluster, groups).to_dict(),
                    "derived_from_one_source": True},
        "models": model_report,
        "benchmark": {**config["benchmark"], "tested_panel_size": len(variants),
                      "reference_gwas": "bundled linear regression and logistic score test"},
        "error_diagnostics": inject(out, bed, variants, unrelated_samples, cov, quantitative, binary, seed + 1)
    }
    (out / "simulation_config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    print(f"Validated cohorts {manifest['cohorts']['sizes']} with {len(usable):,} variants each", flush=True)
    scores, summary = run(dosages, panel, bed.bim.iloc[variants], cov, config, out, models)
    report(out / "simulation_report.html", manifest, scores, summary, cov)
    (out / "simulation_manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bfile", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=CONFIG)
    parser.add_argument("--seed", type=int)
    args = parser.parse_args()
    output = args.out.resolve()
    if output.exists():
        parser.error("--out must be a new directory")
    config = yaml.safe_load(args.config.read_text())
    if args.seed is not None:
        config["seed"] = args.seed
    if config["model"]["residual_variance"] <= 0 or not 0 <= config["model"]["missing_fraction"] < 1:
        parser.error("Require positive residual variance and missing fraction in [0, 1)")
    if set(config["quantitative"]) != {"null", "oligogenic", "polygenic"}:
        parser.error("Require null, oligogenic and polygenic quantitative scenarios (quote YAML null)")
    if config["benchmark"]["repetitions"] < 1:
        parser.error("Require at least one benchmark repetition")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".gwas-simulation-", dir=output.parent) as stage:
        staged = Path(stage) / "results"
        staged.mkdir()
        workflow(args.bfile.resolve(), staged, config)
        staged.rename(output)
    print(output)


if __name__ == "__main__":
    main()
