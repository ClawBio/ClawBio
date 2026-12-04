"""Independent error fixtures and reference diagnostics."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import f, spearmanr

from gwas_sim_association import basis
from gwas_sim_genotypes import Bed, MAGIC, encode
from gwas_sim_models import PCS, design


def write_table(frame, path):
    frame.to_csv(path, sep="\t", index=False, na_rep="NA", float_format="%.12g")


def fixture_bed(path, calls, bim, fam):
    path.mkdir()
    for suffix, table in (("bim", bim), ("fam", fam)):
        table.to_csv(path / f"genotypes.{suffix}", sep="\t", index=False, header=False)
    with (path / "genotypes.bed").open("wb") as target:
        target.write(MAGIC)
        encode(calls, target)


def inject(out, bed, variants, samples, cov, q, b, seed):
    rng = np.random.default_rng(seed)
    root = out / "controlled_errors"
    root.mkdir()
    calls = bed.read(variants, samples)
    bim = bed.bim.iloc[variants].reset_index(drop=True).copy()
    fam = bed.fam.iloc[samples].reset_index(drop=True).copy()
    fam["legacy"] = "-9"
    fam["sex"] = cov.sex.to_numpy()
    fam[["father", "mother"]] = "0"
    fixture_bed(root / "baseline", calls, bim, fam)
    base = root / "baseline"
    ids = cov[["FID", "IID"]]
    write_table(cov, base / "covariates.tsv")
    write_table(pd.concat([ids, pd.DataFrame(q)], axis=1), base / "phenotype_quantitative.tsv")
    write_table(pd.concat([ids, pd.DataFrame(b)], axis=1), base / "phenotype_binary.tsv")
    membership = ids.assign(cohort=cov.cohort)
    write_table(membership, base / "membership.tsv")
    manifest = {}

    def record(name, details):
        manifest[name] = details
        path = root / name
        path.mkdir(exist_ok=True)
        return path

    variant = int(np.argmin((calls < 0).sum(axis=1)))
    people = rng.choice(np.flatnonzero(calls[variant] >= 0), max(1, len(fam) // 5), replace=False)
    changed = calls.copy()
    changed[variant, people] = -1
    fixture_bed(root / "missing_genotypes", changed, bim, fam)
    record("missing_genotypes", {"variant": bim.id[variant], "samples": ids.iloc[people].values.tolist()})
    extra_fam = fam.iloc[[0]].copy()
    extra_fam["IID"] += "_duplicate"
    fixture_bed(root / "duplicate_samples", np.column_stack([calls, calls[:, 0]]), bim,
                pd.concat([fam, extra_fam]))
    alias = extra_fam.IID.iloc[0]
    path = record("duplicate_samples", {"source": ids.iloc[0].tolist(),
                                         "alias": extra_fam[["FID", "IID"]].iloc[0].tolist()})
    for file in ("covariates.tsv", "phenotype_quantitative.tsv", "phenotype_binary.tsv"):
        original = pd.read_csv(base / file, sep="\t", dtype={"FID": str, "IID": str})
        write_table(pd.concat([original, original.iloc[[0]].assign(IID=alias)]), path / file)
    fixture_bed(root / "duplicate_variants", np.vstack([calls, calls[0]]),
                pd.concat([bim, bim.iloc[[0]]]), fam)
    record("duplicate_variants", {"id": bim.id.iloc[0], "original_row": 1, "appended_row": len(bim) + 1})

    path = record("allele_orientation", {"id": bim.id.iloc[0], "old": bim.loc[0, ["a1", "a2"]].tolist(),
                                         "operation": "Swap BIM alleles without recoding BED dosage"})
    swapped = bim.copy()
    swapped.loc[0, ["a1", "a2"]] = bim.loc[0, ["a2", "a1"]].to_numpy()
    swapped.to_csv(path / "genotypes.bim", sep="\t", index=False, header=False)

    y = q["null"]
    clean = np.flatnonzero(np.isfinite(y))
    person = int(rng.choice(clean))
    for name, value in (("missing_phenotypes", np.nan),
                        ("phenotype_outliers", float(np.nanmedian(y) + 20 * np.nanstd(y)))):
        path = record(name, {"sample": ids.iloc[person].tolist(), "column": "null",
                             "value": None if np.isnan(value) else value})
        out_y = pd.concat([ids, pd.DataFrame(q)], axis=1)
        out_y.loc[person, "null"] = value
        write_table(out_y, path / "phenotype_quantitative.tsv")
    path = record("missing_covariates", {"sample": ids.iloc[person].tolist(), "column": "bmi"})
    damaged = cov.copy()
    damaged.loc[person, "bmi"] = np.nan
    write_table(damaged, path / "covariates.tsv")

    x = design(cov)
    if "batch_2" not in x or x["batch_2"].nunique() < 2:
        fixture_cov = cov.copy()
        fixture_cov["batch"] = rng.permutation(np.resize([1, 2], len(cov)))
        write_table(fixture_cov, root / "batch_error_covariates.tsv")
        x["batch_2"] = (fixture_cov.batch == 2).astype(float)
    for name, variable, coefficient in (("population_stratification", "PC1", 8),
                                        ("covariate_confounding", "age", 0.8),
                                        ("batch_effects", "batch_2", 15)):
        path = record(name, {"column": "null", "predictor": variable, "coefficient": coefficient,
                             "operation": "Add to baseline null phenotype"})
        out_y = pd.concat([ids, pd.DataFrame(q)], axis=1)
        if name == "covariate_confounding":
            # Preserve the marginal age distribution while making age correlate with ancestry.
            fixture = cov.copy()
            pc_rank = np.argsort(cov.PC1.to_numpy() + rng.normal(0, 0.5, len(cov)))
            fixture.loc[pc_rank, "age"] = np.sort(cov.age)
            write_table(fixture, path / "covariates.tsv")
            out_y["null"] += coefficient * (fixture.age - 45)
            manifest[name].update(operation="Reassign age along noisy PC1 ranks and add an age effect",
                                  pc_noise_sd=0.5,
                                  altered_age=fixture[["FID", "IID", "age"]].values.tolist())
        else:
            out_y["null"] += coefficient * x[variable]
        fixture_cov_path = root / "batch_error_covariates.tsv"
        if name == "batch_effects" and fixture_cov_path.exists():
            fixture_cov_path.rename(path / "covariates.tsv")
            manifest[name]["operation"] = "Assign two technical batches and add a batch effect"
        write_table(out_y, path / "phenotype_quantitative.tsv")

    status = b["balanced"].copy()
    case_indices = np.flatnonzero(status == 2)
    dropped = case_indices[1:]
    status[dropped] = -9
    path = record("case_control_imbalance", {"column": "balanced", "recoded_as_missing": ids.iloc[dropped].values.tolist(),
                                              "cases": int((status == 2).sum()),
                                              "controls": int((status == 1).sum())})
    write_table(pd.concat([ids, pd.DataFrame({**b, "balanced": status})], axis=1),
                path / "phenotype_binary.tsv")

    overlapping = membership[membership.cohort == "A"].iloc[[0]].copy()
    path = record("cohort_overlap", {"sample": overlapping[["FID", "IID"]].iloc[0].tolist(),
                                     "operation": "Add cohort A participant to cohort B membership"})
    write_table(pd.concat([membership, overlapping.assign(cohort="B")]), path / "membership.tsv")
    duplicate_a = int(overlapping.index[0])
    for group in ("A", "B"):
        keep = np.flatnonzero(cov.cohort.to_numpy() == group)
        if group == "B":
            keep = np.append(keep, duplicate_a)
        folder = path / f"cohort_{group}"
        fixture_bed(folder, calls[:, keep], bim, fam.iloc[keep])
        write_table(cov.iloc[keep].assign(cohort=group), folder / "covariates.tsv")
        for filename, values in (("phenotype_quantitative.tsv", q), ("phenotype_binary.tsv", b)):
            write_table(pd.concat([ids, pd.DataFrame(values)], axis=1).iloc[keep], folder / filename)
    truth = out / "truth" / "controlled_error_manifest.json"
    truth.write_text(json.dumps(manifest, indent=2) + "\n")
    return diagnostics(root)


def diagnostics(root):
    """Read benchmark inputs and clean references, with no access to the injection manifest."""
    root = Path(root)

    def tsv(folder, filename):
        return pd.read_csv(root / folder / filename, sep="\t", dtype={"FID": str, "IID": str})

    base = Bed(root / "baseline" / "genotypes")
    baseline = base.read(slice(None))
    variants = Bed(root / "missing_genotypes" / "genotypes").read(slice(None))
    duplicate = Bed(root / "duplicate_samples" / "genotypes")
    dup_calls = duplicate.read(slice(None))
    orientation = pd.read_csv(root / "allele_orientation" / "genotypes.bim",
                              sep="\t", names=base.bim.columns, dtype={"chrom": str})
    phenofile = "phenotype_quantitative.tsv"
    baseline_y = tsv("baseline", phenofile)["null"]
    y = tsv("phenotype_outliers", phenofile)["null"]
    median = y.median()
    mad = (y - median).abs().median()
    imbalance = tsv("case_control_imbalance", "phenotype_binary.tsv").balanced
    retained = imbalance[imbalance.isin([1, 2])]
    cohort_ids = []
    for group in ("A", "B"):
        cohort = Bed(root / "cohort_overlap" / f"cohort_{group}" / "genotypes")
        cohort_ids.append(set(zip(cohort.fam.FID, cohort.fam.IID)))
    result = {
        "missing_genotypes": int(((variants < 0) & (baseline >= 0)).sum()),
        "missing_phenotypes": int((tsv("missing_phenotypes", phenofile)["null"].isna()
                                   & baseline_y.notna()).sum()),
        "missing_covariates": int(tsv("missing_covariates", "covariates.tsv").bmi.isna().sum()),
        "duplicate_samples": int(dup_calls.shape[1] - len(np.unique(dup_calls.T, axis=0))),
        "duplicate_variants": int(Bed(root / "duplicate_variants" / "genotypes").bim.id.duplicated().sum()),
        "phenotype_outliers": int(((y - median).abs() > 8 * 1.4826 * mad).sum()),
        "case_control_imbalance": min(int((retained == 2).sum()), int((retained == 1).sum())) / len(retained) < 0.2,
        "allele_orientation": int((orientation[["a1", "a2"]] != base.bim[["a1", "a2"]]).any(axis=1).sum()),
        "cohort_overlap": len(cohort_ids[0] & cohort_ids[1]),
    }
    x = design(tsv("baseline", "covariates.tsv"))
    for name, columns in (("population_stratification", PCS),
                          ("covariate_confounding", ["age"]),
                          ("batch_effects", [col for col in x if col.startswith("batch_")])):
        override = root / name / "covariates.tsv"
        fixture_x = design(tsv(name, "covariates.tsv")) if override.exists() else x
        if name == "batch_effects":
            columns = [col for col in fixture_x if col.startswith("batch_")]
        outcome = tsv(name, phenofile)["null"].dropna()
        reduced = basis(fixture_x.loc[outcome.index].drop(columns=columns).to_numpy())
        full = basis(fixture_x.loc[outcome.index].to_numpy())
        residual = outcome.to_numpy()
        rss0 = np.linalg.norm(residual - reduced @ (reduced.T @ residual))**2
        rss1 = np.linalg.norm(residual - full @ (full.T @ residual))**2
        df1 = full.shape[1] - reduced.shape[1]
        df2 = len(residual) - full.shape[1]
        result[name] = float(f.sf((rss0 - rss1) / df1 / (rss1 / df2), df1, df2))
    confounded = tsv("covariate_confounding", "covariates.tsv")
    rank_test = spearmanr(confounded.age, confounded.PC1)
    result["confounding_age_pc1_spearman_r"] = float(rank_test.statistic)
    result["confounding_age_pc1_p"] = float(rank_test.pvalue)
    return result
