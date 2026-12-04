"""Reproducible synthetic covariates and phenotypes."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import ndtr
from scipy.stats import truncnorm

from gwas_sim_association import basis

PCS = [f"PC{i}" for i in range(1, 11)]


def covariates(fam, pcs, groups, cfg, rng):
    cov = fam[["FID", "IID"]].reset_index(drop=True).copy()
    cov["cohort"] = groups
    valid = fam.sex.isin(["1", "2"]).to_numpy()
    cov["sex_source"] = np.where(valid, "FAM", "simulated")
    for group in ("A", "B"):
        mask = groups == group
        settings = {**cfg, **cfg.get("cohort_overrides", {}).get(group, {})}
        n = mask.sum()
        mean, sd = settings["age_mean"], settings["age_sd"]
        age = truncnorm.rvs((18 - mean) / sd, (80 - mean) / sd, loc=mean, scale=sd,
                            size=n, random_state=rng)
        sex = np.where(valid[mask], fam.sex.to_numpy()[mask],
                       np.where(rng.random(n) < settings["sex_probability_male"], "1", "2"))
        log_bmi = (np.log(settings["bmi_median"]) + settings["bmi_age_slope"] * (age - 45)
                   + settings["bmi_male_shift"] * (sex == "1"))
        cov.loc[mask, "age"] = age
        cov.loc[mask, "sex"] = sex
        sigma = settings["bmi_log_sd"]
        cov.loc[mask, "bmi"] = np.exp(truncnorm.rvs(
            (np.log(14) - log_bmi) / sigma, (np.log(65) - log_bmi) / sigma,
            loc=log_bmi, scale=sigma, random_state=rng))
        cov.loc[mask, "centre"] = rng.choice([1, 2, 3], n, p=settings["centre_probabilities"])
        probabilities = settings["batch_probabilities"]
        cov.loc[mask, "batch"] = rng.choice(np.arange(1, len(probabilities) + 1), n, p=probabilities)
    for category in ("sex", "centre", "batch"):
        cov[category] = cov[category].astype(int)
    cov[PCS] = pcs
    return cov


def design(cov):
    out = pd.DataFrame({"age": cov.age - 45, "bmi": cov.bmi - 25,
                        "male": (cov.sex == 1).astype(float),
                        "cohort_B": (cov.cohort == "B").astype(float)})
    for column in ("centre", "batch"):
        for level in sorted(cov[column].unique()):
            if level != 1:
                out[f"{column}_{level}"] = (cov[column] == level).astype(float)
    return pd.concat([out, cov[PCS]], axis=1)


def select_causal(dosages, count, max_r2, rng):
    centered = dosages - dosages.mean(axis=1, keepdims=True)
    normalized = centered / np.linalg.norm(centered, axis=1).clip(1e-12)[:, None]
    available = np.ones(len(dosages), dtype=bool)
    selected = []
    for idx in rng.permutation(len(dosages)):
        if len(selected) == count:
            break
        if available[idx]:
            selected.append(idx)
            available &= (normalized @ normalized[idx])**2 <= max_r2
    if len(selected) != count:
        raise ValueError(f"Only {len(selected)} of {count} causal SNPs satisfied the LD cutoff")
    return np.array(selected, dtype=int)


def effects(dosages, count, h2, cfg, groups, rng):
    if not 0 <= h2 < 1 or (count == 0) != (h2 == 0):
        raise ValueError("Require 0 <= h2 < 1 and zero h2 exactly when causal count is zero")
    target = cfg["residual_variance"] * h2 / (1 - h2)
    draw = {"normal": rng.normal, "laplace": rng.laplace}[cfg["effect_distribution"]]
    beta = draw(size=count)
    common = dosages.T @ beta
    if count:
        beta *= np.sqrt(target / np.var(common))
    cohort_beta = np.tile(beta, (2, 1))
    if count and cfg["heterogeneity_sd"]:
        cohort_beta *= 1 + rng.normal(0, cfg["heterogeneity_sd"], cohort_beta.shape)
    individual = cohort_beta[(groups == "B").astype(int)]
    return beta, cohort_beta, np.sum(dosages.T * individual, axis=1), target


def binary_phenotypes(signal, residual_sd, cfg, rng, missing_fraction=0):
    prevalence = cfg["prevalence"]
    if not 0 < prevalence < 1:
        raise ValueError("Prevalence must be between zero and one")
    threshold = brentq(lambda t: ndtr((signal - t) / residual_sd).mean() - prevalence,
                       signal.min() - 12 * residual_sd, signal.max() + 12 * residual_sd)
    liability = signal + rng.normal(0, residual_sd, size=len(signal))
    population = np.where(liability > threshold, 2, 1)
    observed = population.copy()
    if missing_fraction:
        missing = rng.choice(len(signal), int(round(missing_fraction * len(signal))), replace=False)
        observed[missing] = -9
    cases = rng.permutation(np.flatnonzero(observed == 2))
    controls = rng.permutation(np.flatnonzero(observed == 1))
    results = {"population": observed}
    for name, fraction in (("balanced", 0.5), ("imbalanced", cfg["imbalance_case_fraction"])):
        if not 0 < fraction < 1:
            raise ValueError("Ascertainment fraction must be between zero and one")
        maximum = int(np.floor(min(len(cases) / fraction, len(controls) / (1 - fraction))))
        case_n = int(round(maximum * fraction))
        control_n = maximum - case_n
        if not 0 < case_n <= len(cases) or not 0 < control_n <= len(controls):
            raise ValueError("The liability draw yielded too few cases or controls for ascertainment")
        coding = np.full(len(signal), -9)
        coding[cases[:case_n]], coding[controls[:control_n]] = 2, 1
        results[name] = coding
    return results, threshold, float((population == 2).mean())


def simulate(pool, cov, config, seed):
    rng = np.random.default_rng(seed)
    cfg = config["model"]
    groups = cov.cohort.to_numpy()
    x = design(cov)
    coeff = {**cfg["covariate_effects"], **cfg["pc_effects"]}
    invalid = set(coeff).difference(x.columns)
    # A configured category can be absent in a small random draw.
    unknown = {key for key in invalid if not key.startswith(("centre_", "batch_"))}
    if unknown:
        raise ValueError(f"Unknown covariate effects: {sorted(unknown)}")
    cov_signal = x.to_numpy() @ np.array([coeff.get(k, 0) for k in x])
    sd = np.sqrt(cfg["residual_variance"])
    quantitative, truth, reports = {}, {}, {}
    adjustment = basis(x.to_numpy())
    scenarios = {**config["quantitative"], "binary": config["binary"]}
    for name, scenario in scenarios.items():
        causal = select_causal(pool, scenario["causal_count"], config["qc"]["causal_ld_r2"], rng)
        beta, by_group, genetic, target = effects(pool[causal], len(causal), scenario["h2"],
                                                  cfg, groups, rng)
        truth[name] = (causal, beta, by_group, genetic)
        binary = name == "binary"
        if binary:
            values, threshold, case_fraction = binary_phenotypes(
                genetic + config["binary"]["covariate_scale"] * cov_signal,
                sd, config["binary"], rng, cfg["missing_fraction"])
            binary_values = values
            reports[name] = {"target_prevalence": config["binary"]["prevalence"],
                             "liability_threshold": float(threshold),
                             "realized_population_case_fraction_before_missingness": case_fraction,
                             "observed_case_fractions": {
                                 k: float((v[v != -9] == 2).mean()) for k, v in values.items()}}
        else:
            residual = rng.normal(0, sd, size=len(cov))
            values = {name: cfg["intercept"] + genetic + cov_signal + residual}
            reports[name] = {"realized_residual_variance": float(np.var(residual))}
            y = values[name]
            missing = rng.choice(len(y), int(round(cfg["missing_fraction"] * len(y))), replace=False)
            y[missing] = np.nan
            quantitative.update(values)
        variance = float(np.var(genetic))
        partial = float(np.var(genetic - adjustment @ (adjustment.T @ genetic)))
        reports[name].update(genetic_variance_after_covariate_projection=partial,
                             h2_after_covariate_projection=partial / (partial + sd**2),
                             target_h2=scenario["h2"], target_genetic_variance=target,
                             realized_genetic_variance=variance,
                             realized_genetic_variance_by_cohort={
                                 group: float(np.var(genetic[groups == group])) for group in ("A", "B")},
                             realized_model_h2=variance / (variance + sd**2))
    return quantitative, binary_values, truth, reports
