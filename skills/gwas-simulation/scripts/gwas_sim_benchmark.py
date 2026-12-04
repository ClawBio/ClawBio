"""Evaluate truth-blind association results against simulation truth."""
import numpy as np
import pandas as pd
from scipy.stats import chi2, nct, t

from gwas_sim_association import linear, logistic_score, summary_qc
from gwas_sim_models import design, simulate


def metric_mean(array):
    array = np.asarray(array)
    return float(np.mean(array)) if array.size else np.nan


def evaluate(genotypes, valid, y, cov, causal, beta_true, genetic, config, correlation):
    fit_beta, se, p, df, x = linear(genotypes[:, valid], y[valid], cov[valid])
    cfg = config["benchmark"]
    good = ~summary_qc(p, fit_beta, se)
    tags = {idx: values**2 >= cfg["proxy_r2"] for idx, values in correlation.items()}
    proxy = np.logical_or.reduce(list(tags.values())) if tags else np.zeros(len(genotypes), dtype=bool)
    proxy[causal] = False
    direct = np.zeros(len(genotypes), dtype=bool)
    direct[causal] = True
    hits = good & (p <= cfg["genomewide_alpha"])
    null = ~(proxy | direct)
    marginal = (x @ genetic[valid]) / np.einsum("ij,ij->i", x, x).clip(1e-12)
    critical = t.isf(cfg["genomewide_alpha"] / 2, df)
    interval = t.ppf(0.975, df) * se
    structural = good[causal]
    causal = causal[structural]
    beta_true = beta_true[structural]
    noncentrality = (marginal[causal] * np.linalg.norm(x[causal], axis=1)
                     / np.sqrt(config["model"]["residual_variance"]))
    independent_power = nct.sf(critical, df, noncentrality) + nct.cdf(-critical, df, noncentrality)
    # Only markers with zero modeled marginal signal have exact null effects.
    exact_null = good & (np.abs(marginal) < 1e-10)
    recovered = hits[causal] | np.array([(tags[idx] & proxy & hits).any() for idx in causal], dtype=bool)
    return {
        "tested": int(good.sum()), "invalid_summary_rows": int((~good).sum()),
        "direct_power": metric_mean(hits[causal]), "power_with_proxies": metric_mean(recovered),
        "expected_power_approx": metric_mean(independent_power),
        "proxy_hits": int((hits & proxy).sum()), "discoveries": int(hits.sum()),
        "tag_based_false_discovery_proportion": float((hits & null).sum() / max(1, hits.sum())),
        "type_i_error": metric_mean(p[exact_null] <= cfg["alpha"]),
        "exact_null_tests": int(exact_null.sum()),
        "lambda_gc": float(np.median(chi2.isf(p[good], 1)) / chi2.ppf(0.5, 1)),
        "structural_beta_rmse": float(np.sqrt(metric_mean((fit_beta[causal] - beta_true)**2))),
        "marginal_beta_rmse": float(np.sqrt(metric_mean((fit_beta[causal] - marginal[causal])**2))),
        "effect_direction": metric_mean(np.sign(fit_beta[causal]) == np.sign(beta_true)),
        "marginal_ci_coverage": metric_mean((np.abs(fit_beta - marginal) <= interval)[good]),
        "structural_ci_coverage": metric_mean(np.abs(fit_beta[causal] - beta_true) <= interval[causal]),
    }, (fit_beta, se, p)


def run(genotypes, panel, metadata, cov, config, out, primary):
    directory = out / "benchmark"
    directory.mkdir()
    x = design(cov).to_numpy()
    normalized = genotypes - genotypes.mean(axis=1, keepdims=True)
    normalized /= np.linalg.norm(normalized, axis=1, keepdims=True).clip(1e-12)
    pool = genotypes[panel]
    rows = []
    seeds = np.random.SeedSequence(config["seed"]).spawn(config["benchmark"]["repetitions"])
    for replicate, sequence in enumerate(seeds):
        seed = config["seed"] if replicate == 0 else int(sequence.generate_state(1)[0])
        q, b, truth, _ = primary if replicate == 0 else simulate(pool, cov, config, seed)
        for name, y in q.items():
            causal, beta, _, genetic = truth[name]
            tested_causal = panel[causal]
            correlations = normalized @ normalized[tested_causal].T
            correlation_by_index = dict(zip(tested_causal, correlations.T))
            metrics, association = evaluate(genotypes, np.isfinite(y), y, x, tested_causal,
                                            beta, genetic, config, correlation_by_index)
            rows.append({"replicate": replicate, "seed": seed, "scenario": name, **metrics})
            if replicate == 0:
                write_summary(directory / f"{name}.tsv", metadata, *association)
        causal = panel[truth["binary"][0]]
        proxies = (normalized @ normalized[causal].T)**2 >= config["benchmark"]["proxy_r2"]
        proxies[causal] = False
        for name, status in b.items():
            valid = status != -9
            try:
                z, p = logistic_score(genotypes[:, valid], status[valid], x[valid])
                usable = ~summary_qc(p)
                hits = usable & (p <= config["benchmark"]["genomewide_alpha"])
                metrics = {"tested": int(usable.sum()), "invalid_summary_rows": int((~usable).sum()),
                           "direct_power": metric_mean(hits[causal]),
                           "power_with_proxies": metric_mean(hits[causal] | (proxies & hits[:, None]).any(axis=0)),
                           "proxy_hits": int((hits & proxies.any(axis=1)).sum()),
                           "discoveries": int(hits.sum()),
                           "tag_based_false_discovery_proportion": float(
                               (hits.sum() - hits[causal].sum() - (hits & proxies.any(axis=1)).sum())
                               / max(1, hits.sum())),
                           "effect_direction": metric_mean(np.sign(z[causal]) == np.sign(truth["binary"][1])),
                           "lambda_gc": float(np.median(chi2.isf(p[usable], 1)) / chi2.ppf(0.5, 1))}
                if replicate == 0:
                    write_summary(directory / f"binary_{name}.tsv", metadata, z, np.full(len(p), np.nan), p,
                                  score=True)
            except ValueError as error:
                metrics = {"fit_issue": str(error)}
            rows.append({"replicate": replicate, "seed": seed, "scenario": f"binary_{name}",
                         "cases": int((status == 2).sum()), "controls": int((status == 1).sum()), **metrics})
    frame = pd.DataFrame(rows)
    frame.to_csv(directory / "replicates.tsv", sep="\t", index=False, na_rep="NA")
    numeric = frame.select_dtypes("number").drop(columns=["replicate", "seed"])
    grouped = numeric.groupby(frame.scenario)
    aggregate = pd.concat({"mean": grouped.mean(), "mcse": grouped.sem(),
                           "runs": grouped.count()}, axis=1)
    aggregate.to_csv(directory / "aggregate.tsv", sep="\t", na_rep="NA")
    return aggregate["mean"], pd.read_csv(directory / "null.tsv", sep="\t")


def write_summary(path, metadata, beta, se, p, score=False):
    out = metadata[["chrom", "pos", "id", "a1", "a2"]].copy()
    out["Z" if score else "beta"] = beta
    if not score:
        out["se"] = se
    out["p"] = p
    out["qc_pass"] = ~summary_qc(p, None if score else beta, se)
    out.to_csv(path, sep="\t", index=False, na_rep="NA")
