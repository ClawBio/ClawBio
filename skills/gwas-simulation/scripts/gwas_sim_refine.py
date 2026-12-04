#!/usr/bin/env python3
"""Run stratified HWE QC and full, separate, truth-blind cohort GWAS."""
import argparse
from functools import lru_cache
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
from scipy.cluster.vq import kmeans2
from scipy.optimize import minimize
from scipy.special import expit, gammaln, logsumexp
from scipy.stats import chi2, norm

from gwas_sim_association import basis, linear, logistic_score, summary_qc
from gwas_sim_genotypes import Bed, chunks, frequency, impute
from gwas_sim_models import PCS, design

ALPHA = 5e-8
BINARY_MODELS = {
    "ordinary": (0, False),
    "ridge_0.5": (0.5, False), "ridge_2": (2, False), "ridge_8": (8, False),
    "reduced_0.5": (0.5, True), "reduced_2": (2, True), "reduced_8": (8, True),
}


@lru_cache(maxsize=None)
def hwe_table(n, copies):
    het = np.arange(copies % 2, copies + 1, 2)
    hom_minor = (copies - het) // 2
    hom_major = n - het - hom_minor
    weights = het * np.log(2) - gammaln(het + 1) - gammaln(hom_minor + 1) - gammaln(hom_major + 1)
    mass = np.exp(weights - logsumexp(weights))
    return np.minimum(1, (weights[None, :] <= weights[:, None] + 1e-12) @ mass)


def hwe_exact(calls):
    n = (calls >= 0).sum(axis=1)
    het = (calls == 1).sum(axis=1)
    copies = np.minimum(2 * (calls == 2).sum(axis=1) + het,
                        2 * (calls == 0).sum(axis=1) + het)
    key = n * (calls.shape[1] + 1) + copies
    out = np.full(len(calls), np.nan)
    for code in np.unique(key[n >= 10]):
        size, minor = divmod(code, calls.shape[1] + 1)
        match = key == code
        out[match] = hwe_table(size, minor)[het[match] // 2]
    return out


class RidgeScore:
    """Approximate nuisance-adjusted score with an unpenalized intercept."""

    def __init__(self, status, covariates, strength):
        self.y = (status == 2).astype(float)
        n = len(status)
        if not 0 < self.y.sum() < n:
            raise ValueError("Binary scan requires cases and controls")
        centered = covariates - covariates.mean(axis=0)
        q = basis(centered)
        # Use equal RMS penalty across the identifiable centered covariate space.
        centered_basis = q - q.mean(axis=0)
        u, s, _ = np.linalg.svd(centered_basis, full_matrices=False)
        self.x = np.column_stack([np.ones(n), u[:, s > 1e-10] * np.sqrt(n)])
        penalty = np.full(self.x.shape[1], strength)
        penalty[0] = 0

        def objective(beta):
            eta = self.x @ beta
            loss = np.sum(np.logaddexp(0, eta) - self.y * eta) + 0.5 * (penalty * beta) @ beta
            grad = self.x.T @ (expit(eta) - self.y) + penalty * beta
            return loss, grad

        result = minimize(objective, np.zeros(len(penalty)), jac=True, method="BFGS",
                          options={"gtol": 1e-6, "maxiter": 300})
        if np.linalg.norm(objective(result.x)[1], ord=np.inf) > 1e-5:
            raise ValueError("Ridge null model did not converge")
        self.mu = expit(self.x @ result.x)
        self.w = self.mu * (1 - self.mu)
        xtw = self.x.T * self.w
        self.project = xtw.T @ np.linalg.inv(xtw @ self.x + np.diag(penalty))

    def scan(self, g):
        residual = g - ((g @ self.project) @ self.x.T)
        variance = (residual**2) @ self.w
        variance[variance <= 1e-10] = np.nan
        z = (residual @ (self.y - self.mu)) / np.sqrt(variance)
        return z, 2 * norm.sf(np.abs(z))


def diagnostics(g, status, cov, reduced, seeds):
    """Compare convergence and test calibration on covariate-dependent null draws."""
    # The null is generated independently of genotypes conditional on the covariates.
    observed = RidgeScore(status, cov, 2)
    rows = []
    for seed in seeds:
        rng = np.random.default_rng(seed)
        y = 1 + (rng.random(len(status)) < observed.mu).astype(int)
        for label, (strength, use_reduced) in BINARY_MODELS.items():
            try:
                if strength:
                    _, p = RidgeScore(y, reduced if use_reduced else cov, strength).scan(g)
                else:
                    _, p = logistic_score(g, y, cov)
                called_mac = np.minimum(g.sum(axis=1), 2 * len(y) - g.sum(axis=1))
                valid = np.isfinite(p) & (called_mac >= 10)
                rate = float(np.mean(p[valid] <= 0.05))
                issue = ""
            except ValueError as error:
                rate, issue = np.nan, str(error)
            rows.append((int(seed), label, rate, issue))
    return pd.DataFrame(rows, columns=["seed", "model", "type_i_at_0.05", "fit_issue"])


def align(folder, filename, fam):
    frame = pd.read_csv(folder / filename, sep="\t", dtype={"FID": str, "IID": str})
    indexed = frame.set_index(["FID", "IID"])
    if not indexed.index.is_unique:
        raise ValueError(f"Duplicate FID/IID keys in {filename}")
    keys = pd.MultiIndex.from_frame(fam[["FID", "IID"]])
    if len(indexed) != len(keys):
        raise ValueError(f"Sample count mismatch in {filename}")
    return indexed.loc[keys].reset_index()


def plot(bim, p, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    valid = np.flatnonzero(np.isfinite(p))
    if not len(valid):
        return
    fig, (qq, manhattan) = plt.subplots(1, 2, figsize=(12, 4), layout="constrained")
    ordered = np.sort(p[valid])
    idx = np.unique(np.r_[np.arange(min(1000, len(ordered))),
                          np.linspace(0, len(ordered) - 1, 2500, dtype=int)])
    expected = -np.log10((idx + 0.5) / len(ordered))
    observed = -np.log10(ordered[idx].clip(1e-300))
    qq.scatter(expected, observed, s=3)
    qq.plot([0, expected.max()], [0, expected.max()], c="gray", lw=1)
    qq.set(xlabel="Expected −log₁₀(p)", ylabel="Observed −log₁₀(p)", title="QQ")
    packed = bim.chrom.to_numpy()
    pos = bim.pos.to_numpy()
    offset, ticks, labels = 0, [], []
    for chrom in range(1, 23):
        full = np.flatnonzero(packed == str(chrom))
        if not len(full):
            continue
        seen = full[np.isfinite(p[full])]
        thin = seen[::max(1, len(seen) // 3000)]
        display = np.union1d(thin, seen[p[seen] < 1e-4])
        manhattan.scatter(offset + pos[display], -np.log10(p[display].clip(1e-300)),
                          s=2, alpha=0.55, color=["#326d8d", "#5b9e91"][chrom % 2])
        ticks.append(offset + pos[full].max() / 2)
        labels.append(chrom)
        offset += pos[full].max()
    manhattan.axhline(-np.log10(ALPHA), ls="--", c="gray", lw=1)
    manhattan.set_xticks(ticks, labels, fontsize=7)
    manhattan.set(xlabel="Chromosome", ylabel="−log₁₀(p)", title="Manhattan")
    fig.suptitle(title)
    fig.savefig(path, dpi=125)
    plt.close(fig)


def scan(folder, out, cluster):
    out.mkdir()
    bed = Bed(folder / "genotypes")
    cov = align(folder, "covariates.tsv", bed.fam)
    membership = cluster.loc[pd.MultiIndex.from_frame(cov[["FID", "IID"]])].to_numpy()
    adjustment = design(cov)
    x = adjustment.to_numpy()
    reduced = adjustment[["age", "bmi", "male", "PC1", "PC2"]].to_numpy()
    q = align(folder, "phenotype_quantitative.tsv", bed.fam).drop(columns=["FID", "IID"])
    b = align(folder, "phenotype_binary.tsv", bed.fam).drop(columns=["FID", "IID"])
    panel = impute(bed.read(np.random.default_rng(25).choice(len(bed.bim), 2500, replace=False)))
    binary, evaluations, summary = {}, [], {}
    for name in b:
        status = b[name].to_numpy()
        keep = np.isin(status, [1, 2])
        g = panel[:, keep]
        training = diagnostics(g, status[keep], x[keep], reduced[keep], np.arange(105, 125))
        ranked = training[training.model != "ordinary"].groupby("model")["type_i_at_0.05"]
        ranking = ranked.agg(["mean", "count"])
        ranking["error"] = (ranking["mean"] - .05).abs()
        chosen = ranking.sort_values(["count", "error"], ascending=[False, True]).index[0]
        holdout = diagnostics(g, status[keep], x[keep], reduced[keep], np.arange(205, 235))
        evaluations.extend([training.assign(phenotype=name, split="tuning"),
                            holdout.assign(phenotype=name, split="holdout")])
        strength, use_reduced = BINARY_MODELS[chosen]
        binary[name] = keep, RidgeScore(status[keep], (reduced if use_reduced else x)[keep], strength)
        chosen_holdout = holdout[holdout.model == chosen]
        heldout_mean = float(chosen_holdout["type_i_at_0.05"].mean())
        calibrated = bool(0.035 <= heldout_mean <= 0.065 and chosen_holdout.fit_issue.eq("").all())
        cases = int((status == 2).sum())
        controls = int((status == 1).sum())
        summary[f"binary_{name}"] = {"selected_model": chosen, "ridge_penalty": strength, "cases": cases, "controls": controls,
                                     "calibration_screen_pass": calibrated,
                                     "holdout_type_i_at_0.05": heldout_mean,
                                     "ordinary_holdout_fit_failures": int(
                                         (holdout[holdout.model == "ordinary"].fit_issue != "").sum()),
                                     "ridge_holdout_fit_failures": int(
                                         (holdout[holdout.model == chosen].fit_issue != "").sum())}
    pd.concat(evaluations).to_csv(out / "binary_calibration.tsv", sep="\t", index=False, na_rep="NA")
    levels = np.unique(membership)
    nvar = len(bed.bim)
    meta = {"n_called": np.empty(nvar, np.int32), "A1_frequency": np.empty(nvar)}
    for group in levels:
        meta[f"hwe_pc_cluster_{group}"] = np.full(nvar, np.nan)
    assoc = {name: {key: np.full(nvar, np.nan) for key in ("beta", "se", "p", "mac")}
             for name in q}
    assoc.update({f"binary_{name}": {key: np.full(nvar, np.nan) for key in ("z", "p", "mac")}
                  for name in binary})

    def mac(calls):
        copies = np.maximum(calls, 0).sum(axis=1)
        return np.minimum(copies, 2 * (calls >= 0).sum(axis=1) - copies)

    for idx in chunks(np.arange(nvar)):
        raw = bed.read(idx)
        meta["n_called"][idx] = (raw >= 0).sum(axis=1)
        meta["A1_frequency"][idx] = frequency(raw)
        for group in levels:
            meta[f"hwe_pc_cluster_{group}"][idx] = hwe_exact(raw[:, membership == group])
        for name in q:
            valid = q[name].notna().to_numpy()
            calls = raw[:, valid]
            beta, se, p, _, _ = linear(impute(calls), q[name].to_numpy()[valid], x[valid])
            for key, values in zip(("beta", "se", "p", "mac"), (beta, se, p, mac(calls))):
                assoc[name][key][idx] = values
        for name, (keep, model) in binary.items():
            calls = raw[:, keep]
            z, p = model.scan(impute(calls))
            for key, values in zip(("z", "p", "mac"), (z, p, mac(calls))):
                assoc[f"binary_{name}"][key][idx] = values

    markers = bed.bim[["chrom", "pos", "id", "a1", "a2"]].copy()
    if markers.id.duplicated().any() or markers.duplicated(["chrom", "pos"]).any():
        raise ValueError("Duplicate summary-statistic variant keys")
    markers.to_csv(out / "variants.tsv.gz", sep="\t", index=False,
                   compression={"method": "gzip", "compresslevel": 3, "mtime": 0})
    np.savez_compressed(out / "genotype_qc.npz", **meta)
    for name, values in assoc.items():
        bad = summary_qc(values["p"], values.get("beta"), values.get("se"))
        if "z" in values:
            bad |= ~np.isfinite(values["z"])
        low_mac = values["mac"] < (10 if "z" in values else 5)
        values.update(qc_pass=~(bad | low_mac), invalid_model=bad, low_mac=low_mac)
        np.savez_compressed(out / f"{name}.npz", **values)
        p = np.where(values["qc_pass"], values["p"], np.nan)
        valid = np.isfinite(p)
        order = np.argsort(np.where(valid, p, np.inf))[:min(100, valid.sum())]
        top = markers.iloc[order].assign(**{k: v[order] for k, v in values.items()})
        top.to_csv(out / f"{name}_top.tsv", sep="\t", index=False)
        summary.setdefault(name, {}).update(
            variants_scanned=nvar, qc_pass=int(valid.sum()), invalid_model=int(bad.sum()),
            low_mac=int(low_mac.sum()), cohort_size=bed.n,
            genomewide_hits=int(np.sum(p <= ALPHA)),
            lambda_gc=float(np.median(chi2.isf(p[valid], 1))) / chi2.ppf(0.5, 1))
        plot(markers, p, out / f"{name}.png", f"{folder.name} · {name}")
    return {"hwe": {str(group): {
        "people": int((membership == group).sum()),
        "tested": int(np.isfinite(meta[f"hwe_pc_cluster_{group}"]).sum()),
        "p_lt_1e-6": int((meta[f"hwe_pc_cluster_{group}"] < 1e-6).sum())} for group in levels},
        "association": summary}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--simulation", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("--out must be new")
    cov = pd.read_csv(args.simulation / "covariates.tsv", sep="\t", dtype={"FID": str, "IID": str})
    _, groups = kmeans2(cov[PCS[:4]].to_numpy(), 4, minit="++", seed=np.random.default_rng(41723))
    labels = cov.assign(pc_cluster=groups).set_index(["FID", "IID"]).pc_cluster
    with tempfile.TemporaryDirectory(prefix=".full-gwas-", dir=args.out.parent) as temp:
        stage = Path(temp) / "results"
        stage.mkdir()
        results = {}
        for group in ("A", "B"):
            name = f"cohort_{group}"
            print(f"Scanning {name}", flush=True)
            results[name] = scan(args.simulation / name, stage / name, labels)
            print(f"Completed {name}", flush=True)
        (stage / "summary.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
        index = ["<!doctype html><html lang='en'><meta charset='utf-8'><title>Cohort GWAS</title>",
                 "<h1>Full-variant cohort GWAS</h1><p>Binary plots use approximate ridge score p values. "
                 "The held-out null screen checks calibration at 0.05 only. Genome-wide tails remain exploratory.</p>"]
        for name, result in results.items():
            index.append(f"<h2>{name}</h2>")
            for phenotype, stats in result["association"].items():
                if "calibration_screen_pass" in stats:
                    state = "passed" if stats["calibration_screen_pass"] else "failed"
                    index.append(f'<p>{phenotype} · {stats["selected_model"]} · held-out 0.05 screen {state} '
                                 f'({stats["holdout_type_i_at_0.05"]:.1%})</p>')
                index.append(f'<figure><img loading="lazy" width="960" alt="{name} {phenotype} QQ and Manhattan plots"'
                             f' src="{name}/{phenotype}.png"></figure>')
        (stage / "report.html").write_text("\n".join(index) + "\n</html>\n")
        stage.rename(args.out)


if __name__ == "__main__":
    main()
