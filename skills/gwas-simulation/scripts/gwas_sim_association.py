"""Truth-blind reference association kernels used by the benchmark."""
import numpy as np
from scipy.special import expit
from scipy.stats import norm, t


def basis(x):
    u, s, _ = np.linalg.svd(np.column_stack([np.ones(len(x)), x]), full_matrices=False)
    return u[:, s > s[0] * max(x.shape) * np.finfo(float).eps]


def linear(genotypes, phenotype, covariates):
    q = basis(covariates)
    x = genotypes - (genotypes @ q) @ q.T
    y = phenotype - q @ (q.T @ phenotype)
    ss = np.einsum("ij,ij->i", x, x)
    df = len(y) - q.shape[1] - 1
    if df <= 0:
        raise ValueError("Insufficient residual degrees of freedom")
    ss = np.where(ss > 1e-10, ss, np.nan)
    beta = (x @ y) / ss
    se = np.sqrt(np.maximum(0, y @ y - beta**2 * ss) / (df * ss))
    return beta, se, 2 * t.sf(np.abs(beta / se), df), df, x


def logistic_score(genotypes, status, covariates):
    q = basis(covariates)
    y = (status == 2).astype(float)
    if len(np.unique(y)) != 2 or len(y) <= q.shape[1] + 1:
        raise ValueError("Insufficient cases, controls, or degrees of freedom")
    fit = np.zeros(q.shape[1])
    for _ in range(100):
        mu = expit(q @ fit)
        w = np.maximum(mu * (1 - mu), 1e-10)
        step = np.linalg.lstsq(q.T @ (w[:, None] * q), q.T @ (y - mu), rcond=None)[0]
        fit += step / max(1, np.max(np.abs(step)) / 3)
        if np.max(np.abs(step)) < 1e-8:
            break
    else:
        raise ValueError("Logistic null model failed to converge")
    if np.any((mu < 1e-7) | (mu > 1 - 1e-7)):
        raise ValueError("Logistic null model is nearly separated")
    weighted = np.sqrt(w)
    basis_w, _ = np.linalg.qr(q * weighted[:, None])
    x = genotypes * weighted
    x -= (x @ basis_w) @ basis_w.T
    variance = np.einsum("ij,ij->i", x, x)
    z = (genotypes @ (y - mu)) / np.sqrt(np.where(variance > 1e-10, variance, np.nan))
    return z, 2 * norm.sf(np.abs(z))


def summary_qc(p, beta=None, se=None):
    valid = np.isfinite(p)
    if beta is not None:
        valid &= np.isfinite(beta) & np.isfinite(se) & (se > 0)
    invalid = ~valid | (p < 0) | (p > 1)
    return invalid
