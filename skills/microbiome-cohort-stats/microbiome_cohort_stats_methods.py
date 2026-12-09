"""Pure statistics for microbiome-cohort-stats (numpy / scipy only, deterministic).

Every function validates its input and refuses (ValueError or NaN) rather than returning
a confident number for NaN, infinite, negative or empty data. Method choices and their
sources are those in this skill's SKILL.md (Algorithm / Methodology table):

- Shannon (natural log), Gini-Simpson 1 - sum p^2, observed species.
- Rarefaction: one draw without replacement (multivariate hypergeometric), seed 42
  (Weiss et al. 2017; caveats McMurdie & Holmes 2014).
- Bray-Curtis on row proportions (Bray & Curtis 1957).
- CLR with pseudocount 0.5 (Aitchison 1982; rationale Gloor et al. 2017). Simplified: one CLR,
  NOT ALDEx2.
- Benjamini & Hochberg 1995 FDR.
- Wilcoxon rank-sum = scipy mannwhitneyu with scipy's method="auto" rule made explicit so the
  method used can be recorded (exact when one group has <= 8 samples and there are no ties,
  otherwise asymptotic with tie correction and continuity correction).
- PCoA by eigendecomposition of the Gower-centred matrix -0.5 J D^2 J; negative eigenvalues kept.
- PERMANOVA pseudo-F (Anderson 2001), label permutations, p = (1 + #F_perm >= F_obs) / (1 + perms).
- PERMDISP (Anderson 2006) with vegan betadisper defaults as the reference implementation:
  spatial median (computed separately in the positive- and negative-eigenvalue subspaces, as
  vegan's spatialMed does), no sqrt / additive constant, no bias adjustment, distance =
  sqrt(d_pos^2 - d_neg^2) with a negative radicand set to 0 and counted; F of a one-way ANOVA on
  the distances; permutation of the ANOVA residuals (vegan permutest.betadisper).
"""
from __future__ import annotations

import math
from typing import Sequence

import numpy as np
from scipy import stats

# vegan betadisper: eigenvalues with |lambda| <= max(TOL, TOL * lambda_1) are treated as zero.
VEGAN_EIG_TOL = 1e-7


# --------------------------------------------------------------------------- validation

def _as_valid_counts(x, *, ndim: int | None = None, name: str = "input") -> np.ndarray:
    """Float array that is non-empty, finite and non-negative, or ValueError."""
    arr = np.asarray(x, dtype=float)
    if ndim is not None and arr.ndim != ndim:
        raise ValueError(f"{name}: expected a {ndim}-D array, got {arr.ndim}-D")
    if arr.size == 0:
        raise ValueError(f"{name}: empty")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name}: contains NaN or infinite values")
    if np.any(arr < 0):
        raise ValueError(f"{name}: contains negative values")
    return arr


def _proportions_or_none(x) -> np.ndarray | None:
    """Proportions of a 1-D vector, or None when the vector is invalid or sums to 0."""
    try:
        arr = _as_valid_counts(x, ndim=1)
    except ValueError:
        return None
    total = arr.sum()
    if total <= 0:
        return None
    return arr / total


# --------------------------------------------------------------------------- alpha diversity

def shannon(x) -> float:
    """Shannon H' = -sum p ln p (natural log, 0 ln 0 = 0); NaN for invalid or all-zero input."""
    p = _proportions_or_none(x)
    if p is None:
        return float("nan")
    p = p[p > 0]
    return float(-(p * np.log(p)).sum())


def gini_simpson(x) -> float:
    """Gini-Simpson 1 - sum p^2; NaN for invalid or all-zero input."""
    p = _proportions_or_none(x)
    if p is None:
        return float("nan")
    return float(1.0 - (p ** 2).sum())


def observed_species(x) -> int:
    """Number of species with a value > 0; ValueError for invalid or all-zero input."""
    arr = _as_valid_counts(x, ndim=1, name="observed_species")
    if arr.sum() <= 0:
        raise ValueError("observed_species: all values are zero")
    return int((arr > 0).sum())


def rarefy(counts, depth: int, seed: int | np.random.Generator = 42) -> np.ndarray:
    """One rarefaction draw without replacement to exactly `depth` reads.

    `seed` is an int (a fresh numpy Generator) or a Generator shared across samples.
    """
    arr = _as_valid_counts(counts, ndim=1, name="rarefy")
    if not np.all(arr == np.round(arr)):
        raise ValueError("rarefy: counts must be whole numbers")
    depth = int(depth)
    total = int(arr.sum())
    if depth < 0 or depth > total:
        raise ValueError(f"rarefy: depth {depth} is outside 0..{total} (the sample's total)")
    rng = seed if isinstance(seed, np.random.Generator) else np.random.default_rng(seed)
    return rng.multivariate_hypergeometric(arr.astype(np.int64), depth).astype(np.int64)


# --------------------------------------------------------------------------- beta diversity

def bray_curtis_matrix(counts) -> np.ndarray:
    """Bray-Curtis distances between rows, each row first turned into proportions."""
    arr = _as_valid_counts(counts, ndim=2, name="bray_curtis_matrix")
    if arr.shape[0] == 0 or arr.shape[1] == 0:
        raise ValueError("bray_curtis_matrix: empty table")
    totals = arr.sum(axis=1)
    if np.any(totals <= 0):
        raise ValueError("bray_curtis_matrix: a sample has no reads")
    p = arr / totals[:, None]
    num = np.abs(p[:, None, :] - p[None, :, :]).sum(axis=2)
    den = (p[:, None, :] + p[None, :, :]).sum(axis=2)
    dm = num / den
    np.fill_diagonal(dm, 0.0)
    return (dm + dm.T) / 2.0


def _validate_dm(dm) -> np.ndarray:
    d = np.asarray(dm, dtype=float)
    if d.ndim != 2 or d.shape[0] != d.shape[1] or d.shape[0] == 0:
        raise ValueError("distance matrix must be square and non-empty")
    if not np.all(np.isfinite(d)):
        raise ValueError("distance matrix contains NaN or infinite values")
    if np.any(d < -1e-12):
        raise ValueError("distance matrix contains negative distances")
    if not np.allclose(d, d.T, atol=1e-10):
        raise ValueError("distance matrix is not symmetric")
    return d


def _gower(d: np.ndarray) -> np.ndarray:
    n = d.shape[0]
    j = np.eye(n) - np.full((n, n), 1.0 / n)
    g = -0.5 * j @ (d ** 2) @ j
    return (g + g.T) / 2.0


def pcoa(dm) -> tuple[np.ndarray, np.ndarray]:
    """Principal coordinates from the Gower-centred matrix -0.5 J D^2 J.

    Returns (coords, eigvals): eigvals holds all n eigenvalues sorted descending, negative ones
    kept (Bray-Curtis is not Euclidean); coords has one column per positive eigenvalue, scaled so
    that each column's sum of squares equals its eigenvalue. No Lingoes/Cailliez correction.
    """
    d = _validate_dm(dm)
    vals, vecs = np.linalg.eigh(_gower(d))
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    tol = max(VEGAN_EIG_TOL, VEGAN_EIG_TOL * max(vals[0], 0.0))
    pos = vals > tol
    coords = vecs[:, pos] * np.sqrt(vals[pos])
    return coords, vals


def _check_labels(d: np.ndarray, labels: Sequence) -> tuple[np.ndarray, np.ndarray]:
    labels = np.asarray([str(x) for x in labels])
    if len(labels) != d.shape[0]:
        raise ValueError("number of labels differs from the size of the distance matrix")
    groups, codes = np.unique(labels, return_inverse=True)
    if len(groups) < 2:
        raise ValueError("at least two groups are needed")
    if len(labels) <= len(groups):
        raise ValueError("need more samples than groups")
    return groups, codes


def _pseudo_f(d2: np.ndarray, codes: np.ndarray, n_groups: int, ss_total: float) -> float:
    n = len(codes)
    ss_within = 0.0
    for g in range(n_groups):
        idx = np.flatnonzero(codes == g)
        ss_within += d2[np.ix_(idx, idx)].sum() / (2.0 * len(idx))
    ss_among = ss_total - ss_within
    if ss_within <= 0:
        return float("inf") if ss_among > 0 else float("nan")
    return (ss_among / (n_groups - 1)) / (ss_within / (n - n_groups))


def _perm_p(observed: float, permuted: np.ndarray) -> float:
    tol = 1e-10 * max(1.0, abs(observed))
    return float((1 + np.sum(permuted >= observed - tol)) / (1 + len(permuted)))


def permanova(dm, labels, permutations: int = 999, seed: int = 42) -> dict:
    """One-way PERMANOVA pseudo-F (Anderson 2001) with a label-permutation p-value."""
    d = _validate_dm(dm)
    groups, codes = _check_labels(d, labels)
    d2 = d ** 2
    n = len(codes)
    ss_total = d2.sum() / (2.0 * n)
    f_obs = _pseudo_f(d2, codes, len(groups), ss_total)
    if not math.isfinite(f_obs):
        raise ValueError("PERMANOVA statistic is undefined (no within-group variation)")
    rng = np.random.default_rng(seed)
    perm_f = np.array([_pseudo_f(d2, rng.permutation(codes), len(groups), ss_total)
                       for _ in range(permutations)])
    return {"statistic": float(f_obs), "p_value": _perm_p(f_obs, perm_f),
            "n_permutations": int(permutations)}


def _spatial_median(points: np.ndarray, tol: float = 1e-12, max_iter: int = 10_000) -> np.ndarray:
    """Spatial (geometric, Fermat-Weber) median by Weiszfeld iteration with the
    Vardi-Zhang modification for iterates that land on a data point."""
    if points.shape[1] == 0:
        return np.zeros(0)
    m = points.mean(axis=0)
    for _ in range(max_iter):
        diff = points - m
        dist = np.sqrt((diff ** 2).sum(axis=1))
        at_point = dist < 1e-15
        w = 1.0 / dist[~at_point]
        t = (points[~at_point] * w[:, None]).sum(axis=0) / w.sum()
        if at_point.any():
            r = ((points[~at_point] - m) * w[:, None]).sum(axis=0)
            rn = np.linalg.norm(r)
            eta = at_point.sum()
            if rn <= eta:
                return m
            gamma = min(1.0, eta / rn)
            t = (1 - gamma) * t + gamma * m
        if np.linalg.norm(t - m) <= tol * max(1.0, np.linalg.norm(m)):
            return t
        m = t
    return m


def _anova_f(values: np.ndarray, codes: np.ndarray, n_groups: int) -> float:
    n = len(values)
    grand = values.mean()
    ss_between, ss_within = 0.0, 0.0
    for g in range(n_groups):
        v = values[codes == g]
        ss_between += len(v) * (v.mean() - grand) ** 2
        ss_within += ((v - v.mean()) ** 2).sum()
    if ss_within <= 0:
        return float("inf") if ss_between > 0 else float("nan")
    return (ss_between / (n_groups - 1)) / (ss_within / (n - n_groups))


def permdisp(dm, labels, permutations: int = 999, seed: int = 42) -> dict:
    """PERMDISP (Anderson 2006) with vegan betadisper defaults (type = spatial median,
    bias.adjust = FALSE, sqrt.dist = FALSE, add = FALSE) and a residual-permutation p-value
    (vegan permutest.betadisper)."""
    d = _validate_dm(dm)
    groups, codes = _check_labels(d, labels)
    vals, vecs = np.linalg.eigh(_gower(d))
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    keep = np.abs(vals) > max(VEGAN_EIG_TOL, VEGAN_EIG_TOL * vals[0])
    vals, vecs = vals[keep], vecs[:, keep]
    scaled = vecs * np.sqrt(np.abs(vals))
    pos = vals > 0
    dist_pos = np.zeros(len(codes))
    dist_neg = np.zeros(len(codes))
    for g in range(len(groups)):
        idx = codes == g
        for mask, out in ((pos, dist_pos), (~pos, dist_neg)):
            if mask.any():
                sub = scaled[np.ix_(idx, mask)]
                med = _spatial_median(sub)
                out[idx] = ((sub - med) ** 2).sum(axis=1)
    radicand = dist_pos - dist_neg
    negative = radicand < 0
    z = np.sqrt(np.where(negative, 0.0, radicand))
    f_obs = _anova_f(z, codes, len(groups))
    if not math.isfinite(f_obs):
        raise ValueError("PERMDISP statistic is undefined (no within-group variation in distances)")
    means = np.array([z[codes == g].mean() for g in range(len(groups))])
    resid = z - means[codes]
    rng = np.random.default_rng(seed)
    perm_f = np.array([_anova_f(resid[rng.permutation(len(z))], codes, len(groups))
                       for _ in range(permutations)])
    perm_f = np.where(np.isnan(perm_f), -np.inf, perm_f)
    return {"statistic": float(f_obs), "p_value": _perm_p(f_obs, perm_f),
            "n_negative_radicand": int(negative.sum()), "n_permutations": int(permutations),
            "distances": z}


# --------------------------------------------------------------------------- CLR, tests, FDR

def clr(counts, pseudocount: float = 0.5) -> np.ndarray:
    """Centred log-ratio per row: log(x + pc) - mean over species of log(x + pc)."""
    arr = _as_valid_counts(counts, name="clr")
    if arr.ndim == 1:
        arr = arr[None, :]
    if arr.ndim != 2 or arr.shape[1] == 0:
        raise ValueError("clr: expected a non-empty (samples, species) table")
    logx = np.log(arr + pseudocount)
    return logx - logx.mean(axis=1, keepdims=True)


def bh_adjust(p) -> np.ndarray:
    """Benjamini-Hochberg (1995) q-values in the input order."""
    p = np.asarray(p, dtype=float)
    if p.ndim != 1 or p.size == 0:
        raise ValueError("bh_adjust: expected a non-empty 1-D array of p-values")
    if not np.all(np.isfinite(p)) or np.any((p < 0) | (p > 1)):
        raise ValueError("bh_adjust: p-values must be finite and within [0, 1]")
    m = p.size
    order = np.argsort(p, kind="stable")
    ranked = p[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(m)
    q[order] = np.minimum(ranked, 1.0)
    return q


def mannwhitney_method(x, y) -> str:
    """The method scipy's mannwhitneyu(method="auto") picks (scipy 1.x `_mwu_choose_method`):
    asymptotic if both groups have > 8 samples or there are ties, else exact."""
    if len(x) > 8 and len(y) > 8:
        return "asymptotic"
    pooled = np.concatenate([np.asarray(x, float), np.asarray(y, float)])
    if len(np.unique(pooled)) < len(pooled):
        return "asymptotic"
    return "exact"


def wilcoxon_rank_sum(x, y) -> dict:
    """Two-sided Wilcoxon rank-sum (Mann-Whitney U) test; records the method used."""
    xa, ya = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if xa.size == 0 or ya.size == 0:
        raise ValueError("wilcoxon_rank_sum: a group is empty")
    if not (np.all(np.isfinite(xa)) and np.all(np.isfinite(ya))):
        raise ValueError("wilcoxon_rank_sum: NaN or infinite values")
    method = mannwhitney_method(xa, ya)
    pooled = np.concatenate([xa, ya])
    if np.all(pooled == pooled[0]):
        # every value tied: no ordering information, the two groups are indistinguishable
        return {"p_value": 1.0, "method": method, "continuity_correction": method == "asymptotic",
                "note": "all values tied"}
    res = stats.mannwhitneyu(xa, ya, alternative="two-sided", method=method, use_continuity=True)
    return {"p_value": float(res.pvalue), "method": method,
            "continuity_correction": method == "asymptotic"}


def kruskal_wallis(groups: list) -> dict:
    """Kruskal-Wallis H test (scipy, chi-square approximation)."""
    arrays = [np.asarray(g, dtype=float) for g in groups]
    if len(arrays) < 2 or any(a.size == 0 or not np.all(np.isfinite(a)) for a in arrays):
        raise ValueError("kruskal_wallis: needs >= 2 non-empty finite groups")
    pooled = np.concatenate(arrays)
    if np.all(pooled == pooled[0]):
        return {"p_value": 1.0, "method": "chi-square approximation", "note": "all values tied"}
    res = stats.kruskal(*arrays)
    return {"p_value": float(res.pvalue), "method": "chi-square approximation"}
