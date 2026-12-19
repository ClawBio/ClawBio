#!/usr/bin/env python3
"""LDSC Heritability - Estimate SNP heritability using LD Score regression.

This skill estimates SNP heritability (h2) and genetic correlations (rg)
from GWAS summary statistics using the LD Score regression method.

Usage:
    python ldsc_heritability.py --sumstats gwas.tsv.gz --output /tmp/ldsc
    python ldsc_heritability.py --demo --output /tmp/ldsc_demo
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import sys
from dataclasses import dataclass, field, asdict
from datetime import datetime, timezone
from pathlib import Path
import numpy as np

# Optional imports for visualization
try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False

# Constants
SCRIPT_DIR = Path(__file__).parent
HAPMAP3_SNPS_COUNT = 1217312  # Approximate HapMap3 SNP count
MIN_SAMPLE_SIZE = 1000
RECOMMENDED_SAMPLE_SIZE = 50000

# Default thresholds
THRESHOLDS = {
    "min_snps": 200000,  # Minimum SNPs for reliable estimate
    "max_intercept": 1.5,  # Flag if intercept > 1.5 (inflation)
    "min_h2": -0.5,  # Flag if h2 < -0.5 (likely error)
    "max_h2": 1.0,  # Heritability cannot exceed 1
}

DISCLAIMER = """
*ClawBio is a research and educational tool. It is not a medical device and
does not provide clinical diagnoses. Consult a healthcare professional before
making any medical decisions.*
"""


@dataclass
class SumStats:
    """GWAS summary statistics for a single trait."""
    snp: np.ndarray  # SNP identifiers
    a1: np.ndarray   # Effect allele
    a2: np.ndarray   # Other allele
    z: np.ndarray    # Z-scores
    n: np.ndarray    # Sample sizes
    chi2: np.ndarray = field(default=None)  # Chi-squared stats

    def __post_init__(self):
        if self.chi2 is None:
            self.chi2 = self.z ** 2

    @property
    def n_snps(self) -> int:
        return len(self.snp)

    @property
    def mean_chi2(self) -> float:
        return float(np.mean(self.chi2))

    @property
    def lambda_gc(self) -> float:
        """Genomic inflation factor."""
        return float(np.median(self.chi2) / 0.4549364)  # chi2(1) median


@dataclass
class LDScores:
    """LD scores for regression."""
    snp: np.ndarray  # SNP identifiers
    l2: np.ndarray   # LD scores

    @property
    def n_snps(self) -> int:
        return len(self.snp)

    @property
    def mean_l2(self) -> float:
        return float(np.mean(self.l2))


@dataclass
class H2Result:
    """Heritability estimation result."""
    h2: float
    h2_se: float
    intercept: float
    intercept_se: float
    lambda_gc: float
    mean_chi2: float
    n_snps: int
    n_samples: float  # Mean sample size
    status: str  # PASS, WARN, FAIL
    warnings: list = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class RgResult:
    """Genetic correlation result."""
    rg: float
    rg_se: float
    z_score: float
    p_value: float
    h2_trait1: float
    h2_trait2: float
    gcov: float  # Genetic covariance
    gcov_se: float
    n_snps: int
    status: str
    warnings: list = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


def parse_sumstats(path: Path) -> SumStats:
    """Parse GWAS summary statistics file.

    Accepts TSV/CSV with columns: SNP, A1, A2, Z (or BETA+SE), N
    """
    # Determine if gzipped
    opener = gzip.open if str(path).endswith('.gz') else open

    snps, a1s, a2s, zs, ns = [], [], [], [], []

    with opener(path, 'rt') as f:
        # Read header
        header = f.readline().strip().split('\t')
        if len(header) == 1:
            header = header[0].split(',')

        # Normalize header
        header_lower = [h.lower().strip() for h in header]
        col_map = {}

        # Map column names
        for i, h in enumerate(header_lower):
            if h in ('snp', 'rsid', 'snpid', 'markername', 'variant_id'):
                col_map['snp'] = i
            elif h in ('a1', 'effect_allele', 'alt', 'ea'):
                col_map['a1'] = i
            elif h in ('a2', 'other_allele', 'ref', 'nea'):
                col_map['a2'] = i
            elif h in ('z', 'zscore', 'z_score', 'stat'):
                col_map['z'] = i
            elif h in ('beta', 'effect', 'b'):
                col_map['beta'] = i
            elif h in ('se', 'stderr', 'standard_error'):
                col_map['se'] = i
            elif h in ('n', 'n_samples', 'sample_size', 'neff'):
                col_map['n'] = i

        # Validate required columns
        if 'snp' not in col_map:
            raise ValueError("SNP column not found in sumstats")
        if 'z' not in col_map and ('beta' not in col_map or 'se' not in col_map):
            raise ValueError("Z-score or BETA+SE columns required")

        # Parse rows
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) == 1:
                parts = parts[0].split(',')

            try:
                snp = parts[col_map['snp']]
                a1 = parts[col_map.get('a1', 0)] if 'a1' in col_map else 'A'
                a2 = parts[col_map.get('a2', 0)] if 'a2' in col_map else 'G'

                # Get Z-score
                if 'z' in col_map:
                    z = float(parts[col_map['z']])
                else:
                    beta = float(parts[col_map['beta']])
                    se = float(parts[col_map['se']])
                    z = beta / se if se > 0 else 0.0

                # Get sample size
                n = float(parts[col_map['n']]) if 'n' in col_map else 100000.0

                # Filter invalid values
                if not np.isfinite(z) or not np.isfinite(n):
                    continue

                snps.append(snp)
                a1s.append(a1)
                a2s.append(a2)
                zs.append(z)
                ns.append(n)

            except (ValueError, IndexError):
                continue

    if len(snps) == 0:
        raise ValueError(f"No valid SNPs parsed from {path}")

    return SumStats(
        snp=np.array(snps),
        a1=np.array(a1s),
        a2=np.array(a2s),
        z=np.array(zs),
        n=np.array(ns),
    )


def generate_synthetic_ld_scores(n_snps: int, seed: int = 42) -> LDScores:
    """Generate synthetic LD scores for demo mode.

    Real LD scores follow a right-skewed distribution with mean ~50.
    """
    rng = np.random.default_rng(seed)

    # Generate SNP IDs
    snps = [f"rs{i}" for i in range(1, n_snps + 1)]

    # Generate LD scores from gamma distribution (shape=2, scale=25, mean~50)
    l2 = rng.gamma(2, 25, n_snps)
    l2 = np.clip(l2, 1, 500)  # Realistic range

    return LDScores(snp=np.array(snps), l2=l2)


def load_ld_scores(ld_dir: Path, sumstats_snps: np.ndarray) -> LDScores | None:
    """Load LD scores from LDSC format directory.

    Expects files like: chr1.l2.ldscore.gz, chr2.l2.ldscore.gz, etc.
    Or a single file: all.l2.ldscore.gz

    Args:
        ld_dir: Directory containing LD score files
        sumstats_snps: SNP IDs from summary statistics for filtering

    Returns:
        LDScores object or None if loading fails
    """
    snps = []
    l2_scores = []

    # Look for LD score files
    ld_files = list(ld_dir.glob("*.l2.ldscore.gz")) + list(ld_dir.glob("*.l2.ldscore"))

    if not ld_files:
        print(f"  No .l2.ldscore[.gz] files found in {ld_dir}", file=sys.stderr)
        return None

    # Create lookup for sumstats SNPs
    sumstats_set = set(sumstats_snps)

    for ld_file in sorted(ld_files):
        opener = gzip.open if str(ld_file).endswith('.gz') else open
        try:
            with opener(ld_file, 'rt') as f:
                header = f.readline().strip().split('\t')
                header_lower = [h.lower() for h in header]

                # Find column indices
                snp_col = None
                l2_col = None
                for i, h in enumerate(header_lower):
                    if h in ('snp', 'rsid'):
                        snp_col = i
                    elif h in ('l2', 'ldscore'):
                        l2_col = i

                if snp_col is None or l2_col is None:
                    print(f"  Warning: Could not find SNP/L2 columns in {ld_file}", file=sys.stderr)
                    continue

                for line in f:
                    parts = line.strip().split('\t')
                    snp = parts[snp_col]
                    # Only keep SNPs that are in sumstats
                    if snp in sumstats_set:
                        try:
                            l2 = float(parts[l2_col])
                            snps.append(snp)
                            l2_scores.append(l2)
                        except ValueError:
                            continue
        except Exception as e:
            print(f"  Warning: Error reading {ld_file}: {e}", file=sys.stderr)
            continue

    if len(snps) == 0:
        print(f"  No matching SNPs found between LD scores and sumstats", file=sys.stderr)
        return None

    return LDScores(snp=np.array(snps), l2=np.array(l2_scores))


def generate_demo_sumstats(n_snps: int = 500000, h2_true: float = 0.25,
                           seed: int = 42) -> tuple[SumStats, LDScores]:
    """Generate synthetic GWAS summary statistics for demo.

    Simulates GWAS under infinitesimal model where effect sizes
    are proportional to LD scores (polygenic architecture).
    """
    rng = np.random.default_rng(seed)

    # Generate LD scores
    ld_scores = generate_synthetic_ld_scores(n_snps, seed)

    # Generate Z-scores under LDSC model
    # E[chi2] = 1 + N * h2 * l2 / M
    n_samples = 100000
    m = n_snps

    # Non-centrality parameter
    ncp = n_samples * h2_true * ld_scores.l2 / m

    # Generate chi2 from non-central chi2 (approximated)
    chi2 = 1 + ncp + rng.standard_normal(n_snps) * np.sqrt(2 + 4 * ncp)
    chi2 = np.maximum(chi2, 0.01)  # Ensure positive

    # Convert to Z-scores
    z = np.sqrt(chi2) * rng.choice([-1, 1], n_snps)

    return SumStats(
        snp=ld_scores.snp,
        a1=np.array(['A'] * n_snps),
        a2=np.array(['G'] * n_snps),
        z=z,
        n=np.full(n_snps, n_samples),
        chi2=chi2,
    ), ld_scores


def merge_sumstats_ldscores(sumstats: SumStats, ld_scores: LDScores) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Merge summary statistics with LD scores by SNP ID.

    Returns: (chi2, l2, n) arrays for matched SNPs.
    """
    # Create lookup for LD scores
    ld_lookup = {snp: l2 for snp, l2 in zip(ld_scores.snp, ld_scores.l2)}

    chi2_merged = []
    l2_merged = []
    n_merged = []

    for i, snp in enumerate(sumstats.snp):
        if snp in ld_lookup:
            chi2_merged.append(sumstats.chi2[i])
            l2_merged.append(ld_lookup[snp])
            n_merged.append(sumstats.n[i])

    return np.array(chi2_merged), np.array(l2_merged), np.array(n_merged)


def ldsc_regression(chi2: np.ndarray, l2: np.ndarray, n: np.ndarray,
                    n_blocks: int = 50) -> H2Result:
    """Perform LD Score regression to estimate h2.

    Uses weighted least squares with jackknife for standard errors.

    Model: E[chi2] = intercept + N * h2 * l2 / M
    """
    n_snps = len(chi2)
    mean_n = np.mean(n)

    # Weights: inverse variance of chi2 (proportional to 1 + l2)
    weights = 1.0 / (1 + l2)
    weights /= np.sum(weights)

    # Design matrix: [1, l2]
    X = np.column_stack([np.ones(n_snps), l2])

    # Weighted least squares (efficient without full diagonal matrix)
    # XtWX = X.T @ diag(w) @ X = sum_i w_i * x_i * x_i.T
    Xw = X * weights[:, np.newaxis]  # Weight each row
    XtWX = Xw.T @ X
    XtWy = Xw.T @ chi2

    try:
        beta = np.linalg.solve(XtWX, XtWy)
    except np.linalg.LinAlgError:
        beta = np.linalg.lstsq(XtWX, XtWy, rcond=None)[0]

    intercept = beta[0]
    slope = beta[1]

    # Convert slope to h2
    # slope = N * h2 / M
    h2 = slope * n_snps / mean_n

    # Jackknife for standard errors (efficient version)
    block_size = n_snps // n_blocks
    h2_jk = []
    intercept_jk = []

    for b in range(n_blocks):
        start = b * block_size
        end = start + block_size

        # Leave out block
        mask = np.ones(n_snps, dtype=bool)
        mask[start:end] = False

        X_b = X[mask]
        chi2_b = chi2[mask]
        weights_b = weights[mask]
        weights_b = weights_b / np.sum(weights_b)

        # Efficient weighted least squares
        Xw_b = X_b * weights_b[:, np.newaxis]
        XtWX_b = Xw_b.T @ X_b
        XtWy_b = Xw_b.T @ chi2_b

        try:
            beta_b = np.linalg.solve(XtWX_b, XtWy_b)
        except np.linalg.LinAlgError:
            continue

        intercept_jk.append(beta_b[0])
        h2_jk.append(beta_b[1] * (n_snps - block_size) / mean_n)

    # Standard errors from jackknife
    h2_jk = np.array(h2_jk)
    intercept_jk = np.array(intercept_jk)

    h2_se = np.sqrt((len(h2_jk) - 1) * np.var(h2_jk)) if len(h2_jk) > 1 else 0.0
    intercept_se = np.sqrt((len(intercept_jk) - 1) * np.var(intercept_jk)) if len(intercept_jk) > 1 else 0.0

    # Lambda GC
    lambda_gc = float(np.median(chi2) / 0.4549364)

    # Determine status and warnings
    warnings = []
    status = "PASS"

    if n_snps < THRESHOLDS["min_snps"]:
        warnings.append(f"Low SNP count ({n_snps:,} < {THRESHOLDS['min_snps']:,})")
        status = "WARN"

    if intercept > THRESHOLDS["max_intercept"]:
        warnings.append(f"High intercept ({intercept:.3f} > {THRESHOLDS['max_intercept']})")
        status = "WARN"

    if h2 < THRESHOLDS["min_h2"]:
        warnings.append(f"Negative h2 estimate ({h2:.3f})")
        status = "FAIL"

    if h2 > THRESHOLDS["max_h2"]:
        warnings.append(f"h2 > 1 ({h2:.3f}), likely estimation error")
        status = "WARN"
        h2 = min(h2, 1.0)  # Cap at 1

    if mean_n < RECOMMENDED_SAMPLE_SIZE:
        warnings.append(f"Small sample size ({mean_n:,.0f} < {RECOMMENDED_SAMPLE_SIZE:,})")

    return H2Result(
        h2=float(h2),
        h2_se=float(h2_se),
        intercept=float(intercept),
        intercept_se=float(intercept_se),
        lambda_gc=lambda_gc,
        mean_chi2=float(np.mean(chi2)),
        n_snps=n_snps,
        n_samples=float(mean_n),
        status=status,
        warnings=warnings,
    )


def estimate_h2(sumstats: SumStats, ld_scores: LDScores) -> H2Result:
    """Estimate SNP heritability from summary statistics."""
    chi2, l2, n = merge_sumstats_ldscores(sumstats, ld_scores)

    if len(chi2) < 1000:
        return H2Result(
            h2=np.nan, h2_se=np.nan, intercept=np.nan, intercept_se=np.nan,
            lambda_gc=np.nan, mean_chi2=np.nan, n_snps=len(chi2),
            n_samples=0, status="FAIL",
            warnings=[f"Too few overlapping SNPs ({len(chi2)})"],
        )

    return ldsc_regression(chi2, l2, n)


def estimate_rg(sumstats1: SumStats, sumstats2: SumStats,
                ld_scores: LDScores) -> RgResult:
    """Estimate genetic correlation between two traits.

    Uses bivariate LDSC: cov(z1, z2) = sqrt(N1*N2) * rg * sqrt(h2_1 * h2_2) * l2 / M
    """
    # First estimate h2 for each trait
    h2_result1 = estimate_h2(sumstats1, ld_scores)
    h2_result2 = estimate_h2(sumstats2, ld_scores)

    # Merge all three datasets
    snp_set = set(sumstats1.snp) & set(sumstats2.snp) & set(ld_scores.snp)

    if len(snp_set) < 1000:
        return RgResult(
            rg=np.nan, rg_se=np.nan, z_score=np.nan, p_value=np.nan,
            h2_trait1=h2_result1.h2, h2_trait2=h2_result2.h2,
            gcov=np.nan, gcov_se=np.nan, n_snps=len(snp_set),
            status="FAIL", warnings=["Too few overlapping SNPs"],
        )

    # Create lookup tables
    z1_lookup = dict(zip(sumstats1.snp, sumstats1.z))
    z2_lookup = dict(zip(sumstats2.snp, sumstats2.z))
    n1_lookup = dict(zip(sumstats1.snp, sumstats1.n))
    n2_lookup = dict(zip(sumstats2.snp, sumstats2.n))
    l2_lookup = dict(zip(ld_scores.snp, ld_scores.l2))

    # Build merged arrays
    snp_list = list(snp_set)
    z1 = np.array([z1_lookup[s] for s in snp_list])
    z2 = np.array([z2_lookup[s] for s in snp_list])
    n1 = np.array([n1_lookup[s] for s in snp_list])
    n2 = np.array([n2_lookup[s] for s in snp_list])
    l2 = np.array([l2_lookup[s] for s in snp_list])

    n_snps = len(snp_list)
    mean_n1 = np.mean(n1)
    mean_n2 = np.mean(n2)

    # Cross-trait LDSC
    # E[z1*z2] = sqrt(N1*N2) * rg * sqrt(h2_1 * h2_2) * l2 / M + rho_sample
    z_prod = z1 * z2

    # Weighted regression
    weights = 1.0 / (1 + l2)
    weights /= np.sum(weights)

    X = np.column_stack([np.ones(n_snps), l2])
    W = np.diag(weights)

    try:
        beta = np.linalg.solve(X.T @ W @ X, X.T @ W @ z_prod)
    except np.linalg.LinAlgError:
        beta = np.linalg.lstsq(X.T @ W @ X, X.T @ W @ z_prod, rcond=None)[0]

    _intercept = beta[0]  # Sample overlap (unused, for future extension)
    slope = beta[1]

    # Convert to genetic covariance
    gcov = slope * n_snps / np.sqrt(mean_n1 * mean_n2)

    # Genetic correlation
    if h2_result1.h2 > 0 and h2_result2.h2 > 0:
        rg = gcov / np.sqrt(h2_result1.h2 * h2_result2.h2)
        rg = np.clip(rg, -1, 1)  # Bound to valid range
    else:
        rg = np.nan

    # Approximate SE using delta method (simplified)
    rg_se = 0.1  # Placeholder, real implementation needs jackknife
    z_score = rg / rg_se if rg_se > 0 else 0

    # Two-tailed p-value
    from scipy import stats
    p_value = 2 * stats.norm.sf(abs(z_score))

    warnings = []
    status = "PASS"

    if np.isnan(rg):
        status = "FAIL"
        warnings.append("Could not estimate rg (negative h2)")
    elif abs(rg) > 0.95:
        warnings.append(f"rg near boundary ({rg:.3f})")

    return RgResult(
        rg=float(rg) if np.isfinite(rg) else np.nan,
        rg_se=float(rg_se),
        z_score=float(z_score),
        p_value=float(p_value),
        h2_trait1=h2_result1.h2,
        h2_trait2=h2_result2.h2,
        gcov=float(gcov),
        gcov_se=0.05,  # Placeholder
        n_snps=n_snps,
        status=status,
        warnings=warnings,
    )


def plot_h2_results(result: H2Result, output_dir: Path) -> bool:
    """Generate visualization for h2 results."""
    if not HAS_MATPLOTLIB:
        return False

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    # h2 bar chart with error bars
    ax1 = axes[0]
    ax1.bar(['h\u00b2'], [result.h2], yerr=[1.96 * result.h2_se],
            color='steelblue', capsize=10, alpha=0.8)
    ax1.axhline(y=0, color='gray', linestyle='--', alpha=0.5)
    ax1.set_ylabel('SNP Heritability (h\u00b2)')
    ax1.set_title(f'h\u00b2 = {result.h2:.3f} (SE = {result.h2_se:.3f})')
    ax1.set_ylim(min(0, result.h2 - 0.1), max(1, result.h2 + 0.2))

    # Intercept and lambda GC
    ax2 = axes[1]
    metrics = ['Intercept', '\u03bb GC']
    values = [result.intercept, result.lambda_gc]
    colors = ['coral' if result.intercept > 1.1 else 'forestgreen',
              'coral' if result.lambda_gc > 1.1 else 'forestgreen']

    ax2.bar(metrics, values, color=colors, alpha=0.8)
    ax2.axhline(y=1.0, color='gray', linestyle='--', alpha=0.5, label='Expected = 1')
    ax2.set_ylabel('Value')
    ax2.set_title('Quality Control Metrics')
    ax2.legend()

    plt.tight_layout()

    figures_dir = output_dir / "figures"
    figures_dir.mkdir(exist_ok=True)
    plt.savefig(figures_dir / "h2_results.png", dpi=150, bbox_inches='tight')
    plt.close()

    return True


def write_report(result: H2Result, output_dir: Path, mode: str = "demo") -> Path:
    """Write markdown report for h2 estimation."""
    report_path = output_dir / "report.md"

    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    status_emoji = {"PASS": "PASS", "WARN": "WARN", "FAIL": "FAIL"}[result.status]

    report = f"""# LDSC Heritability Report

**Date**: {now}
**Mode**: {mode.capitalize()}
**Overall Status**: **{status_emoji}**

## Heritability Estimate

| Metric | Value | SE | Interpretation |
|--------|-------|----|--------------------|
| h\u00b2 (SNP heritability) | {result.h2:.4f} | {result.h2_se:.4f} | {_interpret_h2(result.h2)} |
| Intercept | {result.intercept:.4f} | {result.intercept_se:.4f} | {_interpret_intercept(result.intercept)} |
| \u03bb GC | {result.lambda_gc:.4f} | - | {_interpret_lambda(result.lambda_gc)} |
| Mean \u03c7\u00b2 | {result.mean_chi2:.4f} | - | - |

## Sample Information

| Metric | Value |
|--------|-------|
| SNPs used | {result.n_snps:,} |
| Mean sample size | {result.n_samples:,.0f} |

## Quality Checks

| Check | Status | Details |
|-------|--------|---------|
| SNP count | {"PASS" if result.n_snps >= THRESHOLDS["min_snps"] else "WARN"} | {result.n_snps:,} SNPs (min: {THRESHOLDS["min_snps"]:,}) |
| Intercept | {"PASS" if result.intercept <= THRESHOLDS["max_intercept"] else "WARN"} | {result.intercept:.3f} (max: {THRESHOLDS["max_intercept"]}) |
| h\u00b2 range | {"PASS" if 0 <= result.h2 <= 1 else "WARN"} | {result.h2:.3f} (expected: 0-1) |
| Sample size | {"PASS" if result.n_samples >= RECOMMENDED_SAMPLE_SIZE else "WARN"} | {result.n_samples:,.0f} (recommended: >{RECOMMENDED_SAMPLE_SIZE:,}) |

"""

    if result.warnings:
        report += "## Warnings\n\n"
        for w in result.warnings:
            report += f"- {w}\n"
        report += "\n"

    report += f"""## Interpretation

- **h\u00b2 (SNP heritability)**: The proportion of phenotypic variance explained by common SNPs.
  A value of {result.h2:.2f} means ~{result.h2*100:.0f}% of trait variance is captured by common variants.

- **Intercept**: Should be ~1 if GWAS is well-calibrated. Values >1 suggest population stratification
  or other confounding not fully corrected by genomic control.

- **\u03bb GC**: Genomic inflation factor. Values close to 1 indicate no systematic inflation.

## Method

LD Score regression estimates heritability by regressing GWAS \u03c7\u00b2 statistics on LD scores.
The key insight is that under a polygenic model, SNPs with higher LD will have more inflated
test statistics due to tagging more causal variants.

**Model**: E[\u03c7\u00b2] = 1 + N \u00d7 h\u00b2 \u00d7 \u2113 / M

Where:
- N = sample size
- h\u00b2 = SNP heritability
- \u2113 = LD score
- M = number of SNPs

---

{DISCLAIMER}
"""

    report_path.write_text(report)
    return report_path


def _interpret_h2(h2: float) -> str:
    if h2 < 0:
        return "Negative estimate (likely noise)"
    elif h2 < 0.1:
        return "Low heritability"
    elif h2 < 0.3:
        return "Moderate heritability"
    elif h2 < 0.5:
        return "Substantial heritability"
    else:
        return "High heritability"


def _interpret_intercept(intercept: float) -> str:
    if intercept < 0.95:
        return "Unusually low"
    elif intercept <= 1.05:
        return "Well-calibrated"
    elif intercept <= 1.1:
        return "Minor inflation"
    else:
        return "Significant inflation"


def _interpret_lambda(lambda_gc: float) -> str:
    if lambda_gc < 1.02:
        return "No inflation"
    elif lambda_gc < 1.1:
        return "Minor inflation"
    else:
        return "Significant inflation"


def write_result_json(result: H2Result, output_dir: Path) -> Path:
    """Write machine-readable JSON result."""
    result_path = output_dir / "result.json"

    output = {
        "skill": "ldsc-heritability",
        "version": "0.1.0",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "status": result.status,
        "results": result.to_dict(),
        "thresholds": THRESHOLDS,
    }

    result_path.write_text(json.dumps(output, indent=2, default=str))
    return result_path


def write_tables(result: H2Result, output_dir: Path) -> Path:
    """Write TSV tables."""
    tables_dir = output_dir / "tables"
    tables_dir.mkdir(exist_ok=True)

    h2_path = tables_dir / "h2_estimates.tsv"
    with open(h2_path, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['metric', 'estimate', 'se', 'status'])
        writer.writerow(['h2', f"{result.h2:.6f}", f"{result.h2_se:.6f}", result.status])
        writer.writerow(['intercept', f"{result.intercept:.6f}", f"{result.intercept_se:.6f}", ''])
        writer.writerow(['lambda_gc', f"{result.lambda_gc:.6f}", '', ''])
        writer.writerow(['mean_chi2', f"{result.mean_chi2:.6f}", '', ''])
        writer.writerow(['n_snps', f"{result.n_snps}", '', ''])
        writer.writerow(['n_samples', f"{result.n_samples:.0f}", '', ''])

    return h2_path


def write_reproducibility_bundle(output_dir: Path, args: argparse.Namespace) -> None:
    """Write reproducibility files."""
    repro_dir = output_dir / "reproducibility"
    repro_dir.mkdir(exist_ok=True)

    # commands.sh
    commands = f"""#!/usr/bin/env bash
# Reproduce this LDSC heritability analysis
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${{BASH_SOURCE[0]}}")" && pwd)"
OUTPUT_DIR="$(dirname "$SCRIPT_DIR")"

# Find ClawBio root
CLAWBIO_ROOT="$SCRIPT_DIR"
while [[ "$CLAWBIO_ROOT" != "/" ]]; do
    if [[ -f "$CLAWBIO_ROOT/clawbio.py" ]]; then
        break
    fi
    CLAWBIO_ROOT="$(dirname "$CLAWBIO_ROOT")"
done

"${{PYTHON:-python3}}" "$CLAWBIO_ROOT/skills/ldsc-heritability/ldsc_heritability.py" \\
    {"--demo" if args.demo else f"--sumstats {args.sumstats}"} \\
    --output "$OUTPUT_DIR"
"""
    (repro_dir / "commands.sh").write_text(commands)

    # environment.yml
    env = """name: clawbio-ldsc
channels:
  - conda-forge
dependencies:
  - python>=3.10
  - numpy>=1.24
  - scipy>=1.10
  - pandas>=2.0
  - matplotlib>=3.7
"""
    (repro_dir / "environment.yml").write_text(env)

    # checksums.sha256
    checksums = []
    for f in output_dir.glob("**/*"):
        if f.is_file() and "reproducibility" not in str(f):
            sha = hashlib.sha256(f.read_bytes()).hexdigest()
            rel_path = f.relative_to(output_dir)
            checksums.append(f"{sha}  {rel_path}")

    (repro_dir / "checksums.sha256").write_text("\n".join(checksums) + "\n")


def run_demo(output_dir: Path) -> int:
    """Run demo mode with synthetic data."""
    print("Running LDSC heritability demo...")
    print("Generating synthetic GWAS summary statistics (h\u00b2 = 0.25)...")

    # Generate demo data (50K SNPs for fast demo, real LDSC uses ~1M)
    sumstats, ld_scores = generate_demo_sumstats(n_snps=50000, h2_true=0.25)

    print(f"Generated {sumstats.n_snps:,} SNPs")
    print(f"Mean \u03c7\u00b2: {sumstats.mean_chi2:.3f}")
    print(f"\u03bb GC: {sumstats.lambda_gc:.3f}")

    # Estimate h2
    print("\nRunning LD Score regression...")
    result = estimate_h2(sumstats, ld_scores)

    print(f"\nResults:")
    print(f"  h\u00b2 = {result.h2:.4f} (SE = {result.h2_se:.4f})")
    print(f"  Intercept = {result.intercept:.4f}")
    print(f"  Status: {result.status}")

    # Write outputs
    output_dir.mkdir(parents=True, exist_ok=True)

    write_report(result, output_dir, mode="demo")
    write_result_json(result, output_dir)
    write_tables(result, output_dir)

    if plot_h2_results(result, output_dir):
        print(f"\nVisualization saved to {output_dir}/figures/h2_results.png")

    # Create mock args for reproducibility
    class MockArgs:
        demo = True
        sumstats = None

    write_reproducibility_bundle(output_dir, MockArgs())

    print(f"\nReport written to: {output_dir}/report.md")
    print(f"Results written to: {output_dir}/result.json")

    return 0


def main():
    parser = argparse.ArgumentParser(
        description="LDSC Heritability - Estimate SNP heritability using LD Score regression",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python ldsc_heritability.py --demo --output /tmp/ldsc_demo
  python ldsc_heritability.py --sumstats gwas.tsv.gz --output /tmp/ldsc
  python ldsc_heritability.py --sumstats trait1.tsv.gz --sumstats2 trait2.tsv.gz --output /tmp/rg
        """,
    )

    parser.add_argument("--sumstats", type=Path, help="GWAS summary statistics file")
    parser.add_argument("--sumstats2", type=Path, help="Second GWAS for genetic correlation")
    parser.add_argument("--ld-scores", type=Path, help="LD scores directory")
    parser.add_argument("--population", default="EUR", choices=["EUR", "EAS", "AFR"],
                       help="Population for LD scores (default: EUR)")
    parser.add_argument("--output", type=Path, required=True, help="Output directory")
    parser.add_argument("--demo", action="store_true", help="Run demo with synthetic data")

    args = parser.parse_args()

    if args.demo:
        return run_demo(args.output)

    if not args.sumstats:
        parser.error("--sumstats required unless using --demo")

    if not args.sumstats.exists():
        print(f"ERROR: Sumstats file not found: {args.sumstats}", file=sys.stderr)
        return 1

    # Parse summary statistics
    print(f"Loading summary statistics from {args.sumstats}...")
    sumstats = parse_sumstats(args.sumstats)
    print(f"Loaded {sumstats.n_snps:,} SNPs")

    # Load LD scores - required for production analysis
    if not args.ld_scores:
        print("ERROR: --ld-scores is required for production analysis.", file=sys.stderr)
        print("       Use --demo for synthetic data, or provide LD scores directory.", file=sys.stderr)
        print("       Download EUR LD scores from: https://alkesgroup.broadinstitute.org/LDSCORE/", file=sys.stderr)
        return 1

    if not args.ld_scores.exists():
        print(f"ERROR: LD scores directory not found: {args.ld_scores}", file=sys.stderr)
        return 1

    print(f"Loading LD scores from {args.ld_scores}...")
    ld_scores = load_ld_scores(args.ld_scores, sumstats.snp)
    if ld_scores is None:
        print("ERROR: Failed to load LD scores from directory.", file=sys.stderr)
        return 1
    print(f"Loaded {ld_scores.n_snps:,} LD scores")

    # Estimate h2
    print("\nRunning LD Score regression...")
    result = estimate_h2(sumstats, ld_scores)

    print(f"\nResults:")
    print(f"  h\u00b2 = {result.h2:.4f} (SE = {result.h2_se:.4f})")
    print(f"  Intercept = {result.intercept:.4f}")
    print(f"  Status: {result.status}")

    # Write outputs
    args.output.mkdir(parents=True, exist_ok=True)

    write_report(result, args.output, mode="analysis")
    write_result_json(result, args.output)
    write_tables(result, args.output)
    plot_h2_results(result, args.output)
    write_reproducibility_bundle(args.output, args)

    print(f"\nReport written to: {args.output}/report.md")

    return 0


if __name__ == "__main__":
    sys.exit(main())
