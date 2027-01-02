#!/usr/bin/env python3
"""Colocalization Pipeline - Test if GWAS and eQTL share the same causal variant.

This skill implements the Approximate Bayes Factor (ABF) colocalization method,
equivalent to the coloc R package, in pure Python.

Usage:
    python colocalization.py --gwas gwas.tsv --eqtl eqtl.tsv --output /tmp/coloc
    python colocalization.py --demo --output /tmp/coloc_demo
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
from scipy import stats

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

# Default prior probabilities (from coloc R package)
DEFAULT_P1 = 1e-4   # Prior prob SNP associated with trait 1
DEFAULT_P2 = 1e-4   # Prior prob SNP associated with trait 2
DEFAULT_P12 = 1e-5  # Prior prob SNP associated with both traits

# Wakefield prior variance for effect sizes
WAKEFIELD_W = 0.04  # Prior variance of true effect size

DISCLAIMER = """
*ClawBio is a research and educational tool. It is not a medical device and
does not provide clinical diagnoses. Consult a healthcare professional before
making any medical decisions.*
"""


@dataclass
class SumStats:
    """Summary statistics for a single dataset."""
    snp: np.ndarray      # SNP identifiers
    beta: np.ndarray     # Effect sizes
    se: np.ndarray       # Standard errors
    n: np.ndarray        # Sample sizes
    maf: np.ndarray = None  # Minor allele frequencies (optional)
    gene: str = None     # Gene name (for eQTL)

    @property
    def n_snps(self) -> int:
        return len(self.snp)

    @property
    def z(self) -> np.ndarray:
        """Z-scores."""
        return self.beta / self.se

    @property
    def p(self) -> np.ndarray:
        """P-values."""
        return 2 * stats.norm.sf(np.abs(self.z))


@dataclass
class ColocResult:
    """Colocalization analysis result."""
    n_snps: int
    pp_h0: float  # No association
    pp_h1: float  # Association with trait 1 only
    pp_h2: float  # Association with trait 2 only
    pp_h3: float  # Both traits, different causal variants
    pp_h4: float  # Shared causal variant (colocalization!)

    # Additional info
    gene: str = None
    top_snp_gwas: str = None
    top_snp_eqtl: str = None
    top_snp_coloc: str = None  # SNP with highest PP.H4 contribution

    status: str = "PASS"
    interpretation: str = ""
    warnings: list = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)

    @property
    def colocalized(self) -> bool:
        """Strong evidence of colocalization."""
        return self.pp_h4 > 0.8

    @property
    def suggestive(self) -> bool:
        """Suggestive colocalization."""
        return 0.5 < self.pp_h4 <= 0.8


def parse_sumstats(path: Path, is_eqtl: bool = False) -> SumStats:
    """Parse summary statistics file.

    Args:
        path: Path to TSV/CSV file
        is_eqtl: If True, also parse GENE column

    Returns:
        SumStats object
    """
    opener = gzip.open if str(path).endswith('.gz') else open

    snps, betas, ses, ns, mafs = [], [], [], [], []
    gene = None

    with opener(path, 'rt') as f:
        header = f.readline().strip().split('\t')
        if len(header) == 1:
            header = header[0].split(',')

        header_lower = [h.lower().strip() for h in header]
        col_map = {}

        for i, h in enumerate(header_lower):
            if h in ('snp', 'rsid', 'snpid', 'variant_id'):
                col_map['snp'] = i
            elif h in ('beta', 'effect', 'b'):
                col_map['beta'] = i
            elif h in ('se', 'stderr', 'standard_error'):
                col_map['se'] = i
            elif h in ('n', 'n_samples', 'sample_size'):
                col_map['n'] = i
            elif h in ('maf', 'freq', 'eaf'):
                col_map['maf'] = i
            elif h in ('gene', 'gene_id', 'gene_name'):
                col_map['gene'] = i

        if 'snp' not in col_map:
            raise ValueError("SNP column not found")
        if 'beta' not in col_map or 'se' not in col_map:
            raise ValueError("BETA and SE columns required")

        for line in f:
            parts = line.strip().split('\t')
            if len(parts) == 1:
                parts = parts[0].split(',')

            try:
                snp = parts[col_map['snp']]
                beta = float(parts[col_map['beta']])
                se = float(parts[col_map['se']])
                n = float(parts[col_map['n']]) if 'n' in col_map else 10000.0
                maf = float(parts[col_map['maf']]) if 'maf' in col_map else 0.3

                if 'gene' in col_map and gene is None:
                    gene = parts[col_map['gene']]

                if not np.isfinite(beta) or not np.isfinite(se) or se <= 0:
                    continue

                snps.append(snp)
                betas.append(beta)
                ses.append(se)
                ns.append(n)
                mafs.append(maf)

            except (ValueError, IndexError):
                continue

    if len(snps) == 0:
        raise ValueError(f"No valid SNPs parsed from {path}")

    return SumStats(
        snp=np.array(snps),
        beta=np.array(betas),
        se=np.array(ses),
        n=np.array(ns),
        maf=np.array(mafs),
        gene=gene,
    )


def compute_abf(beta: np.ndarray, se: np.ndarray, w: float = WAKEFIELD_W) -> np.ndarray:
    """Compute Wakefield Approximate Bayes Factor for each SNP.

    ABF = sqrt(V / (V + W)) * exp(z^2 / 2 * W / (V + W))

    Where V = se^2 (variance of beta estimate) and W = prior variance.

    Args:
        beta: Effect size estimates
        se: Standard errors
        w: Prior variance of true effect size (default 0.04)

    Returns:
        Array of ABF values (log scale)
    """
    v = se ** 2  # Variance of estimate
    z = beta / se  # Z-score

    # Log ABF
    log_abf = 0.5 * (np.log(v) - np.log(v + w)) + (z ** 2 / 2) * (w / (v + w))

    return log_abf


def coloc_abf(gwas: SumStats, eqtl: SumStats,
              p1: float = DEFAULT_P1, p2: float = DEFAULT_P2,
              p12: float = DEFAULT_P12) -> ColocResult:
    """Perform colocalization analysis using ABF method.

    Tests 5 hypotheses:
    - H0: No association with either trait
    - H1: Association with trait 1 (GWAS) only
    - H2: Association with trait 2 (eQTL) only
    - H3: Association with both, different causal variants
    - H4: Association with both, shared causal variant

    Args:
        gwas: GWAS summary statistics
        eqtl: eQTL summary statistics
        p1: Prior probability SNP associated with trait 1
        p2: Prior probability SNP associated with trait 2
        p12: Prior probability SNP associated with both traits

    Returns:
        ColocResult with posterior probabilities
    """
    # Find overlapping SNPs
    snp_set = set(gwas.snp) & set(eqtl.snp)

    if len(snp_set) < 10:
        return ColocResult(
            n_snps=len(snp_set),
            pp_h0=np.nan, pp_h1=np.nan, pp_h2=np.nan,
            pp_h3=np.nan, pp_h4=np.nan,
            gene=eqtl.gene,
            status="FAIL",
            interpretation="Too few overlapping SNPs",
            warnings=["Fewer than 10 overlapping SNPs"],
        )

    # Create lookup tables
    gwas_lookup = {s: i for i, s in enumerate(gwas.snp)}
    eqtl_lookup = {s: i for i, s in enumerate(eqtl.snp)}

    snp_list = list(snp_set)
    n_snps = len(snp_list)

    # Extract matched data
    gwas_beta = np.array([gwas.beta[gwas_lookup[s]] for s in snp_list])
    gwas_se = np.array([gwas.se[gwas_lookup[s]] for s in snp_list])
    eqtl_beta = np.array([eqtl.beta[eqtl_lookup[s]] for s in snp_list])
    eqtl_se = np.array([eqtl.se[eqtl_lookup[s]] for s in snp_list])

    # Compute ABFs
    log_abf1 = compute_abf(gwas_beta, gwas_se)  # GWAS
    log_abf2 = compute_abf(eqtl_beta, eqtl_se)  # eQTL

    # Sum of ABFs (in log space, use logsumexp)
    log_sum1 = _logsumexp(log_abf1)  # Sum over all SNPs for trait 1
    log_sum2 = _logsumexp(log_abf2)  # Sum over all SNPs for trait 2
    log_sum12 = _logsumexp(log_abf1 + log_abf2)  # Sum for shared causal (diagonal)

    # Compute likelihoods for each hypothesis
    # H0: No association - likelihood is 1 (log = 0), absorbed into prior below

    # H1: Association with trait 1 only
    log_lh1 = log_sum1

    # H2: Association with trait 2 only
    log_lh2 = log_sum2

    # H3: Both traits, DIFFERENT causal variants
    # H3 likelihood = sum_{i≠j}(ABF1_i * ABF2_j)
    #               = sum_i(ABF1_i) * sum_j(ABF2_j) - sum_i(ABF1_i * ABF2_i)
    #               = exp(log_sum1 + log_sum2) - exp(log_sum12)
    # We must exclude the diagonal (same-SNP) cases
    log_lh3_all = log_sum1 + log_sum2  # All pairs including i=j
    log_lh3 = _log_diff_exp(log_lh3_all, log_sum12)  # Exclude diagonal (i=j)

    # H4: Shared causal variant (same SNP for both traits)
    log_lh4 = log_sum12

    # Prior probabilities for each hypothesis
    p0 = (1 - p1) ** n_snps * (1 - p2) ** n_snps  # No associations
    # Approximate priors (from coloc paper)
    log_prior1 = np.log(n_snps * p1)
    log_prior2 = np.log(n_snps * p2)
    # H3 prior: n*(n-1)*p1*p2 for choosing 2 different SNPs
    log_prior3 = np.log(n_snps * (n_snps - 1) * p1 * p2)
    log_prior4 = np.log(n_snps * p12)

    # Posterior probabilities (unnormalized log scale)
    log_post = np.array([
        np.log(p0),                    # H0
        log_prior1 + log_lh1,          # H1
        log_prior2 + log_lh2,          # H2
        log_prior3 + log_lh3,          # H3
        log_prior4 + log_lh4,          # H4
    ])

    # Normalize to get posterior probabilities
    log_sum_post = _logsumexp(log_post)
    pp = np.exp(log_post - log_sum_post)

    pp_h0, pp_h1, pp_h2, pp_h3, pp_h4 = pp

    # Find top SNPs
    top_gwas_idx = np.argmin(2 * stats.norm.sf(np.abs(gwas_beta / gwas_se)))
    top_eqtl_idx = np.argmin(2 * stats.norm.sf(np.abs(eqtl_beta / eqtl_se)))
    top_coloc_idx = np.argmax(log_abf1 + log_abf2)

    # Interpret results
    if pp_h4 > 0.8:
        interpretation = "Strong evidence of colocalization - GWAS and eQTL share the same causal variant"
        status = "PASS"
    elif pp_h4 > 0.5:
        interpretation = "Suggestive colocalization - consider increasing sample size"
        status = "WARN"
    elif pp_h3 > 0.5:
        interpretation = "Evidence against colocalization - distinct causal variants"
        status = "PASS"
    else:
        interpretation = "Inconclusive - insufficient power to distinguish hypotheses"
        status = "WARN"

    warnings = []
    if n_snps < 100:
        warnings.append(f"Low SNP count ({n_snps}) may reduce power")
    if pp_h0 > 0.5:
        warnings.append("High PP.H0 suggests weak associations in both datasets")

    return ColocResult(
        n_snps=n_snps,
        pp_h0=float(pp_h0),
        pp_h1=float(pp_h1),
        pp_h2=float(pp_h2),
        pp_h3=float(pp_h3),
        pp_h4=float(pp_h4),
        gene=eqtl.gene,
        top_snp_gwas=snp_list[top_gwas_idx],
        top_snp_eqtl=snp_list[top_eqtl_idx],
        top_snp_coloc=snp_list[top_coloc_idx],
        status=status,
        interpretation=interpretation,
        warnings=warnings,
    )


def _logsumexp(x: np.ndarray) -> float:
    """Compute log(sum(exp(x))) in a numerically stable way."""
    max_x = np.max(x)
    return max_x + np.log(np.sum(np.exp(x - max_x)))


def _log_diff_exp(a: float, b: float) -> float:
    """Compute log(exp(a) - exp(b)) in a numerically stable way.

    Requires a > b (i.e., exp(a) > exp(b)).
    Uses: log(exp(a) - exp(b)) = a + log(1 - exp(b - a))
    """
    if a <= b:
        # Return -inf if difference is non-positive
        return -np.inf
    return a + np.log1p(-np.exp(b - a))


def generate_demo_data(n_snps: int = 200, colocalized: bool = True,
                       seed: int = 42) -> tuple[SumStats, SumStats]:
    """Generate synthetic GWAS and eQTL data for demo.

    Args:
        n_snps: Number of SNPs in region
        colocalized: If True, generate data with shared causal variant
        seed: Random seed

    Returns:
        Tuple of (GWAS SumStats, eQTL SumStats)
    """
    rng = np.random.default_rng(seed)

    snps = [f"rs{1000000 + i}" for i in range(n_snps)]
    n_gwas = 50000
    n_eqtl = 500

    # True effect SNP
    causal_idx = n_snps // 2

    # Generate GWAS effects
    gwas_beta = rng.normal(0, 0.01, n_snps)
    gwas_beta[causal_idx] = 0.15  # True causal effect
    gwas_se = np.full(n_snps, 0.02)
    gwas_se[causal_idx] = 0.025

    # Generate eQTL effects
    eqtl_beta = rng.normal(0, 0.05, n_snps)
    if colocalized:
        # Same causal SNP
        eqtl_beta[causal_idx] = 0.5
    else:
        # Different causal SNP
        other_causal = causal_idx + 10
        eqtl_beta[other_causal] = 0.5
    eqtl_se = np.full(n_snps, 0.1)

    gwas = SumStats(
        snp=np.array(snps),
        beta=gwas_beta,
        se=gwas_se,
        n=np.full(n_snps, n_gwas),
        gene=None,
    )

    eqtl = SumStats(
        snp=np.array(snps),
        beta=eqtl_beta,
        se=eqtl_se,
        n=np.full(n_snps, n_eqtl),
        gene="ENSG00000123456 (TEST_GENE)",
    )

    return gwas, eqtl


def plot_coloc_results(result: ColocResult, gwas: SumStats, eqtl: SumStats,
                       output_dir: Path) -> bool:
    """Generate visualization for colocalization results."""
    if not HAS_MATPLOTLIB:
        return False

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    # Posterior probability barplot
    ax1 = axes[0]
    hypotheses = ['H0\n(none)', 'H1\n(GWAS)', 'H2\n(eQTL)', 'H3\n(both,\ndiff)', 'H4\n(coloc)']
    pps = [result.pp_h0, result.pp_h1, result.pp_h2, result.pp_h3, result.pp_h4]
    colors = ['gray', 'steelblue', 'coral', 'gold', 'forestgreen']

    bars = ax1.bar(hypotheses, pps, color=colors, alpha=0.8, edgecolor='black')
    ax1.axhline(y=0.8, color='red', linestyle='--', alpha=0.5, label='PP > 0.8 threshold')
    ax1.set_ylabel('Posterior Probability')
    ax1.set_title(f'Colocalization Analysis\n{result.gene or ""}')
    ax1.set_ylim(0, 1)
    ax1.legend()

    # Add value labels on bars
    for bar, pp in zip(bars, pps):
        height = bar.get_height()
        ax1.annotate(f'{pp:.2f}',
                    xy=(bar.get_x() + bar.get_width() / 2, height),
                    xytext=(0, 3), textcoords="offset points",
                    ha='center', va='bottom', fontsize=9)

    # Regional association plot
    ax2 = axes[1]

    # Find common SNPs
    snp_set = set(gwas.snp) & set(eqtl.snp)
    gwas_lookup = {s: i for i, s in enumerate(gwas.snp)}
    eqtl_lookup = {s: i for i, s in enumerate(eqtl.snp)}

    positions = np.arange(len(snp_set))
    snp_list = list(snp_set)

    gwas_logp = -np.log10([2 * stats.norm.sf(abs(gwas.beta[gwas_lookup[s]] / gwas.se[gwas_lookup[s]])) for s in snp_list])
    eqtl_logp = -np.log10([2 * stats.norm.sf(abs(eqtl.beta[eqtl_lookup[s]] / eqtl.se[eqtl_lookup[s]])) for s in snp_list])

    ax2.scatter(positions, gwas_logp, alpha=0.6, label='GWAS', c='steelblue', s=20)
    ax2.scatter(positions, -eqtl_logp, alpha=0.6, label='eQTL', c='coral', s=20)
    ax2.axhline(y=0, color='black', linewidth=0.5)
    ax2.axhline(y=-np.log10(5e-8), color='steelblue', linestyle='--', alpha=0.5)
    ax2.axhline(y=np.log10(5e-8), color='coral', linestyle='--', alpha=0.5)

    ax2.set_xlabel('SNP index')
    ax2.set_ylabel('-log10(P) GWAS | log10(P) eQTL')
    ax2.set_title('Regional Association')
    ax2.legend()

    plt.tight_layout()

    figures_dir = output_dir / "figures"
    figures_dir.mkdir(exist_ok=True)
    plt.savefig(figures_dir / "coloc_results.png", dpi=150, bbox_inches='tight')
    plt.close()

    return True


def write_report(result: ColocResult, output_dir: Path, mode: str = "demo",
                 p1: float = DEFAULT_P1, p2: float = DEFAULT_P2,
                 p12: float = DEFAULT_P12) -> Path:
    """Write markdown report for colocalization analysis."""
    report_path = output_dir / "report.md"

    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    status_emoji = {"PASS": "PASS", "WARN": "WARN", "FAIL": "FAIL"}[result.status]

    coloc_verdict = "YES" if result.colocalized else ("SUGGESTIVE" if result.suggestive else "NO")

    report = f"""# Colocalization Report

**Date**: {now}
**Mode**: {mode.capitalize()}
**Gene**: {result.gene or "N/A"}
**Overall Status**: **{status_emoji}**

## Summary

**Colocalization**: **{coloc_verdict}** (PP.H4 = {result.pp_h4:.3f})

{result.interpretation}

## Posterior Probabilities

| Hypothesis | Description | PP |
|------------|-------------|----|
| H0 | No association | {result.pp_h0:.4f} |
| H1 | GWAS only | {result.pp_h1:.4f} |
| H2 | eQTL only | {result.pp_h2:.4f} |
| H3 | Both, different variants | {result.pp_h3:.4f} |
| **H4** | **Shared causal variant** | **{result.pp_h4:.4f}** |

## Top SNPs

| Dataset | Top SNP |
|---------|---------|
| GWAS | {result.top_snp_gwas or "N/A"} |
| eQTL | {result.top_snp_eqtl or "N/A"} |
| Coloc (H4) | {result.top_snp_coloc or "N/A"} |

## Analysis Details

| Metric | Value |
|--------|-------|
| Overlapping SNPs | {result.n_snps:,} |
| Prior p1 (GWAS) | {p1:.0e} |
| Prior p2 (eQTL) | {p2:.0e} |
| Prior p12 (shared) | {p12:.0e} |

"""

    if result.warnings:
        report += "## Warnings\n\n"
        for w in result.warnings:
            report += f"- {w}\n"
        report += "\n"

    report += f"""## Interpretation Guide

- **PP.H4 > 0.8**: Strong evidence of colocalization. The GWAS and eQTL signals
  are likely driven by the same causal variant.

- **PP.H3 > 0.5**: Evidence against colocalization. The two signals are likely
  caused by different variants in the region.

- **PP.H0 high**: Both signals are weak. Consider whether signals are genome-wide
  significant before interpreting.

## Method

The Approximate Bayes Factor (ABF) method computes posterior probabilities for
five hypotheses about the relationship between GWAS and eQTL signals:

1. Compute Wakefield ABF for each SNP in both datasets
2. Sum ABFs across all SNPs for each hypothesis
3. Apply prior probabilities
4. Normalize to posterior probabilities

**Reference**: Giambartolomei et al. (2014) PLOS Genetics

---

{DISCLAIMER}
"""

    report_path.write_text(report)
    return report_path


def write_result_json(result: ColocResult, output_dir: Path,
                      p1: float, p2: float, p12: float) -> Path:
    """Write machine-readable JSON result."""
    result_path = output_dir / "result.json"

    output = {
        "skill": "colocalization-pipeline",
        "version": "0.1.0",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "status": result.status,
        "colocalized": result.colocalized,
        "results": result.to_dict(),
        "priors": {"p1": p1, "p2": p2, "p12": p12},
    }

    result_path.write_text(json.dumps(output, indent=2, default=str))
    return result_path


def write_tables(result: ColocResult, output_dir: Path) -> Path:
    """Write TSV tables."""
    tables_dir = output_dir / "tables"
    tables_dir.mkdir(exist_ok=True)

    coloc_path = tables_dir / "coloc_results.tsv"
    with open(coloc_path, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['gene', 'n_snps', 'PP.H0', 'PP.H1', 'PP.H2', 'PP.H3', 'PP.H4', 'status'])
        writer.writerow([
            result.gene or "NA",
            result.n_snps,
            f"{result.pp_h0:.6f}",
            f"{result.pp_h1:.6f}",
            f"{result.pp_h2:.6f}",
            f"{result.pp_h3:.6f}",
            f"{result.pp_h4:.6f}",
            result.status,
        ])

    return coloc_path


def write_reproducibility_bundle(output_dir: Path, args: argparse.Namespace) -> None:
    """Write reproducibility files."""
    repro_dir = output_dir / "reproducibility"
    repro_dir.mkdir(exist_ok=True)

    commands = f"""#!/usr/bin/env bash
# Reproduce this colocalization analysis
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${{BASH_SOURCE[0]}}")" && pwd)"
OUTPUT_DIR="$(dirname "$SCRIPT_DIR")"

CLAWBIO_ROOT="$SCRIPT_DIR"
while [[ "$CLAWBIO_ROOT" != "/" ]]; do
    if [[ -f "$CLAWBIO_ROOT/clawbio.py" ]]; then
        break
    fi
    CLAWBIO_ROOT="$(dirname "$CLAWBIO_ROOT")"
done

"${{PYTHON:-python3}}" "$CLAWBIO_ROOT/skills/colocalization-pipeline/colocalization.py" \\
    {"--demo" if args.demo else f"--gwas {args.gwas} --eqtl {args.eqtl}"} \\
    --output "$OUTPUT_DIR"
"""
    (repro_dir / "commands.sh").write_text(commands)

    env = """name: clawbio-coloc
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

    checksums = []
    for f in output_dir.glob("**/*"):
        if f.is_file() and "reproducibility" not in str(f):
            sha = hashlib.sha256(f.read_bytes()).hexdigest()
            rel_path = f.relative_to(output_dir)
            checksums.append(f"{sha}  {rel_path}")

    (repro_dir / "checksums.sha256").write_text("\n".join(checksums) + "\n")


def run_demo(output_dir: Path) -> int:
    """Run demo mode with synthetic data."""
    print("Running colocalization demo...")
    print("Generating synthetic GWAS and eQTL data (colocalized scenario)...\n")

    gwas, eqtl = generate_demo_data(n_snps=200, colocalized=True)

    print(f"GWAS: {gwas.n_snps} SNPs, N={int(gwas.n[0]):,}")
    print(f"eQTL: {eqtl.n_snps} SNPs, N={int(eqtl.n[0]):,}, Gene={eqtl.gene}")

    print("\nRunning colocalization analysis...")
    result = coloc_abf(gwas, eqtl)

    print(f"\nResults:")
    print(f"  PP.H0 (none)      = {result.pp_h0:.4f}")
    print(f"  PP.H1 (GWAS only) = {result.pp_h1:.4f}")
    print(f"  PP.H2 (eQTL only) = {result.pp_h2:.4f}")
    print(f"  PP.H3 (both diff) = {result.pp_h3:.4f}")
    print(f"  PP.H4 (coloc)     = {result.pp_h4:.4f}")
    print(f"\n  Colocalized: {'YES' if result.colocalized else 'NO'}")
    print(f"  Status: {result.status}")

    output_dir.mkdir(parents=True, exist_ok=True)

    write_report(result, output_dir, mode="demo")
    write_result_json(result, output_dir, DEFAULT_P1, DEFAULT_P2, DEFAULT_P12)
    write_tables(result, output_dir)

    if plot_coloc_results(result, gwas, eqtl, output_dir):
        print(f"\nVisualization saved to {output_dir}/figures/coloc_results.png")

    class MockArgs:
        demo = True
        gwas = None
        eqtl = None

    write_reproducibility_bundle(output_dir, MockArgs())

    print(f"\nReport written to: {output_dir}/report.md")
    print(f"Results written to: {output_dir}/result.json")

    return 0


def main():
    parser = argparse.ArgumentParser(
        description="Colocalization Pipeline - Test if GWAS and eQTL share causal variant",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python colocalization.py --demo --output /tmp/coloc_demo
  python colocalization.py --gwas gwas.tsv.gz --eqtl eqtl.tsv.gz --output /tmp/coloc
        """,
    )

    parser.add_argument("--gwas", type=Path, help="GWAS summary statistics file")
    parser.add_argument("--eqtl", type=Path, help="eQTL summary statistics file")
    parser.add_argument("--output", type=Path, required=True, help="Output directory")
    parser.add_argument("--p1", type=float, default=DEFAULT_P1,
                       help=f"Prior prob SNP assoc with GWAS (default: {DEFAULT_P1})")
    parser.add_argument("--p2", type=float, default=DEFAULT_P2,
                       help=f"Prior prob SNP assoc with eQTL (default: {DEFAULT_P2})")
    parser.add_argument("--p12", type=float, default=DEFAULT_P12,
                       help=f"Prior prob SNP assoc with both (default: {DEFAULT_P12})")
    parser.add_argument("--demo", action="store_true", help="Run demo with synthetic data")

    args = parser.parse_args()

    if args.demo:
        return run_demo(args.output)

    if not args.gwas or not args.eqtl:
        parser.error("--gwas and --eqtl required unless using --demo")

    if not args.gwas.exists():
        print(f"ERROR: GWAS file not found: {args.gwas}", file=sys.stderr)
        return 1

    if not args.eqtl.exists():
        print(f"ERROR: eQTL file not found: {args.eqtl}", file=sys.stderr)
        return 1

    print(f"Loading GWAS from {args.gwas}...")
    gwas = parse_sumstats(args.gwas)
    print(f"Loaded {gwas.n_snps:,} SNPs")

    print(f"Loading eQTL from {args.eqtl}...")
    eqtl = parse_sumstats(args.eqtl, is_eqtl=True)
    print(f"Loaded {eqtl.n_snps:,} SNPs for gene {eqtl.gene}")

    print("\nRunning colocalization analysis...")
    result = coloc_abf(gwas, eqtl, p1=args.p1, p2=args.p2, p12=args.p12)

    print(f"\nResults:")
    print(f"  PP.H4 (colocalization) = {result.pp_h4:.4f}")
    print(f"  Colocalized: {'YES' if result.colocalized else 'NO'}")
    print(f"  Status: {result.status}")

    args.output.mkdir(parents=True, exist_ok=True)

    write_report(result, args.output, mode="analysis", p1=args.p1, p2=args.p2, p12=args.p12)
    write_result_json(result, args.output, args.p1, args.p2, args.p12)
    write_tables(result, args.output)
    plot_coloc_results(result, gwas, eqtl, args.output)
    write_reproducibility_bundle(args.output, args)

    print(f"\nReport written to: {args.output}/report.md")

    return 0


if __name__ == "__main__":
    sys.exit(main())
