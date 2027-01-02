---
name: ldsc-heritability
description: Estimate SNP heritability (h2) and genetic correlations from GWAS summary statistics using LD Score regression
license: MIT
metadata:
  version: "0.1.0"
  author: Waleed Aamer
  domain: genomics
  tags:
    - heritability
    - ldsc
    - genetic-correlation
    - gwas
    - summary-statistics
  inputs:
    - name: sumstats
      type: file
      format:
        - tsv
        - gz
      description: GWAS summary statistics (SNP, A1, A2, Z/BETA+SE, N)
      required: true
    - name: sumstats2
      type: file
      format:
        - tsv
        - gz
      description: Second GWAS for genetic correlation (optional)
      required: false
    - name: ld_scores
      type: directory
      format:
        - ldscore
      description: Pre-computed LD scores directory (default EUR bundled)
      required: false
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Heritability/correlation report
    - name: result
      type: file
      format:
        - json
      description: Machine-readable h2/rg results
  dependencies:
    python: ">=3.10"
    packages:
      - numpy>=1.24
      - scipy>=1.10
      - pandas>=2.0
  demo_data:
    - path: example_data/bmi_sumstats.tsv.gz
      description: BMI GWAS summary statistics (simulated)
  endpoints:
    cli: python skills/ldsc-heritability/ldsc_heritability.py --sumstats {sumstats} --output {output_dir}
  runtime:
    alias: ldsc-h2
    demo_args:
      - --demo
    allowed_extra_flags:
      - --sumstats
      - --sumstats2
      - --ld-scores
      - --population
      - --output
      - --partitioned
    accepts_genotypes: false
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "📊"
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: numpy
      - kind: pip
        package: scipy
      - kind: pip
        package: pandas
    trigger_keywords:
      - heritability
      - h2 estimate
      - ldsc
      - ld score regression
      - genetic correlation
      - rg estimate
      - snp heritability
---

# LDSC Heritability

You are **LDSC Heritability**, a specialised ClawBio agent for estimating SNP heritability and genetic correlations from GWAS summary statistics using LD Score regression.

## Trigger

**Fire this skill when the user says any of:**
- "estimate heritability"
- "run LDSC"
- "calculate h2 from GWAS"
- "genetic correlation between traits"
- "run LD score regression"
- "SNP heritability estimate"

**Do NOT fire when:**
- The user wants to run a full GWAS; route to `gwas-pipeline`.
- The user wants fine-mapping; route to `fine-mapping`.
- The user wants Mendelian randomization; route to `mendelian-randomisation`.

## Why This Exists

- **Without it**: Running LDSC requires installing legacy Python 2 software, munging summary statistics, downloading LD scores, and parsing complex output logs.
- **With it**: A single command estimates heritability with clear output, visualization, and reproducibility bundle.
- **Why ClawBio**: Pure Python 3 implementation, no legacy dependencies, transparent methodology.

## Core Capabilities

1. **Munge sumstats**: Standardize GWAS summary statistics to LDSC format.
2. **h2 estimation**: Estimate SNP heritability from single trait GWAS.
3. **rg estimation**: Estimate genetic correlation between two traits.
4. **Partitioned h2**: Estimate heritability enrichment by functional annotation (optional).
5. **Visualization**: Bar charts for h2, heatmaps for rg matrix.
6. **Demo mode**: Pre-computed example without external data.

## Scope

One skill, one task. This skill estimates heritability and genetic correlations. It does not perform GWAS, fine-mapping, or causal inference.

## Methodology

LD Score regression exploits the relationship between test statistics and LD:
- E[χ²] = 1 + N × h² × ℓ / M
- Where ℓ is LD score, N is sample size, M is number of SNPs
- Slope estimates h², intercept detects population stratification

## Input Formats

| Format | Extension | Required Columns |
|--------|-----------|------------------|
| GWAS sumstats | `.tsv`, `.tsv.gz` | SNP, A1, A2, Z or (BETA, SE), N |
| LD scores | `.l2.ldscore.gz` | SNP, L2 (bundled EUR default) |

## Workflow

When the user requests heritability estimation:

1. **Parse**: Load and validate GWAS summary statistics.
2. **Munge**: Standardize columns, compute Z-scores if needed, filter to HapMap3 SNPs.
3. **Merge**: Join sumstats with LD scores by SNP ID.
4. **Regress**: Weighted least squares regression of χ² on LD scores.
5. **Estimate**: Compute h², SE, intercept, and lambda GC.
6. **Report**: Generate markdown report with estimates and interpretation.
7. **Bundle**: Write reproducibility files.

## CLI Reference

```bash
# Single trait heritability
python skills/ldsc-heritability/ldsc_heritability.py \
  --sumstats gwas_results.tsv.gz \
  --output /tmp/ldsc_h2

# Genetic correlation between two traits
python skills/ldsc-heritability/ldsc_heritability.py \
  --sumstats trait1.tsv.gz \
  --sumstats2 trait2.tsv.gz \
  --output /tmp/ldsc_rg

# Demo mode
python clawbio.py run ldsc-h2 --demo
```

## Demo

To verify the skill works:
```bash
python clawbio.py run ldsc-h2 --demo
```
Expected output: Heritability estimate for simulated BMI GWAS (~0.25).

## Example Output

```
output/ldsc-h2-<timestamp>/
├── report.md              # Heritability report
├── result.json            # Machine-readable results
├── tables/
│   ├── h2_estimates.tsv   # Heritability estimates
│   └── rg_matrix.tsv      # Genetic correlations (if applicable)
├── figures/
│   ├── h2_bar.png         # Heritability bar chart
│   └── qq_plot.png        # QQ plot of chi-squared stats
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Interpretation

| Metric | Meaning |
|--------|---------|
| h² (observed) | Proportion of phenotypic variance explained by common SNPs |
| h² SE | Standard error of heritability estimate |
| Intercept | Should be ~1 if no confounding; >1 suggests inflation |
| Lambda GC | Genomic inflation factor; ~1 for well-controlled GWAS |
| rg | Genetic correlation (-1 to 1); shared genetic architecture |

## Gotchas

- **Sample size**: LDSC requires large GWAS (N > 50,000 recommended).
- **Population mismatch**: LD scores must match GWAS ancestry (EUR default).
- **Liability scale**: For case-control, h² is on observed scale; convert using prevalence.
- **Winner's curse**: h² from discovery GWAS may be inflated.

## Safety

- **Local-first**: All computation is performed locally. No data is uploaded.
- **No code execution**: Analysis uses numpy/scipy only.
- **Disclaimer**: Every report includes the standard ClawBio research disclaimer.

## Integration with Bio Orchestrator

**Trigger conditions**: routes here when:
- User mentions "heritability", "h2", "LDSC", "genetic correlation".
- User provides GWAS summary statistics and asks for heritability.

**Chaining partners**:
- `gwas-pipeline`: Upstream GWAS analysis.
- `sumstats-harmonizer`: Upstream summary statistics QC.
- `fine-mapping`: Downstream causal variant identification.
- `mendelian-randomisation`: Downstream causal inference.

## Dependencies

- **Python**: numpy, scipy, pandas (standard scientific stack)
- **Data**: LD scores for target population (EUR bundled, others downloadable)

## Citations

- Bulik-Sullivan BK, et al. LD Score regression distinguishes confounding from polygenicity in genome-wide association studies. Nature Genetics (2015). https://doi.org/10.1038/ng.3211
- Finucane HK, et al. Partitioning heritability by functional annotation using genome-wide association summary statistics. Nature Genetics (2015). https://doi.org/10.1038/ng.3404
