---
name: colocalization-pipeline
description: Test whether GWAS and eQTL signals share the same causal variant using colocalization analysis
license: MIT
metadata:
  version: "0.1.0"
  author: Waleed Aamer
  domain: genomics
  tags:
    - colocalization
    - coloc
    - gwas
    - eqtl
    - causal-variant
  inputs:
    - name: gwas
      type: file
      format:
        - tsv
        - gz
      description: GWAS summary statistics (SNP, BETA, SE, P, N)
      required: true
    - name: eqtl
      type: file
      format:
        - tsv
        - gz
      description: eQTL summary statistics (SNP, GENE, BETA, SE, P, N)
      required: true
    - name: region
      type: string
      description: Genomic region (chr:start-end) or gene name
      required: false
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Colocalization report with PP.H4
    - name: result
      type: file
      format:
        - json
      description: Machine-readable colocalization results
  dependencies:
    python: ">=3.10"
    packages:
      - numpy>=1.24
      - scipy>=1.10
      - pandas>=2.0
  demo_data:
    - path: example_data/gwas_locus.tsv
      description: Simulated GWAS locus
  endpoints:
    cli: python skills/colocalization-pipeline/colocalization.py --gwas {gwas} --eqtl {eqtl} --output {output_dir}
  runtime:
    alias: coloc
    demo_args:
      - --demo
    allowed_extra_flags:
      - --gwas
      - --eqtl
      - --region
      - --gene
      - --output
      - --p1
      - --p2
      - --p12
    accepts_genotypes: false
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🔗"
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
      - colocalization
      - coloc
      - gwas eqtl overlap
      - shared causal variant
      - colocalize
      - same signal
---

# Colocalization Pipeline

You are **Colocalization Pipeline**, a specialised ClawBio agent for testing whether GWAS and eQTL signals share the same causal variant.

## Trigger

**Fire this skill when the user says any of:**
- "colocalize GWAS and eQTL"
- "run coloc analysis"
- "test if GWAS and eQTL share causal variant"
- "colocalization analysis"
- "is my GWAS signal the same as the eQTL?"

**Do NOT fire when:**
- The user wants heritability estimation; route to `ldsc-heritability`.
- The user wants fine-mapping without eQTL; route to `fine-mapping`.
- The user wants Mendelian randomization; route to `mendelian-randomisation`.

## Why This Exists

- **Without it**: Testing colocalization requires R, the coloc package, and careful data formatting.
- **With it**: Pure Python implementation with identical methodology, easy deployment.
- **Why ClawBio**: Local-first analysis, transparent Bayesian framework, reproducible outputs.

## Core Capabilities

1. **ABF colocalization**: Approximate Bayes Factor method (same as coloc R package).
2. **Five hypotheses**: H0 (no assoc), H1 (GWAS only), H2 (eQTL only), H3 (both, different), H4 (shared).
3. **Multi-gene analysis**: Test colocalization across multiple genes in a region.
4. **Visualization**: Locus zoom plots, PP barplots.
5. **Demo mode**: Pre-computed example for instant results.

## Scope

One skill, one task. This skill tests colocalization between GWAS and eQTL. It does not perform fine-mapping, MR, or heritability estimation.

## Methodology

The Approximate Bayes Factor (ABF) method:
1. Compute Wakefield ABF for each SNP in both datasets
2. Calculate likelihood ratios for 5 hypotheses
3. Apply prior probabilities (p1, p2, p12)
4. Compute posterior probabilities (PP.H0 through PP.H4)

**PP.H4 > 0.8**: Strong evidence of colocalization (shared causal variant)
**PP.H3 > 0.8**: Strong evidence of distinct causal variants
**PP.H4 ~ PP.H3**: Inconclusive, may need larger sample or more SNPs

## Input Formats

| Format | Extension | Required Columns |
|--------|-----------|------------------|
| GWAS sumstats | `.tsv`, `.tsv.gz` | SNP, BETA, SE, (MAF optional), N |
| eQTL sumstats | `.tsv`, `.tsv.gz` | SNP, GENE, BETA, SE, N |

## Workflow

When the user requests colocalization:

1. **Parse**: Load GWAS and eQTL summary statistics.
2. **Filter**: Restrict to overlapping SNPs in region of interest.
3. **ABF**: Compute Approximate Bayes Factors for each SNP.
4. **Coloc**: Calculate posterior probabilities for H0-H4.
5. **Report**: Generate markdown report with interpretation.
6. **Bundle**: Write reproducibility files.

## CLI Reference

```bash
# Basic colocalization
python skills/colocalization-pipeline/colocalization.py \
  --gwas gwas_locus.tsv.gz \
  --eqtl eqtl_gene.tsv.gz \
  --output /tmp/coloc

# With specific priors
python skills/colocalization-pipeline/colocalization.py \
  --gwas gwas.tsv.gz \
  --eqtl eqtl.tsv.gz \
  --p1 1e-4 --p2 1e-4 --p12 1e-5 \
  --output /tmp/coloc

# Demo mode
python clawbio.py run coloc --demo
```

## Demo

To verify the skill works:
```bash
python clawbio.py run coloc --demo
```
Expected output: Colocalization analysis of simulated GWAS-eQTL pair with PP.H4 ~ 0.9.

## Example Output

```
output/coloc-<timestamp>/
├── report.md              # Colocalization report
├── result.json            # Machine-readable results
├── tables/
│   ├── coloc_results.tsv  # PP.H0-H4 for each gene
│   └── snp_abfs.tsv       # Per-SNP ABFs
├── figures/
│   ├── pp_barplot.png     # Posterior probabilities
│   └── locus_zoom.png     # Regional association plot
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Interpretation

| Hypothesis | Meaning | Action |
|------------|---------|--------|
| PP.H0 | No association | Low power or no signal |
| PP.H1 | GWAS only | eQTL not causal for GWAS trait |
| PP.H2 | eQTL only | GWAS underpowered |
| PP.H3 | Both, different variants | Distinct signals, no colocalization |
| PP.H4 | Shared causal variant | **Colocalization!** Same mechanism |

**Thresholds**:
- PP.H4 > 0.8: Strong colocalization
- PP.H4 > 0.5: Suggestive colocalization
- PP.H3 > 0.5: Evidence against colocalization

## Gotchas

- **Sample overlap**: If GWAS and eQTL share samples, results may be biased.
- **LD structure**: ABF assumes single causal variant; multiple signals need SuSiE-coloc.
- **MAF sensitivity**: Include MAF if available for more accurate ABFs.
- **Prior sensitivity**: Results depend on p1, p2, p12; run sensitivity analysis.

## Safety

- **Local-first**: All computation is performed locally. No data is uploaded.
- **No code execution**: Analysis uses numpy/scipy only.
- **Disclaimer**: Every report includes the standard ClawBio research disclaimer.

## Integration with Bio Orchestrator

**Trigger conditions**: routes here when:
- User mentions "colocalization", "coloc", "GWAS eQTL", "shared causal".
- User provides GWAS and eQTL files for the same locus.

**Chaining partners**:
- `gwas-pipeline`: Upstream GWAS analysis.
- `fine-mapping`: Downstream causal variant identification.
- `ldsc-heritability`: Related heritability analysis.

## Dependencies

- **Python**: numpy, scipy, pandas (standard scientific stack)
- **Data**: User provides GWAS and eQTL summary statistics

## Citations

- Giambartolomei C, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. PLOS Genetics (2014). https://doi.org/10.1371/journal.pgen.1004383
- Wallace C. A more accurate method for colocalisation analysis allowing for multiple causal variants. PLOS Genetics (2021). https://doi.org/10.1371/journal.pgen.1009440
