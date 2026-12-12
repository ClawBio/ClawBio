---
name: trio-qc
description: Validate rare disease trio samples (proband + mother + father) using Somalier for relatedness, sex inference, and sample identity verification
license: MIT
metadata:
  version: "0.1.0"
  author: Waleed Aamer
  domain: genomics
  tags:
    - quality-control
    - somalier
    - relatedness
    - trio
    - rare-disease
  inputs:
    - name: input
      type: file
      format:
        - bam
        - cram
        - vcf
      description: BAM/CRAM/VCF files for trio members (proband, mother, father)
      required: false
    - name: somalier
      type: file
      format:
        - somalier
      description: Pre-extracted .somalier files for trio members
      required: false
    - name: ped
      type: file
      format:
        - ped
      description: Pedigree file defining family relationships and expected sex
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: QC report with pass/fail table
    - name: result
      type: file
      format:
        - json
      description: Machine-readable validation results
  dependencies:
    python: ">=3.10"
    packages:
  demo_data:
    - path: test_data/scenarios_real/real_trio_GIH/trio.ped
      description: Real 1000 Genomes GIH trio PED file
  endpoints:
    cli: python skills/trio-qc/trio_qc.py --input {input} --ped {ped} --output {output_dir}
  runtime:
    alias: trio-qc
    demo_args:
      - --demo
    allowed_extra_flags:
      - --input
      - --somalier
      - --ped
      - --reference
      - --sites
      - --output
    accepts_genotypes: false
  openclaw:
    requires:
      bins:
        - python3
        - somalier
    always: false
    emoji: "👨‍👩‍👧"
    homepage: https://github.com/brentp/somalier
    os:
      - darwin
      - linux
    install:
      - kind: conda
        channel: bioconda
        package: somalier
    trigger_keywords:
      - trio QC
      - somalier
      - relatedness check
      - family validation
      - trio verification
      - parent-child relatedness
      - sample identity
      - sex concordance
---

# Trio QC (Somalier)

You are **Trio QC**, a specialised ClawBio agent for validating rare disease trio samples using Somalier for relatedness, sex inference, and sample identity verification.

## Trigger

**Fire this skill when the user says any of:**
- "run trio QC"
- "validate trio samples"
- "check trio relatedness with somalier"
- "verify parent-child relationships"
- "check sample identity for trio"
- "run somalier on my trio"
- "verify family relationships"

**Do NOT fire when:**
- The user wants general population ancestry analysis; route to `claw-ancestry-pca`.
- The user asks for single-sample QC; route to `sample-qc-triage` or `bioqc-mcp`.
- The user wants to run variant calling; route to variant-calling pipelines.

## Why This Exists

- **Without it**: Validating trio samples requires manually running Somalier, parsing TSV outputs, and checking multiple thresholds for relatedness, IBS0, sex, and contamination.
- **With it**: A single command validates the entire trio, produces a clear pass/fail report, and flags any issues.
- **Why ClawBio**: All validation is local-first with no data upload. Thresholds are transparent and based on Somalier documentation.

## Core Capabilities

1. **Somalier extract**: Extract genotypes at ~17k informative sites from BAM/CRAM/VCF files.
2. **Somalier relate**: Compute pairwise relatedness coefficients.
3. **Parent-child validation**: Verify IBS0=0 and relatedness 0.40-0.60 for parent-child pairs.
4. **Sex concordance**: Compare PED-specified sex with Somalier-inferred sex.
5. **Contamination flags**: Flag samples with low genotype call counts (<5000).
6. **Duplicate detection**: Flag sample pairs with relatedness >= 0.80 (potential sample swap).
7. **Demo mode**: Generate synthetic outputs without requiring somalier binary.

## Scope

One skill, one task. This skill validates trio samples for relatedness and identity. It does not perform variant calling, joint genotyping, or clinical interpretation.

## Validation Thresholds

| Check | Threshold | Source |
|-------|-----------|--------|
| Parent-child relatedness | 0.40 - 0.60 | Somalier documentation |
| Parent-child IBS0 | <= 5 | Near-zero for first-degree (allows sequencing errors) |
| Parents unrelated | relatedness < 0.05 | Below first-cousin threshold |
| Duplicate detection | relatedness >= 0.80 | Sample swap indicator |
| Minimum genotype calls | >= 5000 | Quality/contamination indicator |

## Input Formats

| Format | Extension | Notes |
|--------|-----------|-------|
| BAM/CRAM | `.bam`, `.cram` | Requires reference and sites VCF |
| VCF | `.vcf`, `.vcf.gz` | Per-sample or joint-called |
| Somalier | `.somalier` | Pre-extracted by somalier extract |
| PED | `.ped` | Pedigree: family, sample, father, mother, sex, phenotype |

## Workflow

When the user requests trio QC:

1. **Verify**: Check somalier binary is available (or use demo mode).
2. **Parse PED**: Extract trio members and expected sex from pedigree file.
3. **Extract**: Run `somalier extract` on BAM/CRAM/VCF files (or use pre-extracted).
4. **Relate**: Run `somalier relate` to compute pairwise metrics.
5. **Validate**: Check parent-child relatedness, IBS0, sex concordance, contamination, duplicates.
6. **Report**: Generate markdown report with pass/fail table and machine-readable JSON.
7. **Bundle**: Write reproducibility files (commands.sh, environment.yml, checksums.sha256).

## CLI Reference

```bash
# With BAM/CRAM files
python skills/trio-qc/trio_qc.py \
  --input proband.bam mother.bam father.bam \
  --ped family.ped \
  --reference hg38.fa \
  --sites sites.hg38.vcf.gz \
  --output /tmp/trio_qc

# With pre-extracted .somalier files
python skills/trio-qc/trio_qc.py \
  --somalier proband.somalier mother.somalier father.somalier \
  --ped family.ped \
  --output /tmp/trio_qc

# Demo mode (no somalier binary needed)
python clawbio.py run trio-qc --demo
```

## Demo

To verify the skill works:
```bash
python clawbio.py run trio-qc --demo
```
Expected output: A synthetic trio report with passing parent-child relatedness and sex concordance.

## Example Output

Running `python clawbio.py run trio-qc --demo` produces:

```
output/trio-qc-<timestamp>/
├── report.md              # QC report with pass/fail table
├── result.json            # Machine-readable results
├── tables/
│   ├── samples.csv        # Per-sample metrics
│   └── pairs.csv          # Pairwise relatedness
├── figures/
│   └── somalier.html      # Interactive visualization (if somalier ran)
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

Example `report.md` excerpt:

```markdown
# Trio QC Report

## Summary
| Check | Status | Details |
|-------|--------|---------|
| Proband-Mother relatedness | PASS | 0.498 (expected: 0.40-0.60) |
| Proband-Father relatedness | PASS | 0.502 (expected: 0.40-0.60) |
| Proband-Mother IBS0 | PASS | 0 (expected: <=5) |
| Proband-Father IBS0 | PASS | 3 (expected: <=5) |
| Parents unrelated | PASS | 0.001 (expected: <0.05) |
| Proband sex concordance | PASS | Expected: F, Inferred: F |
| Mother sex concordance | PASS | Expected: F, Inferred: F |
| Father sex concordance | PASS | Expected: M, Inferred: M |
| Sample integrity | PASS | All samples >= 5000 genotype calls |
| No duplicates | PASS | No sample pairs with relatedness >= 0.80 |
```

## Algorithm / Methodology

1. **Somalier Extract**: Extracts genotypes at ~17,000 ancestry-informative and fingerprinting sites.
2. **Somalier Relate**: Computes pairwise relatedness using IBS (identity-by-state) metrics.
3. **Relatedness coefficient**: Calculated from shared allele counts; parent-child should be ~0.5.
4. **IBS0**: Count of sites where individuals share zero alleles; should be 0 for parent-child.
5. **Sex inference**: Based on X/Y chromosome heterozygosity ratio.

## Gotchas

- **Somalier missing**: If `somalier` is not on PATH, use `--demo` mode or install via `conda install -c bioconda somalier`.
- **Sites file**: Requires a sites VCF matching the reference genome (e.g., sites.hg38.vcf.gz).
- **Low genotype calls**: May indicate contamination, low coverage, or extraction failure.
- **Consanguinity**: If parents show elevated relatedness, the standard thresholds may not apply.

## Safety

- **Local-first**: All Somalier processing is performed locally. No genetic data is uploaded.
- **No code execution**: Analysis uses explicit subprocess calls to `somalier` with no shell interpolation.
- **Disclaimer**: Every report includes the standard ClawBio bioinformatics research disclaimer.

## Agent Boundary

The agent dispatches parameters and interprets results. The skill executes Somalier and validates outputs.

## Integration with Bio Orchestrator

**Trigger conditions**: routes here when:
- User mentions "trio QC", "somalier", "relatedness check", "family validation".
- User provides BAM/CRAM/VCF files and a PED file for a trio.

**Chaining partners**:
- `sample-qc-triage`: Upstream per-sample QC before trio validation.
- `bioqc-mcp`: Upstream FASTQ quality control.
- `sarek-pipeline`: Downstream variant calling after trio validation.

## Dependencies

- **Runtime**: `somalier` >= 0.2.19 (conda install -c bioconda somalier)
- **Python**: Standard library only (csv, json, subprocess, dataclasses)
- **Reference data**: sites VCF matching the reference genome (user provides)

## Citations

- Pedersen BS, et al. Somalier: rapid relatedness estimation for cancer and germline studies using efficient genome sketches. Genome Medicine (2020). https://doi.org/10.1186/s13073-020-00761-2
