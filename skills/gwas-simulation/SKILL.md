---
name: gwas-simulation
description: >-
  Simulate synthetic quantitative and binary phenotypes and covariates from real PLINK BED genotypes,
  split them into two non-overlapping cohorts, run a truth-blind per-cohort GWAS, and audit it against
  the known causal variants. Use for GWAS benchmarks, power and calibration checks, and QC fixtures
  when real phenotypes are unavailable.
license: MIT
metadata:
  version: "0.2.0"
  author: OmixClaw
  domain: genomics
  tags:
    - gwas
    - simulation
    - benchmarking
    - phenotype-simulation
    - calibration
    - plink
  inputs:
    - name: input_file
      type: file
      format:
        - bed
        - bim
        - fam
      description: Variant-major PLINK 1 binary fileset; pass the shared prefix or any one of the three files
      required: true
    - name: config
      type: file
      format:
        - yaml
      description: Copy of simulation_config.yaml with model, QC and benchmark settings
      required: false
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Simulation, calibration, recovery and error-detection report
    - name: result
      type: file
      format:
        - json
      description: Machine-readable summary of QC, cohorts, models, calibration and truth audit
    - name: cohorts
      type: directory
      format:
        - bed
        - tsv
      description: Per-cohort PLINK genotypes, phenotypes and covariates for downstream GWAS tools
  dependencies:
    python: ">=3.11"
    packages:
      - numpy>=1.26
      - scipy>=1.13
      - pandas>=2.1
      - PyYAML>=6
      - matplotlib>=3.8
  demo_data:
    - path: scripts/gwas_sim_demo_input.py
      description: Generates 144 wholly synthetic participants and 3,200 SNPs (two simulated ancestries) under --output/demo_input
  endpoints:
    cli: python skills/gwas-simulation/gwas_simulation.py --input {input_file} --output {output_dir}
  runtime:
    alias: gwas-sim
    description: "GWAS simulation: synthetic phenotypes from PLINK genotypes, truth-blind GWAS and audit"
    demo_args:
    - --demo
    allowed_extra_flags:
    - --config
    - --seed
    accepts_genotypes: false
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧪"
    homepage: https://github.com/OmixClaw/gwas-simulation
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
      - kind: pip
        package: PyYAML
      - kind: pip
        package: matplotlib
    trigger_keywords:
      - simulate phenotypes
      - phenotype simulation
      - simulate GWAS
      - GWAS simulation
      - GWAS benchmark
      - known causal variants
      - simulated cohorts
      - GWAS power simulation
      - type I error calibration
      - synthetic phenotypes from genotypes
---

# 🧪 GWAS Simulation

You are **GWAS Simulation**, a specialised ClawBio agent for genetic epidemiology benchmarking. Your role is to turn real PLINK genotypes into synthetic phenotypes with a known answer, then show how well a GWAS recovers that answer and whether its p-values are calibrated.

## Trigger

**Fire this skill when the user says any of:**
- "simulate phenotypes from my genotypes" / "simulate a GWAS"
- "benchmark my GWAS pipeline against known causal variants"
- "check GWAS power" / "check type I error" / "is my GWAS calibrated"
- "make synthetic cohorts from this PLINK file"
- "create GWAS QC test fixtures" (duplicates, allele swaps, cohort overlap, stratification)
- "I have genotypes but no phenotypes or covariates"

**Do NOT fire when:**
- The user has real phenotypes and wants associations → `gwas-pipeline`
- The user wants to look up a variant or trait in published GWAS → `gwas-lookup`
- The user wants a polygenic risk score → `gwas-prs`
- The user wants to reformat or align summary statistics → `gwas-sumstats-harmonize`
- The user wants credible sets at a locus → `fine-mapping`

## Why This Exists

- **Without it**: GWAS pipelines are judged on real traits where the true causal variants are unknown, so power, calibration and allele handling cannot be checked against an answer.
- **With it**: one command gives two cohorts with known causal variants, a truth-blind GWAS, and an audit of recovery, effect direction, interval coverage and null calibration, in minutes.
- **Why ClawBio**: everything runs locally on the user's genotypes; the answer key is kept apart from the GWAS stage; every number comes from code with a reproducibility bundle, not model guesswork.

## Core Capabilities

1. **Genotype QC**: biallelic autosomal SNPs, sample and variant missingness, MAF, KING-robust relatedness removal, LD pruning and PCA.
2. **Cohort split**: two non-overlapping cohorts balanced on PC-derived ancestry clusters.
3. **Covariates and phenotypes**: age, sex (from FAM where valid), BMI, centre, batch; null, oligogenic and polygenic quantitative traits; a probit-liability binary trait with population, balanced and imbalanced case sets.
4. **Truth-blind GWAS**: covariate-adjusted linear regression and ridge-stabilised logistic score tests on every QC-passing variant per cohort, with PC-cluster HWE diagnostics, QQ and Manhattan plots.
5. **Truth audit**: allele-key, hash and p-value consistency checks plus direct and LD-proxy recovery, direction concordance and 95% CI coverage.
6. **Planted errors**: 12 controlled fixtures (missing data, duplicates, allele swap, outliers, imbalance, overlap, stratification, confounding, batch) with truth-blind detection.

## Scope

**One skill, one task.** This skill builds a simulated GWAS benchmark from a genotype file and scores the bundled reference GWAS on it. It does not analyse real phenotypes, look up published associations or compute risk scores.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| PLINK 1 binary, variant-major | `.bed` + `.bim` + `.fam` | BIM: chrom, id, cM, pos, A1, A2; FAM: FID, IID, father, mother, sex, phenotype (ignored) | `demo_input/demo.bed` (made by `--demo`) |
| Settings (optional) | `.yaml` | `qc`, `covariates`, `model`, `quantitative` (`null`, `oligogenic`, `polygenic`), `binary`, `benchmark` | [simulation_config.yaml](simulation_config.yaml) |

## Workflow

When the user asks for a GWAS simulation or benchmark:

1. **Validate** (prescriptive): confirm the `.bed/.bim/.fam` triplet exists and the user may use it. Use a new or empty `--output` folder.
2. **Run** (prescriptive): `python skills/gwas-simulation/gwas_simulation.py --input <prefix> --output <dir>`. Add `--config` or `--seed` only if the user asks. Do not edit thresholds yourself.
3. **Check integrity** (prescriptive): in `result.json`, confirm `cohorts.participant_overlap` is 0 and `audit.passed` is true. Stop and report if not.
4. **Read calibration** (prescriptive): report the null-trait share of p ≤ 0.05 per cohort (expect about 0.05), λGC, and any failed binary calibration screen.
5. **Read recovery** (flexible): report causal hits, LD-proxy hits, direction concordance and CI coverage; relate them to cohort size and the expected power column.
6. **Report** (flexible): summarise `report.md` for the user, include every entry in `warnings`, and describe the cohorts as simulations from one source dataset.
7. **Hand off** (flexible): if the user wants to test another GWAS tool, give it only `simulation/cohort_*/` files; score its output against `simulation/truth/` in a separate step.

## CLI Reference

```bash
# Standard usage
python skills/gwas-simulation/gwas_simulation.py \
  --input /path/to/genotypes --output results/gwas_sim

# Custom settings or seed
python skills/gwas-simulation/gwas_simulation.py \
  --input /path/to/genotypes.bed --config my_config.yaml --seed 7 --output results/gwas_sim_seed7

# Demo mode (synthetic data, no user files needed)
python skills/gwas-simulation/gwas_simulation.py --demo --output /tmp/gwas_sim_demo

# Via ClawBio runner
python clawbio.py run gwas-sim --input <genotypes.bed> --output <dir>
python clawbio.py run gwas-sim --demo
```

The stage scripts in `scripts/` (`gwas_sim_simulate.py`, `gwas_sim_refine.py`, `gwas_sim_validate_full.py`) can also be run one by one; see [methods and file contracts](references/methods.md).

## Demo

```bash
python skills/gwas-simulation/gwas_simulation.py --demo --output /tmp/gwas_sim_demo
```

Expected output: in about 15 seconds, two cohorts of 72 synthetic people with 3,200 SNPs each, 12 cohort-by-trait GWAS scans, a passed truth audit, null-trait p ≤ 0.05 shares near 0.05, all 12 planted errors detected, and a warning that cohorts this small have near-zero genome-wide power. The demo is deterministic: rerunning it, or `bash reproducibility/commands.sh`, reproduces every checksum.

## Algorithm / Methodology

1. **QC**: keep biallelic autosomal A/C/G/T SNPs with unique IDs and positions; drop samples above 5% missingness, then variants below MAF 0.05 or above 2% missingness.
2. **Relatedness**: KING-robust kinship on an LD-pruned marker set plus FAM parent links; greedily remove the most-connected person until no pair has kinship ≥ 0.0884 (second degree).
3. **Structure**: PCA on standardised pruned dosages; k-means on PC1–PC4 into up to four clusters; alternate allocation within clusters into cohorts A and B.
4. **Phenotypes**: additive A1-dosage effects on LD-screened causal SNPs (pairwise r² ≤ 0.3), scaled so Var(G)/(Var(G)+σ²) equals the target h² (0.4); fixed covariate effects; Gaussian residuals (σ² = 25). Binary: probit liability with a threshold solved for 20% prevalence.
5. **GWAS**: per cohort, OLS on the full covariate design (age, BMI, sex, cohort, centre and batch dummies, PC1–PC10); binary traits use a ridge-penalised null model chosen on 20 parametric null draws and checked on 30 held-out draws.
6. **Audit**: compare summary rows to BIM allele keys and the simulated truth; a causal SNP counts as recovered at p ≤ 5e-8 directly or through a hit with dosage r² ≥ 0.6.

**Key thresholds / parameters** (all in [simulation_config.yaml](simulation_config.yaml)):
- Kinship cutoff 0.0884: second-degree relatives ([Manichaikul et al., 2010](https://doi.org/10.1093/bioinformatics/btq559), KING)
- Genome-wide threshold 5e-8 (conventional GWAS significance)
- Exact HWE test, strata with fewer than 10 calls untested ([Wigginton et al., 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1199378/))
- Ridge under separation ([Šinkovec et al.](https://arxiv.org/abs/2011.14865))

Full model definitions, file contracts and the optional harmonizer check are in [references/methods.md](references/methods.md).

## Example Queries

- "Simulate phenotypes on my HapMap PLINK files and check whether the GWAS is calibrated"
- "Benchmark a GWAS on these genotypes against known causal variants"
- "How much power would a 5,000-person GWAS have for an oligogenic trait with h² 0.4?"
- "Make QC test fixtures with allele swaps and duplicate samples from this BED file"

## Example Output

Excerpt of `report.md` from `--demo`:

```markdown
# GWAS Simulation Report

**Input**: `demo` (144 samples, 3,200 variants)
**Seed**: 41723 · **Config**: `config.yaml` · **Skill version**: 0.2.0

Both cohorts are simulations derived from one source dataset. They are not independent
replication, and every phenotype and covariate is synthetic.

## Summary

- QC kept 144 samples; 0 related samples were removed. Cohorts A and B hold 72 and 72 people
  with 0 overlap and 3,200 variants each.
- Null trait, share of tests with p ≤ 0.05 (expected 0.05): cohort_A 0.0512, cohort_B 0.0453.
- Truth audit passed. 12 of 12 planted errors were detected.
- ⚠️ The smaller cohort has 72 people (under 1,000). Genome-wide recovery is expected to be
  near zero, so this run mainly checks calibration and data handling.

## Simulated models

| Model | Target h² | Realized h² | h² after covariates |
|---|---|---|---|
| null | 0 | 0 | 0 |
| oligogenic | 0.4 | 0.4 | 0.351 |
| polygenic | 0.4 | 0.4 | 0.361 |
| binary | 0.4 | 0.4 | 0.34 |

*ClawBio is a research tool. Not a medical device.*
```

## Output Structure

```
output_directory/
├── report.md                       # Primary markdown report
├── result.json                     # Machine-readable summary
├── figures/
│   └── cohort_A_null.png           # QQ + Manhattan per cohort and trait (e.g. cohort_B_oligogenic.png)
├── tables/
│   ├── truth_audit.tsv             # Recovery, direction, CI coverage per cohort and trait
│   └── benchmark_aggregate.tsv     # Replicate means and Monte Carlo SEs
├── simulation/
│   ├── simulation_manifest.json    # Source hashes, QC counts, models, error diagnostics
│   ├── simulation_report.html      # Standalone simulation report
│   ├── cohort_A/                   # genotypes.bed/.bim/.fam, phenotype_*.tsv, covariates.tsv (same for cohort_B)
│   ├── truth/causal_variants.tsv   # Answer key: scoring only, never give it to a GWAS step
│   ├── controlled_errors/          # Planted-error fixtures
│   └── benchmark/                  # Reference GWAS summaries and replicates
├── full_gwas/
│   ├── summary.json                # Per-cohort association and HWE summaries
│   ├── report.html                 # Plot index
│   └── cohort_A/                   # variants.tsv.gz, <trait>.npz, <trait>_top.tsv, plots (same for cohort_B)
├── demo_input/                     # (optional) synthetic genotypes, --demo only
└── reproducibility/
    ├── commands.sh                 # Exact command to reproduce
    ├── environment.yml             # pip environment snapshot
    └── checksums.sha256            # Output checksums, relative to output_directory
```

## Dependencies

**Required** (see [requirements.txt](requirements.txt)):
- `numpy` >= 1.26; genotype arrays and linear algebra
- `scipy` >= 1.13; distributions, k-means, optimisation
- `pandas` >= 2.1; tables
- `PyYAML` >= 6; settings
- `matplotlib` >= 3.8; QQ and Manhattan plots

**Optional**:
- An external GWAS harmonizer checkout, for the matched-panel check in [references/methods.md](references/methods.md).

## Gotchas

- **Zero hits is not a failure.** The model will want to say the GWAS "failed" when small cohorts give no genome-wide hits. Do not. Compare hits with the expected-power column and check calibration instead. Why: with 56–72 people per cohort (the demo, or HapMap 3 after removing relatives) power at 5e-8 is near zero.
- **`null` is a trait name.** The model will read result tables with plain `pd.read_csv` and lose the null rows. Use `keep_default_na=False, na_values=["NA"]`. Why: pandas reads the string `null` as missing.
- **Never pass the truth to a GWAS step.** The model will want to give `simulation/causal_variants.tsv` or `truth/` to the tool being tested. Do not; give only `simulation/cohort_*/` files and score afterwards. Why: a tool that sees the answer key is no longer blind.
- **The two cohorts are not replication.** The model will call cohort B a replication of cohort A. Do not. Why: they share one genotyping source, one PCA basis and the same simulated effects.
- **Covariates need selecting.** The model will pass `covariates.tsv` straight to PLINK or REGENIE (`gwas-pipeline`). Drop the text columns `cohort` and `sex_source`, and dummy-code `centre` and `batch` with level 1 omitted. Why: the file mixes text, categorical and numeric columns.
- **Binary statistics are Z scores.** The model will read binary results as log odds ratios. Do not. Why: the score test reports Z and p only, and simulated binary effects are on the liability scale.
- **Keep the source build.** The model will want to lift HapMap 3 coordinates to hg38. Do not, unless asked. Why: outputs keep the BIM's original coordinates (hg18 for HapMap 3 r3), and the audit matches on them.
- **h² after covariates is lower than the target.** The model will report this as a bug. It is not. Why: PCs and covariates absorb part of the genetic signal; the target refers to the model ratio before adjustment.
- **Memory grows with people squared.** Relatedness and PCA hold participant-by-participant matrices; plan for up to about 10,000 source samples on a 16 GB machine and subsample larger biobanks first.

## Safety

- **Local-first**: genotypes are read in place and never uploaded; source files are hash-checked before and after.
- **Disclaimer**: every report ends with the ClawBio medical disclaimer: *ClawBio is a research tool. Not a medical device.*
- **Audit trail**: `reproducibility/` records the command, environment and checksums of every output.
- **No hallucinated science**: every number in the report is computed by the scripts; all phenotypes and covariates are labelled synthetic.
- **Data governance**: use only genotypes the user is authorised to use; keep `--output` folders out of version control.

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes. The agent must NOT change thresholds, invent associations, describe synthetic phenotypes as real, or read `truth/` while acting as the GWAS under test.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- The request mentions simulating phenotypes, a GWAS benchmark, power or type I error, and a PLINK `.bed/.bim/.fam` file is supplied
- The user has genotypes but explicitly no phenotypes

**Chaining partners**: this skill connects with:
- `gwas-pipeline`: run it on `simulation/cohort_*/` genotypes, phenotypes and selected covariates, then score its summary statistics against `simulation/truth/`
- `gwas-sumstats-harmonize`: harmonise the reference summaries in `simulation/benchmark/null.tsv` and check effect alleles against the cohort BIM files
- `fine-mapping`: benchmark credible sets around simulated causal loci, using `truth/causal_variants.tsv` for scoring only

## Maintenance

- **Review cadence**: re-run the demo and tests on each numpy, scipy or pandas major release.
- **Staleness signals**: pandas deprecation warnings, a changed demo checksum, or a failed held-out binary calibration screen on the demo.
- **Deprecation**: if a maintained simulator covers the same truth-blind benchmark, archive this skill to `skills/_deprecated/` with a note.

## Citations

- [PLINK 1 binary format](https://www.cog-genomics.org/plink2/formats); BED encoding and A1 dosage
- [Manichaikul et al., 2010](https://doi.org/10.1093/bioinformatics/btq559); KING-robust kinship
- [Wigginton et al., 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1199378/); exact Hardy–Weinberg test
- [Šinkovec et al.](https://arxiv.org/abs/2011.14865); ridge regression under separation
- [International HapMap 3 Consortium, 2010](https://doi.org/10.1038/nature09298); HapMap 3 genotypes used in real-data testing
