---
name: prs-adapt
description: Assess PRS transferability, estimate target allele-frequency score shifts and evaluate local outcome calibration on a holdout.
license: MIT
compatibility: "Bundled demo runs offline. The public-data workflow uses locally prepared inputs from ftp.ebi.ac.uk, ftp.1000genomes.ebi.ac.uk and static-content.springer.com."
metadata:
  version: "0.1.0"
  author: PRS-Adapt contributors
  model_license: CC-BY-NC-ND-4.0
  domain: statistical genetics
  tags:
    - polygenic-risk-score
    - transferability
    - calibration
    - population-genetics
  runtime:
    alias: prs-adapt
    demo_args:
      - --demo
  inputs:
    - name: cohort
      type: file
      format:
        - tsv
      description: Local score and outcome table with predefined calibration and test splits.
      required: false
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Cohort-level adaptation report.
    - name: result
      type: file
      format:
        - json
      description: Estimates, data provenance and evidence boundaries.
  dependencies:
    python: ">=3.12"
    packages:
      - requests
      - pyyaml
  demo_data:
    - path: examples/synthetic.json
      description: Fictional genotypes, weights and target frequencies for an offline demo.
  endpoints:
    cli: python skills/prs-adapt/prs_adapt.py --demo --output output/prs-adapt
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🦖"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
      - win32
    trigger_keywords:
      - PRS adaptation
      - PRS recalibration
      - Qatar diabetes
      - polygenic score transferability
---

# PRS-Adapt

## Trigger

- Fire when assessing an existing PRS for a research cohort or evaluating local calibration.
- Do not fire when asked for individual disease risk or a clinical decision.

## Why This Exists

A low-applicability verdict leaves researchers with a choice of score, reference distribution and outcome model. This skill records evidence for each choice and evaluates supported updates on held-out data.

## Core Capabilities

- Shortlist published scores using phenotype-matched evidence.
- Estimate expected score contributions from aligned allele frequencies.
- Evaluate logistic probability updates on a predefined test split.

## Scope

The proof of concept uses prevalent T2D in Qatar. Phase 3 participants provide reference genotypes. The public-data analysis includes a separate simulated-outcome experiment. The bundled synthetic demo is a fictional software example.

## Input Formats

TSV with unique `id`, `split` (calibration or test), binary `outcome`, and either `score` or `source_probability`. Optional `family_id` keeps families together. Use `--representative` for probability calibration when the cohort sampling supports it. Both demos use fixed inputs.

## Workflow

1. Select the endpoint and evidence source (prescriptive).
2. Score the reference and align target allele frequencies to the matched subset (prescriptive).
3. Fit a supported adaptation when suitable outcome data and split assignments are supplied (prescriptive).
4. Review distributions, held-out metrics and source limitations (flexible).

## CLI Reference

```sh
uv run python clawbio.py run prs-adapt --demo --output output/prs-adapt-synthetic
uv run python skills/prs-adapt/prs_adapt.py --public-demo --output output/prs-adapt
uv run python skills/prs-adapt/prs_adapt.py --input cohort.tsv --representative --output output/prs-adapt-local
```

## Demo

**Bundled synthetic demo.** Use `--demo` for three fictional samples and invented weights and frequencies. It runs offline from a fresh checkout.

**Primary scientific proof of concept.** Use `--public-demo` for PGS000804 scored on public 1000 Genomes genotypes, published Qatar aggregate data and literature benchmarks, and a distinct recalibration experiment with seeded simulated outcomes. Prepare the local inputs from the original public sources before running this mode offline:

```sh
uv run --with openpyxl python skills/prs-adapt/prepare_public_data.py --output skills/prs-adapt/examples
```

The genotype, Qatar alignment and pilot data caches are local and Git-ignored. The default extraction budget is 330 MiB of requested VCF ranges. The score uses only exact supported biallelic records and records each excluded row. The wrapper and fictional fixture are MIT-licensed. PGS000804 weights are obtained from the source under CC BY-NC-ND 4.0. The optional PGS000036 pilot and other retrieved datasets follow their source terms. Use `--pilot-pgs000036` for the bounded baseline extraction diagnostic.

## Algorithm / Methodology

Per-site expected contribution is twice the aligned effect-allele frequency times its published weight. Frozen source log-odds support an additive intercept update or an intercept and slope fit. A score-only input supports local logistic fitting. Test data are held aside throughout. The implementation screens calibration splits for at least 10 examples per class for intercept updates and at least 20 per class for a fitted slope. These floors are input guardrails. Study-specific sample-size planning remains necessary.

## Example Queries

- Which score has comparative evidence for prevalent T2D in Qatar?
- How does a frozen PRS model calibrate on my held-out cohort?

## Example Output

| Synthetic demo output | Value |
| --- | ---: |
| Fictional samples scored | 3 |
| Aligned target loci | 1 |
| Expected target partial score | 0.750 |
| Target minus reference on aligned loci | 0.250 |

## Summary

Evidence-guided score selection, population centering and local recalibration.

## Output Structure

```text
report.md
result.json
population_scores.svg
calibration.svg
reference_scores.tsv
qatar_contributions.tsv
centered_subset.tsv
reproducibility/
  commands.sh
  environment.yml
  checksums.sha256
```

## Dependencies

Python 3.12 and ClawBio core (including requests and PyYAML). Refreshing the Elashi fixture uses openpyxl. The demo requires no network.

## Gotchas

- Match the disease endpoint before comparing evidence. Prediabetes, prevalent T2D and incident T2D are distinct.
- Keep centering scoped to aligned loci. Centering shifts the score origin and preserves within-population rankings.
- Interpret recalibration metrics in light of the outcome source. The simulated holdout cannot validate Qatar clinical performance.

## Safety

Follow the [ClawBio medical disclaimer](../../AGENTS.md#safety-boundaries). Use cohort outputs for research and route clinical questions to a qualified professional.

## Agent Boundary

Use the existing applicability gate for supported individual reporting decisions. Keep outcome modelling within this cohort analysis.

## Integration with Bio Orchestrator

### Chaining Partners

Use `prs-adapt` for cohort adaptation after scoring. The demo invokes GWAS-PRS score calculation directly.

## Maintenance

Review the evidence registry each release and when a benchmark, score license or download source changes. Refresh fixtures from pinned sources. Deprecate a benchmark if its provenance or endpoint can no longer be verified.

## Citations

Elashi et al. BMC Medical Genomics 17, 115 (2024). doi:10.1186/s12920-024-01855-1.
