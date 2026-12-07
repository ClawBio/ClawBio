---
name: perturb-audit
description: Compare perturbation-response datasets to assess reproducibility, shared response patterns, and perturbation-specific agreement.
license: MIT
metadata:
  version: "0.1.0"
  author: ClawBio contributors
  display_name: Perturbation Response Audit
  domain: transcriptomics
  tags:
    - perturbation
    - reproducibility
    - response-signatures
    - concordance
    - transcriptomics
  inputs:
    - name: input_file
      type: file
      format:
        - json
      required: false
      description: Manifest referencing local effect and metadata tables; omit for synthetic demo.
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Response agreement report with support and limitations.
    - name: result
      type: file
      format:
        - json
      description: ClawBio result envelope, policy, table index and provenance.
    - name: tables
      type: directory
      format:
        - parquet
        - csv
      description: Matched/mismatched, centering, PCA, cancellation and exclusion tables.
    - name: figures
      type: directory
      format:
        - png
      description: Agreement, specificity, energy, row means and cancellation diagnostics.
  dependencies:
    python: ">=3.12"
    packages:
      - numpy
      - pandas
      - scipy
      - matplotlib
      - pyarrow
  demo_data:
    - path: examples/synthetic_demo.json
      description: Synthetic demo configuration; generator supplies 24 interventions, 96 genes and three studies.
  endpoints:
    cli: uv run --extra perturb-audit python skills/perturb-audit/perturb_audit.py --input {input_file} --output {output_dir}
    cli_demo: uv run --extra perturb-audit python skills/perturb-audit/perturb_audit.py --demo --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🔎"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
      - win32
    install:
      - kind: uv
        package: pyarrow
    trigger_keywords:
      - perturbation response audit
      - perturb-audit
      - compare perturbation responses
      - response signature reproducibility
      - perturbation-specific agreement
      - shared response patterns
      - signed response cancellation
---

# Perturbation Response Audit

Audit precomputed expression-effect signatures across experiments using the local
Python engine. Effect estimation remains upstream.

## Trigger

**Fire this skill when the user says:**
- "Compare perturbation responses across datasets."
- "Audit response signature reproducibility."
- "Is this agreement perturbation-specific or a shared response?"
- "Compare CRISPR, chemical or environmental expression effects."
- "Inspect shared response patterns, residual PCA or signed cancellation."

**Do NOT fire when:**
- Raw counts need effect estimation or DE testing: use `rnaseq-de`.
- Standard DE figures are needed: use `diff-visualizer`.
- Embeddings need auditing: use `scrna-embedding-audit`.
- The request is retrieval, prediction, enrichment or causal attribution.

## Why This Exists

- **Without it**: High response similarity can be mistaken for intervention-specific replication.
- **With it**: Compare matched responses to fixed-context mismatches while tracking coverage.
- **Why ClawBio**: Numerical evidence, missing controls and provenance remain explicit and local.

## Core Capabilities

1. Explicit intervention eligibility, biological identity, conditions and gene coverage.
2. Cosine, tied-rank Spearman, responding sign agreement and right/left magnitude ratios.
3. Distinct sampled mismatches, excess cosine and tie-aware discrimination.
4. Row/column centering, energy decomposition, residual PCA and projections.
5. Signed attenuation/cancellation and undefined-denominator accounting.
6. Support-aware heuristic reliability hints, checkpoint/resume and figures.

## Scope

**One skill, one task:** audit agreement in precomputed perturbation-response data.
Retrieval, effect estimation, replicate aggregation, DE testing, prediction and
enrichment belong elsewhere.

## Input Formats

`--input` is a JSON manifest; table paths resolve relative to it.
See [input-schema.md](references/input-schema.md) for a complete example.

| Table | CSV/TSV/Parquet fields |
|---|---|
| Effects long | source_id, context_id, signature_id, outcome_gene, effect |
| Effects wide | source_id, context_id, signature_id, effect_&lt;outcome_gene&gt; |
| Signatures | signature_id, intervention_type, intervention_id, dose_id, time_id |
| Contexts | source_id, context_id, biological_id, condition_id, include (boolean) |
| Baselines | source_id, context_id, outcome_gene, baseline_value, baseline_scale |

Supported scale pairs: `log2fc_mean_fraction` / `mean_fraction` and
`difference_mean_log_expression` / `mean_log_expression`. Declare exact
normalization, control definition and pseudocount in `effect_definition`, along
with namespace/version, direction, expression floor and magnitude threshold.
No scale conversion occurs. Optional row declarations must agree with the manifest.
Missing measurements remain NaN; measured zeros remain zero. Missing controls
withhold agreement. `legacy_crispri` explicitly preserves the original wide
schema, CRISPRi eligibility, fraction baselines and `::` context parsing.

## Workflow

1. **Validate (prescriptive)**: Read local tables and explicit semantics; reject duplicates, incompatible scales, malformed/infinite measurements and ambiguous metadata.
2. **Pair (prescriptive)**: Apply declared intervention eligibility and condition policy; persist eligibility and generic context-pair exclusions. Never infer identity, dose or time equivalence.
3. **Compute (prescriptive)**: Use actual shared expressed-gene axes, raw responder masks, directed distinct mismatches, centering/PCA and signed cancellation. Leave unsupported estimates unavailable.
4. **Publish (prescriptive)**: Write report, result, tables, figures, resolved manifest, policy, capabilities and provenance; write the shared reproducibility bundle last.
5. **Explain (flexible)**: Open figures and describe support, shared versus specific responses and confounding. Heuristic labels are descriptive, uncalibrated evidence.

## CLI Reference

```bash
uv sync --extra perturb-audit
uv run --extra perturb-audit python clawbio.py run perturb-audit --demo --output output/perturb-demo
uv run --extra perturb-audit python clawbio.py run perturb-audit --input audit.json --output output/perturb-run
uv run --extra perturb-audit python skills/perturb-audit/perturb_audit.py --list-capabilities
```

See [Usage examples](references/usage.md), including the illustrative comparison
of processed Replogle K562 and Nadig Jurkat datasets.

| Flag | Default / meaning |
|---|---|
| --seed | 17, mismatch sampling and synthetic generation |
| --min-shared-genes / --min-responding-genes | 50 / 20 |
| --min-targets-for-decision | 20 signatures; historical CLI spelling |
| --null-targets-per-query / --min-null-for-weight | 256 sampled / 200 individually valid mismatches |
| --null-plot-samples | 256 per bounded plot group |
| --pca-parallel-threshold | 0.8 absolute residual-PC1/context contrast alignment |
| --checkpoint-queries / --null-batch-size | 250 / 32 |
| --checkpoint-dir | Subdirectory within --output, default checkpoints/ |
| --resume | Reuse only a matching skill-owned output and input/settings fingerprint |
| --no-plots / --no-pca | Omit figures / mark PCA unrequested |

Output must be empty unless `--resume` validates ownership and unchanged inputs/settings.
Changed inputs/settings require a fresh output; engine cache keys also include
numerical inputs, metadata, gene order, policy and engine version. Concurrent
writers are unsupported. Replay commands use the shared portable helpers;
set `PYTHON` to the installed environment interpreter and `CLAWBIO_ROOT` when
replaying outside a checkout.

## Demo

```bash
uv run --extra perturb-audit python clawbio.py run perturb-audit --demo --output output/perturb-demo
```

Offline and synthetic: 24 intervention identities × three sources, 96 outcome
genes, amplitude differences, shared/specific patterns, noise and four missing
outcomes in one source. There are 24 Tier A and 48 Tier B matched context pairs.
At most 23 mismatches exist per query, so the default requirement of 200 valid
mismatches withholds all fitting-weight hints. Lower support thresholds change
the policy and remain visible. `examples/synthetic_demo.json` declares the
generator's scales; it is configuration, not a standalone input manifest.

## Algorithm / Methodology

1. Align identifiers. Shared expressed axes require finite effects and compatible baselines above the floor on both sides. Responding additionally requires either raw absolute effect above threshold.
2. Compute cosine, average-tied-rank Spearman, raw-selected responding sign agreement, and median/IQR absolute right/left ratios supported on both transformed sides.
3. Hold sources/contexts fixed and sample distinct mismatched signatures without replacement. Discrimination is `(wins + 0.5*ties)/valid_null`, tie tolerance `1e-12`.
4. Compare raw, row-offset removal (`gene_centered`), per-gene block mean removal (`target_centered`) and both (`double_centered`). Recompute row/projection terms on each actual comparison axis. Conditionally inspect `col_orthogonal`; this is not first-SVD removal.
5. Decompose energy and estimate residual PCA using chunked LinearOperator/svds. Irregular missingness yields an approximate decomposition and measured closure error. Only the PCA operator mean-imputes residuals.
6. Compute `abs(sum(effects))/sum(abs(effects))` within controlled groups. Zero denominator is undefined. Generic same_condition cancellation is stratified by condition; Tier B uses disjoint biological-identity source groups.
7. Report inherited heuristic decisions and support-gated reliability hints. No hint modifies predictions or effects.

Defaults are inherited policies, not universal scientific cutoffs.
See [methodology.md](references/methodology.md) for thresholds, assumptions and provenance.

## Example Queries

- "Audit reproducibility of these precomputed CRISPRi effects."
- "Compare drug responses at matched dose and time across studies."
- "Does high cosine reflect a response shared by every perturbation?"

## Example Output

```text
Perturbation Response Audit — synthetic demo
72 input signatures, 96 outcome genes, 72 eligible matched context pairs.
Tier A: 24 same biological identity/condition pairs.
Tier B: 48 different biological identity pairs; context-confounded.
Available fitting-weight hints: 0 (at most 23 mismatches; requires 200).
Centering: raw, gene_centered, target_centered, double_centered.
```

## Output Structure

```text
output_directory/
├── report.md
├── result.json
├── resolved_manifest.json
├── policy.json
├── capabilities.json
├── provenance.json
├── tables/
│   ├── index.json
│   ├── source_pair_summary.csv
│   ├── pair_metrics.parquet
│   ├── signature_reproducibility.parquet
│   ├── pair_eligibility.parquet
│   └── centering_projection_coefficients.parquet
├── figures/
│   ├── centering_variance.png       # optional with --no-plots
│   └── signed_attenuation.png       # optional with --no-plots
├── checkpoints/                     # optional internal cache
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

All diagnostic table paths/columns are indexed in tables/index.json. Public
exports use signature_id/context_id/biological_id. The engine retains historical
internal target_gene/cell_line names. Centering mode names and heuristic decision
tokens retain their documented legacy meanings. Public schema version is 1.

## Dependencies

- NumPy, pandas, SciPy, Matplotlib: core dependencies in ClawBio's pyproject.toml.
- PyArrow: `uv sync --extra perturb-audit`, required for Parquet/checkpoints.
- pytest, Hypothesis, inline-snapshot: repository development dependencies.
- No originating repository, network service, credential, GPU or download.

## Gotchas

- The model will want to call perfect cosine specific replication. Do not: generic responses can also have cosine 1; examine mismatches (ties give discrimination 0.5).
- The model will want to fill absent measurements/controls with zero/one. Do not: missing and measured zero have different denominators.
- The model will want to label arbitrary interventions CRISPRi. Do not: preserve explicit types and full dose/time equivalence.
- The model will want to call matching context keys technical replicates. Do not: matching biology/condition does not establish equivalent technique.
- The model will want to mix fold changes and mean-log-expression differences. Do not: declare compatible estimands, controls and thresholds.
- The model will want to fit on held-out outcomes. Do not: context means use supplied eligible rows; a training-only fit/transform API is unavailable.
- The model will want to call absent PCA a negative result, quartiles confidence intervals, or zero residual perfect alignment. Do not: retain status and undefined estimates.
- The model will want to replace unsupported methods with centering. Do not: raising placeholders remain unavailable.

## Safety

All user data stay local. Every report includes the ClawBio medical disclaimer:
"ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
Do not overwrite unrelated outputs. Absolute input paths appear only in replay
commands where needed. Every finding traces to outputs; flag unverified claims.

## Agent Boundary

The agent dispatches and explains; the skill executes. Do not calculate results
by hand when the script fails, invent metadata, silently modify scales/support,
or apply reliability hints to predictions. Report failure and the exact command.

## Integration with Bio Orchestrator

Route precomputed response comparisons here using trigger keywords. Canonical
JSON and Parquet outputs permit downstream chaining.

## Chaining Partners

- `rnaseq-de`: upstream estimation; explicitly convert the export and declare its estimand.
- `diff-visualizer`: standard DE plots; marker scores are not automatically compatible effects.
- `scrna-embedding-audit`: independent embedding diagnostics.
- `pathway-enricher`: separate downstream task; no automatic network submission here.

## Maintenance

- Review quarterly and after numerical/dependency changes.
- Staleness signals: changed scales, failed regressions, unstable PCA/checkpoints or newly justified reliability thresholds.
- Preserve numerical oracles and demo snapshots; bump checkpoint version when computations change.
- Deprecation requires an explicit replacement contract and migration notes.

## Citations

- [Scientific context](references/scientific-context.md): motivation and related work; [validation notes](references/validation.md) record checks and remaining limits.
- [Methodology/provenance](references/methodology.md): the supplied user-owned diagnostic engine and its scientific contracts.
- Liu et al., *Transcriptional perturbation effects remain structured beyond the leading global trend*, bioRxiv v1, DOI 10.64898/2026.10.05.756839, supplied supporting context. Methods differ from this engine; the paper is not the sole specification.
