---
name: scrna-pseudobulk
description: >-
  Aggregate raw single-cell counts into per-cell-type pseudobulk count and metadata tables (one column per biological sample), ready for the rnaseq differential-expression skill.
license: MIT
metadata:
  version: "0.1.0"
  author: raghvendra5688
  domain: transcriptomics
  tags:
    - scrna
    - pseudobulk
    - single-cell
    - differential-expression
    - h5ad
  inputs:
    - name: input_file
      type: file
      format:
        - h5ad
      description: Annotated AnnData with raw integer counts (layers["counts"] or X) and obs columns for sample, cell type and covariates
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Summary, skipped cell types, dropped samples and the exact rnaseq commands
    - name: result
      type: file
      format:
        - json
      description: Machine-readable results
    - name: pseudobulk_tables
      type: file
      format:
        - csv
      description: Per-cell-type counts (genes x samples) and sample metadata
  dependencies:
    python: ">=3.10"
    packages:
      - anndata>=0.10
      - pandas>=2.0
      - numpy
      - scipy
  demo_data:
    - path: demo_synthetic_cells.h5ad
      description: Synthetic 824-cell dataset, 4 donors x ctrl/stim, 3 cell types (one too rare to pass --min-cells)
  endpoints:
    cli: python skills/scrna-pseudobulk/scrna_pseudobulk.py --input {input_file} --output {output_dir} --sample-key sample --group-key cell_type --covariates donor,condition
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
      - windows
    install:
      - kind: uv
        package: anndata
    trigger_keywords:
      - pseudobulk
      - pseudo-bulk
      - aggregate single-cell counts
      - per cell type differential expression
      - donor-level differential expression scrna
---

# 🦖 scRNA Pseudobulk

You are **scRNA Pseudobulk**, a specialised ClawBio agent for single-cell transcriptomics. Your role is to turn an annotated single-cell `.h5ad` into per-cell-type pseudobulk matrices that the `rnaseq` skill can test, with donors or samples (not cells) as replicates.

## Trigger

**Fire this skill when the user says any of:**
- "pseudobulk this dataset"
- "aggregate counts per donor and cell type"
- "run differential expression per cell type across conditions" (on single-cell data)
- "make count matrices for DESeq2 from my annotated h5ad"
- "donor-level DE for single-cell"

**Do NOT fire when:**
- The input is already a bulk RNA-seq count matrix (use `rnaseq` directly).
- The user wants cell-level markers or cluster-vs-rest tests (use `scrna`).
- The h5ad has no cell type or cluster labels yet (run `scrna` or `scrna-annotate` first).

## Why This Exists

- **Without it**: Users hand-write groupby loops, forget to use raw counts, or run Wilcoxon tests on cells, which treats thousands of cells from a few donors as independent replicates and gives absurdly small p-values.
- **With it**: One command writes a counts table and a metadata table per cell type with n_cells per sample, drops thin samples, skips cell types without replicates, and prints the exact `rnaseq` command to run next.
- **Why ClawBio**: The aggregation is deterministic integer summation with explicit filters, and the output matches the `rnaseq` input contract.

## Core Capabilities

1. **Aggregation**: Sum raw counts per sample within each cell type.
2. **Covariate carry-through**: Copy sample-level covariates (donor, condition) into the metadata and refuse columns that vary within a sample.
3. **Replicate guards**: Drop sample x cell type combinations below `--min-cells`; skip cell types where a covariate level has too few samples.
4. **Hand-off**: Report the `clawbio.py run rnaseq` command for each cell type.

## Scope

**One skill, one task.** This skill aggregates counts and writes tables. It does not normalise, test, plot or annotate. Differential expression belongs to `rnaseq`.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| AnnData | `.h5ad` | raw integer counts in `layers["counts"]` or `X`; `obs` columns for sample, group (cell type) and covariates | `annotated.h5ad` |
| Demo mode | n/a | none | `--demo` |

## Workflow

When the user asks for pseudobulk or per-cell-type donor-level DE:

1. **Validate**: Confirm the sample, group and covariate columns exist, counts are non-negative integers (`layers["counts"]` preferred over `X`), and each covariate is constant within every sample. Stop with a clear error otherwise.
2. **Aggregate**: For each cell type, sum counts per sample. Drop samples with fewer than `--min-cells` cells and record them.
3. **Guard replicates**: For each cell type, check every level of each replicate covariate (default: the `--contrast` factor when `--contrast` is given, otherwise all `--covariates`) has at least `--min-samples-per-level` samples; otherwise skip the cell type and record the reason.
4. **Write**: `pseudobulk/<safe_name>_counts.csv` (first column `gene`, one column per sample) and `<safe_name>_metadata.csv` (`sample_id`, covariates, `n_cells`), plus the summary table, report, `result.json` and reproducibility bundle.
5. **Hand off**: Tell the user the printed `rnaseq` command per cell type. The agent chooses the formula and contrast from the study design and confirms them with the user.

**Freedom level guidance:**
- Steps 1 to 4 are prescriptive: do not change thresholds or sum normalised values.
- Step 5 is interpretive: choose `--design-formula` and `--contrast` from the metadata, typically a paired design such as `~ donor + condition`.

## CLI Reference

```bash
# Standard usage
uv run python clawbio.py run scrna-pseudobulk \
  --input /abs/path/annotated.h5ad --output /abs/path/pseudobulk_out \
  --sample-key sample --group-key cell_type --covariates donor,condition \
  --design-formula "~ donor + condition" --contrast "condition,stim,ctrl"

# Subset of cell types and a stricter filter
uv run python clawbio.py run scrna-pseudobulk --input annotated.h5ad --output out \
  --groups "CD14+ Monocytes,CD4 T" --min-cells 50

# Demo mode
uv run python clawbio.py run scrna-pseudobulk --demo --output /abs/path/demo_out
```

Flags: `--sample-key`, `--group-key`, `--groups`, `--covariates`, `--min-cells` (30), `--min-samples-per-level` (2), `--replicate-covariates`, `--layer`, `--design-formula` (only printed in the report), `--contrast` (printed in the report; its factor, e.g. `condition` in `condition,stim,ctrl`, also becomes the default `--replicate-covariates`, so a donor missing from one cell type does not skip that cell type).

## Demo

```bash
uv run python clawbio.py run scrna-pseudobulk --demo --output /abs/path/demo_out
```

Expected output: two cell types written (synthetic Monocytes and T cells, 8 samples each) and the synthetic Rare DC type skipped because every sample has 8 cells, below `--min-cells 30`.

## Algorithm / Methodology

1. **Counts**: use `layers["counts"]` if present, else `X`; reject non-integer values.
2. **Group**: split cells by `--group-key`, then by `--sample-key`.
3. **Sum**: add the raw counts of all cells in each sample x cell type, gene by gene. The total count is conserved and the result does not depend on cell order.
4. **Filter**: `--min-cells` (default 30) on cells per sample x cell type, then `--min-samples-per-level` (default 2) per covariate level.

**Key thresholds / parameters**:
- `--min-cells` 30: common pseudobulk practice; very small pseudobulk samples are noisy (see Squair et al. 2021).
- `--min-samples-per-level` 2: a level with one sample has no replicate to estimate variance.

## Example Queries

- "Pseudobulk my annotated PBMC dataset by donor and condition"
- "Make DESeq2-ready matrices per cell type from annotated.h5ad"
- "Run donor-level differential expression for each cell type, stim vs control"

## Example Output

```markdown
# scRNA Pseudobulk Report

## Summary
- Cell types written: **2**; skipped: **1**; sample x cell type combinations dropped: **8**

| Cell type | Samples | Cells |
|---|---|---|
| synthetic Monocytes | 8 | 360 |
| synthetic T cells | 8 | 400 |

## Skipped cell types
- **synthetic Rare DC**: no sample reached --min-cells 30
```

## Output Structure

```
output_directory/
├── report.md              # Summary, skipped cell types, rnaseq commands
├── result.json            # Machine-readable results
├── tables/
│   └── pseudobulk_summary.csv
├── pseudobulk/
│   ├── <cell_type>_counts.csv     # genes x samples, first column gene
│   └── <cell_type>_metadata.csv   # sample_id, covariates, n_cells
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Dependencies

**Required**:
- `anndata` >= 0.10; read `.h5ad`
- `pandas`, `numpy`, `scipy`; aggregation and CSV output

## Gotchas

- **Normalised data**: You will want to aggregate `X` because it is the default matrix. Do not. After `normalize_total` and `log1p`, `X` holds non-integers and the skill rejects it. Keep raw counts in `layers["counts"]` before preprocessing.
- **Cells as replicates**: You will want to test cells directly because there are thousands of them. Do not. Replicates are donors or samples, so always carry a donor column and use a design such as `~ donor + condition`.
- **Pooled versus per-sample covariates**: A covariate that varies inside one sample (for example `cluster`) cannot be a covariate. The skill errors; aggregate by sample x cluster by changing `--group-key` instead.
- **Rare cell types disappear**: Cell types with few cells per sample are dropped or skipped by design and listed in the report. Do not lower `--min-cells` to rescue them without telling the user the DE will be noisy.
- **Low-confidence labels**: Pseudobulk inherits the cell type labels. Wrong labels (for example from CellTypist) give mislabelled DE, so check annotations first.
- **Paths in the printed command**: The commands use `$OUT` and `$DE_OUT` placeholders. `clawbio.py run` executes skills from another working directory, so pass absolute paths.

## Safety

- **Local-first**: No data leaves the machine.
- **Disclaimer**: Every report includes the ClawBio medical disclaimer.
- **Audit trail**: `reproducibility/` records the command, environment and output checksums.
- **No hallucinated science**: The skill sums counts and filters; it never imputes or normalises values.

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes. The agent must NOT override `--min-cells`, edit the matrices by hand, or invent a design formula the metadata cannot support.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- an annotated `.h5ad` is given together with "pseudobulk" or "per cell type DE" wording

**Chaining partners**:
- `scrna`, `scrna-embedding`, `scrna-annotate`: produce the annotated `.h5ad` that feeds this skill.
- `rnaseq`: consumes `<cell_type>_counts.csv` and `<cell_type>_metadata.csv` for PyDESeq2.
- `diffviz`: visualises the resulting DE tables.

## Maintenance

- **Review cadence**: Re-evaluate when the `rnaseq` input contract or AnnData format changes.
- **Staleness signals**: new AnnData layer conventions, changes to the `rnaseq` CLI.
- **Deprecation**: Archive to `skills/_deprecated/` if `rnaseq` gains native pseudobulk support.

## Citations

- [Squair et al. 2021, Nature Communications](https://doi.org/10.1038/s41467-021-25960-2); pseudobulk methods outperform cell-level tests.
- [Kang et al. 2018, Nature Biotechnology](https://doi.org/10.1038/nbt.4042); PBMC ctrl vs IFN-β dataset used to validate this skill.
