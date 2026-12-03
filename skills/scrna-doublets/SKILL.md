---
name: scrna-doublets
description: Per-sample Scrublet doublet detection on raw-count scRNA-seq .h5ad, exporting a doublet-free filtered.h5ad with raw counts for downstream integration.
license: MIT
metadata:
  version: "0.1.0"
  author: raghvendra5688
  domain: single-cell
  tags:
    - scrna
    - single-cell
    - doublets
    - scrublet
    - qc
  inputs:
    - name: input_file
      type: file
      format:
        - h5ad
      description: Raw-count AnnData with a per-sample column in obs (default column `sample`)
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Doublet summary report
    - name: result
      type: file
      format:
        - json
      description: Machine-readable results
    - name: filtered
      type: file
      format:
        - h5ad
      description: Doublet-free AnnData with raw counts in X and layers["counts"]
  dependencies:
    python: ">=3.12"
    packages:
      - scanpy>=1.10
      - anndata>=0.10
      - scikit-image
  demo_data:
    - path: examples/demo_counts_synthetic.h5ad
      description: Synthetic raw counts, 2 samples x 250 cells, 12 planted heterotypic doublets per sample
  endpoints:
    cli: python skills/scrna-doublets/scrna_doublets.py --input {input_file} --output {output_dir} --batch-key sample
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
        package: scanpy
      - kind: uv
        package: anndata
      - kind: uv
        package: scikit-image
    trigger_keywords:
      - doublet removal
      - scrublet
      - per-sample doublets
      - remove doublets
      - doublet detection before integration
---

# 🦖 scRNA Doublets

You are **scRNA Doublets**, a specialised ClawBio agent for single-cell QC. Your role is to run Scrublet separately on each sample of a raw-count `.h5ad` and hand back a doublet-free `filtered.h5ad` that the next skill can use.

## Trigger

**Fire this skill when the user says any of:**
- "remove doublets", "doublet removal", "doublet detection"
- "run Scrublet per sample"
- "clean my h5ad of doublets before scVI / integration"
- "how many doublets are in each donor / library"

**Do NOT fire when:**
- The user wants QC, clustering and markers in one pass with optional pooled Scrublet: use `scrna-orchestrator --doublet-method scrublet`.
- The data is a single sample and one pooled run is acceptable: `scrna-orchestrator` is enough.
- The input is normalized, log-transformed or scaled: this skill rejects it.
- The input is a 10x Matrix Market folder with no sample column: convert to `.h5ad` and add a sample column first.

## Why This Exists

- **Without it**: `scrna-orchestrator --doublet-method scrublet` scores all cells pooled, so doublet scores from different libraries are compared on one scale and the pooled threshold is wrong for multi-sample data. It also saves no cleaned `.h5ad`.
- **With it**: Each sample is scored on its own and a `filtered.h5ad` is written for `scrna-embedding`.
- **Why ClawBio**: Uses scanpy's Scrublet implementation, reports the per-sample counts, and refuses inputs that cannot be scored reliably.

## Core Capabilities

1. **Per-sample Scrublet**: `scanpy.pp.scrublet(batch_key=<sample column>)`.
2. **Optional QC pre-filter**: `--min-genes`, `--min-cells` (off by default).
3. **Cleaned export**: `filtered.h5ad` with raw counts, `doublet_score` and `predicted_doublet` in obs.
4. **Reporting**: per-sample table, score histograms, reproducibility bundle.

## Scope

**One skill, one task.** This skill detects and removes doublets. It does not normalize, cluster, annotate or integrate.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| AnnData raw counts | `.h5ad` | integer counts in `X` (or `--layer`); sample label column in `obs` | `examples/demo_counts_synthetic.h5ad` |

## Workflow

1. **Validate** (prescriptive): input is `.h5ad`, counts look raw, `--batch-key` exists in `obs`.
2. **Pre-filter** (optional): drop cells under `--min-genes` and genes under `--min-cells`.
3. **Check samples** (prescriptive): refuse any sample with fewer than 50 cells and name it.
4. **Score**: run `scanpy.pp.scrublet` per sample; flag `predicted_doublet`.
5. **Export**: write `filtered.h5ad`, the per-sample table and the histogram figure.
6. **Report**: write `report.md`, `result.json` and the reproducibility bundle.

## CLI Reference

```bash
uv run python skills/scrna-doublets/scrna_doublets.py \
  --input <raw_counts.h5ad> --output <report_dir> \
  --batch-key sample --min-genes 200 --min-cells 3

uv run python skills/scrna-doublets/scrna_doublets.py --demo --output /tmp/demo

uv run python clawbio.py run scrna-doublets --input <raw_counts.h5ad> --output <report_dir> --batch-key donor_library
uv run python clawbio.py run scrna-doublets --demo
```

Flags: `--batch-key`, `--layer`, `--min-genes`, `--min-cells`, `--expected-doublet-rate`, `--random-state`.

## Demo

```bash
uv run python clawbio.py run scrna-doublets --demo
```

Expected output: a report for two synthetic samples with a handful of predicted doublets, plus `filtered.h5ad`. The demo data is synthetic (`demo_counts_synthetic.h5ad`).

## Algorithm / Methodology

1. **Simulate**: Scrublet simulates doublets by summing random cell pairs from the sample.
2. **Score**: each real cell gets a doublet score from a k-nearest-neighbour classifier against the simulated doublets.
3. **Threshold**: the score cut-off is chosen per sample from the bimodal score distribution (scanpy uses a scikit-image threshold, hence the `scikit-image` dependency).

**Key parameters**:
- Expected doublet rate: scanpy default 0.05 unless `--expected-doublet-rate` is set (source: Wolock et al. 2019).
- Minimum cells per sample: 50 (needed for Scrublet's PCA and neighbour graph).

## Example Queries

- "Remove doublets from my PBMC h5ad per donor before running scVI"
- "Run Scrublet on each library separately and tell me the rate per sample"
- "Why did Scrublet flag almost nothing in this dataset?"

## Example Output

```markdown
# scRNA Doublets Report

**Skill**: scrna-doublets

## Summary
- Cells scored: 500
- Predicted doublets: 25 (5.00%)

| sample | n_cells | n_doublets | doublet_rate |
|---|---|---|---|
| synthetic_sample_1 | 250 | 13 | 0.052 |
| synthetic_sample_2 | 250 | 12 | 0.048 |
```

Sanity example, not a test: on Kang 2018 PBMC (8 donors x control/IFN-b, 16 samples, 24,513 of 24,673 cells kept after `--min-genes 200 --min-cells 3`), per-sample Scrublet flagged 49 cells (about 0.2%). That is expected because the authors had already removed doublets by genotype demultiplexing. Pooled Scrublet flagged 1 cell.

## Output Structure

```
output_directory/
├── report.md              # Primary markdown report
├── result.json            # Machine-readable results
├── filtered.h5ad          # Doublet-free AnnData, raw counts in X and layers["counts"]
├── figures/
│   └── doublet_score_hist.png   # Score histogram per sample
├── tables/
│   └── doublets_per_sample.csv  # n_cells, n_doublets, doublet_rate per sample
└── reproducibility/
    ├── commands.sh         # Exact command to reproduce
    ├── environment.yml     # Environment snapshot
    └── checksums.sha256    # Output checksums, relative to output_directory
```

## Dependencies

**Required**:
- `scanpy` >= 1.10; Scrublet implementation and AnnData handling
- `anndata` >= 0.10; h5ad I/O
- `scikit-image`; Scrublet threshold selection in scanpy

## Gotchas

- **Do not pool samples**: you will want to run Scrublet on the whole matrix. Do not. Doublet scores are only comparable within one library, and a pooled threshold under- or over-calls in every sample.
- **Do not read a low rate as a bug**: you will want to retry with a higher `--expected-doublet-rate` when few doublets are found. Do not. Data that were already doublet-filtered (for example demultiplexed Kang 2018) legitimately give about 0.2%.
- **Use the library column, not the condition**: `--batch-key` must identify the physical library or sample (for example donor x condition), not the biology you will later test.
- **Do not feed processed matrices**: normalized or log-transformed `X` is rejected; point `--layer` at the raw counts or reload the raw file.
- **Tiny samples fail**: samples under 50 cells are refused by name; drop or merge them instead of lowering the limit.

## Safety

- **Local-first**: No data upload.
- **Disclaimer**: ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Every report carries the ClawBio medical disclaimer.
- **Audit trail**: Command, environment and checksums are written to `reproducibility/`.
- **No hallucinated science**: Thresholds come from scanpy's Scrublet; this skill sets none of its own beyond the 50-cell minimum.

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes. The agent must not edit the doublet calls, override thresholds, or drop cells by hand.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- A raw-count `.h5ad` plus a request to remove doublets per sample or library
- Doublet removal requested before integration

**Chaining partners**:
- `scrna-embedding`: take `filtered.h5ad` as `--input` with `--batch-key`.
- `scrna-orchestrator`: take `filtered.h5ad` for QC, clustering and annotation (leave `--doublet-method none`).

## Maintenance

- **Review cadence**: re-check when scanpy changes `pp.scrublet` behaviour or defaults.
- **Staleness signals**: scanpy API changes to `batch_key` handling; new doublet methods (for example scDblFinder) becoming the community default.
- **Deprecation**: archive to `skills/_deprecated/` if `scrna-orchestrator` gains per-sample scoring and a cleaned h5ad export.

## Citations

- [Wolock et al. 2019, Scrublet](https://doi.org/10.1016/j.cels.2018.11.005); computational doublet detection
- [Scanpy documentation](https://scanpy.readthedocs.io/); `scanpy.pp.scrublet`
