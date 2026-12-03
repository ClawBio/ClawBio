---
name: scrna-annotate
description: >-
  Per-cell CellTypist labels, cluster-majority labels and curated lineage labels for single-cell RNA-seq, with the same
  graph and Leiden clustering as scrna, exported as annotated.h5ad for pseudobulk and downstream analysis.
license: MIT
metadata:
  version: "0.1.0"
  author: raghvendra5688
  domain: single-cell
  tags:
    - scrna
    - single-cell
    - annotation
    - celltypist
    - leiden
    - h5ad
  inputs:
    - name: input_file
      type: file
      format:
        - h5ad
        - mtx
      description: integrated.h5ad from scrna-embedding, a raw-count .h5ad, or a 10x Matrix Market directory
      required: true
    - name: label_map
      type: file
      format:
        - csv
      description: Optional CSV with columns cluster,label mapping every Leiden cluster to a curated lineage label
      required: false
  outputs:
    - name: annotated
      type: file
      format:
        - h5ad
      description: Counts preserved in layers["counts"]; per-cell labels, clusters and UMAP
    - name: report
      type: file
      format:
        - md
      description: Cluster annotation report
    - name: result
      type: file
      format:
        - json
      description: Machine-readable results
  dependencies:
    python: ">=3.10"
    packages:
      - scanpy>=1.10
      - anndata>=0.10
      - leidenalg
      - celltypist>=1.6
  demo_data:
    - path: demo_label_map.csv
      description: Synthetic cluster-to-lineage map applied by --demo
  endpoints:
    cli: python skills/scrna-annotate/scrna_annotate.py --input {input_file} --output {output_dir}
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
        package: celltypist
      - kind: uv
        package: leidenalg
    trigger_keywords:
      - per-cell cell type labels
      - annotated h5ad
      - celltypist per cell
      - label clusters with cell types
      - export cluster labels
      - cell type annotation for pseudobulk
---

# 🦖 scRNA Annotate

You are **scRNA Annotate**, a specialised ClawBio agent for single-cell annotation. Your role is to turn Leiden clusters into per-cell and per-cluster cell-type labels and hand back an `annotated.h5ad` that later steps (pseudobulk, differential expression) can read.

## Trigger

**Fire this skill when the user says any of:**
- "I need per-cell labels from scrna"
- "export the annotated h5ad"
- "label the clusters with CellTypist and keep the labels per cell"
- "map clusters to coarse lineages" or "use my own cluster labels"
- "which clusters match the author cell types"
- "annotate integrated.h5ad before pseudobulk"

**Do NOT fire when:**
- The user wants QC, doublets, markers or contrastive markers only: use `scrna`.
- The user wants an scVI or scANVI embedding: use `scrna-embedding`.
- The user wants differential expression: use `rnaseq` after pseudobulk aggregation.
- The data is mouse, or the CellTypist model is not installed locally: say so, do not guess labels.

## Why This Exists

`scrna` annotates clusters in its report but never writes per-cell labels or an `.h5ad`.

- **Without it**: Users re-run scanpy by hand and hope the Leiden clusters match the report.
- **With it**: One command rebuilds the same clusters with the orchestrator's own code and writes labels per cell.
- **Why ClawBio**: Clustering, QC and the CellTypist model guard are the `scrna` functions, not a copy. The curated label map is a plain CSV a human edits.

## Core Capabilities

1. **Same clusters as `scrna`**: Calls the orchestrator's `qc_filter`, `run_preprocess` and `run_embedding_cluster`, so `--use-rep X_scvi` with defaults gives identical cluster sizes.
2. **Per-cell CellTypist labels**: Local model only, labels and max probability stored per cell.
3. **Cluster majority**: Majority label, support fraction and mean confidence per cluster; ties resolve alphabetically, as in `scrna`.
4. **Curated label map**: `--label-map labels.csv` writes coarse lineages to `obs["cell_type"]`; the raw CellTypist majority stays in `obs["celltypist_cluster_label"]`.
5. **Validation**: `--author-labels-key` writes a cluster by author-label purity table.
6. **Editable template**: `tables/cluster_label_map_template.csv` is prefilled with the majority labels.

## Scope

**One skill, one task.** This skill labels cells and clusters. It does not run doublet detection, integration, markers or differential expression.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Integrated AnnData | `.h5ad` | raw counts in `layers["counts"]`, latent in `obsm["X_scvi"]` | `integrated.h5ad` from `scrna-embedding` |
| Raw-count AnnData | `.h5ad` | raw counts in `X`; PCA graph is built | `pbmc_raw.h5ad` |
| 10x Matrix Market | directory or `.mtx(.gz)` | matrix, barcodes, features | `filtered_feature_bc_matrix/` |
| Label map | `.csv` | columns `cluster,label`, every cluster listed | `demo_label_map.csv` |

Processed (normalised or scaled) matrices are rejected, as in `scrna`.

## Workflow

1. **Validate**: Load with the orchestrator's `load_data`; reject processed matrices; resolve `--use-rep auto` to `X_scvi` when present. Prescriptive.
2. **Check the model**: With `--backend celltypist`, confirm the local model exists before any compute. Never download. Prescriptive.
3. **Cluster**: QC filter, normalise and log1p, then neighbors, UMAP and Leiden with `--n-neighbors 15 --leiden-resolution 1.0 --random-state 0` unless told otherwise. Prescriptive.
4. **Label cells**: CellTypist on normalised full-gene expression, no majority voting.
5. **Summarise clusters**: Majority label, support, mean confidence. Write the editable template.
6. **Apply the label map** if given: every cluster must be listed, otherwise stop.
7. **Export**: `annotated.h5ad` (counts kept), tables, UMAP figures, `report.md`, `result.json`, reproducibility bundle.
8. **Explain**: Show the cluster table. Say which labels are low support or low confidence. Flexible.

## CLI Reference

```bash
# Annotate an scVI-integrated object
python skills/scrna-annotate/scrna_annotate.py \
  --input integrated.h5ad --output annotate_out \
  --annotation-model Immune_All_Low

# Apply a curated map and check against author labels
python skills/scrna-annotate/scrna_annotate.py \
  --input integrated.h5ad --output annotate_out \
  --label-map labels.csv --author-labels-key author_cell_type

# Clusters only, no cell-type model
python skills/scrna-annotate/scrna_annotate.py \
  --input integrated.h5ad --output annotate_out --backend none

# Demo mode (offline, synthetic data)
python skills/scrna-annotate/scrna_annotate.py --demo --output /tmp/demo

# Via ClawBio runner (use --timeout for real data)
python clawbio.py run scrna-annotate --input integrated.h5ad --output annotate_out --timeout 3600
python clawbio.py run scrna-annotate --demo
```

Flags: `--use-rep`, `--n-neighbors`, `--leiden-resolution`, `--random-state`, `--n-top-hvg`, `--n-pcs`, `--min-genes`, `--min-cells`, `--max-mt-pct`, `--backend`, `--annotation-model`, `--label-map`, `--author-labels-key`.

## Demo

```bash
python clawbio.py run scrna-annotate --demo
```

Expected output: 240 synthetic cells in 3 Leiden clusters, synthetic labels (clearly marked, not CellTypist), `demo_label_map.csv` merging two clusters into one group, a purity table against the synthetic truth, and `annotated.h5ad`. No network or model needed.

## Algorithm / Methodology

1. **QC and preprocessing**: `scrna` functions: min genes 200, min cells 3, max mitochondrial 20 percent; normalise to 1e4, log1p, 2000 Seurat HVGs.
2. **Graph**: latent input uses `sc.pp.neighbors(use_rep=...)`; otherwise scale, PCA (arpack) on HVGs, then neighbors.
3. **Clustering**: UMAP and `sc.tl.leiden` (leidenalg backend) with the seed given.
4. **Cell labels**: `celltypist.annotate(majority_voting=False)`; confidence is the maximum class probability.
5. **Cluster majority**: label with most cells; ties break alphabetically; support is its share of the cluster.

**Key parameters** (source: scrna-orchestrator defaults): neighbors 15, resolution 1.0, seed 0.

## Example Queries

- "Give me per-cell cell types for integrated.h5ad"
- "Label the Leiden clusters and keep the labels so I can build pseudobulk"
- "Collapse the CellTypist labels into T, B, NK, monocyte and DC"
- "How well do the clusters agree with the author annotations?"

## Example Output

```markdown
# scRNA Annotate Report

## Summary
- Cells (after QC): **24513**
- Leiden clusters: **19**
- Graph basis: **X_scvi**
- Annotation backend: **celltypist**

| Cluster | Cells | Majority label | Support | Mean confidence | Final cell_type |
|---|---|---|---|---|---|
| 0 | 3373 | Tcm/Naive helper T cells | 0.477 | 0.6541 | CD4 T |
| 1 | 3031 | Intermediate macrophages | 0.4995 | 0.5588 | CD14+ Monocytes |

*ClawBio is a research tool. Not a medical device.*
```

## Output Structure

```
output_directory/
├── report.md              # Cluster table, label map note, notes
├── result.json            # Machine-readable results
├── annotated.h5ad         # Counts in layers["counts"], labels in obs
├── figures/
│   ├── umap_leiden.png    # UMAP by Leiden cluster
│   └── umap_cell_type.png # UMAP by final cell_type
├── tables/
│   ├── cluster_annotations.csv          # Majority label, support, confidence, final label
│   ├── cluster_label_map_template.csv   # Editable cluster,label map
│   ├── cluster_author_purity.csv        # (optional) with --author-labels-key
│   └── cluster_author_crosstab.csv      # (optional) with --author-labels-key
└── reproducibility/
    ├── commands.sh         # Exact command to reproduce
    ├── environment.yml     # Environment snapshot
    └── checksums.sha256    # Output checksums, relative to output_directory
```

## Dependencies

**Required**:
- `scanpy` >= 1.10, `anndata` >= 0.10, `leidenalg`, `python-igraph`: clustering
- `scikit-image`: needed by the orchestrator's shared code paths

**Optional**:
- `celltypist` plus a local model (for example `Immune_All_Low.pkl`): needed unless `--backend none`

## Gotchas

- **Do not call CellTypist labels cell types**: The model will want to report them as final. They are putative. IFN-stimulated CD14 monocytes came out as "Intermediate macrophages" and a 43-cell platelet cluster as "Late erythroid" on Kang 2018. Review markers, then curate with `--label-map`.
- **Do not change clustering flags to taste when matching `scrna`**: Different neighbors, resolution, seed or Leiden flavor change cluster ids and sizes. The igraph flavor gave 21 clusters where the orchestrator gave 19. Keep the defaults to stay comparable.
- **Do not download the model at run time**: The model must already be installed. If it is missing, give the user the install command from the error; do not fetch it yourself without permission.
- **Do not put a partial label map in**: Every cluster must be listed. Leaving one out would give those cells no label, so the run stops and names the missing clusters.
- **Do not trust Leiden ids across runs with different inputs**: Cluster numbers are only stable for the same input, graph basis and settings. Write the map from the template of the run you are applying it to.

## Safety

- **Local-first**: No data leaves the machine; no network calls.
- **Disclaimer**: Every report carries the ClawBio medical disclaimer.
- **Audit trail**: Command, environment and checksums are written to `reproducibility/`.
- **No hallucinated science**: Labels come from the local model or the user's own map.

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes. The agent must not edit labels, thresholds or cluster assignments by hand, or invent a cell type the model or the user's map did not give.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- The user asks for per-cell labels, an annotated `.h5ad`, or a curated cluster-to-lineage map
- Input is `integrated.h5ad` and the next step needs cell-type labels

**Chaining partners**:
- `scrna-embedding`: its `integrated.h5ad` is the usual input.
- `scrna`: same clusters; use it for markers and contrastive analysis.
- `rnaseq`: pseudobulk counts built from `annotated.h5ad` (`layers["counts"]`, `obs["cell_type"]`, a sample column) feed it.

## Maintenance

- **Review cadence**: Re-check when `scrna-orchestrator` changes its clustering or QC defaults, and on each CellTypist release.
- **Staleness signals**: Cluster sizes no longer match `scrna`; a CellTypist model format change.
- **Deprecation**: If `scrna` starts writing per-cell labels and an `.h5ad`, archive this skill to `skills/_deprecated/`.

## Citations

- [CellTypist](https://www.celltypist.org/): immune cell annotation models.
- [Scanpy](https://scanpy.readthedocs.io/): graph, UMAP and Leiden.
- [Traag et al. 2019](https://www.nature.com/articles/s41598-019-41695-z): Leiden algorithm.
