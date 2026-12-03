#!/usr/bin/env python3
"""ClawBio scRNA Annotate: per-cell CellTypist labels, cluster majority, curated label map.

Closes the gap that `scrna` (scrna-orchestrator) writes reports but no per-cell
labels: it rebuilds the orchestrator's graph and Leiden clustering with the same
code, labels every cell with a local CellTypist model, and exports `annotated.h5ad`.

Usage:
    python scrna_annotate.py --input integrated.h5ad --output out_dir
    python scrna_annotate.py --demo --output out_dir
"""

from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

_PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.report import (  # noqa: E402
    generate_report_footer,
    generate_report_header,
    skill_version,
    write_result_json,
)
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)
from clawbio.common.scrna_io import compute_input_checksum  # noqa: E402

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "scrna-annotate"
DEMO_LABEL_MAP = SKILL_DIR / "demo_label_map.csv"
DEFAULT_MODEL = "Immune_All_Low"

_ORCH_MODULE = None


def _orchestrator():
    """Load scrna-orchestrator once so graph, clustering and QC are the same code."""
    global _ORCH_MODULE
    if _ORCH_MODULE is None:
        path = SKILL_DIR.parent / "scrna-orchestrator" / "scrna_orchestrator.py"
        spec = importlib.util.spec_from_file_location("scrna_orchestrator_for_annotate", path)
        if spec is None or spec.loader is None:
            raise RuntimeError(f"Cannot load scrna-orchestrator from {path}")
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        _ORCH_MODULE = module
    return _ORCH_MODULE


def _resolve_model(model_name: str) -> Path:
    """Locate a CellTypist model on disk. Never downloads."""
    orch = _orchestrator()
    return orch.resolve_celltypist_model_path(orch._import_celltypist(), model_name)


def _predict_celltypist(adata_norm, model_name: str) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Per-cell CellTypist labels and confidences from normalised, log1p expression."""
    orch = _orchestrator()
    celltypist = orch._import_celltypist()
    model_path = orch.resolve_celltypist_model_path(celltypist, model_name)
    model = celltypist.models.Model.load(str(model_path))

    overlap = int(np.isin(np.asarray(adata_norm.var_names, dtype=object), model.features).sum())
    if overlap == 0:
        raise RuntimeError(
            "CellTypist needs human gene symbols overlapping the local model. "
            f"Found 0 overlapping genes with {model_path.name}."
        )
    work = adata_norm.copy()
    work.var_names_make_unique()
    result = celltypist.annotate(work, model=model, majority_voting=False)
    labels = result.predicted_labels["predicted_labels"].reindex(work.obs_names)
    confidence = result.probability_matrix.max(axis=1).reindex(work.obs_names)
    frame = pd.DataFrame({"label": labels.astype(str).to_numpy(), "confidence": confidence.to_numpy()},
                         index=work.obs_names)
    return frame, {"backend": "celltypist", "model": model_path.name, "overlap_genes": overlap}


def _synthetic_predict(adata) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Offline demo labels taken from the synthetic ground truth. Not CellTypist."""
    truth = adata.obs["demo_truth"].astype(str)
    names = {t: f"Synthetic type {chr(65 + i)}" for i, t in enumerate(sorted(truth.unique()))}
    frame = pd.DataFrame({"label": truth.map(names).to_numpy(), "confidence": 1.0}, index=adata.obs_names)
    return frame, {"backend": "synthetic-demo", "model": "none (synthetic ground-truth labels)", "overlap_genes": 0}


def summarise_clusters(
    clusters: pd.Series, labels: pd.Series, confidence: pd.Series, model_name: str
) -> pd.DataFrame:
    """Cluster-majority label, support fraction and mean confidence (orchestrator rules)."""
    return _orchestrator().aggregate_cluster_annotations(clusters, labels, confidence, model_name)


def load_label_map(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, dtype=str)
    if not {"cluster", "label"} <= set(frame.columns):
        raise ValueError("Label map must have columns: cluster,label")
    frame = frame[["cluster", "label"]].copy()
    frame["cluster"] = frame["cluster"].str.strip()
    frame["label"] = frame["label"].fillna("").str.strip()
    if (frame["label"] == "").any():
        raise ValueError("Label map has empty labels: " + ", ".join(frame.loc[frame["label"] == "", "cluster"]))
    if frame["cluster"].duplicated().any():
        raise ValueError("Label map lists a cluster more than once.")
    return frame


def apply_label_map(clusters: pd.Series, mapping: pd.DataFrame) -> pd.Series:
    """Map every cell's cluster to its curated label; every cluster must be listed."""
    lookup = dict(zip(mapping["cluster"].astype(str), mapping["label"].astype(str)))
    present = sorted(set(clusters.astype(str)), key=_orchestrator()._cluster_sort_key)
    missing = [c for c in present if c not in lookup]
    if missing:
        raise ValueError("Label map is missing clusters: " + ", ".join(missing))
    return clusters.astype(str).map(lookup)


def author_purity(clusters: pd.Series, author: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    crosstab = pd.crosstab(clusters.astype(str), author.astype(str))
    order = sorted(crosstab.index, key=_orchestrator()._cluster_sort_key)
    crosstab = crosstab.loc[order]
    summary = pd.DataFrame(
        {
            "cluster": crosstab.index,
            "n_cells": crosstab.sum(axis=1).to_numpy(),
            "top_author_label": crosstab.idxmax(axis=1).to_numpy(),
            "purity": (crosstab.max(axis=1) / crosstab.sum(axis=1)).round(4).to_numpy(),
        }
    )
    return summary, crosstab


def _plot_umap(adata, key: str, path: Path, title: str) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import scanpy as sc

    fig, ax = plt.subplots(figsize=(7, 5.5))
    sc.pl.umap(adata, color=key, ax=ax, show=False, title=title, legend_loc="right margin", frameon=False)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def _build_repro(args: argparse.Namespace, output_dir: Path) -> ReproCommand:
    cli: list[Any] = []
    if args.demo:
        cli.append("--demo")
    else:
        cli += ["--input", ReproPath(Path(args.input).resolve(), "auto")]
    cli += ["--output", ReproPath(output_dir, "output_dir")]
    defaults = {"use_rep": "auto", "n_neighbors": 15, "leiden_resolution": 1.0, "random_state": 0,
                "n_top_hvg": 2000, "n_pcs": 50, "min_genes": 200, "min_cells": 3, "max_mt_pct": 20.0,
                "annotation_model": DEFAULT_MODEL, "backend": "celltypist"}
    for key, default in defaults.items():
        value = getattr(args, key)
        if value != default:
            cli += [f"--{key.replace('_', '-')}", str(value)]
    if args.label_map and not args.demo:
        cli += ["--label-map", ReproPath(Path(args.label_map).resolve(), "auto")]
    if args.author_labels_key and not args.demo:
        cli += ["--author-labels-key", args.author_labels_key]
    return ReproCommand(script_path=Path("skills/scrna-annotate/scrna_annotate.py"), args=cli,
                        comment="Reproduce this scrna-annotate run")


def _render_report(*, header: str, summary: dict[str, Any], annotations: pd.DataFrame,
                   label_map_note: str, purity: pd.DataFrame | None, notes: list[str]) -> str:
    lines = [header, "## Summary", ""]
    for key, value in summary.items():
        lines.append(f"- {key}: **{value}**")
    lines += ["", "## Cluster annotations", "",
              "| Cluster | Cells | Majority label | Support | Mean confidence | Final cell_type |",
              "|---|---|---|---|---|---|"]
    for row in annotations.itertuples(index=False):
        lines.append(f"| {row.cluster} | {row.n_cells} | {row.predicted_cell_type} | "
                     f"{row.support_fraction} | {row.mean_confidence} | {row.cell_type} |")
    lines += ["", f"Label map: {label_map_note}", ""]
    if purity is not None:
        lines += ["## Agreement with author labels", "",
                  "| Cluster | Cells | Top author label | Purity |", "|---|---|---|---|"]
        for row in purity.itertuples(index=False):
            lines.append(f"| {row.cluster} | {row.n_cells} | {row.top_author_label} | {row.purity} |")
        lines.append("")
    if notes:
        lines += ["## Notes", ""] + [f"- {n}" for n in notes] + [""]
    lines += ["## Outputs", "", "- `annotated.h5ad` (counts in `layers['counts']`, labels in `obs`)",
              "- `tables/cluster_annotations.csv`", "- `tables/cluster_label_map_template.csv` (edit, then re-run with `--label-map`)",
              "- `figures/umap_leiden.png`, `figures/umap_cell_type.png`",
              "- `reproducibility/commands.sh`, `environment.yml`, `checksums.sha256`", ""]
    return "\n".join(lines) + generate_report_footer()


def run_pipeline(args: argparse.Namespace) -> dict[str, Any]:
    orch = _orchestrator()
    output_dir = Path(args.output)
    figures_dir, tables_dir = output_dir / "figures", output_dir / "tables"
    for d in (output_dir, figures_dir, tables_dir):
        d.mkdir(parents=True, exist_ok=True)

    notes: list[str] = []
    if args.demo:
        adata = orch.build_demo_adata(args.random_state)
        input_source, resolved_rep, counts_layer = None, "", ""
        label_map_path = DEMO_LABEL_MAP
        author_key = args.author_labels_key or "demo_truth"
        backend = "synthetic-demo"
        notes.append("Demo mode: synthetic counts and synthetic labels. These are NOT CellTypist predictions.")
    else:
        if not args.input:
            raise ValueError("Provide --input <h5ad|10x> or --demo.")
        adata, _, _, _, input_source, ctx = orch.load_data(args.input, False, args.random_state, use_rep=args.use_rep)
        resolved_rep, counts_layer = ctx["resolved_use_rep"], ctx["counts_layer"]
        label_map_path = Path(args.label_map) if args.label_map else None
        author_key = args.author_labels_key
        backend = args.backend
        if author_key and author_key not in adata.obs.columns:
            raise ValueError(f"--author-labels-key '{author_key}' not found in adata.obs")
        if backend == "celltypist":
            _resolve_model(args.annotation_model)

    label_map = load_label_map(label_map_path) if label_map_path else None

    adata_qc, qc_stats = orch.qc_filter(adata, min_genes=args.min_genes, min_cells=args.min_cells,
                                        max_mt_pct=args.max_mt_pct)
    adata_norm, adata_hvg, n_hvg = orch.run_preprocess(adata_qc, n_top_hvg=args.n_top_hvg)
    graph_input = adata_norm if resolved_rep else adata_hvg
    adata_graph, n_pcs_eff = orch.run_embedding_cluster(
        graph_input, n_pcs=args.n_pcs, n_neighbors=args.n_neighbors,
        leiden_resolution=args.leiden_resolution, random_state=args.random_state, use_rep=resolved_rep)
    adata_norm = orch.attach_leiden_labels(adata_graph, adata_norm)
    clusters = adata_norm.obs["leiden"].astype(str)

    if backend == "synthetic-demo":
        cells, meta = _synthetic_predict(adata_norm)
    elif backend == "celltypist":
        cells, meta = _predict_celltypist(adata_norm, args.annotation_model)
    else:
        cells = pd.DataFrame({"label": ("cluster_" + clusters).to_numpy(), "confidence": np.nan},
                             index=adata_norm.obs_names)
        meta = {"backend": "none", "model": "none (cluster ids only)", "overlap_genes": 0}
        notes.append("Backend 'none': no cell-type model was run; labels are Leiden cluster ids.")

    annotations = summarise_clusters(clusters, cells["label"], cells["confidence"], str(meta["model"]))
    majority = dict(zip(annotations["cluster"].astype(str), annotations["predicted_cell_type"]))
    cluster_majority = clusters.map(majority)
    if label_map is not None:
        cell_type = apply_label_map(clusters, label_map)
        final = dict(zip(label_map["cluster"], label_map["label"]))
        label_map_note = f"curated map `{Path(label_map_path).name}` applied to `obs['cell_type']`."
    else:
        cell_type = cluster_majority
        final = majority
        label_map_note = "none supplied; `obs['cell_type']` is the cluster-majority label."
    annotations["cell_type"] = annotations["cluster"].astype(str).map(final)

    purity = crosstab = None
    if author_key:
        purity, crosstab = author_purity(clusters, adata_qc.obs.loc[adata_norm.obs_names, author_key])

    annotated = adata_qc[adata_norm.obs_names].copy()
    annotated.layers["counts"] = annotated.X.copy()
    annotated.obs["leiden"] = pd.Categorical(
        clusters.to_numpy(), categories=sorted(clusters.unique(), key=orch._cluster_sort_key))
    if backend != "none":
        annotated.obs["celltypist_label"] = pd.Categorical(cells["label"].to_numpy())
        annotated.obs["celltypist_confidence"] = cells["confidence"].to_numpy(dtype=float)
    annotated.obs["celltypist_cluster_label"] = pd.Categorical(cluster_majority.to_numpy())
    annotated.obs["cell_type"] = pd.Categorical(cell_type.to_numpy())
    annotated.obsm["X_umap"] = adata_graph.obsm["X_umap"]
    if "X_pca" in adata_graph.obsm and not resolved_rep:
        annotated.obsm["X_pca"] = adata_graph.obsm["X_pca"]
    annotated.uns["clawbio_scrna_annotate"] = {
        "backend": str(meta["backend"]), "model": str(meta["model"]),
        "graph_basis": resolved_rep or "pca", "label_map_applied": str(label_map is not None)}
    annotated.write_h5ad(output_dir / "annotated.h5ad")

    annotations.to_csv(tables_dir / "cluster_annotations.csv", index=False)
    pd.DataFrame({"cluster": annotations["cluster"], "label": annotations["predicted_cell_type"]}).to_csv(
        tables_dir / "cluster_label_map_template.csv", index=False)
    table_paths = [tables_dir / "cluster_annotations.csv", tables_dir / "cluster_label_map_template.csv"]
    if purity is not None:
        purity.to_csv(tables_dir / "cluster_author_purity.csv", index=False)
        crosstab.to_csv(tables_dir / "cluster_author_crosstab.csv")
        table_paths += [tables_dir / "cluster_author_purity.csv", tables_dir / "cluster_author_crosstab.csv"]

    _plot_umap(annotated, "leiden", figures_dir / "umap_leiden.png", "Leiden clusters")
    _plot_umap(annotated, "cell_type", figures_dir / "umap_cell_type.png", "cell_type")
    figure_paths = [figures_dir / "umap_leiden.png", figures_dir / "umap_cell_type.png"]

    version = skill_version(__file__)
    n_clusters = int(annotations.shape[0])
    summary = {
        "Cells (after QC)": int(annotated.n_obs),
        "Leiden clusters": n_clusters,
        "Graph basis": resolved_rep or "pca",
        "Annotation backend": meta["backend"],
        "Annotation model": meta["model"],
    }
    input_files = [Path(p) for p in input_source["files"]] if input_source else None
    header = generate_report_header("scRNA Annotate Report", SKILL_NAME, version, input_files,
                                    {"Mode": "demo (synthetic)" if args.demo else "input"})
    report = _render_report(header=header, summary=summary, annotations=annotations,
                            label_map_note=label_map_note, purity=purity, notes=notes)
    (output_dir / "report.md").write_text(report, encoding="utf-8")

    data = {
        "n_cells": int(annotated.n_obs), "n_clusters": n_clusters, "graph_basis": resolved_rep or "pca",
        "counts_layer": counts_layer, "qc": qc_stats, "n_hvg": n_hvg,
        "params": {"n_neighbors": args.n_neighbors, "leiden_resolution": args.leiden_resolution,
                   "random_state": args.random_state, "n_pcs": n_pcs_eff},
        "annotation": dict(meta, putative=True, label_map_applied=label_map is not None),
        "clusters": annotations.to_dict(orient="records"),
        "disclaimer": orch.DISCLAIMER,
    }
    write_result_json(output_dir, SKILL_NAME, version, summary, data,
                      input_checksum=compute_input_checksum(input_source))

    write_environment_yml(output_dir, "clawbio-scrna-annotate",
                          pip_deps=["scanpy>=1.10", "anndata>=0.10", "celltypist>=1.6", "leidenalg", "igraph", "scikit-image"])
    write_portable_commands_sh(output_dir, _build_repro(args, output_dir), repo_root=_PROJECT_ROOT)
    write_checksums([output_dir / "report.md", output_dir / "result.json", output_dir / "annotated.h5ad",
                     *table_paths, *figure_paths], output_dir, anchor=output_dir)

    return {"output_dir": output_dir, "report_path": output_dir / "report.md",
            "n_clusters": n_clusters, "n_cells": int(annotated.n_obs)}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="ClawBio scRNA Annotate: per-cell CellTypist labels, "
                                "cluster majority and curated label map, with the orchestrator's clustering.")
    p.add_argument("--input", "-i", help="integrated.h5ad (scrna-embedding), raw-count .h5ad or 10x directory")
    p.add_argument("--output", "-o", default="scrna_annotate_report", help="Output directory")
    p.add_argument("--demo", action="store_true", help="Run on offline synthetic data")
    p.add_argument("--use-rep", default="auto", help="obsm latent key, 'auto' (X_scvi when present) or 'none' (PCA)")
    p.add_argument("--n-neighbors", type=int, default=15)
    p.add_argument("--leiden-resolution", type=float, default=1.0)
    p.add_argument("--random-state", type=int, default=0)
    p.add_argument("--n-top-hvg", type=int, default=2000)
    p.add_argument("--n-pcs", type=int, default=50)
    p.add_argument("--min-genes", type=int, default=200)
    p.add_argument("--min-cells", type=int, default=3)
    p.add_argument("--max-mt-pct", type=float, default=20.0)
    p.add_argument("--backend", choices=("celltypist", "none"), default="celltypist",
                   help="'none' clusters only and labels cells by Leiden id")
    p.add_argument("--annotation-model", default=DEFAULT_MODEL, help="Local CellTypist model name or path")
    p.add_argument("--label-map", help="CSV with columns cluster,label for curated coarse lineages")
    p.add_argument("--author-labels-key", help="obs column of author labels for a cluster purity table")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    if not args.demo and not args.input:
        print("ERROR: Provide --input <input.h5ad|10x_dir> or --demo", file=sys.stderr)
        sys.exit(1)
    try:
        result = run_pipeline(args)
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
    print("\nscRNA Annotate complete")
    print(f"  Report: {result['report_path']}")
    print(f"  Output: {result['output_dir']}")
    print(f"  Cells: {result['n_cells']}")
    print(f"  Leiden clusters: {result['n_clusters']}")


if __name__ == "__main__":
    main()
