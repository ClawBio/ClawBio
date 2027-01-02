#!/usr/bin/env python3
"""scRNA Doublets: per-sample Scrublet doublet detection on raw-count .h5ad input.

Usage:
    python scrna_doublets.py --input counts.h5ad --output out_dir --batch-key sample
    python scrna_doublets.py --demo --output out_dir
"""

from __future__ import annotations

import argparse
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
from clawbio.common.scrna_io import compute_input_checksum, load_count_adata  # noqa: E402

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "scrna-doublets"
DEMO_FILE = SKILL_DIR / "examples" / "demo_counts_synthetic.h5ad"
EXPECTED_INPUT = "raw-count .h5ad with a per-sample column in obs"
MIN_CELLS_PER_SAMPLE = 50
DEFAULT_BATCH_KEY = "sample"


def build_demo_adata(random_state: int = 0):
    """Small synthetic raw-count dataset: 2 samples, 3 populations, planted heterotypic doublets."""
    import anndata as ad
    import scipy.sparse as sp

    rng = np.random.default_rng(random_state)
    n_genes, n_cells, n_planted = 300, 250, 12
    profiles = rng.gamma(0.3, 1.0, size=(3, n_genes))
    for k in range(3):
        profiles[k, k * 40 : (k + 1) * 40] += 4.0
    blocks, labels = [], []
    for name in ("synthetic_sample_1", "synthetic_sample_2"):
        pop = rng.integers(0, 3, size=n_cells)
        x = rng.poisson(profiles[pop] * 3.0)
        for i in range(n_planted):
            x[i] = rng.poisson(profiles[i % 3] * 3.0) + rng.poisson(profiles[(i + 1) % 3] * 3.0)
        blocks.append(x)
        labels += [name] * n_cells
    adata = ad.AnnData(sp.csr_matrix(np.vstack(blocks).astype(np.float32)))
    adata.obs_names = [f"demo_cell_{i}" for i in range(adata.n_obs)]
    adata.var_names = [f"gene_{i}" for i in range(n_genes)]
    adata.obs[DEFAULT_BATCH_KEY] = pd.Categorical(labels)
    return adata


def summarise_per_sample(obs: pd.DataFrame, batch_key: str) -> pd.DataFrame:
    """Per-sample cell count, predicted doublets and rate (rate is 0..1)."""
    cols = ["sample", "n_cells", "n_doublets", "doublet_rate"]
    if len(obs) == 0:
        return pd.DataFrame(columns=cols)
    frame = pd.DataFrame(
        {
            "sample": obs[batch_key].astype(str).to_numpy(),
            "flag": obs["predicted_doublet"].astype(bool).to_numpy(),
        }
    )
    grouped = frame.groupby("sample", sort=True)["flag"].agg(n_cells="size", n_doublets="sum").reset_index()
    grouped["n_doublets"] = grouped["n_doublets"].astype(int)
    grouped["doublet_rate"] = grouped["n_doublets"] / grouped["n_cells"]
    return grouped[cols]


def load_input(args: argparse.Namespace):
    import anndata as ad

    if args.demo:
        adata = ad.read_h5ad(DEMO_FILE) if DEMO_FILE.exists() else build_demo_adata(args.random_state)
        return adata, None
    if not args.input:
        raise ValueError("Provide --input <raw_counts.h5ad> or --demo.")
    path = Path(args.input)
    if path.suffix != ".h5ad":
        raise ValueError("This skill only reads `.h5ad` input (it needs a per-sample column in obs).")
    adata, source = load_count_adata(
        path, h5ad_loader=ad.read_h5ad, expected_input=EXPECTED_INPUT, layer=args.layer
    )
    return adata, source


def prefilter(adata, min_genes: int, min_cells: int):
    import scanpy as sc

    n_input = adata.n_obs
    if min_genes > 0:
        sc.pp.filter_cells(adata, min_genes=min_genes)
    if min_cells > 0:
        sc.pp.filter_genes(adata, min_cells=min_cells)
    return adata, n_input


def check_samples(adata, batch_key: str) -> None:
    if batch_key not in adata.obs.columns:
        raise ValueError(f"--batch-key `{batch_key}` is not a column in adata.obs.")
    sizes = adata.obs[batch_key].astype(str).value_counts()
    small = sorted(name for name, n in sizes.items() if n < MIN_CELLS_PER_SAMPLE)
    if small:
        raise ValueError(
            f"Samples with fewer than {MIN_CELLS_PER_SAMPLE} cells cannot be scored by Scrublet: "
            + ", ".join(f"{name} ({sizes[name]})" for name in small)
            + ". Remove or merge them, or lower the QC pre-filter."
        )


def detect_doublets(adata, batch_key: str, expected_doublet_rate: float | None, random_state: int):
    """Run scanpy.pp.scrublet per sample; keep raw counts in X and layers['counts']."""
    import scanpy as sc
    import scipy.sparse as sp

    adata.layers["counts"] = adata.X.copy()
    kwargs: dict[str, Any] = {"batch_key": batch_key, "random_state": random_state}
    if expected_doublet_rate is not None:
        kwargs["expected_doublet_rate"] = expected_doublet_rate
    sc.pp.scrublet(adata, **kwargs)
    adata.X = adata.layers["counts"].copy()
    # Scanpy leaves predictions unset (NaN) for a sample whose threshold could not be found.
    # Record those samples as unscored instead of casting the NaN to a definite call.
    unset = adata.obs["predicted_doublet"].isna().to_numpy()
    unscored = sorted(adata.obs[batch_key].astype(str)[unset].unique())
    adata.obs["predicted_doublet"] = adata.obs["predicted_doublet"].fillna(False).astype(bool)
    thresholds: dict[str, float] = {}
    for name, info in adata.uns.get("scrublet", {}).get("batches", {}).items():
        thr = info.get("threshold") if isinstance(info, dict) else None
        if thr is not None and np.isfinite(thr):
            thresholds[str(name)] = float(thr)
    adata.uns.pop("scrublet", None)
    if not sp.issparse(adata.X):
        adata.X = sp.csr_matrix(adata.X)
    return adata, thresholds, unscored


def plot_score_hist(adata, batch_key: str, thresholds: dict[str, float], out_path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    samples = sorted(adata.obs[batch_key].astype(str).unique())
    ncols = min(4, max(1, len(samples)))
    nrows = int(np.ceil(len(samples) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.2 * ncols, 2.6 * nrows), squeeze=False)
    scores = adata.obs["doublet_score"].astype(float)
    for ax, name in zip(axes.ravel(), samples):
        mask = (adata.obs[batch_key].astype(str) == name).to_numpy()
        ax.hist(scores[mask], bins=40, color="#4c78a8")
        if name in thresholds:
            ax.axvline(thresholds[name], color="#e45756", linestyle="--", linewidth=1)
        ax.set_title(name, fontsize=8)
        ax.set_xlabel("doublet score", fontsize=7)
        ax.set_ylabel("cells", fontsize=7)
    for ax in axes.ravel()[len(samples):]:
        ax.axis("off")
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=120)
    plt.close(fig)


def render_report(header: str, summary: dict[str, Any], table: pd.DataFrame, params: dict[str, Any]) -> str:
    lines = [
        header,
        "## Summary",
        "",
        f"- Cells in input: **{summary['n_cells_input']}**",
        f"- Cells scored (after pre-filter): **{summary['n_cells_scored']}**",
        f"- Predicted doublets: **{summary['n_predicted_doublets']}** "
        f"({summary['doublet_rate']:.2%})",
        f"- Cells retained in `filtered.h5ad`: **{summary['n_cells_retained']}**",
        f"- Samples scored independently: **{summary['n_samples']}** (`--batch-key {params['batch_key']}`)",
        "",
        "## Per-sample doublets",
        "",
        "| sample | n_cells | n_doublets | doublet_rate |",
        "|---|---|---|---|",
    ]
    for row in table.itertuples(index=False):
        lines.append(f"| {row.sample} | {row.n_cells} | {row.n_doublets} | {row.doublet_rate:.3f} |")
    if summary["unscored_samples"]:
        lines += ["", "## Unscored samples", "",
                  "No Scrublet threshold for: " + ", ".join(summary["unscored_samples"])
                  + ". Their cells were not scored and all stay in `filtered.h5ad`; doublets may remain."]
    lines += [
        "",
        "![Doublet score histograms](figures/doublet_score_hist.png)",
        "",
        "## Parameters",
        "",
        f"- Method: `scanpy.pp.scrublet` run per sample (`batch_key={params['batch_key']}`)",
        f"- Expected doublet rate: `{params['expected_doublet_rate'] if params['expected_doublet_rate'] is not None else 'scanpy default (0.05)'}`",
        f"- QC pre-filter: min genes per cell `{params['min_genes']}`, min cells per gene `{params['min_cells']}`",
        f"- Random state: `{params['random_state']}`",
        "",
        "## Outputs",
        "",
        "- `filtered.h5ad`: doublets removed; raw counts in `X` and `layers['counts']`; "
        "`doublet_score` and `predicted_doublet` kept in `obs`",
        "- `tables/doublets_per_sample.csv`",
        "",
        "Scrublet scores are statistical predictions, not ground truth. Low rates on data that "
        "were already doublet-filtered upstream (for example by genotype demultiplexing) are expected.",
        generate_report_footer(),
    ]
    return "\n".join(lines)


def write_bundle(output_dir: Path, args: argparse.Namespace, input_source: dict[str, Any] | None) -> None:
    cmd_args: list[Any] = []
    if args.demo:
        cmd_args.append("--demo")
    elif input_source is not None:
        cmd_args += ["--input", ReproPath(input_source["input_path"], anchor="auto")]
    cmd_args += ["--output", ReproPath(output_dir, anchor="output_dir")]
    for flag, value, default in [
        ("--batch-key", args.batch_key, DEFAULT_BATCH_KEY),
        ("--layer", args.layer, None),
        ("--min-genes", args.min_genes, 0),
        ("--min-cells", args.min_cells, 0),
        ("--expected-doublet-rate", args.expected_doublet_rate, None),
        ("--random-state", args.random_state, 0),
    ]:
        if value != default:
            cmd_args += [flag, str(value)]
    write_portable_commands_sh(
        output_dir,
        ReproCommand(script_path=Path("skills/scrna-doublets/scrna_doublets.py"), args=cmd_args),
        repo_root=_PROJECT_ROOT,
    )
    write_environment_yml(
        output_dir,
        "clawbio-scrna-doublets",
        pip_deps=["scanpy>=1.10", "anndata>=0.10", "scikit-image", "numpy", "pandas", "matplotlib"],
    )
    targets = [
        output_dir / "report.md",
        output_dir / "result.json",
        output_dir / "filtered.h5ad",
        output_dir / "tables" / "doublets_per_sample.csv",
        output_dir / "figures" / "doublet_score_hist.png",
    ]
    write_checksums(targets, output_dir, anchor=output_dir)


def run_pipeline(args: argparse.Namespace) -> dict[str, Any]:
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)
    adata, input_source = load_input(args)
    batch_key = args.batch_key
    n_input = adata.n_obs
    adata, _ = prefilter(adata, args.min_genes, args.min_cells)
    check_samples(adata, batch_key)
    adata, thresholds, unscored = detect_doublets(adata, batch_key, args.expected_doublet_rate, args.random_state)

    table = summarise_per_sample(adata.obs, batch_key)
    table["scored"] = ~table["sample"].isin(unscored)
    if unscored:
        print(f"WARNING: unscored samples (no Scrublet threshold): {', '.join(unscored)}", file=sys.stderr)
    n_doublets = int(adata.obs["predicted_doublet"].sum())
    kept = adata[~adata.obs["predicted_doublet"].to_numpy()].copy()
    summary = {
        "n_cells_input": int(n_input),
        "n_cells_scored": int(adata.n_obs),
        "n_predicted_doublets": n_doublets,
        "doublet_rate": float(n_doublets / adata.n_obs) if adata.n_obs else 0.0,
        "n_cells_retained": int(kept.n_obs),
        "n_samples": int(len(table)),
        "unscored_samples": unscored,
    }
    params = {
        "batch_key": batch_key,
        "expected_doublet_rate": args.expected_doublet_rate,
        "min_genes": args.min_genes,
        "min_cells": args.min_cells,
        "random_state": args.random_state,
    }

    (output_dir / "tables").mkdir(exist_ok=True)
    table.to_csv(output_dir / "tables" / "doublets_per_sample.csv", index=False)
    plot_score_hist(adata, batch_key, thresholds, output_dir / "figures" / "doublet_score_hist.png")
    kept.write_h5ad(output_dir / "filtered.h5ad")

    version = skill_version(__file__)
    input_files = [Path(input_source["input_path"])] if input_source else None
    header = generate_report_header(
        "scRNA Doublets Report",
        SKILL_NAME,
        version,
        input_files=input_files,
        extra_metadata={"Mode": "demo (synthetic data)" if args.demo else "input"},
    )
    (output_dir / "report.md").write_text(render_report(header, summary, table, params), encoding="utf-8")
    write_result_json(
        output_dir,
        skill=SKILL_NAME,
        version=version,
        summary=summary,
        data={
            "parameters": params,
            "per_sample": table.to_dict(orient="records"),
            "input_name": Path(args.input).name if args.input else "demo",
            "outputs": ["filtered.h5ad", "tables/doublets_per_sample.csv", "figures/doublet_score_hist.png"],
        },
        input_checksum=compute_input_checksum(input_source),
    )
    write_bundle(output_dir, args, input_source)
    return summary


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Per-sample Scrublet doublet detection for raw-count scRNA-seq .h5ad")
    p.add_argument("--input", "-i", default=None, help="Raw-count .h5ad with a per-sample column in obs")
    p.add_argument("--output", "-o", default="scrna_doublets_report", help="Output directory")
    p.add_argument("--demo", action="store_true", help="Run on bundled synthetic data")
    p.add_argument("--batch-key", default=DEFAULT_BATCH_KEY, help="obs column identifying samples (default: sample)")
    p.add_argument("--layer", default=None, help="Raw-count layer to use instead of X")
    p.add_argument("--min-genes", type=int, default=0, help="Optional QC pre-filter: min genes per cell (default 0 = off)")
    p.add_argument("--min-cells", type=int, default=0, help="Optional QC pre-filter: min cells per gene (default 0 = off)")
    p.add_argument("--expected-doublet-rate", type=float, default=None, help="Scrublet expected doublet rate (default: scanpy's 0.05)")
    p.add_argument("--random-state", type=int, default=0, help="Random seed")
    return p.parse_args(argv)


def main() -> None:
    args = parse_args()
    try:
        summary = run_pipeline(args)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
    print("scRNA Doublets complete")
    print(f"  Report: {Path(args.output) / 'report.md'}")
    print(f"  Predicted doublets: {summary['n_predicted_doublets']} of {summary['n_cells_scored']} cells")


if __name__ == "__main__":
    main()
