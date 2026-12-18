#!/usr/bin/env python3
"""scRNA pseudobulk: sum raw counts per sample x cell type for the `rnaseq` DE skill."""

from __future__ import annotations

import argparse
import re
import shlex
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import scipy.sparse as sp

_PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.checksums import sha256_file
from clawbio.common.report import (
    DISCLAIMER,
    generate_report_footer,
    generate_report_header,
    skill_version,
    write_result_json,
)
from clawbio.common.reproducibility import (
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

SKILL_NAME = "scrna-pseudobulk"
SKILL_DIR = Path(__file__).resolve().parent
DEMO_PATH = SKILL_DIR / "demo_synthetic_cells.h5ad"
RESERVED_COVARIATES = {"sample_id", "n_cells"}  # written by this skill into every metadata table
MAX_COUNT = 2**31 - 1  # per-cell count limit: keeps every int64 sum exact


def safe_name(name: str) -> str:
    """Filesystem-safe group name, e.g. 'CD14+ Monocytes' -> 'CD14pos_Monocytes'."""
    out = str(name).replace("+", "pos")
    out = re.sub(r"[^A-Za-z0-9._-]+", "_", out).strip("_")
    return out or "group"


def unique_safe_names(groups: list[str]) -> dict[str, str]:
    """Map each group to a safe name; on a collision (also case-insensitive) suffix _2, _3 until unused."""
    taken: set[str] = set()
    mapping: dict[str, str] = {}
    for g in groups:
        base = safe_name(g)
        name, n = base, 1
        while name.lower() in taken:
            n += 1
            name = f"{base}_{n}"
        taken.add(name.lower())
        mapping[g] = name
    return mapping


def _counts_matrix(adata, layer: str | None):
    if layer is not None:
        if layer not in adata.layers:
            raise ValueError(f"Layer '{layer}' not found in adata.layers.")
        mat = adata.layers[layer]
    elif "counts" in adata.layers:
        mat = adata.layers["counts"]
    else:
        mat = adata.X
    data = mat.data if sp.issparse(mat) else np.asarray(mat)
    if data.size and (not np.all(np.isfinite(data)) or np.any(data < 0) or np.any(data != np.rint(data))):
        raise ValueError(
            "Pseudobulk needs raw integer counts (layers['counts'] or X); "
            "found negative, non-finite or non-integer values."
        )
    if data.size and data.max() > MAX_COUNT:
        raise ValueError(f"Counts above {MAX_COUNT} per cell are not supported (found {data.max():.0f}).")
    # int64 accumulator: float32 cannot represent every sum above 2**24
    return sp.csr_matrix(mat, dtype=np.int64) if sp.issparse(mat) else np.asarray(mat).astype(np.int64)


def aggregate_pseudobulk(adata, *, sample_key: str, group_key: str, covariates: list[str], min_cells: int = 30,
                         min_samples_per_level: int = 2, groups: list[str] | None = None,
                         replicate_covariates: list[str] | None = None, layer: str | None = None) -> dict[str, Any]:
    """Sum counts per sample within each group; returns frames plus drop/skip records."""
    for col in [sample_key, group_key, *covariates]:
        if col not in adata.obs.columns:
            raise ValueError(f"Column '{col}' not found in obs.")
    reserved = sorted(set(covariates) & RESERVED_COVARIATES)
    if reserved:
        raise ValueError(f"--covariates may not use the reserved metadata column name(s) {reserved}; rename the obs column(s).")
    for col in (sample_key, group_key):
        missing = int((adata.obs[col].isna() | adata.obs[col].astype(str).str.strip().eq("")).sum())
        if missing:
            raise ValueError(f"Column '{col}' has {missing} cell(s) with a missing or blank identifier; fix or remove them first.")
    replicate_covariates = covariates if replicate_covariates is None else replicate_covariates
    for col in replicate_covariates:
        if col not in covariates:
            raise ValueError(f"--replicate-covariates column '{col}' must also be in --covariates.")

    if not adata.var_names.is_unique:
        dup = sorted(adata.var_names[adata.var_names.duplicated()].unique())[:5]
        raise ValueError(f"var_names must be unique (rnaseq needs one row per gene); duplicated: {dup}. "
                         "Run `adata.var_names_make_unique()` or select one row per gene first.")
    mat = _counts_matrix(adata, layer)
    obs = adata.obs
    sample = obs[sample_key].astype(str)

    sample_meta = {}
    for col in covariates:
        if obs[col].isna().any():
            first = sample[obs[col].isna().to_numpy()].iloc[0]
            raise ValueError(f"Covariate '{col}' is missing for cells in sample '{first}'; fill or remove them first.")
        nun = obs[col].astype(str).groupby(sample.values).nunique()
        bad = nun[nun > 1]
        if len(bad):
            raise ValueError(f"Covariate '{col}' is not constant within sample '{bad.index[0]}'.")
        sample_meta[col] = obs[col].astype(str).groupby(sample.values).first()

    group_values = obs[group_key].astype(str)
    all_groups = sorted(group_values.unique())
    if groups is not None:
        unknown = [g for g in groups if g not in all_groups]
        if unknown:
            raise ValueError(f"Unknown group(s) in --groups: {unknown}. Available: {all_groups}")
        all_groups = sorted(groups)

    gene_ids = list(adata.var_names)
    out_groups: dict[str, tuple[pd.DataFrame, pd.DataFrame]] = {}
    dropped: list[dict[str, Any]] = []
    skipped: list[dict[str, Any]] = []

    for grp in all_groups:
        in_group = (group_values == grp).values
        by_sample = pd.Series(np.flatnonzero(in_group)).groupby(sample.values[in_group]).apply(list)
        cols, meta_rows = {}, []
        for smp in sorted(by_sample.index):
            idx = by_sample[smp]
            if len(idx) < min_cells:
                dropped.append({"group": grp, "sample": smp, "n_cells": len(idx)})
                continue
            summed = np.asarray(mat[idx].sum(axis=0)).ravel()
            cols[smp] = summed.astype(np.int64)
            row = {"sample_id": smp}
            row.update({c: sample_meta[c][smp] for c in covariates})
            row["n_cells"] = len(idx)
            meta_rows.append(row)
        if not cols:
            skipped.append({"group": grp, "reason": f"no sample reached --min-cells {min_cells}"})
            continue
        meta = pd.DataFrame(meta_rows)
        reason = next((f"{col}={level} has {n} sample(s), fewer than --min-samples-per-level {min_samples_per_level}"
                       for col in replicate_covariates for level in sorted(sample_meta[col].unique())
                       if (n := int((meta[col] == level).sum())) < min_samples_per_level), None)
        if reason:
            skipped.append({"group": grp, "reason": reason})
            continue
        counts = pd.DataFrame(cols, index=pd.Index(gene_ids, name="gene"))
        out_groups[grp] = (counts, meta)

    return {"groups": out_groups, "dropped_samples": dropped, "skipped_groups": skipped}


def ensure_output_dir(output_dir: Path) -> None:
    if output_dir.exists() and any(output_dir.iterdir()):
        raise ValueError(f"Output directory already exists and is not empty: {output_dir}. Choose a new directory.")
    output_dir.mkdir(parents=True, exist_ok=True)


def _rnaseq_command(safe: str, formula: str | None, contrast: str | None) -> str:
    f = formula if formula else "<FORMULA e.g. ~ donor + condition>"
    c = contrast if contrast else "<FACTOR,NUMERATOR,DENOMINATOR e.g. condition,stim,ctrl>"
    return (
        f'uv run python clawbio.py run rnaseq '
        f'--input "$OUT/pseudobulk/{safe}_counts.csv,$OUT/pseudobulk/{safe}_metadata.csv" '
        f'--output "$DE_OUT/{safe}" --formula "{f}" --contrast "{c}" --timeout 3600'
    )


def write_outputs(output_dir: Path, result: dict[str, Any], *, input_name: str, input_path: Path | None,
                  is_demo: bool, args: argparse.Namespace, covariates: list[str], n_cells_total: int) -> None:
    pb_dir, tables_dir = output_dir / "pseudobulk", output_dir / "tables"
    pb_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)

    names = unique_safe_names(list(result["groups"]))
    written: list[Path] = []
    summary_rows = []
    for grp, (counts, meta) in result["groups"].items():
        safe = names[grp]
        cpath = pb_dir / f"{safe}_counts.csv"
        mpath = pb_dir / f"{safe}_metadata.csv"
        counts.to_csv(cpath)
        meta.to_csv(mpath, index=False)
        written += [cpath, mpath]
        summary_rows.append({
            "cell_type": grp, "safe_name": safe, "n_samples": counts.shape[1], "n_genes": counts.shape[0],
            "total_cells": int(meta["n_cells"].sum()),
            "n_cells_per_sample": ";".join(f"{s}={n}" for s, n in zip(meta["sample_id"], meta["n_cells"])),
        })
    summary = pd.DataFrame(summary_rows, columns=[
        "cell_type", "safe_name", "n_samples", "n_genes", "total_cells", "n_cells_per_sample"])
    summary_path = tables_dir / "pseudobulk_summary.csv"
    summary.to_csv(summary_path, index=False)
    written.append(summary_path)

    version = skill_version(__file__)
    commands = {g: _rnaseq_command(names[g], args.design_formula, args.contrast) for g in result["groups"]}

    lines = [
        "## Summary",
        "",
        f"- Cells in input: **{n_cells_total}**",
        f"- Sample key: `{args.sample_key}`; group key: `{args.group_key}`; covariates: "
        f"`{','.join(covariates) or 'none'}`",
        f"- `--min-cells` {args.min_cells}; `--min-samples-per-level` {args.min_samples_per_level}",
        f"- Cell types written: **{len(result['groups'])}**; skipped: **{len(result['skipped_groups'])}**; "
        f"sample x cell type combinations dropped: **{len(result['dropped_samples'])}**",
        "",
        "## Pseudobulk matrices",
        "",
        "| Cell type | Samples | Cells | Files |",
        "|---|---|---|---|",
    ]
    for row in summary_rows:
        lines.append(f"| {row['cell_type']} | {row['n_samples']} | {row['total_cells']} | "
                     f"`pseudobulk/{row['safe_name']}_counts.csv`, `pseudobulk/{row['safe_name']}_metadata.csv` |")
    lines += ["", "## Skipped cell types", ""]
    lines += [f"- **{s['group']}**: {s['reason']}" for s in result["skipped_groups"]] or ["- None"]
    if result.get("replicate_warning"):
        lines += ["", f"Note: {result['replicate_warning']}"]
    lines += ["", "## Dropped sample x cell type combinations (below --min-cells)", ""]
    lines += [f"- {d['group']} / {d['sample']}: {d['n_cells']} cells" for d in result["dropped_samples"]] or ["- None"]
    lines += [
        "", "## Next step: differential expression with the `rnaseq` skill", "",
        "Set `OUT` to this output directory (absolute path) and `DE_OUT` to a new folder, then run from the ClawBio repo root:",
        "", "```bash",
    ]
    lines += list(commands.values()) or ["# no cell type passed the filters"]
    lines += ["```", ""]

    header = generate_report_header("scRNA Pseudobulk Report", SKILL_NAME, version, input_files=[input_path],
                                    extra_metadata={"Mode": "demo" if is_demo else "input", "Input": input_name})
    (output_dir / "report.md").write_text(header + "\n".join(lines) + generate_report_footer(), encoding="utf-8")

    write_result_json(
        output_dir, SKILL_NAME, version,
        summary={"n_cell_types_written": len(result["groups"]), "n_cell_types_skipped": len(result["skipped_groups"]),
                 "n_dropped_samples": len(result["dropped_samples"])},
        data={"input": input_name, "sample_key": args.sample_key, "group_key": args.group_key,
              "covariates": covariates, "min_cells": args.min_cells,
              "min_samples_per_level": args.min_samples_per_level, "cell_types": summary_rows,
              "skipped_groups": result["skipped_groups"], "dropped_samples": result["dropped_samples"],
              "rnaseq_commands": commands, "disclaimer": DISCLAIMER},
        input_checksum=sha256_file(input_path),
    )

    q = lambda v: shlex.quote(str(v))  # noqa: E731  (the helper writes plain strings into the script unquoted)
    repro_args: list = ["--demo"] if is_demo else ["--input", ReproPath(input_path, anchor="auto")]
    repro_args += ["--output", '"$REPLAY_OUT"']  # a fresh folder: the guard against non-empty output stays on
    if not is_demo:
        repro_args += ["--sample-key", q(args.sample_key), "--group-key", q(args.group_key)]
        if covariates:
            repro_args += ["--covariates", q(",".join(covariates))]
    for flag, val, default in (
        ("--min-cells", args.min_cells, 30),
        ("--min-samples-per-level", args.min_samples_per_level, 2),
        ("--layer", args.layer, None),
        ("--groups", args.groups, None),
        ("--replicate-covariates", args.replicate_covariates, None),
        ("--design-formula", args.design_formula, None),
        ("--contrast", args.contrast, None),
    ):
        if val != default:
            repro_args += [flag, q(val)]
    write_portable_commands_sh(
        output_dir, ReproCommand(script_path=Path("skills/scrna-pseudobulk/scrna_pseudobulk.py"), args=repro_args,
                                 comment="Replay into a new folder: first argument, default <this output>_replay",
                                 preflight=['REPLAY_OUT="${1:-${OUTPUT_DIR}_replay}"']), repo_root=_PROJECT_ROOT)
    write_environment_yml(output_dir, "clawbio-scrna-pseudobulk", pip_deps=["anndata", "numpy", "pandas", "scipy"])
    write_checksums(written, output_dir, anchor=output_dir)


def validate_contrast(contrast: str, covariates: list[str], obs: pd.DataFrame) -> None:
    """Check FACTOR,NUMERATOR,DENOMINATOR against the data before any rnaseq command is printed."""
    parts = [p.strip() for p in contrast.split(",")]
    if len(parts) != 3 or not all(parts):
        raise ValueError(f"--contrast must be FACTOR,NUMERATOR,DENOMINATOR (for example condition,stim,ctrl); got '{contrast}'.")
    factor, num, den = parts
    if factor not in covariates:
        raise ValueError(f"--contrast factor '{factor}' must be one of --covariates ({', '.join(covariates) or 'none'}).")
    if num == den:
        raise ValueError(f"--contrast numerator and denominator must differ; got '{num}' twice.")
    levels = sorted(set(obs[factor].astype(str)))
    absent = [lv for lv in (num, den) if lv not in levels]
    if absent:
        raise ValueError(f"--contrast level(s) {absent} not present in '{factor}'; available: {levels}.")


def _split(value: str | None) -> list[str] | None:
    if value is None:
        return None
    return [v.strip() for v in value.split(",") if v.strip()]


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Aggregate scRNA counts into per-cell-type pseudobulk matrices.")
    p.add_argument("--input", "-i", help="Annotated .h5ad with raw counts (layers['counts'] or X)")
    p.add_argument("--output", "-o", default="scrna_pseudobulk_report", help="Output directory (new or empty)")
    p.add_argument("--demo", action="store_true", help="Run on bundled synthetic data")
    p.add_argument("--sample-key", default="sample", help="obs column identifying a biological sample")
    p.add_argument("--group-key", default="cell_type", help="obs column to aggregate within (e.g. cell type)")
    p.add_argument("--groups", default=None, help="Comma-separated subset of group values to keep")
    p.add_argument("--covariates", default="", help="Comma-separated obs columns constant within each sample")
    p.add_argument("--min-cells", type=int, default=30, help="Drop sample x group below this many cells")
    p.add_argument("--min-samples-per-level", type=int, default=2,
                   help="Skip a group where any replicate-covariate level has fewer samples")
    p.add_argument("--replicate-covariates", default=None,
                   help="Subset of --covariates checked for replicates (default: the --contrast factor if given, else all)")
    p.add_argument("--layer", default=None, help="Counts layer (default: layers['counts'] if present, else X)")
    p.add_argument("--design-formula", default=None, help="Only printed in the rnaseq command, e.g. '~ donor + condition'")
    p.add_argument("--contrast", default=None, help="Printed in the rnaseq command, e.g. 'condition,stim,ctrl'; its factor is the default --replicate-covariates")
    return p


def run(args: argparse.Namespace) -> None:
    import anndata

    if not args.demo and not args.input:
        raise ValueError("Provide --input <annotated.h5ad> or --demo.")
    if args.demo:
        input_path = DEMO_PATH
        args.sample_key, args.group_key = "sample", "cell_type"
        covariates = ["donor", "condition"]
        args.design_formula = args.design_formula or "~ donor + condition"
        args.contrast = args.contrast or "condition,stim,ctrl"
    else:
        input_path = Path(args.input).resolve()
        covariates = _split(args.covariates) or []
    if not input_path.exists():
        raise ValueError(f"Input file not found: {input_path.name}")

    replicate_covariates = _split(args.replicate_covariates)
    if replicate_covariates is None and args.contrast:
        factor = args.contrast.split(",")[0].strip()
        if factor in covariates:
            replicate_covariates = [factor]

    adata = anndata.read_h5ad(input_path)
    if args.contrast:
        validate_contrast(args.contrast, covariates, adata.obs)
    result = aggregate_pseudobulk(
        adata, sample_key=args.sample_key, group_key=args.group_key, covariates=covariates,
        min_cells=args.min_cells, min_samples_per_level=args.min_samples_per_level, groups=_split(args.groups),
        replicate_covariates=replicate_covariates, layer=args.layer)
    if replicate_covariates is None and len(covariates) > 1 and any("fewer than" in s["reason"] for s in result["skipped_groups"]):
        result["replicate_warning"] = (
            f"every covariate ({', '.join(covariates)}) needed replicates, which skipped cell types above. If only the tested "
            "factor needs them, pass `--contrast` (for example `condition,stim,ctrl`) or `--replicate-covariates`.")
        print(f"WARNING: {result['replicate_warning']}", file=sys.stderr)
    elif not (covariates if replicate_covariates is None else replicate_covariates):
        result["replicate_warning"] = (
            "no replicate covariates are in effect (no `--covariates`, or an empty `--replicate-covariates`), so "
            "`--min-samples-per-level` was not applied and a cell type with a single sample can be written. "
            "Pass `--covariates` (for example `donor,condition`) to enable the check.")
        print(f"WARNING: {result['replicate_warning']}", file=sys.stderr)
    output_dir = Path(args.output)
    ensure_output_dir(output_dir)
    write_outputs(output_dir, result, input_name=input_path.name, input_path=input_path, is_demo=args.demo,
                  args=args, covariates=covariates, n_cells_total=int(adata.n_obs))
    print(f"scRNA Pseudobulk complete\n  Report: {output_dir / 'report.md'}\n"
          f"  Cell types written: {len(result['groups'])}, skipped: {len(result['skipped_groups'])}")


def main() -> None:
    args = build_parser().parse_args()
    try:
        run(args)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
