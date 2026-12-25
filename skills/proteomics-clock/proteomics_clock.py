#!/usr/bin/env python3
"""Compute organ-specific biological age from Olink proteomic data.

Implements the organ aging clocks from Goeminne et al. (2025) Cell Metabolism.
Coefficients are downloaded at runtime from the organAging GitHub repository.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import shlex
import sys
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests

_PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.report import Dataset, skill_version, write_result_json
from clawbio.common.reproducibility import (
    ReproCommand,
    ReproPath,
    ReproShellArg,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)
from clawbio.common.textio import write_text_lf  # noqa: E402


DISCLAIMER = (
    "ClawBio is a research and educational tool. "
    "It is not a medical device and does not provide clinical diagnoses. "
    "Consult a healthcare professional before making any medical decisions."
)

CITATION = (
    "Goeminne LJE, Vladimirova A, Eames A, Tyshkovskiy A, Argentieri MA, "
    "Ying K, Moqri M, Gladyshev VN (2025). Plasma protein-based organ-specific "
    "aging and mortality models unveil diseases as accelerated aging of organismal "
    "systems. Cell Metabolism 37(1):205-222.e6. "
    "DOI: 10.1016/j.cmet.2024.10.005"
)

# Pinned to organAging commit 5147b03 for reproducibility.
# To update: change this SHA and clear the local cache (~/.cache/clawbio/proteomics-clock/).
ORGANAGING_COMMIT = "5147b0301ec7f4abdb10ef650d04f47454ddc8fd"
GITHUB_RAW_BASE = (
    f"https://raw.githubusercontent.com/ludgergoeminne/organAging/{ORGANAGING_COMMIT}/data/output_Python"
)

ORGAN_PROTEINS_URL = f"{GITHUB_RAW_BASE}/GTEx_4x_FC_genes.json"

COEF_URL_TEMPLATES = {
    "gen1": f"{GITHUB_RAW_BASE}/instance_0/chronological_models/{{organ}}_coefs_GTEx_4x_FC.csv",
    "gen2": f"{GITHUB_RAW_BASE}/instance_0/mortality_based_models/{{organ}}_mortality_coefs_GTEx_4x_FC.csv",
}

# Gompertz conversion constants (from organAging README)
GOMPERTZ_INTERCEPT = -9.94613787413831
GOMPERTZ_SLOPE = 0.0897860500778604
GOMPERTZ_AVG_HAZARD = -4.801912

ALL_ORGANS = [
    "Adipose", "Adrenal", "Artery", "Brain", "Conventional", "Esophagus",
    "Female", "Heart", "Immune", "Intestine", "Kidney", "Liver", "Lung",
    "Male", "Multi-organ", "Muscle", "Organismal", "Pancreas", "Pituitary",
    "Salivary", "Skin", "Stomach", "Thyroid",
]

# Bladder has 0 proteins — always excluded
DEFAULT_ORGANS = list(ALL_ORGANS)


def _cache_dir() -> Path:
    base = os.environ.get("CLAWBIO_CACHE")
    if base:
        d = Path(base) / "proteomics-clock"
    else:
        d = Path.home() / ".cache" / "clawbio" / "proteomics-clock"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()


def _checksum_path(path: Path) -> Path:
    return path.with_suffix(path.suffix + ".sha256")


def _get_skill_data_dir() -> Path:
    return Path(__file__).resolve().parent / "data"


# ---------------------------------------------------------------------------
# Parsing helpers
# ---------------------------------------------------------------------------


def parse_organ_list(organs: str | None) -> list[str]:
    if organs is None:
        return list(DEFAULT_ORGANS)
    values = [item.strip() for item in organs.split(",") if item.strip()]
    if not values:
        raise ValueError("Organ list is empty")
    return values


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------


def load_input(path: Path) -> pd.DataFrame:
    suffixes = [s.lower() for s in path.suffixes]
    if suffixes[-2:] == [".csv", ".gz"]:
        return pd.read_csv(path, compression="gzip")
    if suffixes[-2:] == [".tsv", ".gz"]:
        return pd.read_csv(path, sep="\t", compression="gzip")
    if suffixes and suffixes[-1] == ".csv":
        return pd.read_csv(path)
    if suffixes and suffixes[-1] == ".tsv":
        return pd.read_csv(path, sep="\t")
    raise ValueError(
        f"Unsupported format: {path.name}. Use .csv, .tsv, .csv.gz, or .tsv.gz"
    )


def assess_input_npx_scale(df: pd.DataFrame) -> list[str]:
    """Return warnings when the numeric input does not look like Olink NPX."""
    protein_cols = [
        col
        for col in df.columns
        if col != "sample_id" and pd.api.types.is_numeric_dtype(df[col])
    ]
    if not protein_cols:
        return ["No numeric protein columns were detected."]

    numeric = df[protein_cols].apply(pd.to_numeric, errors="coerce")
    values = numeric.to_numpy(dtype=float, copy=False).ravel()
    values = values[np.isfinite(values)]
    if values.size == 0:
        return ["No finite protein values could be parsed."]

    abs_values = np.abs(values)
    median_abs = float(np.median(abs_values))
    p95_abs = float(np.quantile(abs_values, 0.95))
    std = float(np.std(values))

    warnings: list[str] = []
    if median_abs < 0.75 and std < 2.0:
        warnings.append(
            "The protein values look centered/scaled rather than like raw Olink NPX. "
            "This skill expects Olink NPX input; non-Olink data must be rescaled using "
            "the Table S3 standard deviations from the paper."
        )
    if p95_abs > 100:
        warnings.append(
            "The protein values are unusually large for Olink NPX. "
            "Please confirm the input is not raw intensity data."
        )
    return warnings


# ---------------------------------------------------------------------------
# Coefficient downloading and caching
# ---------------------------------------------------------------------------


def _download_text(url: str, cache_name: str) -> str:
    """Return the file at url as UTF-8 text, caching the exact bytes served.

    Bytes, not text mode: on Windows, text mode wrote the organAging files' CRLF
    line endings as CR CR LF, which read back as a blank line after every row.
    """
    cached = _cache_dir() / cache_name
    checksum_file = _checksum_path(cached)
    if cached.exists():
        if checksum_file.exists():
            expected = checksum_file.read_text(encoding="utf-8").strip()
            actual = _sha256(cached)
            if expected and expected != actual:
                raise RuntimeError(
                    f"Checksum mismatch for cached download {cached.name}: "
                    f"expected {expected}, got {actual}"
                )
        return cached.read_bytes().decode("utf-8")
    resp = requests.get(url, timeout=30)
    resp.raise_for_status()
    cached.write_bytes(resp.content)
    write_text_lf(checksum_file, hashlib.sha256(resp.content).hexdigest() + "\n")
    return resp.content.decode("utf-8")


def download_organ_proteins() -> dict[str, list[str]]:
    text = _download_text(ORGAN_PROTEINS_URL, "GTEx_4x_FC_genes.json")
    return json.loads(text)


def download_coefficients(
    organs: list[str], generation: str, fold: int = 1, *,
    digests: dict[str, str] | None = None,
) -> dict[str, dict[str, float]]:
    """Download and parse coefficients for the given organs and generation.

    Returns {organ: {protein_or_Intercept: coefficient}}.
    """
    gens = ["gen1", "gen2"] if generation == "both" else [generation]
    result: dict[str, dict[str, float]] = {}

    for gen in gens:
        url_template = COEF_URL_TEMPLATES[gen]
        for organ in organs:
            key = f"{organ}_{gen}"
            cache_name = f"{organ}_{gen}_fold{fold}.csv"
            url = url_template.format(organ=organ)

            try:
                text = _download_text(url, cache_name)
            except requests.HTTPError:
                continue

            if digests is not None:
                digests[cache_name] = hashlib.sha256(text.encode("utf-8")).hexdigest()
            reader = csv.reader(io.StringIO(text))
            header = next(reader)
            # A blank line is not a fold row; counting one would shift every fold after it.
            rows = [row for row in reader if row]

            if fold < 1:
                raise ValueError("fold must be a positive 1-based index")
            if fold > len(rows):
                raise ValueError(
                    f"Requested fold {fold} for {organ} {gen}, but the coefficient "
                    f"file only has {len(rows)} fold rows."
                )

            fold_idx = fold - 1

            row = rows[fold_idx]
            coefs = {}
            for col_name, val in zip(header, row):
                try:
                    coefs[col_name] = float(val)
                except ValueError:
                    continue

            # Without a protein weight every prediction for this organ would be NaN, with no warning.
            if not any(name != "Intercept" for name in coefs):
                raise ValueError(
                    f"{organ} {gen} fold {fold} has no numeric protein coefficients in "
                    f"{cache_name}. Delete that file from the proteomics-clock cache to "
                    "download it again."
                )

            result[key] = coefs

    return result


# ---------------------------------------------------------------------------
# Prediction
# ---------------------------------------------------------------------------


def predict_organ_ages(
    df: pd.DataFrame,
    coefficients: dict[str, dict[str, float]],
    organs: list[str],
    generation: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Predict organ ages for given generation.

    Returns (predictions_df, missing_proteins_df).
    """
    predictions = pd.DataFrame({"sample_id": df["sample_id"] if "sample_id" in df.columns else range(len(df))})
    missing_rows: list[dict[str, str]] = []

    for organ in organs:
        key = f"{organ}_{generation}"
        if key in coefficients:
            coefs = coefficients[key]
        elif organ in coefficients:
            coefs = coefficients[organ]
        else:
            continue
        intercept = coefs.get("Intercept", 0.0) if generation == "gen1" else 0.0
        protein_coefs = {k: v for k, v in coefs.items() if k != "Intercept"}

        available = [p for p in protein_coefs if p in df.columns]
        missing = [p for p in protein_coefs if p not in df.columns]

        for protein in missing:
            missing_rows.append({"organ": organ, "protein": protein, "generation": generation})

        if not available:
            predictions[organ] = np.nan
            continue

        vals = df[available].values.astype(float)
        weights = np.array([protein_coefs[p] for p in available])
        predictions[organ] = intercept + vals @ weights

    missing_df = pd.DataFrame(missing_rows, columns=["organ", "protein", "generation"])
    return predictions, missing_df


def mortality_to_years(hazard_values: np.ndarray) -> np.ndarray:
    """Invert the Gompertz fit so a relative log hazard of 0 maps to the cohort mean age (57.29 y).

    Not the organAging README formula, (-avg + x)/slope - intercept: that is not the inverse and adds 6.13 y.
    """
    return (GOMPERTZ_AVG_HAZARD + hazard_values - GOMPERTZ_INTERCEPT) / GOMPERTZ_SLOPE


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------


def plot_organ_distributions(predictions: pd.DataFrame, outpath: Path) -> None:
    numeric = predictions.select_dtypes(include=["number"])
    numeric = numeric.dropna(axis=1, how="all")
    if numeric.empty:
        return
    fig, ax = plt.subplots(figsize=(max(8, 0.8 * len(numeric.columns)), 6))
    ax.boxplot(
        [numeric[col].dropna().values for col in numeric.columns],
        tick_labels=numeric.columns,
    )
    ax.set_xticklabels(numeric.columns, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("Predicted biological age (years)")
    ax.set_title("Organ-Specific Proteomic Age Predictions")
    plt.tight_layout()
    plt.savefig(outpath, dpi=180)
    plt.close()


def plot_organ_correlation(predictions: pd.DataFrame, outpath: Path) -> None:
    import seaborn as sns
    numeric = predictions.select_dtypes(include=["number"]).dropna(axis=1, how="all")
    if numeric.shape[1] < 2:
        return
    corr = numeric.corr("pearson")
    fig, ax = plt.subplots(figsize=(max(6, 0.5 * len(corr.columns)), max(5, 0.4 * len(corr.columns))))
    sns.heatmap(corr, vmin=-1, vmax=1, cmap="RdBu_r", annot=corr.shape[0] <= 12, fmt=".2f", ax=ax)
    ax.set_title("Organ Clock Correlation (Pearson)")
    plt.tight_layout()
    plt.savefig(outpath, dpi=180)
    plt.close()


def plot_organ_heatmap(predictions: pd.DataFrame, sample_ids: pd.Series, outpath: Path) -> None:
    import seaborn as sns
    numeric = predictions.select_dtypes(include=["number"]).dropna(axis=1, how="all")
    if numeric.empty:
        return
    fig, ax = plt.subplots(figsize=(max(8, 0.6 * len(numeric.columns)), max(4, 0.3 * len(numeric))))
    sns.heatmap(numeric.values, xticklabels=numeric.columns, yticklabels=sample_ids.values,
                cmap="YlOrRd", ax=ax)
    ax.set_title("Biological Age by Organ and Sample")
    ax.set_xlabel("Organ Clock")
    ax.set_ylabel("Sample")
    plt.xticks(rotation=45, ha="right", fontsize=8)
    plt.yticks(fontsize=7)
    plt.tight_layout()
    plt.savefig(outpath, dpi=180)
    plt.close()


# ---------------------------------------------------------------------------
# Report generation
# ---------------------------------------------------------------------------


def _clean_replay(output_dir: Path) -> bool:
    """Allow only the saved script in an otherwise fresh output directory."""
    replay_dir = os.environ.get("PROTEOMICS_CLOCK_REPLAY_DIR")
    repro = output_dir / "reproducibility"
    script = repro / "commands.sh"
    return (
        replay_dir is not None and Path(replay_dir).resolve() == output_dir.resolve()
        and list(output_dir.iterdir()) == [repro]
        and repro.is_dir() and not repro.is_symlink()
        and list(repro.iterdir()) == [script]
        and script.is_file() and not script.is_symlink() and script.stat().st_nlink == 1
    )


def write_reproducibility(
    output_dir: Path, input_path: Path, *, demo: bool, organs: list[str], generation: str,
    fold: int, convert_mortality_to_years: bool, age_column: str | None, verbose: bool,
) -> None:
    if demo:
        args: list[str | ReproPath | ReproShellArg] = ["--demo"]
    elif input_path.is_relative_to(_PROJECT_ROOT):
        relative = input_path.relative_to(_PROJECT_ROOT).as_posix()
        args = ["--input", ReproShellArg('"$CLAWBIO_ROOT"/' + shlex.quote(relative))]
    else:
        args = ["--input", input_path.as_posix()]
    args.extend([
        "--output", ReproPath(output_dir, "output_dir"),
        f"--organs={','.join(organs)}",
        "--generation", generation, "--fold", str(fold),
        f"--age-column={age_column or ''}",
    ])
    if not convert_mortality_to_years:
        args.append("--no-convert-mortality")
    if verbose:
        args.append("--verbose")
    command = ReproCommand(
        Path(__file__).resolve().relative_to(_PROJECT_ROOT), args,
        preflight=['export PROTEOMICS_CLOCK_REPLAY_DIR="$OUTPUT_DIR"'],
    )
    write_portable_commands_sh(output_dir, command)
    write_environment_yml(
        output_dir, "clawbio-proteomics-clock", pip_deps=[],
        conda_deps=["pandas", "numpy", "matplotlib>=3.9", "seaborn>=0.13", "requests", "pyyaml"],
    )
    files = sorted(path for path in output_dir.rglob("*") if path.is_file())
    write_checksums(files, output_dir, anchor=output_dir)


def write_report(
    output_dir: Path,
    input_desc: str,
    organs: list[str],
    generation: str,
    fold: int,
    input_warnings: list[str],
    gen1_preds: pd.DataFrame | None,
    gen2_preds: pd.DataFrame | None,
    missing_df: pd.DataFrame,
    metadata_json: dict,
) -> None:
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    n_samples = gen1_preds.shape[0] if gen1_preds is not None else (gen2_preds.shape[0] if gen2_preds is not None else 0)

    summary_rows = []
    for preds, gen_label in [(gen1_preds, "gen1"), (gen2_preds, "gen2")]:
        if preds is None:
            continue
        for col in preds.columns:
            if col == "sample_id":
                continue
            series = pd.to_numeric(preds[col], errors="coerce")
            valid = series.dropna()
            if valid.empty:
                continue
            summary_rows.append(
                f"| {col} | {gen_label} | {valid.count()} | {valid.mean():.2f} | {valid.std(ddof=1):.2f} |"
            )

    summary_block = "\n".join(summary_rows) if summary_rows else "| (none) | - | 0 | n/a | n/a |"

    missing_counts = {}
    if not missing_df.empty:
        for (organ, gen), group in missing_df.groupby(["organ", "generation"]):
            missing_counts[f"{organ} ({gen})"] = len(group)
    missing_block = (
        "No missing proteins were detected."
        if not missing_counts
        else "\n".join([f"- {k}: {v} missing" for k, v in sorted(missing_counts.items())])
    )
    sanity_block = (
        "- No obvious unit issues detected."
        if not input_warnings
        else "\n".join([f"- {warning}" for warning in input_warnings])
    )

    gen2_units = (
        "converted to years via Gompertz transform"
        if metadata_json["convert_mortality_to_years"] else "reported in log-hazard units"
    )
    report = f"""# ClawBio Proteomics Clock Report

**Date**: {now}
**Input**: `{input_desc}`
**Samples**: {n_samples}
**Organs requested**: {", ".join(organs)}
**Generation**: {generation}
**Fold**: {fold}

## Method

Organ-specific proteomic aging clocks from Goeminne et al. (2025).
Predictions are computed as weighted sums of Olink NPX protein values
using elastic net coefficients trained on UK Biobank data.

- **Gen1 (chronological)**: predicted age = intercept + sum(NPX_i * coef_i)
- **Gen2 (mortality-based)**: predicted log-hazard = sum(NPX_i * coef_i), {gen2_units}

## Outputs

- Gen1 predictions: `tables/predictions_gen1.csv`
- Gen2 predictions: `tables/predictions_gen2.csv`
- Summary: `tables/prediction_summary.csv`
- Missing proteins: `tables/missing_proteins.csv`
- Metadata: `tables/clock_metadata.json`

## Prediction Summary

| Organ | Generation | N | Mean | Std |
|---|---|---:|---:|---:|
{summary_block}

## Missing Proteins

{missing_block}

## Input Sanity

{sanity_block}

## Reproducibility

- Commands: `reproducibility/commands.sh`
- Environment: `reproducibility/environment.yml`
- Checksums: `reproducibility/checksums.sha256`

## Citation

{CITATION}

## Disclaimer

{DISCLAIMER}
"""
    write_text_lf(output_dir / "report.md", report)


# ---------------------------------------------------------------------------
# Main analysis pipeline
# ---------------------------------------------------------------------------


def run_analysis(
    output_dir: Path,
    organs: list[str],
    generation: str,
    fold: int,
    convert_mortality_to_years: bool,
    age_column: str | None,
    verbose: bool,
    input_path: Path | None = None,
    demo: bool = False,
) -> dict:
    if output_dir.exists() and any(output_dir.iterdir()) and not _clean_replay(output_dir):
        raise FileExistsError(
            f"Output directory '{output_dir}' is not empty. "
            "Choose a new --output path to avoid overwriting."
        )

    if input_path is None or not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    source = input_path.parent.resolve() / input_path.name
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "tables").mkdir(exist_ok=True)
    (output_dir / "figures").mkdir(exist_ok=True)

    if verbose:
        print(f"Loading input: {input_path}")
    df = load_input(input_path)
    if df.empty:
        raise ValueError("Input data is empty")
    input_warnings = assess_input_npx_scale(df)

    if verbose:
        print(f"Downloading coefficients for {len(organs)} organs, generation={generation}, fold={fold}")
    digests = {}
    coefficients = download_coefficients(organs, generation, fold, digests=digests)
    if not coefficients:
        raise RuntimeError("No coefficients could be downloaded. Check network and organ names.")

    gen1_preds = None
    gen2_preds = None
    all_missing = pd.DataFrame(columns=["organ", "protein", "generation"])

    if generation in ("gen1", "both"):
        if verbose:
            print("Predicting gen1 (chronological) ages...")
        gen1_preds, gen1_missing = predict_organ_ages(df, coefficients, organs, "gen1")
        all_missing = pd.concat([all_missing, gen1_missing], ignore_index=True)

    if generation in ("gen2", "both"):
        if verbose:
            print("Predicting gen2 (mortality-based) ages...")
        gen2_preds, gen2_missing = predict_organ_ages(df, coefficients, organs, "gen2")
        all_missing = pd.concat([all_missing, gen2_missing], ignore_index=True)

        if convert_mortality_to_years and gen2_preds is not None:
            for col in gen2_preds.columns:
                if col == "sample_id":
                    continue
                vals = gen2_preds[col].values.astype(float)
                gen2_preds[col] = mortality_to_years(vals)

    # Save tables
    if gen1_preds is not None:
        gen1_preds.to_csv(output_dir / "tables" / "predictions_gen1.csv", index=False)
    else:
        pd.DataFrame().to_csv(output_dir / "tables" / "predictions_gen1.csv", index=False)

    if gen2_preds is not None:
        gen2_preds.to_csv(output_dir / "tables" / "predictions_gen2.csv", index=False)
    else:
        pd.DataFrame().to_csv(output_dir / "tables" / "predictions_gen2.csv", index=False)

    # Build summary
    summary_parts = []
    for preds, gen_label in [(gen1_preds, "gen1"), (gen2_preds, "gen2")]:
        if preds is None:
            continue
        numeric = preds.select_dtypes(include=["number"])
        if numeric.empty:
            continue
        desc = numeric.describe().T.reset_index().rename(columns={"index": "organ"})
        desc["generation"] = gen_label
        summary_parts.append(desc)
    if summary_parts:
        summary = pd.concat(summary_parts, ignore_index=True)
    else:
        summary = pd.DataFrame()
    summary.to_csv(output_dir / "tables" / "prediction_summary.csv", index=False)
    all_missing.to_csv(output_dir / "tables" / "missing_proteins.csv", index=False)

    # Clock metadata
    metadata = {
        "organs_requested": organs,
        "generation": generation,
        "fold": fold,
        "n_coefficients_loaded": len(coefficients),
        "convert_mortality_to_years": convert_mortality_to_years,
        "input_sanity_warnings": input_warnings,
    }
    write_text_lf(output_dir / "tables" / "clock_metadata.json", json.dumps(metadata, indent=2))

    # Figures — use gen1 preferentially, fall back to gen2
    plot_preds = gen1_preds if gen1_preds is not None else gen2_preds
    if plot_preds is not None:
        sample_ids = plot_preds["sample_id"] if "sample_id" in plot_preds.columns else pd.Series(range(len(plot_preds)))
        numeric_preds = plot_preds.drop(columns=["sample_id"], errors="ignore")
        plot_organ_distributions(numeric_preds, output_dir / "figures" / "organ_distributions.png")
        plot_organ_correlation(numeric_preds, output_dir / "figures" / "organ_correlation.png")
        plot_organ_heatmap(numeric_preds, sample_ids, output_dir / "figures" / "organ_heatmap.png")

    # Report
    write_report(
        output_dir=output_dir,
        input_desc=source.name if demo else str(source),
        organs=organs,
        generation=generation,
        fold=fold,
        input_warnings=input_warnings,
        gen1_preds=gen1_preds,
        gen2_preds=gen2_preds,
        missing_df=all_missing,
        metadata_json=metadata,
    )

    clocks_found = []
    for preds in [gen1_preds, gen2_preds]:
        if preds is not None:
            clocks_found.extend([c for c in preds.columns if c != "sample_id"])

    summary = {"n_samples": int(df.shape[0]), "clocks_found": clocks_found}
    write_result_json(
        output_dir=output_dir,
        skill="proteomics-clock",
        version=skill_version(__file__),
        summary=summary,
        data={**metadata, "age_column": age_column or None, "coefficient_sha256": digests},
        input_checksum=_sha256(input_path),
        datasets=[Dataset("https://github.com", "ludgergoeminne/organAging", ORGANAGING_COMMIT)],
    )
    write_reproducibility(
        output_dir, source, demo=demo, organs=organs, generation=generation, fold=fold,
        convert_mortality_to_years=convert_mortality_to_years, age_column=age_column, verbose=verbose,
    )
    return {"output_dir": str(output_dir), "input": str(input_path), **summary}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Compute organ-specific biological age from Olink proteomic data "
        "(Goeminne et al. 2025)"
    )
    parser.add_argument("--input", help="Olink NPX file (.csv/.tsv/.csv.gz/.tsv.gz)")
    parser.add_argument("--output", required=True, help="Output directory")
    parser.add_argument(
        "--organs",
        help="Comma-separated organ list; defaults to all 23 organs (excluding Bladder)",
    )
    parser.add_argument(
        "--generation",
        default="both",
        choices=["gen1", "gen2", "both"],
        help="Model generation: gen1 (chronological), gen2 (mortality), or both (default: both)",
    )
    parser.add_argument(
        "--fold",
        type=int,
        default=1,
        help="Cross-validation fold to use (1-5, default: 1)",
    )
    parser.add_argument(
        "--no-convert-mortality",
        action="store_true",
        help="Keep gen2 output as log-hazard ratios instead of converting to years",
    )
    parser.add_argument(
        "--age-column",
        default="age",
        help="Column name for chronological age (for residual calculation)",
    )
    parser.add_argument("--demo", action="store_true", help="Use bundled synthetic demo data")
    parser.add_argument("--verbose", action="store_true", help="Enable verbose output")
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    if args.demo:
        input_path = _get_skill_data_dir() / "demo_olink_npx.csv.gz"
    else:
        if not args.input:
            parser.error("Provide --input or use --demo")
        input_path = Path(args.input)

    organs = parse_organ_list(args.organs)

    result = run_analysis(
        output_dir=Path(args.output),
        organs=organs,
        generation=args.generation,
        fold=args.fold,
        convert_mortality_to_years=not args.no_convert_mortality,
        age_column=args.age_column,
        verbose=args.verbose,
        input_path=input_path,
        demo=args.demo,
    )

    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
