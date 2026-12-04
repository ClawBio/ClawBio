#!/usr/bin/env python3
"""GWAS simulation: synthetic phenotypes from PLINK genotypes, cohort GWAS and truth audit.

Runs the three stages in order and writes report.md, result.json, figures/, tables/
and a reproducibility bundle under --output:

  1. scripts/gwas_sim_simulate.py       QC, cohorts, covariates, phenotypes, error fixtures
  2. scripts/gwas_sim_refine.py         truth-blind full-variant GWAS per cohort
  3. scripts/gwas_sim_validate_full.py  independent audit against the simulated truth
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SKILL = Path(__file__).resolve().parent
SCRIPTS = SKILL / "scripts"
NAME = "gwas-simulation"
VERSION = "0.2.0"
DISCLAIMER = "*ClawBio is a research tool. Not a medical device.*"
OURS = ("report.md", "result.json", "figures", "tables", "simulation", "full_gwas",
        "demo_input", "reproducibility")
QUANTITATIVE = ("null", "oligogenic", "polygenic")
SMALL_COHORT = 1000


def load_reproducibility():
    """Use ClawBio's helpers inside a ClawBio checkout, else the bundled stand-in."""
    for parent in SKILL.parents:
        if (parent / "clawbio" / "common" / "reproducibility.py").is_file():
            sys.path.insert(0, str(parent))
            try:
                from clawbio.common import reproducibility
                return reproducibility, parent
            except ImportError:
                sys.path.remove(str(parent))
                break
    spec = importlib.util.spec_from_file_location("gwas_sim_repro", SCRIPTS / "gwas_sim_repro.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module  # dataclasses look their module up while building
    spec.loader.exec_module(module)
    return module, SKILL.parents[1]


def resolve_prefix(path: Path) -> Path:
    """Accept a PLINK prefix or any one of its .bed/.bim/.fam files."""
    path = Path(path)
    prefix = path.with_suffix("") if path.suffix in (".bed", ".bim", ".fam") else path
    for extension in ("bed", "bim", "fam"):
        member = Path(f"{prefix}.{extension}")
        if not member.is_file():
            raise FileNotFoundError(f"PLINK file not found: {member.name}")
    return prefix


def prepare_output(out: Path) -> None:
    """Allow a new or empty folder, or a previous run of this skill (which is replaced)."""
    if not out.exists():
        out.mkdir(parents=True)
        return
    previous = out / "result.json"
    ours = False
    if previous.is_file():
        try:
            ours = json.loads(previous.read_text()).get("skill") == NAME
        except (ValueError, AttributeError):
            ours = False
    present = [name for name in OURS if (out / name).exists()]
    if present and not ours:
        raise FileExistsError(f"--output already holds {', '.join(present)} from another run; "
                              "choose a new or empty folder")
    for name in present:
        target = out / name
        shutil.rmtree(target) if target.is_dir() else target.unlink()


def stage(label: str, script: str, *args) -> None:
    print(f"[{NAME}] {label}", flush=True)
    env = {**os.environ, "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS", "1"),
           "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", "1")}
    result = subprocess.run([sys.executable, str(SCRIPTS / script), *map(str, args)],
                            capture_output=True, text=True, env=env)
    if result.returncode:
        sys.stderr.write(result.stdout[-2000:] + result.stderr[-4000:])
        raise SystemExit(f"[{NAME}] {label} failed (exit {result.returncode})")


def read_table(path: Path) -> pd.DataFrame:
    # "null" is a trait name here, not a missing value.
    return pd.read_csv(path, sep="\t", keep_default_na=False, na_values=["NA"])


def clean(value):
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, (np.floating, float)):
        return None if not np.isfinite(value) else float(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def detected(diagnostics: dict) -> dict:
    """Whether each planted error was flagged by its truth-blind diagnostic."""
    flags = {}
    for name, value in diagnostics.items():
        if name.startswith("confounding_age_pc1"):
            continue
        if name in ("population_stratification", "covariate_confounding", "batch_effects"):
            flags[name] = value < 0.05
        else:
            flags[name] = bool(value)
    return flags


def summarise(out: Path, input_name: str, config_name: str) -> dict:
    sim, gwas = out / "simulation", out / "full_gwas"
    manifest = json.loads((sim / "simulation_manifest.json").read_text())
    summary = json.loads((gwas / "summary.json").read_text())
    audit = read_table(gwas / "truth_audit.tsv")
    aggregate = pd.read_csv(sim / "benchmark" / "aggregate.tsv", sep="\t", header=[0, 1],
                            index_col=0, keep_default_na=False, na_values=["NA"])
    means = aggregate["mean"]
    source = manifest["source"]
    sizes = manifest["cohorts"]["sizes"]
    models = {name: {key: report[key] for key in (
        "target_h2", "realized_model_h2", "h2_after_covariate_projection") if key in report}
        for name, report in manifest["models"].items()}
    association = []
    for cohort, result in summary.items():
        for trait, stats in result["association"].items():
            association.append({"cohort": cohort, "trait": trait, **{key: stats.get(key) for key in (
                "qc_pass", "genomewide_hits", "lambda_gc", "selected_model",
                "holdout_type_i_at_0.05", "calibration_screen_pass")}})
    warnings = []
    if min(sizes.values()) < SMALL_COHORT:
        warnings.append(f"The smaller cohort has {min(sizes.values()):,} people (under {SMALL_COHORT:,}). "
                        "Genome-wide recovery is expected to be near zero, so this run mainly checks "
                        "calibration and data handling.")
    failed = [row for row in association if row["calibration_screen_pass"] is False]
    if failed:
        warnings.append("Binary calibration screen failed for: "
                        + ", ".join(f"{row['cohort']} {row['trait']}" for row in failed))
    benchmark = means.reindex(columns=["direct_power", "power_with_proxies", "expected_power_approx",
                                       "type_i_error", "lambda_gc"])
    return clean({
        "skill": NAME, "version": VERSION,
        "input": {"name": input_name, "sha256": source["sha256"], "samples": source["samples"],
                  "variants": source["variants"]},
        "config": config_name, "seed": manifest["seed"], "software": manifest["software"],
        "qc": {key: source[key] for key in ("sample_qc_retained", "flagged_related_pairs",
                                            "related_samples_removed", "cohort_variants", "pca_variants")},
        "cohorts": {"sizes": sizes, "participant_overlap": manifest["cohorts"]["participant_overlap"],
                    "derived_from_one_source": True},
        "models": models,
        "benchmark": {scenario: row.to_dict() for scenario, row in benchmark.iterrows()},
        "association": association,
        "audit": {"passed": True, "rows": audit.to_dict(orient="records")},
        "error_diagnostics": {"detected": detected(manifest["error_diagnostics"]),
                              "values": manifest["error_diagnostics"]},
        "warnings": warnings,
    })


def fmt(value, digits=3):
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return "—"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, float):
        return f"{value:.{digits}g}"
    return str(value)


def table(rows, columns):
    lines = ["| " + " | ".join(label for _, label in columns) + " |",
             "|" + "---|" * len(columns)]
    lines += ["| " + " | ".join(fmt(row.get(key)) for key, _ in columns) + " |" for row in rows]
    return "\n".join(lines)


def write_report(out: Path, result: dict) -> None:
    sizes = result["cohorts"]["sizes"]
    audit = result["audit"]["rows"]
    nulls = [row for row in audit if row["trait"] == "null"]
    lines = [
        "# GWAS Simulation Report", "",
        f"**Input**: `{result['input']['name']}` ({result['input']['samples']:,} samples, "
        f"{result['input']['variants']:,} variants)  ",
        f"**Seed**: {result['seed']} · **Config**: `{result['config']}` · **Skill version**: {result['version']}",
        "",
        "Both cohorts are simulations derived from one source dataset. They are not independent "
        "replication, and every phenotype and covariate is synthetic.", "",
        "## Summary", "",
        f"- QC kept {result['qc']['sample_qc_retained']:,} samples; {result['qc']['related_samples_removed']:,} "
        f"related samples were removed. Cohorts A and B hold {sizes['A']:,} and {sizes['B']:,} people "
        f"with {result['cohorts']['participant_overlap']} overlap and {result['qc']['cohort_variants']:,} variants each.",
        "- Null trait, share of tests with p ≤ 0.05 (expected 0.05): "
        + ", ".join(f"{row['cohort']} {fmt(row['null_p_le_0.05'])}" for row in nulls) + ".",
        f"- Truth audit passed. {sum(result['error_diagnostics']['detected'].values())} of "
        f"{len(result['error_diagnostics']['detected'])} planted errors were detected.",
    ]
    lines += [f"- ⚠️ {warning}" for warning in result["warnings"]]
    lines += ["", "## Simulated models", "",
              table([{"model": name, **values} for name, values in result["models"].items()],
                    [("model", "Model"), ("target_h2", "Target h²"), ("realized_model_h2", "Realized h²"),
                     ("h2_after_covariate_projection", "h² after covariates")]),
              "", "## Cohort GWAS and truth audit", "",
              table(audit, [("cohort", "Cohort"), ("trait", "Trait"), ("tested", "Variants tested"),
                            ("causal_total", "Causal"), ("causal_hits", "Causal hits"),
                            ("causal_hits_including_ld_proxies", "Hits incl. LD proxies"),
                            ("causal_direction_concordance", "Direction concordance"),
                            ("structural_ci_coverage", "95% CI coverage")]),
              "", "## Calibration", "",
              table(result["association"], [("cohort", "Cohort"), ("trait", "Trait"),
                                            ("lambda_gc", "λGC"), ("genomewide_hits", "Hits p ≤ 5e-8"),
                                            ("selected_model", "Binary model"),
                                            ("holdout_type_i_at_0.05", "Held-out type I at 0.05"),
                                            ("calibration_screen_pass", "Screen passed")]),
              "", "## Repeated reference benchmark", "",
              "Mean over the configured replicate draws on the benchmark panel.", "",
              table([{"scenario": name, **values} for name, values in result["benchmark"].items()],
                    [("scenario", "Scenario"), ("direct_power", "Direct power"),
                     ("power_with_proxies", "Power with proxies"), ("expected_power_approx", "Expected power"),
                     ("type_i_error", "Type I error"), ("lambda_gc", "λGC")]),
              "", "## Planted error detection", "",
              table([{"error": name, "detected": flag}
                     for name, flag in result["error_diagnostics"]["detected"].items()],
                    [("error", "Planted error"), ("detected", "Detected")]),
              "", "## Files", "",
              "- `figures/`: QQ and Manhattan plots per cohort and trait",
              "- `tables/truth_audit.tsv`, `tables/benchmark_aggregate.tsv`",
              "- `simulation/`: cohort genotypes, phenotypes, covariates, manifest, error fixtures; "
              "`simulation/truth/` holds the answer key and is for scoring only",
              "- `full_gwas/`: per-variant summaries and the HTML plot index",
              "- `reproducibility/`: `commands.sh`, `environment.yml`, `checksums.sha256`",
              "", DISCLAIMER, ""]
    (out / "report.md").write_text("\n".join(lines))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", type=Path, help="PLINK prefix, or its .bed/.bim/.fam file")
    parser.add_argument("--output", type=Path, required=True, help="output folder (new, empty, or a previous run)")
    parser.add_argument("--demo", action="store_true", help="run on wholly synthetic demo genotypes")
    parser.add_argument("--config", type=Path, help="copy of simulation_config.yaml to use")
    parser.add_argument("--seed", type=int, help="override the configured seed")
    args = parser.parse_args(argv)
    if not args.demo and args.input is None:
        parser.error("provide --input <PLINK prefix> or --demo")
    out = args.output.resolve()
    try:
        prefix = None if args.demo else resolve_prefix(args.input).resolve()
        prepare_output(out)
    except (FileNotFoundError, FileExistsError) as error:
        parser.error(str(error))

    config = args.config.resolve() if args.config else None
    if args.demo:
        stage("Generating synthetic demo genotypes", "gwas_sim_demo_input.py", "--out", out / "demo_input")
        prefix = out / "demo_input" / "demo"
        config = config or out / "demo_input" / "config.yaml"
    simulate = ["--bfile", prefix, "--out", out / "simulation"]
    simulate += ["--config", config] if config else []
    simulate += ["--seed", args.seed] if args.seed is not None else []
    stage("Simulating cohorts and phenotypes", "gwas_sim_simulate.py", *simulate)
    stage("Running truth-blind cohort GWAS", "gwas_sim_refine.py",
          "--simulation", out / "simulation", "--out", out / "full_gwas")
    stage("Auditing against simulated truth", "gwas_sim_validate_full.py",
          "--simulation", out / "simulation", "--full-gwas", out / "full_gwas")

    for folder in ("figures", "tables"):
        (out / folder).mkdir()
    for image in sorted((out / "full_gwas").glob("cohort_*/*.png")):
        shutil.copy2(image, out / "figures" / f"{image.parent.name}_{image.name}")
    shutil.copy2(out / "full_gwas" / "truth_audit.tsv", out / "tables" / "truth_audit.tsv")
    shutil.copy2(out / "simulation" / "benchmark" / "aggregate.tsv", out / "tables" / "benchmark_aggregate.tsv")

    config_name = config.name if config else "simulation_config.yaml (default)"
    result = summarise(out, "demo" if args.demo else prefix.name, config_name)
    (out / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    write_report(out, result)

    repro, root = load_reproducibility()
    command = (["--demo"] if args.demo else ["--input", repro.ReproPath(prefix)])
    if args.config:
        command += ["--config", repro.ReproPath(config)]
    if args.seed is not None:
        command += ["--seed", str(args.seed)]
    command += ["--output", repro.ReproPath(out, anchor="output_dir")]
    repro.write_portable_commands_sh(out, repro.ReproCommand(
        script_path=SKILL.relative_to(root) / "gwas_simulation.py", args=command,
        comment=f"Replay {NAME} {VERSION}"), repo_root=root)
    requirements = [line.strip() for line in (SKILL / "requirements.txt").read_text().splitlines()
                    if line.strip() and not line.startswith("#")]
    repro.write_environment_yml(out, f"clawbio-{NAME}", requirements,
                                python_version=".".join(platform.python_version_tuple()[:2]))
    files = sorted(path for path in out.rglob("*")
                   if path.is_file() and "reproducibility" not in path.relative_to(out).parts)
    repro.write_checksums(files, out, anchor=out)
    print(f"[{NAME}] Report: {out / 'report.md'}")


if __name__ == "__main__":
    main()
