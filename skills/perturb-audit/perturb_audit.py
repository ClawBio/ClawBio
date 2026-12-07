"""Perturbation Response Audit: local descriptive analysis of precomputed effects."""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import importlib.util
import json
import re
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

SKILL_DIR = Path(__file__).resolve().parent
ROOT = SKILL_DIR.parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from clawbio.common.checksums import sha256_file
from clawbio.common.report import (
    Dataset, generate_report_footer, generate_report_header, skill_version, write_result_json,
)
from clawbio.common.reproducibility import (
    ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh,
)


def _load(name):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


engine = _load("perturb_audit_engine")
io = _load("perturb_audit_io")
CAPABILITIES = {
    **engine.CAPABILITIES,
    "pairing_and_coverage": "implemented_explicit_generic_and_legacy_crispri",
    "generic_signature_adapter": "implemented_long_and_wide_declared_scales",
    "clawbio_native_bundle": "implemented",
    "baseline_free": "not_implemented",
}
DEFAULTS = dict(min_shared_genes=50, min_responding_genes=20, min_targets_for_decision=20,
                null_targets_per_query=256, min_null_for_weight=200, null_plot_samples=256,
                null_seed=17, checkpoint_queries=250, null_batch_size=32, pca_parallel_threshold=0.8)


def demo_inputs(seed=17):
    """Use the inherited synthetic numerical example through the neutral schema."""
    effects, contexts = engine.make_demo_inputs(seed)
    effect_cols = [c for c in effects if c.startswith("delta_")]
    effects = effects.rename(columns=dict(source="source_id", cell_line="context_id", target_gene="signature_id"))
    long = effects.melt(id_vars=["source_id", "context_id", "signature_id"], value_vars=effect_cols,
                        var_name="outcome_gene", value_name="effect")
    long["outcome_gene"] = long.outcome_gene.str.removeprefix("delta_")
    neutral = contexts[["source", "cell_line"]].rename(columns=dict(source="source_id", cell_line="context_id"))
    neutral["biological_id"] = contexts.cell_line
    neutral["condition_id"], neutral["include"], neutral["baseline_usable"] = "synthetic_resting", True, True
    baseline = contexts.melt(id_vars=["source", "cell_line"],
                             value_vars=[c for c in contexts if c.startswith("baseline_fraction_")],
                             var_name="outcome_gene", value_name="baseline_value")
    baseline = baseline.rename(columns=dict(source="source_id", cell_line="context_id"))
    baseline["outcome_gene"] = baseline.outcome_gene.str.removeprefix("baseline_fraction_")
    baseline["baseline_scale"] = "mean_fraction"
    signatures = pd.DataFrame({"signature_id": sorted(effects.signature_id.unique())})
    signatures["intervention_id"] = signatures.signature_id
    signatures["intervention_type"], signatures["dose_id"], signatures["time_id"] = "crispri", "synthetic_fixed", "synthetic_24h"
    manifest = json.loads((SKILL_DIR / "examples" / "synthetic_demo.json").read_text(encoding="utf-8"))
    return io.adapt_generic_signature_tables(effects=long, contexts=neutral, baselines=baseline,
                                             signatures=signatures, manifest=manifest)


def compare(prepared, **options):
    """Dispatch validated tables to the preserved diagnostic calculations."""
    m = prepared.manifest
    policy = dict(compatibility_mode=m["mode"])
    if m["mode"] == "generic":
        policy.update(eligible_modalities=m["eligible_intervention_types"], pairing_policy=m["pairing_policy"])
    available = engine.paired_source_availability(prepared.effects, prepared.contexts, **policy)
    if available["metadata"].empty or not available["delta_columns"]:
        raise ValueError("No eligible measured signatures")
    if available["tier_totals"].n_context_pairs.sum() == 0:
        raise ValueError("No eligible matched-signature cross-source context pairs under the declared policy")
    report = engine.compare_paired_sources(prepared.effects, prepared.contexts, availability=available,
                magnitude_threshold=m["magnitude_threshold"], expression_floor=m["expression_floor"], **options)
    report["policy"].update(compatibility_mode=m["mode"], pairing_policy=m["pairing_policy"],
                             effect_scale=m["effect_scale"], effect_definition=m["effect_definition"],
                             expression_units=m["baseline_scale"], baseline_mode=m["baseline_mode"],
                             heuristic_status="descriptive inherited thresholds; not calibrated or causal")
    # Do not publish a machine-specific checkpoint path.
    checkpoint = report["policy"].pop("checkpoint_directory", None)
    report["policy"]["checkpoint_run_id"] = Path(checkpoint).name if checkpoint else None
    eligibility = prepared.effects[["source", "cell_line", "target_gene", "modality"]].copy()
    measured = prepared.effects[available["delta_columns"]].notna().sum(axis=1)
    eligible = set(available["metadata"].effect_row)
    eligibility["measured_genes"] = measured
    eligibility["eligible"] = [i in eligible for i in range(len(eligibility))]
    eligibility["reason"] = ["eligible" if i in eligible else "no_measured_effects" if n == 0 else "excluded_intervention_or_context"
                              for i, n in enumerate(measured)]
    report["signature_eligibility"] = eligibility
    # Exact context-pair exclusions are retained alongside aggregate engine counts.
    pairs = []
    if m["mode"] == "generic":
        all_meta = prepared.effects.merge(prepared.contexts[["source", "cell_line", "biological_id", "condition_id"]],
                                         on=["source", "cell_line"], validate="many_to_one")
        for signature, frame in all_meta.groupby("target_gene", sort=True):
            for left, right in combinations(frame.itertuples(), 2):
                if left.source == right.source:
                    continue
                same_bio = left.biological_id == right.biological_id
                same_condition = left.condition_id == right.condition_id
                reason = ("ineligible_signature" if left.Index not in eligible or right.Index not in eligible else
                          "same_biology_condition_mismatch" if same_bio and not same_condition else
                          "condition_mismatch" if not same_condition and m["pairing_policy"] == "same_condition" else
                          "eligible_A" if same_bio else "eligible_B")
                pairs.append(dict(source_left=left.source, source_right=right.source, target_gene=signature,
                                  context_id_left=left.cell_line, context_id_right=right.cell_line, reason=reason))
    report["pair_eligibility"] = pd.DataFrame(pairs, columns=["source_left", "source_right", "target_gene", "context_id_left", "context_id_right", "reason"])
    return report


def _public_table(name, table):
    """Keep centering method names stable; expose neutral signature identities."""
    name = name.replace("target", "signature")
    rename = {c: c.replace("target_gene", "signature_id").replace("targets", "signatures")
              for c in table if "target_gene" in c or "targets" in c}
    rename.update({"cell_line": "context_id", "biological_line": "biological_id"})
    return name, table.rename(columns=rename)


def render_plots(report, directory):
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    directory.mkdir(parents=True, exist_ok=True)
    figures = {
        "centering_variance": engine.render_centering_variance({"source_summary": report["centering_source_summary"]}),
        "row_mean_distribution": engine.render_row_mean_distribution({"row_means": report["centering_row_means"]}),
        "signed_attenuation": engine.render_signed_attenuation(report),
    }
    for tier in ("A", "B"):
        for mode in report["policy"]["centering_variants"]:
            figures[f"agreement_{tier}_{mode}"] = engine.render_pair_agreement(report, tier, mode)
            figures[f"specificity_{tier}_{mode}"] = engine.render_target_specificity(report, tier, centering=mode)
    for name, figure in figures.items():
        # Preserve method tokens such as target_centered while neutralizing prose.
        from matplotlib.text import Text
        for label in figure.findobj(Text):
            value = re.sub(r"\btarget(s?)\b", r"perturbation\1", label.get_text())
            value = re.sub(r"\bTarget(s?)\b", r"Perturbation\1", value)
            label.set_text(value.replace("cell line", "biological context"))
        FigureCanvasAgg(figure)
        figure.savefig(directory / f"{name}.png", dpi=140)
        figure.clear()


def write_clawbio_bundle(report, directory, *, prepared, options, replay_args, plots=True):
    """Publish the canonical tables and the shared ClawBio report/result/replay bundle."""
    out = Path(directory)
    tables = out / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    index = {}
    for name, value in sorted(report.items()):
        if isinstance(value, pd.DataFrame):
            name, value = _public_table(name, value)
            value.to_parquet(tables / f"{name}.parquet", index=False)
            index[name] = dict(path=f"tables/{name}.parquet", rows=len(value), columns=list(value.columns))
    for name, value in (("signature_metadata", prepared.signatures), ("context_metadata", prepared.context_metadata)):
        value.to_parquet(tables / f"{name}.parquet", index=False)
        index[name] = dict(path=f"tables/{name}.parquet", rows=len(value), columns=list(value.columns))
    # Small, readable headline export; full diagnostics remain lossless Parquet.
    _public_table("source_pair_summary", report["source_pair_summary"])[1].to_csv(tables / "source_pair_summary.csv", index=False, float_format="%.9g")
    (tables / "index.json").write_text(json.dumps(index, indent=2), encoding="utf-8")
    (out / "policy.json").write_text(json.dumps(report["policy"], indent=2), encoding="utf-8")
    m = prepared.manifest
    (out / "resolved_manifest.json").write_text(json.dumps(m, indent=2), encoding="utf-8")
    (out / "capabilities.json").write_text(json.dumps(CAPABILITIES, indent=2), encoding="utf-8")
    provenance = dict(engine_origin_commit=engine.SOURCE_COMMIT, engine_origin_path=engine.SOURCE_PATH,
                      extraction_sha256=engine.PRESERVED_CORE_SHA256,
                      integrated_engine_sha256=hashlib.sha256(Path(engine.__file__).read_text(encoding="utf-8").encode()).hexdigest(),
                      inputs=[dict(name=p.name, sha256=sha256_file(p)) for p in prepared.inputs],
                      packages={p: importlib.metadata.version(p) for p in ("numpy", "pandas", "scipy", "pyarrow", "matplotlib")},
                      analysis_options=options, data_access="local_only", synthetic=not bool(prepared.inputs))
    (out / "provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    if plots:
        render_plots(report, out / "figures")
    summary = dict(signatures=len(prepared.effects), outcome_genes=len([c for c in prepared.effects if c.startswith("delta_")]),
                   matched_context_pairs=int(report["tier_totals"].n_context_pairs.sum()),
                   eligible_signatures=int(report["signature_eligibility"].eligible.sum()),
                   fitting_weight_hints_available=int(report["target_reproducibility"].fitting_weight_hint.notna().sum()))
    text = generate_report_header("Perturbation Response Audit", "perturb-audit", skill_version(__file__), prepared.inputs)
    if not prepared.inputs:
        text += "\nSynthetic offline demonstration; these are simulated interventions and measurements.\n"
    text += (f"\nEffect scale: `{m['effect_scale']}`; direction: `{m['effect_direction']}`.\n"
             f"Definition: {m['effect_definition']}. Gene namespace: `{m['gene_namespace']}`.\n"
             f"Baseline: `{m['baseline_scale']}` / `{m['baseline_mode']}`. Pairing: `{m['pairing_policy']}`. Mode: `{m['mode']}`.\n"
             f"\n{summary['signatures']} input signatures, {summary['outcome_genes']} outcome genes, "
             f"{summary['matched_context_pairs']} eligible matched context pairs. "
             f"Magnitude threshold {m['magnitude_threshold']}; expression floor {m['expression_floor']}.\n"
             f"Mismatch seed {options['null_seed']}; up to {options['null_targets_per_query']} distinct candidates per query. "
             f"Reliability requires {options['min_null_for_weight']} valid mismatches in each contributing context query. "
             f"Available fitting-weight hints: {summary['fitting_weight_hints_available']}.\n"
             "\nTier A means identical declared biological identity and condition. It does not establish technical replication. "
             "Tier B compares different biological identities and remains context-confounded. "
             "Missing effects and controls remain unavailable; measured zero is retained.\n"
             "\n## Diagnostic findings\n\n" + engine.paired_source_summary(report) + "\n"
             "\n## Methods and limits\n\n"
             "Centering variants: " + ", ".join(report["policy"]["centering_variants"]) + ". "
             "gene_centered removes each row mean on the actual comparison axis; target_centered removes the block per-gene mean; "
             "double_centered performs both; col_orthogonal projects out the row-centered block mean. "
             "These are distinct from first-SVD removal. Response masks use raw effects. "
             "Residual PCA mean imputation is restricted to its operator; irregular missingness makes the energy decomposition approximate.\n"
             "\nReliability and decision labels use inherited, uncalibrated heuristics. Discrimination is a sampled reference, "
             "not a p-value or official PDS. Quartiles are descriptive, not confidence intervals. "
             "No predictive weights or shrinkage are applied. Context means use all supplied eligible signatures; "
             "a training-only fit/transform API is unavailable. Use fold-isolated inputs for model development.\n"
             "\nUnavailable: noise correction, first-SVD residuals, split-product analysis, DE-frequency baseline, "
             "bootstrap intervals, explicit direct-target masking and baseline-free analysis. "
             "SE/discovery/split columns do not activate any method.\n"
             "\nFull support counts, excluded signatures and context pairs, PCA status, projection coefficients, "
             "centering decisions and cancellation denominators are in [tables/index.json](tables/index.json). "
             "The resolved manifest, policy, capabilities and provenance accompany this report.\n")
    if plots:
        text += "\n![Energy decomposition](figures/centering_variance.png)\n\n![Signed cancellation](figures/signed_attenuation.png)\n"
    text += generate_report_footer()
    (out / "report.md").write_text(text, encoding="utf-8")
    datasets = [Dataset("clawbio", p.name, "sha256:" + sha256_file(p)) for p in prepared.inputs[1:]]
    if not prepared.inputs:
        datasets = [Dataset("clawbio", "skills/perturb-audit/examples/synthetic_demo.json", skill_version(__file__))]
    write_result_json(out, "perturb-audit", skill_version(__file__), summary,
                       dict(schema_version=1, manifest=m, policy=report["policy"], tables=index,
                            capabilities=CAPABILITIES, provenance="provenance.json"),
                       input_checksum=sha256_file(prepared.inputs[0]) if prepared.inputs else "",
                       datasets=datasets, status="ok", ok=True)
    command = ReproCommand(Path("skills/perturb-audit/perturb_audit.py"),
                            args=[*replay_args, "--resume", "--output", ReproPath(out, anchor="output_dir")],
                            comment="Replay with the declared scales and policy; --resume validates ownership and input fingerprint.")
    write_portable_commands_sh(out, command, repo_root=ROOT)
    write_environment_yml(out, "clawbio-perturb-audit", [f"{p}=={v}" for p, v in provenance["packages"].items()],
                           python_version=f"{sys.version_info.major}.{sys.version_info.minor}", channels=["conda-forge", "nodefaults"])
    write_checksums(sorted(p for p in out.rglob("*") if p.is_file() and "checkpoints" not in p.relative_to(out).parts
                           and p.name != "checksums.sha256"), out, anchor=out)
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--input", type=Path, help="JSON manifest referencing local effect/context/baseline/signature tables")
    choice.add_argument("--demo", action="store_true", help="Deterministic synthetic offline audit")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--list-capabilities", action="store_true")
    parser.add_argument("--no-plots", action="store_true")
    parser.add_argument("--no-pca", action="store_true")
    parser.add_argument("--resume", action="store_true", help="Resume/replay only a matching skill-owned output bundle")
    parser.add_argument("--checkpoint-dir", type=Path, help="Checkpoint subdirectory within --output (default checkpoints)")
    for name, default in DEFAULTS.items():
        parser.add_argument("--" + ("seed" if name == "null_seed" else name.replace("_", "-")),
                            type=float if isinstance(default, float) else int, default=default, dest=name)
    args = parser.parse_args(argv)
    if args.list_capabilities:
        print(json.dumps(CAPABILITIES, indent=2))
        return 0
    if not (args.demo or args.input) or args.output is None:
        parser.error("Choose --input or --demo, and provide --output")
    out = args.output.resolve()
    marker = out / ".perturb-audit-run.json"
    if out.exists() and (not out.is_dir() or any(out.iterdir())) and not args.resume:
        parser.error("Output directory must be empty; choose a fresh path or explicitly --resume a matching audit")
    try:
        prepared = demo_inputs(args.null_seed) if args.demo else io.load_manifest(args.input)
        options = {name: getattr(args, name) for name in DEFAULTS}
        checkpoint = (args.checkpoint_dir or out / "checkpoints").resolve()
        if not checkpoint.is_relative_to(out) or checkpoint == out:
            raise ValueError("--checkpoint-dir must be a subdirectory within --output")
        fingerprint = hashlib.sha256(json.dumps(dict(manifest=prepared.manifest, options=options,
                    inputs=[sha256_file(p) for p in prepared.inputs], plots=not args.no_plots,
                    pca=not args.no_pca), sort_keys=True).encode()).hexdigest()
        record = dict(skill="perturb-audit", fingerprint=fingerprint)
        if out.exists() and any(out.iterdir()):
            if not marker.exists() or json.loads(marker.read_text(encoding="utf-8")) != record:
                raise ValueError("Resume refused: output ownership or input/settings fingerprint differs")
        # Validate answerability/options before creating output or checkpoints.
        validation = dict(options)
        for field in ("checkpoint_queries", "null_batch_size", "pca_parallel_threshold"):
            validation.pop(field)
        engine._validate_comparison_options(magnitude_threshold=prepared.manifest["magnitude_threshold"],
                    expression_floor=prepared.manifest["expression_floor"], **validation)
        for field in ("checkpoint_queries", "null_batch_size"):
            if options[field] < 1:
                raise ValueError(f"{field} must be positive")
        if not 0 <= options["pca_parallel_threshold"] <= 1:
            raise ValueError("PCA alignment threshold must lie in [0,1]")
        # A failed comparison leaves only owned checkpoints, enabling deliberate resume.
        out.mkdir(parents=True, exist_ok=True)
        marker.write_text(json.dumps(record, indent=2), encoding="utf-8")
        report = compare(prepared, checkpoint_dir=checkpoint, compute_pca=not args.no_pca, **options)
        replay = ["--demo"] if args.demo else ["--input", ReproPath(args.input.resolve())]
        for name, value in options.items():
            replay.extend(["--" + ("seed" if name == "null_seed" else name.replace("_", "-")), str(value)])
        if args.no_plots:
            replay.append("--no-plots")
        if args.no_pca:
            replay.append("--no-pca")
        if args.checkpoint_dir:
            replay.extend(["--checkpoint-dir", ReproPath(checkpoint, anchor="output_dir")])
        write_clawbio_bundle(report, out, prepared=prepared, options=options, replay_args=replay, plots=not args.no_plots)
    except (ValueError, KeyError, TypeError, OSError, ImportError) as exc:
        print(f"perturb-audit: {exc}", file=sys.stderr)
        return 2
    print(f"Saved Perturbation Response Audit to {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
