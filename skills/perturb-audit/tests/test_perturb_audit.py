"""Public contracts, synthetic known answers and domain-shaped properties."""
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from hypothesis import HealthCheck, given, settings, strategies as st

needs_pyarrow = pytest.mark.skipif(importlib.util.find_spec("pyarrow") is None,
                                 reason="needs pyarrow (uv sync --extra perturb-audit)")


def prepare(audit, bundle):
    return audit.io.adapt_generic_signature_tables(**bundle)


def test_generic_chemical_identity_and_conditions_are_explicit(audit, bundle):
    prepared = prepare(audit, bundle)
    assert set(prepared.effects.modality) == {"chemical"}
    assert "target_type" not in prepared.effects
    available = audit.engine.paired_source_availability(
        prepared.effects, prepared.contexts, compatibility_mode="generic",
        eligible_modalities=["chemical"], pairing_policy="same_condition")
    assert available["tier_totals"].n_context_pairs.tolist() == [3, 6]
    bundle["contexts"].loc[1, "condition_id"] = "stimulated"
    prepared = prepare(audit, bundle)
    available = audit.engine.paired_source_availability(
        prepared.effects, prepared.contexts, compatibility_mode="generic",
        eligible_modalities=["chemical"], pairing_policy="same_condition")
    assert available["tier_totals"].n_context_pairs.tolist() == [0, 3]


def test_known_answer_specificity_from_orthogonal_basis(audit, bundle):
    """Cosine's defining dot product: 2e_i vs 2e_i=1, vs 2e_j=0 (i!=j).

    The declared discrimination contract gives 2 wins / 2 mismatches = 1.
    This synthetic mathematical oracle is independent of the implementation.
    """
    prepared = prepare(audit, bundle)
    report = audit.compare(prepared, min_shared_genes=1, min_responding_genes=1,
                           min_targets_for_decision=1, compute_pca=False)
    assert np.allclose(report["pair_metrics"].cosine, 1)
    assert np.allclose(report["null_context_metrics"].discrimination_score, 1)


@pytest.mark.parametrize("field,value", [
    ("effect_scale", "log2fc"), ("baseline_scale", "CPM"),
    ("baseline_mode", "baseline_free"), ("pairing_policy", "guess"),
    ("effect_direction", "unknown"), ("effect_definition", ""),
])
def test_reject_undeclared_or_incompatible_semantics(audit, bundle, field, value):
    bundle["manifest"][field] = value
    with pytest.raises(ValueError):
        prepare(audit, bundle)


def test_scales_cannot_mix_and_bad_values_are_not_missing(audit, bundle):
    bundle["effects"]["effect_scale"] = "log2fc_mean_fraction"
    bundle["effects"].loc[0, "effect_scale"] = "difference_mean_log_expression"
    with pytest.raises(ValueError, match="effect_scale"):
        prepare(audit, bundle)
    bundle["effects"] = bundle["effects"].drop(columns="effect_scale")
    for value in ("broken", float("inf")):
        frame = bundle["effects"].astype({"effect": object})
        frame.loc[0, "effect"] = value
        with pytest.raises(ValueError):
            prepare(audit, dict(bundle, effects=frame))


def test_no_fabricated_controls_or_replicate_aggregation(audit, bundle):
    baseline = bundle["baselines"].copy()
    baseline.loc[0, "baseline_value"] = np.nan
    prepared = prepare(audit, dict(bundle, baselines=baseline))
    assert pd.isna(prepared.contexts.iloc[0].baseline_fraction_g0)
    duplicate = pd.concat([bundle["effects"], bundle["effects"].iloc[:1]])
    with pytest.raises(ValueError, match="duplicate"):
        prepare(audit, dict(bundle, effects=duplicate))
    bundle["contexts"]["include"] = "False"
    with pytest.raises(ValueError, match="boolean"):
        prepare(audit, bundle)


def test_missing_context_and_conflicting_intervention_metadata_reject(audit, bundle):
    with pytest.raises(ValueError, match="context"):
        prepare(audit, dict(bundle, contexts=bundle["contexts"].iloc[1:]))
    conflicting = pd.concat([bundle["signatures"], bundle["signatures"].iloc[:1].assign(dose_id="20uM")])
    with pytest.raises(ValueError, match="duplicate"):
        prepare(audit, dict(bundle, signatures=conflicting))


@settings(deadline=None, max_examples=12, suppress_health_check=[HealthCheck.function_scoped_fixture])
@given(order=st.permutations(range(3)), missing=st.booleans())
def test_alignment_roundtrips_and_order_does_not_change_missingness(audit, bundle, order, missing):
    effects = bundle["effects"].copy()
    if missing:
        effects.loc[0, "effect"] = np.nan
    original = effects.copy(deep=True)
    a = prepare(audit, dict(bundle, effects=effects))
    b = prepare(audit, dict(bundle, effects=pd.concat([effects[effects.outcome_gene.eq(f"g{g}")]
                                                     for g in order])))
    pd.testing.assert_frame_equal(a.effects, b.effects)
    pd.testing.assert_frame_equal(effects, original)
    values = a.effects.filter(like="delta_")
    assert values.isna().sum().sum() == int(missing)
    assert values.eq(0).sum().sum() == 18


@settings(deadline=None, max_examples=20, suppress_health_check=[HealthCheck.function_scoped_fixture])
@given(scale=st.floats(0.1, 10, allow_nan=False, allow_infinity=False),
       unavailable=st.sampled_from([np.nan, np.inf, -np.inf]))
def test_metric_scaling_and_nonfinite_support(audit, scale, unavailable):
    if np.isinf(unavailable):
        # The low-level kernel masks nonfinite entries; schema adapters reject infinities.
        result = audit.engine.paired_delta_metrics([1, unavailable], [scale, 2], [0.1]*2, [0.1]*2,
                                                  min_shared_genes=2, min_responding_genes=2)[0]
        assert result["n_shared_genes"] == 1
        assert np.isnan(result["cosine"])
    else:
        result = audit.engine.paired_delta_metrics([1, -2, unavailable],
                    [scale, -2*scale, 100], [0.1]*3, [0.1]*3,
                    min_shared_genes=2, min_responding_genes=2)[0]
        assert result["n_shared_genes"] == 2
        assert result["cosine"] == pytest.approx(1)


@pytest.mark.slow
@needs_pyarrow
def test_cli_bundle_and_replay_are_complete(audit, tmp_path):
    out = tmp_path / "audit"
    assert audit.main(["--demo", "--output", str(out)]) == 0
    result = json.loads((out / "result.json").read_text())
    assert result["skill"] == "perturb-audit" and result["ok"]
    assert result["data"]["manifest"]["mode"] == "generic"
    assert "not a medical device" in (out / "report.md").read_text()
    assert (out / "tables" / "pair_metrics.parquet").exists()
    assert (out / "figures" / "centering_variance.png").exists()
    assert (out / "provenance.json").exists()
    assert str(tmp_path) not in (out / "result.json").read_text()
    assert str(tmp_path) not in (out / "report.md").read_text()
    assert (out / "tables" / "signature_reproducibility.parquet").exists()
    assert "signature_id" in pd.read_parquet(out / "tables" / "pair_metrics.parquet")
    for line in (out / "reproducibility" / "checksums.sha256").read_text().splitlines():
        digest, relative = line.split("  ", 1)
        assert hashlib.sha256((out / relative).read_bytes()).hexdigest() == digest
    replay = (out / "reproducibility" / "commands.sh").read_text()
    assert "$OUTPUT_DIR" in replay and "--output" in replay
    assert "$CLAWBIO_ROOT/skills/perturb-audit/perturb_audit.py" in replay
    assert "--demo" in replay
    assert audit.main(["--demo", "--resume", "--output", str(out)]) == 0
    with pytest.raises(SystemExit) as exc:
        audit.main(["--demo", "--output", str(out)])
    assert exc.value.code == 2


def test_legacy_mode_is_explicit_and_unanswerable_errors_are_clean(audit, tmp_path):
    assert audit.main(["--input", str(tmp_path / "absent.json"), "--output", str(tmp_path / "out")]) == 2
    assert not (tmp_path / "out").exists()


@pytest.mark.demo_snapshot
@pytest.mark.slow
@needs_pyarrow
def test_demo_output_matches_snapshot(tmp_path):
    from inline_snapshot import snapshot
    from clawbio.common import demo_runner

    outputs = demo_runner.demo_outputs("perturb-audit", tmp_path, float_digits=7)
    # Internal checkpoints/RNG state are tested separately, not portable report artifacts.
    public = {k: v for k, v in outputs.items() if not k.startswith(("checkpoints/", ".perturb-audit"))}
    assert public == snapshot({'capabilities.json': """\
{
  "pairing_and_coverage": "implemented_explicit_generic_and_legacy_crispri",
  "cosine_rank_sign_and_magnitude": "implemented",
  "sampled_mismatch_discrimination": "implemented_not_official_pds",
  "centering_and_residual_pca": "implemented_not_first_svd_removal",
  "signed_attenuation": "implemented",
  "reliability_hints": "implemented_heuristic_not_calibrated",
  "checkpoint_resume_and_plots": "implemented",
  "generic_signature_adapter": "implemented_long_and_wide_declared_scales",
  "training_reference_fit_transform": "not_implemented",
  "first_svd_residualization": "not_implemented",
  "noise_corrected_cosine": "not_implemented",
  "independent_split_magnitude_structure": "not_implemented",
  "de_frequency_baseline": "not_implemented",
  "bootstrap_uncertainty": "not_implemented",
  "explicit_direct_target_masking": "not_implemented",
  "clawbio_native_bundle": "implemented",
  "baseline_free": "not_implemented"
}\
""", 'policy.json': """\
{
  "artifact_schema_version": 5,
  "magnitude_threshold": 0.5,
  "expression_floor": 1e-05,
  "expression_units": "mean_fraction",
  "min_shared_genes": 50,
  "min_responding_genes": 20,
  "min_targets_for_decision": 20,
  "magnitude_ratio": "abs(right)/abs(left)",
  "response_definition": "above magnitude threshold in either source; ratios require both",
  "high_direction_sign": 0.8,
  "high_direction_cosine": 0.5,
  "low_direction_sign": 0.6,
  "low_direction_cosine": 0.1,
  "scattered_magnitude_iqr_fold": 2.0,
  "source_calibration": "unavailable; no fitted multiplier",
  "aggregation": "context medians within target/source pair, then equal target or source-pair votes",
  "reliability_hint": "clip(weight_cosine,0,1) * clip(2*weight_discrimination_score-1,0,1); only contexts with at least min_null_for_weight valid distinct mismatches; rebuild within training folds",
  "null_targets_per_query": 256,
  "min_null_for_weight": 200,
  "null_plot_samples": 256,
  "null_seed": 17,
  "null_pairing": "left target g vs uniformly sampled distinct right targets h shared in both fixed contexts; without replacement",
  "null_discrimination": "(wins + 0.5*ties)/valid draws; cosine ties within absolute tolerance 1e-12",
  "null_discrimination_columns": "discrimination_score is median context rate; discrimination_pooled is (summed wins + half summed ties)/summed valid draws",
  "null_gene_axis": "same pairwise finite/expression/response policy as matched; axes may differ by candidate, so PDS-style diagnostic, not official scoring",
  "null_aggregation": "context medians within target/source pair; equal targets for summaries, equal source pairs for target reliability",
  "null_min_discrimination": 0.55,
  "null_min_excess_cosine": 0.02,
  "attenuation_B": "within-source signed line means; maximal pairwise-disjoint biological-line source groups",
  "comparison_engine": "joint masks and candidates across variants; translation-invariant ranks and paired dot products reused",
  "checkpoint_queries": 250,
  "checkpoint_resume": true,
  "null_batch_size": 32,
  "centering_variants": [
    "raw",
    "gene_centered",
    "target_centered",
    "double_centered"
  ],
  "centering_response_mask": "raw responding union fixed across variants; row means recomputed on actual all/responding common expressed gene axis",
  "centering_variance": "raw sum of squares: row includes grand; column contribution col-grand; irregular NaNs have measured residual energy and closure error",
  "centering_nan_pca": "column-constant: measured columns only; irregular: nanmeans and mean-imputed residual only in PCA",
  "centering_pca_parallel_threshold": 0.8,
  "centering_projection": "raw col and row-removed col-contrast source-panel coefficients persisted; col_orthogonal removes row offset then col-contrast projection on common axis; zero contrast leaves row-centered direction unchanged",
  "centering_zero_null_floor": 0.1,
  "centering_training": "fit context means and projections within training folds; held-out effect rows must not determine their own zero point",
  "compatibility_mode": "generic",
  "pairing_policy": "same_condition",
  "effect_scale": "log2fc_mean_fraction",
  "effect_definition": "synthetic signed effects simulating log2 fold changes of equal-cell mean normalized fractions; upstream fraction pseudocount 1e-6",
  "baseline_mode": "expressed",
  "heuristic_status": "descriptive inherited thresholds; not calibrated or causal",
  "checkpoint_run_id": "37951ff8d3fd77ee92f0704d08eda5d748813f0c6df13566f43db26ae0bd7a62"
}\
""", 'provenance.json': """\
{
  "engine_origin_commit": "991e0e9e9ae914451d691bf28690336794a72a71",
  "engine_origin_path": "src/vcc2026/data/assemble.py",
  "extraction_sha256": "6a7aa6734ff4dcd352bc3cf72bc1819a1b180f824a45f1904fc8118916330285",
  "integrated_engine_sha256": "2589f6947ee6bd1f276d356e6d9fb7dcb4c6286f93fb7166dc70904757671c57",
  "inputs": [],
  "packages": {
    "numpy": "2.5.5",
    "pandas": "3.1.1",
    "scipy": "1.18.1",
    "pyarrow": "26.0.1",
    "matplotlib": "3.11.2"
  },
  "analysis_options": {
    "min_shared_genes": 50,
    "min_responding_genes": 20,
    "min_targets_for_decision": 20,
    "null_targets_per_query": 256,
    "min_null_for_weight": 200,
    "null_plot_samples": 256,
    "null_seed": 17,
    "checkpoint_queries": 250,
    "null_batch_size": 32,
    "pca_parallel_threshold": 0.8
  },
  "data_access": "local_only",
  "synthetic": true
}\
""", 'report.md': """\
# Perturbation Response Audit

**Date**: <TIMESTAMP> UTC
**Skill**: perturb-audit
**Version**: 0.1.0

---

Synthetic offline demonstration; these are simulated interventions and measurements.

Effect scale: `log2fc_mean_fraction`; direction: `perturbed_minus_control`.
Definition: synthetic signed effects simulating log2 fold changes of equal-cell mean normalized fractions; upstream fraction pseudocount 1e-6. Gene namespace: `synthetic-outcome-identifiers-v1`.
Baseline: `mean_fraction` / `expressed`. Pairing: `same_condition`. Mode: `generic`.

72 input signatures, 96 outcome genes, 72 eligible matched context pairs. Magnitude threshold 0.5; expression floor 1e-05.
Mismatch seed 17; up to 256 distinct candidates per query. Reliability requires 200 valid mismatches in each contributing context query. Available fitting-weight hints: 0.

Tier A means identical declared biological identity and condition. It does not establish technical replication. Tier B compares different biological identities and remains context-confounded. Missing effects and controls remain unavailable; measured zero is retained.

## Diagnostic findings

study_a raw-energy decomposition: row=2.7%, column=33.0%, interaction=64.3% (exact; grand mean included in row).
study_b raw-energy decomposition: row=2.2%, column=24.1%, interaction=73.8% (exact; grand mean included in row).
study_c raw-energy decomposition: row=3.2%, column=42.1%, interaction=54.7% (exact; grand mean included in row).
Tier A: 24 same-line/context pairs. Check experimental matching before attributing magnitude differences to technique.
Tier A, study_a vs study_b: Overall direction alignment is high; this alone does not establish perturbation-specific transfer. (n targets=24, responding sign=1, cosine=0.991, ratio IQR fold=1.01)
Tier A, study_a vs study_b mismatched control: Matched targets exceed the mismatched baseline; target-specific discrimination is present on the controlled target set. (n targets=24, matched=0.991, mismatched=0.263, excess=0.727, discrimination=1)
Tier B, study_a vs study_c: Overall direction alignment is high; this alone does not establish perturbation-specific transfer. (n targets=24, responding sign=1, cosine=0.991, ratio IQR fold=1.03)
Tier B, study_a vs study_c mismatched control: Matched targets exceed the mismatched baseline; target-specific discrimination is present on the controlled target set. (n targets=24, matched=0.991, mismatched=0.369, excess=0.621, discrimination=1)
Tier B, study_b vs study_c: Overall direction alignment is high; this alone does not establish perturbation-specific transfer. (n targets=24, responding sign=0.986, cosine=0.975, ratio IQR fold=1.04)
Tier B, study_b vs study_c mismatched control: Matched targets exceed the mismatched baseline; target-specific discrimination is present on the controlled target set. (n targets=24, matched=0.975, mismatched=0.315, excess=0.66, discrimination=1)
Tier A signed attenuation: too few populated coverage bins to assess a trend.
Tier B signed attenuation: too few populated coverage bins to assess a trend.
Tier B remains biology/context-confounded. Reliability hints are not automatically applied and must be recomputed inside fitting folds.
Discrimination is a sampled PDS-style reference diagnostic, not the official scorer or a hard model-performance ceiling.
Tier A, study_a vs study_b, double_centered: double_centered_primary_null_sanity_check; matched=0.993, mismatched=-0.062, excess=1.06, discrimination=1; interaction energy=64.3%/73.8%.
Tier B, study_a vs study_c, double_centered: double_centered_primary_null_sanity_check; matched=0.991, mismatched=-0.0716, excess=1.06, discrimination=1; interaction energy=64.3%/54.7%.
Tier B, study_b vs study_c, double_centered: double_centered_primary_null_sanity_check; matched=0.992, mismatched=-0.0592, excess=1.05, discrimination=1; interaction energy=73.8%/54.7%.
No measured PC1/column alignment triggered the multiplicative follow-up; unavailable PCA results are not negative evidence.
Raw effects, context means, grand means and projection scalars are retained. These descriptive zero points use supplied rows; use fold-isolated inputs for model development.

## Methods and limits

Centering variants: raw, gene_centered, target_centered, double_centered. gene_centered removes each row mean on the actual comparison axis; target_centered removes the block per-gene mean; double_centered performs both; col_orthogonal projects out the row-centered block mean. These are distinct from first-SVD removal. Response masks use raw effects. Residual PCA mean imputation is restricted to its operator; irregular missingness makes the energy decomposition approximate.

Reliability and decision labels use inherited, uncalibrated heuristics. Discrimination is a sampled reference, not a p-value or official PDS. Quartiles are descriptive, not confidence intervals. No predictive weights or shrinkage are applied. Context means use all supplied eligible signatures; a training-only fit/transform API is unavailable. Use fold-isolated inputs for model development.

Unavailable: noise correction, first-SVD residuals, split-product analysis, DE-frequency baseline, bootstrap intervals, explicit direct-target masking and baseline-free analysis. SE/discovery/split columns do not activate any method.

Full support counts, excluded signatures and context pairs, PCA status, projection coefficients, centering decisions and cancellation denominators are in [tables/index.json](tables/index.json). The resolved manifest, policy, capabilities and provenance accompany this report.

![Energy decomposition](figures/centering_variance.png)

![Signed cancellation](figures/signed_attenuation.png)

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'resolved_manifest.json': """\
{
  "schema_version": 1,
  "mode": "generic",
  "effect_scale": "log2fc_mean_fraction",
  "effect_definition": "synthetic signed effects simulating log2 fold changes of equal-cell mean normalized fractions; upstream fraction pseudocount 1e-6",
  "effect_direction": "perturbed_minus_control",
  "gene_namespace": "synthetic-outcome-identifiers-v1",
  "baseline_scale": "mean_fraction",
  "baseline_mode": "expressed",
  "pairing_policy": "same_condition",
  "eligible_intervention_types": [
    "crispri"
  ],
  "magnitude_threshold": 0.5,
  "expression_floor": 1e-05,
  "synthetic": true
}\
""", 'result.json': """\
{
  "status": "ok",
  "ok": true,
  "skill": "perturb-audit",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "",
  "datasets": [
    {
      "namespace": "clawbio",
      "name": "skills/perturb-audit/examples/synthetic_demo.json",
      "version": "0.1.0"
    }
  ],
  "summary": {
    "signatures": 72,
    "outcome_genes": 96,
    "matched_context_pairs": 72,
    "eligible_signatures": 72,
    "fitting_weight_hints_available": 0
  },
  "data": {
    "schema_version": 1,
    "manifest": {
      "schema_version": 1,
      "mode": "generic",
      "effect_scale": "log2fc_mean_fraction",
      "effect_definition": "synthetic signed effects simulating log2 fold changes of equal-cell mean normalized fractions; upstream fraction pseudocount 1e-6",
      "effect_direction": "perturbed_minus_control",
      "gene_namespace": "synthetic-outcome-identifiers-v1",
      "baseline_scale": "mean_fraction",
      "baseline_mode": "expressed",
      "pairing_policy": "same_condition",
      "eligible_intervention_types": [
        "crispri"
      ],
      "magnitude_threshold": 0.5,
      "expression_floor": 1e-05,
      "synthetic": true
    },
    "policy": {
      "artifact_schema_version": 5,
      "magnitude_threshold": 0.5,
      "expression_floor": 1e-05,
      "expression_units": "mean_fraction",
      "min_shared_genes": 50,
      "min_responding_genes": 20,
      "min_targets_for_decision": 20,
      "magnitude_ratio": "abs(right)/abs(left)",
      "response_definition": "above magnitude threshold in either source; ratios require both",
      "high_direction_sign": 0.8,
      "high_direction_cosine": 0.5,
      "low_direction_sign": 0.6,
      "low_direction_cosine": 0.1,
      "scattered_magnitude_iqr_fold": 2.0,
      "source_calibration": "unavailable; no fitted multiplier",
      "aggregation": "context medians within target/source pair, then equal target or source-pair votes",
      "reliability_hint": "clip(weight_cosine,0,1) * clip(2*weight_discrimination_score-1,0,1); only contexts with at least min_null_for_weight valid distinct mismatches; rebuild within training folds",
      "null_targets_per_query": 256,
      "min_null_for_weight": 200,
      "null_plot_samples": 256,
      "null_seed": 17,
      "null_pairing": "left target g vs uniformly sampled distinct right targets h shared in both fixed contexts; without replacement",
      "null_discrimination": "(wins + 0.5*ties)/valid draws; cosine ties within absolute tolerance 1e-12",
      "null_discrimination_columns": "discrimination_score is median context rate; discrimination_pooled is (summed wins + half summed ties)/summed valid draws",
      "null_gene_axis": "same pairwise finite/expression/response policy as matched; axes may differ by candidate, so PDS-style diagnostic, not official scoring",
      "null_aggregation": "context medians within target/source pair; equal targets for summaries, equal source pairs for target reliability",
      "null_min_discrimination": 0.55,
      "null_min_excess_cosine": 0.02,
      "attenuation_B": "within-source signed line means; maximal pairwise-disjoint biological-line source groups",
      "comparison_engine": "joint masks and candidates across variants; translation-invariant ranks and paired dot products reused",
      "checkpoint_queries": 250,
      "checkpoint_resume": true,
      "null_batch_size": 32,
      "centering_variants": [
        "raw",
        "gene_centered",
        "target_centered",
        "double_centered"
      ],
      "centering_response_mask": "raw responding union fixed across variants; row means recomputed on actual all/responding common expressed gene axis",
      "centering_variance": "raw sum of squares: row includes grand; column contribution col-grand; irregular NaNs have measured residual energy and closure error",
      "centering_nan_pca": "column-constant: measured columns only; irregular: nanmeans and mean-imputed residual only in PCA",
      "centering_pca_parallel_threshold": 0.8,
      "centering_projection": "raw col and row-removed col-contrast source-panel coefficients persisted; col_orthogonal removes row offset then col-contrast projection on common axis; zero contrast leaves row-centered direction unchanged",
      "centering_zero_null_floor": 0.1,
      "centering_training": "fit context means and projections within training folds; held-out effect rows must not determine their own zero point",
      "compatibility_mode": "generic",
      "pairing_policy": "same_condition",
      "effect_scale": "log2fc_mean_fraction",
      "effect_definition": "synthetic signed effects simulating log2 fold changes of equal-cell mean normalized fractions; upstream fraction pseudocount 1e-6",
      "baseline_mode": "expressed",
      "heuristic_status": "descriptive inherited thresholds; not calibrated or causal",
      "checkpoint_run_id": "37951ff8d3fd77ee92f0704d08eda5d748813f0c6df13566f43db26ae0bd7a62"
    },
    "tables": {
      "attenuation_curves": {
        "path": "tables/attenuation_curves.parquet",
        "rows": 4,
        "columns": [
          "tier",
          "view",
          "n_sources",
          "mean_attenuation",
          "n_genes",
          "condition_id"
        ]
      },
      "attenuation_genes": {
        "path": "tables/attenuation_genes.parquet",
        "rows": 376,
        "columns": [
          "tier",
          "view",
          "gene",
          "n_sources",
          "mean_attenuation",
          "n_signatures",
          "n_instances",
          "n_zero_denominator",
          "condition_id"
        ]
      },
      "attenuation_groups": {
        "path": "tables/attenuation_groups.parquet",
        "rows": 2,
        "columns": [
          "tier",
          "n_context_or_source_groups",
          "condition_id"
        ]
      },
      "availability": {
        "path": "tables/availability.parquet",
        "rows": 3,
        "columns": [
          "source_left",
          "source_right",
          "n_shared_signatures",
          "n_pairs_A",
          "n_pairs_B",
          "n_signatures_A",
          "n_signatures_B",
          "n_pairs_with_baselines_A",
          "n_pairs_with_baselines_B",
          "n_same_line_context_mismatch"
        ]
      },
      "centering_blocks": {
        "path": "tables/centering_blocks.parquet",
        "rows": 3,
        "columns": [
          "source",
          "context_id",
          "n_signatures",
          "n_genes",
          "n_observed_entries",
          "nan_column_constant",
          "decomposition",
          "grand_mean",
          "raw_ss",
          "grand_ss",
          "row_ss",
          "col_ss",
          "interaction_ss",
          "row_share",
          "col_share",
          "interaction_share",
          "grand_share",
          "closure_error",
          "pca_status",
          "pc1_interaction_share",
          "abs_cos_pc1_col",
          "abs_cos_pc1_col_centered",
          "multiplicative_followup"
        ]
      },
      "centering_context_means": {
        "path": "tables/centering_context_means.parquet",
        "rows": 3,
        "columns": [
          "source",
          "context_id",
          "grand_mean",
          "col_G000",
          "col_G001",
          "col_G002",
          "col_G003",
          "col_G004",
          "col_G005",
          "col_G006",
          "col_G007",
          "col_G008",
          "col_G009",
          "col_G010",
          "col_G011",
          "col_G012",
          "col_G013",
          "col_G014",
          "col_G015",
          "col_G016",
          "col_G017",
          "col_G018",
          "col_G019",
          "col_G020",
          "col_G021",
          "col_G022",
          "col_G023",
          "col_G024",
          "col_G025",
          "col_G026",
          "col_G027",
          "col_G028",
          "col_G029",
          "col_G030",
          "col_G031",
          "col_G032",
          "col_G033",
          "col_G034",
          "col_G035",
          "col_G036",
          "col_G037",
          "col_G038",
          "col_G039",
          "col_G040",
          "col_G041",
          "col_G042",
          "col_G043",
          "col_G044",
          "col_G045",
          "col_G046",
          "col_G047",
          "col_G048",
          "col_G049",
          "col_G050",
          "col_G051",
          "col_G052",
          "col_G053",
          "col_G054",
          "col_G055",
          "col_G056",
          "col_G057",
          "col_G058",
          "col_G059",
          "col_G060",
          "col_G061",
          "col_G062",
          "col_G063",
          "col_G064",
          "col_G065",
          "col_G066",
          "col_G067",
          "col_G068",
          "col_G069",
          "col_G070",
          "col_G071",
          "col_G072",
          "col_G073",
          "col_G074",
          "col_G075",
          "col_G076",
          "col_G077",
          "col_G078",
          "col_G079",
          "col_G080",
          "col_G081",
          "col_G082",
          "col_G083",
          "col_G084",
          "col_G085",
          "col_G086",
          "col_G087",
          "col_G088",
          "col_G089",
          "col_G090",
          "col_G091",
          "col_G092",
          "col_G093",
          "col_G094",
          "col_G095"
        ]
      },
      "centering_decisions": {
        "path": "tables/centering_decisions.parquet",
        "rows": 6,
        "columns": [
          "tier",
          "view",
          "source_left",
          "source_right",
          "primary_centering",
          "direction_centering",
          "projection_followup",
          "decision",
          "matched",
          "mismatched",
          "excess",
          "discrimination",
          "interaction_share_left",
          "interaction_share_right"
        ]
      },
      "centering_null_context_metrics": {
        "path": "tables/centering_null_context_metrics.parquet",
        "rows": 576,
        "columns": [
          "tier",
          "source_left",
          "source_right",
          "context_left",
          "context_right",
          "signature_id",
          "view",
          "matched_cosine",
          "n_null_candidates",
          "n_null_sampled",
          "n_valid_null",
          "n_wins",
          "n_ties",
          "mismatched_cosine",
          "excess_cosine",
          "discrimination_score",
          "weight_eligible",
          "status",
          "interaction_share_left",
          "interaction_share_right",
          "centering"
        ]
      },
      "centering_null_plot_draws": {
        "path": "tables/centering_null_plot_draws.parquet",
        "rows": 6144,
        "columns": [
          "tier",
          "source_left",
          "source_right",
          "context_left",
          "context_right",
          "signature_id",
          "null_signature_id",
          "view",
          "cosine",
          "interaction_share_left",
          "interaction_share_right",
          "centering"
        ]
      },
      "centering_null_source_pair_summary": {
        "path": "tables/centering_null_source_pair_summary.parquet",
        "rows": 24,
        "columns": [
          "tier",
          "view",
          "source_left",
          "source_right",
          "n_signatures",
          "n_valid_signatures",
          "n_valid_null",
          "matched_cosine_median",
          "mismatched_cosine_median",
          "excess_cosine",
          "discrimination_median",
          "discrimination_q25",
          "discrimination_q75",
          "specificity_decision",
          "interaction_share_left",
          "interaction_share_right",
          "centering"
        ]
      },
      "centering_null_signature_source_pairs": {
        "path": "tables/centering_null_signature_source_pairs.parquet",
        "rows": 576,
        "columns": [
          "tier",
          "view",
          "source_left",
          "source_right",
          "signature_id",
          "matched_cosine",
          "mismatched_cosine",
          "excess_cosine",
          "discrimination_score",
          "discrimination_pooled",
          "n_context_pairs",
          "n_valid_context_pairs",
          "n_null_sampled",
          "n_valid_null",
          "n_wins",
          "n_ties",
          "n_valid_null_min_context",
          "n_valid_null_median_context",
          "n_valid_null_max_context",
          "n_weight_context_pairs",
          "weight_discrimination_score",
          "weight_cosine",
          "interaction_share_left",
          "interaction_share_right",
          "centering"
        ]
      },
      "centering_pair_metrics": {
        "path": "tables/centering_pair_metrics.parquet",
        "rows": 576,
        "columns": [
          "tier",
          "source_left",
          "source_right",
          "signature_id",
          "context_left",
          "context_right",
          "view",
          "n_shared_genes",
          "n_expressed_genes",
          "n_genes",
          "n_responding_genes",
          "n_ratio_genes",
          "cosine",
          "spearman",
          "sign_agreement",
          "magnitude_ratio",
          "ratio_q25",
          "ratio_q75",
          "status",
          "interaction_share_left",
          "interaction_share_right",
          "centering"
        ]
      },
      "centering_pca_loadings": {
        "path": "tables/centering_pca_loadings.parquet",
        "rows": 3,
        "columns": [
          "source",
          "context_id",
          "pc1_G000",
          "pc1_G001",
          "pc1_G002",
          "pc1_G003",
          "pc1_G004",
          "pc1_G005",
          "pc1_G006",
          "pc1_G007",
          "pc1_G008",
          "pc1_G009",
          "pc1_G010",
          "pc1_G011",
          "pc1_G012",
          "pc1_G013",
          "pc1_G014",
          "pc1_G015",
          "pc1_G016",
          "pc1_G017",
          "pc1_G018",
          "pc1_G019",
          "pc1_G020",
          "pc1_G021",
          "pc1_G022",
          "pc1_G023",
          "pc1_G024",
          "pc1_G025",
          "pc1_G026",
          "pc1_G027",
          "pc1_G028",
          "pc1_G029",
          "pc1_G030",
          "pc1_G031",
          "pc1_G032",
          "pc1_G033",
          "pc1_G034",
          "pc1_G035",
          "pc1_G036",
          "pc1_G037",
          "pc1_G038",
          "pc1_G039",
          "pc1_G040",
          "pc1_G041",
          "pc1_G042",
          "pc1_G043",
          "pc1_G044",
          "pc1_G045",
          "pc1_G046",
          "pc1_G047",
          "pc1_G048",
          "pc1_G049",
          "pc1_G050",
          "pc1_G051",
          "pc1_G052",
          "pc1_G053",
          "pc1_G054",
          "pc1_G055",
          "pc1_G056",
          "pc1_G057",
          "pc1_G058",
          "pc1_G059",
          "pc1_G060",
          "pc1_G061",
          "pc1_G062",
          "pc1_G063",
          "pc1_G064",
          "pc1_G065",
          "pc1_G066",
          "pc1_G067",
          "pc1_G068",
          "pc1_G069",
          "pc1_G070",
          "pc1_G071",
          "pc1_G072",
          "pc1_G073",
          "pc1_G074",
          "pc1_G075",
          "pc1_G076",
          "pc1_G077",
          "pc1_G078",
          "pc1_G079",
          "pc1_G080",
          "pc1_G081",
          "pc1_G082",
          "pc1_G083",
          "pc1_G084",
          "pc1_G085",
          "pc1_G086",
          "pc1_G087",
          "pc1_G088",
          "pc1_G089",
          "pc1_G090",
          "pc1_G091",
          "pc1_G092",
          "pc1_G093",
          "pc1_G094",
          "pc1_G095"
        ]
      },
      "centering_projection_coefficients": {
        "path": "tables/centering_projection_coefficients.parquet",
        "rows": 72,
        "columns": [
          "source",
          "context_id",
          "signature_id",
          "col_projection_coefficient",
          "col_centered_projection_coefficient"
        ]
      },
      "centering_row_mean_summary": {
        "path": "tables/centering_row_mean_summary.parquet",
        "rows": 3,
        "columns": [
          "source",
          "n_target_contexts",
          "median",
          "q25",
          "q75"
        ]
      },
      "centering_row_means": {
        "path": "tables/centering_row_means.parquet",
        "rows": 72,
        "columns": [
          "source",
          "context_id",
          "signature_id",
          "row_mean",
          "n_measured_genes"
        ]
      },
      "centering_source_pair_summary": {
        "path": "tables/centering_source_pair_summary.parquet",
        "rows": 24,
        "columns": [
          "tier",
          "view",
          "source_left",
          "source_right",
          "n_signatures",
          "n_context_pairs",
          "n_valid_cosine",
          "cosine_median",
          "cosine_q25",
          "cosine_q75",
          "cosine_p10",
          "cosine_p90",
          "n_valid_spearman",
          "spearman_median",
          "spearman_q25",
          "spearman_q75",
          "spearman_p10",
          "spearman_p90",
          "n_valid_sign_agreement",
          "sign_agreement_median",
          "sign_agreement_q25",
          "sign_agreement_q75",
          "sign_agreement_p10",
          "sign_agreement_p90",
          "n_valid_magnitude_ratio",
          "magnitude_ratio_median",
          "magnitude_ratio_q25",
          "magnitude_ratio_q75",
          "magnitude_ratio_p10",
          "magnitude_ratio_p90",
          "ratio_iqr_fold",
          "decision",
          "interaction_share_left",
          "interaction_share_right",
          "centering"
        ]
      },
      "centering_source_summary": {
        "path": "tables/centering_source_summary.parquet",
        "rows": 3,
        "columns": [
          "source",
          "n_blocks",
          "raw_ss",
          "row_share",
          "col_share",
          "interaction_share",
          "grand_share",
          "decomposition"
        ]
      },
      "centering_signature_reproducibility": {
        "path": "tables/centering_signature_reproducibility.parquet",
        "rows": 192,
        "columns": [
          "tier",
          "signature_id",
          "n_sources_available",
          "n_source_pairs",
          "n_context_pairs",
          "median_cosine",
          "median_spearman",
          "median_sign_agreement",
          "median_magnitude_ratio",
          "n_measured_source_pairs",
          "reproducibility",
          "fitting_weight_hint",
          "prediction_shrinkage_hint",
          "status",
          "discrimination_score",
          "excess_cosine",
          "weight_discrimination_score",
          "weight_cosine",
          "n_null_source_pairs",
          "n_weight_source_pairs",
          "interaction_share_available_sources",
          "centering"
        ]
      },
      "centering_signature_source_pairs": {
        "path": "tables/centering_signature_source_pairs.parquet",
        "rows": 576,
        "columns": [
          "tier",
          "view",
          "source_left",
          "source_right",
          "signature_id",
          "cosine",
          "spearman",
          "sign_agreement",
          "magnitude_ratio",
          "n_context_pairs",
          "n_valid_cosine",
          "n_valid_spearman",
          "n_valid_sign_agreement",
          "n_valid_magnitude_ratio",
          "interaction_share_left",
          "interaction_share_right",
          "centering"
        ]
      },
      "exclusions": {
        "path": "tables/exclusions.parquet",
        "rows": 2,
        "columns": [
          "reason",
          "n_rows"
        ]
      },
      "null_context_metrics": {
        "path": "tables/null_context_metrics.parquet",
        "rows": 144,
        "columns": [
          "tier",
          "source_left",
          "source_right",
          "context_left",
          "context_right",
          "signature_id",
          "view",
          "matched_cosine",
          "n_null_candidates",
          "n_null_sampled",
          "n_valid_null",
          "n_wins",
          "n_ties",
          "mismatched_cosine",
          "excess_cosine",
          "discrimination_score",
          "weight_eligible",
          "status",
          "interaction_share_left",
          "interaction_share_right"
        ]
      },
      "null_plot_draws": {
        "path": "tables/null_plot_draws.parquet",
        "rows": 1536,
        "columns": [
          "tier",
          "source_left",
          "source_right",
          "context_left",
          "context_right",
          "signature_id",
          "null_signature_id",
          "view",
          "cosine",
          "interaction_share_left",
          "interaction_share_right"
        ]
      },
      "null_source_pair_summary": {
        "path": "tables/null_source_pair_summary.parquet",
        "rows": 6,
        "columns": [
          "tier",
          "view",
          "source_left",
          "source_right",
          "n_signatures",
          "n_valid_signatures",
          "n_valid_null",
          "matched_cosine_median",
          "mismatched_cosine_median",
          "excess_cosine",
          "discrimination_median",
          "discrimination_q25",
          "discrimination_q75",
          "specificity_decision",
          "interaction_share_left",
          "interaction_share_right"
        ]
      },
      "null_signature_source_pairs": {
        "path": "tables/null_signature_source_pairs.parquet",
        "rows": 144,
        "columns": [
          "tier",
          "view",
          "source_left",
          "source_right",
          "signature_id",
          "matched_cosine",
          "mismatched_cosine",
          "excess_cosine",
          "discrimination_score",
          "discrimination_pooled",
          "n_context_pairs",
          "n_valid_context_pairs",
          "n_null_sampled",
          "n_valid_null",
          "n_wins",
          "n_ties",
          "n_valid_null_min_context",
          "n_valid_null_median_context",
          "n_valid_null_max_context",
          "n_weight_context_pairs",
          "weight_discrimination_score",
          "weight_cosine",
          "interaction_share_left",
          "interaction_share_right"
        ]
      },
      "pair_eligibility": {
        "path": "tables/pair_eligibility.parquet",
        "rows": 72,
        "columns": [
          "source_left",
          "source_right",
          "signature_id",
          "context_id_left",
          "context_id_right",
          "reason"
        ]
      },
      "pair_metrics": {
        "path": "tables/pair_metrics.parquet",
        "rows": 144,
        "columns": [
          "tier",
          "source_left",
          "source_right",
          "signature_id",
          "context_left",
          "context_right",
          "view",
          "n_shared_genes",
          "n_expressed_genes",
          "n_genes",
          "n_responding_genes",
          "n_ratio_genes",
          "cosine",
          "spearman",
          "sign_agreement",
          "magnitude_ratio",
          "ratio_q25",
          "ratio_q75",
          "status",
          "interaction_share_left",
          "interaction_share_right"
        ]
      },
      "signature_eligibility": {
        "path": "tables/signature_eligibility.parquet",
        "rows": 72,
        "columns": [
          "source",
          "context_id",
          "signature_id",
          "modality",
          "measured_genes",
          "eligible",
          "reason"
        ]
      },
      "source_pair_summary": {
        "path": "tables/source_pair_summary.parquet",
        "rows": 6,
        "columns": [
          "tier",
          "view",
          "source_left",
          "source_right",
          "n_signatures",
          "n_context_pairs",
          "n_valid_cosine",
          "cosine_median",
          "cosine_q25",
          "cosine_q75",
          "cosine_p10",
          "cosine_p90",
          "n_valid_spearman",
          "spearman_median",
          "spearman_q25",
          "spearman_q75",
          "spearman_p10",
          "spearman_p90",
          "n_valid_sign_agreement",
          "sign_agreement_median",
          "sign_agreement_q25",
          "sign_agreement_q75",
          "sign_agreement_p10",
          "sign_agreement_p90",
          "n_valid_magnitude_ratio",
          "magnitude_ratio_median",
          "magnitude_ratio_q25",
          "magnitude_ratio_q75",
          "magnitude_ratio_p10",
          "magnitude_ratio_p90",
          "ratio_iqr_fold",
          "decision",
          "interaction_share_left",
          "interaction_share_right"
        ]
      },
      "signature_reproducibility": {
        "path": "tables/signature_reproducibility.parquet",
        "rows": 48,
        "columns": [
          "tier",
          "signature_id",
          "n_sources_available",
          "n_source_pairs",
          "n_context_pairs",
          "median_cosine",
          "median_spearman",
          "median_sign_agreement",
          "median_magnitude_ratio",
          "n_measured_source_pairs",
          "reproducibility",
          "fitting_weight_hint",
          "prediction_shrinkage_hint",
          "status",
          "discrimination_score",
          "excess_cosine",
          "weight_discrimination_score",
          "weight_cosine",
          "n_null_source_pairs",
          "n_weight_source_pairs",
          "interaction_share_available_sources"
        ]
      },
      "signature_source_pairs": {
        "path": "tables/signature_source_pairs.parquet",
        "rows": 144,
        "columns": [
          "tier",
          "view",
          "source_left",
          "source_right",
          "signature_id",
          "cosine",
          "spearman",
          "sign_agreement",
          "magnitude_ratio",
          "n_context_pairs",
          "n_valid_cosine",
          "n_valid_spearman",
          "n_valid_sign_agreement",
          "n_valid_magnitude_ratio",
          "interaction_share_left",
          "interaction_share_right"
        ]
      },
      "tier_totals": {
        "path": "tables/tier_totals.parquet",
        "rows": 2,
        "columns": [
          "tier",
          "n_context_pairs",
          "n_source_pairs",
          "n_distinct_signatures",
          "n_pairs_with_baselines"
        ]
      },
      "signature_metadata": {
        "path": "tables/signature_metadata.parquet",
        "rows": 24,
        "columns": [
          "signature_id",
          "intervention_id",
          "intervention_type",
          "dose_id",
          "time_id"
        ]
      },
      "context_metadata": {
        "path": "tables/context_metadata.parquet",
        "rows": 3,
        "columns": [
          "source_id",
          "context_id",
          "biological_id",
          "condition_id",
          "include",
          "baseline_usable",
          "context"
        ]
      }
    },
    "capabilities": {
      "pairing_and_coverage": "implemented_explicit_generic_and_legacy_crispri",
      "cosine_rank_sign_and_magnitude": "implemented",
      "sampled_mismatch_discrimination": "implemented_not_official_pds",
      "centering_and_residual_pca": "implemented_not_first_svd_removal",
      "signed_attenuation": "implemented",
      "reliability_hints": "implemented_heuristic_not_calibrated",
      "checkpoint_resume_and_plots": "implemented",
      "generic_signature_adapter": "implemented_long_and_wide_declared_scales",
      "training_reference_fit_transform": "not_implemented",
      "first_svd_residualization": "not_implemented",
      "noise_corrected_cosine": "not_implemented",
      "independent_split_magnitude_structure": "not_implemented",
      "de_frequency_baseline": "not_implemented",
      "bootstrap_uncertainty": "not_implemented",
      "explicit_direct_target_masking": "not_implemented",
      "clawbio_native_bundle": "implemented",
      "baseline_free": "not_implemented"
    },
    "provenance": "provenance.json"
  }
}\
""", 'tables/index.json': """\
{
  "attenuation_curves": {
    "path": "tables/attenuation_curves.parquet",
    "rows": 4,
    "columns": [
      "tier",
      "view",
      "n_sources",
      "mean_attenuation",
      "n_genes",
      "condition_id"
    ]
  },
  "attenuation_genes": {
    "path": "tables/attenuation_genes.parquet",
    "rows": 376,
    "columns": [
      "tier",
      "view",
      "gene",
      "n_sources",
      "mean_attenuation",
      "n_signatures",
      "n_instances",
      "n_zero_denominator",
      "condition_id"
    ]
  },
  "attenuation_groups": {
    "path": "tables/attenuation_groups.parquet",
    "rows": 2,
    "columns": [
      "tier",
      "n_context_or_source_groups",
      "condition_id"
    ]
  },
  "availability": {
    "path": "tables/availability.parquet",
    "rows": 3,
    "columns": [
      "source_left",
      "source_right",
      "n_shared_signatures",
      "n_pairs_A",
      "n_pairs_B",
      "n_signatures_A",
      "n_signatures_B",
      "n_pairs_with_baselines_A",
      "n_pairs_with_baselines_B",
      "n_same_line_context_mismatch"
    ]
  },
  "centering_blocks": {
    "path": "tables/centering_blocks.parquet",
    "rows": 3,
    "columns": [
      "source",
      "context_id",
      "n_signatures",
      "n_genes",
      "n_observed_entries",
      "nan_column_constant",
      "decomposition",
      "grand_mean",
      "raw_ss",
      "grand_ss",
      "row_ss",
      "col_ss",
      "interaction_ss",
      "row_share",
      "col_share",
      "interaction_share",
      "grand_share",
      "closure_error",
      "pca_status",
      "pc1_interaction_share",
      "abs_cos_pc1_col",
      "abs_cos_pc1_col_centered",
      "multiplicative_followup"
    ]
  },
  "centering_context_means": {
    "path": "tables/centering_context_means.parquet",
    "rows": 3,
    "columns": [
      "source",
      "context_id",
      "grand_mean",
      "col_G000",
      "col_G001",
      "col_G002",
      "col_G003",
      "col_G004",
      "col_G005",
      "col_G006",
      "col_G007",
      "col_G008",
      "col_G009",
      "col_G010",
      "col_G011",
      "col_G012",
      "col_G013",
      "col_G014",
      "col_G015",
      "col_G016",
      "col_G017",
      "col_G018",
      "col_G019",
      "col_G020",
      "col_G021",
      "col_G022",
      "col_G023",
      "col_G024",
      "col_G025",
      "col_G026",
      "col_G027",
      "col_G028",
      "col_G029",
      "col_G030",
      "col_G031",
      "col_G032",
      "col_G033",
      "col_G034",
      "col_G035",
      "col_G036",
      "col_G037",
      "col_G038",
      "col_G039",
      "col_G040",
      "col_G041",
      "col_G042",
      "col_G043",
      "col_G044",
      "col_G045",
      "col_G046",
      "col_G047",
      "col_G048",
      "col_G049",
      "col_G050",
      "col_G051",
      "col_G052",
      "col_G053",
      "col_G054",
      "col_G055",
      "col_G056",
      "col_G057",
      "col_G058",
      "col_G059",
      "col_G060",
      "col_G061",
      "col_G062",
      "col_G063",
      "col_G064",
      "col_G065",
      "col_G066",
      "col_G067",
      "col_G068",
      "col_G069",
      "col_G070",
      "col_G071",
      "col_G072",
      "col_G073",
      "col_G074",
      "col_G075",
      "col_G076",
      "col_G077",
      "col_G078",
      "col_G079",
      "col_G080",
      "col_G081",
      "col_G082",
      "col_G083",
      "col_G084",
      "col_G085",
      "col_G086",
      "col_G087",
      "col_G088",
      "col_G089",
      "col_G090",
      "col_G091",
      "col_G092",
      "col_G093",
      "col_G094",
      "col_G095"
    ]
  },
  "centering_decisions": {
    "path": "tables/centering_decisions.parquet",
    "rows": 6,
    "columns": [
      "tier",
      "view",
      "source_left",
      "source_right",
      "primary_centering",
      "direction_centering",
      "projection_followup",
      "decision",
      "matched",
      "mismatched",
      "excess",
      "discrimination",
      "interaction_share_left",
      "interaction_share_right"
    ]
  },
  "centering_null_context_metrics": {
    "path": "tables/centering_null_context_metrics.parquet",
    "rows": 576,
    "columns": [
      "tier",
      "source_left",
      "source_right",
      "context_left",
      "context_right",
      "signature_id",
      "view",
      "matched_cosine",
      "n_null_candidates",
      "n_null_sampled",
      "n_valid_null",
      "n_wins",
      "n_ties",
      "mismatched_cosine",
      "excess_cosine",
      "discrimination_score",
      "weight_eligible",
      "status",
      "interaction_share_left",
      "interaction_share_right",
      "centering"
    ]
  },
  "centering_null_plot_draws": {
    "path": "tables/centering_null_plot_draws.parquet",
    "rows": 6144,
    "columns": [
      "tier",
      "source_left",
      "source_right",
      "context_left",
      "context_right",
      "signature_id",
      "null_signature_id",
      "view",
      "cosine",
      "interaction_share_left",
      "interaction_share_right",
      "centering"
    ]
  },
  "centering_null_source_pair_summary": {
    "path": "tables/centering_null_source_pair_summary.parquet",
    "rows": 24,
    "columns": [
      "tier",
      "view",
      "source_left",
      "source_right",
      "n_signatures",
      "n_valid_signatures",
      "n_valid_null",
      "matched_cosine_median",
      "mismatched_cosine_median",
      "excess_cosine",
      "discrimination_median",
      "discrimination_q25",
      "discrimination_q75",
      "specificity_decision",
      "interaction_share_left",
      "interaction_share_right",
      "centering"
    ]
  },
  "centering_null_signature_source_pairs": {
    "path": "tables/centering_null_signature_source_pairs.parquet",
    "rows": 576,
    "columns": [
      "tier",
      "view",
      "source_left",
      "source_right",
      "signature_id",
      "matched_cosine",
      "mismatched_cosine",
      "excess_cosine",
      "discrimination_score",
      "discrimination_pooled",
      "n_context_pairs",
      "n_valid_context_pairs",
      "n_null_sampled",
      "n_valid_null",
      "n_wins",
      "n_ties",
      "n_valid_null_min_context",
      "n_valid_null_median_context",
      "n_valid_null_max_context",
      "n_weight_context_pairs",
      "weight_discrimination_score",
      "weight_cosine",
      "interaction_share_left",
      "interaction_share_right",
      "centering"
    ]
  },
  "centering_pair_metrics": {
    "path": "tables/centering_pair_metrics.parquet",
    "rows": 576,
    "columns": [
      "tier",
      "source_left",
      "source_right",
      "signature_id",
      "context_left",
      "context_right",
      "view",
      "n_shared_genes",
      "n_expressed_genes",
      "n_genes",
      "n_responding_genes",
      "n_ratio_genes",
      "cosine",
      "spearman",
      "sign_agreement",
      "magnitude_ratio",
      "ratio_q25",
      "ratio_q75",
      "status",
      "interaction_share_left",
      "interaction_share_right",
      "centering"
    ]
  },
  "centering_pca_loadings": {
    "path": "tables/centering_pca_loadings.parquet",
    "rows": 3,
    "columns": [
      "source",
      "context_id",
      "pc1_G000",
      "pc1_G001",
      "pc1_G002",
      "pc1_G003",
      "pc1_G004",
      "pc1_G005",
      "pc1_G006",
      "pc1_G007",
      "pc1_G008",
      "pc1_G009",
      "pc1_G010",
      "pc1_G011",
      "pc1_G012",
      "pc1_G013",
      "pc1_G014",
      "pc1_G015",
      "pc1_G016",
      "pc1_G017",
      "pc1_G018",
      "pc1_G019",
      "pc1_G020",
      "pc1_G021",
      "pc1_G022",
      "pc1_G023",
      "pc1_G024",
      "pc1_G025",
      "pc1_G026",
      "pc1_G027",
      "pc1_G028",
      "pc1_G029",
      "pc1_G030",
      "pc1_G031",
      "pc1_G032",
      "pc1_G033",
      "pc1_G034",
      "pc1_G035",
      "pc1_G036",
      "pc1_G037",
      "pc1_G038",
      "pc1_G039",
      "pc1_G040",
      "pc1_G041",
      "pc1_G042",
      "pc1_G043",
      "pc1_G044",
      "pc1_G045",
      "pc1_G046",
      "pc1_G047",
      "pc1_G048",
      "pc1_G049",
      "pc1_G050",
      "pc1_G051",
      "pc1_G052",
      "pc1_G053",
      "pc1_G054",
      "pc1_G055",
      "pc1_G056",
      "pc1_G057",
      "pc1_G058",
      "pc1_G059",
      "pc1_G060",
      "pc1_G061",
      "pc1_G062",
      "pc1_G063",
      "pc1_G064",
      "pc1_G065",
      "pc1_G066",
      "pc1_G067",
      "pc1_G068",
      "pc1_G069",
      "pc1_G070",
      "pc1_G071",
      "pc1_G072",
      "pc1_G073",
      "pc1_G074",
      "pc1_G075",
      "pc1_G076",
      "pc1_G077",
      "pc1_G078",
      "pc1_G079",
      "pc1_G080",
      "pc1_G081",
      "pc1_G082",
      "pc1_G083",
      "pc1_G084",
      "pc1_G085",
      "pc1_G086",
      "pc1_G087",
      "pc1_G088",
      "pc1_G089",
      "pc1_G090",
      "pc1_G091",
      "pc1_G092",
      "pc1_G093",
      "pc1_G094",
      "pc1_G095"
    ]
  },
  "centering_projection_coefficients": {
    "path": "tables/centering_projection_coefficients.parquet",
    "rows": 72,
    "columns": [
      "source",
      "context_id",
      "signature_id",
      "col_projection_coefficient",
      "col_centered_projection_coefficient"
    ]
  },
  "centering_row_mean_summary": {
    "path": "tables/centering_row_mean_summary.parquet",
    "rows": 3,
    "columns": [
      "source",
      "n_target_contexts",
      "median",
      "q25",
      "q75"
    ]
  },
  "centering_row_means": {
    "path": "tables/centering_row_means.parquet",
    "rows": 72,
    "columns": [
      "source",
      "context_id",
      "signature_id",
      "row_mean",
      "n_measured_genes"
    ]
  },
  "centering_source_pair_summary": {
    "path": "tables/centering_source_pair_summary.parquet",
    "rows": 24,
    "columns": [
      "tier",
      "view",
      "source_left",
      "source_right",
      "n_signatures",
      "n_context_pairs",
      "n_valid_cosine",
      "cosine_median",
      "cosine_q25",
      "cosine_q75",
      "cosine_p10",
      "cosine_p90",
      "n_valid_spearman",
      "spearman_median",
      "spearman_q25",
      "spearman_q75",
      "spearman_p10",
      "spearman_p90",
      "n_valid_sign_agreement",
      "sign_agreement_median",
      "sign_agreement_q25",
      "sign_agreement_q75",
      "sign_agreement_p10",
      "sign_agreement_p90",
      "n_valid_magnitude_ratio",
      "magnitude_ratio_median",
      "magnitude_ratio_q25",
      "magnitude_ratio_q75",
      "magnitude_ratio_p10",
      "magnitude_ratio_p90",
      "ratio_iqr_fold",
      "decision",
      "interaction_share_left",
      "interaction_share_right",
      "centering"
    ]
  },
  "centering_source_summary": {
    "path": "tables/centering_source_summary.parquet",
    "rows": 3,
    "columns": [
      "source",
      "n_blocks",
      "raw_ss",
      "row_share",
      "col_share",
      "interaction_share",
      "grand_share",
      "decomposition"
    ]
  },
  "centering_signature_reproducibility": {
    "path": "tables/centering_signature_reproducibility.parquet",
    "rows": 192,
    "columns": [
      "tier",
      "signature_id",
      "n_sources_available",
      "n_source_pairs",
      "n_context_pairs",
      "median_cosine",
      "median_spearman",
      "median_sign_agreement",
      "median_magnitude_ratio",
      "n_measured_source_pairs",
      "reproducibility",
      "fitting_weight_hint",
      "prediction_shrinkage_hint",
      "status",
      "discrimination_score",
      "excess_cosine",
      "weight_discrimination_score",
      "weight_cosine",
      "n_null_source_pairs",
      "n_weight_source_pairs",
      "interaction_share_available_sources",
      "centering"
    ]
  },
  "centering_signature_source_pairs": {
    "path": "tables/centering_signature_source_pairs.parquet",
    "rows": 576,
    "columns": [
      "tier",
      "view",
      "source_left",
      "source_right",
      "signature_id",
      "cosine",
      "spearman",
      "sign_agreement",
      "magnitude_ratio",
      "n_context_pairs",
      "n_valid_cosine",
      "n_valid_spearman",
      "n_valid_sign_agreement",
      "n_valid_magnitude_ratio",
      "interaction_share_left",
      "interaction_share_right",
      "centering"
    ]
  },
  "exclusions": {
    "path": "tables/exclusions.parquet",
    "rows": 2,
    "columns": [
      "reason",
      "n_rows"
    ]
  },
  "null_context_metrics": {
    "path": "tables/null_context_metrics.parquet",
    "rows": 144,
    "columns": [
      "tier",
      "source_left",
      "source_right",
      "context_left",
      "context_right",
      "signature_id",
      "view",
      "matched_cosine",
      "n_null_candidates",
      "n_null_sampled",
      "n_valid_null",
      "n_wins",
      "n_ties",
      "mismatched_cosine",
      "excess_cosine",
      "discrimination_score",
      "weight_eligible",
      "status",
      "interaction_share_left",
      "interaction_share_right"
    ]
  },
  "null_plot_draws": {
    "path": "tables/null_plot_draws.parquet",
    "rows": 1536,
    "columns": [
      "tier",
      "source_left",
      "source_right",
      "context_left",
      "context_right",
      "signature_id",
      "null_signature_id",
      "view",
      "cosine",
      "interaction_share_left",
      "interaction_share_right"
    ]
  },
  "null_source_pair_summary": {
    "path": "tables/null_source_pair_summary.parquet",
    "rows": 6,
    "columns": [
      "tier",
      "view",
      "source_left",
      "source_right",
      "n_signatures",
      "n_valid_signatures",
      "n_valid_null",
      "matched_cosine_median",
      "mismatched_cosine_median",
      "excess_cosine",
      "discrimination_median",
      "discrimination_q25",
      "discrimination_q75",
      "specificity_decision",
      "interaction_share_left",
      "interaction_share_right"
    ]
  },
  "null_signature_source_pairs": {
    "path": "tables/null_signature_source_pairs.parquet",
    "rows": 144,
    "columns": [
      "tier",
      "view",
      "source_left",
      "source_right",
      "signature_id",
      "matched_cosine",
      "mismatched_cosine",
      "excess_cosine",
      "discrimination_score",
      "discrimination_pooled",
      "n_context_pairs",
      "n_valid_context_pairs",
      "n_null_sampled",
      "n_valid_null",
      "n_wins",
      "n_ties",
      "n_valid_null_min_context",
      "n_valid_null_median_context",
      "n_valid_null_max_context",
      "n_weight_context_pairs",
      "weight_discrimination_score",
      "weight_cosine",
      "interaction_share_left",
      "interaction_share_right"
    ]
  },
  "pair_eligibility": {
    "path": "tables/pair_eligibility.parquet",
    "rows": 72,
    "columns": [
      "source_left",
      "source_right",
      "signature_id",
      "context_id_left",
      "context_id_right",
      "reason"
    ]
  },
  "pair_metrics": {
    "path": "tables/pair_metrics.parquet",
    "rows": 144,
    "columns": [
      "tier",
      "source_left",
      "source_right",
      "signature_id",
      "context_left",
      "context_right",
      "view",
      "n_shared_genes",
      "n_expressed_genes",
      "n_genes",
      "n_responding_genes",
      "n_ratio_genes",
      "cosine",
      "spearman",
      "sign_agreement",
      "magnitude_ratio",
      "ratio_q25",
      "ratio_q75",
      "status",
      "interaction_share_left",
      "interaction_share_right"
    ]
  },
  "signature_eligibility": {
    "path": "tables/signature_eligibility.parquet",
    "rows": 72,
    "columns": [
      "source",
      "context_id",
      "signature_id",
      "modality",
      "measured_genes",
      "eligible",
      "reason"
    ]
  },
  "source_pair_summary": {
    "path": "tables/source_pair_summary.parquet",
    "rows": 6,
    "columns": [
      "tier",
      "view",
      "source_left",
      "source_right",
      "n_signatures",
      "n_context_pairs",
      "n_valid_cosine",
      "cosine_median",
      "cosine_q25",
      "cosine_q75",
      "cosine_p10",
      "cosine_p90",
      "n_valid_spearman",
      "spearman_median",
      "spearman_q25",
      "spearman_q75",
      "spearman_p10",
      "spearman_p90",
      "n_valid_sign_agreement",
      "sign_agreement_median",
      "sign_agreement_q25",
      "sign_agreement_q75",
      "sign_agreement_p10",
      "sign_agreement_p90",
      "n_valid_magnitude_ratio",
      "magnitude_ratio_median",
      "magnitude_ratio_q25",
      "magnitude_ratio_q75",
      "magnitude_ratio_p10",
      "magnitude_ratio_p90",
      "ratio_iqr_fold",
      "decision",
      "interaction_share_left",
      "interaction_share_right"
    ]
  },
  "signature_reproducibility": {
    "path": "tables/signature_reproducibility.parquet",
    "rows": 48,
    "columns": [
      "tier",
      "signature_id",
      "n_sources_available",
      "n_source_pairs",
      "n_context_pairs",
      "median_cosine",
      "median_spearman",
      "median_sign_agreement",
      "median_magnitude_ratio",
      "n_measured_source_pairs",
      "reproducibility",
      "fitting_weight_hint",
      "prediction_shrinkage_hint",
      "status",
      "discrimination_score",
      "excess_cosine",
      "weight_discrimination_score",
      "weight_cosine",
      "n_null_source_pairs",
      "n_weight_source_pairs",
      "interaction_share_available_sources"
    ]
  },
  "signature_source_pairs": {
    "path": "tables/signature_source_pairs.parquet",
    "rows": 144,
    "columns": [
      "tier",
      "view",
      "source_left",
      "source_right",
      "signature_id",
      "cosine",
      "spearman",
      "sign_agreement",
      "magnitude_ratio",
      "n_context_pairs",
      "n_valid_cosine",
      "n_valid_spearman",
      "n_valid_sign_agreement",
      "n_valid_magnitude_ratio",
      "interaction_share_left",
      "interaction_share_right"
    ]
  },
  "tier_totals": {
    "path": "tables/tier_totals.parquet",
    "rows": 2,
    "columns": [
      "tier",
      "n_context_pairs",
      "n_source_pairs",
      "n_distinct_signatures",
      "n_pairs_with_baselines"
    ]
  },
  "signature_metadata": {
    "path": "tables/signature_metadata.parquet",
    "rows": 24,
    "columns": [
      "signature_id",
      "intervention_id",
      "intervention_type",
      "dose_id",
      "time_id"
    ]
  },
  "context_metadata": {
    "path": "tables/context_metadata.parquet",
    "rows": 3,
    "columns": [
      "source_id",
      "context_id",
      "biological_id",
      "condition_id",
      "include",
      "baseline_usable",
      "context"
    ]
  }
}\
""", 'tables/source_pair_summary.csv': """\
tier,view,source_left,source_right,n_signatures,n_context_pairs,n_valid_cosine,cosine_median,cosine_q25,cosine_q75,cosine_p10,cosine_p90,n_valid_spearman,spearman_median,spearman_q25,spearman_q75,spearman_p10,spearman_p90,n_valid_sign_agreement,sign_agreement_median,sign_agreement_q25,sign_agreement_q75,sign_agreement_p10,sign_agreement_p90,n_valid_magnitude_ratio,magnitude_ratio_median,magnitude_ratio_q25,magnitude_ratio_q75,magnitude_ratio_p10,magnitude_ratio_p90,ratio_iqr_fold,decision,interaction_share_left,interaction_share_right
A,all,study_a,study_b,24,24,24,0.9882425,0.986569,0.9897548,0.9839473,0.9906332,24,0.985818,0.9829965,0.987344,0.9808736,0.9883071,24,1,1,1,1,1,24,1.208186,1.197487,1.214702,1.178494,1.237438,1.014376,direction_first_supported,0.6431935,0.7378385
A,responding,study_a,study_b,24,24,24,0.9907325,0.9894556,0.9917808,0.988193,0.9928273,24,0.9841525,0.9813748,0.9859336,0.9775261,0.9878947,24,1,1,1,1,1,24,1.208186,1.197487,1.214702,1.178494,1.237438,1.014376,direction_first_supported,0.6431935,0.7378385
B,all,study_a,study_c,24,24,24,0.9876746,0.9856661,0.9889602,0.9833757,0.9901531,24,0.9843796,0.981247,0.9864063,0.9739392,0.9879552,24,1,1,1,1,1,24,0.8702609,0.8570074,0.8843737,0.848845,0.8947879,1.031932,direction_first_supported,0.6431935,0.5469648
B,all,study_b,study_c,24,24,24,0.9712315,0.9672426,0.9750001,0.9617955,0.977227,24,0.9663625,0.9614807,0.97094,0.9512476,0.9759506,24,0.9861111,0.9818796,1,0.9714286,1,24,0.7256854,0.7137144,0.7387936,0.6926525,0.7556442,1.035139,direction_first_supported,0.7378385,0.5469648
B,responding,study_a,study_c,24,24,24,0.9909428,0.9892397,0.9919325,0.9864273,0.9923553,24,0.9797797,0.9748659,0.9833303,0.96575,0.9848551,24,1,1,1,1,1,24,0.8702609,0.8570074,0.8843737,0.848845,0.8947879,1.031932,direction_first_supported,0.6431935,0.5469648
B,responding,study_b,study_c,24,24,24,0.9747948,0.9729848,0.9785521,0.9669208,0.9818972,24,0.9645277,0.9592322,0.968199,0.9438867,0.9746234,24,0.9861111,0.9818796,1,0.9714286,1,24,0.7256854,0.7137144,0.7387936,0.6926525,0.7556442,1.035139,direction_first_supported,0.7378385,0.5469648
"""})


@pytest.mark.parametrize("variant", range(10))
def test_ten_varied_inputs_keep_support_explicit(audit, bundle, variant):
    frame = bundle["effects"].copy()
    if variant == 1:
        frame["effect"] = -frame.effect
    elif variant == 2:
        frame["effect"] *= 2
    elif variant == 3:
        frame.loc[0, "effect"] = np.nan
    elif variant == 4:
        frame["effect"] = 0.0
    elif variant == 5:
        bundle["baselines"]["baseline_value"] = np.nan
    elif variant == 6:
        bundle["contexts"].loc[0, "include"] = False
    elif variant == 7:
        frame = frame[frame.signature_id.eq("p0")]
    elif variant == 8:
        bundle["contexts"].loc[1, "condition_id"] = "stimulated"
    elif variant == 9:
        bundle["manifest"].update(effect_scale="difference_mean_log_expression",
                                   baseline_scale="mean_log_expression")
        bundle["baselines"]["baseline_scale"] = "mean_log_expression"
    prepared = prepare(audit, dict(bundle, effects=frame))
    report = audit.compare(prepared, min_shared_genes=1, min_responding_genes=1,
                           min_targets_for_decision=1, compute_pca=False)
    assert not report["pair_metrics"].empty
    if variant in (4, 5):
        assert report["pair_metrics"].cosine.isna().all()
    assert report["target_reproducibility"].fitting_weight_hint.isna().all()
    if variant == 8:
        assert report["pair_eligibility"].reason.eq("condition_mismatch").any()
        assert report["attenuation_genes"].condition_id.eq("resting").all()


def test_generic_wide_equals_long_and_legacy_preserves_contract(audit, bundle, tmp_path):
    prepared = prepare(audit, bundle)
    wide = bundle["effects"].pivot(index=["source_id", "context_id", "signature_id"],
                                   columns="outcome_gene", values="effect")
    wide.columns = ["effect_" + g for g in wide.columns]
    other = prepare(audit, dict(bundle, effects=wide.reset_index()))
    pd.testing.assert_frame_equal(prepared.effects, other.effects)
    effects, contexts = audit.engine.make_demo_inputs()
    effects.to_csv(tmp_path / "effects.csv", index=False)
    contexts.to_csv(tmp_path / "contexts.csv", index=False)
    manifest = dict(bundle["manifest"], mode="legacy_crispri", pairing_policy="legacy",
                    effects="effects.csv", contexts="contexts.csv")
    path = tmp_path / "audit.json"
    path.write_text(json.dumps(manifest), encoding="utf-8")
    legacy = audit.io.load_manifest(path)
    result = audit.compare(legacy, compute_pca=False)
    assert result["tier_totals"].n_context_pairs.tolist() == [24, 48]
    assert np.allclose(result["pair_metrics"].cosine,
                       audit.engine.compare_paired_sources(effects, contexts, compute_pca=False)["pair_metrics"].cosine)


@needs_pyarrow
def test_cli_generic_input_checks_privacy_and_resume_ownership(audit, bundle, tmp_path):
    manifest = dict(bundle["manifest"])
    for name in ("effects", "contexts", "baselines", "signatures"):
        bundle[name].to_csv(tmp_path / f"{name}.csv", index=False)
        manifest[name] = str(tmp_path / f"{name}.csv")
    path = tmp_path / "audit.json"
    path.write_text(json.dumps(manifest), encoding="utf-8")
    out = tmp_path / "out"
    argv = ["--input", str(path), "--output", str(out), "--no-plots", "--no-pca",
            "--min-shared-genes", "1", "--min-responding-genes", "1"]
    assert audit.main(argv) == 0
    assert str(tmp_path) not in (out / "result.json").read_text()
    assert str(tmp_path) not in (out / "resolved_manifest.json").read_text()
    assert audit.main(argv + ["--resume"]) == 0
    manifest["magnitude_threshold"] = 1.0
    path.write_text(json.dumps(manifest), encoding="utf-8")
    assert audit.main(argv + ["--resume"]) == 2
