# Portable regression tests; adapted from tests/test_paired_sources.py.
"""Focused agreement, expression-control, tier and cancellation checks."""

import hashlib
import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import perturb_audit_engine as portable
from perturb_audit_engine import (
    _null_cosine_views,
    _summarize_null_targets,
    centering_diagnostic,
    compare_paired_sources,
    paired_delta_metrics,
    paired_source_availability,
    paired_source_summary,
    render_centering_variance,
    save_paired_source_report,
)

needs_pyarrow = pytest.mark.skipif(importlib.util.find_spec("pyarrow") is None,
                                 reason="needs pyarrow (uv sync --extra perturb-audit)")


def inputs(lines=("L", "L", "M"), vectors=None):
    vectors = [[1, -2, 0], [2, -4, 0], [-1, 2, 0]] if vectors is None else vectors
    effects = pd.DataFrame(vectors, columns=["delta_G1", "delta_G2", "delta_G3"])
    effects["source"] = [f"s{i}" for i in range(len(lines))]
    effects["cell_line"] = lines
    effects["target_gene"] = "T"
    effects["modality"], effects["target_type"] = "crispri", "gene"
    contexts = effects[["source", "cell_line"]].copy()
    contexts["context"] = contexts.cell_line
    contexts["is_challenge"], contexts["baseline_usable"] = False, True
    for gene in ("G1", "G2", "G3"):
        contexts[f"baseline_fraction_{gene}"] = 0.01
    return effects, contexts


def report(effects, contexts):
    return compare_paired_sources(
        effects, contexts, min_shared_genes=2, min_responding_genes=2, min_targets_for_decision=1
    )


@needs_pyarrow
def test_pairs_are_same_target_tier_separated_and_reliability_is_persisted(tmp_path):
    effects, contexts = inputs()
    available = paired_source_availability(effects, contexts)
    assert available["tier_totals"].n_context_pairs.tolist() == [1, 2]
    result = report(effects, contexts)
    paired = result["pair_metrics"]
    same = paired.query("tier == 'A' and view == 'responding'").iloc[0]
    assert same.cosine == pytest.approx(1)
    assert same.spearman == pytest.approx(1)
    assert same.sign_agreement == 1
    assert same.magnitude_ratio == 2
    opposite = paired.query("tier == 'B' and view == 'responding'")
    assert np.allclose(opposite.cosine, -1)
    assert opposite.sign_agreement.eq(0).all()
    scores = result["target_reproducibility"].set_index("tier")
    assert scores.loc["A", "reproducibility"] == pytest.approx(1)
    assert scores.fitting_weight_hint.isna().all()  # One target cannot define a mismatch null.
    save_paired_source_report(result, tmp_path)
    persisted = pd.read_parquet(tmp_path / "target_reproducibility.parquet")
    assert set(persisted.tier) == {"A", "B"}
    assert "Poor direction agreement" in (tmp_path / "summary.txt").read_text()


def test_expression_and_response_masks_do_not_impute_weak_or_missing_genes():
    rows = paired_delta_metrics(
        [1, -2, 100, np.nan],
        [2, -4, -100, 1],
        [0.01, 0.01, 0, 0.01],
        [0.01] * 4,
        min_shared_genes=2,
        min_responding_genes=2,
    )
    assert rows[0]["n_shared_genes"] == 3
    assert rows[0]["n_expressed_genes"] == 2
    assert rows[1]["cosine"] == pytest.approx(1)
    missing = paired_delta_metrics(
        [1, -2], [2, -4], [np.nan] * 2, [0.01] * 2, min_shared_genes=1, min_responding_genes=1
    )
    assert np.isnan(missing[0]["cosine"])
    assert missing[0]["n_expressed_genes"] == 0


def test_signed_cancellation_has_zero_one_and_undefined_denominators():
    effects, contexts = inputs(
        lines=("L", "L", "L"), vectors=[[1, 1, 0], [-1, 1, 0], [np.nan, 1, 0]]
    )
    result = report(effects, contexts)
    atten = result["attenuation_genes"].query("tier == 'A' and view == 'all'").set_index("gene")
    assert atten.loc["G1", "mean_attenuation"] == 0
    assert atten.loc["G1", "n_sources"] == 2
    assert atten.loc["G2", "mean_attenuation"] == 1
    assert atten.loc["G2", "n_sources"] == 3
    assert np.isnan(atten.loc["G3", "mean_attenuation"])
    assert atten.loc["G3", "n_zero_denominator"] == 1
    assert result["attenuation_genes"].tier.eq("A").all()
    effects.cell_line = ["L", "M", "N"]
    contexts.cell_line = effects.cell_line
    contexts.context = effects.cell_line
    result = report(effects, contexts)
    assert result["attenuation_genes"].tier.eq("B").all()
    assert "Tier A is empty" in paired_source_summary(result)


def test_same_line_different_conditions_and_unknown_controls_are_explicit():
    effects, contexts = inputs(lines=("L::a", "L::b"), vectors=[[1, 2, 0], [1, 2, 0]])
    available = paired_source_availability(effects, contexts)
    assert available["tier_totals"].n_context_pairs.tolist() == [0, 0]
    assert available["availability"].n_same_line_context_mismatch.iloc[0] == 1
    result = report(effects, contexts)
    assert result["pair_metrics"].empty
    assert result["attenuation_genes"].empty
    effects, contexts = inputs()
    contexts.baseline_usable = False
    result = report(effects, contexts)
    assert result["pair_metrics"].cosine.isna().all()
    assert result["target_reproducibility"].fitting_weight_hint.isna().all()


@pytest.mark.parametrize("specific", [False, True])
def test_mismatch_null_distinguishes_generic_from_target_specific_responses(specific):
    vectors = (np.eye(3) * 2 if specific else np.tile([2.0, -2.0, 1.0], (3, 1))).astype(np.float32)
    effects, contexts = inputs(lines=("L", "L"), vectors=[vectors[0], vectors[0]])
    effects = pd.concat(
        [
            effects.assign(target_gene=f"T{i}", **{f"delta_G{j + 1}": vector[j] for j in range(3)})
            for i, vector in enumerate(vectors)
        ],
        ignore_index=True,
    )
    result = compare_paired_sources(
        effects,
        contexts,
        min_shared_genes=1,
        min_responding_genes=1,
        min_targets_for_decision=1,
        null_targets_per_query=2,
        min_null_for_weight=2,
        null_plot_samples=3,
        null_seed=42,
    )
    summary = result["null_source_pair_summary"].query("view == 'responding'").iloc[0]
    assert summary.matched_cosine_median == pytest.approx(1)
    assert summary.mismatched_cosine_median == pytest.approx(0 if specific else 1)
    assert summary.discrimination_median == pytest.approx(1 if specific else 0.5)
    assert summary.excess_cosine == pytest.approx(1 if specific else 0)
    assert summary.specificity_decision == (
        "target_specific_signal" if specific else "shared_signature_not_target_specific"
    )
    assert np.allclose(
        result["target_reproducibility"].query("tier == 'A'").fitting_weight_hint,
        1 if specific else 0,
    )
    draws = result["null_plot_draws"]
    assert draws.target_gene.ne(draws.null_target_gene).all()
    assert draws.context_left.eq(draws.context_right).all()
    assert len(draws.query("view == 'responding'")) == 3
    again = compare_paired_sources(
        effects,
        contexts,
        min_shared_genes=1,
        min_responding_genes=1,
        min_targets_for_decision=1,
        null_targets_per_query=2,
        min_null_for_weight=2,
        null_plot_samples=3,
        null_seed=42,
    )
    pd.testing.assert_frame_equal(draws, again["null_plot_draws"])


def test_mismatches_keep_contexts_fixed_and_unknown_controls_unknown():
    effects, contexts = inputs(lines=("L", "M"), vectors=[[1, -2, 0], [2, -4, 0]])
    effects = pd.concat([effects, effects.assign(target_gene="U")], ignore_index=True)
    result = report(effects, contexts)
    draws = result["null_plot_draws"]
    assert draws.tier.eq("B").all()
    assert draws.context_left.eq("L").all() and draws.context_right.eq("M").all()
    assert result["null_source_pair_summary"].discrimination_median.eq(0.5).all()
    assert result["target_reproducibility"].fitting_weight_hint.isna().all()
    assert result["null_context_metrics"].weight_eligible.eq(False).all()
    contexts.baseline_usable = False
    result = report(effects, contexts)
    assert result["null_plot_draws"].empty
    assert result["null_target_source_pairs"].discrimination_score.isna().all()
    assert result["null_context_metrics"].n_valid_null.eq(0).all()
    assert result["target_reproducibility"].fitting_weight_hint.isna().all()


def test_context_median_and_pooled_discrimination_reconcile_with_saved_examples():
    # Synthetic context counts reproduce the displayed totals and rates;
    # the notebook does not contain the individual original context rows.
    rows = []
    for target, wins, draws in (
        ("ZSWIM8", [32, 4, 27, 22, 20], [32, 32, 32, 26, 22]),
        ("ZW10", [20, 23, 26], [32, 32, 32]),
    ):
        for w, n in zip(wins, draws, strict=True):
            rows.append(
                dict(
                    tier="B",
                    view="responding",
                    source_left="left",
                    source_right="right",
                    target_gene=target,
                    matched_cosine=0.9,
                    mismatched_cosine=0.8,
                    excess_cosine=0.1,
                    discrimination_score=w / n,
                    n_null_sampled=32,
                    n_valid_null=n,
                    n_wins=w,
                    n_ties=0,
                )
            )
    targets = _summarize_null_targets(pd.DataFrame(rows), 200).set_index("target_gene")
    assert targets.loc["ZSWIM8", "discrimination_score"] == pytest.approx(22 / 26)
    assert targets.loc["ZSWIM8", "discrimination_pooled"] == pytest.approx(105 / 144)
    assert targets.loc["ZW10", "discrimination_score"] == pytest.approx(69 / 96)
    assert targets.loc["ZW10", "discrimination_pooled"] == pytest.approx(69 / 96)
    assert targets.n_weight_context_pairs.eq(0).all()
    assert targets.weight_discrimination_score.isna().all()


def test_weight_contexts_require_individual_support_not_pooled_draw_counts():
    rows = pd.DataFrame(
        [
            dict(
                tier="B",
                view="responding",
                source_left="left",
                source_right="right",
                target_gene="T",
                matched_cosine=cosine,
                mismatched_cosine=0.1,
                excess_cosine=cosine - 0.1,
                discrimination_score=wins / draws,
                n_null_sampled=draws,
                n_valid_null=draws,
                n_wins=wins,
                n_ties=0,
            )
            for cosine, wins, draws in [(0.8, 180, 200), (0.1, 2, 20)]
        ]
    )
    target = _summarize_null_targets(rows, 200).iloc[0]
    assert target.discrimination_score == pytest.approx(0.5)
    assert target.discrimination_pooled == pytest.approx(182 / 220)
    assert target.n_weight_context_pairs == 1
    assert target.weight_discrimination_score == pytest.approx(0.9)
    assert target.weight_cosine == 0.8
    assert target.n_valid_null_min_context == 20
    assert target.n_valid_null_max_context == 200


def block_inputs(matrix, sources=("left",), lines=("L",)):
    matrix = np.asarray(matrix, float)
    frames = []
    for source, line in zip(sources, lines, strict=True):
        frame = pd.DataFrame(matrix, columns=[f"delta_G{i}" for i in range(matrix.shape[1])])
        frame["source"], frame["cell_line"] = source, line
        frame["target_gene"] = [f"T{i}" for i in range(len(matrix))]
        frame["modality"], frame["target_type"] = "crispri", "gene"
        frames.append(frame)
    effects = pd.concat(frames, ignore_index=True)
    contexts = effects[["source", "cell_line"]].drop_duplicates().copy()
    contexts["context"] = contexts.cell_line
    contexts["is_challenge"], contexts["baseline_usable"] = False, True
    for i in range(matrix.shape[1]):
        contexts[f"baseline_fraction_G{i}"] = 0.01
    return effects, contexts


def test_anova_preserves_grand_mean_and_missing_feature_space(tmp_path):
    interaction = np.array([[1, -2, 1], [-2, 4, -2], [1, -2, 1]])
    matrix = 10 + np.array([-1, 0, 1])[:, None] + np.array([-2, 0, 2]) + interaction
    effects, _ = block_inputs(np.column_stack([matrix, np.full(3, np.nan)]))
    result = centering_diagnostic(effects)
    block = result["blocks"].iloc[0]
    assert block.nan_column_constant and block.decomposition == "exact"
    assert block.n_genes == 3
    assert block.grand_mean == 10
    assert block.grand_ss == 900
    assert block.row_ss == 906
    assert block.col_ss == 24
    assert block.interaction_ss == 36
    assert block.raw_ss == 966
    assert block.row_share + block.col_share + block.interaction_share == pytest.approx(1)
    assert abs(block.closure_error) < 1e-12
    assert result["row_means"].row_mean.tolist() == [9, 10, 11]
    assert np.isnan(result["context_means"].iloc[0].col_G3)
    assert block.pca_status == "measured"
    assert block.pc1_interaction_share == pytest.approx(1)
    assert block.abs_cos_pc1_col < 1e-8
    render_centering_variance(result).savefig(tmp_path / "variance.png")
    assert (tmp_path / "variance.png").stat().st_size > 0


def test_irregular_nans_report_measured_residual_and_closure_error():
    matrix = np.array([[1, 2, np.nan], [4, 8, 3], [2, 7, 7.0]])
    effects, _ = block_inputs(matrix)
    block = centering_diagnostic(effects, compute_pca=False)["blocks"].iloc[0]
    residual = (
        matrix
        - np.nanmean(matrix, axis=1)[:, None]
        - np.nanmean(matrix, axis=0)
        + np.nanmean(matrix)
    )
    assert not block.nan_column_constant
    assert block.decomposition == "approximate_irregular_nans"
    assert block.interaction_ss == pytest.approx(np.nansum(residual**2))
    assert block.raw_ss == pytest.approx(np.nansum(matrix**2))
    assert block.closure_error == pytest.approx(
        (block.raw_ss - block.row_ss - block.col_ss - block.interaction_ss) / block.raw_ss
    )
    assert abs(block.closure_error) > 1e-6


def test_gene_centering_uses_shared_genes_instead_of_source_panel_mean():
    rows = paired_delta_metrics(
        [11, 9, 1e6],
        [22, 18, np.nan],
        [0.01] * 3,
        [0.01] * 3,
        centering="gene_centered",
        min_shared_genes=2,
        min_responding_genes=2,
    )
    assert rows[0]["n_expressed_genes"] == 2
    assert rows[0]["cosine"] == pytest.approx(1)
    assert rows[1]["cosine"] == pytest.approx(1)


def test_residual_pca_detects_multiplicative_strength_and_saves_coefficients():
    matrix = 10 + np.array([0.5, 1, 1.5])[:, None] * np.array([-2, 0, 2])
    effects, contexts = block_inputs(matrix, sources=("left", "right"), lines=("L", "M"))
    diagnostic = centering_diagnostic(effects)
    assert diagnostic["blocks"].multiplicative_followup.all()
    assert np.allclose(diagnostic["blocks"].abs_cos_pc1_col_centered, 1)
    assert diagnostic["blocks"].abs_cos_pc1_col.lt(0.8).all()
    assert np.allclose(
        diagnostic["projection_coefficients"].col_centered_projection_coefficient, [0.5, 1, 1.5] * 2
    )
    result = compare_paired_sources(
        effects,
        contexts,
        centering_report=diagnostic,
        min_shared_genes=1,
        min_responding_genes=1,
        null_targets_per_query=2,
        min_null_for_weight=2,
        min_targets_for_decision=1,
    )
    assert "col_orthogonal" in result["policy"]["centering_variants"]
    assert result["centering_decisions"].direction_centering.eq("col_orthogonal").all()
    residual = result["centering_pair_metrics"].query("centering == 'col_orthogonal'")
    assert residual.cosine.isna().all()  # Pure scalar amplitudes have no orthogonal direction.
    assert residual.sign_agreement.isna().all()


@needs_pyarrow
def test_four_views_remove_shared_main_effects_without_mutating_raw(tmp_path):
    interaction = np.array([[1, -2, 1], [-2, 4, -2], [1, -2, 1]])
    matrix = 10 + np.array([-1, 0, 1])[:, None] + np.array([-2, 0, 2]) + interaction
    effects, contexts = block_inputs(matrix, sources=("left", "right"), lines=("L", "M"))
    original = effects.copy(deep=True)
    result = compare_paired_sources(
        effects,
        contexts,
        min_shared_genes=1,
        min_responding_genes=1,
        min_targets_for_decision=1,
        null_targets_per_query=2,
        min_null_for_weight=2,
    )
    pd.testing.assert_frame_equal(effects, original)
    assert set(result["policy"]["centering_variants"]) == {
        "raw",
        "gene_centered",
        "target_centered",
        "double_centered",
    }
    summary = (
        result["centering_null_source_pair_summary"].query("view == 'all'").set_index("centering")
    )
    assert summary.loc["raw", "mismatched_cosine_median"] > 0.9
    assert summary.loc["double_centered", "mismatched_cosine_median"] == pytest.approx(0)
    assert summary.loc["double_centered", "matched_cosine_median"] == pytest.approx(1)
    assert summary.loc["double_centered", "discrimination_median"] == pytest.approx(0.75)
    assert result["centering_decisions"].primary_centering.eq("double_centered").all()
    assert result["centering_pair_metrics"].interaction_share_left.notna().all()
    save_paired_source_report(result, tmp_path)
    assert (tmp_path / "centering_context_means.parquet").exists()
    assert (tmp_path / "centering_projection_coefficients.parquet").exists()
    assert (tmp_path / "centering_null_context_metrics.parquet").exists()


@pytest.mark.parametrize("offset", [0, 10, 1e8])
def test_joint_null_cosines_match_direct_vectors_with_missing_and_zero_residuals(offset):
    rng = np.random.default_rng(18)
    x = offset + rng.normal(size=19)
    y = offset + rng.normal(size=(7, 19))
    y[0] = x
    y[1] = offset  # Row centering must leave a genuinely zero vector unavailable.
    x[2], y[2, 3], y[3, 5] = np.nan, np.nan, np.nan
    left_col, right_col = rng.normal(size=(2, 19))
    modes = ["raw", "gene_centered", "target_centered", "double_centered", "col_orthogonal"]
    shared = np.isfinite(x)[None, :] & np.isfinite(y)
    responding = shared & ((np.abs(x)[None, :] > 0.5) | (np.abs(y) > 0.5))
    for view_index, mask in enumerate((shared, responding)):
        fast = _null_cosine_views(x, y, mask, left_col, right_col, modes, 2)
        for mode in modes:
            expected = [
                paired_delta_metrics(
                    x,
                    row,
                    np.full(19, 0.01),
                    np.full(19, 0.01),
                    centering=mode,
                    col_left=left_col,
                    col_right=right_col,
                    min_shared_genes=2,
                    min_responding_genes=2,
                )[view_index]["cosine"]
                for row in y
            ]
            np.testing.assert_allclose(fast[mode], expected, rtol=1e-10, atol=1e-10, equal_nan=True)


@needs_pyarrow
def test_checkpoints_resume_sampling_after_interruption_and_invalidate_changed_inputs(
    tmp_path, monkeypatch
):
    import importlib

    assembly = importlib.import_module("perturb_audit_engine")
    matrix = np.random.default_rng(28).normal(size=(9, 13))
    effects, contexts = block_inputs(matrix, sources=("left", "right"), lines=("L", "M"))
    diagnostic = centering_diagnostic(effects, compute_pca=False)
    settings = dict(
        centering_report=diagnostic,
        min_shared_genes=2,
        min_responding_genes=2,
        min_targets_for_decision=1,
        null_targets_per_query=5,
        min_null_for_weight=3,
        null_plot_samples=4,
        null_seed=72,
        checkpoint_queries=3,
        null_batch_size=2,
    )
    fresh = compare_paired_sources(effects, contexts, **settings)

    def interrupt(mode, stage, done, total):
        if stage == "null" and done == 3:
            raise RuntimeError("synthetic interruption")

    with pytest.raises(RuntimeError, match="synthetic interruption"):
        compare_paired_sources(
            effects, contexts, checkpoint_dir=tmp_path, centering_progress=interrupt, **settings
        )
    run = next(tmp_path.iterdir())
    assert len(list(run.glob("null-*.json"))) == 1

    def no_repeated_agreement(*args, **kwargs):
        raise AssertionError("completed agreement batches must be reused")

    original_kernel = assembly._null_cosine_views
    calls = []

    def counted(*args, **kwargs):
        calls.append(1)
        return original_kernel(*args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(assembly, "_paired_delta_views", no_repeated_agreement)
        patch.setattr(assembly, "_null_cosine_views", counted)
        resumed = compare_paired_sources(effects, contexts, checkpoint_dir=tmp_path, **settings)
        remaining_calls = len(calls)
        assert remaining_calls > 0  # Missing null shards are computed.
        calls.clear()
        repeated = compare_paired_sources(effects, contexts, checkpoint_dir=tmp_path, **settings)
        assert not calls  # A completed run does no matched or null vector work.
    for name, value in fresh.items():
        if isinstance(value, pd.DataFrame):
            pd.testing.assert_frame_equal(resumed[name], value, check_dtype=False)
            pd.testing.assert_frame_equal(repeated[name], value, check_dtype=False)
    changed = effects.copy()
    changed.loc[0, "delta_G0"] += 1
    changed_diagnostic = centering_diagnostic(changed, compute_pca=False)
    compare_paired_sources(
        changed,
        contexts,
        checkpoint_dir=tmp_path,
        **dict(settings, centering_report=changed_diagnostic),
    )
    assert len(list(tmp_path.glob("*/manifest.json"))) == 2


def test_reused_identical_null_axes_keep_distinct_view_support_requirements():
    effects, contexts = block_inputs(
        [[2, 3, 4], [4, 5, 3], [3, 2, 5]],
        sources=("left", "right"),
        lines=("L", "M"),
    )
    result = compare_paired_sources(
        effects,
        contexts,
        compute_pca=False,
        min_shared_genes=4,
        min_responding_genes=2,
        min_targets_for_decision=1,
    )
    null = result["null_context_metrics"]
    assert null.loc[null.view.eq("all"), "n_valid_null"].eq(0).all()
    assert null.loc[null.view.eq("responding"), "n_valid_null"].eq(2).all()


def test_refactored_engine_matches_deliberately_updated_fingerprint():
    text = Path(portable.__file__).read_text(encoding="utf-8")
    core = text.split(
        "# BEGIN AUDIT ENGINE. Deliberately refactored from the fingerprinted extraction.\n", 1
    )[1].split("\n# END AUDIT ENGINE.", 1)[0].lstrip("\n")
    assert hashlib.sha256(core.encode()).hexdigest() == "6c6aef45008b0d999f2241a1c81b774001304777f41104f5e4a525faa5b29e07"


def test_offline_demo_has_both_tiers_and_explicit_missing_features():
    effects, contexts = portable.make_demo_inputs()
    repeated, repeated_contexts = portable.make_demo_inputs()
    pd.testing.assert_frame_equal(effects, repeated)
    pd.testing.assert_frame_equal(contexts, repeated_contexts)
    available = paired_source_availability(effects, contexts)
    assert len(effects) == 72
    assert len(available["delta_columns"]) == 96
    assert available["tier_totals"].n_context_pairs.tolist() == [24, 48]
    assert effects.query("source == 'study_c'").delta_G095.isna().all()


@pytest.mark.parametrize(
    "function,args,kwargs",
    [
        (portable.fit_training_reference, (pd.DataFrame(),), dict(gene_names=[], method="double_centered")),
        (portable.first_svd_residuals, (np.zeros((2, 2)),), dict(missing_policy="reject")),
        (portable.noise_corrected_cosine, (np.ones(2),) * 4, dict(assumptions={})),
        (portable.independent_split_magnitude_structure, (np.zeros((2, 2)),) * 2,
         dict(split_metadata={})),
        (portable.evaluate_de_frequency_baseline, (pd.DataFrame(), pd.DataFrame()),
         dict(measured_gene_masks={})),
        (portable.bootstrap_concordance_uncertainty, ({},),
         dict(resampling_unit="sample", seed=1, n_resamples=10)),
        (portable.mask_direct_target_outcomes, (pd.DataFrame(),),
         dict(signature_to_target={}, policy="exclude")),
    ],
)
def test_unimplemented_methods_fail_explicitly(function, args, kwargs):
    with pytest.raises(NotImplementedError):
        function(*args, **kwargs)


@pytest.mark.slow
@needs_pyarrow
def test_engine_runs_after_copy_to_unrelated_directory_without_project_imports(tmp_path):
    script = tmp_path / "perturb_audit_engine.py"
    shutil.copyfile(portable.__file__, script)
    output = tmp_path / "demo_report"
    isolated_code = """
import runpy
import sys

module = runpy.run_path(sys.argv[1])
effects, contexts = module["make_demo_inputs"]()
report = module["compare_paired_sources"](effects, contexts, compute_pca=False)
module["save_paired_source_report"](report, sys.argv[2])
"""
    completed = subprocess.run(
        [sys.executable, "-I", "-c", isolated_code, str(script), str(output)],
        cwd=tmp_path, capture_output=True, text=True, timeout=120,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert (output / "pair_metrics.parquet").exists()
    assert (output / "centering_null_context_metrics.parquet").exists()
    assert (output / "summary.txt").exists()
    reliability = pd.read_parquet(output / "target_reproducibility.parquet")
    assert reliability.fitting_weight_hint.isna().all()


def test_cli_refuses_to_overwrite_existing_output(audit, tmp_path):
    (tmp_path / "existing.txt").write_text("preserve me", encoding="utf-8")
    with pytest.raises(SystemExit) as exc:
        audit.main(["--demo", "--output", str(tmp_path)])
    assert exc.value.code == 2
    assert (tmp_path / "existing.txt").read_text(encoding="utf-8") == "preserve me"
