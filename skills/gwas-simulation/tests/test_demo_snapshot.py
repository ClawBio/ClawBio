"""Pins the demo's report, result and tables inside a ClawBio checkout (skipped standalone).

Only the user-facing summaries are pinned, rounded to 6 significant digits, and the
package versions in result.json are left out, so an upgrade or a BLAS difference in
the last digits does not fail CI while a real change in a demo number does.
"""
import json

import pytest

pytest.importorskip("clawbio.common.demo_runner")
pytest.importorskip("inline_snapshot")
from clawbio.common import demo_runner  # noqa: E402
from inline_snapshot import snapshot  # noqa: E402


def pinned(outputs):
    kept = {path: text for path, text in outputs.items()
            if path == "report.md" or path.startswith("tables/")}
    result = json.loads(outputs["result.json"])
    result.pop("software")
    kept["result.json"] = json.dumps(result, indent=1, sort_keys=True)
    return kept


@pytest.mark.slow
@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    outputs = demo_runner.demo_outputs("gwas-simulation", tmp_path, float_digits=6)
    assert pinned(outputs) == snapshot({'report.md': """\
# GWAS Simulation Report

**Input**: `demo` (144 samples, 3,200 variants)  \n\
**Seed**: 41723 · **Config**: `config.yaml` · **Skill version**: 0.2.0

Both cohorts are simulations derived from one source dataset. They are not independent replication, and every phenotype and covariate is synthetic.

## Summary

- QC kept 144 samples; 0 related samples were removed. Cohorts A and B hold 72 and 72 people with 0 overlap and 3,200 variants each.
- Null trait, share of tests with p ≤ 0.05 (expected 0.05): cohort_A 0.0512, cohort_B 0.0453.
- Truth audit passed. 12 of 12 planted errors were detected.
- ⚠️ The smaller cohort has 72 people (under 1,000). Genome-wide recovery is expected to be near zero, so this run mainly checks calibration and data handling.

## Simulated models

| Model | Target h² | Realized h² | h² after covariates |
|---|---|---|---|
| null | 0 | 0 | 0 |
| oligogenic | 0.4 | 0.4 | 0.351 |
| polygenic | 0.4 | 0.4 | 0.361 |
| binary | 0.4 | 0.4 | 0.34 |

## Cohort GWAS and truth audit

| Cohort | Trait | Variants tested | Causal | Causal hits | Hits incl. LD proxies | Direction concordance | 95% CI coverage |
|---|---|---|---|---|---|---|---|
| cohort_A | binary_population | 3200 | 8 | 0 | 0 | 1 | — |
| cohort_A | binary_balanced | 3197 | 8 | 0 | 0 | 0.875 | — |
| cohort_A | binary_imbalanced | 3200 | 8 | 0 | 0 | 0.875 | — |
| cohort_A | null | 3200 | 0 | 0 | 0 | — | — |
| cohort_A | oligogenic | 3200 | 8 | 0 | 0 | 0.875 | 1 |
| cohort_A | polygenic | 3200 | 200 | 0 | 0 | 0.69 | 0.96 |
| cohort_B | binary_population | 3200 | 8 | 0 | 0 | 0.875 | — |
| cohort_B | binary_balanced | 3200 | 8 | 0 | 0 | 0.875 | — |
| cohort_B | binary_imbalanced | 3198 | 8 | 0 | 0 | 0.75 | — |
| cohort_B | null | 3200 | 0 | 0 | 0 | — | — |
| cohort_B | oligogenic | 3200 | 8 | 0 | 0 | 0.875 | 1 |
| cohort_B | polygenic | 3200 | 200 | 0 | 0 | 0.555 | 0.95 |

## Calibration

| Cohort | Trait | λGC | Hits p ≤ 5e-8 | Binary model | Held-out type I at 0.05 | Screen passed |
|---|---|---|---|---|---|---|
| cohort_A | binary_population | 1.09 | 0 | ridge_2 | 0.0473 | yes |
| cohort_A | binary_balanced | 0.981 | 0 | reduced_8 | 0.0494 | yes |
| cohort_A | binary_imbalanced | 1.02 | 0 | reduced_8 | 0.0484 | yes |
| cohort_A | null | 0.996 | 0 | — | — | — |
| cohort_A | oligogenic | 1.07 | 0 | — | — | — |
| cohort_A | polygenic | 1.06 | 0 | — | — | — |
| cohort_B | binary_population | 1.04 | 0 | reduced_8 | 0.0558 | yes |
| cohort_B | binary_balanced | 0.964 | 0 | reduced_8 | 0.0469 | yes |
| cohort_B | binary_imbalanced | 1.05 | 0 | reduced_8 | 0.0491 | yes |
| cohort_B | null | 0.976 | 0 | — | — | — |
| cohort_B | oligogenic | 0.973 | 0 | — | — | — |
| cohort_B | polygenic | 1.03 | 0 | — | — | — |

## Repeated reference benchmark

Mean over the configured replicate draws on the benchmark panel.

| Scenario | Direct power | Power with proxies | Expected power | Type I error | λGC |
|---|---|---|---|---|---|
| binary_balanced | 0 | 0 | — | — | 1.26 |
| binary_imbalanced | 0 | 0 | — | — | 1.29 |
| binary_population | 0 | 0 | — | — | 1.17 |
| null | — | — | — | 0.0485 | 1 |
| oligogenic | 0.0417 | 0.0417 | 0.113 | — | 1.01 |
| polygenic | 0 | 0 | 4.35e-05 | — | 0.998 |

## Planted error detection

| Planted error | Detected |
|---|---|
| missing_genotypes | yes |
| missing_phenotypes | yes |
| missing_covariates | yes |
| duplicate_samples | yes |
| duplicate_variants | yes |
| phenotype_outliers | yes |
| case_control_imbalance | yes |
| allele_orientation | yes |
| cohort_overlap | yes |
| population_stratification | yes |
| covariate_confounding | yes |
| batch_effects | yes |

## Files

- `figures/`: QQ and Manhattan plots per cohort and trait
- `tables/truth_audit.tsv`, `tables/benchmark_aggregate.tsv`
- `simulation/`: cohort genotypes, phenotypes, covariates, manifest, error fixtures; `simulation/truth/` holds the answer key and is for scoring only
- `full_gwas/`: per-variant summaries and the HTML plot index
- `reproducibility/`: `commands.sh`, `environment.yml`, `checksums.sha256`

*ClawBio is a research tool. Not a medical device.*
""", 'tables/benchmark_aggregate.tsv': """\
	mean	mean	mean	mean	mean	mean	mean	mean	mean	mean	mean	mean	mean	mean	mean	mean	mean	mean	mcse	mcse	mcse	mcse	mcse	mcse	mcse	mcse	mcse	mcse	mcse	mcse	mcse	mcse	mcse	mcse	mcse	mcse	runs	runs	runs	runs	runs	runs	runs	runs	runs	runs	runs	runs	runs	runs	runs	runs	runs	runs
	tested	invalid_summary_rows	direct_power	power_with_proxies	expected_power_approx	proxy_hits	discoveries	tag_based_false_discovery_proportion	type_i_error	exact_null_tests	lambda_gc	structural_beta_rmse	marginal_beta_rmse	effect_direction	marginal_ci_coverage	structural_ci_coverage	cases	controls	tested	invalid_summary_rows	direct_power	power_with_proxies	expected_power_approx	proxy_hits	discoveries	tag_based_false_discovery_proportion	type_i_error	exact_null_tests	lambda_gc	structural_beta_rmse	marginal_beta_rmse	effect_direction	marginal_ci_coverage	structural_ci_coverage	cases	controls	tested	invalid_summary_rows	direct_power	power_with_proxies	expected_power_approx	proxy_hits	discoveries	tag_based_false_discovery_proportion	type_i_error	exact_null_tests	lambda_gc	structural_beta_rmse	marginal_beta_rmse	effect_direction	marginal_ci_coverage	structural_ci_coverage	cases	controls
scenario																																																						
binary_balanced	3200.0	0.0	0.0	0.0	NA	0.0	0.0	0.0	NA	NA	1.26086	NA	NA	0.75	NA	NA	52.0	52.0	0.0	0.0	0.0	0.0	NA	0.0	0.0	0.0	NA	NA	0.0226513	NA	NA	0.0721688	NA	NA	2.64575	2.64575	3	3	3	3	0	3	3	3	0	0	3	0	0	3	0	0	3	3
binary_imbalanced	3200.0	0.0	0.0	0.0	NA	0.0	0.0	0.0	NA	NA	1.28525	NA	NA	0.75	NA	NA	30.6667	92.0	0.0	0.0	0.0	0.0	NA	0.0	0.0	0.0	NA	NA	0.0220635	NA	NA	0.0721688	NA	NA	0.881917	2.64575	3	3	3	3	0	3	3	3	0	0	3	0	0	3	0	0	3	3
binary_population	3200.0	0.0	0.0	0.0	NA	0.0	0.0	0.0	NA	NA	1.16828	NA	NA	0.75	NA	NA	52.0	92.0	0.0	0.0	0.0	0.0	NA	0.0	0.0	0.0	NA	NA	0.0114587	NA	NA	0.0721688	NA	NA	2.64575	2.64575	3	3	3	3	0	3	3	3	0	0	3	0	0	3	0	0	3	3
null	3200.0	0.0	NA	NA	NA	0.0	0.0	0.0	0.0485417	3200.0	1.00426	NA	NA	NA	0.951458	NA	NA	NA	0.0	0.0	NA	NA	NA	0.0	0.0	0.0	0.00126724	0.0	0.00305085	NA	NA	NA	0.00126724	NA	NA	NA	3	3	0	0	0	3	3	3	3	3	3	0	0	0	3	0	0	0
oligogenic	3200.0	0.0	0.0416667	0.0416667	0.113428	0.0	0.333333	0.0	NA	0.0	1.00937	0.828104	0.658625	0.833333	0.986875	1.0	NA	NA	0.0	0.0	0.0416667	0.0416667	NA	0.0	0.333333	0.0	NA	0.0	0.0201586	0.104088	0.0550586	0.0416667	0.0020492	0.0	NA	NA	3	3	3	3	1	3	3	3	0	3	3	3	3	3	3	3	0	0
polygenic	3200.0	0.0	0.0	0.0	4.34831e-05	0.0	0.0	0.0	NA	0.0	0.997574	0.879071	0.705973	0.66	0.990833	0.965	NA	NA	0.0	0.0	0.0	0.0	1.24349e-05	0.0	0.0	0.0	NA	0.0	0.0231691	0.0409145	0.0161579	0.01	0.00182515	0.00866025	NA	NA	3	3	3	3	3	3	3	3	0	3	3	3	3	3	3	3	0	0
""", 'tables/truth_audit.tsv': """\
cohort	trait	tested	causal_total	causal_passing_qc	causal_hits	causal_hits_including_ld_proxies	causal_direction_concordance	null_p_le_0.05	structural_beta_rmse	structural_ci_coverage
cohort_A	binary_population	3200	8	8	0	0	1.0	NA	NA	NA
cohort_A	binary_balanced	3197	8	8	0	0	0.875	NA	NA	NA
cohort_A	binary_imbalanced	3200	8	8	0	0	0.875	NA	NA	NA
cohort_A	null	3200	0	0	0	0	NA	0.05125	NA	NA
cohort_A	oligogenic	3200	8	8	0	0	0.875	NA	1.00122	1.0
cohort_A	polygenic	3200	200	200	0	0	0.69	NA	1.27788	0.96
cohort_B	binary_population	3200	8	8	0	0	0.875	NA	NA	NA
cohort_B	binary_balanced	3200	8	8	0	0	0.875	NA	NA	NA
cohort_B	binary_imbalanced	3198	8	8	0	0	0.75	NA	NA	NA
cohort_B	null	3200	0	0	0	0	NA	0.0453125	NA	NA
cohort_B	oligogenic	3200	8	8	0	0	0.875	NA	0.859339	1.0
cohort_B	polygenic	3200	200	200	0	0	0.555	NA	1.50992	0.95
""", 'result.json': """\
{
 "association": [
  {
   "calibration_screen_pass": true,
   "cohort": "cohort_A",
   "genomewide_hits": 0,
   "holdout_type_i_at_0.05": 0.0473333,
   "lambda_gc": 1.09218,
   "qc_pass": 3200,
   "selected_model": "ridge_2",
   "trait": "binary_population"
  },
  {
   "calibration_screen_pass": true,
   "cohort": "cohort_A",
   "genomewide_hits": 0,
   "holdout_type_i_at_0.05": 0.049446,
   "lambda_gc": 0.981251,
   "qc_pass": 3197,
   "selected_model": "reduced_8",
   "trait": "binary_balanced"
  },
  {
   "calibration_screen_pass": true,
   "cohort": "cohort_A",
   "genomewide_hits": 0,
   "holdout_type_i_at_0.05": 0.0484,
   "lambda_gc": 1.02022,
   "qc_pass": 3200,
   "selected_model": "reduced_8",
   "trait": "binary_imbalanced"
  },
  {
   "calibration_screen_pass": null,
   "cohort": "cohort_A",
   "genomewide_hits": 0,
   "holdout_type_i_at_0.05": null,
   "lambda_gc": 0.996241,
   "qc_pass": 3200,
   "selected_model": null,
   "trait": "null"
  },
  {
   "calibration_screen_pass": null,
   "cohort": "cohort_A",
   "genomewide_hits": 0,
   "holdout_type_i_at_0.05": null,
   "lambda_gc": 1.06648,
   "qc_pass": 3200,
   "selected_model": null,
   "trait": "oligogenic"
  },
  {
   "calibration_screen_pass": null,
   "cohort": "cohort_A",
   "genomewide_hits": 0,
   "holdout_type_i_at_0.05": null,
   "lambda_gc": 1.06174,
   "qc_pass": 3200,
   "selected_model": null,
   "trait": "polygenic"
  },
  {
   "calibration_screen_pass": true,
   "cohort": "cohort_B",
   "genomewide_hits": 0,
   "holdout_type_i_at_0.05": 0.0557733,
   "lambda_gc": 1.04016,
   "qc_pass": 3200,
   "selected_model": "reduced_8",
   "trait": "binary_population"
  },
  {
   "calibration_screen_pass": true,
   "cohort": "cohort_B",
   "genomewide_hits": 0,
   "holdout_type_i_at_0.05": 0.0469067,
   "lambda_gc": 0.963882,
   "qc_pass": 3200,
   "selected_model": "reduced_8",
   "trait": "binary_balanced"
  },
  {
   "calibration_screen_pass": true,
   "cohort": "cohort_B",
   "genomewide_hits": 0,
   "holdout_type_i_at_0.05": 0.0490793,
   "lambda_gc": 1.05377,
   "qc_pass": 3198,
   "selected_model": "reduced_8",
   "trait": "binary_imbalanced"
  },
  {
   "calibration_screen_pass": null,
   "cohort": "cohort_B",
   "genomewide_hits": 0,
   "holdout_type_i_at_0.05": null,
   "lambda_gc": 0.976334,
   "qc_pass": 3200,
   "selected_model": null,
   "trait": "null"
  },
  {
   "calibration_screen_pass": null,
   "cohort": "cohort_B",
   "genomewide_hits": 0,
   "holdout_type_i_at_0.05": null,
   "lambda_gc": 0.972946,
   "qc_pass": 3200,
   "selected_model": null,
   "trait": "oligogenic"
  },
  {
   "calibration_screen_pass": null,
   "cohort": "cohort_B",
   "genomewide_hits": 0,
   "holdout_type_i_at_0.05": null,
   "lambda_gc": 1.02747,
   "qc_pass": 3200,
   "selected_model": null,
   "trait": "polygenic"
  }
 ],
 "audit": {
  "passed": true,
  "rows": [
   {
    "causal_direction_concordance": 1.0,
    "causal_hits": 0,
    "causal_hits_including_ld_proxies": 0,
    "causal_passing_qc": 8,
    "causal_total": 8,
    "cohort": "cohort_A",
    "null_p_le_0.05": null,
    "structural_beta_rmse": null,
    "structural_ci_coverage": null,
    "tested": 3200,
    "trait": "binary_population"
   },
   {
    "causal_direction_concordance": 0.875,
    "causal_hits": 0,
    "causal_hits_including_ld_proxies": 0,
    "causal_passing_qc": 8,
    "causal_total": 8,
    "cohort": "cohort_A",
    "null_p_le_0.05": null,
    "structural_beta_rmse": null,
    "structural_ci_coverage": null,
    "tested": 3197,
    "trait": "binary_balanced"
   },
   {
    "causal_direction_concordance": 0.875,
    "causal_hits": 0,
    "causal_hits_including_ld_proxies": 0,
    "causal_passing_qc": 8,
    "causal_total": 8,
    "cohort": "cohort_A",
    "null_p_le_0.05": null,
    "structural_beta_rmse": null,
    "structural_ci_coverage": null,
    "tested": 3200,
    "trait": "binary_imbalanced"
   },
   {
    "causal_direction_concordance": null,
    "causal_hits": 0,
    "causal_hits_including_ld_proxies": 0,
    "causal_passing_qc": 0,
    "causal_total": 0,
    "cohort": "cohort_A",
    "null_p_le_0.05": 0.05125,
    "structural_beta_rmse": null,
    "structural_ci_coverage": null,
    "tested": 3200,
    "trait": "null"
   },
   {
    "causal_direction_concordance": 0.875,
    "causal_hits": 0,
    "causal_hits_including_ld_proxies": 0,
    "causal_passing_qc": 8,
    "causal_total": 8,
    "cohort": "cohort_A",
    "null_p_le_0.05": null,
    "structural_beta_rmse": 1.00122,
    "structural_ci_coverage": 1.0,
    "tested": 3200,
    "trait": "oligogenic"
   },
   {
    "causal_direction_concordance": 0.69,
    "causal_hits": 0,
    "causal_hits_including_ld_proxies": 0,
    "causal_passing_qc": 200,
    "causal_total": 200,
    "cohort": "cohort_A",
    "null_p_le_0.05": null,
    "structural_beta_rmse": 1.27788,
    "structural_ci_coverage": 0.96,
    "tested": 3200,
    "trait": "polygenic"
   },
   {
    "causal_direction_concordance": 0.875,
    "causal_hits": 0,
    "causal_hits_including_ld_proxies": 0,
    "causal_passing_qc": 8,
    "causal_total": 8,
    "cohort": "cohort_B",
    "null_p_le_0.05": null,
    "structural_beta_rmse": null,
    "structural_ci_coverage": null,
    "tested": 3200,
    "trait": "binary_population"
   },
   {
    "causal_direction_concordance": 0.875,
    "causal_hits": 0,
    "causal_hits_including_ld_proxies": 0,
    "causal_passing_qc": 8,
    "causal_total": 8,
    "cohort": "cohort_B",
    "null_p_le_0.05": null,
    "structural_beta_rmse": null,
    "structural_ci_coverage": null,
    "tested": 3200,
    "trait": "binary_balanced"
   },
   {
    "causal_direction_concordance": 0.75,
    "causal_hits": 0,
    "causal_hits_including_ld_proxies": 0,
    "causal_passing_qc": 8,
    "causal_total": 8,
    "cohort": "cohort_B",
    "null_p_le_0.05": null,
    "structural_beta_rmse": null,
    "structural_ci_coverage": null,
    "tested": 3198,
    "trait": "binary_imbalanced"
   },
   {
    "causal_direction_concordance": null,
    "causal_hits": 0,
    "causal_hits_including_ld_proxies": 0,
    "causal_passing_qc": 0,
    "causal_total": 0,
    "cohort": "cohort_B",
    "null_p_le_0.05": 0.0453125,
    "structural_beta_rmse": null,
    "structural_ci_coverage": null,
    "tested": 3200,
    "trait": "null"
   },
   {
    "causal_direction_concordance": 0.875,
    "causal_hits": 0,
    "causal_hits_including_ld_proxies": 0,
    "causal_passing_qc": 8,
    "causal_total": 8,
    "cohort": "cohort_B",
    "null_p_le_0.05": null,
    "structural_beta_rmse": 0.859339,
    "structural_ci_coverage": 1.0,
    "tested": 3200,
    "trait": "oligogenic"
   },
   {
    "causal_direction_concordance": 0.555,
    "causal_hits": 0,
    "causal_hits_including_ld_proxies": 0,
    "causal_passing_qc": 200,
    "causal_total": 200,
    "cohort": "cohort_B",
    "null_p_le_0.05": null,
    "structural_beta_rmse": 1.50992,
    "structural_ci_coverage": 0.95,
    "tested": 3200,
    "trait": "polygenic"
   }
  ]
 },
 "benchmark": {
  "binary_balanced": {
   "direct_power": 0.0,
   "expected_power_approx": null,
   "lambda_gc": 1.26086,
   "power_with_proxies": 0.0,
   "type_i_error": null
  },
  "binary_imbalanced": {
   "direct_power": 0.0,
   "expected_power_approx": null,
   "lambda_gc": 1.28525,
   "power_with_proxies": 0.0,
   "type_i_error": null
  },
  "binary_population": {
   "direct_power": 0.0,
   "expected_power_approx": null,
   "lambda_gc": 1.16828,
   "power_with_proxies": 0.0,
   "type_i_error": null
  },
  "null": {
   "direct_power": null,
   "expected_power_approx": null,
   "lambda_gc": 1.00426,
   "power_with_proxies": null,
   "type_i_error": 0.0485417
  },
  "oligogenic": {
   "direct_power": 0.0416667,
   "expected_power_approx": 0.113428,
   "lambda_gc": 1.00937,
   "power_with_proxies": 0.0416667,
   "type_i_error": null
  },
  "polygenic": {
   "direct_power": 0.0,
   "expected_power_approx": 4.34831e-05,
   "lambda_gc": 0.997574,
   "power_with_proxies": 0.0,
   "type_i_error": null
  }
 },
 "cohorts": {
  "derived_from_one_source": true,
  "participant_overlap": 0,
  "sizes": {
   "A": 72,
   "B": 72
  }
 },
 "config": "config.yaml",
 "error_diagnostics": {
  "detected": {
   "allele_orientation": true,
   "batch_effects": true,
   "case_control_imbalance": true,
   "cohort_overlap": true,
   "covariate_confounding": true,
   "duplicate_samples": true,
   "duplicate_variants": true,
   "missing_covariates": true,
   "missing_genotypes": true,
   "missing_phenotypes": true,
   "phenotype_outliers": true,
   "population_stratification": true
  },
  "values": {
   "allele_orientation": 1,
   "batch_effects": 5.12041e-35,
   "case_control_imbalance": true,
   "cohort_overlap": 1,
   "confounding_age_pc1_p": 3.88848e-31,
   "confounding_age_pc1_spearman_r": 0.783478,
   "covariate_confounding": 1.99908e-28,
   "duplicate_samples": 1,
   "duplicate_variants": 1,
   "missing_covariates": 1,
   "missing_genotypes": 28,
   "missing_phenotypes": 1,
   "phenotype_outliers": 1,
   "population_stratification": 1.8496e-40
  }
 },
 "input": {
  "name": "demo",
  "samples": 144,
  "sha256": {
   "bed": "4c74b6740280306db9894130e4aa3e238ac31cb746199a9a9bfbb56c21760e24",
   "bim": "f6430d2d98c3f2e494db6859022558eeeeafa8fa364a4e1f35b973964b13e964",
   "fam": "65b523b60690de8c221a91be6cae903c1403544aac21eb20d7bb22179b653727"
  },
  "variants": 3200
 },
 "models": {
  "binary": {
   "h2_after_covariate_projection": 0.340168,
   "realized_model_h2": 0.4,
   "target_h2": 0.4
  },
  "null": {
   "h2_after_covariate_projection": 0.0,
   "realized_model_h2": 0.0,
   "target_h2": 0
  },
  "oligogenic": {
   "h2_after_covariate_projection": 0.351312,
   "realized_model_h2": 0.4,
   "target_h2": 0.4
  },
  "polygenic": {
   "h2_after_covariate_projection": 0.36062,
   "realized_model_h2": 0.4,
   "target_h2": 0.4
  }
 },
 "qc": {
  "cohort_variants": 3200,
  "flagged_related_pairs": 0,
  "pca_variants": 3195,
  "related_samples_removed": 0,
  "sample_qc_retained": 144
 },
 "seed": 41723,
 "skill": "gwas-simulation",
 "version": "0.2.0",
 "warnings": [
  "The smaller cohort has 72 people (under 1,000). Genome-wide recovery is expected to be near zero, so this run mainly checks calibration and data handling."
 ]
}\
"""})
