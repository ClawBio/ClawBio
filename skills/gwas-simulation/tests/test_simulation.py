import tempfile
import unittest
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from gwas_sim_association import linear, summary_qc
from gwas_sim_genotypes import Bed, MAGIC, encode, king
from gwas_sim_models import binary_phenotypes, covariates, effects, select_causal, simulate


class SimulationTests(unittest.TestCase):
    def test_bed_preserves_a1_dosage_missingness_and_padding(self):
        calls = np.array([[2, 1, 0, -1, 2], [0, -1, 2, 0, 1]], dtype=np.int8)
        with tempfile.TemporaryDirectory() as directory:
            prefix = Path(directory) / "toy"
            prefix.with_suffix(".bim").write_text("1 a 0 100 A C\n1 b 0 200 G T\n")
            prefix.with_suffix(".fam").write_text("".join(f"f {i} 0 0 1 -9\n" for i in range(5)))
            with prefix.with_suffix(".bed").open("wb") as handle:
                handle.write(MAGIC)
                encode(calls, handle)
            self.assertEqual(prefix.with_suffix(".bed").read_bytes()[3], 120)
            np.testing.assert_array_equal(Bed(prefix).read(slice(None)), calls)

    def test_king_detects_duplicates_with_pairwise_missingness(self):
        calls = np.array([[1, 1, 1], [0, 0, 2], [2, 2, 0], [1, 1, -1]])
        estimates = king(calls)
        self.assertAlmostEqual(estimates[0, 1], 0.5)
        self.assertLess(estimates[0, 2], 0)

    def test_causal_selection_avoids_identical_variants(self):
        dosages = np.array([[0, 0, 2, 2], [0, 0, 2, 2], [0, 2, 0, 2]])
        indices = select_causal(dosages, 2, 0.2, np.random.default_rng(1))
        self.assertIn(2, indices)
        self.assertEqual(len(set(indices) & {0, 1}), 1)

    def test_effect_scaling_and_cohort_sharing(self):
        rng = np.random.default_rng(5)
        g = rng.binomial(2, 0.4, (8, 100))
        settings = {"residual_variance": 25, "effect_distribution": "normal", "heterogeneity_sd": 0}
        beta, cohorts, score, target = effects(g, 8, 0.4, settings, np.repeat(["A", "B"], 50), rng)
        np.testing.assert_allclose(cohorts[0], cohorts[1])
        np.testing.assert_allclose(score, g.T @ beta)
        self.assertAlmostEqual(np.var(score), target)

    def test_binary_ascertainment(self):
        settings = {"prevalence": 0.2, "imbalance_case_fraction": 0.25}
        values, threshold, _ = binary_phenotypes(np.zeros(1000), 1, settings, np.random.default_rng(5))
        self.assertAlmostEqual(threshold, 0.841621, places=5)
        self.assertEqual(sum(values["balanced"] == 1), sum(values["balanced"] == 2))
        observed = values["imbalanced"][values["imbalanced"] != -9]
        self.assertAlmostEqual((observed == 2).mean(), 0.25, places=2)

    def test_same_seed_matches_and_different_seed_changes_model(self):
        cfg = yaml.safe_load((ROOT / "simulation_config.yaml").read_text())
        cfg["quantitative"]["polygenic"]["causal_count"] = 12
        rng = np.random.default_rng(5)
        n = 100
        fam = pd.DataFrame({"FID": ["f"] * n, "IID": list(map(str, range(n))), "sex": ["1", "0"] * 50})
        cov = covariates(fam, rng.normal(size=(n, 10)), np.repeat(["A", "B"], 50), cfg["covariates"], rng)
        self.assertTrue((cov.sex[::2] == 1).all())
        self.assertTrue((cov.sex_source[1::2] == "simulated").all())
        pool = rng.binomial(2, 0.4, (80, n))
        first = simulate(pool, cov, cfg, 42)
        repeat = simulate(pool, cov, cfg, 42)
        different = simulate(pool, cov, cfg, 43)
        for label in first[0]:
            np.testing.assert_array_equal(first[0][label], repeat[0][label])
            self.assertFalse(np.array_equal(first[0][label], different[0][label]))

    def test_linear_recovers_effect_and_flags_unusable_tests(self):
        rng = np.random.default_rng(2)
        g = rng.binomial(2, 0.3, 1000)
        x = rng.normal(size=(1000, 2))
        y = 10 + 2 * g + 2 * x[:, 0] + rng.normal(size=len(g))
        beta, se, p, _, _ = linear(np.vstack([g, np.ones(len(g))]), y, x)
        self.assertAlmostEqual(beta[0], 2, delta=0.15)
        self.assertLess(p[0], 5e-8)
        np.testing.assert_array_equal(summary_qc(p, beta, se), [False, True])


if __name__ == "__main__":
    unittest.main()
