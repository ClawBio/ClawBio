import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from gwas_sim_association import logistic_score
from gwas_sim_refine import RidgeScore, hwe_exact


class RefinementTests(unittest.TestCase):
    def test_hwe_exact_is_conditional_and_allele_symmetric(self):
        calls = np.array([[0, 0, 0, 0, 0, 2, 2, 2, 2, 2],
                          [1, 1, 1, 1, 0, 0, 0, 2, 2, 2]])
        p = hwe_exact(calls)
        self.assertAlmostEqual(p[0], 0.0013639611)
        self.assertAlmostEqual(p[1], (184756 - 80640) / 184756)
        np.testing.assert_allclose(p, hwe_exact(2 - calls))
        self.assertTrue(np.isnan(hwe_exact(calls[:, :9])).all())

    def test_ridge_score_preserves_direction_under_separation(self):
        status = np.repeat([1, 2], 20)
        cov = np.column_stack([status, np.tile([-1, 1], 20)])
        rng = np.random.default_rng(21)
        g = rng.integers(0, 3, size=(20, len(status)))
        with self.assertRaises(ValueError):
            logistic_score(g, status, cov)
        model = RidgeScore(status, cov, 2)
        z, p = model.scan(g)
        flipped, flipped_p = model.scan(2 - g)
        self.assertTrue(np.isfinite(z).all())
        np.testing.assert_allclose(z, -flipped, atol=1e-6)
        np.testing.assert_allclose(p, flipped_p, atol=1e-6)
        np.testing.assert_allclose(p, 2 * norm.sf(abs(z)))


if __name__ == "__main__":
    unittest.main()
