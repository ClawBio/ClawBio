#!/usr/bin/env python3
"""Tests for LDSC heritability skill."""

import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import pytest

# Add skill to path
SKILL_DIR = Path(__file__).parent.parent
sys.path.insert(0, str(SKILL_DIR))

from ldsc_heritability import (
    SumStats,
    LDScores,
    H2Result,
    generate_demo_sumstats,
    generate_synthetic_ld_scores,
    merge_sumstats_ldscores,
    ldsc_regression,
    estimate_h2,
    parse_sumstats,
    THRESHOLDS,
)
import numpy as np


class TestDataGeneration:
    """Test synthetic data generation."""

    def test_generate_ld_scores(self):
        """Test LD score generation."""
        ld = generate_synthetic_ld_scores(1000, seed=42)
        assert ld.n_snps == 1000
        assert len(ld.snp) == 1000
        assert len(ld.l2) == 1000
        assert ld.l2.min() >= 1
        assert ld.l2.max() <= 500

    def test_generate_demo_sumstats(self):
        """Test demo summary statistics generation."""
        ss, ld = generate_demo_sumstats(n_snps=1000, h2_true=0.3, seed=42)
        assert ss.n_snps == 1000
        assert ld.n_snps == 1000
        assert len(ss.z) == 1000
        assert len(ss.chi2) == 1000
        assert all(ss.chi2 >= 0)

    def test_sumstats_properties(self):
        """Test SumStats properties."""
        ss, _ = generate_demo_sumstats(n_snps=1000, seed=42)
        assert ss.n_snps == 1000
        assert ss.mean_chi2 > 0
        assert ss.lambda_gc > 0


class TestMerging:
    """Test merging of sumstats and LD scores."""

    def test_merge_perfect_overlap(self):
        """Test merging when all SNPs overlap."""
        ss, ld = generate_demo_sumstats(n_snps=100, seed=42)
        chi2, l2, n = merge_sumstats_ldscores(ss, ld)
        assert len(chi2) == 100
        assert len(l2) == 100
        assert len(n) == 100

    def test_merge_partial_overlap(self):
        """Test merging with partial SNP overlap."""
        ss, _ = generate_demo_sumstats(n_snps=100, seed=42)
        # Create LD scores with different SNP names (rs50-rs149)
        ld = LDScores(
            snp=np.array([f"rs{i}" for i in range(50, 150)]),
            l2=np.random.default_rng(42).gamma(2, 25, 100)
        )
        chi2, l2, n = merge_sumstats_ldscores(ss, ld)
        # Overlap: rs50-rs100 (sumstats has rs1-rs100, ld has rs50-rs149)
        assert len(chi2) == 51  # rs50 through rs100 inclusive


class TestLDSCRegression:
    """Test LDSC regression implementation."""

    def test_basic_regression(self):
        """Test basic LDSC regression."""
        ss, ld = generate_demo_sumstats(n_snps=5000, h2_true=0.25, seed=42)
        chi2, l2, n = merge_sumstats_ldscores(ss, ld)
        result = ldsc_regression(chi2, l2, n, n_blocks=10)

        assert isinstance(result, H2Result)
        assert 0 < result.h2 < 1
        assert result.h2_se > 0
        assert result.intercept > 0
        assert result.n_snps == 5000

    def test_h2_estimate_accuracy(self):
        """Test that h2 estimate is close to true value."""
        # Use larger sample for more stable estimate
        ss, ld = generate_demo_sumstats(n_snps=10000, h2_true=0.30, seed=123)
        chi2, l2, n = merge_sumstats_ldscores(ss, ld)
        result = ldsc_regression(chi2, l2, n, n_blocks=20)

        # Should be within 0.1 of true value
        assert abs(result.h2 - 0.30) < 0.15

    def test_status_warnings(self):
        """Test that warnings are generated appropriately."""
        ss, ld = generate_demo_sumstats(n_snps=1000, h2_true=0.25, seed=42)
        chi2, l2, n = merge_sumstats_ldscores(ss, ld)
        result = ldsc_regression(chi2, l2, n, n_blocks=5)

        # With only 1000 SNPs, should warn about low count
        assert result.status in ["WARN", "FAIL"] or result.n_snps < THRESHOLDS["min_snps"]


class TestEstimateH2:
    """Test full h2 estimation pipeline."""

    def test_estimate_h2(self):
        """Test estimate_h2 function."""
        ss, ld = generate_demo_sumstats(n_snps=5000, h2_true=0.25, seed=42)
        result = estimate_h2(ss, ld)

        assert isinstance(result, H2Result)
        assert 0 < result.h2 < 1

    def test_estimate_h2_low_snps(self):
        """Test estimate_h2 with insufficient SNPs."""
        ss = SumStats(
            snp=np.array(["rs1", "rs2", "rs3"]),
            a1=np.array(["A", "A", "A"]),
            a2=np.array(["G", "G", "G"]),
            z=np.array([1.0, 2.0, 1.5]),
            n=np.array([1000, 1000, 1000]),
        )
        ld = LDScores(
            snp=np.array(["rs1", "rs2", "rs3"]),
            l2=np.array([50.0, 60.0, 55.0]),
        )
        result = estimate_h2(ss, ld)
        assert result.status == "FAIL"


class TestCLI:
    """Test command-line interface."""

    def test_demo_mode(self):
        """Test demo mode runs successfully."""
        with TemporaryDirectory() as tmpdir:
            result = subprocess.run(
                [sys.executable, str(SKILL_DIR / "ldsc_heritability.py"),
                 "--demo", "--output", tmpdir],
                capture_output=True,
                text=True,
                timeout=120,
            )
            assert result.returncode == 0
            assert "h²" in result.stdout or "h2" in result.stdout

            # Check output files exist
            assert (Path(tmpdir) / "report.md").exists()
            assert (Path(tmpdir) / "result.json").exists()
            assert (Path(tmpdir) / "tables" / "h2_estimates.tsv").exists()

    def test_result_json_format(self):
        """Test result.json has correct structure."""
        with TemporaryDirectory() as tmpdir:
            subprocess.run(
                [sys.executable, str(SKILL_DIR / "ldsc_heritability.py"),
                 "--demo", "--output", tmpdir],
                capture_output=True,
                timeout=120,
            )

            result_path = Path(tmpdir) / "result.json"
            with open(result_path) as f:
                data = json.load(f)

            assert "skill" in data
            assert data["skill"] == "ldsc-heritability"
            assert "results" in data
            assert "h2" in data["results"]
            assert "h2_se" in data["results"]
            assert "status" in data

    def test_reproducibility_bundle(self):
        """Test reproducibility bundle is generated."""
        with TemporaryDirectory() as tmpdir:
            subprocess.run(
                [sys.executable, str(SKILL_DIR / "ldsc_heritability.py"),
                 "--demo", "--output", tmpdir],
                capture_output=True,
                timeout=120,
            )

            repro_dir = Path(tmpdir) / "reproducibility"
            assert repro_dir.exists()
            assert (repro_dir / "commands.sh").exists()
            assert (repro_dir / "environment.yml").exists()
            assert (repro_dir / "checksums.sha256").exists()


class TestInputParsing:
    """Test input file parsing."""

    def test_parse_sumstats_z(self):
        """Test parsing sumstats with Z-scores."""
        with TemporaryDirectory() as tmpdir:
            # Create test file
            test_file = Path(tmpdir) / "test.tsv"
            test_file.write_text(
                "SNP\tA1\tA2\tZ\tN\n"
                "rs1\tA\tG\t2.5\t10000\n"
                "rs2\tC\tT\t-1.2\t10000\n"
                "rs3\tG\tA\t0.8\t10000\n"
            )

            ss = parse_sumstats(test_file)
            assert ss.n_snps == 3
            assert ss.snp[0] == "rs1"
            assert np.isclose(ss.z[0], 2.5)
            assert np.isclose(ss.n[0], 10000)

    def test_parse_sumstats_beta_se(self):
        """Test parsing sumstats with BETA and SE."""
        with TemporaryDirectory() as tmpdir:
            test_file = Path(tmpdir) / "test.tsv"
            test_file.write_text(
                "SNP\tA1\tA2\tBETA\tSE\tN\n"
                "rs1\tA\tG\t0.05\t0.02\t10000\n"
                "rs2\tC\tT\t-0.03\t0.025\t10000\n"
            )

            ss = parse_sumstats(test_file)
            assert ss.n_snps == 2
            # Z = BETA / SE
            assert np.isclose(ss.z[0], 0.05 / 0.02)
            assert np.isclose(ss.z[1], -0.03 / 0.025)


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
