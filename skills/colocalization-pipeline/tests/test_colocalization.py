#!/usr/bin/env python3
"""Tests for colocalization pipeline skill."""

import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import pytest
import numpy as np

# Add skill to path
SKILL_DIR = Path(__file__).parent.parent
sys.path.insert(0, str(SKILL_DIR))

from colocalization import (
    SumStats,
    ColocResult,
    compute_abf,
    coloc_abf,
    generate_demo_data,
    parse_sumstats,
    _logsumexp,
)


class TestABFComputation:
    """Test Approximate Bayes Factor computation."""

    def test_compute_abf_basic(self):
        """Test basic ABF computation."""
        beta = np.array([0.1, 0.05, 0.0])
        se = np.array([0.02, 0.02, 0.02])

        log_abf = compute_abf(beta, se)

        # Stronger effect should have higher ABF
        assert log_abf[0] > log_abf[1] > log_abf[2]

    def test_compute_abf_zero_effect(self):
        """Test ABF for zero effect."""
        beta = np.array([0.0])
        se = np.array([0.02])

        log_abf = compute_abf(beta, se)
        # Zero effect should have low ABF (close to 0 in log scale)
        assert log_abf[0] < 1

    def test_compute_abf_strong_effect(self):
        """Test ABF for strong effect."""
        beta = np.array([0.5])
        se = np.array([0.02])

        log_abf = compute_abf(beta, se)
        # Strong effect should have high ABF
        assert log_abf[0] > 10


class TestLogsumexp:
    """Test logsumexp helper function."""

    def test_logsumexp_basic(self):
        """Test basic logsumexp."""
        x = np.array([0.0, 0.0, 0.0])
        result = _logsumexp(x)
        # log(3) ≈ 1.099
        assert np.isclose(result, np.log(3), rtol=1e-5)

    def test_logsumexp_large_values(self):
        """Test logsumexp with large values (numerical stability)."""
        x = np.array([1000.0, 1000.0])
        result = _logsumexp(x)
        # Should be log(2) + 1000 ≈ 1000.693
        assert np.isclose(result, 1000 + np.log(2), rtol=1e-5)


class TestDemoData:
    """Test demo data generation."""

    def test_generate_colocalized_data(self):
        """Test generation of colocalized data."""
        gwas, eqtl = generate_demo_data(n_snps=100, colocalized=True)

        assert gwas.n_snps == 100
        assert eqtl.n_snps == 100
        assert len(gwas.snp) == 100
        assert eqtl.gene is not None

    def test_generate_non_colocalized_data(self):
        """Test generation of non-colocalized data."""
        gwas, eqtl = generate_demo_data(n_snps=100, colocalized=False)

        assert gwas.n_snps == 100
        assert eqtl.n_snps == 100


class TestColocABF:
    """Test colocalization analysis."""

    def test_coloc_colocalized_scenario(self):
        """Test coloc on colocalized data."""
        gwas, eqtl = generate_demo_data(n_snps=200, colocalized=True, seed=42)
        result = coloc_abf(gwas, eqtl)

        assert isinstance(result, ColocResult)
        assert result.n_snps == 200
        # PP.H4 should be high for colocalized data
        assert result.pp_h4 > 0.5
        assert result.status in ["PASS", "WARN"]

    def test_coloc_non_colocalized_scenario(self):
        """Test coloc on non-colocalized data."""
        gwas, eqtl = generate_demo_data(n_snps=200, colocalized=False, seed=42)
        result = coloc_abf(gwas, eqtl)

        assert isinstance(result, ColocResult)
        # PP.H3 should be higher than PP.H4 for non-colocalized
        # (or at least PP.H4 should not be very high)
        assert result.pp_h4 < 0.9

    def test_coloc_low_snp_count(self):
        """Test coloc with insufficient SNPs."""
        gwas = SumStats(
            snp=np.array(["rs1", "rs2", "rs3"]),
            beta=np.array([0.1, 0.05, 0.0]),
            se=np.array([0.02, 0.02, 0.02]),
            n=np.array([10000, 10000, 10000]),
        )
        eqtl = SumStats(
            snp=np.array(["rs1", "rs2", "rs3"]),
            beta=np.array([0.3, 0.1, 0.0]),
            se=np.array([0.1, 0.1, 0.1]),
            n=np.array([500, 500, 500]),
            gene="TEST_GENE",
        )

        result = coloc_abf(gwas, eqtl)
        assert result.status == "FAIL"
        assert "few" in result.warnings[0].lower() or result.n_snps < 10

    def test_coloc_no_overlap(self):
        """Test coloc with no overlapping SNPs."""
        gwas = SumStats(
            snp=np.array(["rs1", "rs2", "rs3"]),
            beta=np.array([0.1, 0.05, 0.0]),
            se=np.array([0.02, 0.02, 0.02]),
            n=np.array([10000, 10000, 10000]),
        )
        eqtl = SumStats(
            snp=np.array(["rs4", "rs5", "rs6"]),
            beta=np.array([0.3, 0.1, 0.0]),
            se=np.array([0.1, 0.1, 0.1]),
            n=np.array([500, 500, 500]),
            gene="TEST_GENE",
        )

        result = coloc_abf(gwas, eqtl)
        assert result.status == "FAIL"

    def test_coloc_custom_priors(self):
        """Test coloc with custom priors."""
        gwas, eqtl = generate_demo_data(n_snps=100, colocalized=True, seed=42)

        result1 = coloc_abf(gwas, eqtl, p1=1e-4, p2=1e-4, p12=1e-5)
        result2 = coloc_abf(gwas, eqtl, p1=1e-4, p2=1e-4, p12=1e-6)

        # Higher p12 should increase PP.H4
        assert result1.pp_h4 >= result2.pp_h4

    def test_h3_h4_excludes_same_variant_from_h3(self):
        """Test that H3 properly excludes same-variant combinations.

        When both traits have the same strong peak at the same SNP, H4 (shared
        causal variant) should dominate over H3 (different causal variants).

        This tests the fix for the bug where H3 included diagonal (i=j) cases.
        Before the fix, H3 was incorrectly high (~0.667 vs H4~0.333).
        After the fix, H4 should be >> H3 when the same SNP is causal for both.
        """
        # Create data with 2000 SNPs - same strong peak in both datasets
        n_snps = 2000
        causal_idx = n_snps // 2

        snps = np.array([f"rs{1000000 + i}" for i in range(n_snps)])

        # GWAS: single strong peak at causal_idx
        gwas_beta = np.zeros(n_snps)
        gwas_beta[causal_idx] = 0.3  # Strong effect
        gwas_se = np.full(n_snps, 0.02)

        # eQTL: same strong peak at causal_idx (colocalized!)
        eqtl_beta = np.zeros(n_snps)
        eqtl_beta[causal_idx] = 0.5  # Strong effect
        eqtl_se = np.full(n_snps, 0.1)

        gwas = SumStats(
            snp=snps,
            beta=gwas_beta,
            se=gwas_se,
            n=np.full(n_snps, 50000),
        )

        eqtl = SumStats(
            snp=snps,
            beta=eqtl_beta,
            se=eqtl_se,
            n=np.full(n_snps, 500),
            gene="TEST_GENE",
        )

        result = coloc_abf(gwas, eqtl)

        # H4 (colocalization) should strongly dominate H3 (different variants)
        # Since both traits have the SAME causal SNP, H4 should be >> H3
        assert result.pp_h4 > result.pp_h3, \
            f"H4 ({result.pp_h4:.3f}) should be > H3 ({result.pp_h3:.3f}) for same causal variant"

        # H4 should be quite high (>0.5) for clear colocalization
        assert result.pp_h4 > 0.5, \
            f"H4 ({result.pp_h4:.3f}) should be > 0.5 for colocalized scenario"


class TestColocResult:
    """Test ColocResult dataclass."""

    def test_colocalized_property(self):
        """Test colocalized property."""
        result = ColocResult(
            n_snps=100,
            pp_h0=0.01, pp_h1=0.01, pp_h2=0.01, pp_h3=0.07, pp_h4=0.90,
        )
        assert result.colocalized is True

    def test_suggestive_property(self):
        """Test suggestive property."""
        result = ColocResult(
            n_snps=100,
            pp_h0=0.1, pp_h1=0.1, pp_h2=0.1, pp_h3=0.1, pp_h4=0.6,
        )
        assert result.colocalized is False
        assert result.suggestive is True

    def test_to_dict(self):
        """Test to_dict method."""
        result = ColocResult(
            n_snps=100,
            pp_h0=0.1, pp_h1=0.1, pp_h2=0.1, pp_h3=0.3, pp_h4=0.4,
            gene="TEST_GENE",
        )
        d = result.to_dict()
        assert d["n_snps"] == 100
        assert d["pp_h4"] == 0.4
        assert d["gene"] == "TEST_GENE"


class TestCLI:
    """Test command-line interface."""

    def test_demo_mode(self):
        """Test demo mode runs successfully."""
        with TemporaryDirectory() as tmpdir:
            result = subprocess.run(
                [sys.executable, str(SKILL_DIR / "colocalization.py"),
                 "--demo", "--output", tmpdir],
                capture_output=True,
                text=True,
                timeout=60,
            )
            assert result.returncode == 0
            assert "PP.H4" in result.stdout

            # Check output files exist
            assert (Path(tmpdir) / "report.md").exists()
            assert (Path(tmpdir) / "result.json").exists()
            assert (Path(tmpdir) / "tables" / "coloc_results.tsv").exists()

    def test_result_json_format(self):
        """Test result.json has correct structure."""
        with TemporaryDirectory() as tmpdir:
            subprocess.run(
                [sys.executable, str(SKILL_DIR / "colocalization.py"),
                 "--demo", "--output", tmpdir],
                capture_output=True,
                timeout=60,
            )

            result_path = Path(tmpdir) / "result.json"
            with open(result_path) as f:
                data = json.load(f)

            assert data["skill"] == "colocalization-pipeline"
            assert "colocalized" in data
            assert "results" in data
            assert "pp_h4" in data["results"]
            assert "priors" in data

    def test_reproducibility_bundle(self):
        """Test reproducibility bundle is generated."""
        with TemporaryDirectory() as tmpdir:
            subprocess.run(
                [sys.executable, str(SKILL_DIR / "colocalization.py"),
                 "--demo", "--output", tmpdir],
                capture_output=True,
                timeout=60,
            )

            repro_dir = Path(tmpdir) / "reproducibility"
            assert repro_dir.exists()
            assert (repro_dir / "commands.sh").exists()
            assert (repro_dir / "environment.yml").exists()


class TestInputParsing:
    """Test input file parsing."""

    def test_parse_sumstats_basic(self):
        """Test parsing basic sumstats."""
        with TemporaryDirectory() as tmpdir:
            test_file = Path(tmpdir) / "test.tsv"
            test_file.write_text(
                "SNP\tBETA\tSE\tN\n"
                "rs1\t0.1\t0.02\t10000\n"
                "rs2\t0.05\t0.02\t10000\n"
            )

            ss = parse_sumstats(test_file)
            assert ss.n_snps == 2
            assert ss.snp[0] == "rs1"
            assert np.isclose(ss.beta[0], 0.1)
            assert np.isclose(ss.se[0], 0.02)

    def test_parse_sumstats_with_gene(self):
        """Test parsing eQTL sumstats with gene column."""
        with TemporaryDirectory() as tmpdir:
            test_file = Path(tmpdir) / "test.tsv"
            test_file.write_text(
                "SNP\tGENE\tBETA\tSE\tN\n"
                "rs1\tTEST_GENE\t0.5\t0.1\t500\n"
                "rs2\tTEST_GENE\t0.3\t0.1\t500\n"
            )

            ss = parse_sumstats(test_file, is_eqtl=True)
            assert ss.n_snps == 2
            assert ss.gene == "TEST_GENE"


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
