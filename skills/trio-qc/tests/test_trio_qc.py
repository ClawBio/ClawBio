"""
Tests for the Trio QC skill.
"""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pytest

# Import the module under test
import sys
_PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

sys.path.insert(0, str(_PROJECT_ROOT / "skills" / "trio-qc"))
from trio_qc import (
    PedSample,
    SomalierSample,
    SomalierPair,
    QCCheck,
    TrioQCResult,
    parse_ped_file,
    find_trio_in_ped,
    parse_samples_tsv,
    parse_pairs_tsv,
    check_parent_child_relatedness,
    check_parent_child_ibs0,
    check_parents_unrelated,
    check_sex_concordance,
    check_sample_integrity,
    check_no_duplicates,
    validate_trio,
    make_demo_outputs,
    check_somalier,
    THRESHOLDS,
    main,
)


# --------------------------------------------------------------------------- #
# PED File Parsing Tests
# --------------------------------------------------------------------------- #

class TestPedParsing:
    """Tests for PED file parsing."""

    def test_parse_simple_ped(self, tmp_path: Path):
        """Test parsing a simple PED file."""
        ped_content = """FAM001	PROBAND	FATHER	MOTHER	2	2
FAM001	MOTHER	0	0	2	1
FAM001	FATHER	0	0	1	1
"""
        ped_file = tmp_path / "test.ped"
        ped_file.write_text(ped_content)

        samples = parse_ped_file(ped_file)

        assert len(samples) == 3
        assert samples[0].sample_id == "PROBAND"
        assert samples[0].father_id == "FATHER"
        assert samples[0].mother_id == "MOTHER"
        assert samples[0].sex == 2  # female
        assert samples[0].phenotype == 2  # affected

    def test_parse_ped_with_comments(self, tmp_path: Path):
        """Test parsing PED file with comments."""
        ped_content = """# This is a comment
FAM001	CHILD	DAD	MOM	1	2
# Another comment
FAM001	MOM	0	0	2	1
FAM001	DAD	0	0	1	1
"""
        ped_file = tmp_path / "test.ped"
        ped_file.write_text(ped_content)

        samples = parse_ped_file(ped_file)

        assert len(samples) == 3

    def test_parse_ped_missing_fields(self, tmp_path: Path):
        """Test that parsing fails with missing fields."""
        ped_content = "FAM001\tCHILD\tDAD\tMOM\t1\n"  # Missing phenotype
        ped_file = tmp_path / "test.ped"
        ped_file.write_text(ped_content)

        with pytest.raises(ValueError, match="expected 6 fields"):
            parse_ped_file(ped_file)

    def test_find_trio_in_ped(self, tmp_path: Path):
        """Test finding trio members in PED file."""
        ped_content = """FAM001	PROBAND	FATHER	MOTHER	2	2
FAM001	MOTHER	0	0	2	1
FAM001	FATHER	0	0	1	1
"""
        ped_file = tmp_path / "test.ped"
        ped_file.write_text(ped_content)

        samples = parse_ped_file(ped_file)
        proband, mother, father = find_trio_in_ped(samples)

        assert proband.sample_id == "PROBAND"
        assert mother.sample_id == "MOTHER"
        assert father.sample_id == "FATHER"

    def test_find_trio_no_proband(self, tmp_path: Path):
        """Test that error is raised when no proband exists."""
        ped_content = """FAM001	SAMPLE1	0	0	1	1
FAM001	SAMPLE2	0	0	2	1
"""
        ped_file = tmp_path / "test.ped"
        ped_file.write_text(ped_content)

        samples = parse_ped_file(ped_file)

        with pytest.raises(ValueError, match="No proband found"):
            find_trio_in_ped(samples)

    def test_expected_sex_property(self):
        """Test PedSample expected_sex property."""
        male = PedSample("FAM", "ID", "0", "0", 1, 1)
        female = PedSample("FAM", "ID", "0", "0", 2, 1)
        unknown = PedSample("FAM", "ID", "0", "0", 0, 1)

        assert male.expected_sex == "M"
        assert female.expected_sex == "F"
        assert unknown.expected_sex == "unknown"


# --------------------------------------------------------------------------- #
# Somalier TSV Parsing Tests
# --------------------------------------------------------------------------- #

class TestSomalierParsing:
    """Tests for Somalier TSV parsing."""

    def test_parse_samples_tsv(self, tmp_path: Path):
        """Test parsing somalier samples.tsv."""
        tsv_content = """#sample_id\tfamily_id\tn_hom_ref\tn_het\tn_hom_alt\tn_unknown\tX_het\tX_hom_ref\tY_het\tY_hom_ref\tsex\tgt_depth_mean\tgt_depth_sd\tdepth_mean\tdepth_sd\tab_mean\tab_std\tn_snps\tp_het_x\tp_middling_x
PROBAND\tFAM001\t8500\t6200\t2100\t200\t0.42\t0.55\t0\t0\tfemale\t35.2\t10.1\t35.0\t10.0\t0.5\t0.1\t17000\t0.1\t0.1
MOTHER\tFAM001\t8600\t6100\t2050\t250\t0.45\t0.52\t0\t0\tfemale\t32.8\t9.5\t33.0\t9.0\t0.5\t0.1\t17000\t0.1\t0.1
"""
        tsv_file = tmp_path / "samples.tsv"
        tsv_file.write_text(tsv_content)

        samples = parse_samples_tsv(tsv_file)

        assert len(samples) == 2
        assert samples[0].sample_id == "PROBAND"
        assert samples[0].inferred_sex == "female"
        assert samples[0].total_genotype_calls == 8500 + 6200 + 2100

    def test_parse_pairs_tsv(self, tmp_path: Path):
        """Test parsing somalier pairs.tsv."""
        tsv_content = """#sample_a\tsample_b\trelatedness\tibs0\tibs2\thom_concordance\thets_a\thets_b\tshared_hets\tn\tx_ibs0\tx_ibs2\texpected_relatedness
PROBAND\tMOTHER\t0.498\t0\t12500\t0.95\t6200\t6100\t5000\t16800\t0\t500\t0.5
PROBAND\tFATHER\t0.502\t0\t12480\t0.94\t6200\t6150\t4900\t16750\t0\t480\t0.5
"""
        tsv_file = tmp_path / "pairs.tsv"
        tsv_file.write_text(tsv_content)

        pairs = parse_pairs_tsv(tsv_file)

        assert len(pairs) == 2
        assert pairs[0].sample_a == "PROBAND"
        assert pairs[0].sample_b == "MOTHER"
        assert pairs[0].relatedness == 0.498
        assert pairs[0].ibs0 == 0

    def test_somalier_pair_involves(self):
        """Test SomalierPair.involves method."""
        pair = SomalierPair(sample_a="A", sample_b="B", relatedness=0.5)

        assert pair.involves("A")
        assert pair.involves("B")
        assert not pair.involves("C")


# --------------------------------------------------------------------------- #
# Validation Check Tests
# --------------------------------------------------------------------------- #

class TestValidationChecks:
    """Tests for individual validation checks."""

    @pytest.fixture
    def valid_trio_pairs(self) -> list[SomalierPair]:
        """Create valid trio pairs for testing."""
        return [
            SomalierPair(
                sample_a="PROBAND",
                sample_b="MOTHER",
                relatedness=0.50,
                ibs0=0,
            ),
            SomalierPair(
                sample_a="PROBAND",
                sample_b="FATHER",
                relatedness=0.49,
                ibs0=0,
            ),
            SomalierPair(
                sample_a="MOTHER",
                sample_b="FATHER",
                relatedness=0.01,
                ibs0=1800,
            ),
        ]

    @pytest.fixture
    def valid_trio_samples(self) -> list[SomalierSample]:
        """Create valid trio samples for testing."""
        return [
            SomalierSample(
                sample_id="PROBAND",
                n_hom_ref=8500,
                n_het=6200,
                n_hom_alt=2100,
                inferred_sex="female",
            ),
            SomalierSample(
                sample_id="MOTHER",
                n_hom_ref=8600,
                n_het=6100,
                n_hom_alt=2050,
                inferred_sex="female",
            ),
            SomalierSample(
                sample_id="FATHER",
                n_hom_ref=8550,
                n_het=6150,
                n_hom_alt=2080,
                inferred_sex="male",
            ),
        ]

    def test_parent_child_relatedness_pass(self, valid_trio_pairs):
        """Test parent-child relatedness check passes."""
        check = check_parent_child_relatedness(
            "PROBAND", "MOTHER", "Mother", valid_trio_pairs
        )
        assert check.passed
        assert check.status == "PASS"

    def test_parent_child_relatedness_fail_low(self):
        """Test parent-child relatedness fails when too low."""
        pairs = [
            SomalierPair(sample_a="PROBAND", sample_b="MOTHER", relatedness=0.20),
        ]
        check = check_parent_child_relatedness(
            "PROBAND", "MOTHER", "Mother", pairs
        )
        assert not check.passed
        assert check.status == "FAIL"

    def test_parent_child_relatedness_fail_high(self):
        """Test parent-child relatedness fails when too high."""
        pairs = [
            SomalierPair(sample_a="PROBAND", sample_b="MOTHER", relatedness=0.90),
        ]
        check = check_parent_child_relatedness(
            "PROBAND", "MOTHER", "Mother", pairs
        )
        assert not check.passed

    def test_parent_child_ibs0_pass(self, valid_trio_pairs):
        """Test parent-child IBS0 check passes."""
        check = check_parent_child_ibs0(
            "PROBAND", "MOTHER", "Mother", valid_trio_pairs
        )
        assert check.passed

    def test_parent_child_ibs0_fail(self):
        """Test parent-child IBS0 fails with Mendelian errors."""
        pairs = [
            SomalierPair(sample_a="PROBAND", sample_b="MOTHER", ibs0=50),
        ]
        check = check_parent_child_ibs0(
            "PROBAND", "MOTHER", "Mother", pairs
        )
        assert not check.passed

    def test_parents_unrelated_pass(self, valid_trio_pairs):
        """Test parents unrelated check passes."""
        check = check_parents_unrelated(
            "MOTHER", "FATHER", valid_trio_pairs
        )
        assert check.passed

    def test_parents_unrelated_warn(self):
        """Test parents unrelated check warns on consanguinity."""
        pairs = [
            SomalierPair(sample_a="MOTHER", sample_b="FATHER", relatedness=0.10),
        ]
        check = check_parents_unrelated("MOTHER", "FATHER", pairs)
        assert check.status == "WARN"

    def test_sex_concordance_pass(self, valid_trio_samples):
        """Test sex concordance passes."""
        check = check_sex_concordance("MOTHER", "F", valid_trio_samples)
        assert check.passed

    def test_sex_concordance_fail(self, valid_trio_samples):
        """Test sex concordance fails on mismatch."""
        check = check_sex_concordance("MOTHER", "M", valid_trio_samples)
        assert not check.passed

    def test_sex_concordance_unknown_expected(self, valid_trio_samples):
        """Test sex concordance passes when expected is unknown."""
        check = check_sex_concordance("MOTHER", "unknown", valid_trio_samples)
        assert check.passed

    def test_sample_integrity_pass(self, valid_trio_samples):
        """Test sample integrity passes with sufficient calls."""
        check = check_sample_integrity("PROBAND", valid_trio_samples)
        assert check.passed

    def test_sample_integrity_fail(self):
        """Test sample integrity fails with low calls."""
        samples = [
            SomalierSample(
                sample_id="PROBAND",
                n_hom_ref=1000,
                n_het=500,
                n_hom_alt=200,
            ),
        ]
        check = check_sample_integrity("PROBAND", samples)
        assert not check.passed

    def test_no_duplicates_pass(self, valid_trio_pairs):
        """Test no duplicates check passes (cohort-wide scope)."""
        check = check_no_duplicates(valid_trio_pairs)
        assert check.passed
        assert "cohort-wide" in check.name

    def test_no_duplicates_fail(self):
        """Test no duplicates fails when samples are duplicates (cohort-wide scope)."""
        pairs = [
            SomalierPair(sample_a="SAMPLE1", sample_b="SAMPLE2", relatedness=0.95),
        ]
        check = check_no_duplicates(pairs)
        assert not check.passed
        assert "cohort-wide" in check.name

    def test_no_duplicates_trio_scoped_pass(self, valid_trio_pairs):
        """Test no duplicates with trio-scoped filtering passes."""
        trio_ids = ("PROBAND", "MOTHER", "FATHER")
        check = check_no_duplicates(valid_trio_pairs, trio_ids=trio_ids)
        assert check.passed
        assert "trio-related" in check.name

    def test_no_duplicates_trio_scoped_ignores_unrelated(self):
        """Test trio-scoped check ignores duplicates outside trio."""
        # Duplicate pair NOT involving trio members
        pairs = [
            SomalierPair(sample_a="SAMPLE1", sample_b="SAMPLE2", relatedness=0.95),
            SomalierPair(sample_a="PROBAND", sample_b="MOTHER", relatedness=0.5),
        ]
        trio_ids = ("PROBAND", "MOTHER", "FATHER")
        check = check_no_duplicates(pairs, trio_ids=trio_ids)
        # Should PASS because SAMPLE1-SAMPLE2 are not in trio
        assert check.passed
        assert "trio-related" in check.name

    def test_no_duplicates_trio_scoped_catches_trio_duplicate(self):
        """Test trio-scoped check catches duplicates involving trio members."""
        pairs = [
            SomalierPair(sample_a="PROBAND", sample_b="SAMPLE_X", relatedness=0.95),
        ]
        trio_ids = ("PROBAND", "MOTHER", "FATHER")
        check = check_no_duplicates(pairs, trio_ids=trio_ids)
        # Should FAIL because PROBAND is in trio and has high relatedness
        assert not check.passed
        assert "trio-related" in check.name


# --------------------------------------------------------------------------- #
# Full Validation Tests
# --------------------------------------------------------------------------- #

class TestFullValidation:
    """Tests for full trio validation."""

    def test_validate_trio_all_pass(self):
        """Test that a valid trio passes all checks."""
        proband = PedSample("FAM", "PROBAND", "FATHER", "MOTHER", 2, 2)
        mother = PedSample("FAM", "MOTHER", "0", "0", 2, 1)
        father = PedSample("FAM", "FATHER", "0", "0", 1, 1)

        samples = [
            SomalierSample(
                sample_id="PROBAND", n_hom_ref=8000, n_het=6000, n_hom_alt=2000,
                inferred_sex="female"
            ),
            SomalierSample(
                sample_id="MOTHER", n_hom_ref=8000, n_het=6000, n_hom_alt=2000,
                inferred_sex="female"
            ),
            SomalierSample(
                sample_id="FATHER", n_hom_ref=8000, n_het=6000, n_hom_alt=2000,
                inferred_sex="male"
            ),
        ]

        pairs = [
            SomalierPair(sample_a="PROBAND", sample_b="MOTHER", relatedness=0.50, ibs0=0),
            SomalierPair(sample_a="PROBAND", sample_b="FATHER", relatedness=0.50, ibs0=0),
            SomalierPair(sample_a="MOTHER", sample_b="FATHER", relatedness=0.01, ibs0=1800),
        ]

        checks = validate_trio(proband, mother, father, samples, pairs)

        assert all(c.passed for c in checks)
        assert len(checks) == 12  # All validation checks


# --------------------------------------------------------------------------- #
# Demo Mode Tests
# --------------------------------------------------------------------------- #

class TestDemoMode:
    """Tests for demo mode."""

    def test_make_demo_outputs(self, tmp_path: Path):
        """Test demo output generation."""
        samples, pairs, ped_path = make_demo_outputs(tmp_path)

        assert len(samples) == 3
        assert len(pairs) == 3
        assert ped_path.exists()

        # Verify samples
        sample_ids = {s.sample_id for s in samples}
        assert "PROBAND_01" in sample_ids
        assert "MOTHER_01" in sample_ids
        assert "FATHER_01" in sample_ids

        # Verify files were created
        assert (tmp_path / "tables" / "samples.csv").exists()
        assert (tmp_path / "tables" / "pairs.csv").exists()

    def test_demo_mode_cli(self, tmp_path: Path):
        """Test running CLI in demo mode."""
        output_dir = tmp_path / "demo_out"

        exit_code = main(["--demo", "--output", str(output_dir)])

        assert exit_code == 0
        assert (output_dir / "report.md").exists()
        assert (output_dir / "result.json").exists()


# --------------------------------------------------------------------------- #
# Result Object Tests
# --------------------------------------------------------------------------- #

class TestTrioQCResult:
    """Tests for TrioQCResult dataclass."""

    def test_all_passed_true(self):
        """Test all_passed when all checks pass."""
        result = TrioQCResult(
            checks=[
                QCCheck("check1", "PASS", "exp", "obs"),
                QCCheck("check2", "PASS", "exp", "obs"),
            ]
        )
        assert result.all_passed

    def test_all_passed_false(self):
        """Test all_passed when some checks fail."""
        result = TrioQCResult(
            checks=[
                QCCheck("check1", "PASS", "exp", "obs"),
                QCCheck("check2", "FAIL", "exp", "obs"),
            ]
        )
        assert not result.all_passed

    def test_pass_fail_counts(self):
        """Test pass and fail count properties."""
        result = TrioQCResult(
            checks=[
                QCCheck("check1", "PASS", "exp", "obs"),
                QCCheck("check2", "FAIL", "exp", "obs"),
                QCCheck("check3", "PASS", "exp", "obs"),
            ]
        )
        assert result.pass_count == 2
        assert result.fail_count == 1

    def test_to_dict(self):
        """Test serialization to dictionary."""
        result = TrioQCResult(
            proband_id="P",
            mother_id="M",
            father_id="F",
            checks=[QCCheck("check", "PASS", "exp", "obs")],
        )
        d = result.to_dict()

        assert d["proband_id"] == "P"
        assert d["mother_id"] == "M"
        assert d["father_id"] == "F"
        assert len(d["checks"]) == 1


# --------------------------------------------------------------------------- #
# Binary Detection Tests
# --------------------------------------------------------------------------- #

class TestBinaryDetection:
    """Tests for somalier binary detection."""

    def test_check_somalier_found(self):
        """Test somalier detection when available."""
        with patch("shutil.which", return_value="/usr/bin/somalier"):
            result = check_somalier()
            assert result == "/usr/bin/somalier"

    def test_check_somalier_not_found(self):
        """Test somalier detection when not available."""
        with patch("shutil.which", return_value=None):
            result = check_somalier()
            assert result is None


# --------------------------------------------------------------------------- #
# Threshold Tests
# --------------------------------------------------------------------------- #

class TestThresholds:
    """Tests for validation thresholds."""

    def test_thresholds_defined(self):
        """Test that all required thresholds are defined."""
        required = [
            "parent_child_relatedness_min",
            "parent_child_relatedness_max",
            "parent_child_ibs0_max",
            "unrelated_relatedness_max",
            "duplicate_relatedness_min",
            "min_genotype_calls",
        ]
        for key in required:
            assert key in THRESHOLDS

    def test_threshold_values_reasonable(self):
        """Test that threshold values are reasonable."""
        assert 0 < THRESHOLDS["parent_child_relatedness_min"] < 0.5
        assert 0.5 < THRESHOLDS["parent_child_relatedness_max"] < 1.0
        assert THRESHOLDS["parent_child_ibs0_max"] <= 10  # Allow small seq errors
        assert 0 < THRESHOLDS["unrelated_relatedness_max"] < 0.1
        assert THRESHOLDS["duplicate_relatedness_min"] > 0.7
        assert THRESHOLDS["min_genotype_calls"] > 0


# --------------------------------------------------------------------------- #
# Scenario-Based Integration Tests (using realistic 1KG-based data)
# --------------------------------------------------------------------------- #

class TestScenarios:
    """Integration tests using realistic scenario data based on 1000 Genomes."""

    @pytest.fixture
    def scenarios_dir(self) -> Path:
        """Path to test scenarios directory."""
        return _PROJECT_ROOT / "skills" / "trio-qc" / "test_data" / "scenarios"

    def _load_scenario(self, scenarios_dir: Path, name: str):
        """Load a test scenario's data files."""
        scenario_path = scenarios_dir / name
        if not scenario_path.exists():
            pytest.skip(f"Scenario {name} not found - run generate_scenarios.py")

        ped_samples = parse_ped_file(scenario_path / "trio.ped")
        somalier_samples = parse_samples_tsv(scenario_path / "samples.tsv")
        somalier_pairs = parse_pairs_tsv(scenario_path / "pairs.tsv")
        proband, mother, father = find_trio_in_ped(ped_samples)

        return proband, mother, father, somalier_samples, somalier_pairs

    def test_scenario_pass_valid_trio(self, scenarios_dir: Path):
        """Test that a valid YRI trio passes all checks."""
        proband, mother, father, samples, pairs = self._load_scenario(
            scenarios_dir, "pass_valid_trio"
        )

        checks = validate_trio(proband, mother, father, samples, pairs)

        assert all(c.passed for c in checks), f"Failed checks: {[c.name for c in checks if not c.passed]}"
        assert len(checks) == 12

    def test_scenario_fail_sample_swap(self, scenarios_dir: Path):
        """Test that duplicate samples are detected."""
        proband, mother, father, samples, pairs = self._load_scenario(
            scenarios_dir, "fail_sample_swap"
        )

        checks = validate_trio(proband, mother, father, samples, pairs)

        # Should fail duplicate detection
        duplicate_check = next((c for c in checks if "duplicate" in c.name.lower()), None)
        assert duplicate_check is not None
        assert not duplicate_check.passed, "Duplicate detection should fail"

    def test_scenario_fail_wrong_parent(self, scenarios_dir: Path):
        """Test that unrelated 'parent' fails relatedness checks."""
        proband, mother, father, samples, pairs = self._load_scenario(
            scenarios_dir, "fail_wrong_parent"
        )

        checks = validate_trio(proband, mother, father, samples, pairs)

        # Should fail mother relatedness and IBS0 checks
        failed_checks = [c for c in checks if not c.passed]
        assert len(failed_checks) >= 2, "Should have multiple failures for wrong parent"

        # Specifically check mother-related failures
        mother_failures = [c for c in failed_checks if "Mother" in c.name]
        assert len(mother_failures) >= 1, "Should fail mother-related checks"

    def test_scenario_fail_sex_mismatch(self, scenarios_dir: Path):
        """Test that sex mismatch is detected."""
        proband, mother, father, samples, pairs = self._load_scenario(
            scenarios_dir, "fail_sex_mismatch"
        )

        checks = validate_trio(proband, mother, father, samples, pairs)

        # Should fail father's sex concordance
        sex_checks = [c for c in checks if "sex" in c.name.lower()]
        father_sex_check = next((c for c in sex_checks if father.sample_id in c.name), None)
        assert father_sex_check is not None
        assert not father_sex_check.passed, "Father sex concordance should fail"

    def test_scenario_fail_low_quality(self, scenarios_dir: Path):
        """Test that low genotype call count fails integrity check."""
        proband, mother, father, samples, pairs = self._load_scenario(
            scenarios_dir, "fail_low_quality"
        )

        checks = validate_trio(proband, mother, father, samples, pairs)

        # Should fail proband's integrity check
        integrity_checks = [c for c in checks if "integrity" in c.name.lower()]
        proband_integrity = next((c for c in integrity_checks if proband.sample_id in c.name), None)
        assert proband_integrity is not None
        assert not proband_integrity.passed, "Proband integrity should fail (low quality)"

    def test_scenario_warn_consanguinity(self, scenarios_dir: Path):
        """Test that consanguineous parents trigger a warning."""
        proband, mother, father, samples, pairs = self._load_scenario(
            scenarios_dir, "warn_consanguinity"
        )

        checks = validate_trio(proband, mother, father, samples, pairs)

        # Should warn on parents unrelated check
        parents_check = next((c for c in checks if "unrelated" in c.name.lower()), None)
        assert parents_check is not None
        assert parents_check.status == "WARN", "Should warn about related parents"


# --------------------------------------------------------------------------- #
# Real Data Tests (using actual 1000 Genomes somalier output)
# --------------------------------------------------------------------------- #

class TestRealData:
    """Integration tests using real 1000 Genomes data extracted via somalier."""

    @pytest.fixture
    def real_scenarios_dir(self) -> Path:
        """Path to real test scenarios directory."""
        return _PROJECT_ROOT / "skills" / "trio-qc" / "test_data" / "scenarios_real"

    def _load_real_scenario(self, real_scenarios_dir: Path, name: str):
        """Load a real test scenario's data files."""
        scenario_path = real_scenarios_dir / name
        if not scenario_path.exists():
            pytest.skip(f"Real scenario {name} not found")

        ped_samples = parse_ped_file(scenario_path / "trio.ped")
        somalier_samples = parse_samples_tsv(scenario_path / "samples.tsv")
        somalier_pairs = parse_pairs_tsv(scenario_path / "pairs.tsv")
        proband, mother, father = find_trio_in_ped(ped_samples)

        return proband, mother, father, somalier_samples, somalier_pairs

    def test_real_gih_trio_passes(self, real_scenarios_dir: Path):
        """Test real Gujarati Indian trio from 1000 Genomes passes all checks."""
        proband, mother, father, samples, pairs = self._load_real_scenario(
            real_scenarios_dir, "real_trio_GIH"
        )

        checks = validate_trio(proband, mother, father, samples, pairs)

        # Real trio should pass all checks
        failed = [c for c in checks if not c.passed]
        assert len(failed) == 0, f"Real trio failed checks: {[c.name for c in failed]}"

        # Verify we got all 12 checks
        assert len(checks) == 12

    def test_real_unrelated_fails_relatedness(self, real_scenarios_dir: Path):
        """Test that unrelated samples fail relatedness checks."""
        proband, mother, father, samples, pairs = self._load_real_scenario(
            real_scenarios_dir, "real_unrelated_as_trio"
        )

        checks = validate_trio(proband, mother, father, samples, pairs)

        # Should fail relatedness checks for both "parents"
        relatedness_checks = [c for c in checks if "relatedness" in c.name.lower()]
        failed_relatedness = [c for c in relatedness_checks if not c.passed]
        assert len(failed_relatedness) >= 2, "Both parent relatedness checks should fail"

        # Should also fail IBS0 checks
        ibs0_checks = [c for c in checks if "IBS0" in c.name]
        failed_ibs0 = [c for c in ibs0_checks if not c.passed]
        assert len(failed_ibs0) >= 2, "Both parent IBS0 checks should fail"
