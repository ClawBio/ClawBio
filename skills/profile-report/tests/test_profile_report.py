"""Tests for the profile-report skill."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

# Add skill directory to path (same pattern as other ClawBio skill tests)
SKILL_DIR = Path(__file__).resolve().parent.parent
_PROJECT_ROOT = SKILL_DIR.parent.parent
sys.path.insert(0, str(SKILL_DIR))
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

import profile_report as pr

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

FIXTURES_DIR = Path(__file__).resolve().parent / "fixtures"


@pytest.fixture
def mock_profile() -> dict:
    """Load the mock profile fixture."""
    return json.loads((FIXTURES_DIR / "mock_profile.json").read_text())


@pytest.fixture
def empty_profile() -> dict:
    """Profile with no skill results."""
    return {"skill_results": {}}


@pytest.fixture
def full_profile(mock_profile: dict) -> dict:
    """Profile with all 4 skills completed."""
    profile = mock_profile.copy()
    profile["skill_results"] = dict(mock_profile["skill_results"])
    # Add synthetic PRS
    profile["skill_results"]["prs"] = {
        "run_at": "2026-01-01T00:00:00+00:00",
        "data": {
            "skill": "prs",
            "version": "0.2.0",
            "completed_at": "2026-01-01T00:00:00+00:00",
            "input_checksum": "sha256:abc123",
            "summary": {"scores_computed": 2, "traits_assessed": 2},
            "data": {
                "scores": [
                    {
                        "score_id": "CLAWBIO-T2D-8",
                        "curated_panel_id": "CLAWBIO-T2D-8",
                        "pgs_id": None,
                        "curated_demo_panel": True,
                        "legacy_pgs_id": "PGS000013",
                        "legacy_pgs_compatibility": False,
                        "pgs_catalog_id": None,
                        "trait": "Type 2 diabetes",
                        "raw_score": 0.83,
                        "z_score": -0.97,
                        "percentile": 14.0,
                        "risk_category": "Low",
                        "variants_used": 6,
                        "variants_total": 8,
                    },
                    {
                        "score_id": "CLAWBIO-AF-12",
                        "curated_panel_id": "CLAWBIO-AF-12",
                        "pgs_id": None,
                        "curated_demo_panel": True,
                        "legacy_pgs_id": "PGS000011",
                        "legacy_pgs_compatibility": False,
                        "pgs_catalog_id": None,
                        "trait": "Atrial fibrillation",
                        "raw_score": 1.12,
                        "z_score": 2.04,
                        "percentile": 98.0,
                        "risk_category": "Elevated",
                        "variants_used": 9,
                        "variants_total": 12,
                    },
                ],
            },
        },
    }
    # Add synthetic compare
    profile["skill_results"]["compare"] = {
        "run_at": "2026-01-01T00:00:00+00:00",
        "data": {
            "skill": "compare",
            "version": "0.2.0",
            "completed_at": "2026-01-01T00:00:00+00:00",
            "input_checksum": "sha256:abc123",
            "summary": {"total_snps_compared": 100000, "ibs2_proportion": 0.71},
            "data": {
                "ibs_summary": {
                    "total_snps_compared": 100000,
                    "ibs2_count": 71000,
                    "ibs2_proportion": 0.71,
                    "ibs1_count": 25000,
                    "ibs1_proportion": 0.25,
                    "ibs0_count": 4000,
                    "ibs0_proportion": 0.04,
                },
                "ancestry_estimation": {
                    "European": 0.85,
                    "South Asian": 0.10,
                    "East Asian": 0.05,
                },
            },
        },
    }
    return profile


# ---------------------------------------------------------------------------
# Profile loading tests
# ---------------------------------------------------------------------------


def test_result_directory_errors(tmp_path):
    with pytest.raises(ValueError, match="results directory"):
        pr.load_results(tmp_path / "unknown")
    with pytest.raises(ValueError, match="No successful"):
        pr.load_results(tmp_path)


def test_pipeline_ignores_stale_failed_results(tmp_path, mock_profile):
    for name, entry in mock_profile["skill_results"].items():
        (tmp_path / name).mkdir()
        (tmp_path / name / "result.json").write_text(json.dumps(entry["data"]))
    statuses = {"pharmgx": {"success": True}, "nutrigx": {"success": False}}
    (tmp_path / "pipeline_summary.json").write_text(json.dumps({"results": statuses}))
    assert pr.get_completed_skills(pr.load_results(tmp_path)) == ["pharmgx"]
    (tmp_path / "pharmgx/result.json").write_text('{"skill":"nutrigx","data":{}}')
    with pytest.raises(ValueError, match="Invalid pharmgx"):
        pr.load_results(tmp_path)


# ---------------------------------------------------------------------------
# Section renderer tests
# ---------------------------------------------------------------------------


class TestRenderPharmgx:
    def test_with_data(self, mock_profile: dict):
        """Test PGx section renders gene table and drug recommendations."""
        result = pr.render_pharmgx_section(mock_profile)
        assert "## Pharmacogenomics" in result
        assert "CYP2D6" in result
        assert "Poor Metabolizer" in result
        assert "Codeine" in result
        assert "Drugs to Avoid" in result
        assert "Drugs Requiring Caution" in result

    def test_without_data(self, empty_profile: dict):
        """Test PGx section shows placeholder when no data."""
        result = pr.render_pharmgx_section(empty_profile)
        assert "Not yet assessed" in result
        assert "clawbio.py run pharmgx" in result


class TestRenderPrs:
    def test_with_data(self, full_profile: dict):
        """Test PRS section renders score table."""
        result = pr.render_prs_section(full_profile)
        assert "## Polygenic Risk Scores" in result
        assert "CLAWBIO-T2D-8" in result
        assert "Type 2 diabetes" in result
        assert "Elevated risk" in result  # 98th percentile AF
        assert "curated demo panel" in result.lower()
        assert "not a pgs catalog score" in result.lower()
        assert "approximate weights" in result.lower()

    def test_synthetic_demo_uses_curated_panel_ids(self):
        scores = pr._synthetic_prs()["data"]["data"]["scores"]
        assert {score["score_id"] for score in scores} == {
            "CLAWBIO-T2D-8",
            "CLAWBIO-AF-12",
            "CLAWBIO-CAD-46",
            "CLAWBIO-BC-77",
            "CLAWBIO-PC-147",
            "CLAWBIO-BMI-97",
        }
        assert all(score["pgs_id"] is None for score in scores)
        assert all(score["curated_demo_panel"] is True for score in scores)
        assert all(score["legacy_pgs_compatibility"] is False for score in scores)
        assert {score["legacy_pgs_id"] for score in scores} == {
            "PGS000013", "PGS000011", "PGS000004",
            "PGS000001", "PGS000057", "PGS000039",
        }

    def test_static_demo_preserves_panel_provenance(self):
        profile = json.loads((SKILL_DIR / "demo_full_profile.json").read_text())
        scores = profile["skill_results"]["prs"]["data"]["data"]["scores"]
        assert all(score["curated_demo_panel"] is True for score in scores)
        assert all("legacy_pgs_id" in score for score in scores)
        assert all("pgs_catalog_id" in score for score in scores)

    def test_real_gwas_prs_result_envelope_shape(self):
        profile = {
            "skill_results": {
                "prs": {
                    "data": {
                        "data": {
                            "results": [
                                {
                                    "score_id": "CLAWBIO-T2D-8",
                                    "pgs_id": None,
                                    "curated_demo_panel": True,
                                    "curated_panel_id": "CLAWBIO-T2D-8",
                                    "legacy_pgs_id": "PGS000013",
                                    "legacy_pgs_compatibility": False,
                                    "pgs_catalog_id": None,
                                    "trait": "Type 2 diabetes",
                                    "raw_score": 0.8,
                                    "percentile": 14.3,
                                    "risk_category": "Low",
                                    "variants_used": 8,
                                    "variants_total": 8,
                                }
                            ]
                        }
                    }
                }
            }
        }

        section = pr.render_prs_section(profile)
        summary = pr.render_executive_summary(profile)
        assert "CLAWBIO-T2D-8" in section
        assert "curated demo panel" in section.lower()
        assert "Type 2 diabetes" in summary

    def test_without_data(self, empty_profile: dict):
        """Test PRS section shows placeholder when no data."""
        result = pr.render_prs_section(empty_profile)
        assert "Not yet assessed" in result


class TestRenderNutrigx:
    def test_with_data(self, mock_profile: dict):
        """Test NutriGx section renders domain risk table."""
        result = pr.render_nutrigx_section(mock_profile)
        assert "## Nutrigenomics" in result
        assert "Caffeine" in result
        assert "Moderate" in result
        assert "coverage" in result.lower()

    def test_without_data(self, empty_profile: dict):
        """Test NutriGx section shows placeholder when no data."""
        result = pr.render_nutrigx_section(empty_profile)
        assert "Not yet assessed" in result


class TestRenderAncestry:
    def test_with_data(self, full_profile: dict):
        """Test ancestry section renders IBS + estimation."""
        result = pr.render_ancestry_section(full_profile)
        assert "## Ancestry" in result
        assert "European" in result
        assert "IBS" in result

    def test_without_data(self, empty_profile: dict):
        """Test ancestry section shows placeholder when no data."""
        result = pr.render_ancestry_section(empty_profile)
        assert "Not yet assessed" in result


# ---------------------------------------------------------------------------
# Cross-domain insights
# ---------------------------------------------------------------------------


class TestCrossDomainInsights:
    def test_finds_cyp1a2_overlap(self, mock_profile: dict):
        """CYP1A2 in both PGx gene profiles and NutriGx caffeine SNP."""
        result = pr.find_cross_domain_insights(mock_profile)
        assert "CYP1A2" in result
        assert "pharmgx" in result
        assert "nutrigx" in result

    def test_no_insights_empty(self, empty_profile: dict):
        """No insights when no skills completed."""
        result = pr.find_cross_domain_insights(empty_profile)
        assert "No cross-domain" in result


# ---------------------------------------------------------------------------
# Full report generation
# ---------------------------------------------------------------------------


class TestGenerateReport:
    def test_full_report_all_skills(self, full_profile: dict):
        """Full report with all 4 skills produces complete document."""
        report = pr.generate_profile_report(full_profile)
        assert "# Your Genomic Profile" in report
        assert "Executive Summary" in report
        assert "Pharmacogenomics" in report
        assert "Polygenic Risk Scores" in report
        assert "Nutrigenomics" in report
        assert "Ancestry" in report
        assert "Disclaimer" in report
        assert "4 of 4" in report

    def test_partial_report(self, mock_profile: dict):
        """Report with only pharmgx + nutrigx shows placeholders for missing."""
        report = pr.generate_profile_report(mock_profile)
        assert "2 of 4" in report
        assert "Not yet assessed" in report  # PRS and compare missing


# ---------------------------------------------------------------------------
# CLI demo mode
# ---------------------------------------------------------------------------


class TestDemoMode:
    def test_build_demo_profile(self):
        """Demo profile builder returns a valid profile dict."""
        profile = pr.build_demo_profile()
        assert set(profile) == {"skill_results"}
        assert "skill_results" in profile
        # Should have at least PRS and compare from synthetic data
        skills = profile.get("skill_results", {})
        assert "prs" in skills or "pharmgx" in skills


@pytest.mark.parametrize("status", ["supported", "not_established", "incompatible", "unknown"])
def test_prs_evidence_is_not_promoted_to_disease_risk(full_profile, status):
    score = {
        "score_id": "SYNTHETIC", "trait": "Synthetic trait", "raw_score": 0.2,
        "percentile": 99, "risk_category": "High",
        "interpretation_scope": "research_percentile",
        "evidence_assessment": {"status": status, "percentile": 98,
                                "reasons": [{"code": "SYNTHETIC_REASON"}]},
    }
    full_profile["skill_results"]["prs"]["data"]["data"] = {"results": [score]}
    section = pr.render_prs_section(full_profile)
    summary = pr.render_executive_summary(full_profile)
    assert "**Elevated risk**" not in section
    assert "High Synthetic trait risk" not in summary
    if status == "supported":
        assert "98th" in section
        assert "research percentile" in summary.lower()
    else:
        assert "98th" not in section and "99th" not in section
        assert "withheld" in section.lower()
    assert score["percentile"] == 99  # rendering must not mutate source data


def test_new_synthetic_demo_scope_is_illustrative(full_profile):
    scores = full_profile["skill_results"]["prs"]["data"]["data"]["scores"]
    for score in scores:
        score["interpretation_scope"] = "synthetic_demo_only"
        score["evidence_assessment"] = None
    section = pr.render_prs_section(full_profile)
    assert "**Elevated risk**" not in section
    assert "illustrative" in section.lower()


def test_result_directory_matches_prior_sections(tmp_path, mock_profile):
    for name, entry in mock_profile["skill_results"].items():
        (tmp_path / name).mkdir()
        (tmp_path / name / "result.json").write_text(json.dumps(entry["data"]))
    loaded = pr.load_results(tmp_path)
    for render in (pr.render_executive_summary, pr.render_pharmgx_section, pr.render_nutrigx_section):
        assert render(loaded) == render(mock_profile)
    path = tmp_path / "nutrigx" / "result.json"
    path.write_text(json.dumps(dict(json.loads(path.read_text()), input_checksum="sha256:other")))
    with pytest.raises(ValueError, match="checksum"):
        pr.load_results(tmp_path)


def test_pipeline_skill_names_map_to_report_sections(tmp_path):
    for alias, skill in (("prs", "gwas-prs"), ("compare", "genome-compare")):
        (tmp_path / alias).mkdir()
        (tmp_path / alias / "result.json").write_text(json.dumps({
            "skill": skill, "input_checksum": "sha256:abc123", "data": {},
        }))
    assert pr.get_completed_skills(pr.load_results(tmp_path)) == ["prs", "compare"]


def test_result_without_input_checksum_is_refused(tmp_path):
    (tmp_path / "prs").mkdir()
    (tmp_path / "prs/result.json").write_text('{"skill":"gwas-prs","data":{}}')
    with pytest.raises(ValueError, match="checksum"):
        pr.load_results(tmp_path)
