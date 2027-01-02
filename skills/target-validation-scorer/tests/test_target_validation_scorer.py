"""Tests for target-validation-scorer — evidence-grounded target validation."""

import json
import sys
from pathlib import Path

import pytest
from hypothesis import given, example, settings, strategies as st

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from target_validation_scorer import (
    DIMENSION_MAX_SCORES,
    MAX_RAW_SCORE,
    score_disease_association,
    score_druggability,
    score_chemical_matter,
    score_clinical_precedent,
    score_structural_data,
    compute_safety_penalty,
    decide,
    build_rationale,
    validate_target,
    validate_input,
    InvalidInputError,
    generate_report,
    main,
    DEMO_DATA,
)

from inline_snapshot import snapshot
from clawbio.common import demo_runner


# ---------------------------------------------------------------------------
# score_disease_association
# ---------------------------------------------------------------------------

class TestScoreDiseaseAssociation:
    def test_none_input(self):
        r = score_disease_association(None)
        assert r["score"] is None
        assert r["confidence"] == "low"

    def test_high_score(self):
        r = score_disease_association({"overall_score": 0.8})
        assert r["score"] == 20
        assert r["confidence"] == "high"

    def test_medium_score(self):
        r = score_disease_association({"overall_score": 0.5})
        assert r["score"] == 10
        assert r["confidence"] == "medium"

    def test_low_score(self):
        r = score_disease_association({"overall_score": 0.2})
        assert r["score"] == 0
        assert r["confidence"] == "low"

    def test_boundary_0_7(self):
        r = score_disease_association({"overall_score": 0.7})
        assert r["score"] == 20

    def test_boundary_0_4(self):
        r = score_disease_association({"overall_score": 0.4})
        assert r["score"] == 10


# ---------------------------------------------------------------------------
# score_druggability
# ---------------------------------------------------------------------------

class TestScoreDruggability:
    def test_none_input(self):
        r = score_druggability(None)
        assert r["score"] is None

    def test_kinase_class(self):
        r = score_druggability({"target_class": "kinase", "known_ligands": 0})
        assert r["score"] == 10

    def test_unknown_class(self):
        r = score_druggability({"target_class": "transporter", "known_ligands": 0})
        assert r["score"] == 5

    def test_empty_class(self):
        r = score_druggability({"target_class": "", "known_ligands": 0})
        assert r["score"] == 0

    def test_ligand_tiers(self):
        assert score_druggability({"target_class": "", "known_ligands": 5})["score"] == 1
        assert score_druggability({"target_class": "", "known_ligands": 50})["score"] == 3
        assert score_druggability({"target_class": "", "known_ligands": 200})["score"] == 5
        assert score_druggability({"target_class": "", "known_ligands": 600})["score"] == 6

    def test_cap_at_20(self):
        r = score_druggability({"target_class": "kinase", "known_ligands": 1000})
        assert r["score"] == 16  # 10 + 6, under cap

    def test_gpcr_class(self):
        r = score_druggability({"target_class": "GPCR", "known_ligands": 0})
        assert r["score"] == 10


# ---------------------------------------------------------------------------
# score_chemical_matter
# ---------------------------------------------------------------------------

class TestScoreChemicalMatter:
    def test_none_input(self):
        r = score_chemical_matter(None)
        assert r["score"] is None

    def test_high_compounds(self):
        r = score_chemical_matter({"bioactive_compounds": 600, "compounds_sub_100nM": 60})
        assert r["score"] == 15  # 8 + 7

    def test_medium_compounds(self):
        r = score_chemical_matter({"bioactive_compounds": 200, "compounds_sub_100nM": 20})
        assert r["score"] == 11  # 6 + 5

    def test_low_compounds(self):
        r = score_chemical_matter({"bioactive_compounds": 5, "compounds_sub_100nM": 1})
        assert r["score"] == 4  # 1 + 3

    def test_zero_compounds(self):
        r = score_chemical_matter({"bioactive_compounds": 0, "compounds_sub_100nM": 0})
        assert r["score"] == 0


# ---------------------------------------------------------------------------
# score_clinical_precedent
# ---------------------------------------------------------------------------

class TestScoreClinicalPrecedent:
    def test_none_input(self):
        r = score_clinical_precedent(None)
        assert r["score"] is None

    def test_phase_1_plus(self):
        r = score_clinical_precedent({"max_phase": 2})
        assert r["score"] == 20
        assert r["confidence"] == "high"

    def test_trials_but_no_phase(self):
        r = score_clinical_precedent({"max_phase": 0, "trials_active": 3})
        assert r["score"] == 10

    def test_nothing(self):
        r = score_clinical_precedent({"max_phase": 0, "trials_active": 0, "trials_completed": 0})
        assert r["score"] == 0


# ---------------------------------------------------------------------------
# score_structural_data
# ---------------------------------------------------------------------------

class TestScoreStructuralData:
    def test_none_input(self):
        r = score_structural_data(None)
        assert r["score"] is None

    def test_full_structural(self):
        r = score_structural_data({
            "pdb_structures": 5,
            "co_crystal_ligands": True,
            "best_resolution_A": 1.8,
        })
        assert r["score"] == 20
        assert r["confidence"] == "high"

    def test_pdb_only(self):
        r = score_structural_data({
            "pdb_structures": 1,
            "co_crystal_ligands": False,
            "best_resolution_A": 3.5,
        })
        assert r["score"] == 10

    def test_alphafold_only(self):
        r = score_structural_data({
            "pdb_structures": 0,
            "alphafold_available": True,
        })
        assert r["score"] == 10

    def test_nothing(self):
        r = score_structural_data({
            "pdb_structures": 0,
            "alphafold_available": False,
        })
        assert r["score"] == 0


# ---------------------------------------------------------------------------
# compute_safety_penalty
# ---------------------------------------------------------------------------

class TestComputeSafetyPenalty:
    def test_empty_signals(self):
        total, flags = compute_safety_penalty([])
        assert total == 0
        assert flags == []

    def test_none_signals(self):
        total, flags = compute_safety_penalty(None)
        assert total == 0

    def test_single_penalty(self):
        total, flags = compute_safety_penalty([
            {"risk": "hepatotoxicity", "penalty": -10, "tier": "T2", "evidence": "rat study"}
        ])
        assert total == -10
        assert len(flags) == 1
        assert flags[0]["risk"] == "hepatotoxicity"

    def test_multiple_penalties_accumulate(self):
        total, _ = compute_safety_penalty([
            {"risk": "a", "penalty": -5},
            {"risk": "b", "penalty": -8},
        ])
        assert total == -13


# ---------------------------------------------------------------------------
# decide
# ---------------------------------------------------------------------------

class TestDecide:
    def test_go(self):
        decision, _ = decide(80)
        assert decision == "GO"

    def test_conditional_go(self):
        decision, _ = decide(60)
        assert decision == "CONDITIONAL_GO"

    def test_review(self):
        decision, _ = decide(30)
        assert decision == "REVIEW"

    def test_no_go(self):
        decision, _ = decide(10)
        assert decision == "NO_GO"

    def test_boundary_75(self):
        decision, _ = decide(75)
        assert decision == "GO"

    def test_boundary_50(self):
        decision, _ = decide(50)
        assert decision == "CONDITIONAL_GO"

    def test_boundary_25(self):
        decision, _ = decide(25)
        assert decision == "REVIEW"

    def test_zero(self):
        decision, _ = decide(0)
        assert decision == "NO_GO"


# ---------------------------------------------------------------------------
# build_rationale
# ---------------------------------------------------------------------------

class TestBuildRationale:
    def test_includes_decision(self):
        sub = {"dim1": {"score": 18}, "dim2": {"score": 5}, "dim3": {"score": None}}
        text = build_rationale("TGFBR1", "IPF", sub, [], "GO")
        assert "GO" in text

    def test_includes_strong_and_weak(self):
        sub = {"strong_dim": {"score": 16}, "weak_dim": {"score": 3}}
        text = build_rationale("T", "D", sub, [], "REVIEW")
        assert "Strong evidence" in text
        assert "Weak evidence" in text

    def test_includes_safety_concerns(self):
        flags = [{"risk": "cardiotoxicity", "penalty": -15}]
        text = build_rationale("T", "D", {"d": {"score": 10}}, flags, "NO_GO")
        assert "cardiotoxicity" in text


# ---------------------------------------------------------------------------
# validate_target (integration)
# ---------------------------------------------------------------------------

class TestValidateTarget:
    def test_with_demo_data(self):
        data = json.loads(DEMO_DATA.read_text())
        result = validate_target(data)
        assert result["target"] == data["target"]
        assert "decision" in result
        assert result["decision"] in ("GO", "CONDITIONAL_GO", "REVIEW", "NO_GO")
        assert result["adjusted_score"] >= 0
        assert result["raw_score"] == sum(
            v["score"] for v in result["sub_scores"].values() if v["score"] is not None
        )

    def test_all_none_evidence(self):
        result = validate_target({"target": "X", "evidence": {}})
        assert result["raw_score"] == 0
        assert result["decision"] == "NO_GO"


# ---------------------------------------------------------------------------
# generate_report
# ---------------------------------------------------------------------------

class TestGenerateReport:
    def test_report_structure(self, tmp_path):
        data = json.loads(DEMO_DATA.read_text())
        result = validate_target(data)
        report_path = generate_report(result, tmp_path)
        text = report_path.read_text()
        assert "# Target Validation Report" in text
        assert "Scoring summary" in text
        assert "Sub-scores" in text
        assert "Rationale" in text
        assert "research and educational tool" in text

    def test_creates_output_dir(self, tmp_path):
        result = validate_target({"target": "T", "evidence": {}})
        out = tmp_path / "new_dir"
        path = generate_report(result, out)
        assert path.exists()

    def test_report_uses_91_point_scale_and_dimension_maxima(self, tmp_path):
        """Contract check (issue #1167): report must reflect actual 91-point and per-dimension maxima."""
        data = json.loads(DEMO_DATA.read_text())
        result = validate_target(data)
        text = generate_report(result, tmp_path).read_text()
        assert "/ 100" not in text
        assert f"{result['raw_score']} / 91" in text
        assert "| Druggability | 16 / 16 |" in text
        assert "| Chemical Matter | 15 / 15 |" in text
        assert "| Disease Association | 20 / 20 |" in text
        assert "| Clinical Precedent | 20 / 20 |" in text
        assert "| Structural Data | 20 / 20 |" in text


# ---------------------------------------------------------------------------
# validate_input (required input)
# ---------------------------------------------------------------------------

class TestValidateInput:
    def test_empty_object_raises(self):
        with pytest.raises(InvalidInputError, match="`target` is required"):
            validate_input({})

    def test_missing_target_raises(self):
        with pytest.raises(InvalidInputError, match="`target` is required"):
            validate_input({"evidence": {"druggability": {"target_class": "kinase"}}})

    def test_unknown_target_raises(self):
        with pytest.raises(InvalidInputError, match="not `unknown`"):
            validate_input({"target": "unknown", "evidence": {"druggability": {"target_class": "kinase"}}})

    def test_missing_evidence_raises(self):
        with pytest.raises(InvalidInputError, match="`evidence` is required"):
            validate_input({"target": "TGFBR1"})

    def test_empty_evidence_raises(self):
        with pytest.raises(InvalidInputError, match="at least one of"):
            validate_input({"target": "TGFBR1", "evidence": {}})

    def test_metadata_only_evidence_raises(self):
        data = {
            "target": "TGFBR1",
            "evidence": {"druggability": {"source": "ChEMBL", "detail": "", "tier": "T1"}},
        }
        with pytest.raises(InvalidInputError, match="not just empty containers"):
            validate_input(data)

    def test_unrecognized_category_raises(self):
        data = {"target": "TGFBR1", "evidence": {"unrelated": {"overall_score": 0.9}}}
        with pytest.raises(InvalidInputError, match="not just empty containers"):
            validate_input(data)

    def test_demo_input_accepted(self):
        assert validate_input(json.loads(DEMO_DATA.read_text()))["target"] == "TGFBR1"

    def test_one_usable_dimension_is_enough(self):
        data = {"target": "TGFBR1", "evidence": {"druggability": {"target_class": "kinase"}}}
        assert validate_input(data) is data

    def test_cli_refuses_empty_json(self, tmp_path):
        input_path = tmp_path / "empty.json"
        input_path.write_text("{}\n")
        output_dir = tmp_path / "out"
        with pytest.raises(SystemExit) as exc:
            main(["--input", str(input_path), "--output", str(output_dir)])
        assert exc.value.code == 2
        assert not output_dir.exists()


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("target-validation-scorer", tmp_path) == snapshot({'report.md': """\
# Target Validation Report

**Target**: TGFBR1
**Disease**: idiopathic pulmonary fibrosis
**Generated**: <TIMESTAMP>

## Scoring summary

| Metric | Value |
|--------|-------|
| Raw score | 91 / 91 |
| Safety penalty | -17 |
| **Adjusted score** | **74** |
| **Decision** | **CONDITIONAL_GO** |

## Sub-scores

| Dimension | Score | Confidence | Source |
|-----------|-------|------------|--------|
| Disease Association | 20 / 20 | high | Open Targets |
| Druggability | 16 / 16 | high | ChEMBL + UniProt |
| Chemical Matter | 15 / 15 | high | ChEMBL |
| Clinical Precedent | 20 / 20 | high | ChEMBL + ClinicalTrials.gov |
| Structural Data | 20 / 20 | high | PDB + AlphaFold |

## Safety flags

- **TGF-beta systemic pathway involvement** (penalty: -17, tier: T1)
  - Evidence: TGF-beta signaling regulates immune homeostasis, wound healing, and tumor suppression. Complete pathway inhibition in preclinical models caused cardiac valve lesions and immune dysregulation.
  - Mitigation: Selective ALK5 inhibition over ALK4/ALK7. Controlled exposure via intermittent dosing. Safety-first compound design prioritizing selectivity.
- **Tumor promotion concern** (penalty: 0, tier: T2)
  - Evidence: TGF-beta has dual role: tumor suppressor in early stages, tumor promoter in late stages. Long-term ALK5 inhibition has theoretical cancer risk, but no confirmed clinical signal to date.
  - Mitigation: Monitor for neoplasia in long-term studies. Consider indication-specific benefit-risk.

## Rationale

Strong evidence in: disease association, druggability, chemical matter, clinical precedent, structural data. Safety concerns: TGF-beta systemic pathway involvement. Decision: CONDITIONAL_GO for idiopathic pulmonary fibrosis. Required mitigation: Selective ALK5 inhibition over ALK4/ALK7. Controlled exposure via intermittent dosing. Safety-first compound design prioritizing selectivity.

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*\
""", 'validation_report.json': """\
{
  "target": "TGFBR1",
  "disease": "idiopathic pulmonary fibrosis",
  "raw_score": 91,
  "max_raw_score": 91,
  "safety_penalty": -17,
  "adjusted_score": 74,
  "decision": "CONDITIONAL_GO",
  "decision_meaning": "Proceed with explicit risk mitigation plan",
  "sub_scores": {
    "disease_association": {
      "score": 20,
      "max_score": 20,
      "confidence": "high",
      "source": "Open Targets",
      "detail": "Strong genetic and literature evidence linking TGFBR1 to IPF pathogenesis via TGF-beta-driven fibroblast activation and extracellular matrix deposition."
    },
    "druggability": {
      "score": 16,
      "max_score": 16,
      "confidence": "high",
      "source": "ChEMBL + UniProt",
      "detail": "Serine/threonine kinase receptor. Well-established kinase target class with extensive medicinal chemistry precedent."
    },
    "chemical_matter": {
      "score": 15,
      "max_score": 15,
      "confidence": "high",
      "source": "ChEMBL",
      "detail": "Substantial chemical matter exists. Multiple chemotypes with sub-100nM potency. Hinge binder motifs well characterized."
    },
    "clinical_precedent": {
      "score": 20,
      "max_score": 20,
      "confidence": "high",
      "source": "ChEMBL + ClinicalTrials.gov",
      "detail": "Multiple ALK5 inhibitors have reached Phase II-III. Galunisertib tested in IPF (Phase II). Vactosertib in clinical trials for fibrotic diseases."
    },
    "structural_data": {
      "score": 20,
      "max_score": 20,
      "confidence": "high",
      "source": "PDB + AlphaFold",
      "detail": "Multiple co-crystal structures available (e.g. PDB 1VJY). Hinge region well resolved. Suitable for structure-based drug design."
    }
  },
  "safety_flags": [
    {
      "risk": "TGF-beta systemic pathway involvement",
      "penalty": -17,
      "tier": "T1",
      "evidence": "TGF-beta signaling regulates immune homeostasis, wound healing, and tumor suppression. Complete pathway inhibition in preclinical models caused cardiac valve lesions and immune dysregulation.",
      "mitigation": "Selective ALK5 inhibition over ALK4/ALK7. Controlled exposure via intermittent dosing. Safety-first compound design prioritizing selectivity."
    },
    {
      "risk": "Tumor promotion concern",
      "penalty": 0,
      "tier": "T2",
      "evidence": "TGF-beta has dual role: tumor suppressor in early stages, tumor promoter in late stages. Long-term ALK5 inhibition has theoretical cancer risk, but no confirmed clinical signal to date.",
      "mitigation": "Monitor for neoplasia in long-term studies. Consider indication-specific benefit-risk."
    }
  ],
  "evidence": [
    {
      "type": "disease_association",
      "source": "Open Targets",
      "detail": "Strong genetic and literature evidence linking TGFBR1 to IPF pathogenesis via TGF-beta-driven fibroblast activation and extracellular matrix deposition.",
      "tier": "T1",
      "confidence": "high"
    },
    {
      "type": "druggability",
      "source": "ChEMBL + UniProt",
      "detail": "Serine/threonine kinase receptor. Well-established kinase target class with extensive medicinal chemistry precedent.",
      "tier": "T1",
      "confidence": "high"
    },
    {
      "type": "chemical_matter",
      "source": "ChEMBL",
      "detail": "Substantial chemical matter exists. Multiple chemotypes with sub-100nM potency. Hinge binder motifs well characterized.",
      "tier": "T1",
      "confidence": "high"
    },
    {
      "type": "clinical_precedent",
      "source": "ChEMBL + ClinicalTrials.gov",
      "detail": "Multiple ALK5 inhibitors have reached Phase II-III. Galunisertib tested in IPF (Phase II). Vactosertib in clinical trials for fibrotic diseases.",
      "tier": "T1",
      "confidence": "high"
    },
    {
      "type": "structural_data",
      "source": "PDB + AlphaFold",
      "detail": "Multiple co-crystal structures available (e.g. PDB 1VJY). Hinge region well resolved. Suitable for structure-based drug design.",
      "tier": "T1",
      "confidence": "high"
    }
  ],
  "rationale": "Strong evidence in: disease association, druggability, chemical matter, clinical precedent, structural data. Safety concerns: TGF-beta systemic pathway involvement. Decision: CONDITIONAL_GO for idiopathic pulmonary fibrosis. Required mitigation: Selective ALK5 inhibition over ALK4/ALK7. Controlled exposure via intermittent dosing. Safety-first compound design prioritizing selectivity.",
  "retrieved_at": "<TIMESTAMP>"
}\
"""})


# Synthetic inputs; contract: SKILL.md "Safety Penalties (applied after scoring)".


@given(st.floats(min_value=0, exclude_min=True, allow_infinity=False))
@example(55.0)
def test_positive_safety_penalty_rejected(penalty):
    with pytest.raises(ValueError, match="penalty"):
        validate_target({"target": "SYNTHETIC", "evidence": {
            "disease_association": {"overall_score": 0.7},
            "safety_signals": [{"penalty": penalty}],
        }})


@pytest.mark.parametrize("penalty", [float("nan"), float("inf"), -float("inf"), True, False, "-10", None])
def test_invalid_safety_penalty_rejected(penalty):
    with pytest.raises(ValueError, match="penalty"):
        compute_safety_penalty([{"penalty": penalty}])


@pytest.mark.parametrize("penalty, expected", [(0, 20), (-10, 10), (-0.5, 19.5), (-30, 0)])
def test_valid_safety_deductions(penalty, expected):
    """SKILL.md: association >=0.7 is 20; safety deductions reduce that score."""
    result = validate_target({"target": "SYNTHETIC", "evidence": {
        "disease_association": {"overall_score": 0.7},
        "safety_signals": [{"penalty": penalty}],
    }})
    assert result["adjusted_score"] == pytest.approx(expected)
    assert result["decision"] == "NO_GO"


def test_positive_penalty_cannot_be_hidden_by_deduction():
    with pytest.raises(ValueError, match="penalty"):
        compute_safety_penalty([{"penalty": -100}, {"penalty": 55}])


@pytest.mark.parametrize("penalty", [10, 55, 100])
def test_cli_rejects_positive_penalty_without_report(tmp_path, penalty):
    import subprocess
    input_path = tmp_path / "input.json"
    output = tmp_path / "report"
    input_path.write_text(json.dumps({"target": "SYNTHETIC", "evidence": {
        "disease_association": {"overall_score": 0.7},
        "safety_signals": [{"penalty": penalty}],
    }}))
    script = Path(__file__).resolve().parents[1] / "target_validation_scorer.py"
    run = subprocess.run([sys.executable, str(script), "--input", str(input_path),
                          "--output", str(output)], capture_output=True, text=True)
    assert run.returncode == 2
    assert "penalty" in run.stderr
    assert "Traceback" not in run.stderr
    assert not output.exists()


# ---------------------------------------------------------------------------
# Scoring contract & property-based tests (issue #1167)
# ---------------------------------------------------------------------------

class TestScoringContract:
    def test_dimension_maxima_sum_to_91(self):
        """Known-answer contract from issue #1167: 20 + 16 + 15 + 20 + 20 = 91."""
        assert DIMENSION_MAX_SCORES == {
            "disease_association": 20,
            "druggability": 16,
            "chemical_matter": 15,
            "clinical_precedent": 20,
            "structural_data": 20,
        }
        assert MAX_RAW_SCORE == 91

    def test_maximal_evidence_reaches_91(self):
        result = validate_target({
            "target": "SYNTHETIC",
            "evidence": {
                "disease_association": {"overall_score": 1.0},
                "druggability": {"target_class": "kinase", "known_ligands": 1_000_000},
                "chemical_matter": {"bioactive_compounds": 1_000_000, "compounds_sub_100nM": 1_000_000},
                "clinical_precedent": {"max_phase": 4},
                "structural_data": {"pdb_structures": 1, "co_crystal_ligands": True, "best_resolution_A": 2.0},
            },
        })
        assert result["max_raw_score"] == 91
        assert result["raw_score"] == 91
        assert {k: v["score"] for k, v in result["sub_scores"].items()} == DIMENSION_MAX_SCORES
        assert {k: v["max_score"] for k, v in result["sub_scores"].items()} == DIMENSION_MAX_SCORES

    def test_cli_stdout_uses_91_point_scale(self, tmp_path, capsys):
        main(["--demo", "--output", str(tmp_path)])
        out = capsys.readouterr().out
        assert "/ 100" not in out
        assert "91 / 91" in out
        assert "16 / 16" in out
        assert "15 / 15" in out

    @settings(deadline=None)
    @given(
        overall=st.floats(min_value=0.0, max_value=1.0, allow_nan=False),
        target_class=st.sampled_from(["", "transporter", "kinase", "gpcr", "protease"]),
        known_ligands=st.integers(min_value=0, max_value=10_000),
        bioactive=st.integers(min_value=0, max_value=10_000),
        potent=st.integers(min_value=0, max_value=1_000),
        max_phase=st.integers(min_value=0, max_value=4),
        pdb_count=st.integers(min_value=0, max_value=20),
        cocrystal=st.booleans(),
        resolution=st.floats(min_value=0.5, max_value=5.0, allow_nan=False),
        alphafold=st.booleans(),
    )
    def test_scores_bounded_by_dimension_maxima(
        self, overall, target_class, known_ligands, bioactive, potent,
        max_phase, pdb_count, cocrystal, resolution, alphafold,
    ):
        result = validate_target({
            "target": "PROP",
            "evidence": {
                "disease_association": {"overall_score": overall},
                "druggability": {"target_class": target_class, "known_ligands": known_ligands},
                "chemical_matter": {"bioactive_compounds": bioactive, "compounds_sub_100nM": potent},
                "clinical_precedent": {"max_phase": max_phase},
                "structural_data": {
                    "pdb_structures": pdb_count,
                    "co_crystal_ligands": cocrystal,
                    "best_resolution_A": resolution,
                    "alphafold_available": alphafold,
                },
            },
        })
        assert 0 <= result["raw_score"] <= MAX_RAW_SCORE
        for dim, obj in result["sub_scores"].items():
            assert 0 <= obj["score"] <= DIMENSION_MAX_SCORES[dim]

    @given(
        target_class=st.sampled_from(["", "other", "kinase"]),
        lig_lo=st.integers(min_value=0, max_value=1000),
        lig_delta=st.integers(min_value=0, max_value=1000),
        bio_lo=st.integers(min_value=0, max_value=1000),
        bio_delta=st.integers(min_value=0, max_value=1000),
        pot_lo=st.integers(min_value=0, max_value=200),
        pot_delta=st.integers(min_value=0, max_value=200),
    )
    def test_druggability_and_chemical_matter_monotonic(
        self, target_class, lig_lo, lig_delta, bio_lo, bio_delta, pot_lo, pot_delta,
    ):
        assert (
            score_druggability({"target_class": target_class, "known_ligands": lig_lo})["score"]
            <= score_druggability({"target_class": target_class, "known_ligands": lig_lo + lig_delta})["score"]
        )
        assert (
            score_chemical_matter({"bioactive_compounds": bio_lo, "compounds_sub_100nM": pot_lo})["score"]
            <= score_chemical_matter({"bioactive_compounds": bio_lo + bio_delta, "compounds_sub_100nM": pot_lo + pot_delta})["score"]
        )
