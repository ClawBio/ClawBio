import gzip
import json
import subprocess
import sys
from pathlib import Path

import pytest
from inline_snapshot import snapshot
from clawbio.common import demo_runner
from hypothesis import given, strategies as st

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import prs_adapt as adapt


def test_alignment_and_missingness():
    assert adapt.dosage("0|1", "C", "T", "T", "C") == 1
    assert adapt.dosage("0|0", "C", "T", "C", "T") == 2
    assert adapt.dosage("./1", "C", "T", "T", "C") is None
    assert adapt.dosage("0|1", "C", "G", "T", "C") is None


def test_known_score_and_orientation():
    variants = [{"id": "rs1", "effect": "T", "other": "C", "weight": 0.4},
                {"id": "rs2", "effect": "G", "other": "A", "weight": -0.2}]
    assert adapt.score_one(variants, ["2", "1"]) == pytest.approx(0.6)
    assert adapt.score_one(variants, ["2", "."]) is None
    assert adapt.contribution(0.75, 0.4) == pytest.approx(0.6)


def test_real_scores_and_evidence():
    fixture = ROOT / "examples/reference.json.gz"
    if not fixture.exists():
        pytest.skip("Prepare the local licensed-data demo cache first")
    data = json.loads(gzip.decompress(fixture.read_bytes()))
    assert len(data["samples"]) == 2504
    for i in [0, 503, 1250, 2503]:
        calls = [v["dosages"][i] for v in data["variants"]]
        expected = sum(v["weight"] * int(n) for v, n in zip(data["variants"], calls))
        assert adapt.score_one(data["variants"], calls) == pytest.approx(expected)
    registry = json.loads((ROOT / "evidence.json").read_text(encoding="utf-8"))
    assert [(b["id"], b["auroc"]) for b in registry["prevalent_t2d"]] == [
        ("PGS000036", 0.56), ("PGS000804", 0.66)]


def test_recalibration_holdout():
    p = [0.2, 0.4, 0.6, 0.8] * 25
    outcomes = [0, 0, 1, 1, 0, 1, 0, 1] * 12 + [0, 0, 1, 1]
    rows = [{"id": str(i), "split": "calibration" if i < 60 else "test",
             "source_probability": str(prob), "outcome": str(y)}
            for i, (prob, y) in enumerate(zip(p, outcomes))]
    first = adapt.evaluate(rows, bootstrap=0)
    for row in rows[60:]:
        row["outcome"] = str(1 - int(row["outcome"]))
    second = adapt.evaluate(rows, bootstrap=0)
    assert first["models"]["intercept_slope"]["fit"] == second["models"]["intercept_slope"]["fit"]
    assert first["models"]["original"]["metrics"]["auroc"] != second["models"]["original"]["metrics"]["auroc"]


def test_offline_replay(tmp_path):
    if not (ROOT / "examples/reference.json.gz").exists():
        pytest.skip("Prepare the local licensed-data demo cache first")
    outputs = [tmp_path / "a", tmp_path / "b"]
    for out in outputs:
        subprocess.run([sys.executable, str(ROOT / "prs_adapt.py"), "--public-demo", "--output", str(out)], check=True)
    assert "$CLAWBIO_ROOT/skills/prs-adapt/prs_adapt.py" in (
        outputs[0] / "reproducibility/commands.sh"
    ).read_text()
    for name in ["report.md", "result.json", "population_scores.svg", "qatar_contributions.tsv"]:
        assert (outputs[0] / name).read_bytes() == (outputs[1] / name).read_bytes()

@given(st.floats(min_value=0, max_value=1), st.floats(min_value=-4, max_value=4))
def test_complementary_allele_expectations(p, weight):
    assert adapt.contribution(p, weight) + adapt.contribution(1 - p, weight) == pytest.approx(2 * weight)


def test_invalid_inputs_and_build():
    with pytest.raises(ValueError, match="build"):
        adapt.compare_frequencies({"build": "GRCh37"}, {"build": "GRCh36"})
    with pytest.raises(ValueError, match="strictly"):
        adapt.evaluate([{"id":"a","outcome":"1","source_probability":"1","split":"test"}])
    with pytest.raises(ValueError, match="family"):
        adapt.evaluate([
            {"id":"a","outcome":"1","source_probability":"0.3","split":"test","family_id":"x"},
            {"id":"b","outcome":"0","source_probability":"0.4","split":"calibration","family_id":"x"},
        ])
    with pytest.raises(ValueError, match="duplicate|Duplicate"):
        v = {"id":"rs1","effect":"A","other":"G","weight":0.2}
        adapt.score_one([v, v], ["0", "1"])


def test_expected_shift_on_same_alleles_and_rows():
    ref = {"build":"GRCh37","total":2,"total_abs_weight":1.2,
           "samples":[["a","CEU","EUR"],["b","CEU","EUR"]],
           "variants":[{"id":"rs1","chr":"1","pos":15,"effect":"A","other":"G","weight":0.4,"dosages":"02"}]}
    target = {"build":"GRCh38","catalog_grch38":{"rs1":17},"source":{},"ascertainment":"test",
              "variants":[{"id":"rs1","chr":"1","pos":17,"effect":"G","other":"A","frequency":0.2,"beta":0.9}]}
    summary, rows, scores = adapt.compare_frequencies(ref,target)
    assert summary["row_coverage"] == 0.5
    assert rows[0]["target_eaf"] == pytest.approx(0.8)
    assert rows[0]["target_beta_aligned"] == -0.9
    assert rows[0]["shift"] == pytest.approx(0.24)
    assert scores[0][-1] == pytest.approx(-0.64)


def test_verified_public_demo(tmp_path):
    if not (ROOT / "examples/reference.json.gz").exists():
        pytest.skip("Prepare the local licensed-data demo cache first")
    adapt.main(["--public-demo","--output",str(tmp_path),"--bootstrap","0"])
    data = json.loads((tmp_path / "result.json").read_text())["data"]
    ref, target, outcome = (data[k] for k in ("reference","target","outcomes"))
    assert (ref["scored"], ref["matched_rows"], ref["missing_rows"], target["variants"]) == (2504,574,8,50)
    assert target["target_expected_partial_score"] == pytest.approx(2.77657, abs=0.00001)
    assert outcome["models"]["original"]["metrics"]["auroc"] == pytest.approx(0.64773421)
    assert outcome["models"]["intercept_slope"]["metrics"]["brier"] == pytest.approx(0.20510965)


def test_raw_score_model_and_tied_metrics():
    rows = [
        {"id": str(i), "split": "calibration" if i < 40 else "test",
         "score": str(i % 5), "outcome": str((i // 5) % 2)} for i in range(60)
    ]
    result = adapt.evaluate(rows, bootstrap=0)
    assert list(result["models"]) == ["local_logistic"]
    assert result["models"]["local_logistic"]["metrics"]["brier"] == pytest.approx(0.25)
    assert result["models"]["local_logistic"]["metrics"]["auroc"] == pytest.approx(0.50)
    assert result["models"]["local_logistic"]["metrics"]["auprc"] == pytest.approx(0.50)


@pytest.mark.parametrize("variant, message", [
    ({"ref": "C", "alt": "G"}, "alleles"),
    ({"ref": "C", "alt": "A,T"}, "alleles"),
])
def test_reference_rejects_incompatible_or_multiallelic(variant, message):
    row = {"id": "r1", "chr": "1", "pos": 20, "effect": "A", "other": "C", "weight": 0.4}
    with pytest.raises(ValueError, match=message):
        adapt.validate_reference_records({"samples": [], "variants": [row | variant]})


def test_reference_rejects_duplicate_positions():
    row = {"id": "r1", "chr": "1", "pos": 20, "effect": "A", "other": "C", "ref": "C", "alt": "A"}
    with pytest.raises(ValueError, match="Duplicate"):
        adapt.validate_reference_records({"samples": [], "variants": [row, row | {"id": "r2"}]})


def test_phase3_population_assignments():
    from prepare_public_data import PANEL
    with pytest.raises(ValueError, match="Phase 3 population label"):
        adapt.validate_reference_records({"samples": [["id", "CEU", "AFR"]], "variants": [],
                                          "sources": {"panel": {"url": PANEL}}})
    with pytest.raises(ValueError, match="conflicting"):
        adapt.validate_reference_records({"samples": [["a", "X", "A"], ["b", "X", "B"]], "variants": []})


@pytest.mark.parametrize("value", [-0.1, 1.1, float("nan")])
def test_invalid_target_frequency_fails_even_if_unmatched(value):
    with pytest.raises(ValueError, match="frequency|finite"):
        adapt.compare_frequencies({"build": "GRCh37", "variants":[]}, {
            "build": "GRCh37", "variants": [{"id":"rs1", "frequency": value}],
        })


def test_cross_build_mapping_required():
    with pytest.raises(ValueError, match="coordinate mapping"):
        adapt.compare_frequencies({"build":"GRCh37"},{"build":"GRCh38","variants":[]})


def test_invalid_dosage_is_distinct_from_missing():
    row = {"id":"r1","effect":"A","other":"C","weight":0.4}
    assert adapt.score_one([row], ["."]) is None
    with pytest.raises(ValueError, match="dosage"):
        adapt.score_one([row], ["3"])


def test_low_calibration_counts_and_missing_outcomes():
    def rows(train_size):
        return [{"id": str(i), "split":"calibration" if i<train_size else "test",
                 "outcome":str((i//2)%2), "source_probability":str(0.3 + (i%2)*0.4)}
                for i in range(train_size+8)]
    with pytest.raises(ValueError, match="Insufficient"):
        adapt.evaluate(rows(8))
    sample = rows(24)
    res = adapt.evaluate(sample, bootstrap=0)
    assert list(res["models"]) == ["original", "intercept_only"]
    assert "intercept_slope" in res["skipped"]
    sample[0].pop("outcome")
    with pytest.raises(ValueError, match="binary outcome"):
        adapt.evaluate(sample)


@pytest.mark.demo_snapshot
def test_synthetic_demo_snapshot(tmp_path):
    assert demo_runner.demo_outputs("prs-adapt", tmp_path) == snapshot({'report.md': """\
# PRS-Adapt synthetic demo

Fictional genotypes, weights and frequencies. No outcomes or Qatar data.

- Fictional samples scored: 3
- Aligned target loci: 1
- Expected target partial score: 0.750
- Target minus reference on aligned loci: 0.250

ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.
""", 'result.json': """\
{
  "skill": "prs-adapt",
  "version": "0.1.0",
  "input_checksum": "",
  "datasets": {
    "synthetic.json": "2d961142f05a1b52b34ec099b042509cd1c7f5b289ceb318c0fb082d0ade3142"
  },
  "summary": {
    "mode": "synthetic_demo"
  },
  "data": {
    "scored": 3,
    "aligned_loci": 1,
    "target_expected_partial_score": 0.75,
    "target_minus_reference": 0.25
  }
}
"""})
