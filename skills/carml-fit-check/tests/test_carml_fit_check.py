"""Tests for carml-fit-check. Written before the implementation (red/green TDD)."""
from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("carml_fit_check", SKILL_DIR / "carml_fit_check.py")
pfc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pfc)


def V(rsid, ea, oa, w, chrom="1", pos=1):
    return {"rsid": rsid, "chr": chrom, "pos": pos, "effect_allele": ea, "other_allele": oa, "weight": w}


# ----------------------------------------------------------- allele orientation --
def test_af_for_effect_allele_handles_flip_and_complement():
    # table counts the other allele -> 1 - af
    assert pfc.af_for_effect_allele(0.3, "G", "A", "G") == pytest.approx(0.7)
    # table counts the effect allele
    assert pfc.af_for_effect_allele(0.3, "A", "A", "G") == pytest.approx(0.3)
    # strand complement of the effect allele, non-palindromic
    assert pfc.af_for_effect_allele(0.3, "T", "A", "G") == pytest.approx(0.3)
    # palindromic A/T with a complement-only match is unusable
    assert pfc.af_for_effect_allele(0.3, "T", "A", "T") == pytest.approx(0.7)  # exact other-allele match is fine
    assert pfc.af_for_effect_allele(0.3, "C", "A", "G") == pytest.approx(0.7)  # complement of the other allele
    assert pfc.af_for_effect_allele(0.3, "TTA", "A", "G") is None  # unrelated allele


# ----------------------------------------------------------- fit metrics --------
def test_known_answer_variance_ratio_and_dead_weight():
    variants = [V("rs1", "A", "G", 1.0), V("rs2", "C", "T", 1.0)]
    ref = {"rs1": 0.5, "rs2": 0.5}
    tgt = {"rs1": 0.5, "rs2": 0.0}          # rs2 absent in target
    m = pfc.fit_metrics(variants, ref, tgt, rare_maf=0.01)
    # var contributions: ref 0.25+0.25, target 0.25+0
    assert m["variance_ratio"] == pytest.approx(0.5)
    assert m["dead_weight"] == pytest.approx(0.5)
    assert m["af_coverage"] == pytest.approx(1.0)


def test_af_coverage_counts_missing_frequencies():
    variants = [V("rs1", "A", "G", 3.0), V("rs2", "C", "T", 1.0)]
    m = pfc.fit_metrics(variants, {"rs1": 0.2}, {"rs1": 0.2}, rare_maf=0.01)
    assert m["af_coverage"] == pytest.approx(0.75)
    assert m["variance_ratio"] == pytest.approx(1.0)


@settings(max_examples=60, deadline=None)
@given(st.lists(st.tuples(st.floats(0.02, 0.98), st.floats(-2, 2).filter(lambda x: abs(x) > 1e-3)),
                min_size=1, max_size=30),
       st.floats(0.1, 10))
def test_property_ratio_is_one_when_target_equals_reference_and_scale_free(rows, scale):
    variants = [V(f"rs{i}", "A", "G", w) for i, (_, w) in enumerate(rows)]
    afs = {f"rs{i}": p for i, (p, _) in enumerate(rows)}
    m = pfc.fit_metrics(variants, afs, afs, rare_maf=0.01)
    assert m["variance_ratio"] == pytest.approx(1.0)
    scaled = [dict(v, weight=v["weight"] * scale) for v in variants]
    m2 = pfc.fit_metrics(scaled, afs, afs, rare_maf=0.01)
    assert m2["variance_ratio"] == pytest.approx(m["variance_ratio"])
    assert 0.0 <= m["dead_weight"] <= 1.0


# ----------------------------------------------------------- verdicts -----------
@pytest.mark.parametrize("cov,dead,ratio,expected", [
    (0.95, 0.01, 0.95, "GREEN"),
    (0.95, 0.10, 0.70, "AMBER"),
    (0.95, 0.30, 0.90, "RED"),
    (0.95, 0.01, 0.40, "RED"),
    (0.30, 0.00, 1.00, "INSUFFICIENT"),
])
def test_verdict_rules(cov, dead, ratio, expected):
    assert pfc.verdict(cov, dead, ratio, bim_weight=None) == expected


def test_low_bim_weight_downgrades():
    assert pfc.verdict(0.95, 0.01, 0.95, bim_weight=0.80) == "AMBER"
    assert pfc.verdict(0.95, 0.01, 0.95, bim_weight=0.50) == "RED"


# ----------------------------------------------------------- harmonisation ------
def test_harmonise_to_bim_statuses():
    bim = {"rs1": ("A", "G"), "rs2": ("C", "T"), "rs3": ("A", "T"), "rs4": ("C", "G")}
    variants = [V("rs1", "G", "A", 1.0),   # matched, effect = bim A2
                V("rs2", "G", "A", 1.0),   # strand flip of C/T
                V("rs3", "A", "T", 1.0),   # palindromic -> excluded
                V("rs5", "A", "G", 1.0)]   # missing
    h = pfc.harmonise_to_bim(variants, bim)
    assert h["status_counts"] == {"matched": 1, "strand_flip": 1, "palindromic_excluded": 1, "missing": 1}
    assert h["fraction_abs_weight_matched"] == pytest.approx(0.5)


# ----------------------------------------------------------- end to end ---------
def test_demo_writes_output_contract(tmp_path):
    rc = pfc.main(["--demo", "--output", str(tmp_path)])
    assert rc == 0
    for f in ("report.md", "result.json", "tables/fit_summary.tsv", "tables/variant_flags.tsv",
              "tables/composite_score.tsv", "figures/fit_heatmap.png",
              "reproducibility/commands.sh", "reproducibility/checksums.sha256"):
        assert (tmp_path / f).exists(), f
    res = json.loads((tmp_path / "result.json").read_text())
    assert res["skill"] == "carml-fit-check"
    rows = res["data"]["fit"]
    assert {r["verdict"] for r in rows} <= {"GREEN", "AMBER", "RED", "INSUFFICIENT"}
    report = (tmp_path / "report.md").read_text()
    assert "SYNTHETIC" in report
    assert "not a medical device" in report
    assert str(tmp_path) not in report  # no absolute paths in shared outputs


def test_demo_ranks_multiancestry_score_above_european_only_in_african_population(tmp_path):
    pfc.main(["--demo", "--output", str(tmp_path)])
    rows = json.loads((tmp_path / "result.json").read_text())["data"]["fit"]
    east = {r["score"]: r for r in rows if r["population"] == "EAST_AFRICA"}
    assert east["SYNTH_LDL_MULTI"]["variance_ratio"] > east["SYNTH_LDL_EURO"]["variance_ratio"]
    assert east["SYNTH_LDL_EURO"]["dead_weight"] > east["SYNTH_LDL_MULTI"]["dead_weight"]


# ── Demo output snapshot ──────────────────────────────────────────────────────
# Fails when a code change alters any demo number. If the change is intended,
# run `pytest skills/carml-fit-check/tests --inline-snapshot=fix`.
from inline_snapshot import snapshot  # noqa: E402

from clawbio.common import demo_runner  # noqa: E402


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    out = demo_runner.demo_outputs("carml-fit-check", tmp_path)
    assert out["tables/fit_summary.tsv"] == snapshot("""\
rank	population	score	verdict	fit_index	variance_ratio	dead_weight	af_coverage	cohort_weight_kept	n_variants	n_with_af	population_n	training_ancestry	trait
1	EAST_AFRICA	SYNTH_LDL_MULTI	AMBER	0.8890	0.9337	0.0000	0.9521	0.8181	260	245	99	unknown	LDL cholesterol (synthetic)
2	EAST_AFRICA	SYNTH_LDL_SMALL	RED	0.5421	0.7460	0.2627	0.9855	0.7972	40	39	99	unknown	LDL cholesterol (synthetic)
3	EAST_AFRICA	SYNTH_LDL_EURO	RED	0.2285	0.4550	0.4691	0.9459	0.8674	300	285	99	unknown	LDL cholesterol (synthetic)
1	MIDDLE_EAST	SYNTH_LDL_SMALL	AMBER	0.9097	1.0418	0.0000	0.9097	0.7972	40	36	45	unknown	LDL cholesterol (synthetic)
2	MIDDLE_EAST	SYNTH_LDL_MULTI	AMBER	0.9053	0.9906	0.0000	0.9139	0.8181	260	241	45	unknown	LDL cholesterol (synthetic)
3	MIDDLE_EAST	SYNTH_LDL_EURO	AMBER	0.8844	0.9540	0.0000	0.9270	0.8674	300	280	45	unknown	LDL cholesterol (synthetic)
1	SOUTH_ASIA	SYNTH_LDL_MULTI	AMBER	0.9181	0.9611	0.0000	0.9553	0.8181	260	243	96	unknown	LDL cholesterol (synthetic)
2	SOUTH_ASIA	SYNTH_LDL_SMALL	AMBER	0.8889	0.9764	0.0000	0.9103	0.7972	40	37	96	unknown	LDL cholesterol (synthetic)
3	SOUTH_ASIA	SYNTH_LDL_EURO	AMBER	0.8331	0.9016	0.0000	0.9240	0.8674	300	280	96	unknown	LDL cholesterol (synthetic)
1	WEST_AFRICA	SYNTH_LDL_MULTI	AMBER	0.8169	0.8683	0.0000	0.9409	0.8181	260	246	108	unknown	LDL cholesterol (synthetic)
2	WEST_AFRICA	SYNTH_LDL_SMALL	RED	0.5274	0.7002	0.2208	0.9666	0.7972	40	38	108	unknown	LDL cholesterol (synthetic)
3	WEST_AFRICA	SYNTH_LDL_EURO	RED	0.1886	0.3871	0.4786	0.9342	0.8674	300	283	108	unknown	LDL cholesterol (synthetic)
""")


def test_make_population_af_converts_plink2_afreq(tmp_path):
    spec = importlib.util.spec_from_file_location("mpa", SKILL_DIR / "make_population_af.py")
    mpa = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mpa)
    (tmp_path / "LWK.afreq").write_text(
        "#CHROM\tID\tREF\tALT\tPROVISIONAL_REF?\tALT_FREQS\tOBS_CT\n"
        "1\trs1\tG\tA\tY\t0.25\t198\n1\trs2\tC\tT,G\tY\t0.1,0.2\t198\n")
    out = tmp_path / "af.tsv"
    assert mpa.main(["--afreq", f"lwk={tmp_path / 'LWK.afreq'}", "--output", str(out)]) == 0
    lines = [l for l in out.read_text().splitlines() if not l.startswith("#")]
    assert lines == ["rsid\tpopulation\tfrequency\tallele\tn", "rs1\tLWK\t0.25\tA\t99"]
