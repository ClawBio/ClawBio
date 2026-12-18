"""Genome-build-aware matching: scores published without rsIDs, and cohorts or frequency tables on another build."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("carml_fit_check", SKILL_DIR / "carml_fit_check.py")
pfc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pfc)

# Three variants as a PGS Catalog harmonised file gives them: published on hg19, harmonised to GRCh38, no rsIDs.
# (GRCh37 -> GRCh38 positions are real: rs2891168, rs1333042 at 9p21; rs660240 at SORT1.)
VARIANTS = [("9", 22098619, 22098620, "G", "A", 0.04), ("9", 22103813, 22103814, "G", "A", 0.03),
            ("1", 109817838, 109275216, "T", "C", 0.05)]


def write_score(tmp_path, with_rsids=False):
    lines = ["#genome_build=hg19", "#HmPOS_build=GRCh38", "#pgs_id=PGSTEST",
             "chr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\thm_rsID\thm_chr\thm_pos"]
    for i, (c, p37, p38, ea, oa, w) in enumerate(VARIANTS):
        lines.append(f"{c}\t{p37}\t{ea}\t{oa}\t{w}\t{'rs%d' % (i + 1) if with_rsids else ''}\t{c}\t{p38}")
    f = tmp_path / "PGSTEST.txt"
    f.write_text("\n".join(lines) + "\n")
    return f


def write_af(tmp_path, build):
    rows = ["rsid\tpopulation\tfrequency\tallele\tn"]
    for c, p37, p38, ea, oa, w in VARIANTS:
        for pop, af in (("REF", 0.4), ("TGT", 0.3)):
            rows.append(f"chr{c}:{p37 if build == 37 else p38}\t{pop}\t{af}\t{ea}\t100")
    f = tmp_path / f"af{build}.tsv"
    f.write_text("\n".join(rows) + "\n")
    return f


def write_bim(tmp_path, build, ids="rs"):
    rows = []
    for i, (c, p37, p38, ea, oa, w) in enumerate(VARIANTS):
        pos = p37 if build == 37 else p38
        vid = f"rsX{i}" if ids == "rs" else f"{c}:{pos}:{oa}:{ea}"
        rows.append(f"{c}\t{vid}\t0\t{pos}\t{ea}\t{oa}")
    f = tmp_path / f"cohort{build}.bim"
    f.write_text("\n".join(rows) + "\n")
    return f


def test_helpers():
    assert pfc.norm_build("hg19") == "GRCh37" and pfc.norm_build("GRCh38") == "GRCh38" and pfc.norm_build("NR") is None
    assert pfc.pos_alias("chr1:12345") == "1:12345" == pfc.pos_alias("1_12345_A_G") == pfc.pos_alias("1:12345:A:G")
    assert pfc.pos_alias("rs123") is None
    assert pfc.pos_key("chr23", "100") == "X:100" and pfc.pos_key("1", "") is None


def test_scoring_file_keeps_both_builds(tmp_path):
    _, rows = pfc.read_scoring_file(write_score(tmp_path))
    assert rows[0]["positions"] == {"GRCh38": "9:22098620", "GRCh37": "9:22098619"}


def test_match_ids_prefers_rsids_and_falls_back_to_the_matching_build(tmp_path):
    _, rows = pfc.read_scoring_file(write_score(tmp_path, with_rsids=True))
    _, scheme, loc = pfc.match_ids(rows, {"rs1", "rs2", "rs3"})
    assert (scheme, loc) == ("rsID", 1.0)
    keys37 = {"9:22098619", "9:22103813", "1:109817838"}
    out, scheme, loc = pfc.match_ids(rows, keys37)
    assert (scheme, loc) == ("GRCh37 position", 1.0)
    assert {v["rsid"] for v in out} == keys37 and out[0]["source_id"] == "rs1"


def test_score_without_rsids_is_screened_against_a_grch37_frequency_table(tmp_path):
    out = tmp_path / "out"
    rc = pfc.main(["--input", str(write_score(tmp_path)), "--population-af", str(write_af(tmp_path, 37)),
                   "--reference-pop", "REF", "--output", str(out)])
    assert rc == 0
    r = json.loads((out / "result.json").read_text())
    data = r.get("data", r)
    fit = data["fit"][0]
    assert abs(fit["af_coverage"] - 1.0) < 1e-9 and fit["verdict"] != "INSUFFICIENT"
    assert data["id_matching"]["PGSTEST"]["frequencies"] == "GRCh37 position"
    assert any("GRCh37 position" in n for n in data["notes"])


def test_grch37_cohort_bim_matches_a_grch38_harmonised_score(tmp_path):
    for ids in ("rs", "pos"):
        out = tmp_path / f"out_{ids}"
        pfc.main(["--input", str(write_score(tmp_path)), "--population-af", str(write_af(tmp_path, 38)),
                  "--reference-pop", "REF", "--bim", str(write_bim(tmp_path, 37, ids)), "--output", str(out)])
        r = json.loads((out / "result.json").read_text())
        data = r.get("data", r)
        assert data["id_matching"]["PGSTEST"]["frequencies"] == "GRCh38 position"
        assert data["id_matching"]["PGSTEST"]["cohort"] == "GRCh37 position"
        assert data["harmonisation"]["PGSTEST"]["n_matched"] == 3
        comp = (out / "tables" / "composite_score.tsv").read_text()
        assert ("rsX0" if ids == "rs" else "9:22098619:A:G") in comp  # the cohort's own IDs


def test_no_match_in_any_build_is_reported(tmp_path):
    bim = tmp_path / "other.bim"
    bim.write_text("2\trs999\t0\t500\tA\tG\n")
    out = tmp_path / "out"
    pfc.main(["--input", str(write_score(tmp_path)), "--population-af", str(write_af(tmp_path, 38)),
              "--reference-pop", "REF", "--bim", str(bim), "--output", str(out)])
    r = json.loads((out / "result.json").read_text())
    notes = r.get("data", r)["notes"]
    assert any("Check the cohort's variant IDs and genome build" in n for n in notes)
