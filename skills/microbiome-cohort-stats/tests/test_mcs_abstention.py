"""Abstention, edge-case and report-honesty tests (API and result.json keys: see test_mcs_known_answers.py).

Contract ambiguities the tests do NOT resolve (they accept either behaviour, never a silent pass):
  - an empty / unparseable Bracken file: non-zero exit with the file named, OR the sample listed as excluded.
  - the wording of the reasons; only the phrases quoted in SKILL.md are asserted.
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
FX = SKILL_DIR / "tests" / "fixtures"
DEMO = SKILL_DIR / "demo"
SPREAD = SKILL_DIR / "examples" / "unequal_spread"
HEADER = "sample_id,group,sample_type,read_count,subject_id"


def result(out: Path) -> dict:
    return json.loads((out / "result.json").read_text())


def report(out: Path) -> str:
    return (out / "report.md").read_text()


def lines_with(text: str, *needles: str) -> list[str]:
    return [ln for ln in text.splitlines() if all(n.lower() in ln.lower() for n in needles)]


def excluded_ids(out: Path) -> set[str]:
    return {s["sample_id"] for s in result(out)["data"]["samples"] if s["status"] == "excluded"}


# --------------------------------------------------------------------------- group size

def test_group_below_five_passing_samples_is_insufficient_evidence_and_left_out(demo_out):
    out = demo_out()
    c = result(out)["data"]["groups"]["C"]
    assert c["n_passing"] == 2 and c["status"].lower().startswith("insufficient evidence")
    assert any("C" in ln for ln in lines_with(report(out), "insufficient evidence"))
    assert result(out)["summary"]["insufficient_evidence_group_size"] == 1


# --------------------------------------------------------------------------- dispersion (PERMDISP)

def test_unequal_spread_cohort_makes_permdisp_fire_and_beta_comparison_abstain(spread_out):
    out = spread_out()
    g = result(out)["data"]["beta"]["global"]
    assert g["permdisp_p"] < 0.05
    assert g["verdict"].lower().startswith("insufficient evidence")
    assert result(out)["summary"]["insufficient_evidence_dispersion"] >= 1
    text = report(out).lower()
    assert "insufficient evidence" in text and ("spread" in text or "dispersion" in text)
    assert not any(ln for ln in text.splitlines() if "groups differ in composition" in ln)


def test_unequal_spread_cohort_runs_no_pairwise_tests_after_a_failed_permdisp(spread_out):
    assert not result(spread_out())["data"]["beta"].get("pairwise")


# --------------------------------------------------------------------------- repeated subjects

@pytest.mark.parametrize("name", ["repeated_within_group", "repeated_across_groups"])
def test_repeated_subject_id_abstains_whether_within_or_across_groups(analyse, name):
    rc, out = analyse(FX / name / "bracken", FX / name / "sample_sheet.csv")
    assert rc == 0
    text = report(out).lower()
    assert "insufficient evidence" in text and "paired/repeated design not supported" in text
    s = result(out)["summary"]
    assert s["insufficient_evidence_paired_design"] >= 1
    assert s["comparisons_tested"] == 0 and s["species_significant"] == 0


def test_unique_subject_ids_do_not_trigger_the_design_abstention(demo_out):
    assert result(demo_out())["summary"]["insufficient_evidence_paired_design"] == 0


# --------------------------------------------------------------------------- MetaPhlAn input

def test_metaphlan_input_marks_alpha_and_differential_abundance_not_assessed(analyse):
    rc, out = analyse(FX / "metaphlan_no_read_counts" / "merged_metaphlan.tsv",
                      FX / "metaphlan_no_read_counts" / "sample_sheet.csv")
    assert rc == 0
    text = report(out)
    assert lines_with(text, "not assessed", "alpha")
    assert lines_with(text, "not assessed", "differential")
    assert "read-depth gate not applied" in text.lower()
    assert result(out)["summary"]["analyses_not_assessed"] >= 2
    assert result(out)["data"]["beta"]["global"]["permanova_p"] is not None  # beta diversity still runs
    assert not (out / "figures" / "alpha_by_group.png").exists()


def test_metaphlan_loader_drops_strain_rows_and_returns_proportions_and_version(mcs):
    df, version = mcs.load_metaphlan_table(FX / "metaphlan_no_read_counts" / "merged_metaphlan.tsv")
    assert df.shape == (12, 11) and not any("t__" in str(c) for c in df.columns)
    assert df.sum(axis=1).tolist() == pytest.approx([1.0] * 12, abs=1e-3)  # % / 100, strain rows not double counted
    assert "mpa_v30_CHOCOPhlAn_201901" in version


# --------------------------------------------------------------------------- database, controls

def test_no_database_flag_says_database_not_stated(demo_out):
    out = demo_out()
    assert "database not stated" in report(out).lower()
    assert "database not stated" in json.dumps(result(out)["datasets"]).lower()


def test_database_flags_are_recorded_in_report_and_datasets(cli, tmp_path):
    out = tmp_path / "db"
    assert cli("--demo", "--output", out, "--database-name", "TestDB-8", "--database-version", "2099-01-01") == 0
    text = report(out)
    assert "TestDB-8" in text and "2099-01-01" in text and "database not stated" not in text.lower()
    assert "TestDB-8" in json.dumps(result(out)["datasets"])


def test_no_negative_controls_says_contamination_not_assessed(spread_out):
    out = spread_out()
    assert "negative controls not provided; contamination not assessed" in report(out).lower()
    assert result(out)["summary"]["negative_controls_provided"] is False


def test_dirty_negative_control_warns_at_batch_level_and_excludes_no_biological_sample(demo_out):
    out = demo_out()
    nc = {c["sample_id"]: c for c in result(out)["data"]["negative_controls"]}
    assert nc["NC1"]["passed"] is False and "Cutibacterium acnes" in nc["NC1"]["top_species"]
    text = report(out)
    assert "DATA QUALITY WARNING" not in text and lines_with(text, "NC1")
    assert any("Negative control NC1 flagged" in w for w in result(out)["data"]["warnings"])
    assert "Cutibacterium acnes" in text
    assert excluded_ids(out) == {"A07"}  # only the depth gate excluded anything
    assert result(out)["summary"]["negative_controls_flagged"] == 1
    assert result(out)["summary"]["negative_controls_provided"] is True
    status = {s["sample_id"]: s["status"] for s in result(out)["data"]["samples"]}
    assert status["NC1"] == "control"  # controls are kept out of all statistics


# --------------------------------------------------------------------------- read-depth gate, unmatched

def test_sample_under_50000_summed_reads_is_excluded_with_its_reason(demo_out):
    out = demo_out()
    a07 = next(s for s in result(out)["data"]["samples"] if s["sample_id"] == "A07")
    assert a07["status"] == "excluded" and "50,000" in a07["reason"]
    assert lines_with(report(out), "A07", "50,000")
    assert result(out)["summary"]["excluded_reads_below_gate"] == 1


def test_unmatched_samples_are_listed_in_report_and_result_never_dropped_silently(analyse):
    rc, out = analyse(FX / "one_input_only" / "bracken", FX / "one_input_only" / "sample_sheet.csv")
    assert rc == 0
    d = result(out)["data"]
    assert d["profile_only_samples"] == ["X99"] and d["sheet_only_samples"] == ["B06"]
    assert result(out)["summary"]["samples_in_one_input_only"] == 2
    text = report(out)
    assert "X99" in text and "B06" in text


# --------------------------------------------------------------------------- --compare, groups

def _three_group_cohort(tmp_path, demo_copy):
    """A: A01-A05, B: B01-B05, D: A06 A08 B06 B07 B08 (5 passing), C (2) and NC1 as in the demo."""
    new = {**{f"A0{i}": "A" for i in range(1, 6)}, "A06": "D", "A08": "D", "A07": "A",
           **{f"B0{i}": "B" for i in range(1, 6)}, **{f"B0{i}": "D" for i in range(6, 9)}}
    rows = []
    for ln in (demo_copy / "sample_sheet.csv").read_text().splitlines()[2:]:
        f = ln.split(",")
        f[1] = new.get(f[0], f[1])
        rows.append(",".join(f))
    sheet = tmp_path / "three.csv"
    sheet.write_text("# SYNTHETIC test data, not from any person\n" + HEADER + "\n" + "\n".join(rows) + "\n")
    return demo_copy / "bracken", sheet


def test_more_than_two_groups_without_compare_makes_differential_abundance_abstain(analyse, tmp_path, demo_copy):
    inp, sheet = _three_group_cohort(tmp_path, demo_copy)
    rc, out = analyse(inp, sheet)
    assert rc == 0
    s = result(out)["summary"]
    assert s["species_tested"] == 0 and s["species_significant"] == 0
    assert lines_with(report(out), "differential abundance", "insufficient evidence") or \
        lines_with(report(out), "--compare")


def test_compare_flag_selects_the_two_groups_for_differential_abundance(analyse, tmp_path, demo_copy):
    inp, sheet = _three_group_cohort(tmp_path, demo_copy)
    rc, out = analyse(inp, sheet, "--compare", "A,B")
    assert rc == 0 and result(out)["summary"]["species_tested"] > 0


def test_compare_naming_an_unknown_group_is_an_error(analyse, demo_copy):
    rc, _ = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv", "--compare", "A,ZZZ")
    assert rc != 0


# --------------------------------------------------------------------------- edge cases

def _accepted_or_flagged(rc, out, capsys, name):
    """Never silent: a non-zero exit that names the file, or a run that lists the sample as excluded."""
    if rc != 0:
        seen = capsys.readouterr()
        assert name in seen.err + seen.out, f"non-zero exit without naming {name}"
        return
    assert name in excluded_ids(out), f"{name} was neither rejected nor listed as excluded"
    assert name in report(out)


def test_empty_bracken_file_is_rejected_or_listed_as_excluded(analyse, demo_copy, capsys):
    (demo_copy / "bracken" / "A01.bracken").write_text("")
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv")
    _accepted_or_flagged(rc, out, capsys, "A01")


def test_sample_with_zero_reads_is_excluded_by_the_depth_gate(analyse, demo_copy):
    header = (demo_copy / "bracken" / "A02.bracken").read_text().splitlines()[0]
    (demo_copy / "bracken" / "A02.bracken").write_text(header + "\n")  # header only, zero reads
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv")
    assert rc == 0 and "A02" in excluded_ids(out)
    assert lines_with(report(out), "A02", "50,000")


@pytest.mark.parametrize("bad", ["nan", "-5", "abc"])
def test_unparseable_read_counts_are_rejected_or_excluded(analyse, demo_copy, capsys, bad):
    p = demo_copy / "bracken" / "B03.bracken"
    rows = p.read_text().splitlines()
    cols = rows[1].split("\t")
    cols[5] = bad
    rows[1] = "\t".join(cols)
    p.write_text("\n".join(rows) + "\n")
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv")
    _accepted_or_flagged(rc, out, capsys, "B03")


def test_all_samples_in_one_group_gives_no_comparison_and_says_so(analyse, tmp_path, demo_copy):
    rows = []
    for ln in (demo_copy / "sample_sheet.csv").read_text().splitlines()[2:]:
        f = ln.split(",")
        if f[2] == "sample":
            f[1] = "A"
        rows.append(",".join(f))
    sheet = tmp_path / "one_group.csv"
    sheet.write_text("# SYNTHETIC test data, not from any person\n" + HEADER + "\n" + "\n".join(rows) + "\n")
    rc, out = analyse(demo_copy / "bracken", sheet)
    assert rc == 0
    s = result(out)["summary"]
    assert s["comparisons_tested"] == 0 and s["species_significant"] == 0
    assert "insufficient evidence" in report(out).lower()


def test_duplicate_sample_ids_in_the_sheet_are_an_error(analyse, tmp_path, demo_copy, capsys):
    text = (demo_copy / "sample_sheet.csv").read_text()
    sheet = tmp_path / "dup.csv"
    sheet.write_text(text + "A01,B,sample,100000,P_dup\n")
    rc, _ = analyse(demo_copy / "bracken", sheet)
    assert rc != 0
    err = capsys.readouterr()
    assert "duplicate" in (err.err + err.out).lower() or "A01" in (err.err + err.out)


def test_sample_sheet_with_invalid_sample_type_or_missing_column_is_an_error(mcs, tmp_path):
    bad_type = tmp_path / "t.csv"
    bad_type.write_text("sample_id,group,sample_type\nS1,A,blank\n")
    with pytest.raises(ValueError):
        mcs.read_sample_sheet(bad_type)
    no_group = tmp_path / "g.csv"
    no_group.write_text("sample_id,sample_type\nS1,sample\n")
    with pytest.raises(ValueError):
        mcs.read_sample_sheet(no_group)


def test_empty_input_directory_is_an_error_not_a_confident_result(analyse, tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    rc, out = analyse(empty, DEMO / "sample_sheet.csv")
    assert rc != 0 or result(out)["summary"]["comparisons_tested"] == 0


# --------------------------------------------------------------------------- report honesty

def test_report_has_no_warning_block_but_the_reasons_for_every_abstention(demo_out):
    text = report(demo_out())
    assert "DATA QUALITY WARNING" not in text
    assert lines_with(text, "A07", "50,000")
    assert lines_with(text, "NC1")
    assert lines_with(text, "insufficient evidence") and "## Not assessed" in text
    for banned in ("higher abundance", "more abundant", "ALDEx2 was run"):
        assert banned not in text


def test_report_states_samples_are_assumed_independent_when_no_subject_check_is_possible(analyse, tmp_path, demo_copy):
    rows = []
    for ln in (demo_copy / "sample_sheet.csv").read_text().splitlines()[2:]:
        rows.append(",".join(ln.split(",")[:4]))
    sheet = tmp_path / "nosubj.csv"
    sheet.write_text("# SYNTHETIC test data, not from any person\nsample_id,group,sample_type,read_count\n"
                     + "\n".join(rows) + "\n")
    rc, out = analyse(demo_copy / "bracken", sheet)
    assert rc == 0 and "assumed independent" in report(out).lower()


# --------------------------------------------------------------------------- pair_id (related, distinct people)

PAIRED = FX / "paired_groups"


def _section(text: str, title: str) -> str:
    """Text of the '## <title>' section (to the next '## ')."""
    parts = text.split(f"## {title}", 1)
    assert len(parts) == 2, f"no '## {title}' section"
    return parts[1].split("\n## ", 1)[0]


def test_pair_id_across_groups_runs_unpaired_tests_and_does_not_abstain(analyse):
    rc, out = analyse(PAIRED / "bracken", PAIRED / "sample_sheet.csv")
    assert rc == 0
    s = result(out)["summary"]
    assert s["insufficient_evidence_paired_design"] == 0
    assert s["comparisons_tested"] >= 1 and s["comparisons_with_ignored_pairing"] > 0
    assert result(out)["data"]["beta"]["global"]["permanova_p"] is not None


def test_pair_id_run_keeps_the_pairing_warning_in_result_json_limitations_and_not_assessed(analyse):
    rc, out = analyse(PAIRED / "bracken", PAIRED / "sample_sheet.csv")
    text = report(out)
    assert "DATA QUALITY WARNING" not in text
    (warning,) = [w for w in result(out)["data"]["warnings"] if w.startswith("Pairing ignored")]
    assert "not independent" in warning.lower() and "approximate" in warning.lower()
    limits = _section(text, "Limitations").lower()
    assert "pairing" in limits and "not independent" in limits and "approximate" in limits
    assert lines_with(_section(text, "Not assessed"), "paired tests not offered")


def test_demo_without_pair_id_has_zero_ignored_pairing_and_no_pairing_warning(demo_out):
    out = demo_out()
    assert result(out)["summary"]["comparisons_with_ignored_pairing"] == 0
    assert "pairing ignored" not in report(out).lower()


def test_repeated_subject_id_together_with_pair_id_still_abstains(analyse, tmp_path):
    cohort = tmp_path / "paired_repeat"
    shutil.copytree(PAIRED, cohort)
    sheet = cohort / "sample_sheet.csv"
    rows = sheet.read_text().splitlines()
    f1, f2 = rows[2].split(","), rows[3].split(",")
    f2[4] = f1[4]  # A01 and A02 become the same person
    rows[3] = ",".join(f2)
    sheet.write_text("\n".join(rows) + "\n")
    rc, out = analyse(cohort / "bracken", sheet)
    assert rc == 0
    s = result(out)["summary"]
    assert s["insufficient_evidence_paired_design"] >= 1 and s["comparisons_tested"] == 0
    assert "paired/repeated design not supported" in report(out).lower()


# --------------------------------------------------------------------------- review round 2

BRACKEN_HEADER = ("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads"
                  "\tfraction_total_reads")


def _one_species_cohort(tmp_path) -> tuple[Path, Path]:
    """Every A sample holds only species X and every B sample only species Y (depths differ), so all
    Bray-Curtis distances within a group are 0: PERMANOVA and PERMDISP are undefined."""
    bdir = tmp_path / "flat" / "bracken"
    bdir.mkdir(parents=True)
    rows = []
    for g, sp in (("A", "Synthetic speciesx"), ("B", "Synthetic speciesy")):
        for i in range(1, 6):
            sid, n = f"{g}{i:02d}", 60_000 + 1_000 * i
            (bdir / f"{sid}.bracken").write_text(f"{BRACKEN_HEADER}\n{sp}\t900001\tS\t{n}\t0\t{n}\t1.00000\n")
            rows.append(f"{sid},{g},sample,{n},P_{sid}")
    sheet = tmp_path / "flat" / "sample_sheet.csv"
    sheet.write_text("# SYNTHETIC test data, not from any person\n" + HEADER + "\n" + "\n".join(rows) + "\n")
    return bdir, sheet


def test_no_within_group_variation_abstains_on_beta_and_still_reports_alpha_and_da(analyse, tmp_path):
    rc, out = analyse(*_one_species_cohort(tmp_path))
    assert rc == 0, "a cohort with no within-group variation must run to completion"
    r = result(out)
    g = r["data"]["beta"]["global"]
    assert g["verdict"].lower().startswith("insufficient evidence: no within-group variation")
    assert g["permanova_p"] is None and g["permdisp_p"] is None
    assert r["summary"]["insufficient_evidence_no_within_group_variation"] == 1
    assert r["summary"]["insufficient_evidence_dispersion"] == 0
    assert r["data"]["alpha"]["status"] == "tested" and r["data"]["alpha"]["tests"]
    assert r["data"]["differential_abundance"]["status"] == "tested"
    assert r["summary"]["species_tested"] == 2
    text = report(out)
    assert lines_with(text, "insufficient evidence: no within-group variation")
    assert (out / "reproducibility" / "checksums.sha256").is_file()


SPREAD_CAVEAT = "Alpha-diversity and CLR differences can arise from a difference in spread alone"


def test_permdisp_firing_puts_the_spread_caveat_on_alpha_and_da_and_reports_zero_share(spread_out):
    out = spread_out()
    r = result(out)
    p = r["data"]["beta"]["global"]["permdisp_p"]
    assert p < 0.05
    assert r["data"]["alpha"]["dispersion_differs"] is True
    assert r["data"]["differential_abundance"]["dispersion_differs"] is True
    text = report(out)
    for title in ("Alpha diversity", "Differential abundance"):
        sec = _section(text, title)
        assert SPREAD_CAVEAT in sec, title
        assert "Groups differ in spread (PERMDISP p = " in sec
        assert "compares whole distributions, not medians" in sec
    zs = r["data"]["differential_abundance"]["zero_share_by_group"]
    assert set(zs) == {"A", "B"} and all(0.0 <= v <= 1.0 for v in zs.values())
    tab = (out / "tables" / "clr_zero_share.csv").read_text().splitlines()
    assert tab[0].startswith("group") and len(tab) == 3
    sig = r["data"]["differential_abundance"]["significant"]
    if sig and len({d["direction"] for d in sig}) == 1:
        assert "All significant species shift in the same direction" in _section(text, "Differential abundance")


def test_equal_spread_demo_has_no_spread_caveat_but_still_reports_zero_share(demo_out):
    out = demo_out()
    r = result(out)
    assert r["data"]["alpha"]["dispersion_differs"] is False
    assert r["data"]["differential_abundance"]["dispersion_differs"] is False
    assert SPREAD_CAVEAT not in report(out)
    assert set(r["data"]["differential_abundance"]["zero_share_by_group"]) == {"A", "B"}
    assert (out / "tables" / "clr_zero_share.csv").is_file()


LABEL = "SYNTHETIC test data, not from any person"


def test_unequal_spread_report_echoes_the_synthetic_label_in_header_and_limitations(spread_out):
    text = report(spread_out())
    header = text.split("## ", 1)[0]
    assert LABEL in header
    assert LABEL in _section(text, "Limitations")


def test_synthetic_label_is_never_invented_when_the_sheet_has_none(analyse, tmp_path):
    cohort = tmp_path / "nolabel"
    shutil.copytree(SPREAD, cohort)
    sheet = cohort / "sample_sheet.csv"
    sheet.write_text("\n".join(sheet.read_text().splitlines()[1:]) + "\n")
    rc, out = analyse(cohort / "bracken", sheet)
    assert rc == 0 and "synthetic" not in report(out).lower()


def test_report_strings_follow_the_parameter_constants(mcs, cli, tmp_path, monkeypatch):
    """Changing a constant must change the report text and the exclusion count (by reason code)."""
    import sys
    mcs.MIN_READS  # load the module
    mod = sys.modules["microbiome_cohort_stats_under_test"]
    for name, value in (("MIN_READS", 85_000), ("MIN_GROUP_SIZE", 3), ("SEED", 7), ("PERMUTATIONS", 99),
                        ("CLR_PSEUDOCOUNT", 1.0), ("MIN_PREVALENCE", 0.2)):
        monkeypatch.setattr(mod, name, value)
    out = tmp_path / "patched"
    assert cli("--demo", "--output", out) == 0
    r = result(out)
    bio = [s for s in r["data"]["samples"] if s["sample_type"] == "sample"]
    below = [s for s in bio if s["gated_depth"] is not None and s["gated_depth"] < 85_000]
    assert len(below) >= 2  # A07 plus at least one demo sample between 80,000 and 85,000
    assert {s["sample_id"] for s in below} == {s["sample_id"] for s in bio
                                               if s["reason_code"] == "below_read_depth_gate"}
    assert r["summary"]["excluded_reads_below_gate"] == len(below)
    text = report(out)
    for needle in ("85,000", "(< 3", "minimum group size 3", "seed 7", "99 perm", "pseudocount 1",
                   "> 20%"):
        assert needle.lower() in text.lower(), needle
    for stale in ("50,000", "(< 5", "group size 5", "seed 42", "999", "pseudocount 0.5", "> 10%"):
        assert stale not in text, stale


def test_dotfiles_in_the_bracken_directory_are_skipped(analyse, demo_copy):
    (demo_copy / "bracken" / "._A01.bracken").write_bytes(b"\x00\x05\x16\x07 resource fork")
    (demo_copy / "bracken" / ".DS_Store").write_bytes(b"\x00\x00\x00\x01Bud1")
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv")
    assert rc == 0
    assert "._A01" not in json.dumps(result(out)["data"]) and result(out)["summary"]["samples_in_one_input_only"] == 0
