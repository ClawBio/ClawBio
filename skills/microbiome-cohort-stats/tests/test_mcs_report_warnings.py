"""No DATA QUALITY WARNING block in report.md / report.html (team decision, 6 Dec 2026).

The warnings themselves are kept: result.json `data.warnings` holds every warning string the skill emits
(the pipeline reads them from there), and the content of each warning stays readable in the report, either
in `## Limitations` / `## Not assessed` (run-triggered bullets) or, for per-sample statuses, in the Sample QC
and Negative controls tables. SYNTHETIC data only.
"""
from __future__ import annotations

import html
import json
import re
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
FX = Path(__file__).resolve().parent / "fixtures"
SPREAD = SKILL_DIR / "examples" / "unequal_spread"

DEMO_WARNINGS = [
    "1 sample(s) excluded: A07: reads < 50,000 (summed new_est_reads = 30,000)",
    ("Negative control NC1 flagged by the placeholder rule (proposed default), no failure limit set yet. It has "
    "4,000 classified reads vs median passing-sample depth 122,959 (3.3%). Top species: Cutibacterium acnes "
    "(69.3%); Enterobacter cloacae (1.6%); Streptococcus salivarius (1.5%). Batch-level warning only. No samples "
    "were excluded because of it"),
    'Group "C" has 2 passing samples (< 5): insufficient evidence, left out of all tests',
]


def md(out: Path) -> str:
    return (out / "report.md").read_text()


def section(text: str, title: str) -> str:
    if f"\n## {title}\n" not in text:
        return ""
    return text.split(f"\n## {title}\n", 1)[1].split("\n## ", 1)[0]


def warnings_of(out: Path) -> list[str]:
    return json.loads((out / "result.json").read_text())["data"]["warnings"]


def sample_qc(text: str) -> str:
    return section(text, "Sample QC")


# Warning types whose content is shown by an existing counterpart (not repeated verbatim).
# prefix -> check(report_md, warning) that the counterpart is really there.
def _excluded_in_table(t: str, w: str) -> bool:
    ids = [p.split(":")[0].strip() for p in w.split(": ", 1)[1].split("; ")]
    return all(re.search(rf"^\| {re.escape(i)} \|.*\| excluded \|", sample_qc(t), re.M) for i in ids)


def _ids_after_colon(w: str) -> list[str]:
    return [x.strip() for x in w.rsplit(": ", 1)[1].split(",")]


COVERED = {
    "sample(s) excluded:": _excluded_in_table,
    "Negative control ": lambda t, w: re.search(
        rf"^\| {re.escape(w.split()[2])} \| yes \|", section(t, "Negative controls"), re.M) is not None,
    "Negative controls not provided": lambda t, w: "Contamination: negative controls not provided"
                                                   in section(t, "Not assessed"),
    "Pairing ignored": lambda t, w: "Pairing ignored. Samples within a pair are not independent" in section(
        t, "Limitations"),
    "Differential abundance abstained": lambda t, w: "Sparse table." in section(t, "Limitations"),
    "sample(s) in the sample sheet have no profile": lambda t, w: all(
        re.search(rf"^\| {re.escape(i)} \|.*excluded.*no profile in input", sample_qc(t), re.M)
        for i in _ids_after_colon(w)),
    "Read-depth gate not applied": lambda t, w: all(
        re.search(rf"^\| {re.escape(i)} \|.*read-depth gate not applied", sample_qc(t), re.M)
        for i in _ids_after_colon(w)),
    "passing sample(s) have no classified share": lambda t, w: all(
        re.search(rf"^\| {re.escape(i)} \|.*not in record", sample_qc(t), re.M) for i in _ids_after_colon(w)),
    "Positive control(s) listed": lambda t, w: "Positive controls: listed, not evaluated" in section(
        t, "Not assessed"),
}


def _covered_key(w: str) -> str | None:
    for k in COVERED:
        if k in w[:60]:
            return k
    return None


def assert_every_warning_readable(out: Path) -> None:
    t = md(out)
    bullets = section(t, "Limitations") + section(t, "Not assessed")
    for w in warnings_of(out):
        key = _covered_key(w)
        if key is not None:
            assert COVERED[key](t, w), f"counterpart missing for: {w}"
        else:
            assert f"- {w}" in bullets, f"warning not in Limitations / Not assessed: {w}"


def assert_no_block(out: Path) -> None:
    for name in ("report.md", "report.html"):
        text = html.unescape((out / name).read_text())
        assert "DATA QUALITY WARNING" not in text.upper(), name
        assert "No data quality warnings" not in text, name
        assert "mcs-warn" not in text, name


def _record(path: Path, payload: dict) -> Path:
    path.write_text(json.dumps(payload))
    return path


# --------------------------------------------------------------------------- the demo

def test_demo_report_has_no_warning_block(demo_out):
    assert_no_block(demo_out())


def test_demo_result_json_keeps_every_warning_string(demo_out):
    assert warnings_of(demo_out()) == DEMO_WARNINGS


def test_demo_small_group_warning_is_a_not_assessed_bullet(demo_out):
    na = section(md(demo_out()), "Not assessed")
    assert f"- {DEMO_WARNINGS[2]}" in na


def test_demo_every_warning_is_readable_in_the_report(demo_out):
    assert_every_warning_readable(demo_out())


def test_html_not_assessed_carries_the_moved_bullet(demo_out):
    h = html.unescape((demo_out() / "report.html").read_text())
    na = h.split('id="not-assessed"', 1)[1]
    assert DEMO_WARNINGS[2] in na


# --------------------------------------------------------------------------- every other fixture

def test_unequal_spread_beta_abstention_is_a_not_assessed_bullet(spread_out):
    out = spread_out()
    assert_no_block(out)
    beta = [w for w in warnings_of(out) if w.startswith("Beta diversity (")]
    assert beta, "the unequal-spread example abstains on PERMDISP"
    for w in beta:
        assert f"- {w}" in section(md(out), "Not assessed")
    assert_every_warning_readable(out)


@pytest.mark.parametrize("name", ["paired_groups", "repeated_across_groups", "repeated_within_group",
                                  "one_input_only"])
def test_fixture_runs_keep_every_warning_readable(analyse, name):
    rc, out = analyse(FX / name / "bracken", FX / name / "sample_sheet.csv")
    assert rc == 0
    assert_no_block(out)
    assert warnings_of(out)
    assert_every_warning_readable(out)


def test_repeated_subjects_design_abstention_is_a_not_assessed_bullet(analyse):
    rc, out = analyse(FX / "repeated_across_groups" / "bracken", FX / "repeated_across_groups" / "sample_sheet.csv")
    design = [w for w in warnings_of(out) if w.startswith("insufficient evidence: paired/repeated design")]
    assert len(design) == 1
    assert f"- {design[0]}" in section(md(out), "Not assessed")


def test_profile_only_warning_is_a_not_assessed_bullet(analyse):
    rc, out = analyse(FX / "one_input_only" / "bracken", FX / "one_input_only" / "sample_sheet.csv")
    po = [w for w in warnings_of(out) if "profile(s) have no row in the sample sheet" in w]
    assert len(po) == 1
    assert f"- {po[0]}" in section(md(out), "Not assessed")


def test_metaphlan_run_keeps_every_warning_readable(analyse):
    d = FX / "metaphlan_no_read_counts"
    rc, out = analyse(d / "merged_metaphlan.tsv", d / "sample_sheet.csv")
    assert_no_block(out)
    assert_every_warning_readable(out)


def test_foreign_partial_record_warnings_are_limitations_bullets(analyse, demo_copy, tmp_path):
    """A record written by another skill, without `version`, giving a share for only some samples."""
    ids = sorted(p.stem for p in (demo_copy / "bracken").glob("*.bracken"))
    rec = _record(tmp_path / "rec.json", {
        "skill": "some-other-skill", "datasets": [],
        "data": {"parameters": {"confidence": 0.0}, "tools": {},
                 "samples": [{"sample_id": s, "classified_pct": 50.0 + (30.0 if s.startswith("B") else 0.0)}
                             for s in ids if not s.startswith("A0")]}})
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv", "--profiler-record", rec)
    assert rc == 0
    assert_no_block(out)
    ws = warnings_of(out)
    lim = section(md(out), "Limitations")
    foreign = [w for w in ws if "was written by some-other-skill" in w]
    missing = [w for w in ws if w.startswith("Profiling record rec.json: missing")]
    assert len(foreign) == 1 and len(missing) == 1
    assert f"- {foreign[0]}" in lim and f"- {missing[0]}" in lim
    assert_every_warning_readable(out)


def _report_module():
    import importlib.util
    import sys
    name = "microbiome_cohort_stats_report_under_test"
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, SKILL_DIR / "microbiome_cohort_stats_report.py")
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        spec.loader.exec_module(mod)
    return sys.modules[name]


def test_negative_radicand_warning_text_is_shared_by_warnings_and_limitations():
    """The PERMDISP negative-radicand warning, when it fires, is a Limitations bullet with the same text."""
    mod = _report_module()
    assert mod.radicand_warning(3) == ("PERMDISP: 3 distance(s) to the spatial median had a negative radicand "
                                       "and were set to 0 (vegan betadisper behaviour)")
    assert mod.radicand_warning(0) is None
