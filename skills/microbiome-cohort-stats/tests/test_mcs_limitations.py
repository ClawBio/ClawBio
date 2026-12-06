"""Limitations list only what this run's data triggered (team decision, 5 Dec 2026).

Limits that hold on every run are documented once in SKILL.md ("Method limits (apply to every run)") and
are absent from report.md and report.html. Each conditional limitation appears when its condition holds
and not otherwise. A run that triggers none has no Limitations section at all. SYNTHETIC data only.
"""
from __future__ import annotations

import html
import json
from pathlib import Path

import pytest

SKILL_MD = Path(__file__).resolve().parents[1] / "SKILL.md"
FX = Path(__file__).resolve().parent / "fixtures"

STANDING = [
    "Results describe classified reads only. A group with a lower classified share has less complete profiles.",
    "No covariate or batch adjustment. Results are associations only.",
    "Database coverage. Taxa absent from the reference are invisible, and capped Kraken2 indexes such as "
    "Standard-8 trade some sensitivity and accuracy for size.",
    "Reference genomes under-represent infant, maternal/vaginal and non-Western (including Middle Eastern) "
    "microbiomes. This is a team statement, no source yet.",
    "Alpha diversity uses a single rarefaction draw, which adds sampling noise (rarefying: Weiss et al. 2017; "
    "caveats: McMurdie & Holmes 2014).",
    "The 50,000 gate is adapted from Ferretti et al. 2018, who gated post-QC reads. Here it counts summed Bracken "
    "new_est_reads, a different quantity.",
    "Differential abundance uses one simplified CLR (pseudocount 0.5), not ALDEx2. CLR values are relative to "
    "each sample's geometric mean, not absolute abundances.",
    "The minimum group size and the negative-control placeholder rule are proposed defaults. No negative-control "
    "failure limit is set yet. See Defaults awaiting sign-off.",
    "Independence was checked only through subject_id. Samples with different subject_ids are assumed "
    "independent.",
    "Results apply to this cohort only and do not transfer to other populations.",
    "No health claim about any participant follows from any species or diversity difference.",
    "No health claim follows from any species or diversity difference.",
]
POINTER = "Limits that apply to every run of this method are listed in the skill's SKILL.md."
UNRAREFIED = "Differential abundance uses unrarefied counts, so deeper samples detect more low-count species."
PERMDISP = "PERMDISP blocks only the PERMANOVA verdict."
NC_NOTE = "Some classified reads in a negative control are normal"
NO_SUBJECT = "Samples assumed independent. There is no subject_id column"
PAIRING = "Pairing ignored."


def md(out: Path) -> str:
    return (out / "report.md").read_text()


def page(out: Path) -> str:
    return html.unescape((out / "report.html").read_text())


def limits(out: Path) -> str:
    text = md(out)
    if "\n## Limitations\n" not in text:
        return ""
    return text.split("\n## Limitations\n", 1)[1].split("\n## ", 1)[0]


@pytest.mark.parametrize("which", ["demo_out", "spread_out"])
def test_standing_limits_are_in_skill_md_not_in_the_reports(which, request):
    out = request.getfixturevalue(which)()
    skill = SKILL_MD.read_text()
    for s in STANDING:
        assert s not in md(out), s
        assert s not in page(out), s
        assert s in skill, f"moved sentence missing from SKILL.md: {s}"
    assert POINTER in md(out).split("\n## Methods and settings\n", 1)[1].split("\n## ", 1)[0]
    assert POINTER in page(out)


def test_conditional_limits_follow_their_conditions(demo_out, spread_out):
    demo, spread = limits(demo_out()), limits(spread_out())
    assert NC_NOTE in demo and NC_NOTE not in spread          # negative control in the sheet
    assert PERMDISP in spread and PERMDISP not in demo        # PERMDISP fired
    assert NO_SUBJECT not in demo                             # demo sheet has subject_id
    assert PAIRING not in demo
    assert UNRAREFIED not in demo                             # no profiling record


def test_no_subject_id_limit_appears_without_the_column(analyse, demo_copy):
    sheet = demo_copy / "sample_sheet.csv"
    rows = [ln.rsplit(",", 1)[0] if not ln.startswith("#") else ln for ln in sheet.read_text().splitlines()]
    assert rows[1].endswith("read_count")  # precondition: subject_id was the last column
    sheet.write_text("\n".join(rows) + "\n")
    rc, out = analyse(demo_copy / "bracken", sheet)
    assert rc == 0
    assert NO_SUBJECT in limits(out)


def test_pairing_limit_appears_with_pair_id(analyse):
    rc, out = analyse(FX / "paired_groups" / "bracken", FX / "paired_groups" / "sample_sheet.csv")
    assert rc == 0
    assert PAIRING in limits(out)


def _record(path: Path, shares: dict[str, float]) -> Path:
    path.write_text(json.dumps({
        "skill": "microbiome-read-profiler", "version": "0.1.0", "datasets": [],
        "data": {"parameters": {"confidence": 0.1}, "tools": {},
                 "samples": [{"sample_id": s, "classified_pct": v} for s, v in shares.items()]}}))
    return path


@pytest.mark.parametrize("gap,expected", [(25.0, True), (2.0, False)])
def test_unrarefied_da_limit_only_when_classified_share_differs(analyse, demo_copy, tmp_path, gap, expected):
    ids = [p.stem for p in (demo_copy / "bracken").glob("*.bracken")]
    rec = _record(tmp_path / "rec.json", {s: 60.0 + (gap if s.startswith("B") else 0.0) for s in ids})
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv", "--profiler-record", rec)
    assert rc == 0
    lim = limits(out)
    assert (UNRAREFIED in lim) is expected
    assert "Results describe classified reads only." in lim  # a record was given: share ranges are printed


def test_a_run_triggering_no_limitation_has_no_limitations_section(analyse, demo_copy):
    """Unlabelled, with subject_id, no negative control, no pair_id, no record, two groups, equal spread."""
    sheet = demo_copy / "sample_sheet.csv"
    lines = sheet.read_text().splitlines()
    keep = [ln for ln in lines if not ln.startswith("#") and not ln.startswith(("NC", "C0"))]
    sheet.write_text("\n".join(keep) + "\n")
    for f in (demo_copy / "bracken").glob("*.bracken"):
        if f.stem.startswith(("NC", "C0")):
            f.unlink()
    rc, out = analyse(demo_copy / "bracken", sheet)
    assert rc == 0
    assert "## Limitations" not in md(out)
    h = (out / "report.html").read_text()
    assert 'id="limitations"' not in h and 'href="#limitations"' not in h
    assert "## Not assessed" in md(out) and "## Methods and settings" in md(out)
    assert "ClawBio is a research and educational tool" in md(out)
