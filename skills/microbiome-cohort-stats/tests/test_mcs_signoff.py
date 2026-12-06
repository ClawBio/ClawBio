"""Sign-off marks in the reports (team request, 5 Dec 2026: "remove TODO if it's not necessary").

Contract tested here:
- report.md and report.html never contain the token "TODO"; inline, an unsigned value is followed by
  "proposed default".
- One "Defaults awaiting sign-off" section (after Methods and settings, before Limitations; an HTML
  panel with a nav entry) lists each open item exactly once, with the value taken from the constants
  at run time, plus a short "Defaults with a stated basis" group.
- result.json carries the same items in data.defaults_awaiting_signoff and a count in summary.
- SKILL.md keeps the developer marker TODO(science-lead) for every open item.

Inputs are the bundled SYNTHETIC demo and examples/unequal_spread cohorts.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
SECTION = "Defaults awaiting sign-off"
BASIS_HEADING = "Defaults with a stated basis"
INTRO = ("These are working defaults chosen by the team, not published thresholds, pending review by a "
         "domain expert.")
# open items: (name in the report and result.json, regex for its demo value built from the constants)
OPEN_ITEMS = ["Minimum group size", "Negative-control flag rule (placeholder)", "Positive-control handling",
              "Differential-abundance zero guard k", "Classified-share gap for the coverage warning",
              "PERMDISP small-sample bias adjustment"]
BASIS_ITEMS = ["Read-depth gate", "PERMDISP abstention", "Prevalence filter"]


def result(out: Path) -> dict:
    return json.loads((out / "result.json").read_text())


def report(out: Path) -> str:
    return (out / "report.md").read_text()


def section(text: str, title: str) -> str:
    parts = text.split(f"\n## {title}\n", 1)
    assert len(parts) == 2, f"no '## {title}' section"
    return parts[1].split("\n## ", 1)[0]


def item_line(sec: str, name: str) -> str:
    lines = [ln for ln in sec.splitlines() if ln.startswith(f"- **{name}**:")]
    assert len(lines) == 1, (name, lines)
    return lines[0]


def module(mcs):
    mcs.MIN_GROUP_SIZE  # load
    return sys.modules["microbiome_cohort_stats_under_test"]


# --------------------------------------------------------------------------- (a) no TODO token in reports

@pytest.mark.parametrize("which", ["demo_out", "spread_out"])
@pytest.mark.parametrize("name", ["report.md", "report.html"])
def test_reports_never_contain_the_todo_token(request, which, name):
    text = (request.getfixturevalue(which)() / name).read_text()
    assert "TODO" not in text
    assert 'class="todo"' not in text


# --------------------------------------------------------------------------- (b) the section

def test_defaults_section_sits_between_methods_and_limitations(demo_out):
    text = report(demo_out())
    assert text.index("\n## Methods and settings\n") < text.index(f"\n## {SECTION}\n") \
        < text.index("\n## Limitations\n")
    sec = section(text, SECTION)
    assert INTRO in sec
    assert f"### {BASIS_HEADING}" in sec


def test_every_open_item_is_listed_once_with_its_constant_value(demo_out, mcs):
    m = module(mcs)
    sec = section(report(demo_out()), SECTION)
    open_part, basis_part = sec.split(f"### {BASIS_HEADING}", 1)
    expected = {
        "Minimum group size": f"{m.MIN_GROUP_SIZE} passing samples per group",
        "Negative-control flag rule (placeholder)": m.NEG_CONTROL_PLACEHOLDER_RULE.split(" (")[0],
        "Positive-control handling": m.POSITIVE_CONTROL_HANDLING,
        "Differential-abundance zero guard k": f"k = max({m.MIN_GROUP_SIZE}, ceil(n_higher / 2))",
        "Classified-share gap for the coverage warning": f"{m.COVERAGE_GAP_PP:g} percentage points",
        "PERMDISP small-sample bias adjustment": "on" if m.PERMDISP_BIAS_ADJUST else "off",
    }
    assert set(expected) == set(OPEN_ITEMS)
    for name, value in expected.items():
        assert value in item_line(open_part, name), name
        assert name not in basis_part, name
    assert "k = 5 for A, k = 5 for B" in item_line(open_part, "Differential-abundance zero guard k")
    basis = {"Read-depth gate": (f"{m.MIN_READS:,}", "Ferretti et al. 2018"),
             "PERMDISP abstention": (f"p < {m.PERMDISP_ABSTAIN_P:g}", "Anderson & Walsh 2013"),
             "Prevalence filter": (f"> {m.MIN_PREVALENCE * 100:g}%", "MaAsLin2")}
    for name, needles in basis.items():
        line = item_line(basis_part, name)
        assert all(n in line for n in needles), (name, line)
        assert name not in open_part, name


def test_defaults_section_follows_the_constants_at_run_time(mcs, cli, tmp_path, monkeypatch):
    m = module(mcs)
    monkeypatch.setattr(m, "MIN_GROUP_SIZE", 3)
    monkeypatch.setattr(m, "COVERAGE_GAP_PP", 15.0)
    monkeypatch.setattr(m, "MIN_READS", 60_000)
    out = tmp_path / "patched"
    assert cli("--demo", "--output", out) == 0
    sec = section(report(out), SECTION)
    assert "3 passing samples per group" in item_line(sec, "Minimum group size")
    assert "k = max(3, ceil(n_higher / 2))" in item_line(sec, "Differential-abundance zero guard k")
    assert "15 percentage points" in item_line(sec, "Classified-share gap for the coverage warning")
    assert "60,000" in item_line(sec, "Read-depth gate")
    items = {d["name"]: d for d in result(out)["data"]["defaults_awaiting_signoff"]}
    assert "3 passing samples per group" in items["Minimum group size"]["value"]
    assert "15 percentage points" in items["Classified-share gap for the coverage warning"]["value"]


def test_html_has_a_defaults_panel_with_a_nav_entry_and_the_same_items(demo_out):
    h = (demo_out() / "report.html").read_text()
    assert 'id="defaults"' in h and 'href="#defaults"' in h
    assert h.index('id="methods"') < h.index('id="defaults"') < h.index('id="limitations"')
    panel = h[h.index('id="defaults"'):h.index('id="limitations"')]
    assert 'class="mcs-na"' in panel
    for name in OPEN_ITEMS + BASIS_ITEMS:
        assert panel.count(name.replace("&", "&amp;")) == 1, name
    # the legend shows the "proposed default" badge, not a TODO mark
    assert 'class="mb mb-pd"' in h
    assert "<mark" not in h


# --------------------------------------------------------------------------- (c) inline "proposed default"

def test_proposed_default_accompanies_each_inline_value(demo_out):
    text = report(demo_out())
    methods = section(text, "Methods and settings")
    for key in ("minimum group size 5", "Differential abundance zero guard", "Classified-share coverage warning",
                "Negative-control failure limit"):
        line = next(ln for ln in methods.splitlines() if key in ln)
        assert "proposed default" in line, key
    permdisp = next(ln for ln in text.splitlines() if ln.startswith("PERMDISP: distance to the spatial median"))
    assert "bias adjustment" in permdisp and "proposed default" in permdisp
    da = text.split("\n## Differential abundance", 1)[1].split("\n## ", 1)[0]
    assert "k = 5 for A, k = 5 for B; proposed default" in da
    na = section(text, "Not assessed")
    # the demo sheet has no positive control, so the bullet is not printed (with one it reads "(proposed default)",
    # test_mcs_limitations.py::test_positive_control_bullet_only_with_a_positive_control)
    assert "Positive controls: listed, not evaluated" not in na
    warns = json.loads((demo_out() / "result.json").read_text())["data"]["warnings"]
    nc = next(w for w in warns if "Negative control NC1 flagged" in w)
    assert "placeholder rule (proposed default)" in nc
    assert "not yet signed off" not in text.replace("minimum is a proposed default, not yet signed off", "")


# --------------------------------------------------------------------------- result.json

def test_result_json_lists_the_defaults_and_counts_them(demo_out):
    r = result(demo_out())
    items = r["data"]["defaults_awaiting_signoff"]
    assert all(set(d) == {"name", "value", "basis"} for d in items)
    assert [d["name"] for d in items] == OPEN_ITEMS + BASIS_ITEMS
    assert all(d["basis"] is None for d in items[:len(OPEN_ITEMS)])
    assert all(d["basis"] for d in items[len(OPEN_ITEMS):])
    assert r["summary"]["defaults_awaiting_signoff"] == len(items)


# --------------------------------------------------------------------------- (d) SKILL.md keeps the marker

@pytest.mark.parametrize("pattern", [r"group size|samples per group", r"negative-control|negative control",
                                     r"positive control", r"zero guard", r"coverage", r"bias adjustment"])
def test_skill_md_keeps_the_developer_marker_for_each_open_item(pattern):
    lines = [ln for ln in (SKILL_DIR / "SKILL.md").read_text().splitlines() if "TODO(science-lead)" in ln]
    assert any(re.search(pattern, ln, re.I) for ln in lines), pattern
