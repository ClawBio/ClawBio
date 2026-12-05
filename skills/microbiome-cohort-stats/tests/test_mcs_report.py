"""Output writers (microbiome_cohort_stats_report.py): robustness of figures and text against unusual
names and cohorts (code review r2, 5 Dec 2026), and the differential-abundance figure layout.

Every cohort here is SYNTHETIC, built in this file; no real person's data.
"""
from __future__ import annotations

import os
import re
import struct
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[3]
BRACKEN_HEADER = ("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads"
                  "\tfraction_total_reads")


def write_cohort(root: Path, table: pd.DataFrame, groups: dict[str, str]) -> tuple[Path, Path]:
    """Bracken directory + labelled sample sheet from a samples x species count table."""
    bdir = root / "bracken"
    bdir.mkdir(parents=True)
    for sid, r in table.iterrows():
        tot = float(r.sum())
        lines = [BRACKEN_HEADER] + [f"{sp}\t{900100 + j}\tS\t{int(v)}\t0\t{int(v)}\t{v / tot:.5f}"
                                    for j, (sp, v) in enumerate(r.items()) if v > 0]
        (bdir / f"{sid}.bracken").write_text("\n".join(lines) + "\n")
    sheet = root / "sample_sheet.csv"
    sheet.write_text("# SYNTHETIC test data, not from any person\nsample_id,group,sample_type\n"
                     + "\n".join(f"{s},{g},sample" for s, g in groups.items()) + "\n")
    return bdir, sheet


def png_size(path: Path) -> tuple[int, int]:
    """(width, height) in pixels from the PNG IHDR chunk."""
    return struct.unpack(">II", path.read_bytes()[16:24])


def md(out: Path) -> str:
    return (out / "report.md").read_text()


# --------------------------------------------------------------------------- identical compositions

def identical_cohort(tmp_path: Path) -> tuple[Path, Path]:
    ids = [f"A{i:02d}" for i in range(1, 7)] + [f"B{i:02d}" for i in range(1, 7)]
    table = pd.DataFrame({"Synthetic alpha": [40_000] * 12, "Synthetic beta": [30_000] * 12}, index=ids)
    return write_cohort(tmp_path / "same", table, {s: s[0] for s in ids})


def test_identical_compositions_run_through_main_without_a_pcoa_figure(analyse, tmp_path):
    """Code review r2 #1: every Bray-Curtis distance is 0, PCoA has no axis; the run must finish and say
    why the PCoA figure is missing (end to end through main())."""
    rc, out = analyse(*identical_cohort(tmp_path))
    assert rc == 0
    assert not (out / "figures" / "pcoa.png").exists()
    text = md(out)
    assert "PCoA not drawn: all distances are 0" in text
    assert "PCoA not drawn: all distances are 0" in (out / "report.html").read_text()
    assert (out / "reproducibility" / "checksums.sha256").is_file()


def test_no_called_species_draws_no_da_figure_and_says_so(analyse, tmp_path):
    rc, out = analyse(*identical_cohort(tmp_path))
    assert rc == 0
    assert not (out / "figures" / "differential_abundance.png").exists()
    assert "Differential-abundance figure not drawn: no species called" in md(out)


# --------------------------------------------------------------------------- mathtext in names

def test_dollar_signs_in_group_names_do_not_break_the_figures(analyse, demo_copy):
    """Code review r2 #2: matplotlib must not parse '$...$' in names as mathtext."""
    sheet = demo_copy / "sample_sheet.csv"
    sheet.write_text(sheet.read_text().replace(",A,sample", ",A $\\foo{$,sample"))
    rc, out = analyse(demo_copy / "bracken", sheet)
    assert rc == 0
    for f in ("alpha_by_group.png", "pcoa.png", "differential_abundance.png"):
        assert (out / "figures" / f).is_file(), f


# --------------------------------------------------------------------------- DA figure layout

def many_called_table() -> tuple[pd.DataFrame, dict[str, str]]:
    """6 vs 6, 200 species, each completely separated between the groups (all called as CLR shifts)."""
    ids = [f"A{i:02d}" for i in range(1, 7)] + [f"B{i:02d}" for i in range(1, 7)]
    rows = {}
    for i, s in enumerate(ids):
        in_a = s.startswith("A")
        rows[s] = {f"Synthetic sp{j:03d}": ((1000 if (j < 100) == in_a else 100) + 3 * (i % 6) + j % 7)
                   for j in range(200)}
    return pd.DataFrame(rows).T, {s: s[0] for s in ids}


def test_da_figure_height_is_bounded_and_the_undrawn_calls_are_counted(analyse, tmp_path):
    table, groups = many_called_table()
    rc, out = analyse(*write_cohort(tmp_path / "many", table, groups))
    assert rc == 0
    s = __import__("json").loads((out / "result.json").read_text())["summary"]
    assert s["species_significant"] == 200, "precondition: every species is called"
    w, h = png_size(out / "figures" / "differential_abundance.png")
    assert h <= 1600, f"figure is {h} px tall"
    assert "160 more called species are not drawn" in md(out)
    assert "160 more called species are not drawn" in (out / "report.html").read_text()


def test_da_figure_draws_called_species_only(analyse, demo_out):
    """The demo figure stays small: it draws called species, not every tested species."""
    w, h = png_size(demo_out() / "figures" / "differential_abundance.png")
    assert h <= 900


# --------------------------------------------------------------------------- markdown safety

def test_pipe_in_a_group_name_is_escaped_in_markdown_tables(analyse, demo_copy):
    sheet = demo_copy / "sample_sheet.csv"
    sheet.write_text(sheet.read_text().replace(",A,sample", ",A|x,sample"))
    rc, out = analyse(demo_copy / "bracken", sheet)
    assert rc == 0
    row = next(ln for ln in md(out).splitlines() if ln.startswith("| A01 |"))
    assert "A\\|x" in row
    header = next(ln for ln in md(out).splitlines() if ln.startswith("| Sample | Group |"))
    assert len(re.findall(r"(?<!\\)\|", row)) == header.count("|")


def test_cohort_note_newlines_and_raw_html_are_neutralised_in_markdown(analyse, demo_copy):
    note = "line one\nline two <script>alert(1)</script>"
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv", "--cohort-note", note)
    assert rc == 0
    text = md(out)
    assert "<script>" not in text
    line = next(ln for ln in text.splitlines() if ln.startswith("**Cohort note"))
    assert "line one line two &lt;script&gt;alert(1)&lt;/script&gt;" in line


# --------------------------------------------------------------------------- HTML escaping (pinned)

def test_html_escapes_group_sample_species_names_and_the_note(analyse, tmp_path):
    ids = [f"A{i:02d}" for i in range(1, 7)] + [f"B{i:02d}" for i in range(1, 7)]
    ids[0] = "<s>A01"
    rows = {}
    for i, s in enumerate(ids):
        in_a = i < 6
        rows[s] = {"Synthetic core": 50_000 + 900 * i, "<script>alert(1)</script> sp": 20_000 if in_a else 500,
                   "Synthetic other": 9_000 + 700 * i}
    groups = {s: ('<img src=x onerror=alert(1)>' if i < 6 else "B") for i, s in enumerate(ids)}
    note = "<img src=y onerror=alert(2)>"
    rc, out = analyse(*write_cohort(tmp_path / "hostile", pd.DataFrame(rows).T, groups), "--cohort-note", note)
    assert rc == 0
    h = (out / "report.html").read_text()
    assert len(re.findall(r"<script", h)) == 1, "only the report's own inline script"
    assert "<img src=x" not in h and "<img src=y" not in h and "<s>A01" not in h
    assert "&lt;img src=x onerror=alert(1)&gt;" in h
    assert "&lt;script&gt;alert(1)&lt;/script&gt; sp" in h
    assert "&lt;s&gt;A01" in h


# --------------------------------------------------------------------------- commands.sh replay

@pytest.mark.slow
def test_hostile_cohort_note_replays_without_running_anything(cli, tmp_path):
    note = 'x"; touch PWNED1; echo "$(touch PWNED2)" `touch PWNED3` \'q\''
    out = tmp_path / "out"
    assert cli("--demo", "--output", out, "--cohort-note", note) == 0
    work = tmp_path / "work"
    work.mkdir()
    env = dict(os.environ, CLAWBIO_ROOT=str(REPO_ROOT), PYTHON=sys.executable)
    r = subprocess.run(["bash", str(out / "reproducibility" / "commands.sh")], cwd=work, env=env,
                       capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, r.stderr
    for d in (work, out, REPO_ROOT):
        assert not list(d.glob("PWNED*")), d
    assert __import__("json").loads((out / "result.json").read_text())["data"]["cohort_note"] == note


# --------------------------------------------------------------------------- plain report prose (5 Dec 2026)

NO_AI = "No AI model is used at run time"


@pytest.mark.parametrize("which", ["demo_out", "spread_out"])
def test_each_limitation_is_short_and_the_no_ai_line_is_in_both_reports(which, request):
    """Team feedback 5 Dec 2026: one caveat per bullet, short enough to read (<= 40 words each)."""
    out = request.getfixturevalue(which)()
    text = md(out)
    lim = text.split("\n## Limitations\n", 1)[1].split("\n## ", 1)[0]
    bullets = [ln[2:] for ln in lim.splitlines() if ln.startswith("- ")]
    assert len(bullets) >= 10
    for b in bullets:
        assert len(b.split()) <= 40, b
    methods = text.split("\n## Methods and settings\n", 1)[1].split("\n## ", 1)[0]
    assert NO_AI in methods
    assert NO_AI in (out / "report.html").read_text()
