"""End-to-end: the real demo through the real stage scripts, and (when the tools and a database are
installed) a real-tool run. The demo needs no tool, no database and no network."""
from __future__ import annotations

import json
import os
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = SKILL_DIR.parents[1]
SCRIPT = SKILL_DIR / "microbiome_pipeline.py"
PROFILER_DEMO = REPO_ROOT / "skills" / "microbiome-read-profiler" / "demo"


def _run(*args, env=None):
    return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], capture_output=True, text=True,
                          cwd=str(REPO_ROOT), env=env, timeout=600)


def _fake_tool_dir(tmp_path: Path) -> Path:
    """kraken2/bracken/fastp stand-ins that only print a version: changes what the profiler demo sees."""
    d = tmp_path / "fakebin"
    d.mkdir()
    for name, text in [("kraken2", "Kraken version 9.9.9"), ("bracken", "Bracken v9.9.9"),
                       ("fastp", "fastp 9.9.9")]:
        p = d / name
        p.write_text(f"#!/bin/sh\necho '{text}'\necho '{text}' >&2\n")
        p.chmod(p.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return d


@pytest.mark.slow
def test_demo_runs_both_stages_and_reruns_identically(tmp_path):
    a = tmp_path / "a"
    r1 = _run("--demo", "--output", a)
    assert r1.returncode == 0, r1.stderr
    res = json.loads((a / "result.json").read_text())
    assert [s["status"] for s in res["data"]["stages"]] == ["completed", "completed"]
    assert res["summary"]["stages_run"] == 2
    md = (a / "report.md").read_text()
    assert "Demo: stage 2 ran on the statistics skill's synthetic species tables, not on stage 1's output." in md
    assert "## Part 1: Reads to species tables" in md and "## Part 2: Group comparison" in md
    assert "data:image/png;base64," in (a / "report.html").read_text()
    # Re-runs into the same folder. The first re-run differs from the first run by one stage-1 warning
    # (the profiler reports that it replaced its earlier files); later re-runs are identical.
    assert _run("--demo", "--output", a).returncode == 0
    second = (a / "report.md").read_text()
    assert _run("--demo", "--output", a).returncode == 0
    assert (a / "report.md").read_text() == second


@pytest.mark.slow
def test_demo_report_changes_only_in_stage_1_text_when_tools_differ(tmp_path):
    """The merged report copies stage 1's text verbatim, and stage 1's demo text names the tools it
    found, so the report is not machine-independent: this is why there is no demo snapshot."""
    a, b = tmp_path / "a", tmp_path / "b"
    assert _run("--demo", "--output", a).returncode == 0
    env = dict(os.environ, PATH=f"{_fake_tool_dir(tmp_path)}{os.pathsep}/usr/bin{os.pathsep}/bin")
    assert _run("--demo", "--output", b, env=env).returncode == 0
    md_a, md_b = (a / "report.md").read_text(), (b / "report.md").read_text()
    part2 = lambda t: t[t.index("## Part 2"):t.index("## Methods")]  # noqa: E731
    assert part2(md_a) == part2(md_b)
    assert "9.9.9" in md_b and "9.9.9" not in md_a


@pytest.mark.slow
def test_demo_checksums_verify(tmp_path):
    out = tmp_path / "o"
    assert _run("--demo", "--output", out).returncode == 0
    if shutil.which("shasum") or shutil.which("sha256sum"):
        cmd = ["sha256sum", "-c", "reproducibility/checksums.sha256"] if shutil.which("sha256sum") else \
            ["shasum", "-a", "256", "-c", "reproducibility/checksums.sha256"]
        assert subprocess.run(cmd, cwd=out, capture_output=True).returncode == 0


@pytest.mark.skip(reason="left out on purpose: demo_outputs snapshots every text file, including reads/, and "
                         "the read profiler's demo report records which of kraken2, bracken and fastp are on "
                         "PATH and their versions (see that skill's own skipped snapshot). The merged "
                         "report.md copies that text verbatim, so it differs between machines too "
                         "(test_demo_report_changes_only_in_stage_1_text_when_tools_differ).")
@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):  # pragma: no cover
    pass


_HAVE_TOOLS = bool(shutil.which("kraken2") and shutil.which("bracken") and os.environ.get("KRAKEN2_DB")
                   and Path(os.environ.get("KRAKEN2_DB", "")).is_dir())


@pytest.mark.slow
@pytest.mark.skipif(not _HAVE_TOOLS, reason="needs kraken2, bracken and $KRAKEN2_DB")
def test_real_tools_on_random_demo_reads_skip_stage_2(tmp_path):
    """The profiler's demo reads are random sequences: Kraken2 classifies none of them (profiler SKILL.md,
    measured 5 Dec 2026 with Standard-8), so stage 1 profiles 0 samples and stage 2 must not run."""
    out = tmp_path / "o"
    r = _run("--input", PROFILER_DEMO, "--metadata", PROFILER_DEMO / "sample_sheet.csv",
             "--kraken2-db", os.environ["KRAKEN2_DB"], "--threads", "1", "--output", out)
    assert r.returncode == 1
    res = json.loads((out / "result.json").read_text())
    reads, stats = res["data"]["stages"]
    assert reads["summary"]["samples_profiled"] == 0
    assert stats["status"] == "skipped" and stats["summary"] is None
    assert not (out / "stats").exists()
