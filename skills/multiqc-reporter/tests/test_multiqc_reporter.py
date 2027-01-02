"""
test_multiqc_reporter.py — Tests for the MultiQC skill
=======================================================
All tests run offline. All but one mock subprocess.run, so need no MultiQC;
test_demo_runs_with_real_multiqc needs the `multiqc-reporter` extra.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
from hypothesis import HealthCheck, example, given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL_DIR))

import multiqc_reporter  # noqa: E402


def test_multiqc_not_found():
    """check_multiqc() exits with code 1 when multiqc not on PATH."""
    with patch("multiqc_reporter.shutil.which", return_value=None):
        with pytest.raises(SystemExit) as exc:
            multiqc_reporter.check_multiqc()
    assert exc.value.code == 1


def test_missing_input_dir(tmp_path):
    """validate_input_dirs() exits with code 1 when a directory does not exist."""
    missing = str(tmp_path / "does_not_exist")
    with pytest.raises(SystemExit) as exc:
        multiqc_reporter.validate_input_dirs([missing])
    assert exc.value.code == 1


def test_cli_args_forwarded(tmp_path):
    """run_multiqc() invokes multiqc with only input dirs and --outdir (defaults)."""
    with patch("multiqc_reporter.subprocess.run") as mock_run:
        mock_run.return_value = MagicMock(returncode=0)
        multiqc_reporter.run_multiqc(
            input_dirs=[tmp_path],
            output_dir=tmp_path,
        )
    cmd = mock_run.call_args[0][0]
    assert "--export" not in cmd
    assert "--data-format" not in cmd
    assert cmd[:2] == ["multiqc", str(tmp_path)]
    assert cmd[-2:] == ["--outdir", str(tmp_path)]


def test_report_md_written(tmp_path):
    """write_report() creates report.md containing the ClawBio disclaimer."""
    multiqc_reporter.write_report(
        output_dir=tmp_path,
        input_dirs=[tmp_path / "input"],
        samples={},
    )
    report = tmp_path / "report.md"
    assert report.exists()
    assert multiqc_reporter.DISCLAIMER in report.read_text()


def test_per_sample_table(tmp_path):
    """parse_general_stats() reads multiqc_data.json and write_report() renders a table."""
    stats_dir = tmp_path / "multiqc_data"
    stats_dir.mkdir()
    fixture = {
        "report_general_stats_data": {
            "fastqc": {
                "SAMPLE_01": {"percent_duplicates": 5.5, "percent_gc": 49},
                "SAMPLE_02": {"percent_duplicates": 15.0, "percent_gc": 50},
            }
        }
    }
    (stats_dir / "multiqc_data.json").write_text(json.dumps(fixture))

    samples = multiqc_reporter.parse_general_stats(tmp_path)

    assert "SAMPLE_01" in samples
    assert "SAMPLE_02" in samples

    multiqc_reporter.write_report(
        output_dir=tmp_path,
        input_dirs=[tmp_path / "input"],
        samples=samples,
    )
    report_text = (tmp_path / "report.md").read_text()
    assert "SAMPLE_01" in report_text
    assert "SAMPLE_02" in report_text


def test_demo_mode(tmp_path):
    """make_demo_fastqc_files() creates 3 SAMPLE_XX dirs each with fastqc_data.txt."""
    multiqc_reporter.make_demo_fastqc_files(tmp_path)
    sample_dirs = [d for d in tmp_path.iterdir() if d.is_dir()]
    assert len(sample_dirs) == 3
    for d in sample_dirs:
        assert (d / "fastqc_data.txt").exists(), f"fastqc_data.txt missing in {d}"
        assert d.name.startswith("SAMPLE_")


def test_write_reproducibility_bundle(tmp_path):
    """write_reproducibility_bundle writes the three reproducibility files."""
    out = tmp_path / "run"
    out.mkdir()
    (out / "report.md").write_text("# mock\n")
    (out / "multiqc_data").mkdir()
    (out / "multiqc_data" / "multiqc_data.json").write_text("{}")

    inp = tmp_path / "qc_in"
    inp.mkdir()
    multiqc_reporter.write_reproducibility_bundle(out, demo=False, input_dirs=[inp])

    repro = out / "reproducibility"
    assert (repro / "commands.sh").exists()
    assert (repro / "environment.yml").exists()
    assert (repro / "checksums.sha256").exists()
    assert "report.md" in (repro / "checksums.sha256").read_text()
    assert "multiqc_data/multiqc_data.json" in (repro / "checksums.sha256").read_text()
    cmd = (repro / "commands.sh").read_text()
    assert "multiqc-reporter/multiqc_reporter.py" in cmd
    assert "--input" in cmd
    env_yml = (repro / "environment.yml").read_text()
    assert "clawbio-multiqc-reporter" in env_yml
    assert "python=3.12" in env_yml


def test_write_reproducibility_bundle_demo(tmp_path):
    """Demo runs write --demo in commands.sh and omit --input."""
    out = tmp_path / "run"
    out.mkdir()
    (out / "report.md").write_text("# mock\n")
    multiqc_reporter.write_reproducibility_bundle(out, demo=True, input_dirs=[])
    cmd = (out / "reproducibility" / "commands.sh").read_text()
    assert "--demo" in cmd
    assert "--input" not in cmd


@pytest.fixture
def windows_locale(monkeypatch):
    """Make Path.read_text/write_text default to cp1252, as they do on a Windows locale.

    Calls that pass an explicit ``encoding`` are unaffected, so a test using this
    fixture fails exactly when the skill relies on the platform default encoding.
    """
    real_read, real_write = Path.read_text, Path.write_text

    def read_text(self, encoding=None, errors=None, **kw):
        return real_read(self, encoding=encoding or "cp1252", errors=errors, **kw)

    def write_text(self, data, encoding=None, errors=None, **kw):
        return real_write(self, data, encoding=encoding or "cp1252", errors=errors, **kw)

    monkeypatch.setattr(Path, "read_text", read_text)
    monkeypatch.setattr(Path, "write_text", write_text)


def test_report_md_is_utf8_on_windows_locale(tmp_path, windows_locale):
    """report.md must be UTF-8 whatever the locale: clawbio/cli.py reads it as UTF-8.

    Reproduced live on Windows 11 (2026-12-07): the em dash in report.md was written
    as cp1252 byte 0x97 and `clawbio run multiqc-reporter` died with
    "'utf-8' codec can't decode byte 0x97".
    """
    multiqc_reporter.write_report(
        output_dir=tmp_path,
        input_dirs=[tmp_path / "input"],
        samples={"S1": {"percent_gc": 41}, "S2": {"total_sequences": 10}},  # S1 lacks a metric -> "—"
    )
    text = (tmp_path / "report.md").read_bytes().decode("utf-8")  # raises if not UTF-8
    assert "—" in text


def test_multiqc_json_read_as_utf8_on_windows_locale(tmp_path, windows_locale):
    """multiqc_data.json is UTF-8; a sample name with 'č' (bytes C4 8D) must survive."""
    (tmp_path / "multiqc_data").mkdir()
    payload = {"report_general_stats_data": {"fastqc": {"Dvořák_č": {"percent_gc": 41}}}}
    (tmp_path / "multiqc_data" / "multiqc_data.json").write_bytes(
        json.dumps(payload, ensure_ascii=False).encode("utf-8")
    )
    assert list(multiqc_reporter.parse_general_stats(tmp_path)) == ["Dvořák_č"]


_sample_names = st.text(
    alphabet=st.characters(blacklist_categories=("Cs",)), min_size=1, max_size=20
)


@settings(deadline=None, suppress_health_check=[HealthCheck.function_scoped_fixture])
@given(names=st.lists(_sample_names, min_size=1, max_size=5, unique=True))
@example(names=["Dvořák_č"])
@example(names=["0", "## Outputs", "## Per-Sample QC"])
@example(names=["0\n"])          # found by Hypothesis: newline broke the table row
@example(names=["a|b", "c"])     # a pipe would split a cell
def test_sample_names_round_trip_any_locale(tmp_path, windows_locale, names):
    """Property: under a cp1252 default locale, every sample name in multiqc_data.json
    comes back unchanged, and report.md is valid UTF-8 with exactly one table row per
    sample, each naming its sample (markdown-escaped)."""
    (tmp_path / "multiqc_data").mkdir(exist_ok=True)
    payload = {"report_general_stats_data": {"tool": {n: {"m": 1} for n in names}}}
    (tmp_path / "multiqc_data" / "multiqc_data.json").write_bytes(
        json.dumps(payload, ensure_ascii=False).encode("utf-8")
    )
    samples = multiqc_reporter.parse_general_stats(tmp_path)
    assert set(samples) == set(names)
    multiqc_reporter.write_report(tmp_path, [tmp_path / "in"], samples)
    text = (tmp_path / "report.md").read_bytes().decode("utf-8")
    assert "\r" not in text
    table = text.split("\n## Per-Sample QC\n", 1)[1].split("\n## Outputs\n", 1)[0]
    rows = [ln for ln in table.splitlines() if ln.startswith("| ")][1:]  # drop header
    assert len(rows) == len(names)
    for n in names:
        assert f"| {multiqc_reporter.md_cell(n)} |" in text


def test_report_has_no_absolute_input_path_outside_cwd(tmp_path, monkeypatch):
    """AGENTS.md 'Paths in outputs': report.md must not carry an input's absolute path.

    Reproduced live: report.md listed the full Windows path of the input folder.
    Outside the working directory only the directory name is recorded.
    """
    inp = tmp_path / "private" / "qc_in"
    inp.mkdir(parents=True)
    out = tmp_path / "out"
    out.mkdir()
    monkeypatch.chdir(out)
    multiqc_reporter.write_report(out, [inp.resolve()], {})
    text = (out / "report.md").read_text(encoding="utf-8")
    assert "qc_in" in text
    assert str(tmp_path) not in text
    assert "private" not in text


def test_report_input_path_relative_to_cwd(tmp_path, monkeypatch):
    """An input under the working directory is recorded relative to it."""
    inp = tmp_path / "runs" / "qc_in"
    inp.mkdir(parents=True)
    monkeypatch.chdir(tmp_path)
    multiqc_reporter.write_report(tmp_path, [inp.resolve()], {})
    text = (tmp_path / "report.md").read_text(encoding="utf-8")
    assert "runs/qc_in" in text
    assert str(tmp_path) not in text


def test_cli_command_for_repro_demo(tmp_path):
    """cli_command_for_repro uses --demo when demo=True."""
    cmd = multiqc_reporter.cli_command_for_repro(
        tmp_path / "out",
        demo=True,
        input_dirs=[],
    )
    assert "--demo" in cmd
    assert "--input" not in cmd


# ── Real MultiQC (the `multiqc-reporter` extra) ───────────────────────────────
# Every test above mocks the binary. This one runs the catalog demo end to end,
# so CI (`uv sync --all-extras`) exercises real MultiQC output parsing.

needs_multiqc = pytest.mark.skipif(
    importlib.util.find_spec("multiqc") is None,
    reason="needs multiqc (uv sync --extra multiqc-reporter)",
)


@needs_multiqc
def test_demo_runs_with_real_multiqc(tmp_path):
    from clawbio.common import demo_runner

    result = demo_runner.run_demo("multiqc-reporter", tmp_path, timeout=300)
    assert result["passed"], result["stderr_tail"]
    # A sample row proves the general-stats table was actually parsed.
    assert "| SAMPLE_01 |" in (tmp_path / "report.md").read_text()
    for name in ("commands.sh", "environment.yml", "checksums.sha256"):
        assert (tmp_path / "reproducibility" / name).is_file(), name
