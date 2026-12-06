"""Shared fixtures for the microbiome-cohort-stats tests.

The required internal API is listed in the module docstring of
`test_mcs_known_answers.py`. The script under test is loaded lazily with
importlib, so while it does not exist yet every test FAILS (it does not error at
collection or fixture setup), which is the red phase of red/green TDD.
"""
from __future__ import annotations

import importlib.util
import json
import os
import shutil
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
SCRIPT = SKILL_DIR / "microbiome_cohort_stats.py"
GENERATOR = SKILL_DIR / "microbiome_cohort_stats_make_demo.py"
FIXTURES = SKILL_DIR / "tests" / "fixtures"
DEMO = SKILL_DIR / "demo"
SPREAD = SKILL_DIR / "examples" / "unequal_spread"
ENVELOPE_KEYS = {"skill", "version", "completed_at", "input_checksum", "datasets", "summary", "data"}

_cache: dict[str, object] = {}


def _load(name: str, path: Path):
    if name not in _cache:
        spec = importlib.util.spec_from_file_location(name, path)
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        spec.loader.exec_module(mod)
        _cache[name] = mod
    return _cache[name]


class _Lazy:
    """Loads the module on first attribute access, inside the test body (so a missing file is a FAIL)."""

    def __init__(self, name: str, path: Path):
        self._name, self._path = name, path

    def __getattr__(self, attr):
        if not self._path.exists():
            raise FileNotFoundError(f"{self._path.name} does not exist yet (red phase)")
        return getattr(_load(self._name, self._path), attr)


@pytest.fixture(scope="session")
def mcs():
    """The skill script as a module (unique module name; loaded via spec_from_file_location)."""
    return _Lazy("microbiome_cohort_stats_under_test", SCRIPT)


@pytest.fixture(scope="session")
def gen():
    """The SYNTHETIC data generator (used for planted-truth constants such as PLANTED)."""
    return _Lazy("microbiome_cohort_stats_make_demo_under_test", GENERATOR)


def run_cli(mcs, argv) -> int:
    """Run main(argv) in-process; return the exit code (SystemExit is caught)."""
    try:
        rc = mcs.main([str(a) for a in argv])
    except SystemExit as e:
        rc = e.code if isinstance(e.code, int) else 1
    return 0 if rc is None else rc


@pytest.fixture
def cli(mcs, tmp_path, monkeypatch):
    """cli(*argv) -> exit code. HOME is a temp dir so no audit log lands in the real home."""
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir(exist_ok=True)
    return lambda *argv: run_cli(mcs, argv)


@pytest.fixture
def analyse(cli, tmp_path):
    """analyse(input, sheet, *extra, name='out') -> (exit_code, output_dir)."""

    def _go(input_path, sheet, *extra, name="out"):
        out = tmp_path / name
        rc = cli("--input", input_path, "--metadata", sheet, "--output", out, *extra)
        return rc, out

    return _go


def _session_run(mcs, tmp_path_factory, key, argv_factory):
    if key not in _cache:
        out = tmp_path_factory.mktemp(key) / "out"
        with pytest.MonkeyPatch.context() as mp:
            mp.setenv("HOME", str(tmp_path_factory.mktemp("home")))
            rc = run_cli(mcs, argv_factory(out))
        _cache[key] = (rc, out)
    return _cache[key]


@pytest.fixture(scope="session")
def demo_out(mcs, tmp_path_factory):
    """demo_out() -> Path of one shared `--demo` run (raises inside the test if the run fails)."""

    def _get():
        rc, out = _session_run(mcs, tmp_path_factory, "demo_run", lambda o: ["--demo", "--output", o])
        assert rc == 0, f"--demo exited {rc}"
        return out

    return _get


@pytest.fixture(scope="session")
def spread_out(mcs, tmp_path_factory):
    """spread_out() -> Path of one run on examples/unequal_spread (same expected proportions, different spread)."""

    def _get():
        rc, out = _session_run(
            mcs, tmp_path_factory, "spread_run",
            lambda o: ["--input", SPREAD / "bracken", "--metadata", SPREAD / "sample_sheet.csv", "--output", o])
        assert rc == 0, f"unequal_spread run exited {rc}"
        return out

    return _get


@pytest.fixture
def demo_copy(tmp_path):
    """A writable copy of demo/ (bracken dir + sample_sheet.csv) to edit."""
    dst = tmp_path / "cohort"
    shutil.copytree(DEMO, dst)
    return dst


def read_result(out: Path) -> dict:
    return json.loads((out / "result.json").read_text())


def read_report(out: Path) -> str:
    return (out / "report.md").read_text()


def read_sheet_lines(path: Path) -> list[str]:
    return path.read_text().splitlines()


def write_sheet(path: Path, header: str, rows: list[str]) -> Path:
    path.write_text("# SYNTHETIC test data, not from any person\n" + header + "\n" + "\n".join(rows) + "\n")
    return path
