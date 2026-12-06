"""Shared fixtures for the microbiome-read-profiler tests.

No real kraken2/bracken/fastp is needed: `fake_tools` (fastp missing) and `fake_tools_fastp`
(fastp found) replace the tool lookup, version
probe and command runner with fakes that copy the hand-written SYNTHETIC fixtures in
`tests/fixtures/` (see its README) to the paths named in the command.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location("mrp_test_helpers", Path(__file__).with_name("mrp_test_helpers.py"))
_helpers = importlib.util.module_from_spec(_spec)
sys.modules["mrp_test_helpers"] = _helpers
_spec.loader.exec_module(_helpers)

from mrp_test_helpers import SCRIPT, FakeRunner, load_module, pair_records, write_fastq  # noqa: E402


@pytest.fixture(scope="session")
def mrp():
    """The skill's main module (its siblings are reachable as mrp.fq, mrp.tools, mrp.report)."""
    return load_module("microbiome_read_profiler", SCRIPT)


@pytest.fixture(scope="session")
def fq(mrp):
    return mrp.fq


@pytest.fixture(scope="session")
def tools(mrp):
    return mrp.tools


@pytest.fixture
def fake_db(tmp_path) -> Path:
    """A database directory with the files the skill checks for (empty .k2d stand-ins)."""
    db = tmp_path / "dbs" / "k2_fake_20240101"
    db.mkdir(parents=True)
    for name in ("hash.k2d", "opts.k2d", "taxo.k2d"):
        (db / name).write_bytes(b"")
    (db / "inspect.txt").write_text("# SYNTHETIC inspect.txt for tests\n")
    for n in (100, 150):
        (db / f"database{n}mers.kmer_distrib").write_text("synthetic\n")
    return db


@pytest.fixture
def fake_tools(tools, monkeypatch):
    """Tools 'found' with fixed versions; the runner copies fixtures. Returns the runner."""
    runner = FakeRunner()
    monkeypatch.setattr(tools, "which", lambda name: None if name == "fastp" else f"/fake/bin/{name}")
    monkeypatch.setattr(tools, "tool_version", lambda name: {"kraken2": "Kraken version 2.17.1",
                                                             "bracken": "Bracken v3.0.1",
                                                             "fastp": "fastp 1.4.0"}[name])
    monkeypatch.setattr(tools, "run_command", runner)
    monkeypatch.delenv("KRAKEN2_DB", raising=False)
    return runner


@pytest.fixture
def fake_tools_fastp(fake_tools, tools, monkeypatch):
    """As `fake_tools`, with fastp also 'found' (fake_tools alone leaves fastp missing)."""
    monkeypatch.setattr(tools, "which", lambda name: f"/fake/bin/{name}")
    return fake_tools


@pytest.fixture
def paired_dir(tmp_path) -> Path:
    d = tmp_path / "reads"
    d.mkdir()
    r1, r2 = pair_records(20)
    write_fastq(d / "S1_R1.fastq.gz", r1)
    write_fastq(d / "S1_R2.fastq.gz", r2)
    return d
