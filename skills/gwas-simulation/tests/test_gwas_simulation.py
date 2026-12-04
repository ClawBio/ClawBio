"""Tests for the ClawBio entry point: --input/--output/--demo, output contract, bundle."""
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

SKILL = Path(__file__).resolve().parents[1]
SCRIPT = SKILL / "gwas_simulation.py"
ENV = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}

# Every artifact listed in the SKILL.md "Output Structure" tree that a demo always writes.
CONTRACT = [
    "report.md",
    "result.json",
    "figures/cohort_A_null.png",
    "figures/cohort_B_oligogenic.png",
    "tables/benchmark_aggregate.tsv",
    "tables/truth_audit.tsv",
    "simulation/simulation_manifest.json",
    "simulation/simulation_report.html",
    "simulation/cohort_A/genotypes.bed",
    "simulation/truth/causal_variants.tsv",
    "full_gwas/summary.json",
    "full_gwas/report.html",
    "reproducibility/commands.sh",
    "reproducibility/environment.yml",
    "reproducibility/checksums.sha256",
]


def load_entry():
    spec = importlib.util.spec_from_file_location("gwas_simulation", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(*args):
    return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)],
                          capture_output=True, text=True, env=ENV)


def test_requires_input_or_demo(tmp_path):
    result = run("--output", tmp_path / "out")
    assert result.returncode != 0
    assert "--input" in result.stderr


@pytest.mark.parametrize("suffix", ["", ".bed", ".bim", ".fam"])
def test_input_accepts_prefix_or_any_triplet_file(tmp_path, suffix):
    for extension in ("bed", "bim", "fam"):
        (tmp_path / f"geno.{extension}").write_bytes(b"")
    assert load_entry().resolve_prefix(tmp_path / f"geno{suffix}") == tmp_path / "geno"


def test_input_with_missing_triplet_member_is_rejected(tmp_path):
    (tmp_path / "geno.bed").write_bytes(b"")
    (tmp_path / "geno.bim").write_bytes(b"")
    with pytest.raises(FileNotFoundError, match="geno.fam"):
        load_entry().resolve_prefix(tmp_path / "geno.bed")


def test_refuses_output_holding_another_tools_files(tmp_path):
    out = tmp_path / "out"
    (out / "simulation").mkdir(parents=True)
    (out / "simulation" / "keep.txt").write_text("not ours")
    result = run("--demo", "--output", out)
    assert result.returncode != 0
    assert (out / "simulation" / "keep.txt").read_text() == "not ours"


@pytest.fixture(scope="module")
def demo(tmp_path_factory):
    out = tmp_path_factory.mktemp("demo") / "out"
    result = run("--demo", "--output", out)
    assert result.returncode == 0, result.stderr[-3000:]
    return out


@pytest.mark.slow
def test_demo_writes_output_contract(demo):
    missing = [path for path in CONTRACT if not (demo / path).is_file()]
    assert not missing


@pytest.mark.slow
def test_output_structure_in_skill_md_matches_contract():
    text = (SKILL / "SKILL.md").read_text()
    for path in CONTRACT:
        assert Path(path).name in text, path


@pytest.mark.slow
def test_report_and_result_hold_no_absolute_paths(demo):
    for name in ("report.md", "result.json"):
        text = (demo / name).read_text()
        assert str(demo) not in text
        assert str(Path.home()) not in text


@pytest.mark.slow
def test_report_carries_disclaimer_and_one_source_caveat(demo):
    text = (demo / "report.md").read_text()
    assert "ClawBio is a research tool. Not a medical device." in text
    assert "one source dataset" in text


@pytest.mark.slow
def test_result_json_summarises_a_valid_run(demo):
    result = json.loads((demo / "result.json").read_text())
    assert result["skill"] == "gwas-simulation"
    assert result["input"]["name"] == "demo"
    assert result["cohorts"]["participant_overlap"] == 0
    assert result["audit"]["passed"] is True
    rows = result["audit"]["rows"]
    assert {row["trait"] for row in rows} >= {"null", "oligogenic", "polygenic"}
    # The null trait should reject near 5% at alpha 0.05 (loose bound for 72 people).
    nulls = [row["null_p_le_0.05"] for row in rows if row["trait"] == "null"]
    assert len(nulls) == 2 and all(0 < value < 0.15 for value in nulls)
    assert all(result["error_diagnostics"]["detected"].values())


@pytest.mark.slow
def test_checksums_verify_relative_to_output(demo):
    lines = (demo / "reproducibility" / "checksums.sha256").read_text().splitlines()
    assert lines
    labels = set()
    for line in lines:
        digest, label = line.split("  ", 1)
        assert not label.startswith("/")
        assert hashlib.sha256((demo / label).read_bytes()).hexdigest() == digest
        labels.add(label)
    assert {"report.md", "result.json", "tables/truth_audit.tsv"} <= labels


@pytest.mark.slow
def test_commands_sh_replays_without_machine_paths(demo):
    text = (demo / "reproducibility" / "commands.sh").read_text()
    assert "gwas_simulation.py" in text and "--demo" in text
    assert str(demo) not in text


@pytest.mark.slow
def test_rerun_into_same_output_reproduces_every_checksum(demo, tmp_path):
    before = (demo / "reproducibility" / "checksums.sha256").read_text()
    result = run("--demo", "--output", demo)
    assert result.returncode == 0, result.stderr[-3000:]
    assert (demo / "reproducibility" / "checksums.sha256").read_text() == before


def test_bed_round_trip_property():
    hypothesis = pytest.importorskip("hypothesis")
    from hypothesis import given, settings, strategies as st
    from hypothesis.extra.numpy import arrays

    sys.path.insert(0, str(SKILL / "scripts"))
    from gwas_sim_genotypes import Bed, MAGIC, encode

    @settings(deadline=None, max_examples=60)
    @given(st.integers(1, 6).flatmap(lambda variants: st.integers(1, 13).flatmap(
        lambda samples: arrays(np.int8, (variants, samples), elements=st.sampled_from([-1, 0, 1, 2])))))
    def check(calls):
        import tempfile
        with tempfile.TemporaryDirectory() as directory:
            prefix = Path(directory) / "toy"
            prefix.with_suffix(".bim").write_text("".join(
                f"1 v{i} 0 {100 + i} A C\n" for i in range(calls.shape[0])))
            prefix.with_suffix(".fam").write_text("".join(
                f"f s{i} 0 0 1 -9\n" for i in range(calls.shape[1])))
            with prefix.with_suffix(".bed").open("wb") as handle:
                handle.write(MAGIC)
                encode(calls, handle)
            np.testing.assert_array_equal(Bed(prefix).read(slice(None)), calls)

    check()
