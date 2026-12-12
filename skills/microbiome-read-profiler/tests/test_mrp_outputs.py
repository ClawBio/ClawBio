"""End-to-end behaviour with faked tools: exclusions, not-run reports, exit codes, output contract."""
from __future__ import annotations

import hashlib
import json
import re
import shlex
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from mrp_test_helpers import DEMO, ENVELOPE_KEYS, FIXTURES, FakeRunner, pair_records, write_fastq


def _run(mrp, *args) -> int:
    return mrp.main([str(a) for a in args])


def _result(out: Path) -> dict:
    return json.loads((out / "result.json").read_text())


def _all_outputs(out: Path) -> set[str]:
    return {p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file()}


# ----------------------------------------------------------------- full run (faked tools)

def test_profiled_sample_outputs(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "out"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out, "--threads", 2) == 0
    res = _result(out)
    assert ENVELOPE_KEYS <= set(res) and res["status"] == "completed"
    assert res["summary"]["samples_found"] == 1 and res["summary"]["samples_profiled"] == 1
    assert (out / "kreports" / "S1.kreport").is_file()
    clean = pd.read_csv(out / "bracken" / "S1.bracken", sep="\t")
    assert "Homo sapiens" not in set(clean["name"])
    (row,) = res["data"]["samples"]
    # known answers from fixtures/synthetic.kreport and synthetic.bracken (see fixtures/README.md)
    assert (row["total_fragments"], row["classified_pct"], row["host_reads_measured"], row["host_pct"]) == \
           (1000, 80.0, 50, 5.0)
    assert row["bracken_host_reads_removed"] == 50
    assert row["read_length_measured"] == 100 and row["read_length_bracken"] == 100
    summary = pd.read_csv(out / "tables" / "read_summary.csv")
    assert summary.loc[0, "sample_id"] == "S1" and summary.loc[0, "status"] == "profiled"
    md = (out / "report.md").read_text()
    assert "host-read removal was not run by this skill" in md.lower()
    assert "read qc (fastp) not run" in md.lower()
    assert "proposed default" in md and "## Defaults awaiting sign-off" in md


def test_commands_used_confidence_and_suppressed_output(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", tmp_path / "o", "--confidence", 0.05)
    k = [c["cmd"] for c in fake_tools.calls if c["cmd"][0] == "kraken2"][0]
    assert k[k.index("--confidence") + 1] == "0.05" and k[k.index("--output") + 1] == "-"
    assert "--paired" in k and "--gzip-compressed" in k
    b = [c["cmd"] for c in fake_tools.calls if c["cmd"][0] == "bracken"][0]
    assert b[b.index("-t") + 1] == "10" and b[b.index("-r") + 1] == "100"


def test_default_confidence_is_kraken2_default_zero(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", tmp_path / "o")
    k = [c["cmd"] for c in fake_tools.calls if c["cmd"][0] == "kraken2"][0]
    assert k[k.index("--confidence") + 1] == "0.0"


def test_database_from_environment(mrp, fake_tools, fake_db, paired_dir, tmp_path, monkeypatch):
    monkeypatch.setenv("KRAKEN2_DB", str(fake_db))
    assert _run(mrp, "--input", paired_dir, "--output", tmp_path / "o") == 0
    assert _result(tmp_path / "o")["data"]["database"]["name"] == "k2_fake_20240101"


def test_missing_bracken_output_is_exclusion(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    fake_tools.bracken = None
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 1  # nothing profiled
    (row,) = _result(out)["data"]["samples"]
    assert row["status"] == "excluded" and row["reason_code"] == "no_bracken_output"
    assert _result(out)["summary"]["excluded_no_bracken_output"] == 1
    assert not (out / "bracken" / "S1.bracken").exists()
    assert "DATA QUALITY WARNING" not in (out / "report.md").read_text()
    assert any(w.startswith("S1 excluded: ") for w in _result(out)["data"]["warnings"])


def test_bracken_failure_is_exclusion(mrp, tools, fake_tools, fake_db, paired_dir, tmp_path, monkeypatch):
    monkeypatch.setattr(tools, "run_command", FakeRunner(bracken_fails=True))
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    assert _result(out)["data"]["samples"][0]["reason_code"] == "bracken_failed"


def test_truncated_gzip_sample_not_profiled(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    a, _ = pair_records(3000, prefix="t")
    full = write_fastq(tmp_path / "T.fastq.gz", a)
    (paired_dir / "T.fastq.gz").write_bytes(full.read_bytes()[:4000])
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 0
    rows = {r["sample_id"]: r for r in _result(out)["data"]["samples"]}
    assert rows["T"]["status"] == "excluded" and rows["T"]["reason_code"] == "truncated_gzip"
    assert all("T.fastq.gz" not in " ".join(c["cmd"]) for c in fake_tools.calls)
    assert _result(out)["summary"]["excluded_truncated_gzip"] == 1


def test_interleaved_sample_deinterleaved_and_temp_removed(mrp, fake_tools, fake_db, tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    a, b = pair_records(10)
    write_fastq(reads / "IL.fastq.gz", [x for p in zip(a, b) for x in p])
    out = tmp_path / "o"
    assert _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", out) == 0
    (row,) = _result(out)["data"]["samples"]
    assert row["layout"] == "interleaved" and row["status"] == "profiled"
    k = [c["cmd"] for c in fake_tools.calls if c["cmd"][0] == "kraken2"][0]
    assert "--paired" in k and "--gzip-compressed" not in k  # temp mates are written uncompressed
    assert not any(p.name.startswith(".tmp") for p in out.iterdir())


def test_single_end_recorded(mrp, fake_tools, fake_db, tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    write_fastq(reads / "SE.fastq", [(f"r{i}", "ACGT" * 25) for i in range(10)])
    _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", tmp_path / "o")
    (row,) = _result(tmp_path / "o")["data"]["samples"]
    assert row["layout"] == "single-end"
    k = [c["cmd"] for c in fake_tools.calls if c["cmd"][0] == "kraken2"][0]
    assert "--paired" not in k


def test_single_fastq_file_as_input(mrp, fake_tools, fake_db, tmp_path):
    p = write_fastq(tmp_path / "one.fastq", [(f"r{i}", "ACGT" * 25) for i in range(4)])
    assert _run(mrp, "--input", p, "--kraken2-db", fake_db, "--output", tmp_path / "o") == 0
    assert _result(tmp_path / "o")["summary"]["samples_profiled"] == 1


def test_requested_read_length_without_file_excludes(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out, "--read-length", 75)
    (row,) = _result(out)["data"]["samples"]
    assert row["reason_code"] == "no_kmer_distrib"
    assert not any(c["cmd"][0] == "kraken2" for c in fake_tools.calls)


# ----------------------------------------------------------------- sample sheet

def test_sample_sheet_mismatch_listed_and_copied(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    sheet = tmp_path / "sheet.csv"
    sheet.write_text("sample_id,group,sample_type\nS9,A,sample\n")
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out, "--metadata", sheet)
    res = _result(out)
    assert res["data"]["sample_sheet"]["not_in_sheet"] == ["S1"]
    assert res["data"]["sample_sheet"]["sheet_only"] == ["S9"]
    assert res["summary"]["samples_not_in_sheet"] == 1 and res["summary"]["samples_in_sheet_only"] == 1
    assert (out / "sample_sheet.csv").read_bytes() == sheet.read_bytes()
    md = (out / "report.md").read_text()
    assert "S9" in md and "S1" in md


def test_bad_sample_sheet_is_input_error(mrp, fake_tools, fake_db, paired_dir, tmp_path, capsys):
    sheet = tmp_path / "sheet.csv"
    sheet.write_text("sample_id,group\nS1,A\n")
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", tmp_path / "o",
                "--metadata", sheet) == 2
    assert "sample_type" in capsys.readouterr().err


def test_missing_input_is_error(mrp, tmp_path, capsys):
    assert _run(mrp, "--input", tmp_path / "nope", "--output", tmp_path / "o") == 2


def test_no_fastq_found_is_error(mrp, tmp_path):
    (tmp_path / "empty").mkdir()
    assert _run(mrp, "--input", tmp_path / "empty", "--output", tmp_path / "o") == 2


# ----------------------------------------------------------------- not run / check

def test_real_run_without_database_reports_not_run(mrp, fake_tools, paired_dir, tmp_path):
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--output", out) == 1
    res = _result(out)
    assert res["status"].startswith("not run") and "database" in res["status"]
    assert res["data"]["planned_commands"] and not fake_tools.calls
    assert (out / "report.md").is_file() and (out / "reproducibility" / "checksums.sha256").is_file()


def test_real_run_without_tools_reports_not_run(mrp, tools, fake_db, paired_dir, tmp_path, monkeypatch):
    monkeypatch.setattr(tools, "which", lambda name: None)
    called = []
    monkeypatch.setattr(tools, "run_command", lambda *a, **k: called.append(a))
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 1
    res = _result(out)
    assert "kraken2" in res["status"] and "bracken" in res["status"] and not called
    assert "not run" in (out / "report.md").read_text()


def test_demo_without_database_exits_zero(mrp, tools, tmp_path, monkeypatch):
    monkeypatch.delenv("KRAKEN2_DB", raising=False)
    called = []
    monkeypatch.setattr(tools, "run_command", lambda *a, **k: called.append(a))
    out = tmp_path / "demo"
    assert _run(mrp, "--demo", "--output", out) == 0
    res = _result(out)
    assert res["status"].startswith("not run") and not called
    rows = {r["sample_id"]: r for r in res["data"]["samples"]}
    assert set(rows) == {"demoA", "demoB", "demoC", "demoD"}
    assert rows["demoD"]["reason_code"] == "truncated_gzip"
    assert rows["demoC"]["layout"] == "interleaved"
    assert res["data"]["sample_sheet"]["sheet_only"] == ["demoE"]
    assert "SYNTHETIC" in (out / "report.md").read_text()


def test_check_mode_runs_nothing(mrp, fake_tools, fake_db, paired_dir, tmp_path, capsys):
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out, "--check") == 0
    assert not fake_tools.calls
    res = _result(out)
    assert res["status"] == "check only: not run"
    printed = capsys.readouterr().out
    assert "kraken2 --db" in printed and "bracken -d" in printed


def test_check_mode_without_tools_still_exits_zero(mrp, tools, paired_dir, tmp_path, monkeypatch):
    monkeypatch.setattr(tools, "which", lambda name: None)
    monkeypatch.delenv("KRAKEN2_DB", raising=False)
    assert _run(mrp, "--input", paired_dir, "--output", tmp_path / "o", "--check") == 0


# ----------------------------------------------------------------- output contract

def test_checksums_cover_every_output(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    sheet = tmp_path / "sheet.csv"
    sheet.write_text("sample_id,group,sample_type\nS1,A,sample\n")
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out, "--metadata", sheet)
    lines = (out / "reproducibility" / "checksums.sha256").read_text().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines}
    assert set(listed) == _all_outputs(out) - {"reproducibility/checksums.sha256"}
    for label, digest in listed.items():
        assert hashlib.sha256((out / label).read_bytes()).hexdigest() == digest
    for required in ("report.md", "report.html", "result.json", "tables/read_summary.csv",
                     "bracken/S1.bracken", "kreports/S1.kreport", "sample_sheet.csv",
                     "reproducibility/commands.sh", "reproducibility/environment.yml"):
        assert required in listed


def test_no_absolute_paths_in_shared_outputs(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    for name in ("report.md", "report.html", "result.json", "tables/read_summary.csv"):
        text = (out / name).read_text()
        assert str(tmp_path) not in text, name
        assert str(Path.home()) not in text, name


def test_datasets_record_database(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    res = _result(out)
    names = {d["name"]: d["version"] for d in res["datasets"]}
    assert names["k2_fake_20240101"] == "2024-01-01"
    assert names["k2_fake_20240101/database100mers.kmer_distrib"] == "2024-01-01"
    tools = res["data"]["tools"]
    assert tools["kraken2"]["version"] == "2.17.1" and tools["bracken"]["version"] == "3.0.1"
    params = res["data"]["parameters"]
    assert params["confidence"] == 0.0 and params["bracken_threshold"] == 10 and params["bracken_level"] == "S"


def test_next_step_command_printed(mrp, fake_tools, fake_db, paired_dir, tmp_path, capsys, monkeypatch):
    monkeypatch.setattr(mrp.report, "cohort_stats_installed", lambda: True)
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    printed = capsys.readouterr().out
    assert "microbiome_cohort_stats.py" in printed and "--input" in printed and "bracken" in printed
    assert "microbiome_cohort_stats.py" in (out / "report.md").read_text()


def test_next_step_not_offered_without_cohort_stats(mrp, fake_tools, fake_db, paired_dir, tmp_path, capsys,
                                                    monkeypatch):
    """A checkout without microbiome-cohort-stats gets no command it cannot run (PR #1133 audit)."""
    monkeypatch.setattr(mrp.report, "cohort_stats_installed", lambda: False)
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    printed = capsys.readouterr().out
    md = (out / "report.md").read_text()
    html = (out / "report.html").read_text()
    for text in (printed, md, html):
        assert "microbiome_cohort_stats.py" not in text
        assert mrp.report.COHORT_NOT_INSTALLED in text


def test_deterministic_outputs(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    outs = []
    for name in ("a", "b"):
        out = tmp_path / name
        _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
        outs.append(out)
    a, b = outs
    for rel in ("bracken/S1.bracken", "tables/read_summary.csv", "kreports/S1.kreport"):
        assert (a / rel).read_bytes() == (b / rel).read_bytes()
    ra, rb = _result(a), _result(b)
    assert ra["summary"] == rb["summary"] and ra["data"] == rb["data"]
    assert ra["input_checksum"] == rb["input_checksum"]


# ----------------------------------------------------------------- demo data

def test_demo_files_are_regenerated_identically(tmp_path):
    import importlib.util
    from mrp_test_helpers import GENERATOR
    spec = importlib.util.spec_from_file_location("mrp_make_demo_test", GENERATOR)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.write_demo(tmp_path)
    for f in sorted(DEMO.iterdir()):
        assert (tmp_path / f.name).read_bytes() == f.read_bytes(), f.name


# No demo snapshot test: the demo report records which of kraken2, bracken and fastp are on PATH and their
# versions, so a snapshot would differ between machines (CI has none of them). This test pins the parts of the
# demo that are the same on every machine instead.
def test_demo_outputs_that_do_not_depend_on_the_machine(mrp, tmp_path):
    """Expected values come from the demo generator (microbiome_read_profiler_make_demo.py): demoA and demoB are
    paired (200 and 150 pairs), demoC interleaved (120 pairs), demoD an interleaved file truncated on purpose.
    --demo never uses a Kraken2 database, so no sample is profiled on any machine."""
    out = tmp_path / "demo"
    assert _run(mrp, "--demo", "--output", out) == 0
    res = _result(out)
    samples = {s["sample_id"]: s for s in res["data"]["samples"]}
    assert sorted(samples) == ["demoA", "demoB", "demoC", "demoD"]
    assert [samples[s]["layout"] for s in sorted(samples)] == ["paired", "paired", "interleaved", "interleaved"]
    assert samples["demoD"]["status"] == "excluded" and samples["demoD"]["reason_code"] == "truncated_gzip"
    assert all(samples[s]["status"] == "not run" for s in ("demoA", "demoB", "demoC"))
    assert res["input_checksum"].startswith("sha256:") and len(res["input_checksum"]) == len("sha256:") + 64
    md = (out / "report.md").read_text()
    assert "SYNTHETIC random reads, not from any organism or person" in md
    assert "| demoD |" in md and "excluded: truncated_gzip" in md
    for name in ("commands.sh", "environment.yml", "checksums.sha256"):
        assert (out / "reproducibility" / name).is_file()
    for line in (out / "reproducibility" / "checksums.sha256").read_text().splitlines():
        digest, rel = line.split(maxsplit=1)
        assert hashlib.sha256((out / rel.lstrip("*")).read_bytes()).hexdigest() == digest, rel


def test_no_classified_reads_skips_bracken(mrp, tools, fake_tools, fake_db, paired_dir, tmp_path, monkeypatch):
    """fixtures/synthetic_unclassified.kreport: 200 of 200 fragments unclassified."""
    from mrp_test_helpers import FIXTURES
    runner = FakeRunner(kreport=FIXTURES / "synthetic_unclassified.kreport")
    monkeypatch.setattr(tools, "run_command", runner)
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 1
    (row,) = _result(out)["data"]["samples"]
    assert row["reason_code"] == "no_reads_classified"
    assert (row["total_fragments"], row["classified_pct"], row["unclassified_pct"]) == (200, 0.0, 100.0)
    assert [c["cmd"][0] for c in runner.calls] == ["kraken2"]


# ----------------------------------------------------------------- review round 1 (code)

def test_leading_dash_file_names_reach_tools_as_absolute_paths(mrp, fake_tools, fake_db, tmp_path, monkeypatch):
    """A FASTQ named '-dash.fastq' with --input . must not be read by kraken2 as an option."""
    reads = tmp_path / "reads"
    reads.mkdir()
    write_fastq(reads / "-dash.fastq", [(f"r{i}", "ACGT" * 25) for i in range(5)])
    monkeypatch.chdir(reads)
    out = tmp_path / "o"
    assert _run(mrp, "--input", ".", "--kraken2-db", fake_db, "--output", out) == 0
    k = [c["cmd"] for c in fake_tools.calls if c["cmd"][0] == "kraken2"][0]
    read_args = k[k.index("--output") + 2:]
    assert read_args and all(a.startswith("/") for a in read_args)
    for c in fake_tools.calls:
        for flag in ("--db", "--report", "-d", "-i", "-o", "-w"):
            if flag in c["cmd"]:
                assert c["cmd"][c["cmd"].index(flag) + 1].startswith("/"), (c["cmd"][0], flag)


def test_unreadable_kraken2_report_is_exclusion_not_traceback(mrp, tools, fake_tools, fake_db, paired_dir,
                                                              tmp_path, monkeypatch, capsys):
    bad = tmp_path / "bad.kreport"
    bad.write_text("this is not a kraken2 report\n")
    monkeypatch.setattr(tools, "run_command", FakeRunner(kreport=bad))
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 1
    (row,) = _result(out)["data"]["samples"]
    assert row["status"] == "excluded" and row["reason_code"] == "kraken2_failed"
    assert "Traceback" not in capsys.readouterr().err


def test_demo_is_machine_independent(mrp, tools, fake_tools, fake_db, tmp_path, monkeypatch):
    """--demo: threads 1 unless given; $KRAKEN2_DB ignored unless --kraken2-db is passed."""
    monkeypatch.setenv("KRAKEN2_DB", str(fake_db))
    out = tmp_path / "demo"
    assert _run(mrp, "--demo", "--output", out) == 0
    res = _result(out)
    assert res["data"]["parameters"]["threads"] == 1
    assert res["status"].startswith("not run") and not fake_tools.calls
    assert res["data"]["database"]["source"] == "not given"
    assert re.search(r"--threads[\s\\]+1\b", (out / "reproducibility" / "commands.sh").read_text())


def test_demo_uses_database_when_passed(mrp, fake_tools, fake_db, tmp_path):
    out = tmp_path / "demo"
    assert _run(mrp, "--demo", "--kraken2-db", fake_db, "--output", out) == 0
    assert _result(out)["status"] == "completed"


def test_report_carries_no_number_from_another_run(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    md = (out / "report.md").read_text()
    assert "7.14" not in md and "SRR38402476" not in md
    # standing statement (holds for every run): kept in SKILL.md, not repeated in each report
    assert "not taken from run metadata" not in md and "not taken from run metadata" in _skill_method_limits()


def test_datasets_list_kmer_distrib_only_where_bracken_ran(mrp, tools, fake_tools, fake_db, paired_dir, tmp_path,
                                                           monkeypatch):
    monkeypatch.setattr(tools, "run_command", FakeRunner(kreport=FIXTURES / "synthetic_unclassified.kreport"))
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    names = [d["name"] for d in _result(out)["datasets"]]
    assert not any("kmer_distrib" in n for n in names)


def test_temp_folder_removed_when_kraken2_fails_on_interleaved(mrp, tools, fake_tools, fake_db, tmp_path,
                                                               monkeypatch):
    monkeypatch.setattr(tools, "run_command", FakeRunner(kraken2_fails=True))
    reads = tmp_path / "reads"
    reads.mkdir()
    a, b = pair_records(10)
    write_fastq(reads / "IL.fastq.gz", [x for p in zip(a, b) for x in p])
    out = tmp_path / "o"
    assert _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", out) == 1
    assert _result(out)["data"]["samples"][0]["reason_code"] == "kraken2_failed"
    assert not [p for p in out.iterdir() if p.name.startswith(".tmp")]
    assert not list(out.rglob("*.fastq"))


# ----------------------------------------------------------------- review round 1 (science)

def test_homo_sapiens_wording_and_limits(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    for name in ("report.md", "report.html"):
        text = (out / name).read_text()
        assert "Homo sapiens reads (Kraken2 estimate)" in text, name
        assert "Host reads (measured)" not in text and "host reads (measured)" not in text, name
    md = (out / "report.md").read_text()
    # (a) capped database, (b) human reads assigned to microbial taxa, (c) not a host-removal measure: these hold
    # for every run, so they live in SKILL.md "Method limits (apply to every run)", not in the report (5 Dec 2026)
    limits = _skill_method_limits()
    for phrase in ("keeps only a subset of human minimizers", "Gihawi et al. 2023",
                   "is not an alignment-based host measure"):
        for name in ("report.md", "report.html"):
            assert phrase not in (out / name).read_text(), (phrase, name)
        assert phrase in limits, phrase
    assert "Homo sapiens reads (Bracken new_est_reads" in md and "Kraken2 clade count" in md


def test_confidence_caveat_and_species_taxa(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    """synthetic.kreport has 3 species-level (S) rows; synthetic.bracken keeps 3 rows (incl. Homo sapiens)."""
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    md = (out / "report.md").read_text()
    limits = "\n".join(_limitation_bullets(md))
    assert "upper bound that includes misassigned reads" in limits            # confidence 0 and Kraken2 ran
    assert "species with few reads are the most likely false positives" in limits
    assert "Wright et al. 2023" not in md and "No published threshold exists for this database" not in md
    assert "Wright et al. 2023" in _skill_method_limits()
    assert "Bracken -t 10 removed" not in md  # Bracken kept 3 of 3: nothing removed, nothing to state
    (row,) = _result(out)["data"]["samples"]
    assert (row["species_taxa_kraken2"], row["species_taxa_bracken"]) == (3, 3)


def test_renormalised_fraction_denominator_named(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    md = (out / "report.md").read_text()
    assert "share of the non-host, species-level Bracken reads, not of total reads" in md


def test_profiling_record_fields(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out, "--confidence", 0.05)
    (row,) = _result(out)["data"]["samples"]
    assert row["bracken_reads_after_host_removal"] == 700  # 600 + 100 (fixtures/README.md)
    assert row["confidence"] == 0.05 and row["database"] == "k2_fake_20240101"
    assert row["database_version"] == "2024-01-01" and row["subsampling"] == "not stated"
    assert row["kmer_distrib"] == "database100mers.kmer_distrib"
    for key in ("sample_id", "total_fragments", "classified_pct", "unclassified_pct", "host_pct", "status"):
        assert key in row  # keys read by microbiome-cohort-stats --profiler-record
    csv = pd.read_csv(out / "tables" / "read_summary.csv")
    for col in ("bracken_reads_after_host_removal", "species_taxa_kraken2", "species_taxa_bracken", "subsampling",
                "kmer_distrib", "read_qc", "quality_placeholder"):
        assert col in csv.columns


def test_subsample_note_recorded(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    note = "first 200,000 read pairs per run (fastq-dump -X 200000)"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out, "--subsample-note", note)
    assert _result(out)["data"]["samples"][0]["subsampling"] == note
    assert note in (out / "report.md").read_text()


def test_classified_share_per_group(mrp, fake_tools, fake_db, tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    a, b = pair_records(5)
    for sid in ("M1", "I1"):
        write_fastq(reads / f"{sid}_R1.fastq", a)
        write_fastq(reads / f"{sid}_R2.fastq", b)
    sheet = tmp_path / "sheet.csv"
    sheet.write_text("sample_id,group,sample_type\nM1,mother,sample\nI1,infant,sample\n")
    out = tmp_path / "o"
    _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", out, "--metadata", sheet)
    groups = _result(out)["data"]["classified_pct_by_group"]
    assert groups["mother"] == {"n": 1, "min": 80.0, "max": 80.0, "median": 80.0}
    assert groups["infant"]["n"] == 1
    md = (out / "report.md").read_text()
    assert "Unequal database coverage between groups can create or hide differences" in md  # group section note
    # both groups have the same median (80.0): the Limitations bullet is not triggered
    assert not [b for b in _limitation_bullets(md) if "Unequal database coverage" in b]


def test_previous_result_listing_is_recorded(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    files = _result(out)["data"]["run_files"]
    assert sorted(files) == ["bracken/S1.bracken", "bracken_raw/S1.bracken", "kreports/S1.bracken.kreport",
                             "kreports/S1.kreport"]


# ----------------------------------------------------------------- round-2 code and science review

HOSTILE_NOTE = "x; $(touch PWNED) `touch PWNED2` 'single' \"double\" $HOME & | > y"


@pytest.mark.parametrize("note", ["first 200,000 read pairs per run (fastq-dump -X 200000)", HOSTILE_NOTE])
def test_subsample_note_is_shell_quoted_in_commands_sh(mrp, fake_tools, fake_db, paired_dir, tmp_path, note):
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out, "--subsample-note", note) == 0
    sh = out / "reproducibility" / "commands.sh"
    assert subprocess.run(["bash", "-n", str(sh)], capture_output=True).returncode == 0
    joined = sh.read_text().replace("\\\n", " ")
    (line,) = [ln for ln in joined.splitlines() if "--subsample-note" in ln and not ln.lstrip().startswith("#")]
    args = shlex.split(line)
    assert args[args.index("--subsample-note") + 1] == note


def test_report_header_shows_skill_version(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    from mrp_test_helpers import SKILL_DIR
    version = re.search(r'^\s*version:\s*"?([0-9][^"\s]*)"?', (SKILL_DIR / "SKILL.md").read_text(), re.M).group(1)
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    head = (out / "report.md").read_text().split("## ", 1)[0]
    assert f"microbiome-read-profiler {version}" in head
    assert _result(out)["version"] == version


def test_host_estimate_alias_key(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    (row,) = _result(out)["data"]["samples"]
    assert row["host_reads_kraken2_estimate"] == row["host_reads_measured"] == 50  # fixtures/synthetic.kreport
    csv = pd.read_csv(out / "tables" / "read_summary.csv")
    cols = list(csv.columns)
    assert cols.index("host_reads_kraken2_estimate") == cols.index("host_reads_measured") + 1


def test_report_wording_round2(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    md = (out / "report.md").read_text()
    assert "kept by Bracken -t (incl. Homo sapiens)" in md
    assert "team statement, no source yet" in md


# ----------------------------------------------------------------- defaults awaiting sign-off (report declutter)

SIGNOFF_NAMES = [
    "Kraken2 confidence", "Bracken threshold", "Bracken read-length rule", "Mostly human warning share",
    "Unclassified-share limit", "fastp minimum read length", "fastp polyG trimming", "Quality-binning cut-off",
    "Fraction renormalisation", "Reference under-representation statement",
]
SIGNOFF_INTRO = ("These are working defaults chosen by the team, not published thresholds, pending review by a "
                 "domain expert.")


def _md_section(md: str, title: str) -> str:
    body = md.split(f"## {title}\n", 1)[1]
    return body.split("\n## ", 1)[0]


def _limitation_bullets(md: str) -> list[str]:
    """Bullets of report.md's Limitations section; [] when the section is absent (nothing triggered)."""
    if "\n## Limitations\n" not in md:
        return []
    return [ln[2:] for ln in _md_section(md, "Limitations").splitlines() if ln.startswith("- ")]


def _skill_method_limits() -> str:
    from mrp_test_helpers import SKILL_DIR
    return _md_section((SKILL_DIR / "SKILL.md").read_text(), "Method limits (apply to every run)")


def _binned_run(mrp, tmp_path, *extra) -> Path:
    reads = tmp_path / "reads"
    reads.mkdir()
    r1, r2 = pair_records(10)
    write_fastq(reads / "B_R1.fastq", r1, qual_chars="F:,")
    write_fastq(reads / "B_R2.fastq", r2, qual_chars="F:,")
    out = tmp_path / "o"
    return reads, out


def test_reports_carry_no_todo_token(mrp, fake_tools_fastp, fake_db, tmp_path, monkeypatch):
    """Developer markers stay in code and SKILL.md; shared reports say "proposed default" instead."""
    reads, out = _binned_run(mrp, tmp_path)
    assert _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", out) == 0
    demo_out = tmp_path / "demo"
    monkeypatch.delenv("KRAKEN2_DB", raising=False)
    assert _run(mrp, "--demo", "--output", demo_out) == 0
    for o in (out, demo_out):
        for name in ("report.md", "report.html", "tables/read_summary.csv"):
            assert "TODO" not in (o / name).read_text(), f"{o.name}/{name}"
    md = (out / "report.md").read_text()
    assert "proposed default" in md


def test_defaults_awaiting_signoff_section_lists_each_item_once(mrp, fake_tools_fastp, fake_db, tmp_path):
    reads, out = _binned_run(mrp, tmp_path)
    assert _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", out,
                "--confidence", 0.05, "--bracken-threshold", 7) == 0
    md = (out / "report.md").read_text()
    assert md.count("## Defaults awaiting sign-off") == 1
    section = _md_section(md, "Defaults awaiting sign-off")
    assert SIGNOFF_INTRO in section
    for name in SIGNOFF_NAMES:
        assert section.count(f"**{name}**") == 1, name
    html = (out / "report.html").read_text()
    assert "Defaults awaiting sign-off" in html and SIGNOFF_INTRO in html
    assert all(name in html for name in SIGNOFF_NAMES)

    items = {d["name"]: d for d in _result(out)["data"]["defaults_awaiting_signoff"]}
    assert set(SIGNOFF_NAMES) <= set(items)
    assert all({"name", "value", "basis"} <= set(d) for d in items.values())
    # values are the ones this run used (arguments), not the constants' defaults
    assert "0.05" in items["Kraken2 confidence"]["value"]
    assert "7" in items["Bracken threshold"]["value"]
    assert "90" in items["Mostly human warning share"]["value"]
    assert items["Unclassified-share limit"]["value"].startswith("none")
    assert "15" in items["fastp minimum read length"]["value"]
    assert "4" in items["Quality-binning cut-off"]["value"]
    assert items["Reference under-representation statement"]["basis"] is None
    assert "team statement, no source yet" in items["Reference under-representation statement"]["value"]


def test_defaults_awaiting_signoff_present_without_fastp(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    items = {d["name"]: d for d in _result(out)["data"]["defaults_awaiting_signoff"]}
    assert set(SIGNOFF_NAMES) <= set(items)
    assert "not run" in items["fastp minimum read length"]["value"]
    assert "Defaults awaiting sign-off" in (out / "report.md").read_text()


def test_skill_md_and_code_keep_todo_markers():
    from mrp_test_helpers import SKILL_DIR
    assert (SKILL_DIR / "SKILL.md").read_text().count("TODO(science-lead)") >= 5
    main_src = (SKILL_DIR / "microbiome_read_profiler.py").read_text()
    assert "# TODO(science-lead): Kraken2 confidence" in main_src
    assert "# TODO(science-lead): Bracken minimum reads" in main_src
    assert "TODO(science-lead)" in (SKILL_DIR / "microbiome_read_profiler_fastp.py").read_text()
    assert "# TODO(science-lead): at most 4 distinct quality characters" in \
        (SKILL_DIR / "microbiome_read_profiler_report.py").read_text()


# ----------------------------------------------------------------- plain report prose (5 Dec 2026)

NO_AI = "No AI model is used at run time"
SKILL_MD_POINTER = ("Limits and exclusions that apply to every run of this method are listed in the skill's "
                    "SKILL.md.")


def test_demo_limitations_are_short_and_the_no_ai_line_is_in_both_reports(mrp, tmp_path, monkeypatch):
    """Team feedback 5 Dec 2026: one caveat per bullet, short enough to read (<= 40 words each)."""
    monkeypatch.delenv("KRAKEN2_DB", raising=False)
    out = tmp_path / "demo"
    assert _run(mrp, "--demo", "--output", out) == 0
    md = (out / "report.md").read_text()
    html = (out / "report.html").read_text()
    # no tool ran on the demo (no database): no limitation is triggered, so no Limitations heading at all
    assert "## Limitations" not in md and "<h2>Limitations</h2>" not in html
    assert NO_AI in _md_section(md, "Methods")
    assert NO_AI in html
    assert SKILL_MD_POINTER in _md_section(md, "Methods")
    assert SKILL_MD_POINTER.replace("'", "&#x27;") in html


def test_profiled_run_limitations_are_short(mrp, fake_tools_fastp, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 0
    md = (out / "report.md").read_text()
    bullets = _limitation_bullets(md)
    assert any("fastp ran with its own defaults" in b for b in bullets)  # the fastp branch of the Limitations
    assert bullets
    for b in bullets:
        assert len(b.split()) <= 40, b


# ----------------------------------------------------------------- run-triggered Limitations only (5 Dec 2026)
# Team instruction "remove statically typed limitations": report Limitations list only what this run's data or
# settings triggered; statements true of every run live in SKILL.md "Method limits (apply to every run)".

STANDING = [
    "A high classified share does not mean the reads were classified correctly.",
    ("Higher thresholds raise precision but sharply lower the classified share on capped databases "
    "(Wright et al. 2023). No published threshold exists for this database."),
    ("Database coverage. A capped Kraken2 database such as Standard-8 loses sensitivity, and taxa absent from the "
    "reference are invisible."),
    ("Reference genomes under-represent infant, maternal/vaginal and non-Western (including Middle Eastern) "
    "microbiomes. This is a team statement, no source yet."),
    "Not deduplicated. Duplicate reads in a metagenome can be real abundance.",
    "Some human reads stay unclassified. A capped database keeps only a subset of human minimizers.",
    ("Human reads can be assigned to microbial taxa whose reference genomes contain human contamination "
    "(Gihawi et al. 2023)."),
    ("Homo sapiens reads (Kraken2 estimate) is not an alignment-based host measure. It is estimated from this "
    "run's reads, not taken from run metadata."),
    ("Hostile host-read removal not run. Host reads stay in the FASTQ, and only the Homo sapiens row is dropped "
    "from bracken/."),
    ("Kraken2 confidence, Bracken threshold, read-length rule and both warn-only read QC gates are proposed "
    "defaults. See Defaults awaiting sign-off."),
    "No unclassified-share limit is set. No sample is excluded for a low classified share.",
    "Paired counts are fragments (read pairs). Single-end counts are reads.",
    ("The classified share still includes misassigned reads, and species with few reads are the most likely "
    "false positives."),
]


def test_standing_statements_are_in_skill_md_not_in_reports(mrp, fake_tools_fastp, fake_db, tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    a, b = pair_records(10)
    for sid in ("M1", "I1"):
        write_fastq(reads / f"{sid}_R1.fastq", a)
        write_fastq(reads / f"{sid}_R2.fastq", b)
    sheet = tmp_path / "sheet.csv"
    sheet.write_text("sample_id,group,sample_type\nM1,mother,sample\nI1,infant,sample\n")
    out = tmp_path / "o"
    assert _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", out, "--metadata", sheet,
                "--subsample-note", "first 10 pairs") == 0
    md, html = (out / "report.md").read_text(), (out / "report.html").read_text()
    limits = _skill_method_limits()
    for sentence in STANDING:
        assert sentence not in md and sentence not in html, sentence
        assert sentence in limits, sentence
    bullets = _limitation_bullets(md)
    assert not [b for b in bullets if b.startswith("Subsampling:")]  # already in the header
    assert "**Subsampling**: first 10 pairs" in md
    assert SKILL_MD_POINTER in _md_section(md, "Methods")
    assert len((SKILL_DIR_PATH() / "SKILL.md").read_text().splitlines()) < 500


def SKILL_DIR_PATH():
    from mrp_test_helpers import SKILL_DIR
    return SKILL_DIR


def _rec(sid="S1", **kw) -> dict:
    r = {"sample_id": sid, "status": "profiled", "read_qc": "fastp", "total_fragments": 1000,
         "species_taxa_kraken2": 10, "species_taxa_bracken": 10, "quality_scores": "varied",
         "quality_placeholder": False, "reason_code": None}
    r.update(kw)
    return r


def _res(records=None, groups=None, confidence=0.0, read_qc_status="run", polyg="x: enabled in 0 sample(s), "
         "not enabled in 1") -> dict:
    return {"params": {"confidence": confidence, "bracken_threshold": 10, "subsampling": "not stated"},
            "records": [_rec()] if records is None else records, "read_qc_status": read_qc_status,
            "classified_pct_by_group": groups or {}, "polyg_summary": polyg}


def _has(res, mrp, text) -> bool:
    return any(text in b for b in mrp.report.limitations(res))


def test_confidence_bullets_only_when_kraken2_ran_and_by_value(mrp):
    assert _has(_res(confidence=0.0), mrp, "Kraken2 confidence 0 (Kraken2's default")
    assert _has(_res(confidence=0.0), mrp, "upper bound that includes misassigned reads")
    user = _res(confidence=0.05)
    assert _has(user, mrp, "Kraken2 confidence 0.05, set by the user")
    assert not _has(user, mrp, "Kraken2 confidence 0 (") and not _has(user, mrp, "upper bound")
    nothing_classified = _res(records=[_rec(total_fragments=None, species_taxa_kraken2=None,
                                            species_taxa_bracken=None, read_qc="planned (not run)")])
    assert not _has(nothing_classified, mrp, "Kraken2 confidence")


def test_bracken_threshold_bullet_only_when_it_removed_taxa(mrp):
    assert not _has(_res(), mrp, "Bracken -t 10 removed")
    one = _res(records=[_rec(species_taxa_kraken2=647, species_taxa_bracken=113)])
    assert _has(one, mrp, "Bracken -t 10 removed 534 of 647 species-level taxa in S1.")
    every = _res(records=[_rec("A", species_taxa_kraken2=5, species_taxa_bracken=3),
                          _rec("B", species_taxa_kraken2=9, species_taxa_bracken=4)])
    assert _has(every, mrp, "Bracken -t 10 removed species-level taxa in every sample.")
    some = _res(records=[_rec("A", species_taxa_kraken2=5, species_taxa_bracken=3), _rec("B")])
    assert _has(some, mrp, "Bracken -t 10 removed species-level taxa in 1 of 2 samples.")


def test_group_coverage_bullet_only_when_group_medians_differ(mrp):
    text = "Unequal database coverage between groups"
    differ = {"infant": {"n": 6, "min": 72.0, "max": 87.0, "median": 84.62},
              "mother": {"n": 6, "min": 42.0, "max": 73.0, "median": 47.30}}
    same = {"infant": {"n": 1, "min": 80.0, "max": 80.0, "median": 80.0},
            "mother": {"n": 1, "min": 80.0, "max": 80.0, "median": 80.0}}
    assert _has(_res(groups=differ), mrp, text)
    assert not _has(_res(groups=same), mrp, text)
    assert not _has(_res(groups={"infant": differ["infant"]}), mrp, text)
    assert not _has(_res(), mrp, text)


def test_quality_bullets_only_when_detected_in_fastp_samples(mrp):
    assert not _has(_res(), mrp, "placeholders") and not _has(_res(), mrp, "binned")
    ph = _res(records=[_rec(quality_scores="placeholder", quality_placeholder=True)])
    assert _has(ph, mrp, "Where quality scores are placeholders, fastp's quality filter is not meaningful.")
    binned = _res(records=[_rec(quality_scores="binned (3 characters: , : F)")])
    assert _has(binned, mrp, "Quality scores are binned in 1 sample(s).")
    assert _has(binned, mrp, "bin-to-Q mapping is unverified")


def test_fastp_bullets_only_when_fastp_ran_on_a_sample(mrp):
    ran = _res()
    for text in ("fastp ran with its own defaults", "polyG trimming enabled in 0 sample(s), not enabled in 1",
                 "The Homo sapiens estimate is computed after fastp"):
        assert _has(ran, mrp, text), text
    no_fastp = _res(records=[_rec(read_qc="not run: --skip-fastp")], read_qc_status="not run: --skip-fastp",
                    polyg="fastp not run")
    for text in ("fastp ran with its own defaults", "polyG", "computed after fastp"):
        assert not _has(no_fastp, mrp, text), text
    assert _has(no_fastp, mrp, "Adapters and low-quality bases were not trimmed before classification.")
    planned_nothing_ran = _res(records=[_rec(read_qc="planned (not run)", status="excluded", total_fragments=None,
                                             species_taxa_kraken2=None, species_taxa_bracken=None)])
    assert mrp.report.limitations(planned_nothing_ran) == []


def test_truncated_gzip_only_sample_header_states_what_happened(mrp, fake_tools_fastp, fake_db, tmp_path):
    """Seen 5 Dec 2026: one truncated gzip, 0 profiled, yet the header said 'completed' and 'fastp run'."""
    reads = tmp_path / "reads"
    reads.mkdir()
    a, _ = pair_records(2000)
    full = write_fastq(tmp_path / "full.fastq.gz", a)
    (reads / "T1.fastq.gz").write_bytes(full.read_bytes()[: full.stat().st_size // 2])
    out = tmp_path / "o"
    _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", out)
    res = _result(out)
    assert res["status"] == "completed" and res["summary"]["samples_profiled"] == 0  # result.json unchanged
    assert res["data"]["samples"][0]["reason_code"] == "truncated_gzip"
    md, html = (out / "report.md").read_text(), (out / "report.html").read_text()
    assert "**Status**: completed, no sample profiled  " in md
    assert "**Read QC (fastp)**: fastp not run on any sample" in md
    assert "fastp run with fastp's own defaults" not in md and "fastp run with fastp&#x27;s own defaults" not in html
    assert "completed, no sample profiled" in html and "fastp not run on any sample" in html
    assert "## Limitations" not in md and "<h2>Limitations</h2>" not in html
    assert "DATA QUALITY WARNING" not in md and "| T1 |" in md and "excluded: truncated_gzip" in md
    assert any(w.startswith("T1 excluded") for w in res["data"]["warnings"])


# ----------------------------------------------------------------- run-triggered Not assessed only (6 Dec 2026)
# Team request "remove Not assessed and limitations which are statically typed": the report's Not assessed lists
# only what this run's data or arguments left undone; the standing list lives in SKILL.md, word for word.

STANDING_NOT_ASSESSED = [
    "Host-read removal (Hostile not run)",
    "phiX",
    "Duplication (reads not deduplicated)",
    "Contamination. This skill has no negative-control analysis, see microbiome-cohort-stats",
    "Group statistics, diversity, differential abundance (microbiome-cohort-stats)",
    "Strains, functions and AMR genes",
    "Vaginal community state types",
    "Any clinical meaning",
]
RUN_TRIGGERED_NA = ("Not run:", "Check only:", "Sample-sheet rows with no reads found:", "No sample was profiled")


def _not_assessed_bullets(md: str) -> list[str]:
    if "\n## Not assessed\n" not in md:
        return []
    return [ln[2:] for ln in _md_section(md, "Not assessed").splitlines() if ln.startswith("- ")]


def _skill_not_assessed_any_run() -> list[str]:
    from mrp_test_helpers import SKILL_DIR
    text = (SKILL_DIR / "SKILL.md").read_text()
    assert "\n### Not assessed in any run\n" in text
    body = text.split("\n### Not assessed in any run\n", 1)[1].split("\n#", 1)[0]
    return [ln[2:] for ln in body.splitlines() if ln.startswith("- ")]


def test_standing_not_assessed_list_is_in_skill_md_word_for_word():
    assert _skill_not_assessed_any_run() == STANDING_NOT_ASSESSED


def test_clean_profiled_run_has_no_not_assessed_section(mrp, fake_tools_fastp, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 0
    md, page = (out / "report.md").read_text(), (out / "report.html").read_text()
    assert "## Not assessed" not in md and "<h2>Not assessed</h2>" not in page
    for s in STANDING_NOT_ASSESSED:
        assert f"- {s}" not in md and f">{s}<" not in page, s
    assert SKILL_MD_POINTER in _md_section(md, "Methods")
    assert SKILL_MD_POINTER.replace("'", "&#x27;") in page


def test_demo_not_assessed_lists_only_run_triggered_bullets(mrp, tmp_path, monkeypatch):
    monkeypatch.delenv("KRAKEN2_DB", raising=False)
    out = tmp_path / "demo"
    assert _run(mrp, "--demo", "--output", out) == 0
    bullets = _not_assessed_bullets((out / "report.md").read_text())
    assert bullets  # the demo has no database (not run) and a sheet row with no reads
    for b in bullets:
        assert b.startswith(RUN_TRIGGERED_NA), b
    assert "Sample-sheet rows with no reads found: demoE" in bullets


def test_not_assessed_is_empty_when_nothing_was_left_undone(mrp):
    res = {"state": "run", "sample_sheet": None, "missing": []}
    assert mrp.report.not_assessed(res, {"samples_profiled": 1}) == []
    assert mrp.report.not_assessed({**res, "state": "check"}, {"samples_profiled": 0}) == ["Check only: no tool was run."]
