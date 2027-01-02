"""Output-folder guard: the skill never deletes or follows anything it did not itself record writing.

Cases from the code review (.claude/handover/reviews/code_microbiome-read-profiler_r1.json, required
changes 1-3 and 6): symlinked per-sample folders, foreign files, another skill's result.json, stale
tables without a result.json, --check on a finished run, a result.json that is not an object.
"""
from __future__ import annotations

import json
import os
import shutil
from pathlib import Path

import pytest

from mrp_test_helpers import pair_records, write_fastq


def _run(mrp, *args) -> int:
    return mrp.main([str(a) for a in args])


def _profile(mrp, reads, db, out, *extra) -> int:
    return _run(mrp, "--input", reads, "--kraken2-db", db, "--output", out, *extra)


def _snapshot(d: Path) -> dict[str, bytes]:
    return {p.relative_to(d).as_posix(): p.read_bytes() for p in sorted(d.rglob("*")) if p.is_file()}


@pytest.fixture
def userdata(tmp_path) -> Path:
    d = tmp_path / "userdata"
    d.mkdir()
    (d / "precious.bracken").write_text("do not delete\n")
    (d / "S1.bracken").write_text("same name as a real output\n")
    (d / "S1.kreport").write_text("same name as a real output\n")
    return d


@pytest.mark.parametrize("sub", ["bracken", "bracken_raw", "kreports", "fastp", "tables", "reproducibility"])
def test_symlinked_output_subfolder_is_refused_and_target_untouched(mrp, fake_tools, fake_db, paired_dir,
                                                                    tmp_path, userdata, sub, capsys):
    out = tmp_path / "o"
    assert _profile(mrp, paired_dir, fake_db, out) == 0
    before = _snapshot(userdata)
    target = out / sub
    if target.exists():
        for p in sorted(target.rglob("*"), reverse=True):
            p.unlink() if p.is_file() else p.rmdir()
        target.rmdir()
    target.symlink_to(userdata, target_is_directory=True)
    assert _profile(mrp, paired_dir, fake_db, out) == 2
    assert "symlink" in capsys.readouterr().err.lower()
    assert _snapshot(userdata) == before


def test_symlinked_folder_refused_even_on_first_run(mrp, fake_tools, fake_db, paired_dir, tmp_path, userdata):
    out = tmp_path / "o"
    out.mkdir()
    (out / "bracken").symlink_to(userdata, target_is_directory=True)
    before = _snapshot(userdata)
    assert _profile(mrp, paired_dir, fake_db, out) == 2
    assert _snapshot(userdata) == before


@pytest.mark.parametrize("name", ["report.md", "result.json", "sample_sheet.csv"])
def test_symlinked_output_file_is_refused(mrp, fake_tools, fake_db, paired_dir, tmp_path, userdata, name):
    out = tmp_path / "o"
    out.mkdir()
    (out / name).symlink_to(userdata / "precious.bracken")
    before = _snapshot(userdata)
    assert _profile(mrp, paired_dir, fake_db, out) == 2
    assert _snapshot(userdata) == before


def test_symlink_inside_per_sample_folder_is_refused(mrp, fake_tools, fake_db, paired_dir, tmp_path, userdata):
    out = tmp_path / "o"
    assert _profile(mrp, paired_dir, fake_db, out) == 0
    (out / "bracken" / "S1.bracken").unlink()
    (out / "bracken" / "S1.bracken").symlink_to(userdata / "S1.bracken")
    before = _snapshot(userdata)
    assert _profile(mrp, paired_dir, fake_db, out) == 2
    assert _snapshot(userdata) == before


def test_foreign_file_in_per_sample_folder_is_refused_and_kept(mrp, fake_tools, fake_db, paired_dir, tmp_path,
                                                               capsys):
    out = tmp_path / "o"
    assert _profile(mrp, paired_dir, fake_db, out) == 0
    (out / "bracken" / "my_notes.txt").write_text("mine\n")
    recorded = (out / "bracken" / "S1.bracken").read_bytes()
    assert _profile(mrp, paired_dir, fake_db, out) == 2
    assert "my_notes.txt" in capsys.readouterr().err
    assert (out / "bracken" / "my_notes.txt").read_text() == "mine\n"
    assert (out / "bracken" / "S1.bracken").read_bytes() == recorded  # nothing deleted before refusing


def test_rerun_deletes_only_recorded_files(mrp, fake_tools, fake_db, tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    a, b = pair_records(5)
    for sid in ("S1", "S2"):
        write_fastq(reads / f"{sid}_R1.fastq", a)
        write_fastq(reads / f"{sid}_R2.fastq", b)
    out = tmp_path / "o"
    assert _profile(mrp, reads, fake_db, out) == 0
    assert (out / "bracken" / "S2.bracken").is_file()
    for f in reads.glob("S2_*"):
        f.unlink()
    assert _profile(mrp, reads, fake_db, out) == 0
    assert not (out / "bracken" / "S2.bracken").exists()  # stale table of a sample no longer in the input
    res = json.loads((out / "result.json").read_text())
    assert "bracken/S2.bracken" not in res["data"]["run_files"]
    assert "bracken/S1.bracken" in res["data"]["run_files"]
    assert any("were removed" in w for w in res["data"]["warnings"])  # housekeeping: not in the report
    assert "were removed" not in (out / "report.md").read_text()


def test_previous_run_recorded_in_checksums_only_is_cleared(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    """A v0.1 result.json has no data.run_files: its checksums.sha256 is the record of what it wrote."""
    out = tmp_path / "o"
    assert _profile(mrp, paired_dir, fake_db, out) == 0
    res = json.loads((out / "result.json").read_text())
    del res["data"]["run_files"]
    (out / "result.json").write_text(json.dumps(res))
    assert _profile(mrp, paired_dir, fake_db, out) == 0


def test_another_skills_result_json_is_refused(mrp, fake_tools, fake_db, paired_dir, tmp_path, capsys):
    out = tmp_path / "o"
    out.mkdir()
    (out / "result.json").write_text(json.dumps({"skill": "microbiome-cohort-stats", "data": {}}))
    (out / "bracken").mkdir()
    (out / "bracken" / "A01.bracken").write_text("theirs\n")
    assert _profile(mrp, paired_dir, fake_db, out) == 2
    assert "another skill" in capsys.readouterr().err
    assert (out / "bracken" / "A01.bracken").read_text() == "theirs\n"


@pytest.mark.parametrize("content", ["[1]", "\"text\"", "null", "{not json"])
def test_previous_result_json_not_an_object_is_input_error(mrp, fake_tools, fake_db, paired_dir, tmp_path,
                                                           content, capsys):
    out = tmp_path / "o"
    out.mkdir()
    (out / "result.json").write_text(content)
    assert _profile(mrp, paired_dir, fake_db, out) == 2
    assert "Traceback" not in capsys.readouterr().err


def test_stale_tables_without_result_json_are_refused(mrp, fake_tools, fake_db, paired_dir, tmp_path, capsys):
    out = tmp_path / "o"
    (out / "bracken").mkdir(parents=True)
    (out / "bracken" / "STALE.bracken").write_text("stale\n")
    assert _profile(mrp, paired_dir, fake_db, out) == 2
    assert "bracken/STALE.bracken" in capsys.readouterr().err
    assert (out / "bracken" / "STALE.bracken").read_text() == "stale\n"
    assert not (out / "result.json").exists()


def test_checksums_list_only_this_runs_files(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    assert _profile(mrp, paired_dir, fake_db, out) == 0
    labels = {ln.split("  ", 1)[1] for ln in (out / "reproducibility" / "checksums.sha256").read_text().splitlines()}
    res = json.loads((out / "result.json").read_text())
    per_sample = {x for x in labels if x.split("/")[0] in ("bracken", "bracken_raw", "kreports", "fastp")}
    assert per_sample == {x for x in res["data"]["run_files"] if x != "sample_sheet.csv"}


def test_check_mode_on_finished_run_deletes_nothing(mrp, fake_tools, fake_db, paired_dir, tmp_path, capsys):
    out = tmp_path / "o"
    assert _profile(mrp, paired_dir, fake_db, out) == 0
    before = _snapshot(out)
    assert _profile(mrp, paired_dir, fake_db, out, "--check") == 2
    assert "--check" in capsys.readouterr().err
    assert _snapshot(out) == before


def test_check_mode_on_empty_folder_runs(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    assert _profile(mrp, paired_dir, fake_db, out, "--check") == 0
    assert not fake_tools.calls


def test_preexisting_temp_symlink_is_never_written_through(mrp, fake_tools, fake_db, tmp_path, userdata):
    """The v0.1 fixed temp name `.tmp_deinterleave` could point elsewhere; temp folders are now new."""
    reads = tmp_path / "reads"
    reads.mkdir()
    a, b = pair_records(10)
    write_fastq(reads / "IL.fastq.gz", [x for p in zip(a, b) for x in p])
    out = tmp_path / "o"
    out.mkdir()
    for name in (".tmp_deinterleave", ".tmp_mrp"):
        (out / name).symlink_to(userdata, target_is_directory=True)
    before = _snapshot(userdata)
    assert _profile(mrp, reads, fake_db, out) == 0
    assert _snapshot(userdata) == before


# ----------------------------------------------------------------- round 2 (code_microbiome-read-profiler_r2.json)

@pytest.fixture
def sheet(tmp_path) -> Path:
    p = tmp_path / "sheet.csv"
    p.write_text("sample_id,group,sample_type\nS1,a,sample\n")
    return p


def test_symlinked_output_folder_is_refused_and_earlier_run_untouched(mrp, fake_tools, fake_db, paired_dir,
                                                                      tmp_path, sheet, capsys):
    """Review repro: out -> folder of an earlier run; the refused run deleted the per-sample files."""
    real = tmp_path / "real"
    assert _profile(mrp, paired_dir, fake_db, real, "--metadata", sheet) == 0
    before = _snapshot(real)
    link = tmp_path / "link"
    link.symlink_to(real, target_is_directory=True)
    assert _profile(mrp, paired_dir, fake_db, link, "--metadata", sheet) == 2
    assert "symlink" in capsys.readouterr().err.lower()
    assert _snapshot(real) == before


def test_dangling_symlink_output_is_refused(mrp, fake_tools, fake_db, paired_dir, tmp_path, capsys):
    link = tmp_path / "link"
    link.symlink_to(tmp_path / "nowhere", target_is_directory=True)
    assert _profile(mrp, paired_dir, fake_db, link) == 2
    err = capsys.readouterr().err
    assert "symlink" in err.lower() and "Traceback" not in err
    assert not (tmp_path / "nowhere").exists()


def test_delete_recorded_validates_every_path_before_unlinking(mrp, tmp_path, userdata):
    out = tmp_path / "o"
    (out / "bracken").mkdir(parents=True)
    (out / "kreports").mkdir()
    first = out / "bracken" / "S1.bracken"
    first.write_text("recorded\n")
    (out / "kreports" / "S1.kreport").symlink_to(userdata / "S1.kreport")
    with pytest.raises(mrp.outdir.OutputDirError):
        mrp.outdir.delete_recorded(out, ["bracken/S1.bracken", "kreports/S1.kreport"])
    assert first.read_text() == "recorded\n"
    with pytest.raises(mrp.outdir.OutputDirError):
        mrp.outdir.delete_recorded(out, ["bracken/S1.bracken", "../escape.txt"])
    assert first.exists()


@pytest.mark.parametrize("rel,make", [
    ("report.md", "dir"), ("report.html", "dir"), ("result.json", "dir"), ("sample_sheet.csv", "dir"),
    ("tables/read_summary.csv", "dir"), ("reproducibility/commands.sh", "dir"),
    ("reproducibility/checksums.sha256", "dir"),
    ("tables", "file"), ("reproducibility", "file"), ("bracken", "file"), ("kreports", "file"),
    ("bracken_raw", "file"), ("fastp", "file"),
])
def test_wrong_type_at_output_path_is_refused_and_nothing_changed(mrp, fake_tools, fake_db, paired_dir, tmp_path,
                                                                  sheet, rel, make, capsys):
    out = tmp_path / "o"
    assert _profile(mrp, paired_dir, fake_db, out, "--metadata", sheet) == 0
    p = out / rel
    if p.is_dir():
        shutil.rmtree(p)
    elif p.exists():
        p.unlink()
    if make == "dir":
        p.mkdir()
        (p / "mine.txt").write_text("mine\n")
    else:
        p.write_text("mine\n")
    before = _snapshot(out)
    assert _profile(mrp, paired_dir, fake_db, out, "--metadata", sheet) == 2
    err = capsys.readouterr().err
    assert "Traceback" not in err and rel in err
    assert _snapshot(out) == before


@pytest.mark.parametrize("rel", ["report.md", "tables/read_summary.csv", "result.json"])
def test_hard_linked_output_file_is_refused(mrp, fake_tools, fake_db, paired_dir, tmp_path, userdata, rel, capsys):
    out = tmp_path / "o"
    assert _profile(mrp, paired_dir, fake_db, out) == 0
    outside = userdata / "linked.txt"
    outside.write_bytes((out / rel).read_bytes())
    (out / rel).unlink()
    os.link(outside, out / rel)
    before = _snapshot(userdata)
    assert _profile(mrp, paired_dir, fake_db, out) == 2
    assert "hard link" in capsys.readouterr().err.lower()
    assert _snapshot(userdata) == before


def test_leftover_temp_folder_is_reported_not_deleted(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    assert _profile(mrp, paired_dir, fake_db, out) == 0
    left = out / ".tmp_mrp_abc123"
    left.mkdir()
    (left / "S1_qc_1.fastq").write_text("@r\nA\n+\nI\n")
    assert _profile(mrp, paired_dir, fake_db, out) == 0
    assert (left / "S1_qc_1.fastq").is_file()
    res = json.loads((out / "result.json").read_text())
    assert res["data"]["leftover_temp_folders"] == [".tmp_mrp_abc123"]
    assert any(".tmp_mrp_abc123" in w for w in res["data"]["warnings"])  # housekeeping: not in the report
