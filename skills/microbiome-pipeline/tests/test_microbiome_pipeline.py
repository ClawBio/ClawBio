"""Unit tests for microbiome_pipeline.py: stage order, arguments, skipping, exit codes, the output guard
and --check. Every stage is replaced by the fake runner from conftest.py (no tool, no network)."""
from __future__ import annotations

import json
import os
from pathlib import Path
from types import SimpleNamespace

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st


def _real_argv(inputs, out, *extra, sheet=True):
    argv = ["--input", str(inputs["reads"]), "--kraken2-db", str(inputs["db"]), "--output", str(out)]
    if sheet:
        argv += ["--metadata", str(inputs["sheet"])]
    return argv + list(extra)


def _flag(argv, name):
    return argv[argv.index(name) + 1] if name in argv else None


# ----------------------------------------------------------------- order and arguments

def test_stage_list_is_reads_then_stats(mp):
    assert [s.key for s in mp.STAGES] == ["reads", "stats"]
    assert [s.skill for s in mp.STAGES] == ["microbiome-read-profiler", "microbiome-cohort-stats"]


def test_stages_run_in_order_with_chained_arguments(mp, fake_runner, real_inputs, tmp_path):
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out), runner=fake_runner) == 0
    (k1, a1), (k2, a2) = fake_runner.calls
    assert (k1, k2) == ("reads", "stats")
    assert _flag(a1, "--input") == str(real_inputs["reads"].resolve())
    assert _flag(a1, "--metadata") == str(real_inputs["sheet"].resolve())
    assert _flag(a1, "--kraken2-db") == str(real_inputs["db"].resolve())
    assert _flag(a1, "--output") == str((out / "reads").resolve())
    reads = (out / "reads").resolve()
    assert _flag(a2, "--input") == str(reads / "bracken")
    assert _flag(a2, "--metadata") == str(reads / "sample_sheet.csv")
    assert _flag(a2, "--profiler-record") == str(reads / "result.json")
    assert _flag(a2, "--output") == str((out / "stats").resolve())


def test_observe_flag_is_not_offered(mp, fake_runner, real_inputs, tmp_path, capsys):
    """The live observer is a separate ClawBio feature (PR #1135); this skill does not depend on it."""
    with pytest.raises(SystemExit) as exc:
        mp.main(["--demo", "--observe", "--output", str(tmp_path / "o")], runner=fake_runner)
    assert exc.value.code == 2
    assert "--observe" not in mp.build_parser().format_help()
    assert not hasattr(mp, "OBSERVE_PACKAGE")


def test_pass_through_flags_reach_only_their_stage(mp, fake_runner, real_inputs, tmp_path):
    extra = ["--compare", "mother,infant", "--cohort-note", "a note", "--threads", "3", "--confidence", "0.1",
             "--read-length", "150", "--bracken-threshold", "5", "--skip-fastp", "--subsample-note", "first 10"]
    assert mp.main(_real_argv(real_inputs, tmp_path / "out", *extra), runner=fake_runner) == 0
    (_, a1), (_, a2) = fake_runner.calls
    for flag, value in [("--threads", "3"), ("--confidence", "0.1"), ("--read-length", "150"),
                        ("--bracken-threshold", "5"), ("--subsample-note", "first 10")]:
        assert _flag(a1, flag) == value
        assert flag not in a2
    assert "--skip-fastp" in a1 and "--skip-fastp" not in a2
    for flag, value in [("--compare", "mother,infant"), ("--cohort-note", "a note")]:
        assert _flag(a2, flag) == value
        assert flag not in a1
    assert "--kraken2-db" not in a2


def test_unset_flags_are_not_passed(mp, fake_runner, real_inputs, tmp_path):
    mp.main(_real_argv(real_inputs, tmp_path / "out"), runner=fake_runner)
    (_, a1), (_, a2) = fake_runner.calls
    for flag in ("--threads", "--confidence", "--read-length", "--bracken-threshold", "--skip-fastp",
                 "--subsample-note", "--check"):
        assert flag not in a1
    assert "--compare" not in a2 and "--cohort-note" not in a2


# ----------------------------------------------------------------- stage 2 skipped, nothing invented

def _stage(result, key):
    return next(s for s in result["data"]["stages"] if s["key"] == key)


def test_no_sheet_skips_stage_2_and_exits_0(mp, fake_runner, real_inputs, tmp_path, result_of):
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out, sheet=False), runner=fake_runner) == 0
    assert [k for k, _ in fake_runner.calls] == ["reads"]
    stats = _stage(result_of(out), "stats")
    assert stats["status"] == "skipped"
    assert "no sample sheet given" in stats["reason"]
    assert stats["summary"] is None and stats["warnings"] == []
    assert not (out / "stats").exists()
    assert "stage 2 not run: no sample sheet given" in (out / "report.md").read_text()


def test_zero_profiled_skips_stage_2_and_exits_1(mp, make_runner, real_inputs, tmp_path, result_of):
    runner = make_runner(reads={"samples_profiled": 0})
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out), runner=runner) == 1
    assert [k for k, _ in runner.calls] == ["reads"]
    stats = _stage(result_of(out), "stats")
    assert stats["status"] == "skipped" and stats["summary"] is None
    assert "samples_profiled = 0" in stats["reason"]
    assert "stage 2 not run:" in (out / "report.md").read_text()


def test_stage_1_failure_skips_stage_2_and_exits_1(mp, make_runner, real_inputs, tmp_path, result_of):
    runner = make_runner(reads={"exit_code": 1, "samples_profiled": 0})
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out), runner=runner) == 1
    res = result_of(out)
    assert _stage(res, "reads")["status"] == "failed"
    assert _stage(res, "reads")["exit_code"] == 1
    stats = _stage(res, "stats")
    assert stats["status"] == "skipped" and "stage 1" in stats["reason"] and "exit 1" in stats["reason"]
    assert res["summary"]["stages_failed"] == 1 and res["summary"]["stages_skipped"] == 1
    assert not (out / "stats").exists()


def test_missing_sample_sheet_copy_skips_stage_2(mp, fake_runner, real_inputs, tmp_path, result_of, monkeypatch):
    out = tmp_path / "out"

    def runner(stage, argv):
        r = fake_runner(stage, argv)
        if stage.key == "reads":
            (Path(_flag(argv, "--output")) / "sample_sheet.csv").unlink()
        return r

    assert mp.main(_real_argv(real_inputs, out), runner=runner) == 1
    assert "sample_sheet.csv" in _stage(result_of(out), "stats")["reason"]


def test_stage_2_crash_exits_1_and_names_the_stage(mp, make_runner, real_inputs, tmp_path, result_of):
    tb = (f'Traceback (most recent call last):\n  File "{tmp_path}/x/microbiome_cohort_stats.py", line 1\n'
          "KeyError: 'boom'\n")
    runner = make_runner(stats={"exit_code": 1, "write_result": False, "stderr": tb})
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out), runner=runner) == 1
    stats = _stage(result_of(out), "stats")
    assert stats["status"] == "failed" and stats["exit_code"] == 1 and stats["summary"] is None
    assert "KeyError: 'boom'" in stats["stderr_tail"]
    assert str(tmp_path) not in stats["stderr_tail"]
    report = (out / "report.md").read_text()
    assert "Stage 2" in report and "failed" in report


def test_stage_exit_0_without_result_json_is_a_failure(mp, make_runner, real_inputs, tmp_path, result_of):
    runner = make_runner(stats={"write_result": False})
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out), runner=runner) == 1
    stats = _stage(result_of(out), "stats")
    assert stats["status"] == "failed" and "result.json" in stats["reason"]


def test_summary_counts(mp, fake_runner, real_inputs, tmp_path, result_of):
    out = tmp_path / "out"
    mp.main(_real_argv(real_inputs, out), runner=fake_runner)
    s = result_of(out)["summary"]
    assert (s["stages_planned"], s["stages_run"], s["stages_skipped"], s["stages_failed"]) == (2, 2, 0, 0)
    assert s["exit_code"] == 0


# ----------------------------------------------------------------- output guard

def test_symlinked_output_is_refused(mp, fake_runner, real_inputs, tmp_path):
    target = tmp_path / "target"
    target.mkdir()
    link = tmp_path / "link"
    link.symlink_to(target)
    assert mp.main(_real_argv(real_inputs, link), runner=fake_runner) == 2
    assert fake_runner.calls == [] and list(target.iterdir()) == []


def test_foreign_folder_is_refused(mp, fake_runner, real_inputs, tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / "notes.txt").write_text("mine")
    assert mp.main(_real_argv(real_inputs, out), runner=fake_runner) == 2
    assert fake_runner.calls == [] and sorted(p.name for p in out.iterdir()) == ["notes.txt"]


def test_other_skills_result_is_refused(mp, fake_runner, real_inputs, tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / "result.json").write_text(json.dumps({"skill": "pharmgx-reporter"}))
    assert mp.main(_real_argv(real_inputs, out), runner=fake_runner) == 2
    assert fake_runner.calls == []


def test_symlinked_stage_folder_is_refused(mp, fake_runner, real_inputs, tmp_path):
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out), runner=fake_runner) == 0
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    for p in (out / "stats").rglob("*"):
        if p.is_file():
            p.unlink()
    for p in sorted((out / "stats").rglob("*"), reverse=True):
        p.rmdir()
    (out / "stats").rmdir()
    (out / "stats").symlink_to(elsewhere)
    fake_runner.calls.clear()
    assert mp.main(_real_argv(real_inputs, out), runner=fake_runner) == 2
    assert fake_runner.calls == []


def test_empty_and_earlier_run_folders_are_accepted(mp, fake_runner, real_inputs, tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    assert mp.main(_real_argv(real_inputs, out), runner=fake_runner) == 0
    (out / "keep_me.txt").write_text("user file")
    assert mp.main(_real_argv(real_inputs, out), runner=fake_runner) == 0
    assert (out / "keep_me.txt").read_text() == "user file"


def test_stale_stage_folder_is_not_reported_as_this_run(mp, fake_runner, real_inputs, tmp_path, result_of):
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out), runner=fake_runner) == 0
    old = (out / "stats" / "result.json").stat().st_mtime
    os.utime(out / "stats" / "result.json", (old - 3600, old - 3600))
    assert mp.main(_real_argv(real_inputs, out, sheet=False), runner=fake_runner) == 0
    res = result_of(out)
    stats = _stage(res, "stats")
    assert stats["status"] == "skipped" and stats["summary"] is None
    assert stats["stale_output"] is True
    assert (out / "stats" / "result.json").exists()  # never deleted
    checksums = (out / "reproducibility" / "checksums.sha256").read_text()
    assert "stats/" not in checksums
    md = (out / "report.md").read_text()
    assert "DATA QUALITY WARNING" not in md
    not_assessed = md.split("\n## Not assessed\n", 1)[1].split("\n## ", 1)[0]
    assert ("- Stage 2: stats/ holds files from an earlier run, not from this run; they are not reported or "
            "checksummed") in not_assessed



def test_stale_stage_note_printed_when_no_stage_has_not_assessed(mp, make_runner, real_inputs, tmp_path):
    """The pipeline's own stale-folder bullet is run-triggered: it keeps the merged heading on its own."""
    out = tmp_path / "out"
    runner = make_runner(reads={"drop_sections": ("Not assessed",)}, stats={"drop_sections": ("Not assessed",)})
    assert mp.main(_real_argv(real_inputs, out), runner=runner) == 0
    old = (out / "stats" / "result.json").stat().st_mtime
    os.utime(out / "stats" / "result.json", (old - 3600, old - 3600))
    assert mp.main(_real_argv(real_inputs, out, sheet=False), runner=runner) == 0
    md = (out / "report.md").read_text()
    not_assessed = md.split("\n## Not assessed\n", 1)[1].split("\n## ", 1)[0]
    assert "- Stage 2: stats/ holds files from an earlier run" in not_assessed
    assert "No stage report was written" not in not_assessed and "section not present" not in not_assessed


# ----------------------------------------------------------------- --check

def test_check_runs_only_the_profiler_check(mp, fake_runner, real_inputs, tmp_path, result_of):
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out, "--check", "--compare", "mother,infant"),
                   runner=fake_runner) == 0
    assert [k for k, _ in fake_runner.calls] == ["reads"]
    assert "--check" in fake_runner.calls[0][1]
    stats = _stage(result_of(out), "stats")
    assert stats["status"] == "skipped" and "--check" in stats["reason"]
    assert not (out / "stats").exists()


def test_check_rejects_sheet_without_required_columns(mp, fake_runner, real_inputs, tmp_path):
    real_inputs["sheet"].write_text("sample_id,group\nS1,mother\n")
    assert mp.main(_real_argv(real_inputs, tmp_path / "out", "--check"), runner=fake_runner) == 2


def test_check_rejects_compare_group_missing_from_sheet(mp, fake_runner, real_inputs, tmp_path, result_of):
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out, "--check", "--compare", "mother,father"),
                   runner=fake_runner) == 2
    assert "father" in _stage(result_of(out), "stats")["reason"]


# ----------------------------------------------------------------- command line

def test_input_required_without_demo(mp, fake_runner, tmp_path):
    assert mp.main(["--output", str(tmp_path / "o")], runner=fake_runner) == 2
    assert fake_runner.calls == []


def test_demo_refuses_input_and_metadata(mp, fake_runner, real_inputs, tmp_path):
    assert mp.main(["--demo", "--input", str(real_inputs["reads"]), "--output", str(tmp_path / "o")],
                   runner=fake_runner) == 2
    assert fake_runner.calls == []


def test_demo_runs_each_stage_demo(mp, fake_runner, tmp_path, result_of):
    out = tmp_path / "out"
    assert mp.main(["--demo", "--output", str(out)], runner=fake_runner) == 0
    (k1, a1), (k2, a2) = fake_runner.calls
    assert (k1, k2) == ("reads", "stats")
    assert "--demo" in a1 and "--demo" in a2
    assert "--input" not in a2 and "--profiler-record" not in a2
    assert mp.DEMO_NOTE in (out / "report.md").read_text()


# ----------------------------------------------------------------- property

OUTCOMES = st.sampled_from(["completed", "failed", "skip_expected", "skip_unexpected"])


@settings(deadline=None, max_examples=200)
@given(st.lists(OUTCOMES, min_size=1, max_size=5))
def test_nothing_after_the_first_non_success_is_reported_as_run(mp, plan):
    stages = []
    for i, outcome in enumerate(plan):
        skip = None
        if outcome.startswith("skip"):
            skip = mp.Skip(reason=f"planned skip {i}", counts_as_failure=outcome == "skip_unexpected")
        stages.append(SimpleNamespace(key=f"s{i}", number=i + 1, title=f"stage {i}", outcome=outcome, skip=skip))

    ran = []

    def precondition(stage, done):
        return stage.skip

    def run(stage):
        ran.append(stage.key)
        return stage.outcome == "completed", {"exit_code": 0 if stage.outcome == "completed" else 1}

    records = mp.execute_stages(stages, precondition=precondition, run=run)
    first_bad = next((i for i, o in enumerate(plan) if o != "completed"), len(plan))
    assert ran == [s.key for s in stages[:first_bad + (1 if first_bad < len(plan)
                                                        and plan[first_bad] == "failed" else 0)]]
    for rec in records[first_bad + 1:]:
        assert rec["status"] == "skipped"
    s = mp.summarise(records)
    assert s["stages_planned"] == len(plan) == s["stages_run"] + s["stages_skipped"] + s["stages_failed"]
    expected_ok = all(o in ("completed", "skip_expected") for o in plan[:first_bad + 1])
    assert (mp.pipeline_exit_code(records) == 0) == expected_ok


# ----------------------------------------------------------------- exit codes (review round 1)

@pytest.mark.parametrize("flag,value", [("--threads", "abc"), ("--confidence", "high"), ("--read-length", "1.5"),
                                        ("--bracken-threshold", "ten")])
def test_non_numeric_flag_is_a_usage_error(mp, fake_runner, real_inputs, tmp_path, flag, value):
    """The profiler types these flags (int/float); the pipeline must refuse the same values with exit 2."""
    with pytest.raises(SystemExit) as exc:
        mp.main(_real_argv(real_inputs, tmp_path / "out", flag, value), runner=fake_runner)
    assert exc.value.code == 2
    assert fake_runner.calls == []


def test_stage_usage_error_gives_pipeline_exit_2(mp, make_runner, real_inputs, tmp_path, result_of):
    runner = make_runner(reads={"exit_code": 2, "write_result": False, "stderr": "Error: --threads must be positive"})
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out), runner=runner) == 2
    res = result_of(out)
    assert res["summary"]["exit_code"] == 2
    assert _stage(res, "reads")["status"] == "failed" and _stage(res, "stats")["status"] == "skipped"


def test_empty_sample_sheet_gives_exit_2_through_the_real_profiler(mp, real_inputs, tmp_path, result_of):
    """Real stage 1 (no tool needed): the profiler validates the sheet first and exits 2 (its docstring)."""
    real_inputs["sheet"].write_text("")
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out)) == 2
    assert _stage(result_of(out), "reads")["exit_code"] == 2


# ----------------------------------------------------------------- summary copies stage counts (review round 1)

def test_summary_copies_stage_counts_with_stage_prefix(mp, make_runner, real_inputs, tmp_path, result_of):
    runner = make_runner(reads={"summary": {"samples_found": 31, "samples_excluded": 5}, "samples_profiled": 26},
                         stats={"summary": {"samples_passed": 21, "samples_excluded": 3,
                                            "species_insufficient_evidence_zero_guard": 24,
                                            "insufficient_evidence_group_size": 1,
                                            "insufficient_evidence_brand_new": 7}})
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out), runner=runner) == 0
    s = result_of(out)["summary"]
    assert s["reads_samples_found"] == 31 and s["reads_samples_profiled"] == 26 and s["reads_samples_excluded"] == 5
    assert s["stats_samples_passed"] == 21 and s["stats_samples_excluded"] == 3
    assert s["stats_species_insufficient_evidence_zero_guard"] == 24
    assert s["stats_insufficient_evidence_group_size"] == 1
    assert s["stats_insufficient_evidence_brand_new"] == 7  # any abstention count the stage holds is copied
    assert s["stats_insufficient_evidence_dispersion"] is None  # listed key the stage did not write: null, not 0


def test_summary_counts_of_a_skipped_stage_are_null(mp, fake_runner, real_inputs, tmp_path, result_of):
    out = tmp_path / "out"
    assert mp.main(_real_argv(real_inputs, out, sheet=False), runner=fake_runner) == 0
    s = result_of(out)["summary"]
    assert s["reads_samples_profiled"] == 2
    stats_keys = [k for k in s if k.startswith("stats_")]
    assert "stats_samples_passed" in stats_keys and "stats_insufficient_evidence_group_size" in stats_keys
    assert all(s[k] is None for k in stats_keys)


@settings(deadline=None, max_examples=50)
@given(st.dictionaries(st.sampled_from(["samples_profiled", "samples_excluded", "samples_found",
                                        "insufficient_evidence_x", "other"]),
                       st.none() | st.integers(-5, 10**6) | st.booleans(), max_size=5))
def test_copied_counts_equal_the_stage_values(mp, stage_summary):
    stage = next(s for s in mp.STAGES if s.key == "reads")
    rec = mp.blank_record(stage) | {"summary": stage_summary}
    copied = mp.copied_stage_counts([stage], [rec])
    for key, value in copied.items():
        src = key.removeprefix("reads_")
        assert value == stage_summary.get(src)
        assert value is stage_summary.get(src) or value == stage_summary.get(src)
    for key in stage_summary:
        if "insufficient_evidence" in key:
            assert copied[f"reads_{key}"] == stage_summary[key]
