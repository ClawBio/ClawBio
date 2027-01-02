"""Execution receipts must describe observed processes, not intended coverage."""
from __future__ import annotations

import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest
from hypothesis import given, strategies as st


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "ci_execution_evidence.py"
spec = importlib.util.spec_from_file_location("ci_execution_evidence", SCRIPT)
evidence = importlib.util.module_from_spec(spec)
spec.loader.exec_module(evidence)


def xml(passed=0, failed=0, errors=0, skipped=0):
    cases = ["<testcase name='ok'/>" for _ in range(passed)]
    for tag, count in [("failure", failed), ("error", errors), ("skipped", skipped)]:
        cases += [f"<testcase name='{tag}'><{tag}/></testcase>" for _ in range(count)]
    return "<testsuites><testsuite>" + "".join(cases) + "</testsuite></testsuites>"


@given(*(st.integers(min_value=0, max_value=15) for _ in range(4)))
def test_junit_counts_are_derived_from_testcases(passed, failed, errors, skipped):
    counts = evidence.parse_junit(xml(passed, failed, errors, skipped).encode())
    assert counts == {"tests": passed + failed + errors + skipped,
                      "passed": passed, "failed": failed, "errors": errors,
                      "skipped": skipped}


def test_nested_summary_counts_are_not_counted_twice():
    raw = b"<testsuites tests='2'><testsuite tests='2'><testcase/><testcase><skipped/></testcase></testsuite></testsuites>"
    assert evidence.parse_junit(raw) == {"tests": 2, "passed": 1, "failed": 0, "errors": 0, "skipped": 1}


@pytest.mark.parametrize("raw", [b"not xml", b"<!DOCTYPE x [<!ENTITY bad 'x'>]><testsuite/>", b"<not-junit/>"])
def test_invalid_or_entity_bearing_reports_are_rejected(raw):
    with pytest.raises(ValueError):
        evidence.parse_junit(raw)


@pytest.mark.parametrize("encoding", ["utf-16", "utf-32"])
def test_encoded_entity_declarations_cannot_fabricate_passing_tests(encoding):
    raw = ('<?xml version="1.0" encoding="' + encoding + '"?>'
           '<!DOCTYPE testsuite [<!ENTITY fake "<testcase name=\'fabricated\'/>">]>'
           '<testsuite>&fake;</testsuite>').encode(encoding)
    with pytest.raises(ValueError):
        evidence.parse_junit(raw)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    root = tmp_path / "repo"
    root.mkdir()
    subprocess.run(["git", "init", "-q", str(root)], check=True)
    subprocess.run(["git", "-C", str(root), "-c", "user.name=Receipt Test", "-c", "user.email=receipt@example.invalid", "commit", "--allow-empty", "-qm", "fixture"], check=True)
    (root / "uv.lock").write_text("version = 1\n")
    event = tmp_path / "event.json"
    event.write_text(json.dumps({"number": 12, "pull_request": {"number": 12, "head": {"sha": "a" * 40}, "base": {"sha": "b" * 40}}}))
    for key, value in {"GITHUB_REPOSITORY": "ClawBio/ClawBio", "GITHUB_EVENT_NAME": "pull_request", "GITHUB_EVENT_PATH": str(event), "GITHUB_RUN_ID": "123", "GITHUB_RUN_ATTEMPT": "2", "GITHUB_JOB": "test", "GITHUB_WORKFLOW_REF": "ClawBio/ClawBio/.github/workflows/ci.yml@refs/pull/12/merge", "CI_EVIDENCE_JOB_NAME": "test (3.12)", "CI_EXECUTION_EVIDENCE_DIR": str(tmp_path / "receipts")}.items():
        monkeypatch.setenv(key, value)
    return root


def invoke(repo, *args):
    return subprocess.run([sys.executable, str(SCRIPT), "--repo", str(repo), *args], capture_output=True, text=True, cwd=repo)


def finish(repo, *ids):
    result = invoke(repo, "finalize", "--expected", *ids)
    assert result.returncode == 0, result.stderr
    return json.loads((Path(os.environ["CI_EXECUTION_EVIDENCE_DIR"]) / "execution.json").read_text())


def test_real_process_failure_is_recorded_and_exit_status_preserved(repo):
    result = invoke(repo, "run", "--id", "example", "--", sys.executable, "-c", "print('observed'); raise SystemExit(4)")
    assert result.returncode == 4
    assert "observed" in result.stdout
    manifest = finish(repo, "example", "later-test")
    observed, later = manifest["commands"]
    assert observed["status"] == "FAILED"
    assert observed["exit_code"] == 4
    assert observed["counts"] is None
    assert later["status"] == "NOT_RUN"
    assert later["exit_code"] is None
    assert manifest["head_sha"] == "a" * 40
    assert manifest["base_sha"] == "b" * 40
    assert manifest["tested_sha"] == subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo, text=True).strip()
    assert manifest["run_id"] == 123 and manifest["run_attempt"] == 2
    assert manifest["job_name"] == "test (3.12)"


@pytest.mark.parametrize("passed,skipped,code,expected", [(2, 1, 0, "PASSED"), (0, 3, 0, "SKIPPED"), (0, 0, 5, "NOT_RUN")])
def test_real_junit_producer_distinguishes_pass_skip_and_no_tests(repo, passed, skipped, code, expected):
    target = Path(os.environ["CI_EXECUTION_EVIDENCE_DIR"]) / "results.xml"
    script = "from pathlib import Path; Path(%r).write_text(%r); raise SystemExit(%d)" % (str(target), xml(passed=passed, skipped=skipped), code)
    result = invoke(repo, "run", "--id", "suite", "--junit", str(target), "--allow-no-tests", "--", sys.executable, "-c", script)
    assert result.returncode == 0
    record = finish(repo, "suite")["commands"][0]
    assert record["status"] == expected
    assert record["exit_code"] == code
    assert record["counts"]["passed"] == passed


def test_existing_junit_cannot_masquerade_as_current_execution(repo):
    target = Path(os.environ["CI_EXECUTION_EVIDENCE_DIR"]) / "results.xml"
    target.parent.mkdir()
    target.write_text(xml(passed=3))
    result = invoke(repo, "run", "--id", "suite", "--junit", str(target), "--", sys.executable, "-c", "pass")
    assert result.returncode == 0  # The command itself succeeded; the report did not exist.
    record = finish(repo, "suite")["commands"][0]
    assert record["status"] == "NOT_VERIFIED"
    assert record["counts"] is None
    assert "report" in record["reason"].lower()


def test_explicit_not_applicable_differs_from_setup_failure(repo):
    result = invoke(repo, "note", "--id", "affected-skills", "--status", "NOT_APPLICABLE", "--reason", "No skills affected by this PR")
    assert result.returncode == 0
    manifest = finish(repo, "repo-tests", "affected-skills")
    assert [r["status"] for r in manifest["commands"]] == ["NOT_RUN", "NOT_APPLICABLE"]


def test_missing_program_is_not_reported_as_a_test_failure(repo):
    result = invoke(repo, "run", "--id", "missing", "--", "/no-such-executable-ci-evidence")
    assert result.returncode == 127
    record = finish(repo, "missing")["commands"][0]
    assert record["status"] == "NOT_RUN" and record["exit_code"] == 127


def test_junit_path_cannot_delete_an_input_outside_receipt_directory(repo):
    outside = repo / "keep.xml"
    outside.write_text(xml(passed=2))
    result = invoke(repo, "run", "--id", "suite", "--junit", str(outside), "--", sys.executable, "-c", "pass")
    assert result.returncode != 0
    assert outside.exists()


def test_merge_group_identity_uses_group_heads(repo, monkeypatch):
    event = Path(os.environ["GITHUB_EVENT_PATH"])
    event.write_text(json.dumps({"merge_group": {"head_sha": "c" * 40, "base_sha": "d" * 40}}))
    monkeypatch.setenv("GITHUB_EVENT_NAME", "merge_group")
    manifest = finish(repo, "example")
    assert manifest["head_sha"] == "c" * 40 and manifest["base_sha"] == "d" * 40
    assert manifest["pr_number"] is None


def test_push_identity_uses_actual_checkout_and_before_commit(repo, monkeypatch):
    Path(os.environ["GITHUB_EVENT_PATH"]).write_text(json.dumps({"before": "e" * 40}))
    monkeypatch.setenv("GITHUB_EVENT_NAME", "push")
    manifest = finish(repo, "repo-tests")
    assert manifest["head_sha"] == manifest["tested_sha"]
    assert manifest["base_sha"] == "e" * 40
    assert manifest["pr_number"] is None


def test_raw_science_failure_and_baseline_success_remain_distinct(repo):
    assert invoke(repo, "run", "--id", "scientific-smoke", "--", sys.executable, "-c", "raise SystemExit(1)").returncode == 1
    assert invoke(repo, "run", "--id", "scientific-baseline", "--", sys.executable, "-c", "pass").returncode == 0
    records = finish(repo, "scientific-smoke", "scientific-baseline")["commands"]
    assert [r["status"] for r in records] == ["FAILED", "PASSED"]


def test_plan_preserves_unreached_dynamic_shell_tests(repo):
    assert invoke(repo, "plan", "shell:first", "shell:second").returncode == 0
    assert invoke(repo, "run", "--id", "shell:first", "--", sys.executable, "-c", "pass").returncode == 0
    records = finish(repo)["commands"]
    assert {r["id"]: r["status"] for r in records} == {"shell:first": "PASSED", "shell:second": "NOT_RUN"}


def test_actual_pytest_run_records_pass_failure_and_skip(repo):
    """Synthetic throwaway PR suite exercises the recorder's next CI use."""
    (repo / "test_candidate.py").write_text("import pytest\ndef test_pass(): assert 1 + 1 == 2\ndef test_fail(): assert 1 + 1 == 3\n@pytest.mark.skip(reason='external service absent')\ndef test_live(): pass\n")
    target = Path(os.environ["CI_EXECUTION_EVIDENCE_DIR"]) / "actual.xml"
    result = invoke(repo, "run", "--id", "repo-tests", "--python-runtime", "--junit", str(target), "--", sys.executable, "-m", "pytest", "test_candidate.py", "-q", f"--junitxml={target}")
    assert result.returncode == 1, result.stdout + result.stderr
    manifest = finish(repo, "repo-tests")
    record = manifest["commands"][0]
    assert manifest["environment"]["python"] == ".".join(map(str, sys.version_info[:3]))
    assert record["status"] == "FAILED"
    assert record["counts"] == {"tests": 3, "passed": 1, "failed": 1, "errors": 0, "skipped": 1}
    assert record["failures"][0]["test"].endswith("test_candidate.test_fail")
    assert record["failures"][0]["type"] == "failure"
    assert "assert" in record["failures"][0]["message"]


def test_junit_failure_identity_and_message_are_bounded():
    raw = ("<testsuite>" + "".join("<testcase classname='fixture' name='case'><failure message='" + "x" * 1000 + "'/></testcase>" for _ in range(30)) + "</testsuite>").encode()
    counts, failures = evidence.parse_junit_details(raw)
    assert counts["failed"] == 30
    assert len(failures) == 20
    assert all(len(f["message"]) <= 500 for f in failures)


def test_non_python_command_does_not_claim_the_recorder_python_as_test_environment(repo):
    assert invoke(repo, "run", "--id", "shell:fixture", "--", "sh", "-c", "true").returncode == 0
    assert finish(repo, "shell:fixture")["environment"]["python"] is None


def test_ci_publishes_receipts_even_after_a_test_step_fails():
    import yaml
    config = yaml.load((SCRIPT.parents[1] / ".github/workflows/ci.yml").read_text(), Loader=yaml.BaseLoader)
    assert "pull_request" in config["on"] and "merge_group" in config["on"]
    assert config["permissions"] == {"contents": "read"}
    for job in ["test", "skill-harness", "benchmark", "scientific-audit"]:
        steps = config["jobs"][job]["steps"]
        finalize = [s for s in steps if s.get("name") == "Finalize execution evidence"]
        upload = [s for s in steps if s.get("name") == "Upload execution evidence"]
        assert len(finalize) == len(upload) == 1
        assert finalize[0]["if"] == upload[0]["if"] == "always()"
        assert "execution-evidence-" in upload[0]["with"]["name"]
    raw = (SCRIPT.parents[1] / ".github/workflows/ci.yml").read_text()
    assert "--allow-no-tests" in raw
    assert "git merge-base" in raw
    assert 'python-version: ["3.12", "3.13", "3.14"]' in raw
