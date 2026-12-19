#!/usr/bin/env python3
"""Record existing CI commands as bounded, machine-readable execution evidence.

This recorder is not a test selector or a merge authority. It preserves the
wrapped command's exit status (apart from the explicitly requested pytest
no-tests allowance), and never interprets PR text as a command. CI selects the
argument vector. Store receipts outside the checkout because scientific
benchmarks clean the checkout between cases.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import xml.etree.ElementTree as ET


MAX_JUNIT_BYTES = 4 * 1024 * 1024
ID = re.compile(r"[a-z0-9][a-z0-9:._-]{0,127}\Z")
IDENTITY_FIELDS = ("repository", "event_name", "run_id", "run_attempt", "pr_number",
                   "head_sha", "base_sha", "tested_sha", "workflow_ref", "job", "job_name")


class _NoDoctype(ET.TreeBuilder):
    def doctype(self, name, pubid, system):
        # Parser callbacks also cover UTF-16/32, where byte searches do not.
        raise ValueError("JUnit report must not contain a document type declaration")


def parse_junit_details(raw: bytes) -> tuple[dict[str, int], list[dict[str, str]]]:
    """Count actual testcase elements and retain bounded failing identities."""
    if len(raw) > MAX_JUNIT_BYTES or b"<!DOCTYPE" in raw.upper() or b"<!ENTITY" in raw.upper():
        raise ValueError("JUnit report is too large or contains entity declarations")
    try:
        root = ET.fromstring(raw, parser=ET.XMLParser(target=_NoDoctype()))
    except ET.ParseError as exc:
        raise ValueError("JUnit report is not valid XML") from exc
    local = lambda tag: tag.rsplit("}", 1)[-1]
    if local(root.tag) not in {"testsuite", "testsuites"}:
        raise ValueError("JUnit root must be testsuite or testsuites")
    result = dict.fromkeys(("tests", "passed", "failed", "errors", "skipped"), 0)
    failures = []
    for case in root.iter():
        if local(case.tag) != "testcase":
            continue
        children = {local(child.tag) for child in case}
        outcome = ("errors" if "error" in children else "failed" if "failure" in children
                   else "skipped" if "skipped" in children else "passed")
        result["tests"] += 1
        result[outcome] += 1
        if outcome in {"failed", "errors"} and len(failures) < 20:
            kind = "error" if outcome == "errors" else "failure"
            detail = next(child for child in case if local(child.tag) == kind)
            identity = ".".join(filter(None, (case.get("classname"), case.get("name"))))
            # Messages are data, never commands. Do not copy arbitrary tracebacks.
            failures.append({"test": identity[:300] or "<unnamed>", "type": kind,
                             "message": detail.get("message", "")[:500]})
    return result, failures


def parse_junit(raw: bytes) -> dict[str, int]:
    """Count actual testcase elements, never duplicate parent suite totals."""
    return parse_junit_details(raw)[0]


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _write_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temp.replace(path)


def _metadata(repo: Path) -> dict:
    event_file = os.environ.get("GITHUB_EVENT_PATH")
    event = json.loads(Path(event_file).read_text()) if event_file else {}
    pr = event.get("pull_request") or {}
    group = event.get("merge_group") or {}
    tested_sha = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo, text=True).strip()
    lock = repo / "uv.lock"
    return {
        "schema_version": 1,
        "repository": os.environ.get("GITHUB_REPOSITORY", ""),
        "event_name": os.environ.get("GITHUB_EVENT_NAME", "local"),
        "run_id": int(os.environ.get("GITHUB_RUN_ID", "0")),
        "run_attempt": int(os.environ.get("GITHUB_RUN_ATTEMPT", "1")),
        "pr_number": pr.get("number") or (event.get("number") if pr else None),
        "head_sha": (pr.get("head") or {}).get("sha") or group.get("head_sha") or tested_sha,
        "base_sha": (pr.get("base") or {}).get("sha") or group.get("base_sha") or event.get("before"),
        "tested_sha": tested_sha,
        "workflow_ref": os.environ.get("GITHUB_WORKFLOW_REF", ""),
        "job": os.environ.get("GITHUB_JOB", "local"),
        "job_name": os.environ.get("CI_EVIDENCE_JOB_NAME") or os.environ.get("GITHUB_JOB", "local"),
        "environment": {
            "python": None,
            "recorder_python": platform.python_version(),
            "platform": platform.platform(),
            "lockfile_sha256": hashlib.sha256(lock.read_bytes()).hexdigest() if lock.exists() else None,
        },
    }


def _context(output: Path, repo: Path, *, execution: bool = False) -> dict:
    current = _metadata(repo)
    path = output / "context.json"
    if path.exists():
        saved = json.loads(path.read_text())
        if any(saved.get(key) != current.get(key) for key in IDENTITY_FIELDS):
            raise ValueError("Receipt directory contains a different run or tested revision")
        current = saved
    if execution and current["environment"]["python"] is None:
        # CI invokes run with uv's Python, so this is the tested environment.
        current["environment"]["python"] = platform.python_version()
    _write_json(path, current)
    return current


def _record_path(output: Path, command_id: str) -> Path:
    if not ID.fullmatch(command_id):
        raise ValueError("Invalid command id")
    return output / "commands" / (hashlib.sha256(command_id.encode()).hexdigest() + ".json")


def _record(output: Path, command_id: str, **fields) -> None:
    _write_json(_record_path(output, command_id), {"id": command_id, **fields})


def note(output: Path, repo: Path, command_id: str, status: str, reason: str) -> None:
    _context(output, repo)
    if status not in {"NOT_RUN", "NOT_APPLICABLE", "SKIPPED"} or not reason.strip():
        raise ValueError("A note may only describe an unexecuted step and must give its reason")
    _record(output, command_id, argv=[], status=status, exit_code=None, counts=None, reason=reason)


def run_command(output: Path, repo: Path, command_id: str, argv: list[str],
                junit: Path | None = None, allow_no_tests: bool = False,
                python_runtime: bool = False) -> int:
    if not argv:
        raise ValueError("Command argument vector is empty")
    _record_path(output, command_id)
    if junit is not None:
        junit = junit.resolve()
        if not junit.is_relative_to(output.resolve()):
            raise ValueError("JUnit output must be inside the receipt directory")
        junit.parent.mkdir(parents=True, exist_ok=True)
        # An earlier report must not be mistaken for this process's output.
        if junit.exists():
            junit.unlink()
    _context(output, repo, execution=python_runtime)
    started = _now()
    reason = ""
    try:
        code = subprocess.run(argv, cwd=repo, check=False).returncode
        code = code if code >= 0 else 128 - code
        status = "PASSED" if code == 0 else "FAILED"
    except OSError as exc:
        code, status, reason = 127, "NOT_RUN", f"Could not start command: {exc.strerror}"
    counts = None
    failures = []
    if junit is not None:
        try:
            if junit.stat().st_size > MAX_JUNIT_BYTES:
                raise ValueError("JUnit report is too large")
            counts, failures = parse_junit_details(junit.read_bytes())
            if counts["failed"] or counts["errors"]:
                status = "FAILED"
                reason = "JUnit contains failed or errored test cases"
            elif counts["tests"] == 0:
                status = "NOT_RUN" if code in {0, 5} else "FAILED"
                reason = "No test cases were collected"
            elif counts["passed"] == 0 and code == 0:
                status, reason = "SKIPPED", "All collected test cases were skipped"
        except (OSError, ValueError) as exc:
            if code == 0:
                status = "NOT_VERIFIED"
            reason = f"No usable JUnit report: {exc}"
    if code == 5 and allow_no_tests and junit is not None and (counts is None or not counts["tests"]):
        status, reason = "NOT_RUN", "Pytest collected no tests; the shell-harness job may provide separate evidence"
    _record(output, command_id, argv=argv, status=status, exit_code=code, counts=counts,
            reason=reason, started_at=started, finished_at=_now(), failures=failures)
    return 0 if code == 5 and allow_no_tests else code


def finalize(output: Path, repo: Path, expected: list[str]) -> dict:
    manifest = _context(output, repo)
    records = {}
    for path in (output / "commands").glob("*.json"):
        record = json.loads(path.read_text())
        records[record["id"]] = record
    for command_id in expected:
        _record_path(output, command_id)
        records.setdefault(command_id, {"id": command_id, "argv": [], "status": "NOT_RUN",
                                       "exit_code": None, "counts": None,
                                       "reason": "Step did not reach execution; inspect earlier job steps"})
    order = list(dict.fromkeys(expected)) + sorted(set(records) - set(expected))
    manifest["commands"] = [records[command_id] for command_id in order]
    manifest["generated_at"] = _now()
    _write_json(output / "execution.json", manifest)
    return manifest


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, default=os.environ.get("CI_EXECUTION_EVIDENCE_DIR"))
    sub = parser.add_subparsers(dest="action", required=True)
    run = sub.add_parser("run")
    run.add_argument("--id", required=True)
    run.add_argument("--junit", type=Path)
    run.add_argument("--allow-no-tests", action="store_true")
    run.add_argument("--python-runtime", action="store_true",
                     help="Recorder runs in the same Python environment as the command")
    run.add_argument("command", nargs=argparse.REMAINDER)
    skip = sub.add_parser("note")
    skip.add_argument("--id", required=True)
    skip.add_argument("--status", required=True, choices=["NOT_RUN", "NOT_APPLICABLE", "SKIPPED"])
    skip.add_argument("--reason", required=True)
    plan = sub.add_parser("plan")
    plan.add_argument("ids", nargs="+")
    finish = sub.add_parser("finalize")
    finish.add_argument("--expected", nargs="*", default=[])
    args = parser.parse_args(argv)
    if args.output is None:
        parser.error("--output or CI_EXECUTION_EVIDENCE_DIR is required")
    repo, output = args.repo.resolve(), args.output.resolve()
    try:
        if args.action == "run":
            command = args.command[1:] if args.command[:1] == ["--"] else args.command
            return run_command(output, repo, args.id, command, args.junit, args.allow_no_tests,
                               args.python_runtime)
        if args.action == "note":
            note(output, repo, args.id, args.status, args.reason)
        elif args.action == "plan":
            for command_id in args.ids:
                note(output, repo, command_id, "NOT_RUN", "Planned step did not reach execution")
        else:
            finalize(output, repo, args.expected)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        print(f"execution evidence: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
