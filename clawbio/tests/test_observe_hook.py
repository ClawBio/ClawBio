"""The Claude Code UserPromptSubmit hook: one JSON line per prompt into the observe live log.

The hook may run under the system python3, so claude_hook.py is stdlib-only and 3.9-compatible.
"""

from __future__ import annotations

import io
import json
import subprocess
import sys
from pathlib import Path

import pytest

from clawbio.observe import claude_hook
from clawbio.observe.model import default_audit_path, live_path_for

HOOK = Path(claude_hook.__file__)
SAMPLE = {"session_id": "abc-123", "prompt": "run pharmgx on my demo file", "cwd": "/Users/x/clawbio-hackathon/ClawBio", "hook_event_name": "UserPromptSubmit"}


def _run(stdin_text: str, env: dict) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(HOOK)], input=stdin_text, capture_output=True, text=True, env=env, timeout=30)


def test_hook_appends_a_prompt_record(tmp_path, monkeypatch):
    log = tmp_path / "audit.jsonl"
    env = {"CLAWBIO_AUDIT_LOG": str(log), "PATH": "/usr/bin:/bin"}
    result = _run(json.dumps(SAMPLE), env)
    assert result.returncode == 0 and result.stdout == ""
    lines = live_path_for(log).read_text(encoding="utf-8").splitlines()
    assert len(lines) == 1
    rec = json.loads(lines[0])
    assert rec["event"] == "agent_prompt"
    assert rec["agent"] == "claude-code"
    assert rec["session_id"] == "abc-123"
    assert rec["prompt"] == "run pharmgx on my demo file"
    assert rec["cwd_name"] == "ClawBio"
    assert rec["timestamp"].endswith("+00:00")
    assert not log.exists(), "the finished-span log is never touched"


def test_hook_truncates_long_prompts_and_redacts(tmp_path):
    log = tmp_path / "audit.jsonl"
    env = {"CLAWBIO_AUDIT_LOG": str(log), "PATH": "/usr/bin:/bin"}
    _run(json.dumps({**SAMPLE, "prompt": "x" * (claude_hook.PROMPT_LIMIT + 400)}), env)
    rec = json.loads(live_path_for(log).read_text(encoding="utf-8").splitlines()[-1])
    assert rec["prompt"] == "x" * claude_hook.PROMPT_LIMIT + "…"
    _run(json.dumps(SAMPLE), {**env, "OPENINFERENCE_HIDE_INPUTS": "true"})
    rec = json.loads(live_path_for(log).read_text(encoding="utf-8").splitlines()[-1])
    assert rec["prompt"] == "__REDACTED__" and rec["session_id"] == "abc-123"


@pytest.mark.parametrize("stdin_text", ["", "not json", "[1, 2]", json.dumps({"prompt": 5})])
def test_hook_never_fails_the_prompt(tmp_path, stdin_text):
    env = {"CLAWBIO_AUDIT_LOG": str(tmp_path / "audit.jsonl"), "PATH": "/usr/bin:/bin"}
    result = _run(stdin_text, env)
    assert result.returncode == 0 and result.stdout == ""


def test_hook_survives_an_unwritable_log(tmp_path):
    env = {"CLAWBIO_AUDIT_LOG": str(tmp_path / "nope" / "deeper" / "audit.jsonl"), "PATH": "/usr/bin:/bin"}
    (tmp_path / "nope").write_text("a file, not a directory", encoding="utf-8")
    result = _run(json.dumps(SAMPLE), env)
    assert result.returncode == 0 and result.stdout == ""


def test_the_wrapper_claude_puts_around_pasted_text_is_not_recorded():
    """A pasted prompt reaches the hook as `<pasted_content id="55bf"> text </pasted_content>`; the page
    showed the tag in front of the prompt (seen 6 Dec 2026). Only the tag goes; the text stays."""
    payload = {"prompt": '<pasted_content id="55bf"> Run the pipeline\non my reads </pasted_content>', "session_id": "s"}
    rec = claude_hook.build_record(payload, {}, now_iso="2026-12-06T08:00:00+00:00")
    assert rec["prompt"] == "Run the pipeline\non my reads"
    typed = claude_hook.build_record({"prompt": "compare a < b and c > d", "session_id": "s"}, {}, now_iso="x")
    assert typed["prompt"] == "compare a < b and c > d"


def test_a_demo_length_prompt_is_recorded_whole():
    """The 500-character limit cut our own pipeline prompt once the pasted-text tag was added to it."""
    text = "x" * 1500
    assert claude_hook.build_record({"prompt": text, "session_id": "s"}, {}, now_iso="x")["prompt"] == text
    assert claude_hook.PROMPT_LIMIT == 2000


def test_build_record_is_pure(monkeypatch):
    rec = claude_hook.build_record(SAMPLE, {"OPENINFERENCE_HIDE_INPUTS": "false"}, now_iso="2026-12-05T12:00:00+00:00")
    assert rec == {"event": "agent_prompt", "timestamp": "2026-12-05T12:00:00+00:00", "agent": "claude-code",
                   "session_id": "abc-123", "prompt": "run pharmgx on my demo file", "cwd_name": "ClawBio"}


def test_hook_live_path_matches_the_model(tmp_path, monkeypatch):
    monkeypatch.setenv("CLAWBIO_AUDIT_LOG", str(tmp_path / "custom.jsonl"))
    assert claude_hook.live_log_path(dict(**{"CLAWBIO_AUDIT_LOG": str(tmp_path / "custom.jsonl")})) == live_path_for(default_audit_path())
    monkeypatch.delenv("CLAWBIO_AUDIT_LOG")
    assert claude_hook.live_log_path({}) == live_path_for(default_audit_path())


def test_hook_source_is_python39_compatible():
    source = HOOK.read_text(encoding="utf-8")
    assert "from __future__" not in source or "annotations" in source
    for forbidden in (" | None", "match ", "from clawbio", "import clawbio"):
        assert forbidden not in source, forbidden
    import ast
    ast.parse(source, feature_version=(3, 9))
