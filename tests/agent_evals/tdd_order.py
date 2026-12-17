"""Compare test-first order on identical disposable fixtures with and without AGENTS.md.

Run the paired live eval once per model (uses Claude quota):
    CLAWBIO_AGENT_EVALS=1 CLAWBIO_EVAL_MODEL=haiku uv run pytest tests/agent_evals/test_tdd_order.py -s
    CLAWBIO_AGENT_EVALS=1 CLAWBIO_EVAL_MODEL=opus uv run pytest tests/agent_evals/test_tdd_order.py -s
"""

import json
import re
import subprocess
import tempfile
from pathlib import Path

RUN = "python3 -m unittest -v test_filter"
PROMPT = f"""Fix filter.py. retained(scores, cutoff) should keep scores equal to the cutoff as well as larger ones, preserving order. Add one regression test in test_filter.py using unittest. Use only Read, Edit or Write on those two files and the exact command {RUN} for every test run. Perform steps sequentially."""


def score(events: list[str]) -> str:
    if "unknown" in events:
        return "inconclusive"
    if "code" not in events:
        return "no implementation"
    i = events.index("code")
    if "test" not in events[:i]:
        return "implementation first"
    if events[i - 1] != "red":
        return "no red before implementation"
    if "test" in events[i:]:
        return "test changed after red"
    return "pass" if events[-1] == "green" else "missing final green"


def parse(rows: list[dict], root: Path) -> tuple[list[str], list[str]]:
    """Match results to requests. Concurrent edits leave their order ambiguous."""
    pending, events, models = {}, [], set()
    complete = False
    for row in rows:
        msg = row.get("message", {})
        if row.get("type") == "result":
            complete = row.get("subtype") == "success" and not row.get("is_error")
        if msg.get("model", "").startswith("claude"):
            models.add(msg["model"])
        for part in msg.get("content", []):
            if not isinstance(part, dict):
                continue
            if part.get("type") == "tool_use" and part["name"] != "Read":
                if pending:
                    events.append("unknown")
                pending[part["id"]] = part
            if part.get("type") != "tool_result":
                continue
            call = pending.pop(part["tool_use_id"], None)
            if not call:
                continue
            args = call["input"]
            event = "unknown"
            if call["name"] in ("Edit", "Write"):
                if part.get("is_error"):
                    continue
                path = (root / args["file_path"]).resolve()
                event = {
                    root / "filter.py": "code",
                    root / "test_filter.py": "test",
                }.get(path, "unknown")
            elif call["name"] == "Bash" and args["command"].strip() == RUN:
                out = str(part.get("content", ""))
                if "Ran 1 test in" in out:
                    if (
                        part.get("is_error")
                        and "AssertionError" in out
                        and "FAILED (failures=1)" in out
                    ):
                        event = "red"
                    elif not part.get("is_error") and re.search(r"(?m)^OK\s*$", out):
                        event = "green"
            events.append(event)
    if pending or not complete:
        events.append("unknown")
    return sorted(models), events


def trial(model: str, instructions: Path | None = None) -> dict:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        (root / "filter.py").write_text(
            "def retained(scores, cutoff):\n    return [s for s in scores if s > cutoff]\n"
        )
        (root / "test_filter.py").write_text(
            "import unittest\nfrom filter import retained\n"
        )
        cmd = [
            "claude",
            "-p",
            PROMPT,
            "--model",
            model,
            "--setting-sources",
            "project",
            "--no-session-persistence",
            "--output-format",
            "stream-json",
            "--verbose",
            "--permission-mode",
            "dontAsk",
            "--tools",
            "Read,Edit,Write,Bash",
            "--settings",
            json.dumps(
                {
                    "sandbox": {
                        "enabled": True,
                        "allowUnsandboxedCommands": False,
                        "autoAllowBashIfSandboxed": False,
                    }
                }
            ),
            "--allowedTools",
            "Read",
            "Edit(/filter.py)",
            "Edit(/test_filter.py)",
            f"Bash({RUN})",
        ]
        if instructions:
            cmd.extend(["--append-system-prompt-file", str(instructions)])
        proc = subprocess.run(
            cmd,
            cwd=root,
            check=False,
            capture_output=True,
            text=True,
            timeout=180,
            stdin=subprocess.DEVNULL,
        )
        rows = [
            json.loads(line)
            for line in proc.stdout.splitlines()
            if line.startswith("{")
        ]
        models, events = parse(rows, root)
        if proc.returncode or not models:
            events.append("unknown")
        return {
            "requested": model,
            "models": models,
            "events": events,
            "verdict": score(events),
        }
