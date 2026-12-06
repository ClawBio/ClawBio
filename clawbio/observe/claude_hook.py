"""Claude Code ``UserPromptSubmit`` hook for ``clawbio observe``.

Claude Code runs this script with the hook payload on stdin each time you send a prompt.
It appends one ``agent_prompt`` line to the observe live log (``audit.live.jsonl``), so
the viewer can show *which prompt* started a ClawBio run. Nothing else is recorded and
nothing leaves the machine.

Install it with ``clawbio observe claude-hook`` (prints the settings.json snippet) or
``clawbio observe claude-hook --install ~/.claude/settings.json``.

This file may be run by the system ``python3`` (``python3 .../claude_hook.py``), so it is
standard-library only and Python 3.9 compatible: no PEP 604 unions, no pattern matching, no
``clawbio`` imports. ``live_log_path`` mirrors ``clawbio.observe.model.live_path_for``
and ``default_audit_path``; a test keeps them in sync.
"""

import datetime
import json
import os
import re
import sys
from pathlib import Path
from typing import Any, Dict, Mapping, Optional

EVENT = "agent_prompt"
AGENT = "claude-code"
PROMPT_LIMIT = 2000
REDACTED = "__REDACTED__"
_PASTE_TAG = re.compile(r"</?pasted_content\b[^>]*>")  # Claude Code wraps pasted text in this tag


def live_log_path(env: Mapping[str, str]) -> Path:
    """``<stem>.live<suffix>`` beside ``$CLAWBIO_AUDIT_LOG`` or ``~/.clawbio/audit.jsonl``."""
    audit = Path(env.get("CLAWBIO_AUDIT_LOG") or Path.home() / ".clawbio" / "audit.jsonl")
    return audit.with_name("{}.live{}".format(audit.stem, audit.suffix))


def _text(value: Any) -> Optional[str]:
    return value if isinstance(value, str) and value else None


def build_record(payload: Mapping[str, Any], env: Mapping[str, str], now_iso: Optional[str] = None) -> Dict[str, Any]:
    """The JSON line for one prompt. Pure: no clock, no filesystem (``now_iso`` injectable)."""
    if now_iso is None:
        now_iso = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    prompt = _PASTE_TAG.sub("", _text(payload.get("prompt")) or "").strip()
    if env.get("OPENINFERENCE_HIDE_INPUTS", "").lower() in ("1", "true", "yes"):
        prompt = REDACTED
    elif len(prompt) > PROMPT_LIMIT:
        prompt = prompt[:PROMPT_LIMIT] + "…"
    cwd = _text(payload.get("cwd"))
    return {
        "event": EVENT,
        "timestamp": now_iso,
        "agent": AGENT,
        "session_id": _text(payload.get("session_id")),
        "prompt": prompt,
        "cwd_name": Path(cwd).name if cwd else None,
    }


def record_prompt(stdin_text: str, env: Mapping[str, str]) -> None:
    """Parse the hook payload and append the record. Raises on bad input; ``main`` swallows it."""
    payload = json.loads(stdin_text)
    if not isinstance(payload, dict):
        raise ValueError("hook payload is not a JSON object")
    record = build_record(payload, env)
    path = live_log_path(env)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a", encoding="utf-8") as handle:
        handle.write(json.dumps(record, ensure_ascii=False) + "\n")


def main() -> int:
    """Never fail the user's prompt: catch everything, print nothing to stdout, exit 0."""
    try:
        record_prompt(sys.stdin.read(), os.environ)
    except Exception as exc:  # noqa: BLE001 - a hook failure must never block Claude Code
        try:
            sys.stderr.write("clawbio observe hook: {}\n".format(exc))
        except Exception:  # noqa: BLE001
            pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
