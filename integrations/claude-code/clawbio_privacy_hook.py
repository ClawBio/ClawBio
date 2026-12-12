"""Claude Code PreToolUse hook: keep raw genotype files out of the model's context.

Refuses Read, Grep and Bash calls that would print a raw genotype file (23andMe/AncestryDNA
export, VCF, BAM, a per-SNP genotype table). A ClawBio skill run on the file is allowed: the
skill reads it, and only its results reach the model. Policy lives in clawbio/privacy.py;
this is its Claude Code adapter, as integrations/hermes/ is Hermes's.

Wired in .claude/settings.json. Reads the hook event on stdin; prints a deny decision or nothing.
"""
from __future__ import annotations

import importlib.util
import json
import re
import subprocess
import sys
from pathlib import Path

# Load the stdlib-only policy file, not the clawbio package: the package imports the CLI and
# needs Python 3.12, while this runs under whatever python3 is on PATH.
REPO = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("clawbio_privacy_policy", REPO / "clawbio" / "privacy.py")
privacy = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(privacy)

# A ClawBio skill run, as AGENTS.md tells agents to type it (`uv run python ...` included).
SKILL_RUN = re.compile(r"\bpython3?\s+(clawbio\.py(?=\s+run\b)|skills/\S+\.py)\b")
SEGMENTS = re.compile(r"&&|\|\||;|\||\n")
REASON = ("ClawBio privacy: {what} is raw genotype data and is not shown to the model. "
          "Run the matching ClawBio skill on it instead (uv run python clawbio.py run <skill> --input <file> "
          "--output <dir>) and explain the skill's report.md.")


# Where ClawBio keeps its demo and test genotype files. A user's genome committed by accident
# (`git add .` in a fork) usually lands in the root, output/ or profiles/, which stay protected.
FIXTURE_DIRS = {"clawbio", "corpas-30x", "docs", "examples", "skills", "tests"}


def _tracked(rel: str) -> bool:
    return subprocess.run(["git", "-C", str(REPO), "ls-files", "--error-unmatch", "--", rel],
                          capture_output=True).returncode == 0


def _fixture(path: str) -> bool:
    """A committed file in a fixture folder: demo or test data, synthetic or public, not the user's input."""
    try:
        rel = Path(path).expanduser().resolve().relative_to(REPO.resolve())
    except (ValueError, OSError, RuntimeError):
        return False
    # shortcut: a genome committed inside a fixture folder, or a fixture overwritten with real data, still counts.
    return len(rel.parts) > 1 and rel.parts[0] in FIXTURE_DIRS and _tracked(str(rel))


def _relative_targets(segment: str, here: Path) -> list[str]:
    """Words in a shell segment that name an existing raw genotype file relative to `here`."""
    words = (w.strip("'\"") for w in segment.split())
    return [str(here / w) for w in words
            if w and not w.startswith(("/", "~", "-")) and privacy.is_raw_genomic_path(str(here / w))]


def decide(tool: str, tool_input: dict, cwd: str | None = None) -> str | None:
    """Why this tool call is refused, or None to leave it to Claude Code's normal permissions."""
    here = Path(cwd or Path.cwd())
    if tool in ("Read", "Grep"):
        # shortcut: Grep over a directory is not checked file by file; add a walk if agents start doing it.
        path = tool_input.get("file_path") or tool_input.get("path") or ""
        path = str(here / Path(path).expanduser()) if path else ""
        refuse = path and privacy.is_raw_genomic_path(path) and not _fixture(path)
        return REASON.format(what=path) if refuse else None
    if tool == "Bash":
        # shortcut: paths built from shell variables, globs or subshells are not resolved.
        for segment in SEGMENTS.split(tool_input.get("command", "")):
            words = segment.split()
            if words[:1] == ["cd"] and len(words) > 1:  # later segments resolve relative to it
                here = here / Path(words[1].strip("'\"")).expanduser()
                continue
            # Only a committed script: an agent could write its own under skills/ that prints the file.
            if (run := SKILL_RUN.search(segment)) and _tracked(run.group(1)):
                continue
            targets = [str(here / t) for t in privacy.raw_genomic_targets(segment)] + _relative_targets(segment, here)
            if hits := [t for t in targets if not _fixture(t)]:
                return REASON.format(what=hits[0])
    return None


def main() -> None:
    try:
        event = json.load(sys.stdin)
        reason = decide(event.get("tool_name", ""), event.get("tool_input") or {}, event.get("cwd"))
    except Exception as exc:  # Claude Code runs the tool anyway if a hook crashes, so refuse here.
        reason = f"ClawBio privacy hook could not check this call ({type(exc).__name__}); refusing to be safe."
    if reason:
        print(json.dumps({"hookSpecificOutput": {
            "hookEventName": "PreToolUse", "permissionDecision": "deny", "permissionDecisionReason": reason}}))


if __name__ == "__main__":
    main()
