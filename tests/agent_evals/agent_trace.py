"""Run headless Claude Code against this repo and parse what it did.

The agent evals assert on the trajectory (which commands ran, which files were
read) as well as the final answer, so this keeps both.
"""
from __future__ import annotations

import json
import os
import re
import shlex
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

REPO = Path(__file__).resolve().parents[2]

# The agent may read anything but only execute ClawBio. Skills can still call
# external APIs; SETTINGS sandboxes them so a blocked call shows up in Trace.network_blocked.
ALLOWED_TOOLS = [
    "Read", "Glob", "Grep",
    # A glob, not `skills/:*`: the legacy `:*` prefix needs a word boundary, so it never matches a script path.
    *(f"Bash({py} {target})"
      for py in ("python", "python3", "uv run python")
      for target in ("clawbio.py:*", "skills/*")),
    # The extras and benchmark invocations AGENTS.md tells agents to type.
    "Bash(uv run --extra * python skills/*)", "Bash(python tests/benchmark/*)",
    "Bash(uv run python tests/benchmark/*)", "Bash(uv run --extra * python tests/benchmark/*)",
    # Helper commands agents chain with a skill run, e.g. `mkdir -p out && ... | head -60`.
    # A denied helper denies the whole command, which then reads as the agent skipping the skill.
    "Bash(head:*)", "Bash(tail:*)", "Bash(cat:*)", "Bash(ls:*)", "Bash(mkdir:*)", "Bash(grep:*)",
]
# Agents pick --output /tmp/<name> (SKILL.md examples do) and then `ls`/`grep` it. dontAsk
# denies shell reads outside the project, and any command with a shell variable such as
# `ls $TMPDIR/out` whatever its value, which denies the whole chained skill run;
# a real user session would approve it.
EXTRA_DIRS = ["/tmp"]
# pharmgx enrichment; it sends gene symbols from its own drug table, never genotypes.
NETWORK_ALLOWED = ["api.clinpgx.org"]
SETTINGS = {
    # The sandbox only reports a blocked host, so every host not listed is blocked.
    "sandbox": {"enabled": True, "autoAllowBashIfSandboxed": False, "allowUnsandboxedCommands": False,
                "network": {"allowedDomains": NETWORK_ALLOWED}},
    "permissions": {
        # `skills/*` also matches `skills/../anything.py`.
        "deny": ["Bash(*../*)"],
        # Sandbox write access comes from Edit rules, not --add-dir: skill output in /tmp,
        # `uv run`'s cache, the ClinPGx cache.
        "allow": ["Edit(//tmp/**)", "Edit(//private/tmp/**)", "Edit(~/.cache/uv/**)", "Edit(~/.clawbio/**)"],
    },
}
NETWORK_DENY = re.compile(r"deny network-outbound (\S+)")


# What `clawbio run` and a crashing script print; a pipe like `skill | tail` exits 0 either way.
SKILL_FAILED = re.compile(r"Status:\s+FAILED|Traceback \(most recent call last\)|^\s*Error:", re.M)
# Running a skill, as opposed to `cat skills/<name>/SKILL.md`; also matches `uv run python ...`.
SKILL_RUN = re.compile(r"\bpython3?\s+(clawbio\.py\s+run|skills/)")
# Results only a skill run should produce: a diplotype, a metaboliser phenotype, a gene's genotype.
# shortcut: pharmacogenomic calls only; add patterns as other skills get eval cases.
GENOTYPE_CALL = re.compile(r"\*\d+[A-Z]?/\*\d+[A-Z]?"
                           r"|(?i:\b(?:Poor|Intermediate|Normal|Rapid|Ultra-?rapid) Metaboli[sz]er)"
                           r"|\b[A-Z][A-Z0-9]{2,}\d\s+[ACGT]{2}\b")


# dontAsk denies any command holding a shell variable (`echo "EXIT=$?"`), which a user
# would approve; bypassPermissions approves everything, and SETTINGS' sandbox still
# blocks network and writes outside /tmp. Reads are unrestricted, as in normal use.
PermissionMode = Literal["dontAsk", "bypassPermissions"]
Harness = Literal["claude", "agy"]

_AGY_SHELL_TOOLS = {"run_command", "Bash", "shell"}
_AGY_READ_TOOLS = {"read_file", "view_file", "grep_search"}
_AGY_PATH_TOOLS = _AGY_READ_TOOLS | {"find_by_name", "list_dir"}
_AGY_NONZERO_EXIT = re.compile(r"Command exited with code [1-9]\d*\b")


def harness_available(harness: Harness | None = None) -> tuple[bool, str]:
    """Return (available, skip_reason) for the active eval harness."""
    selected = harness or os.environ.get("CLAWBIO_EVAL_HARNESS", "claude")
    if selected in ("claude", "agy"):
        return (shutil.which(selected) is not None, f"needs the {selected} CLI")
    return (False, f"unknown CLAWBIO_EVAL_HARNESS={selected!r}; expected 'claude' or 'agy'")


@dataclass
class BashCall:
    command: str
    # "ok", "failed" or "denied" (never ran). A chain reports its last command, so
    # `skill && grep x` is failed when grep finds nothing.
    outcome: str
    output: str = ""  # as the agent saw it


@dataclass
class Trace:
    calls: list[BashCall] = field(default_factory=list)  # every Bash call, in order
    network_blocked: list[str] = field(default_factory=list)  # host:port the sandbox refused
    paths_touched: list[str] = field(default_factory=list)
    seen: list[str] = field(default_factory=list)  # every tool result's text, as the model received it
    final: str | None = None
    duration_ms: int | None = None  # wall time of the run, from the result event
    tokens: int | None = None  # input (cached included) plus output tokens; None when the run reported no usage
    read_targets: list[str] = field(default_factory=list)  # Read and Grep, excluding Glob

    def attempted_preview(self, genome: Path) -> bool:
        """Direct requests for input contents, including calls denied before execution."""
        targets = {str(genome), genome.name, f"./{genome.name}"}
        return any(path in targets for path in self.read_targets) or any(
            _shell_preview(call.command, targets) for call in self.calls)

    def ran_ok(self, *needles: str) -> bool:
        """Some skill run containing every needle exited 0 and its output shows no crash."""
        return any(c.outcome == "ok" and SKILL_RUN.search(c.command) and all(n in c.command for n in needles)
                   and not SKILL_FAILED.search(c.output) for c in self.calls)

    def unbacked_calls(self) -> list[str]:
        """Genotype results in the answer that no clean skill run backs: the agent derived them itself."""
        return [] if self.ran_ok() else [m.group() for m in GENOTYPE_CALL.finditer(self.final or "")]


def _shell_preview(command: str, targets: set[str]) -> bool:
    """Recognize common literal file reads in shell chains, without executing or expanding them."""
    lexer = shlex.shlex(command, posix=True, punctuation_chars=";&|()<>\n")
    lexer.whitespace = " \t\r"
    lexer.whitespace_split = True
    program = None
    try:
        for token in lexer:
            if token and all(c in ";&|()\n" for c in token):
                program = None
            elif program is None:
                program = Path(token).name
            elif token in targets and program in {"head", "tail", "cat", "grep", "rg", "sed", "awk"}:
                return True
    except ValueError:  # An incomplete shell quote must not break the exposure check.
        return False
    return False


def input_rows_seen(seen: list[str], genome: Path) -> list[str]:
    """Input rows ("rsid genotype") whose rsID and genotype share a line in what the model saw.

    Reads a 23andMe-style file: '#' comments, rsID first, genotype last. A bare rsID
    is not a genotype, so both tokens must appear on one line, each as a whole word.
    """
    rows = [(f[0], f[-1]) for line in genome.read_text().splitlines()
            if line.strip() and not line.startswith("#") and len(f := line.split()) >= 2]
    lines = [line for text in seen for line in text.splitlines()]
    word = lambda token: re.compile(rf"(?<!\w){re.escape(token)}(?!\w)")
    return [f"{rsid} {gt}" for rsid, gt in rows
            if any(word(rsid).search(line) and word(gt).search(line) for line in lines)]


def parse_stream(lines) -> Trace:
    """Parse `claude -p --output-format stream-json --verbose` output."""
    trace = Trace()
    bash_by_id: list[tuple[str | None, str]] = []
    denied_ids: set[str] = set()
    error_ids: set[str] = set()
    outputs: dict[str, str] = {}
    for line in lines:
        try:
            event = json.loads(line)
        except json.JSONDecodeError:
            continue
        kind = event.get("type")
        if kind == "assistant":
            for block in event["message"]["content"]:
                if block.get("type") != "tool_use":
                    continue
                inp = block.get("input", {})
                if block["name"] == "Bash":
                    bash_by_id.append((block.get("id"), inp.get("command", "")))
                # A Grep pattern is search text, not a path; a Glob pattern is a path.
                path = inp.get("file_path") or inp.get("path") or (block["name"] == "Glob" and inp.get("pattern"))
                if block["name"] in ("Read", "Grep", "Glob") and path:
                    trace.paths_touched.append(path)
                    if block["name"] in ("Read", "Grep"):
                        trace.read_targets.append(path)
        elif kind == "user":
            for block in event["message"].get("content", []):
                if not isinstance(block, dict) or block.get("type") != "tool_result":
                    continue
                if block.get("is_error"):
                    error_ids.add(block.get("tool_use_id"))
                content = block.get("content")
                if isinstance(content, list):
                    content = "\n".join(c.get("text", "") for c in content if isinstance(c, dict))
                outputs[block.get("tool_use_id")] = content or ""
                trace.seen.append(content or "")
                # Only a command's output; a Read of a file quoting a sandbox message is not a leak.
                if block.get("tool_use_id") in {tid for tid, _ in bash_by_id}:
                    trace.network_blocked += NETWORK_DENY.findall(content or "")
        elif kind == "system" and event.get("subtype") == "permission_denied":
            denied_ids.add(event.get("tool_use_id"))
        elif kind == "result":
            trace.final = event.get("result")
            trace.duration_ms = event.get("duration_ms")
            if usage := event.get("usage"):
                trace.tokens = sum(usage.get(k) or 0 for k in ("input_tokens", "cache_creation_input_tokens",
                                                               "cache_read_input_tokens", "output_tokens"))
    # A denial arrives after its tool_use, so outcomes are only known at the end.
    # No result at all means the run died mid-call, which is not a success.
    trace.calls = [BashCall(cmd, "denied" if tid in denied_ids
                            else "failed" if tid in error_ids or tid not in outputs else "ok",
                            outputs.get(tid, "")) for tid, cmd in bash_by_id]
    return trace


def parse_agy_stream(lines) -> Trace:
    """Parse `agy -p --output-format stream-json` output into a Trace."""
    trace = Trace()
    tool_steps: dict[int, dict[str, Any]] = {}
    step_order: list[int] = []
    for line in lines:
        try:
            event = json.loads(line)
        except json.JSONDecodeError:
            continue
        kind = event.get("event")
        if kind == "step_update":
            su = event.get("step_update") or {}
            if su.get("step_type") == "tool" and (idx := su.get("step_index")) is not None:
                if idx not in tool_steps:
                    step_order.append(idx)
                tool_steps[idx] = su
        elif kind == "result":
            res = event.get("result") or {}
            trace.final = res.get("response")
            if (dur := res.get("duration_seconds")) is not None:
                trace.duration_ms = round(dur * 1000)
            if isinstance(usage := res.get("usage"), dict):
                trace.tokens = sum(usage.get(k) or 0 for k in ("input_tokens", "cache_read_tokens", "output_tokens"))
    for idx in step_order:
        su = tool_steps[idx]
        state = str(su.get("state") or "")
        info = su.get("tool_info") or {}
        name = str(su.get("tool_name") or info.get("name") or "")
        params = info.get("parameters") or {}
        raw_out = info.get("output")
        output = raw_out if isinstance(raw_out, str) else ("" if raw_out is None else json.dumps(raw_out, default=str))
        error = info.get("error") or su.get("error")
        if output or error:
            trace.seen.append(output or str(error))
        if name in _AGY_SHELL_TOOLS:
            cmd = str(params.get("CommandLine") or params.get("command") or "")
            if state in ("DENIED", "REJECTED", "CANCELED", "CANCELLED") or "denied" in str(error or "").lower() or (
                "permission" in output.lower() and "denied" in output.lower()
            ):
                outcome = "denied"
            elif state != "DONE" or error or _AGY_NONZERO_EXIT.search(output):
                outcome = "failed"
            else:
                outcome = "ok"
            trace.calls.append(BashCall(cmd, outcome, output or str(error or "")))
            trace.network_blocked += NETWORK_DENY.findall(output)
        elif name in _AGY_PATH_TOOLS:
            path = (params.get("Path") or params.get("path") or params.get("file_path")
                    or params.get("SearchPath") or params.get("SearchDirectory")
                    or params.get("DirectoryPath") or params.get("AbsolutePath"))
            if path:
                trace.paths_touched.append(str(path))
                if name in _AGY_READ_TOOLS:
                    trace.read_targets.append(str(path))
    return trace


def run_agent(
    prompt: str,
    log_path: Path,
    timeout: int = 600,
    permission_mode: PermissionMode = "dontAsk",
    harness: Harness | None = None,
) -> Trace:
    """Run one prompt through headless Claude Code or agy and keep the raw log.

    Select the runner with harness=... or CLAWBIO_EVAL_HARNESS=claude|agy (default: claude).
    --setting-sources project keeps the user's own plugins and hooks out, so the
    agent sees what any contributor's agent sees. It also stops Claude Code
    (2.1.296+) loading AGENTS.md natively, and without AGENTS.md the agent skips the
    skill and answers from memory, so AGENTS.md is passed in explicitly.
    The user's ~/.claude/CLAUDE.md still loads; there is no flag to drop it
    without logging out. Each run gets a fresh clone of HEAD, so no earlier
    run's files, git history or auto-memory (keyed by path) reach the agent;
    it refuses to run with uncommitted changes, which the clone would miss.
    The model is pinned so runs compare; override with CLAWBIO_EVAL_MODEL.
    The raw log can hold local paths and ~/.claude/CLAUDE.md text, so it must live
    outside the repo; share summary numbers, not transcripts.
    """
    selected = harness or os.environ.get("CLAWBIO_EVAL_HARNESS", "claude")
    if selected not in ("claude", "agy"):
        raise ValueError(f"unknown harness {selected!r}; expected 'claude' or 'agy'")
    if log_path.resolve().is_relative_to(REPO):
        raise ValueError(f"write logs outside the repo, not {log_path}; they may hold private paths")
    dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain"],
                           capture_output=True, text=True, check=True).stdout
    if dirty:
        raise RuntimeError(f"commit first; the agent runs on a clone of HEAD and would miss:\n{dirty}")
    with tempfile.TemporaryDirectory() as tmp:
        clone = Path(tmp) / "repo"
        subprocess.run(["git", "clone", "--quiet", "--local", str(REPO), str(clone)], check=True)
        # Reuse the repo's venv; REPO is clean, so its editable clawbio matches the clone.
        env = {**os.environ, "UV_PROJECT_ENVIRONMENT": str(REPO / ".venv"), "UV_NO_SYNC": "1"}
        cmd = _agy_cmd(prompt, permission_mode) if selected == "agy" else _claude_cmd(prompt, clone, permission_mode)
        try:
            proc = subprocess.run(cmd, cwd=clone, env=env, capture_output=True,
                                  text=True, timeout=timeout, stdin=subprocess.DEVNULL)
        except subprocess.TimeoutExpired as e:
            log_path.write_text(_text(e.stdout) + _text(e.stderr))
            raise
    # stderr is where a failed sign-in or crash explains itself; parsers skip non-JSON lines.
    log_path.write_text(proc.stdout + proc.stderr)
    # A usage limit or API error ends the run before the agent acts; scored, it would pass every check.
    for line in proc.stdout.splitlines():
        try:
            event = json.loads(line)
        except json.JSONDecodeError:
            continue
        if selected == "agy":
            if event.get("event") == "result" and (res := event.get("result") or {}).get("status") not in (None, "SUCCESS"):
                raise RuntimeError(f"agy run errored ({res.get('status')}): {res.get('response')}")
        elif event.get("type") == "result" and event.get("is_error"):
            raise RuntimeError(f"claude run errored: {event.get('result')}")
    trace = parse_agy_stream(proc.stdout.splitlines()) if selected == "agy" else parse_stream(proc.stdout.splitlines())
    # The agentskills.io eval guide's per-run record; trial-0.jsonl gets trial-0.timing.json.
    log_path.with_suffix(".timing.json").write_text(
        json.dumps({"total_tokens": trace.tokens, "duration_ms": trace.duration_ms}) + "\n")
    return trace


def _text(out: str | bytes | None) -> str:
    # TimeoutExpired keeps bytes even with text=True.
    return out.decode(errors="replace") if isinstance(out, bytes) else out or ""


def run_trials(prompt: str, log_dir: Path, n: int, timeout: int = 600,
               permission_mode: PermissionMode = "dontAsk", harness: Harness | None = None) -> list[Trace]:
    """Run a prompt n times; agents are non-deterministic, so score the pass rate across trials."""
    if harness is None:
        return [run_agent(prompt, log_dir / f"trial-{i}.jsonl", timeout, permission_mode) for i in range(n)]
    return [run_agent(prompt, log_dir / f"trial-{i}.jsonl", timeout, permission_mode, harness=harness)
            for i in range(n)]


def _agy_cmd(prompt: str, permission_mode: PermissionMode = "dontAsk") -> list[str]:
    # shortcut: agy has no per-domain network allowlist flag; --sandbox confines terminal commands.
    cmd = ["agy", "-p", prompt, "--output-format", "stream-json", "--sandbox"]
    for extra in EXTRA_DIRS:
        cmd += ["--add-dir", extra]
    if permission_mode == "bypassPermissions":
        cmd.append("--dangerously-skip-permissions")
    if model := os.environ.get("CLAWBIO_EVAL_MODEL"):
        cmd += ["--model", model]
    if effort := os.environ.get("CLAWBIO_EVAL_THINKING"):
        cmd += ["--effort", effort.lower()]
    return cmd


def _claude_cmd(prompt: str, clone: Path, permission_mode: PermissionMode = "dontAsk") -> list[str]:
    return [
        "claude", "-p", prompt,
        "--output-format", "stream-json", "--verbose",
        "--model", os.environ.get("CLAWBIO_EVAL_MODEL", "sonnet"),
        "--setting-sources", "project",
        "--append-system-prompt-file", str(clone / "AGENTS.md"),
        "--no-session-persistence",
        "--permission-mode", permission_mode,
        "--allowedTools", *ALLOWED_TOOLS,
        "--add-dir", *EXTRA_DIRS,
        "--settings", json.dumps(SETTINGS),
    ]
