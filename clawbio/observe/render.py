"""Text views of a snapshot: a tree for ``--plain`` and event lines for ``--follow``.

Detail levels (work package 4.7):

0  one line per run: status, label, elapsed, counts, then the steps' summaries
1  + skill and python nodes: name, version, status, duration
2  + tool nodes: name, version or container, exit code, duration, command
3  + every attribute, ISO timestamps, packages, links
"""

from __future__ import annotations

import json
from datetime import datetime, timezone, tzinfo
from typing import Any, Iterable

SYMBOLS = {"running": "▶", "ok": "✓", "error": "✗", "lost": "?"}
LEVELS = (0, 1, 2, 3)

# Kinds first shown at each level; anything not a tool is a "step" shown from level 1.
_TOOL_LEVEL = 2
_STEP_LEVEL = 1


def node_visible(node: dict, level: int) -> bool:
    return level >= (_TOOL_LEVEL if node.get("kind") == "tool" else _STEP_LEVEL)


def symbol(status: str) -> str:
    return SYMBOLS.get(status, "?")


def fmt_duration(seconds: float | None) -> str:
    if seconds is None:
        return "–"
    seconds = max(0.0, float(seconds))
    if seconds < 60:
        return f"{seconds:.1f} s"
    minutes, secs = divmod(int(round(seconds)), 60)
    if minutes < 60:
        return f"{minutes}m {secs:02d}s"
    hours, minutes = divmod(minutes, 60)
    return f"{hours}h {minutes:02d}m"


def fmt_iso(ts: float | None) -> str:
    """UTC ISO form (inspect-style detail)."""
    if ts is None:
        return "–"
    return datetime.fromtimestamp(ts, tz=timezone.utc).isoformat()


def fmt_local(ts: float | None, tz: tzinfo | None = None) -> str:
    """Wall-clock form, ``YYYY-MM-DD HH:MM:SS.mmm +HHMM``; local time unless ``tz`` is given."""
    if ts is None:
        return "–"
    moment = datetime.fromtimestamp(ts, tz=timezone.utc)
    moment = moment.astimezone(tz) if tz is not None else moment.astimezone()
    return moment.strftime("%Y-%m-%d %H:%M:%S.") + f"{moment.microsecond // 1000:03d} " + moment.strftime("%z")


NO_PACKAGES = "none (standard library only)"

# Raw attribute key -> label shown in the tree views. None hides a key that the row already
# shows (the name) or that only matters to a tracing backend. Unknown keys keep their raw name.
_LABELS: dict[str, str | None] = {
    "gen_ai.agent.id": None,
    "gen_ai.agent.version": "version",
    "openinference.span.kind": None,
    "input.mime_type": None,
    "tool.name": None,
    "clawbio.python.packages": None,  # rendered separately
    "clawbio.step": None,  # the step's name
    "clawbio.step.inputs": None,  # rendered as "in: ... -> out: ..."
    "clawbio.step.outputs": None,
    "clawbio.demo_pace_s": None,  # rendered as a demo-pace note
    "clawbio.step.loop_count": None,  # rendered as "×N" on the row
    "clawbio.step.auto": "detected automatically",
    "clawbio.caller": None,  # rendered as the run's prompt line
    "clawbio.caller.session_id": None,
    "code.function": "function",
    "code.lineno": "line",
    "clawbio.sandbox.enabled": "sandboxed",
    "clawbio.input.checksum": "input checksum",
    "clawbio.version": "clawbio version",
    "clawbio.tool.version": "tool version",
    "clawbio.tool.container": "container",
    "clawbio.tool.unfinished": "unfinished",
    "code.filepath": "script path",
    "process.runtime.name": "runtime",
    "process.runtime.version": "python version",
    "exit_code": "exit code",
    "error.type": "error type",
    "error": "error",
    "stderr": "stderr",
    "output.value": "output folder",
}
_PARAMETER_PREFIX = "clawbio.parameter."


REDACTED = "__REDACTED__"
WORKING = "working…"


def _io_list(value: Any) -> list[str] | None:
    """A JSON-encoded list of short strings (or a list), None when absent, ["hidden"] when redacted."""
    if value is None:
        return None
    if value == REDACTED:
        return ["hidden"]
    if isinstance(value, str):
        try:
            value = json.loads(value)
        except ValueError:
            return [value]
    if isinstance(value, list):
        return [str(v) for v in value]
    return [str(value)]


def step_io(node: dict) -> tuple[list[str] | None, list[str] | None]:
    """What a step got (``clawbio.step.inputs``) and gave (``clawbio.step.outputs``)."""
    attrs = node.get("attrs", {})
    return _io_list(attrs.get("clawbio.step.inputs")), _io_list(attrs.get("clawbio.step.outputs"))


def step_io_line(node: dict) -> str | None:
    """``in: a, b  →  out: c`` for a step that recorded either side; outputs read "working…" while it runs."""
    inputs, outputs = step_io(node)
    if inputs is None and outputs is None:
        return None
    if outputs is None and node.get("status") == "running":
        outputs = [WORKING]
    left = "in: " + (", ".join(inputs) if inputs else "–")
    right = "out: " + (", ".join(outputs) if outputs else "–")
    return f"{left}  →  {right}"


def demo_pace(node: dict) -> float | None:
    """Seconds a step was held open for the demo (``clawbio.demo_pace_s``), if any."""
    value = node.get("attrs", {}).get("clawbio.demo_pace_s")
    if isinstance(value, (int, float)) and not isinstance(value, bool) and value > 0:
        return float(value)
    return None


def demo_pace_note(node: dict, now: float | None = None) -> str | None:
    pace = demo_pace(node)
    if pace is None:
        return None
    duration = node_duration(node, now)
    real = max(0.0, duration - pace) if duration is not None else None
    return f"held open {fmt_duration(pace)} for the demo; real work took about {fmt_duration(real)}"


def friendly_attrs(node: dict) -> list[tuple[str, str]]:
    """Attributes as (label, text) pairs for the tree views, in the recorded order."""
    kind = node.get("kind")
    pairs: list[tuple[str, str]] = []
    for key, value in node.get("attrs", {}).items():
        if key == "input.value":
            label = "command" if kind == "tool" else "input"
        elif key == "output.value" and kind == "tool":
            label = "output"
        elif key.startswith(_PARAMETER_PREFIX):
            label = "parameter " + key[len(_PARAMETER_PREFIX):]
        elif key in _LABELS:
            label = _LABELS[key]
            if label is None:
                continue
        else:
            label = key
        if isinstance(value, bool):
            text = "yes" if value else "no"
        else:
            text = _scalar(value)
        pairs.append((label, text))
    return pairs


def _plural(n: int, word: str) -> str:
    return f"{n} {word}" if n == 1 else f"{n} {word}s"


def fmt_counts(counts: dict) -> str:
    parts = [
        _plural(int(counts.get("skills", 0)), "skill"),
        _plural(int(counts.get("scripts", 0)), "script"),
        _plural(int(counts.get("tools", 0)), "tool"),
    ]
    errors = int(counts.get("errors", 0))
    if errors:
        parts.append(_plural(errors, "error"))
    return ", ".join(parts)


def node_duration(node: dict, now: float | None) -> float | None:
    start = node.get("start")
    if start is None:
        return None
    end = node.get("end")
    if end is None:
        if now is None:
            return None
        return max(0.0, now - start)
    return end - start


def packages_of(node: dict) -> dict[str, str]:
    raw = node.get("attrs", {}).get("clawbio.python.packages")
    if isinstance(raw, str):
        try:
            raw = json.loads(raw)
        except ValueError:
            return {}
    if not isinstance(raw, dict):
        return {}
    return {str(k): str(v) for k, v in sorted(raw.items())}


def _run_line(run: dict) -> str:
    trace = str(run.get("trace_id", ""))
    return (
        f"{symbol(run.get('status', ''))} {run.get('label', trace)}  "
        f"{fmt_duration(run.get('duration_s'))}  {fmt_counts(run.get('counts', {}))}  [{trace[:8]}]"
    )


def _node_head(node: dict, now: float | None) -> str:
    kind = node.get("kind", "span")
    label = node.get("name", "")
    if node.get("version"):
        label = f"{label} {node['version']}"
    tail: list[str] = []
    status = node.get("status")
    attrs = node.get("attrs", {})
    if kind == "tool" and "exit_code" in attrs and status != "running":
        tail.append(f"exit {attrs['exit_code']}")
    duration = node_duration(node, now)
    if status == "running":
        tail.append(f"running {fmt_duration(duration)}")
    elif status == "lost":
        tail.append("lost")
    else:
        tail.append(fmt_duration(duration))
    pace = demo_pace(node)
    if pace is not None:
        tail.append(f"demo pace +{fmt_duration(pace)}")
    loops = loop_count(node)
    if loops is not None and not str(node.get("name", "")).rstrip().endswith(f"\u00d7{loops}"):
        tail.append(f"\u00d7{loops}")  # probe.py's automatic steps already carry "×N" in the label
    return f"{symbol(status)} {kind}  {label}  " + "  ".join(tail)


def loop_count(node: dict) -> int | None:
    """``clawbio.step.loop_count``: how many times an automatic step repeated (None when not recorded)."""
    raw = node.get("attrs", {}).get("clawbio.step.loop_count")
    if isinstance(raw, bool) or not isinstance(raw, (int, float)):
        try:
            raw = int(str(raw))
        except (TypeError, ValueError):
            return None
    return int(raw)


AGENT_NAMES = {"claude-code": "Claude Code"}


def agent_name(agent: str | None) -> str:
    return AGENT_NAMES.get(agent or "", agent or "an agent")


def prompt_line(run: dict) -> str | None:
    """``prompt: "…"  (via Claude Code)`` for a run an agent started, else None."""
    caller = run.get("caller")
    if not isinstance(caller, dict):
        return None
    who = agent_name(caller.get("agent"))
    prompt = caller.get("prompt")
    if not isinstance(prompt, str):
        return f"started by {who} (no prompt recorded)"
    if prompt == REDACTED:
        return f"prompt: hidden  (via {who})"
    return f'prompt: "{prompt}"  (via {who})'


def render_lines(snapshot: dict, level: int, *, tz: tzinfo | None = None) -> list[str]:
    """Render a snapshot (model 4.4) as indented text lines at the given level.

    Timestamps (level 3) are wall-clock local time, or ``tz`` when given.
    """
    if level not in LEVELS:
        raise ValueError(f"level must be 0-3, got {level!r}")
    runs = snapshot.get("runs", [])
    if not runs:
        return ["(no runs recorded yet)"]
    now = snapshot.get("generated_at")
    lines: list[str] = []
    for run in runs:
        lines.append(_run_line(run))
        asked = prompt_line(run)
        if asked:
            lines.append(f"  {asked}")
        if level == 3:
            lines.append(f"  trace {run.get('trace_id', '')}")
            lines.append(f"  start {fmt_local(run.get('start'), tz)}  end {fmt_local(run.get('end'), tz)}")
        nodes = run.get("nodes", [])
        if level == 0:
            for node in nodes:
                for line in node.get("summary", []):
                    lines.append(f"    {line}")
            continue
        depth_of: dict[str, int] = {}
        for node in nodes:
            parent = node.get("parent")
            depth = depth_of.get(parent, -1) + 1 if parent else 0
            if not node_visible(node, level):
                depth_of[node["id"]] = depth - 1  # children take its place
                continue
            depth_of[node["id"]] = depth
            indent = "  " * (depth + 1)
            lines.append(f"{indent}{_node_head(node, now)}")
            inner = indent + "    "
            for line in node.get("summary", []):
                lines.append(f"{inner}{line}")
            if level >= 2 and node.get("kind") == "tool":
                command = node.get("attrs", {}).get("input.value")
                if isinstance(command, str) and command:
                    lines.append(f"{inner}$ {command}")
            if level >= 2 and node.get("kind") == "step":
                io_line = step_io_line(node)
                if io_line:
                    lines.append(f"{inner}{io_line}")
            if level == 3:
                lines.extend(f"{inner}{extra}" for extra in _details(node, tz))
    return lines


def _details(node: dict, tz: tzinfo | None) -> Iterable[str]:
    yield f"start {fmt_local(node.get('start'), tz)}"
    if node.get("end") is not None:
        yield f"end {fmt_local(node.get('end'), tz)}"
    if node.get("pid") is not None or node.get("host"):
        yield f"process {node.get('host') or '?'} pid {node.get('pid') if node.get('pid') is not None else '?'}"
    if "clawbio.python.packages" in node.get("attrs", {}):
        packages = packages_of(node)
        yield "packages: " + (", ".join(f"{k} {v}" for k, v in packages.items()) if packages else NO_PACKAGES)
    for key, value in sorted(node.get("links", {}).items()):
        yield f"{key}: {value}"
    note = demo_pace_note(node)
    if note:
        yield f"demo pace: {note}"
    for label, text in friendly_attrs(node):
        yield f"{label}: {text}"


def _scalar(value: Any) -> str:
    if isinstance(value, str):
        return value
    return json.dumps(value, default=str, ensure_ascii=False)


# --- follow -------------------------------------------------------------------


def _clock(ts: float | None, tz: tzinfo | None) -> str:
    if ts is None:
        return "--:--:--"
    moment = datetime.fromtimestamp(ts, tz=timezone.utc)
    moment = moment.astimezone(tz) if tz is not None else moment.astimezone()
    return moment.strftime("%H:%M:%S")


def _label(node: dict) -> str:
    label = f"{node.get('kind', 'span')} {node.get('name', '')}"
    if node.get("version"):
        label += f" {node['version']}"
    return label


def _finish_phrase(node: dict, now: float | None) -> str:
    status = node.get("status")
    if status == "lost":
        return "lost"
    duration = fmt_duration(node_duration(node, now))
    attrs = node.get("attrs", {})
    if node.get("kind") == "tool" and "exit_code" in attrs:
        return f"exit {attrs['exit_code']} ({duration})"
    if status == "error":
        return f"finished with error ({duration})"
    return f"finished ({duration})"


def follow_events(before: dict, after: dict, *, tz: tzinfo | None = None) -> list[str]:
    """One line per new run, new node or status change between two snapshots.

    Lines are ordered by the time they describe; ``tz`` (default: local) sets the clock.
    """
    seen_runs = {r.get("trace_id") for r in before.get("runs", [])}
    seen_nodes = {n["id"]: n for r in before.get("runs", []) for n in r.get("nodes", [])}
    now = after.get("generated_at")
    events: list[tuple[float, int, str]] = []
    order = 0
    for run in after.get("runs", []):
        if run.get("trace_id") not in seen_runs:
            ts = run.get("start") if run.get("start") is not None else now
            events.append((ts if ts is not None else 0.0, order, f"{_clock(ts, tz)} ▶ run {run.get('label', '')} started"))
            order += 1
        for node in run.get("nodes", []):
            previous = seen_nodes.get(node["id"])
            status = node.get("status")
            if previous is not None and previous.get("status") == status:
                continue
            if status == "running":
                ts = node.get("start")
                line = f"{_clock(ts, tz)} {symbol(status)} {_label(node)} started"
            elif status == "lost":
                ts = now
                line = f"{_clock(ts, tz)} {symbol(status)} {_label(node)} lost"
            else:
                ts = node.get("end") if node.get("end") is not None else node.get("start")
                line = f"{_clock(ts, tz)} {symbol(status)} {_label(node)} {_finish_phrase(node, now)}"
            events.append((ts if ts is not None else 0.0, order, line))
            order += 1
    events.sort(key=lambda e: (e[0], e[1]))
    return [line for _, _, line in events]
