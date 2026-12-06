"""Data model for `clawbio observe`.

Two JSONL files feed it (work package 4.1): ``audit.jsonl`` holds one record per
*finished* span (written by ``clawbio.common.audit._JsonlExporter``) and
``audit.live.jsonl`` beside it holds one record per *started* span. ``TraceStore``
tails both, merges them by ``span_id`` and turns each trace into a "run" with a
tree of nodes (4.4) whose status follows table 4.5.

Everything here is standard library: the viewer must work on a machine that
only reads the log.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import socket
import time
from dataclasses import dataclass, field, replace
from datetime import datetime
from pathlib import Path
from typing import Any, Callable, Iterable

REDACTED = "__REDACTED__"
STATUSES = ("running", "ok", "error", "lost")
CALLED_SKILL = "clawbio.called_skill"
_SKILL_SCRIPT = re.compile(r"^skills/([^/]+)/[^/]+\.py$")
_PASTE_TAG = re.compile(r"</?pasted_content\b[^>]*>")
PROMPT_EVENT = "agent_prompt"  # written by clawbio/observe/claude_hook.py
CALLER_KEY = "clawbio.caller"
CALLER_SESSION_KEY = "clawbio.caller.session_id"


def live_path_for(audit_path: Path) -> Path:
    """``<stem>.live<suffix>`` beside the finished-span log (4.1)."""
    audit_path = Path(audit_path)
    return audit_path.with_name(f"{audit_path.stem}.live{audit_path.suffix}")


def default_audit_path() -> Path:
    """Same resolution as ``clawbio.common.audit``: env var, else ~/.clawbio/audit.jsonl."""
    return Path(os.environ.get("CLAWBIO_AUDIT_LOG") or Path.home() / ".clawbio" / "audit.jsonl")


def _pid_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True  # exists, owned by someone else
    except OSError:
        return False
    return True


def _parse_ts(value: Any) -> float | None:
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return float(value)
    if not isinstance(value, str) or not value:
        return None
    try:
        return datetime.fromisoformat(value.replace("Z", "+00:00")).timestamp()
    except ValueError:
        return None


def kind_from_name(name: str) -> str:
    if name == "skill_run":
        return "skill"
    if name.startswith("python "):
        return "python"
    if name.startswith("execute_tool "):
        return "tool"
    if name.startswith("step "):
        return "step"
    return "span"


# Keys that describe the record itself rather than the span; they never land in attrs.
_META_KEYS = frozenset({
    "timestamp", "event", "name", "trace_id", "span_id", "parent_span_id",
    "duration_ms", "status", "process.pid", "host.name",
})


@dataclass
class Node:
    """One span (or point-in-time event) as the views see it (4.4)."""

    id: str
    parent: str | None
    kind: str
    name: str
    status: str
    start: float | None
    end: float | None
    version: str | None = None
    summary: list[str] = field(default_factory=list)
    links: dict[str, str] = field(default_factory=dict)
    attrs: dict[str, Any] = field(default_factory=dict)
    pid: int | None = None
    host: str | None = None
    children: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "parent": self.parent,
            "kind": self.kind,
            "name": self.name,
            "status": self.status,
            "start": self.start,
            "end": self.end,
            "version": self.version,
            "summary": list(self.summary),
            "links": dict(self.links),
            "attrs": dict(self.attrs),
            "pid": self.pid,
            "host": self.host,
            "children": list(self.children),
        }


@dataclass
class _Span:
    """Merged raw state of one span_id, before status and tree are derived."""

    span_id: str
    trace_id: str
    name: str = ""
    parent: str | None = None
    start: float | None = None
    end: float | None = None
    finished: bool = False
    raw_status: str | None = None
    pid: int | None = None
    host: str | None = None
    attrs: dict[str, Any] = field(default_factory=dict)
    event: bool = False

    def state(self) -> tuple:
        return (
            self.name, self.parent, self.start, self.end, self.finished, self.raw_status,
            self.pid, self.host, tuple(sorted((k, repr(v)) for k, v in self.attrs.items())),
        )


class _Tail:
    """Incremental reader of one JSONL file, by byte offset."""

    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        self.offset = 0
        self.partial = b""

    def read(self) -> Iterable[dict]:
        try:
            size = self.path.stat().st_size
        except OSError:
            return
        if size < self.offset:  # truncated or rotated: start again
            self.offset = 0
            self.partial = b""
        if size == self.offset:
            return
        try:
            with self.path.open("rb") as fh:
                fh.seek(self.offset)
                chunk = fh.read()
        except OSError:
            return
        self.offset += len(chunk)
        data = self.partial + chunk
        lines = data.split(b"\n")
        self.partial = lines.pop()  # b"" when the chunk ended with a newline
        for line in lines:
            line = line.strip()
            if not line:
                continue
            try:
                record = json.loads(line.decode("utf-8"))
            except (UnicodeDecodeError, ValueError):
                continue
            if isinstance(record, dict):
                yield record


class TraceStore:
    """Tails ``audit.jsonl`` and ``audit.live.jsonl`` and builds snapshots.

    ``host`` and ``pid_alive`` are injectable so the "process no longer alive"
    rule is testable; ``cwd`` resolves a relative ``output.value``.
    """

    def __init__(
        self,
        audit_path: Path | None = None,
        *,
        host: str | None = None,
        pid_alive: Callable[[int], bool] | None = None,
        cwd: Path | None = None,
    ) -> None:
        self.audit_path = Path(audit_path) if audit_path else default_audit_path()
        self.live_path = live_path_for(self.audit_path)
        self._tails = (_Tail(self.live_path), _Tail(self.audit_path))
        self._host = host if host is not None else socket.gethostname()
        self._pid_alive = pid_alive or _pid_alive
        self._cwd = Path(cwd) if cwd is not None else Path.cwd()
        self._spans: dict[str, _Span] = {}
        # trace_id -> span ids in insertion order (a dict keeps order and dedupes)
        self._traces: dict[str, dict[str, None]] = {}
        self._output_cache: dict[str, tuple[list[str], dict[str, str]]] = {}
        # session id -> {record digest: (timestamp, prompt, agent)}: what the user asked the agent
        self._prompts: dict[str, dict[str, tuple[float, str, str]]] = {}

    # --- intake -------------------------------------------------------------

    def poll(self) -> bool:
        """Read new complete lines from both files; True when something changed."""
        changed = False
        for tail in self._tails:
            for record in tail.read():
                if self.feed(record):
                    changed = True
        return changed

    def feed(self, record: dict) -> bool:
        """Merge one record. Returns True when the stored state changed."""
        if not isinstance(record, dict):
            return False
        if record.get("event") == PROMPT_EVENT:
            return self._feed_prompt(record)
        span_id = record.get("span_id")
        if not isinstance(span_id, str) or not span_id:
            return self._feed_event(record)
        trace_id = record.get("trace_id")
        trace_id = trace_id if isinstance(trace_id, str) and trace_id else f"trace-of-{span_id}"
        span = self._spans.get(span_id)
        if span is None:
            span = _Span(span_id=span_id, trace_id=trace_id)
            before = None
        else:
            before = span.state()

        is_start = record.get("event") == "span_start"
        parent = record.get("parent_span_id")
        if isinstance(parent, str) and parent and (span.parent is None or not is_start):
            span.parent = parent
        name = record.get("name") if is_start else record.get("event")
        ts = _parse_ts(record.get("timestamp"))
        if is_start:
            if isinstance(name, str) and name and (not span.name or not span.finished):
                span.name = name
            if ts is not None and not span.finished:
                span.start = ts
            pid = record.get("process.pid")
            if isinstance(pid, int) and not isinstance(pid, bool):
                span.pid = pid
            host = record.get("host.name")
            if isinstance(host, str) and host:
                span.host = host
            for key, value in record.items():
                if key not in _META_KEYS and (key not in span.attrs or not span.finished):
                    span.attrs[key] = value
        else:
            if isinstance(name, str) and name:
                span.name = name
            span.finished = True
            status = record.get("status")
            span.raw_status = status if isinstance(status, str) else "UNSET"
            if ts is not None:
                span.start = ts
                duration = record.get("duration_ms")
                if isinstance(duration, (int, float)) and not isinstance(duration, bool):
                    span.end = ts + float(duration) / 1000.0
                else:
                    span.end = ts
            for key, value in record.items():
                if key not in _META_KEYS:
                    span.attrs[key] = value

        if before is not None and span.state() == before:
            return False
        self._spans[span_id] = span
        self._traces.setdefault(span.trace_id, {})[span_id] = None
        return True

    def _feed_prompt(self, record: dict) -> bool:
        """An ``agent_prompt`` line from the Claude Code hook: kept per session, never a run."""
        session = record.get("session_id")
        ts = _parse_ts(record.get("timestamp"))
        prompt = record.get("prompt")
        if not isinstance(session, str) or not session or ts is None or not isinstance(prompt, str):
            return False
        agent = record.get("agent")
        agent = agent if isinstance(agent, str) and agent else "claude-code"
        digest = hashlib.sha1(json.dumps(record, sort_keys=True, default=str).encode("utf-8")).hexdigest()
        prompts = self._prompts.setdefault(session, {})
        if digest in prompts:
            return False
        # records written before the hook dropped Claude Code's pasted-text tag still carry it
        prompts[digest] = (ts, _PASTE_TAG.sub("", prompt).strip(), agent)
        return True

    def _caller(self, nodes: list[Node], start: float | None) -> dict | None:
        """Who started the run and what they asked: the latest prompt of the caller's session
        recorded at or before the run start. None when no skill span names a caller."""
        for node in nodes:
            if node.kind != "skill":
                continue
            agent = node.attrs.get(CALLER_KEY)
            if not isinstance(agent, str) or not agent:
                continue
            session = node.attrs.get(CALLER_SESSION_KEY)
            session = session if isinstance(session, str) and session else None
            caller: dict[str, Any] = {"agent": agent, "session_id": session, "prompt": None, "prompt_at": None}
            candidates = [
                (ts, prompt) for ts, prompt, _agent in self._prompts.get(session or "", {}).values()
                if start is None or ts <= start
            ]
            if candidates:
                ts, prompt = max(candidates)
                caller["prompt"] = prompt
                caller["prompt_at"] = ts
            return caller
        return None

    def _feed_event(self, record: dict) -> bool:
        digest = hashlib.sha1(json.dumps(record, sort_keys=True, default=str).encode("utf-8")).hexdigest()
        span_id = f"event-{digest[:16]}"
        if span_id in self._spans:
            return False
        trace_id = record.get("trace_id")
        trace_id = trace_id if isinstance(trace_id, str) and trace_id else span_id
        ts = _parse_ts(record.get("timestamp"))
        name = record.get("event")
        parent = record.get("parent_span_id")
        span = _Span(
            span_id=span_id,
            trace_id=trace_id,
            name=name if isinstance(name, str) and name else "event",
            parent=parent if isinstance(parent, str) and parent else None,
            start=ts,
            end=ts,
            finished=True,
            raw_status="OK",
            attrs={k: v for k, v in record.items() if k not in _META_KEYS},
            event=True,
        )
        self._spans[span_id] = span
        self._traces.setdefault(trace_id, {})[span_id] = None
        return True

    # --- snapshot -----------------------------------------------------------

    def snapshot(self, limit: int = 50, trace: str | None = None, now: float | None = None) -> dict:
        """Snapshot JSON (4.4): newest runs first, nodes in tree order."""
        now = time.time() if now is None else float(now)
        runs = []
        for trace_id, span_ids in self._traces.items():
            if trace and not (trace_id == trace or trace_id.startswith(trace)):
                continue
            runs.append(self._build_run(trace_id, span_ids, now))
        runs.sort(key=lambda r: (-(r["start"] if r["start"] is not None else float("-inf")), r["trace_id"]))
        if limit is not None and limit >= 0:
            runs = runs[:limit]
        return {"generated_at": now, "runs": runs}

    def _build_run(self, trace_id: str, span_ids: Iterable[str], now: float) -> dict:
        spans = _without_code_object_steps({sid: self._spans[sid] for sid in span_ids})
        children: dict[str | None, list[_Span]] = {}
        for span in spans.values():
            parent = span.parent if span.parent in spans else None
            children.setdefault(parent, []).append(span)

        def sort_key(s: _Span):
            return (s.start if s.start is not None else float("inf"), s.span_id)

        for siblings in children.values():
            siblings.sort(key=sort_key)

        nodes: list[Node] = []
        order: list[tuple[_Span, str | None]] = [(s, None) for s in children.get(None, [])]
        stack = list(reversed(order))
        while stack:
            span, parent_id = stack.pop()
            node = self._node(span, parent_id, spans, now)
            kids = children.get(span.span_id, [])
            node.children = [k.span_id for k in kids]
            nodes.append(node)
            for kid in reversed(kids):
                stack.append((kid, span.span_id))

        statuses = [n.status for n in nodes]
        if "error" in statuses:
            run_status = "error"
        elif "running" in statuses:
            run_status = "running"
        elif "lost" in statuses:
            run_status = "lost"
        else:
            run_status = "ok"
        starts = [n.start for n in nodes if n.start is not None]
        start = min(starts) if starts else None
        ends = [n.end for n in nodes if n.end is not None]
        end = None if "running" in statuses or not ends else max(ends)
        if start is None:
            duration = None
        else:
            duration = round(((end if end is not None else now) - start), 3)
            if duration < 0:
                duration = 0.0
        skills = [n for n in nodes if n.kind == "skill"]
        if skills:
            label = " → ".join(n.name for n in skills)
        else:
            roots = [n for n in nodes if n.parent is None]
            label = " → ".join(n.name for n in roots) or trace_id
        called = [n.attrs[CALLED_SKILL] for n in nodes if n.kind == "python" and CALLED_SKILL in n.attrs]
        counts = {
            "skills": len(skills) + len(called),
            "scripts": sum(1 for n in nodes if n.kind == "python") - len(called),
            "tools": sum(1 for n in nodes if n.kind == "tool"),
            "errors": sum(1 for n in nodes if n.status == "error"),
        }
        return {
            "trace_id": trace_id,
            "label": label,
            "status": run_status,
            "start": start,
            "end": end,
            "duration_s": duration,
            "counts": counts,
            "called_skills": called,
            "caller": self._caller(nodes, start),
            "nodes": [n.to_dict() for n in nodes],
        }

    @staticmethod
    def _called_skill(span: _Span, parent_id: str | None, spans: dict[str, _Span]) -> str | None:
        """The skill folder of a ``skills/<folder>/<script>.py`` script that something other than
        ``clawbio run`` started (a pipeline skill running another skill). The run's own script sits
        directly under its skill_run span and is not a called skill."""
        parent = spans.get(parent_id) if parent_id else None
        if parent is None or kind_from_name(parent.name) == "skill":
            return None
        match = _SKILL_SCRIPT.match(str(span.attrs.get("code.filepath") or ""))
        return match.group(1) if match else None

    def _node(self, span: _Span, parent_id: str | None, spans: dict[str, _Span], now: float) -> Node:
        kind = "event" if span.event else kind_from_name(span.name)
        attrs = span.attrs
        if kind == "skill":
            name = str(attrs.get("gen_ai.agent.id") or span.name)
            version = attrs.get("gen_ai.agent.version")
        elif kind == "python":
            name = span.name[len("python "):].strip() or span.name
            version = attrs.get("process.runtime.version")
            called = self._called_skill(span, parent_id, spans)
            if called:  # another skill's script, started by this run's skill: say which skill
                attrs = {**attrs, CALLED_SKILL: called}
                name = called
        elif kind == "tool":
            name = str(attrs.get("tool.name") or span.name[len("execute_tool "):].strip() or span.name)
            version = attrs.get("clawbio.tool.version") or attrs.get("clawbio.tool.container")
        elif kind == "step":
            name = span.name[len("step "):].strip() or span.name
            version = None
        else:
            name = span.name
            version = None
        summary: list[str] = []
        links: dict[str, str] = {}
        if kind == "skill":
            summary, links = self._output_info(attrs.get("output.value"))
        return Node(
            id=span.span_id,
            parent=parent_id,
            kind=kind,
            name=name,
            status=self._status(span, spans),
            start=span.start,
            end=span.end if span.finished else None,
            version=str(version) if version is not None else None,
            summary=summary,
            links=links,
            attrs=dict(attrs),
            pid=span.pid,
            host=span.host,
        )

    def _status(self, span: _Span, spans: dict[str, _Span]) -> str:
        if span.finished:
            return "error" if span.raw_status == "ERROR" else "ok"
        seen = set()
        parent = span.parent
        while parent and parent in spans and parent not in seen:
            seen.add(parent)
            if spans[parent].finished:
                return "lost"
            parent = spans[parent].parent
        if span.pid is not None and span.host == self._host and not self._pid_alive(span.pid):
            return "lost"
        return "running"

    def _output_info(self, output: Any) -> tuple[list[str], dict[str, str]]:
        """Summary lines and links, only when the output folder exists locally."""
        if not isinstance(output, str) or not output or output == REDACTED:
            return [], {}
        folder = Path(output)
        if not folder.is_absolute():
            folder = self._cwd / folder
        try:
            if not folder.is_dir():
                return [], {}
            mtime = (folder / "result.json").stat().st_mtime if (folder / "result.json").exists() else 0.0
        except OSError:
            return [], {}
        key = f"{folder}:{mtime}"
        cached = self._output_cache.get(key)
        if cached is not None:
            return list(cached[0]), dict(cached[1])
        links: dict[str, str] = {}
        for label, candidates in (
            ("report", ("report.md", "report.html")),
            ("result", ("result.json",)),
            ("reproducibility", ("reproducibility",)),
        ):
            for candidate in candidates:
                path = folder / candidate
                if path.exists():
                    links[label] = str(path)
                    break
        summary = _summary_lines(folder / "result.json")
        self._output_cache[key] = (summary, links)
        return list(summary), dict(links)


def _is_code_object_step(span: _Span) -> bool:
    """A step named after a Python code object ("step Main <genexpr>", code.function "<lambda>"):
    written by an early version of the automatic-step probe, meaningless to a reader."""
    if span.event or kind_from_name(span.name) != "step":
        return False
    function = span.attrs.get("code.function")
    return "<" in span.name or (isinstance(function, str) and "<" in function)


def _without_code_object_steps(spans: dict[str, _Span]) -> dict[str, _Span]:
    """Drop code-object steps; their children move up to the nearest kept ancestor."""
    dropped = {sid for sid, span in spans.items() if _is_code_object_step(span)}
    if not dropped:
        return spans
    kept: dict[str, _Span] = {}
    for sid, span in spans.items():
        if sid in dropped:
            continue
        parent = span.parent
        seen: set[str] = set()
        while parent in dropped and parent not in seen:
            seen.add(parent)
            parent = spans[parent].parent
        kept[sid] = replace(span, parent=parent) if parent != span.parent else span
    return kept


def _summary_lines(result_json: Path) -> list[str]:
    try:
        payload = json.loads(result_json.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    if not isinstance(payload, dict):
        return []
    lines = payload.get("chat_summary_lines")
    if isinstance(lines, list) and all(isinstance(x, str) for x in lines):
        return [x for x in lines if x.strip()][:12]
    block = payload.get("summary")
    if isinstance(block, dict):
        out = []
        for key, value in block.items():
            if isinstance(value, (str, int, float, bool)) and not isinstance(key, bool):
                out.append(f"{str(key).replace('_', ' ')}: {value}")
            if len(out) == 6:
                break
        return out
    return []
