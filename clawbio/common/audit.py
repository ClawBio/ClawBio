"""Central audit log for ClawBio.

Aligns with OpenTelemetry GenAI semantic conventions (pre-stable):
  https://github.com/open-telemetry/semantic-conventions-genai
Re-verify the gen_ai.* attribute names once that repo tags a release.
Also emits OpenInference openinference.span.kind/tool.name, which is what
Phoenix classifies on.
"""

from __future__ import annotations

import json
import math
import os
import socket
import subprocess
import sys
import time
from contextlib import contextmanager
from contextvars import ContextVar
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING, List, Sequence

# The SDK is imported inside skill_run and tool_call: skills reach write()
# through report.py, and must not need opentelemetry installed to start.
if TYPE_CHECKING:
    from opentelemetry.sdk.trace import ReadableSpan
    from opentelemetry.sdk.trace.export import SpanExportResult

_DEFAULT_LOG = Path.home() / ".clawbio" / "audit.jsonl"
_REDACTED = "__REDACTED__"


def _resolve_log(log_path: Path | str | None) -> Path:
    """Explicit argument, else CLAWBIO_AUDIT_LOG, else ~/.clawbio/audit.jsonl.

    Read per call rather than at import: a skill calls skill_run without a
    path, so the environment is the only way to redirect the log.
    """
    return Path(log_path or os.environ.get("CLAWBIO_AUDIT_LOG") or _DEFAULT_LOG)


def live_log_path(log_path: Path | str | None = None) -> Path:
    """Where start records go: ``<stem>.live<suffix>`` beside the audit log.

    The audit log holds finished spans only, so a viewer needs this file to see
    a step that is still running.
    """
    log = _resolve_log(log_path)
    return log.with_name(f"{log.stem}.live{log.suffix}")


def _traces_url(endpoint: str) -> str:
    """OTel habit is to set the full signal URL, so accept it either way."""
    endpoint = endpoint.rstrip("/")
    return endpoint if endpoint.endswith("/v1/traces") else f"{endpoint}/v1/traces"


def _hide_either(value: str) -> str:
    """For text that can quote both sides, such as a failure message."""
    return _hide(_hide(value, "OPENINFERENCE_HIDE_INPUTS"), "OPENINFERENCE_HIDE_OUTPUTS")


def _hide(value: str, env_var: str) -> str:
    """OpenInference's masking flags, per its configuration spec.

    The marker is kept rather than the attribute dropped, so a reader can tell
    the value was hidden on purpose. Scoped to the input.value/output.value
    aliases the spec covers; clawbio.* and gen_ai.* keys are untouched.
    """
    if value and os.environ.get(env_var, "").strip().lower() == "true":
        return _REDACTED
    return value
_TRACER = ContextVar("clawbio.audit.tracer", default=None)
# Set while ClawBio runs a subprocess of its own (a version probe, a tool_call
# command), so the observe probe does not record it a second time.
_UNTRACED = ContextVar("clawbio.audit.untraced", default=False)


@contextmanager
def untraced():
    """Subprocesses started inside this block are not recorded by the observe probe."""
    token = _UNTRACED.set(True)
    try:
        yield
    finally:
        _UNTRACED.reset(token)


def is_untraced() -> bool:
    return _UNTRACED.get()


def _ns_to_iso(ns: int) -> str:
    return datetime.fromtimestamp(ns / 1e9, tz=timezone.utc).isoformat()


class _JsonlExporter:
    """Exports OTEL spans as JSONL to a local file.

    Duck-typed rather than subclassing SpanExporter, so the class can be
    defined without importing the SDK; SimpleSpanProcessor only calls
    export() and shutdown().
    """

    def __init__(self, log_path: Path) -> None:
        self._log_path = Path(log_path)

    def export(self, spans: Sequence[ReadableSpan]) -> SpanExportResult:
        from opentelemetry.sdk.trace.export import SpanExportResult

        self._log_path.parent.mkdir(parents=True, exist_ok=True)
        try:
            with self._log_path.open("a", encoding="utf-8") as f:
                for span in spans:
                    record = {
                        "timestamp": _ns_to_iso(span.start_time),
                        "event": span.name,
                        "trace_id": f"{span.context.trace_id:032x}",
                        "span_id": f"{span.context.span_id:016x}",
                        "duration_ms": round((span.end_time - span.start_time) / 1e6, 3),
                        "status": span.status.status_code.name,
                    }
                    if span.parent:
                        record["parent_span_id"] = f"{span.parent.span_id:016x}"
                    record.update(dict(span.attributes or {}))
                    f.write(json.dumps(record, default=str) + "\n")
        except OSError:
            pass
        return SpanExportResult.SUCCESS

    def shutdown(self) -> None:
        pass


class _StartRecorder:
    """Appends one record per started span to the live log.

    Duck-typed span processor, like _JsonlExporter: the finished record still
    comes from the exporter, so audit.jsonl keeps exactly one record per span.
    """

    def __init__(self, live_path: Path) -> None:
        self._live_path = Path(live_path)
        self._host = socket.gethostname()

    def on_start(self, span, parent_context=None) -> None:
        record = {
            "timestamp": _ns_to_iso(span.start_time),
            "event": "span_start",
            "name": span.name,
            "trace_id": f"{span.context.trace_id:032x}",
            "span_id": f"{span.context.span_id:016x}",
        }
        if span.parent:
            record["parent_span_id"] = f"{span.parent.span_id:016x}"
        record["process.pid"] = os.getpid()
        record["host.name"] = self._host
        record.update(dict(span.attributes or {}))
        try:
            self._live_path.parent.mkdir(parents=True, exist_ok=True)
            with self._live_path.open("a", encoding="utf-8") as f:
                f.write(json.dumps(record, default=str) + "\n")
        except OSError:
            pass

    def _on_ending(self, span) -> None:
        pass

    def on_end(self, span) -> None:
        pass

    def shutdown(self) -> None:
        pass

    def force_flush(self, timeout_millis: int = 30000) -> bool:
        return True


def _provider(log_path: Path | str | None = None):
    """The TracerProvider every ClawBio span goes through: start records to the
    live log, finished spans to the audit log, and optionally to OTLP."""
    from opentelemetry.sdk.resources import OTELResourceDetector, Resource
    from opentelemetry.sdk.trace import TracerProvider
    from opentelemetry.sdk.trace.export import BatchSpanProcessor, SimpleSpanProcessor
    from opentelemetry.sdk.trace.sampling import ALWAYS_ON

    # Fallbacks for a plain CLI run. A caller names its own project and service
    # through OTEL_RESOURCE_ATTRIBUTES / OTEL_SERVICE_NAME. Resource.create() lets
    # our values beat those, so the environment is merged back on top; only what
    # it actually sets, or service.name would become "unknown_service".
    # ALWAYS_ON: a caller's TRACEPARENT can say "not sampled", but the audit
    # record is kept for every run regardless of what the caller exports.
    provider = TracerProvider(sampler=ALWAYS_ON, resource=Resource.create({
        "service.name": "clawbio",
        # Phoenix groups traces by this; without it everything lands in "default".
        "openinference.project.name": "clawbio",
    }).merge(OTELResourceDetector().detect()))
    provider.add_span_processor(_StartRecorder(live_log_path(log_path)))
    provider.add_span_processor(SimpleSpanProcessor(_JsonlExporter(_resolve_log(log_path))))
    endpoint = os.environ.get("CLAWBIO_OTLP_ENDPOINT")
    if endpoint:
        # Opt-in, and deliberately not OTEL_EXPORTER_OTLP_ENDPOINT: an org-wide
        # setting would otherwise point spans carrying output paths at whatever
        # collector the org runs, which may not be on this machine.
        try:
            from opentelemetry.exporter.otlp.proto.http.trace_exporter import OTLPSpanExporter
        except ImportError:
            # Tracing is optional; the analysis it describes is not.
            print(
                "clawbio: CLAWBIO_OTLP_ENDPOINT is set but the exporter is not "
                "installed (pip install 'clawbio[otlp]'); spans stay in the "
                "local audit log only.",
                file=sys.stderr,
            )
        else:
            provider.add_span_processor(
                BatchSpanProcessor(
                    # Short timeout: a dead collector must not make shutdown() look
                    # like a hung analysis.
                    OTLPSpanExporter(endpoint=_traces_url(endpoint), timeout=5)
                )
            )
    return provider


def child_env(base: dict[str, str] | None = None) -> dict[str, str]:
    """A copy of ``base`` (default: os.environ) whose TRACEPARENT names the current span.

    Hand it to a subprocess so its spans join this trace. Outside a span the
    copy is returned unchanged.
    """
    env = dict(os.environ if base is None else base)
    from opentelemetry.trace import get_current_span

    if get_current_span().get_span_context().is_valid:
        from opentelemetry.trace.propagation.tracecontext import TraceContextTextMapPropagator

        carrier: dict[str, str] = {}
        TraceContextTextMapPropagator().inject(carrier)
        env["TRACEPARENT"] = carrier["traceparent"]
        if carrier.get("tracestate"):
            env["TRACESTATE"] = carrier["tracestate"]
    return env


def write(event: str, *, log_path: Path | str | None = None, **kwargs) -> None:
    """Write a simple point-in-time audit record as JSONL."""
    log_path = _resolve_log(log_path)
    entry = {"timestamp": datetime.now(timezone.utc).isoformat(), "event": event, **kwargs}
    try:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        with log_path.open("a", encoding="utf-8") as f:
            f.write(json.dumps(entry, default=str) + "\n")
    except OSError:
        pass


def _caller_attributes() -> dict[str, str]:
    """The agent that started this run, from what it puts in the environment.

    Claude Code sets CLAUDECODE=1 and CLAUDE_CODE_SESSION_ID for every command
    it runs; the session id lets `clawbio observe` match a run to its prompt.
    """
    if os.environ.get("CLAUDECODE") != "1":
        return {}
    attrs = {"clawbio.caller": "claude-code"}
    if session := os.environ.get("CLAUDE_CODE_SESSION_ID", "").strip():
        attrs["clawbio.caller.session_id"] = session
    return attrs


@contextmanager
def skill_run(
    skill: str,
    version: str,
    input_checksum: str = "",
    input_file: str = "",
    output_dir: str = "",
    log_path: Path | str | None = None,
    sandbox: bool = False,
    args: Sequence[str] = (),
):
    """Span for a skill invocation: a root, or a child of the caller's span
    from TRACEPARENT. Yields the span_id (16-char hex).

    ``sandbox`` records whether the skill ran under srt (``clawbio.sandbox.enabled``).

    PII warning: ``input_file``, ``output_dir``, and any future kwargs are written
    to ``~/.clawbio/audit.jsonl``, and, when ``CLAWBIO_OTLP_ENDPOINT`` is set, are
    also sent to that collector along with every child span. A local collector
    keeps them on this machine; a remote endpoint does not. Callers must scrub
    patient identifiers (VCF paths, sample IDs, free-text fields) before passing
    them here.

    OPENINFERENCE_HIDE_INPUTS / OPENINFERENCE_HIDE_OUTPUTS redact input.value
    and output.value, and either flag also redacts a failure's error text and
    captured stderr, both of which quote the command. That is every value these
    spans carry apart from the input checksum. Still not a substitute for
    scrubbing: a caller that puts an identifier in a skill name or an attrs
    key is outside their reach.
    """
    from opentelemetry.trace import StatusCode, get_current_span

    provider = _provider(log_path)
    tracer = provider.get_tracer(__name__)

    # An agent that launched us as a subprocess can only hand over its span
    # through the environment. An open span wins (full-profile nests skill_run in
    # skill_run); the propagator drops a malformed value, leaving a root span.
    parent = None
    if not get_current_span().get_span_context().is_valid and os.environ.get("TRACEPARENT"):
        from opentelemetry.trace.propagation.tracecontext import TraceContextTextMapPropagator

        parent = TraceContextTextMapPropagator().extract({
            "traceparent": os.environ["TRACEPARENT"],
            "tracestate": os.environ.get("TRACESTATE", ""),
        })

    token = _TRACER.set(tracer)
    try:
        # The SDK would otherwise record an exception event and overwrite the
        # status description, both carrying the raw text past the hide flags.
        # Identity is set at start, so the live start record already names the skill.
        with tracer.start_as_current_span(
            "skill_run", context=parent, record_exception=False, set_status_on_exception=False,
            attributes={
                "gen_ai.agent.id": skill,
                "gen_ai.agent.version": version,
                # Phoenix classifies on this key alone; without it: "unknown".
                "openinference.span.kind": "CHAIN",
                "clawbio.sandbox.enabled": sandbox,
                **_caller_attributes(),
            },
        ) as span:
            # Each omitted when empty. The checksum keeps a clawbio.* namespace
            # because no convention has an equivalent; the file and the output
            # dir are the viewers' Input and Output, one key each, so the
            # masking flags actually hide them.
            for key, value in (
                ("clawbio.input.checksum", input_checksum),
                ("input.value", _hide(input_file, "OPENINFERENCE_HIDE_INPUTS")),
                ("output.value", _hide(output_dir, "OPENINFERENCE_HIDE_OUTPUTS")),
            ):
                if value:
                    span.set_attribute(key, value)
            for key, value in parameter_attributes(args).items():
                # A value can be a path or a sample ID: an input, like the file.
                span.set_attribute(key, _hide(value, "OPENINFERENCE_HIDE_INPUTS"))
            try:
                yield f"{span.context.span_id:016x}"
                span.set_status(StatusCode.OK)
            except Exception as exc:
                # The text quotes the failing command, so an input flag hides it.
                span.set_attribute("error", _hide_either(str(exc)))
                span.set_status(StatusCode.ERROR, _hide_either(str(exc)))
                raise
    finally:
        _TRACER.reset(token)
        provider.shutdown()  # flush; a short run exits before the next batch tick


def parameter_attributes(args: Sequence[str]) -> dict[str, str]:
    """`--leiden-resolution 0.8 --no-figures` -> one clawbio.parameter.* key per flag."""
    attrs: dict[str, str] = {}
    i = 0
    while i < len(args):
        token = args[i]
        i += 1
        if not token.startswith("--"):
            continue
        name, eq, value = token[2:].partition("=")
        if not eq:
            if i < len(args) and not args[i].startswith("--"):
                value = args[i]
                i += 1
            else:
                value = "true"
        attrs[f"clawbio.parameter.{name.replace('-', '_')}"] = value
    return attrs


@contextmanager
def tool_call(
    name: str,
    *,
    cmd: List[str] | None = None,
    log_path: Path | str | None = None,
    **attrs,
):
    """Child span for a tool or CLI call.

    Span name: ``execute_tool {name}``
    Pass cmd to run a subprocess and capture its exit code automatically.

    PII warning: ``cmd`` tokens, captured ``stderr`` and ``**attrs`` are written
    to the audit log, and go to the OTLP collector too when the enclosing
    ``skill_run`` has ``CLAWBIO_OTLP_ENDPOINT`` set. OPENINFERENCE_HIDE_INPUTS
    redacts the command and the attrs; either hide flag redacts ``stderr``.
    The keys themselves are never hidden, so callers must still scrub file
    paths, sample IDs, and any patient-identifiable values before passing
    them here.
    """
    tracer = _TRACER.get()
    if tracer is None:
        yield None
        return
    from opentelemetry.trace import StatusCode

    with tracer.start_as_current_span(
        f"execute_tool {name}", record_exception=False, set_status_on_exception=False,
        attributes={"openinference.span.kind": "TOOL", "tool.name": name},
    ) as span:
        if cmd is not None:
            span.set_attribute(
                "input.value", _hide(" ".join(cmd), "OPENINFERENCE_HIDE_INPUTS")
            )
            from clawbio.common import tool_versions

            if cmd and (version := tool_versions.tool_version(cmd[0])):
                span.set_attribute("clawbio.tool.version", version)
            for k, v in attrs.items():
                # These are arguments to the command, so the input flag covers
                # them: without this they were the one value written raw.
                span.set_attribute(k, _hide(str(v), "OPENINFERENCE_HIDE_INPUTS"))
        elif attrs:
            # No subprocess, so no command to show: the arguments are the input.
            span.set_attribute("input.value", _hide(
                json.dumps(attrs, default=str), "OPENINFERENCE_HIDE_INPUTS"
            ))
            span.set_attribute("input.mime_type", "application/json")
        try:
            if cmd is not None:
                # This span already records the command; the probe must not add another.
                with untraced():
                    result = subprocess.run(cmd, capture_output=True, text=True)
                span.set_attribute("exit_code", result.returncode)
                span.set_attribute("output.value", _hide(
                    f"exit_code={result.returncode}", "OPENINFERENCE_HIDE_OUTPUTS"
                ))
                if result.returncode != 0:
                    span.set_attribute("error.type", "NonZeroExit")
                    # stderr quotes the arguments it was given as often as it
                    # reports a result, so either flag hides it.
                    span.set_attribute("stderr", _hide_either(result.stderr[:500]))
                    span.set_status(StatusCode.ERROR, f"exit {result.returncode}")
                    raise subprocess.CalledProcessError(result.returncode, cmd, result.stderr)
            yield f"{span.context.span_id:016x}"
            span.set_status(StatusCode.OK)
        except subprocess.CalledProcessError:
            raise
        except Exception as exc:
            span.set_attribute("error.type", type(exc).__name__)
            span.set_attribute("error", _hide_either(str(exc)))
            span.set_status(StatusCode.ERROR, _hide_either(str(exc)))
            raise


_MAX_DEMO_PACE = 30.0


def _demo_pace() -> float:
    """Seconds to hold each step open, from CLAWBIO_DEMO_PACE; 0 (off) unless a sensible number."""
    try:
        pace = float(os.environ.get("CLAWBIO_DEMO_PACE", "") or 0)
    except ValueError:
        return 0.0
    if not math.isfinite(pace) or pace <= 0:
        return 0.0
    return min(pace, _MAX_DEMO_PACE)


def _io_names(items) -> list[str]:
    """What a step read or wrote, as names: a path keeps only its last part.

    Reports are shared, so a step never records an absolute path; a plain
    description ("23 genotypes") is kept as written, unless it holds a "/".
    """
    if items is None:
        return []
    if isinstance(items, (str, os.PathLike)):
        items = [items]
    names = []
    for item in items:
        text = os.fspath(item) if isinstance(item, os.PathLike) else str(item)
        name = Path(text).name if ("/" in text or isinstance(item, os.PathLike)) else text
        name = name.replace("/", "")
        if name:
            names.append(name)
    return names


class _StepIO:
    """Handed out by ``step``, so a step can name what it produced once it knows."""

    def __init__(self, inputs=None, outputs=None):
        self.inputs = _io_names(inputs)
        self.outputs = _io_names(outputs)

    def input(self, *items) -> None:
        self.inputs += _io_names(list(items))

    def output(self, *items) -> None:
        self.outputs += _io_names(list(items))

    def attributes(self) -> dict[str, str]:
        attrs = {}
        if self.inputs:
            attrs["clawbio.step.inputs"] = _hide(json.dumps(self.inputs), "OPENINFERENCE_HIDE_INPUTS")
        if self.outputs:
            attrs["clawbio.step.outputs"] = _hide(json.dumps(self.outputs), "OPENINFERENCE_HIDE_OUTPUTS")
        return attrs

    def record(self, span) -> None:
        span.set_attributes(self.attributes())


@contextmanager
def step(label: str, *, inputs=None, outputs=None):
    """A named phase inside a skill, e.g. ``with step("Read genotypes"):``.

    Inside a traced run it is a ``step <label>`` span under the skill's script,
    so `clawbio observe` shows which phase is running and how long each took.
    Untraced it only runs its body.

    ``inputs`` and ``outputs`` say what the step reads and writes: files (only
    the name is recorded) or short descriptions such as "23 genotypes". Add more
    once they are known with ``with step(...) as s: ...; s.output("13 phenotypes")``.

    CLAWBIO_DEMO_PACE=<seconds> holds every step open that long after its work
    is done, so a fast skill can be followed live in a demo. Off by default; it
    never changes what the skill computes or writes.
    """
    pace = _demo_pace()
    io = _StepIO(inputs, outputs)
    tracer = _TRACER.get()
    if tracer is None:
        yield io
        if pace:
            time.sleep(pace)
        return
    from opentelemetry.trace import StatusCode

    with tracer.start_as_current_span(
        f"step {label}", record_exception=False, set_status_on_exception=False,
        # Given up front, inputs and outputs are in the start record, so the
        # live view shows what a running step reads.
        attributes={"openinference.span.kind": "CHAIN", "clawbio.step": label, **io.attributes()},
    ) as span:
        try:
            yield io
            io.record(span)
            if pace:
                span.set_attribute("clawbio.demo_pace_s", pace)
                time.sleep(pace)
            span.set_status(StatusCode.OK)
        except Exception as exc:
            io.record(span)
            span.set_attribute("error.type", type(exc).__name__)
            span.set_status(StatusCode.ERROR)
            raise
