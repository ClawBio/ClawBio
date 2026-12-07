"""Tests for clawbio.common.audit."""

import json
import stat
from pathlib import Path

import subprocess
import sys
import pytest
from hypothesis import given, strategies as st

from clawbio.common import audit
from clawbio.common.audit import write, skill_run, tool_call


def test_write_appends_jsonl_record(tmp_path):
    log = tmp_path / "audit.jsonl"
    write("user_event", skill="pharmgx", version="0.2.0", log_path=log)
    records = [json.loads(l) for l in log.read_text().splitlines()]
    assert len(records) == 1
    assert records[0]["event"] == "user_event"
    assert records[0]["skill"] == "pharmgx"
    assert "timestamp" in records[0]


def test_write_appends_multiple_records(tmp_path):
    log = tmp_path / "audit.jsonl"
    write("user_event", skill="pharmgx", log_path=log)
    write("user_event", skill="gwas-prs", log_path=log)
    records = [json.loads(l) for l in log.read_text().splitlines()]
    assert len(records) == 2
    assert records[1]["skill"] == "gwas-prs"


def test_write_creates_parent_dirs(tmp_path):
    log = tmp_path / "nested" / "deep" / "audit.jsonl"
    write("user_event", skill="pharmgx", log_path=log)
    assert log.exists()


def test_write_silently_ignores_oserror(tmp_path):
    log = tmp_path / "audit.jsonl"
    log.parent.chmod(stat.S_IREAD | stat.S_IEXEC)
    try:
        write("user_event", skill="pharmgx", log_path=log)
    finally:
        log.parent.chmod(stat.S_IRWXU)


def test_skill_run_writes_single_otel_span(tmp_path):
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", input_checksum="abc", log_path=log):
        pass
    records = [json.loads(l) for l in log.read_text().splitlines()]
    assert len(records) == 1
    assert records[0]["event"] == "skill_run"
    assert records[0]["status"] == "OK"


def test_skill_run_record_has_duration(tmp_path):
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", input_checksum="abc", log_path=log):
        pass
    record = json.loads(log.read_text().strip())
    assert "duration_ms" in record
    assert record["duration_ms"] >= 0


def test_skill_run_record_has_trace_and_span_ids(tmp_path):
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", input_checksum="abc", log_path=log) as span_id:
        pass
    record = json.loads(log.read_text().strip())
    assert len(record["span_id"]) == 16
    assert len(record["trace_id"]) == 32
    assert record["span_id"] == span_id


def test_skill_run_failed_sets_error_status(tmp_path):
    log = tmp_path / "audit.jsonl"
    with pytest.raises(ValueError):
        with skill_run("pharmgx", "0.2.0", input_checksum="abc", log_path=log):
            raise ValueError("boom")
    record = json.loads(log.read_text().strip())
    assert record["status"] == "ERROR"
    assert record["error"] == "boom"


def test_skill_run_record_has_required_attributes(tmp_path):
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        pass
    record = json.loads(log.read_text().strip())
    assert record["gen_ai.agent.id"] == "pharmgx"
    assert record["gen_ai.agent.version"] == "0.2.0"
    assert "timestamp" in record


def test_tool_call_follows_genai_spec(tmp_path):
    log = tmp_path / "audit.jsonl"
    with skill_run("gwas-lookup", "0.1.0", input_checksum="abc", log_path=log):
        with tool_call("opengwas_api", rsid="rs3798220", log_path=log):
            pass
    records = [json.loads(l) for l in log.read_text().splitlines()]
    skill = next(r for r in records if r["event"] == "skill_run")
    tool = next(r for r in records if r["event"] == "execute_tool opengwas_api")
    assert tool["trace_id"] == skill["trace_id"]
    assert tool["parent_span_id"] == skill["span_id"]
    assert "duration_ms" in tool


def test_tool_call_failed_sets_error_status(tmp_path):
    log = tmp_path / "audit.jsonl"
    with pytest.raises(RuntimeError):
        with skill_run("gwas-lookup", "0.1.0", input_checksum="abc", log_path=log):
            with tool_call("opengwas_api", log_path=log):
                raise RuntimeError("timeout")
    records = [json.loads(l) for l in log.read_text().splitlines()]
    tool = next(r for r in records if r["event"] == "execute_tool opengwas_api")
    assert tool["status"] == "ERROR"
    assert tool["error.type"] == "RuntimeError"


def test_tool_call_runs_subprocess_via_cmd(tmp_path):
    log = tmp_path / "audit.jsonl"
    with skill_run("seq-wrangler", "0.1.0", input_checksum="abc", log_path=log):
        with tool_call("echo", cmd=["echo", "hello"], log_path=log):
            pass
    records = [json.loads(l) for l in log.read_text().splitlines()]
    cli = next(r for r in records if r["event"] == "execute_tool echo")
    assert "duration_ms" in cli
    assert cli["exit_code"] == 0


def test_tool_call_captures_exit_code_on_failure(tmp_path):
    log = tmp_path / "audit.jsonl"
    with pytest.raises(Exception):
        with skill_run("seq-wrangler", "0.1.0", input_checksum="abc", log_path=log):
            with tool_call("false", cmd=["false"], log_path=log):
                pass
    records = [json.loads(l) for l in log.read_text().splitlines()]
    cli = next(r for r in records if r["event"] == "execute_tool false")
    assert cli["status"] == "ERROR"
    assert "exit_code" in cli


def test_otlp_exporter_is_opt_in(tmp_path, monkeypatch):
    """Off by default; CLAWBIO_OTLP_ENDPOINT constructs an OTLP exporter."""
    trace_exporter = pytest.importorskip(
        "opentelemetry.exporter.otlp.proto.http.trace_exporter", reason="needs the otlp extra (uv sync --extra otlp)"
    )
    from opentelemetry.sdk.trace.export import SpanExportResult

    endpoints = []

    class _Recorder:
        def __init__(self, endpoint=None, **kwargs):
            endpoints.append(endpoint)

        def export(self, spans):
            return SpanExportResult.SUCCESS

        def shutdown(self):
            pass

        def force_flush(self, timeout_millis=None):
            return True

    monkeypatch.setattr(trace_exporter, "OTLPSpanExporter", _Recorder)

    monkeypatch.delenv("CLAWBIO_OTLP_ENDPOINT", raising=False)
    with skill_run("pharmgx", "0.2.0", log_path=tmp_path / "a.jsonl"):
        pass
    assert endpoints == []

    monkeypatch.setenv("CLAWBIO_OTLP_ENDPOINT", "http://localhost:4318")
    with skill_run("pharmgx", "0.2.0", log_path=tmp_path / "b.jsonl"):
        pass
    assert endpoints == ["http://localhost:4318/v1/traces"]


def test_missing_otlp_extra_warns_and_keeps_the_analysis_running(tmp_path, monkeypatch, capsys):
    """Without clawbio[otlp], a set endpoint must cost the traces, not the run."""
    monkeypatch.setitem(sys.modules, "opentelemetry.exporter.otlp.proto.http.trace_exporter", None)
    monkeypatch.setenv("CLAWBIO_OTLP_ENDPOINT", "http://localhost:4318")
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        pass
    assert "clawbio[otlp]" in capsys.readouterr().err
    assert log.read_text().strip(), "local audit log should still be written"


def test_skill_run_records_provenance_attributes(tmp_path):
    """input_checksum, input_file and output_dir reach the log, as documented."""
    log = tmp_path / "audit.jsonl"
    with skill_run(
        "pharmgx",
        "0.2.0",
        input_checksum="abc123",
        input_file="demo_patient.txt",
        output_dir=str(tmp_path / "pharmgx_demo"),
        log_path=log,
    ):
        pass
    record = json.loads(log.read_text().strip())
    assert record["clawbio.input.checksum"] == "abc123"
    # The file and the output dir live in input.value / output.value: one key
    # each, so the masking flags cover them.
    assert record["input.value"] == "demo_patient.txt"
    assert record["output.value"] == str(tmp_path / "pharmgx_demo")
    assert "clawbio.input.file" not in record
    assert "clawbio.output.dir" not in record


def test_skill_run_omits_provenance_keys_when_not_given(tmp_path):
    """Callers that pass nothing keep the historical record shape."""
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        pass
    record = json.loads(log.read_text().strip())
    for key in ("clawbio.input.checksum", "input.value", "output.value"):
        assert key not in record
def test_span_kinds_are_set_for_trace_viewers(tmp_path):
    """Phoenix renders spans as "unknown" without openinference.span.kind."""
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        with tool_call("bcftools_view", log_path=log):
            pass
    records = [json.loads(line) for line in log.read_text().splitlines()]
    tool = next(r for r in records if r["event"] == "execute_tool bcftools_view")
    root = next(r for r in records if r["event"] == "skill_run")
    # A skill run is a fixed pipeline, OpenInference's CHAIN; AGENT means a
    # reasoning loop that chooses its own steps.
    assert root["openinference.span.kind"] == "CHAIN"
    assert tool["openinference.span.kind"] == "TOOL"
    assert tool["tool.name"] == "bcftools_view"


def test_input_output_values_alias_existing_attributes(tmp_path):
    """Phoenix fills its Input/Output panels from input.value / output.value.
    Both are aliases, so nothing new reaches the log or the collector."""
    log = tmp_path / "audit.jsonl"
    out = tmp_path / "pharmgx_demo"
    with skill_run(
        "pharmgx", "0.2.0", input_file="demo_patient.txt", output_dir=str(out), log_path=log
    ):
        with tool_call("bcftools_view", cmd=["echo", "hi"], log_path=log):
            pass
    records = [json.loads(line) for line in log.read_text().splitlines()]
    root = next(r for r in records if r["event"] == "skill_run")
    tool = next(r for r in records if r["event"] == "execute_tool bcftools_view")
    assert root["input.value"] == "demo_patient.txt"
    assert root["output.value"] == str(out)
    assert tool["input.value"] == "echo hi"
    assert tool["output.value"] == "exit_code=0"


def test_input_output_values_omitted_when_there_is_nothing_to_alias(tmp_path):
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        with tool_call("no_subprocess", log_path=log):
            pass
    for record in (json.loads(line) for line in log.read_text().splitlines()):
        assert "input.value" not in record
        assert "output.value" not in record


def test_openinference_hide_flags_redact_the_alias_values(tmp_path, monkeypatch):
    """OPENINFERENCE_HIDE_INPUTS/OUTPUTS replace input.value / output.value with
    the spec's __REDACTED__ marker. Scoped to the OpenInference attributes, as
    the spec defines them: the clawbio.* keys are a separate decision."""
    monkeypatch.setenv("OPENINFERENCE_HIDE_INPUTS", "true")
    monkeypatch.setenv("OPENINFERENCE_HIDE_OUTPUTS", "true")
    log = tmp_path / "audit.jsonl"
    with skill_run(
        "pharmgx", "0.2.0", input_file="demo_patient.txt",
        output_dir=str(tmp_path / "out"), log_path=log,
    ):
        with tool_call("bcftools_view", cmd=["echo", "hi"], log_path=log):
            pass
    records = [json.loads(line) for line in log.read_text().splitlines()]
    root = next(r for r in records if r["event"] == "skill_run")
    tool = next(r for r in records if r["event"] == "execute_tool bcftools_view")
    assert root["input.value"] == "__REDACTED__"
    assert root["output.value"] == "__REDACTED__"
    assert tool["input.value"] == "__REDACTED__"
    assert tool["output.value"] == "__REDACTED__"
    # Nothing else carries the command either.
    assert "gen_ai.tool.call.arguments" not in tool
    # Still recorded: the span exists, only the value is hidden.
    assert root["gen_ai.agent.id"] == "pharmgx"
    assert tool["exit_code"] == 0
    # Nothing else carries the path, so hiding it hides it.
    assert "clawbio.input.file" not in root


def test_failed_tool_call_does_not_leak_hidden_values(tmp_path, monkeypatch):
    """The error path carried the command back: stderr echoes what a tool was
    given, and CalledProcessError's text embeds the whole argv."""
    monkeypatch.setenv("OPENINFERENCE_HIDE_INPUTS", "true")
    log = tmp_path / "audit.jsonl"
    secret = "Doe_J_sample.vcf"
    with pytest.raises(subprocess.CalledProcessError):
        with skill_run("pharmgx", "0.2.0", log_path=log):
            with tool_call("reader", cmd=["cat", secret], log_path=log):
                pass
    assert secret not in log.read_text()


def test_failure_does_not_leak_through_otel_exception_recording(tmp_path, monkeypatch):
    """The SDK records an exception event and overwrites the status description
    with the raw exception text. Neither reaches the JSONL log, so both have to
    be read off the spans the exporter is handed."""
    captured = []

    class _Capture(audit._JsonlExporter):
        def export(self, spans):
            captured.extend(spans)
            return super().export(spans)

    monkeypatch.setattr(audit, "_JsonlExporter", _Capture)
    monkeypatch.setenv("OPENINFERENCE_HIDE_INPUTS", "true")
    secret = "Doe_J_sample.vcf"
    with pytest.raises(subprocess.CalledProcessError):
        with skill_run("pharmgx", "0.2.0", log_path=tmp_path / "audit.jsonl"):
            with tool_call("reader", cmd=["cat", secret], log_path=tmp_path / "audit.jsonl"):
                pass

    assert captured, "no spans captured"
    for span in captured:
        assert not span.events, f"{span.name} recorded {[e.name for e in span.events]}"
        assert secret not in (span.status.description or "")


def test_audit_log_path_comes_from_the_environment(tmp_path, monkeypatch):
    """A skill calls skill_run without a log_path, so the environment is the
    only way to point the log somewhere other than $HOME."""
    log = tmp_path / "from_env.jsonl"
    monkeypatch.setenv("CLAWBIO_AUDIT_LOG", str(log))
    with skill_run("fine-mapping", "0.3.0"):
        with tool_call("abf_fit"):
            pass
    events = [json.loads(line)["event"] for line in log.read_text().splitlines()]
    assert events == ["execute_tool abf_fit", "skill_run"]


def test_in_process_tool_call_reports_attrs_as_its_input(tmp_path):
    """A phase with no subprocess has no command to show, so its keyword
    arguments are the input. One key, not a copy in each form."""
    log = tmp_path / "audit.jsonl"
    with skill_run("fine-mapping", "0.3.0", log_path=log):
        with tool_call("susie_fit", n_variants=200, max_signals=10, log_path=log):
            pass
    tool = next(json.loads(l) for l in log.read_text().splitlines()
                if json.loads(l)["event"] == "execute_tool susie_fit")
    assert json.loads(tool["input.value"]) == {"n_variants": 200, "max_signals": 10}
    assert tool["input.mime_type"] == "application/json"
    assert "n_variants" not in tool


def test_hide_inputs_redacts_attrs_passed_alongside_cmd(tmp_path, monkeypatch):
    """With a cmd, every **attrs kwarg was written raw past both hide flags,
    so `tool_call("vep", cmd=[...], input_vcf=path)` shipped the path."""
    monkeypatch.setenv("OPENINFERENCE_HIDE_INPUTS", "true")
    log = tmp_path / "audit.jsonl"
    secret = "Doe_J_sample.vcf"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        with tool_call("vep", cmd=["echo", "hi"], input_vcf=secret, log_path=log):
            pass
    tool = next(json.loads(l) for l in log.read_text().splitlines()
                if json.loads(l)["event"] == "execute_tool vep")
    assert tool["input_vcf"] == "__REDACTED__"


def test_otlp_endpoint_may_be_given_with_or_without_the_signal_path(tmp_path, monkeypatch):
    """OTel habit is to set the full /v1/traces URL; appending it again 404s."""
    trace_exporter = pytest.importorskip(
        "opentelemetry.exporter.otlp.proto.http.trace_exporter", reason="needs the otlp extra (uv sync --extra otlp)"
    )
    from opentelemetry.sdk.trace.export import SpanExportResult

    endpoints = []

    class _Recorder:
        def __init__(self, endpoint=None, **kwargs):
            endpoints.append(endpoint)

        def export(self, spans):
            return SpanExportResult.SUCCESS

        def shutdown(self):
            pass

        def force_flush(self, timeout_millis=None):
            return True

    monkeypatch.setattr(trace_exporter, "OTLPSpanExporter", _Recorder)
    for value in ("http://localhost:4318", "http://localhost:4318/v1/traces/"):
        monkeypatch.setenv("CLAWBIO_OTLP_ENDPOINT", value)
        with skill_run("pharmgx", "0.2.0", log_path=tmp_path / "a.jsonl"):
            pass
    assert endpoints == ["http://localhost:4318/v1/traces"] * 2


@pytest.fixture
def exported(monkeypatch):
    """Spans as the exporter saw them; the JSONL record leaves out the resource."""
    spans = []

    class _Recorder(audit._JsonlExporter):
        def export(self, batch):
            spans.extend(batch)
            return super().export(batch)

    monkeypatch.setattr(audit, "_JsonlExporter", _Recorder)
    monkeypatch.delenv("OTEL_RESOURCE_ATTRIBUTES", raising=False)
    monkeypatch.delenv("OTEL_SERVICE_NAME", raising=False)
    return spans


def test_resource_defaults_to_clawbio_when_nobody_names_it(tmp_path, exported):
    with skill_run("pharmgx", "0.2.0", log_path=tmp_path / "a.jsonl"):
        pass
    attrs = exported[0].resource.attributes
    assert attrs["service.name"] == "clawbio"
    assert attrs["openinference.project.name"] == "clawbio"


def test_caller_names_the_project_and_service(tmp_path, exported, monkeypatch):
    # An agent that runs clawbio files its spans under its own project; the
    # standard OTel variables are how a parent process says so.
    monkeypatch.setenv("OTEL_RESOURCE_ATTRIBUTES", "openinference.project.name=hermes-agent,deployment=mini")
    monkeypatch.setenv("OTEL_SERVICE_NAME", "hermes")
    with skill_run("pharmgx", "0.2.0", log_path=tmp_path / "a.jsonl"):
        pass
    attrs = exported[0].resource.attributes
    assert attrs["openinference.project.name"] == "hermes-agent"
    assert attrs["service.name"] == "hermes"
    assert attrs["deployment"] == "mini"


def test_spans_name_the_emitting_module_as_their_scope(tmp_path, exported):
    # The scope says which library emitted a span, whoever owns the project.
    with skill_run("pharmgx", "0.2.0", log_path=tmp_path / "a.jsonl"):
        with tool_call("fetch"):
            pass
    assert {s.instrumentation_scope.name for s in exported} == {"clawbio.common.audit"}



@pytest.mark.parametrize("env, project, service", [
    ({"OTEL_RESOURCE_ATTRIBUTES": "openinference.project.name=hermes-agent"}, "hermes-agent", "clawbio"),
    ({"OTEL_SERVICE_NAME": "hermes"}, "clawbio", "hermes"),
])
def test_environment_overrides_only_what_it_sets(tmp_path, exported, monkeypatch, env, project, service):
    # Setting one variable must leave the other field at clawbio's fallback,
    # never "unknown_service".
    for var, value in env.items():
        monkeypatch.setenv(var, value)
    with skill_run("pharmgx", "0.2.0", log_path=tmp_path / "a.jsonl"):
        pass
    attrs = exported[0].resource.attributes
    assert attrs["openinference.project.name"] == project
    assert attrs["service.name"] == service


_PARENT_TRACE = "4bf92f3577b34da6a3ce929d0e0e4736"
_PARENT_SPAN = "00f067aa0ba902b7"


def test_a_nested_skill_run_stays_under_its_outer_run_despite_traceparent(tmp_path, monkeypatch):
    # full-profile calls run_skill once per skill inside its own skill_run.
    monkeypatch.setenv("TRACEPARENT", f"00-{_PARENT_TRACE}-{_PARENT_SPAN}-01")
    log = tmp_path / "audit.jsonl"
    with skill_run("full-profile", "0.1.0", log_path=log) as outer:
        with skill_run("pharmgx", "0.2.0", log_path=log):
            pass
    inner, profile = (json.loads(line) for line in log.read_text().splitlines())
    assert inner["parent_span_id"] == outer
    assert profile["parent_span_id"] == _PARENT_SPAN


_UNSAMPLED = "00-00000000000000000000000000000001-0000000000000001-00"


@pytest.mark.parametrize("value, parent", [
    # An agent that runs clawbio as a subprocess can only pass its span this way.
    (f"00-{_PARENT_TRACE}-{_PARENT_SPAN}-01", (_PARENT_TRACE, _PARENT_SPAN)),
    ("", None),
    ("not-a-traceparent", None),
    (f"00-{'0' * 32}-{_PARENT_SPAN}-01", None),  # all-zero trace id is invalid
    (f"00-{_PARENT_TRACE}-{_PARENT_SPAN}", None),  # flags missing
    (f"ff-{_PARENT_TRACE}-{_PARENT_SPAN}-01", None),  # version ff is forbidden
    # Unsampled still nests, and ALWAYS_ON keeps the audit record.
    (_UNSAMPLED, ("00000000000000000000000000000001", "0000000000000001")),
])
def test_a_traceparent_gives_a_root_or_the_named_parent(tmp_path, monkeypatch, value, parent):
    # The value is set by whatever launched us; a bad one must not break the
    # run, and must not produce a parent that the header did not name.
    monkeypatch.setenv("TRACEPARENT", value)
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        pass
    record = json.loads(log.read_text().strip())
    assert record["status"] == "OK"
    if parent:
        assert (record["trace_id"], record["parent_span_id"]) == parent
    else:
        assert "parent_span_id" not in record


def test_skill_run_records_each_flag_as_a_parameter(tmp_path):
    """Phoenix showed a run's input and output but not the flags that shaped it
    (scrna --leiden-resolution 0.8 looked the same as the default). One attribute
    per flag, so a trace viewer can filter on it."""
    log = tmp_path / "audit.jsonl"
    args = ["--leiden-resolution", "0.8", "--max-mt-pct=15", "--no-figures"]
    with skill_run("scrna", "0.1.0", args=args, log_path=log):
        pass
    record = json.loads(log.read_text().strip())
    assert record["clawbio.parameter.leiden_resolution"] == "0.8"
    assert record["clawbio.parameter.max_mt_pct"] == "15"
    assert record["clawbio.parameter.no_figures"] == "true"


def test_hide_inputs_redacts_parameter_values(tmp_path, monkeypatch):
    """A flag value can be a path or a sample ID, so it is an input like the file."""
    monkeypatch.setenv("OPENINFERENCE_HIDE_INPUTS", "true")
    log = tmp_path / "audit.jsonl"
    with skill_run("equity", "0.1.0", args=["--pop-map", "/home/ana/pops.csv"], log_path=log):
        pass
    record = json.loads(log.read_text().strip())
    assert record["clawbio.parameter.pop_map"] == "__REDACTED__"


_FLAG = st.from_regex(r"--[a-z][a-z0-9-]{0,12}", fullmatch=True)
_VALUE = st.from_regex(r"[A-Za-z0-9./_]{1,10}|-[0-9]{1,3}", fullmatch=True)


@given(st.dictionaries(_FLAG, st.one_of(st.none(), _VALUE), max_size=6))
def test_every_flag_given_comes_back_with_its_value(flags):
    """Parsing property: no flag is dropped and no value moves to another flag,
    whether the value follows as its own token, after `=`, or is absent."""
    args: list[str] = []
    for i, (flag, value) in enumerate(flags.items()):
        if value is None:
            args.append(flag)
        elif i % 2:
            args.append(f"{flag}={value}")
        else:
            args += [flag, value]
    expected = {
        f"clawbio.parameter.{flag[2:].replace('-', '_')}": "true" if value is None else value
        for flag, value in flags.items()
    }
    assert audit.parameter_attributes(args) == expected


# Live start records, trace hand-off and untraced guard (clawbio observe) ------


def _lines(path):
    return [json.loads(l) for l in path.read_text().splitlines()] if path.exists() else []


def test_live_log_sits_beside_the_audit_log(tmp_path, monkeypatch):
    assert audit.live_log_path(tmp_path / "audit.jsonl") == tmp_path / "audit.live.jsonl"
    monkeypatch.setenv("CLAWBIO_AUDIT_LOG", str(tmp_path / "x" / "runs.log"))
    assert audit.live_log_path() == tmp_path / "x" / "runs.live.log"


def test_start_record_is_written_while_the_skill_is_still_running(tmp_path):
    log = tmp_path / "audit.jsonl"
    live = audit.live_log_path(log)
    with skill_run("pharmgx", "0.2.0", log_path=log) as span_id:
        starts = _lines(live)
        assert not log.exists() or _lines(log) == []
    assert len(starts) == 1
    start = starts[0]
    assert start["event"] == "span_start"
    assert start["name"] == "skill_run"
    assert start["span_id"] == span_id
    assert len(start["trace_id"]) == 32
    assert start["gen_ai.agent.id"] == "pharmgx"
    assert start["process.pid"] > 0
    assert start["host.name"]


def test_finished_log_keeps_one_record_per_span(tmp_path):
    log = tmp_path / "audit.jsonl"
    with skill_run("seq-wrangler", "0.1.0", log_path=log):
        with tool_call("echo", cmd=["echo", "hi"], log_path=log):
            pass
    finished = _lines(log)
    starts = _lines(audit.live_log_path(log))
    assert sorted(r["event"] for r in finished) == ["execute_tool echo", "skill_run"]
    assert {r["span_id"] for r in finished} == {r["span_id"] for r in starts}
    tool_start = next(r for r in starts if r["name"] == "execute_tool echo")
    skill = next(r for r in finished if r["event"] == "skill_run")
    assert tool_start["parent_span_id"] == skill["span_id"]


def test_child_env_hands_the_current_span_to_a_subprocess(tmp_path):
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log) as span_id:
        env = audit.child_env({"A": "1"})
    trace_id = _lines(log)[0]["trace_id"]
    assert env["A"] == "1"
    assert env["TRACEPARENT"].startswith(f"00-{trace_id}-{span_id}-")


def test_child_env_outside_a_span_is_a_plain_copy(monkeypatch):
    monkeypatch.setenv("CLAWBIO_SOME_VAR", "x")
    monkeypatch.delenv("TRACEPARENT", raising=False)
    env = audit.child_env()
    assert env["CLAWBIO_SOME_VAR"] == "x"
    assert "TRACEPARENT" not in env
    base = {"B": "2"}
    assert audit.child_env(base) == base
    assert audit.child_env(base) is not base


def test_tool_call_records_the_tool_version(tmp_path, monkeypatch):
    from clawbio.common import tool_versions

    monkeypatch.setattr(tool_versions, "tool_version", lambda exe: "echo 9.9" if exe == "echo" else None)
    log = tmp_path / "audit.jsonl"
    with skill_run("seq-wrangler", "0.1.0", log_path=log):
        with tool_call("echo", cmd=["echo", "hi"], log_path=log):
            pass
    tool = next(r for r in _lines(log) if r["event"] == "execute_tool echo")
    assert tool["clawbio.tool.version"] == "echo 9.9"


def test_tool_call_runs_its_subprocess_untraced(tmp_path, monkeypatch):
    seen = []
    real_run = subprocess.run

    def run(*args, **kwargs):
        seen.append(audit.is_untraced())
        return real_run(*args, **kwargs)

    monkeypatch.setattr(audit.subprocess, "run", run)
    log = tmp_path / "audit.jsonl"
    with skill_run("seq-wrangler", "0.1.0", log_path=log):
        with tool_call("echo", cmd=["echo", "hi"], log_path=log):
            pass
    assert seen and all(seen)


def test_untraced_is_true_only_inside_the_guard():
    assert not audit.is_untraced()
    with audit.untraced():
        assert audit.is_untraced()
        with audit.untraced():
            assert audit.is_untraced()
        assert audit.is_untraced()
    assert not audit.is_untraced()


# Named phases inside a skill, and the demo pace (clawbio observe) -----------


def test_step_without_a_trace_just_runs_its_body(monkeypatch):
    monkeypatch.delenv("CLAWBIO_DEMO_PACE", raising=False)
    ran = []
    with audit.step("Read genotypes"):
        ran.append(1)
    assert ran == [1]


def test_step_is_a_child_span_of_the_skill(tmp_path, monkeypatch):
    monkeypatch.delenv("CLAWBIO_DEMO_PACE", raising=False)
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        with audit.step("Read genotypes"):
            pass
    records = _lines(log)
    skill = next(r for r in records if r["event"] == "skill_run")
    step = next(r for r in records if r["event"] == "step Read genotypes")
    assert step["parent_span_id"] == skill["span_id"]
    assert step["status"] == "OK"
    assert any(r["name"] == "step Read genotypes" for r in _lines(audit.live_log_path(log)))


def test_a_failing_step_is_marked_and_the_error_still_raised(tmp_path, monkeypatch):
    monkeypatch.delenv("CLAWBIO_DEMO_PACE", raising=False)
    log = tmp_path / "audit.jsonl"
    with pytest.raises(KeyError):
        with skill_run("pharmgx", "0.2.0", log_path=log):
            with audit.step("Call star alleles"):
                raise KeyError("CYP2D6")
    step = next(r for r in _lines(log) if r["event"] == "step Call star alleles")
    assert step["status"] == "ERROR"
    assert step["error.type"] == "KeyError"


@pytest.mark.parametrize("traced", [True, False])
def test_demo_pace_holds_each_step_open(tmp_path, monkeypatch, traced):
    slept = []
    monkeypatch.setattr(audit.time, "sleep", slept.append)
    monkeypatch.setenv("CLAWBIO_DEMO_PACE", "2.5")
    if traced:
        with skill_run("pharmgx", "0.2.0", log_path=tmp_path / "audit.jsonl"):
            with audit.step("Write report"):
                pass
    else:
        with audit.step("Write report"):
            pass
    assert slept == [2.5]


@pytest.mark.parametrize("value", ["", "0", "-3", "abc", "nan", "inf"])
def test_demo_pace_is_off_unless_a_sensible_number_is_given(monkeypatch, value):
    slept = []
    monkeypatch.setattr(audit.time, "sleep", slept.append)
    monkeypatch.setenv("CLAWBIO_DEMO_PACE", value)
    with audit.step("Write report"):
        pass
    assert slept == []


def test_demo_pace_is_capped(monkeypatch):
    slept = []
    monkeypatch.setattr(audit.time, "sleep", slept.append)
    monkeypatch.setenv("CLAWBIO_DEMO_PACE", "600")
    with audit.step("Write report"):
        pass
    assert slept == [audit._MAX_DEMO_PACE]


# What a step reads and writes ---------------------------------------------


def _step_record(log, label):
    return next(r for r in _lines(log) if r["event"] == f"step {label}")


def test_step_records_its_inputs_and_outputs_by_name_only(tmp_path, monkeypatch):
    monkeypatch.delenv("CLAWBIO_DEMO_PACE", raising=False)
    log = tmp_path / "audit.jsonl"
    genotypes = tmp_path / "data" / "demo_patient.txt"
    out = tmp_path / "out" / "pgx"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        with audit.step("Write reports", inputs=[genotypes, "23 genotypes"],
                        outputs=[out / "report.md", out / "figures"]):
            pass
    rec = _step_record(log, "Write reports")
    assert json.loads(rec["clawbio.step.inputs"]) == ["demo_patient.txt", "23 genotypes"]
    assert json.loads(rec["clawbio.step.outputs"]) == ["report.md", "figures"]
    assert str(tmp_path) not in json.dumps(rec)


def test_a_step_can_name_what_it_produced_after_the_work(tmp_path, monkeypatch):
    monkeypatch.delenv("CLAWBIO_DEMO_PACE", raising=False)
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        with audit.step("Call diplotypes", inputs="23 genotypes") as s:
            s.output("13 gene phenotypes")
            s.input("CPIC allele tables")
    rec = _step_record(log, "Call diplotypes")
    assert json.loads(rec["clawbio.step.inputs"]) == ["23 genotypes", "CPIC allele tables"]
    assert json.loads(rec["clawbio.step.outputs"]) == ["13 gene phenotypes"]


def test_a_step_without_inputs_or_outputs_records_neither(tmp_path, monkeypatch):
    monkeypatch.delenv("CLAWBIO_DEMO_PACE", raising=False)
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        with audit.step("Read genotypes"):
            pass
    rec = _step_record(log, "Read genotypes")
    assert "clawbio.step.inputs" not in rec and "clawbio.step.outputs" not in rec


def test_step_io_is_accepted_and_ignored_without_a_trace(monkeypatch):
    monkeypatch.delenv("CLAWBIO_DEMO_PACE", raising=False)
    with audit.step("Write report", inputs=["a.txt"], outputs="report.md") as s:
        s.output("report.md")
        s.input("x")


def test_step_io_respects_openinference_hide(tmp_path, monkeypatch):
    monkeypatch.delenv("CLAWBIO_DEMO_PACE", raising=False)
    monkeypatch.setenv("OPENINFERENCE_HIDE_INPUTS", "true")
    monkeypatch.setenv("OPENINFERENCE_HIDE_OUTPUTS", "true")
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        with audit.step("Read genotypes", inputs="patient_042.txt", outputs="23 genotypes"):
            pass
    rec = _step_record(log, "Read genotypes")
    assert "patient_042" not in json.dumps(rec)
    assert "23 genotypes" not in json.dumps(rec)


@given(st.lists(st.text(alphabet="ab/._ -", max_size=12), max_size=4))
def test_step_io_names_never_carry_a_directory(names):
    assert all("/" not in n for n in audit._io_names(names))


def test_step_inputs_are_in_the_start_record(tmp_path, monkeypatch):
    monkeypatch.delenv("CLAWBIO_DEMO_PACE", raising=False)
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        with audit.step("Read genotypes", inputs="demo_patient.txt"):
            pass
    start = next(r for r in _lines(audit.live_log_path(log)) if r["name"] == "step Read genotypes")
    assert "demo_patient.txt" in json.dumps(start)


# Which agent started the run ------------------------------------------------


def test_skill_run_records_a_claude_code_caller_and_session(tmp_path, monkeypatch):
    monkeypatch.setenv("CLAUDECODE", "1")
    monkeypatch.setenv("CLAUDE_CODE_SESSION_ID", "869110db-979c-4b6e-a860-da3205ad6aa8")
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        pass
    rec = next(r for r in _lines(log) if r["event"] == "skill_run")
    assert rec["clawbio.caller"] == "claude-code"
    assert rec["clawbio.caller.session_id"] == "869110db-979c-4b6e-a860-da3205ad6aa8"
    start = next(r for r in _lines(audit.live_log_path(log)) if r["name"] == "skill_run")
    assert start["clawbio.caller"] == "claude-code"


def test_skill_run_without_an_agent_records_no_caller(tmp_path, monkeypatch):
    monkeypatch.delenv("CLAUDECODE", raising=False)
    monkeypatch.delenv("CLAUDE_CODE_SESSION_ID", raising=False)
    log = tmp_path / "audit.jsonl"
    with skill_run("pharmgx", "0.2.0", log_path=log):
        pass
    rec = next(r for r in _lines(log) if r["event"] == "skill_run")
    assert "clawbio.caller" not in rec and "clawbio.caller.session_id" not in rec
