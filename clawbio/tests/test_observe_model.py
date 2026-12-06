"""TraceStore: merges start (audit.live.jsonl) and finished (audit.jsonl) records
into one snapshot per trace, following the work-package status rules (4.5).

All inputs are hand-written fixture records; nothing here needs opentelemetry.
"""

from __future__ import annotations

import json
from datetime import datetime, timedelta, timezone
from pathlib import Path

import pytest
from hypothesis import given, settings, strategies as st

from clawbio.observe.model import TraceStore, live_path_for

TRACE = "a" * 32
BASE = datetime(2026, 12, 5, 12, 0, 0, tzinfo=timezone.utc)
BASE_TS = BASE.timestamp()
NOW = BASE_TS + 100.0


def _iso(offset: float = 0.0) -> str:
    return (BASE + timedelta(seconds=offset)).isoformat()


def start_rec(name, span_id, *, parent=None, trace=TRACE, offset=0.0, pid=4242, host="laptop", **attrs):
    rec = {
        "timestamp": _iso(offset),
        "event": "span_start",
        "name": name,
        "trace_id": trace,
        "span_id": span_id,
        "process.pid": pid,
        "host.name": host,
    }
    if parent:
        rec["parent_span_id"] = parent
    rec.update(attrs)
    return rec


def end_rec(name, span_id, *, parent=None, trace=TRACE, offset=0.0, duration_ms=1000.0, status="OK", **attrs):
    rec = {
        "timestamp": _iso(offset),
        "event": name,
        "trace_id": trace,
        "span_id": span_id,
        "duration_ms": duration_ms,
        "status": status,
    }
    if parent:
        rec["parent_span_id"] = parent
    rec.update(attrs)
    return rec


def make_store(tmp_path: Path, *, host="laptop", alive=frozenset()) -> TraceStore:
    return TraceStore(
        tmp_path / "audit.jsonl",
        host=host,
        pid_alive=lambda pid: pid in alive,
        cwd=tmp_path,
    )


def write_lines(path: Path, records, *, trailing_newline=True) -> None:
    text = "\n".join(json.dumps(r) for r in records)
    if trailing_newline:
        text += "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def one_node(store: TraceStore, **kw):
    snap = store.snapshot(now=NOW, **kw)
    assert len(snap["runs"]) == 1
    nodes = snap["runs"][0]["nodes"]
    assert len(nodes) == 1
    return snap["runs"][0], nodes[0]


# --- merging --------------------------------------------------------------


def test_live_path_sits_beside_the_log():
    assert live_path_for(Path("/x/.clawbio/audit.jsonl")) == Path("/x/.clawbio/audit.live.jsonl")
    assert live_path_for(Path("log")) == Path("log.live")


def test_start_then_end_and_end_then_start_give_the_same_node(tmp_path):
    s = start_rec("skill_run", "s1", **{"gen_ai.agent.id": "pharmgx"})
    e = end_rec("skill_run", "s1", duration_ms=2500, **{"gen_ai.agent.id": "pharmgx", "gen_ai.agent.version": "0.2.0"})
    a = make_store(tmp_path)
    a.feed(s)
    a.feed(e)
    b = make_store(tmp_path)
    b.feed(e)
    b.feed(s)
    assert a.snapshot(now=NOW) == b.snapshot(now=NOW)
    run, node = one_node(a)
    assert node["kind"] == "skill"
    assert node["name"] == "pharmgx"
    assert node["version"] == "0.2.0"
    assert node["status"] == "ok"
    assert node["start"] == BASE_TS
    assert node["end"] == BASE_TS + 2.5
    assert node["pid"] == 4242 and node["host"] == "laptop"
    assert run["duration_s"] == 2.5
    assert run["end"] == BASE_TS + 2.5


def test_finished_record_wins_for_attributes_and_timing(tmp_path):
    store = make_store(tmp_path)
    store.feed(start_rec("execute_tool fastp", "t1", offset=1.0, **{"tool.name": "fastp", "k": "start"}))
    store.feed(end_rec("execute_tool fastp", "t1", offset=1.2, duration_ms=300, **{"tool.name": "fastp", "k": "end", "exit_code": 0}))
    _, node = one_node(store)
    assert node["attrs"]["k"] == "end"
    assert node["attrs"]["exit_code"] == 0
    assert node["start"] == BASE_TS + 1.2
    assert node["end"] == pytest.approx(BASE_TS + 1.5)


def test_feed_reports_change_and_is_idempotent(tmp_path):
    store = make_store(tmp_path)
    rec = start_rec("skill_run", "s1")
    assert store.feed(rec) is True
    before = store.snapshot(now=NOW)
    assert store.feed(rec) is False
    assert store.snapshot(now=NOW) == before


# --- kinds, names, versions ------------------------------------------------


@pytest.mark.parametrize(
    "name, attrs, kind, node_name, version",
    [
        ("skill_run", {"gen_ai.agent.id": "pharmgx", "gen_ai.agent.version": "0.2.0"}, "skill", "pharmgx", "0.2.0"),
        ("python pharmgx.py", {"process.runtime.version": "3.12.1"}, "python", "pharmgx.py", "3.12.1"),
        ("execute_tool fastp", {"tool.name": "fastp", "clawbio.tool.version": "0.23.4"}, "tool", "fastp", "0.23.4"),
        ("execute_tool docker", {"tool.name": "docker", "clawbio.tool.container": "quay.io/biocontainers/fastp:0.23.4"}, "tool", "docker", "quay.io/biocontainers/fastp:0.23.4"),
        ("step Read genotypes", {}, "step", "Read genotypes", None),
        ("something else", {}, "span", "something else", None),
    ],
)
def test_kind_name_and_version_follow_the_span_name(tmp_path, name, attrs, kind, node_name, version):
    store = make_store(tmp_path)
    store.feed(end_rec(name, "x1", **attrs))
    _, node = one_node(store)
    assert (node["kind"], node["name"], node["version"]) == (kind, node_name, version)


def test_step_nests_under_its_python_script(tmp_path):
    store = make_store(tmp_path, alive={4242})
    store.feed(start_rec("python run.py", "p1"))
    store.feed(start_rec("step Read genotypes", "st1", parent="p1", offset=1.0))
    run = store.snapshot(now=NOW)["runs"][0]
    assert [(n["kind"], n["parent"], n["status"]) for n in run["nodes"]] == [("python", None, "running"), ("step", "p1", "running")]
    assert run["counts"] == {"skills": 0, "scripts": 1, "tools": 0, "errors": 0}


@pytest.mark.parametrize("name, attrs", [
    ("step Main <genexpr>", {"code.function": "<genexpr>"}),
    ("step Call helper", {"code.function": "<lambda>"}),
    ("step Build <listcomp> ×4", {}),
])
def test_development_era_automatic_steps_named_after_code_objects_are_dropped(tmp_path, name, attrs):
    """Old logs hold steps like "step Main <genexpr>"; the probe no longer writes them. Their children
    move up to the step's parent, and the tool under the dropped step still counts."""
    store = make_store(tmp_path)
    store.feed(end_rec("python run.py", "p1", offset=0, duration_ms=5000))
    store.feed(end_rec(name, "bad", parent="p1", offset=1.0, duration_ms=2000, **{"clawbio.step.auto": True, **attrs}))
    store.feed(end_rec("execute_tool samtools", "t1", parent="bad", offset=1.5, **{"tool.name": "samtools"}))
    store.feed(end_rec("step Sort reads", "good", parent="p1", offset=3.0))
    run = store.snapshot(now=NOW)["runs"][0]
    assert [(n["id"], n["kind"], n["parent"]) for n in run["nodes"]] == [("p1", "python", None), ("t1", "tool", "p1"), ("good", "step", "p1")]
    assert run["nodes"][0]["children"] == ["t1", "good"]
    assert run["counts"]["tools"] == 1


def test_record_without_span_id_becomes_an_event_node(tmp_path):
    store = make_store(tmp_path)
    rec = {"timestamp": _iso(), "event": "upload", "trace_id": TRACE, "file": "x.vcf"}
    store.feed(rec)
    assert store.feed(rec) is False, "the same event twice is one node"
    _, node = one_node(store)
    assert node["kind"] == "event"
    assert node["name"] == "upload"
    assert node["status"] == "ok"
    assert node["attrs"]["file"] == "x.vcf"
    assert node["start"] == BASE_TS and node["end"] == BASE_TS


def test_event_without_trace_id_gets_its_own_run(tmp_path):
    store = make_store(tmp_path)
    store.feed({"timestamp": _iso(), "event": "profile_created", "profile": "demo"})
    snap = store.snapshot(now=NOW)
    assert len(snap["runs"]) == 1
    assert snap["runs"][0]["label"] == "profile_created"
    assert snap["runs"][0]["nodes"][0]["kind"] == "event"


# --- status rules, one test per row of table 4.5 ---------------------------


def test_status_finished_error(tmp_path):
    store = make_store(tmp_path)
    store.feed(end_rec("execute_tool false", "t", status="ERROR"))
    run, node = one_node(store)
    assert node["status"] == "error"
    assert run["status"] == "error"
    assert run["counts"]["errors"] == 1


def test_status_finished_other_is_ok(tmp_path):
    for status in ("OK", "UNSET"):
        store = make_store(tmp_path)
        store.feed(end_rec("skill_run", "s", status=status))
        run, node = one_node(store)
        assert node["status"] == "ok"
        assert run["status"] == "ok"


def test_status_start_only_with_finished_ancestor_is_lost(tmp_path):
    store = make_store(tmp_path, alive={4242})
    store.feed(end_rec("skill_run", "s1", duration_ms=5000))
    store.feed(start_rec("python x.py", "p1", parent="s1", offset=1.0))
    store.feed(start_rec("execute_tool bwa", "t1", parent="p1", offset=2.0))
    nodes = {n["id"]: n for n in store.snapshot(now=NOW)["runs"][0]["nodes"]}
    assert nodes["p1"]["status"] == "lost"
    assert nodes["t1"]["status"] == "lost", "grandparent finished counts as an ancestor"


def test_status_start_only_same_host_dead_pid_is_lost(tmp_path):
    store = make_store(tmp_path, host="laptop", alive=set())
    store.feed(start_rec("skill_run", "s1", pid=99, host="laptop"))
    run, node = one_node(store)
    assert node["status"] == "lost"
    assert run["status"] == "lost"
    assert run["end"] is None


def test_status_start_only_otherwise_running(tmp_path):
    # Alive pid on this host.
    store = make_store(tmp_path, host="laptop", alive={99})
    store.feed(start_rec("skill_run", "s1", pid=99, host="laptop"))
    run, node = one_node(store)
    assert node["status"] == "running"
    assert run["status"] == "running"
    assert run["end"] is None
    assert run["duration_s"] == pytest.approx(NOW - BASE_TS)
    assert node["end"] is None

    # Another host: we cannot probe its pids, so it stays running.
    store = make_store(tmp_path, host="laptop", alive=set())
    store.feed(start_rec("skill_run", "s1", pid=99, host="cluster-node-7"))
    _, node = one_node(store)
    assert node["status"] == "running"


def test_run_status_precedence(tmp_path):
    store = make_store(tmp_path, alive={1})
    store.feed(start_rec("skill_run", "s1", pid=1))
    store.feed(end_rec("execute_tool bad", "t1", parent="s1", offset=1, status="ERROR"))
    store.feed(start_rec("execute_tool gone", "t2", parent="s1", offset=2, pid=2))
    run = store.snapshot(now=NOW)["runs"][0]
    assert run["status"] == "error"
    statuses = {n["id"]: n["status"] for n in run["nodes"]}
    assert statuses == {"s1": "running", "t1": "error", "t2": "lost"}
    assert run["counts"] == {"skills": 1, "scripts": 0, "tools": 2, "errors": 1}


# --- tree order and run shape ----------------------------------------------


def test_nodes_are_in_tree_order(tmp_path):
    store = make_store(tmp_path)
    store.feed(end_rec("execute_tool b", "tb", parent="p", offset=3))
    store.feed(end_rec("execute_tool a", "ta", parent="p", offset=2))
    store.feed(end_rec("python run.py", "p", parent="s", offset=1))
    store.feed(end_rec("skill_run", "s", offset=0, duration_ms=9000, **{"gen_ai.agent.id": "qc"}))
    store.feed(end_rec("execute_tool tie2", "z2", parent="p", offset=2.5))
    store.feed(end_rec("execute_tool tie1", "z1", parent="p", offset=2.5))
    run = store.snapshot(now=NOW)["runs"][0]
    assert [n["id"] for n in run["nodes"]] == ["s", "p", "ta", "z1", "z2", "tb"]
    assert [n["parent"] for n in run["nodes"]] == [None, "s", "p", "p", "p", "p"]
    assert run["label"] == "qc"
    assert run["trace_id"] == TRACE


def test_orphan_child_is_shown_as_a_root(tmp_path):
    store = make_store(tmp_path)
    store.feed(end_rec("python x.py", "p", parent="missing"))
    _, node = one_node(store)
    assert node["parent"] is None


def test_label_chains_skills_in_start_order(tmp_path):
    store = make_store(tmp_path)
    store.feed(end_rec("skill_run", "s2", offset=10, **{"gen_ai.agent.id": "microbiome-stats"}))
    store.feed(end_rec("skill_run", "s1", offset=0, **{"gen_ai.agent.id": "microbiome-host-qc"}))
    run = store.snapshot(now=NOW)["runs"][0]
    assert run["label"] == "microbiome-host-qc → microbiome-stats"
    assert run["counts"]["skills"] == 2


def test_a_skill_script_started_by_another_skill_is_shown_as_a_called_skill(tmp_path):
    """microbiome-pipeline starts two other skills' scripts as subprocesses. They came out as plain
    'script' rows named after the file, so the page did not say which skills a pipeline called
    (6 Dec 2026). The skill's own script, directly under skill_run, stays a script."""
    store = make_store(tmp_path)
    fp = "code.filepath"
    store.feed(end_rec("skill_run", "s1", offset=0, **{"gen_ai.agent.id": "microbiome-pipeline"}))
    store.feed(end_rec("python microbiome_pipeline.py", "p1", parent="s1", offset=1,
                       **{fp: "skills/microbiome-pipeline/microbiome_pipeline.py"}))
    store.feed(end_rec("execute_tool python", "t1", parent="p1", offset=2))
    store.feed(end_rec("python microbiome_read_profiler.py", "p2", parent="t1", offset=3,
                       **{fp: "skills/microbiome-read-profiler/microbiome_read_profiler.py"}))
    store.feed(end_rec("python microbiome_cohort_stats.py", "p3", parent="p1", offset=5,
                       **{fp: "skills/microbiome-cohort-stats/microbiome_cohort_stats.py"}))
    store.feed(end_rec("python est_abundance.py", "p4", parent="p2", offset=4, **{fp: "est_abundance.py"}))
    run = store.snapshot(now=NOW)["runs"][0]
    by_id = {n["id"]: n for n in run["nodes"]}
    assert by_id["p1"]["name"] == "microbiome_pipeline.py" and "clawbio.called_skill" not in by_id["p1"]["attrs"]
    assert by_id["p2"]["name"] == "microbiome-read-profiler"
    assert by_id["p2"]["attrs"]["clawbio.called_skill"] == "microbiome-read-profiler"
    assert by_id["p2"]["kind"] == "python"
    assert by_id["p3"]["name"] == "microbiome-cohort-stats"
    assert "clawbio.called_skill" not in by_id["p4"]["attrs"] and by_id["p4"]["name"] == "est_abundance.py"
    assert run["called_skills"] == ["microbiome-read-profiler", "microbiome-cohort-stats"]
    assert run["label"] == "microbiome-pipeline"
    assert run["counts"]["skills"] == 3 and run["counts"]["scripts"] == 2


def test_a_run_that_calls_no_other_skill_has_an_empty_called_list(tmp_path):
    store = make_store(tmp_path)
    store.feed(end_rec("skill_run", "s1", **{"gen_ai.agent.id": "pharmgx"}))
    store.feed(end_rec("python pharmgx_reporter.py", "p1", parent="s1",
                       **{"code.filepath": "skills/pharmgx-reporter/pharmgx_reporter.py"}))
    run = store.snapshot(now=NOW)["runs"][0]
    assert run["called_skills"] == [] and run["counts"] == {"skills": 1, "scripts": 1, "tools": 0, "errors": 0}


def test_runs_newest_first_with_limit_and_trace_filter(tmp_path):
    store = make_store(tmp_path)
    for i in range(5):
        store.feed(end_rec("skill_run", f"s{i}", trace=f"{i:032x}", offset=i * 10, **{"gen_ai.agent.id": f"skill{i}"}))
    snap = store.snapshot(now=NOW, limit=3)
    assert [r["label"] for r in snap["runs"]] == ["skill4", "skill3", "skill2"]
    assert snap["generated_at"] == NOW
    only = store.snapshot(now=NOW, trace=f"{1:032x}")
    assert [r["label"] for r in only["runs"]] == ["skill1"]
    prefix = store.snapshot(now=NOW, trace="00000000000000000000000000000002")
    assert [r["label"] for r in prefix["runs"]] == ["skill2"]


def test_snapshot_is_json_serialisable(tmp_path):
    store = make_store(tmp_path)
    store.feed(start_rec("skill_run", "s1"))
    json.dumps(store.snapshot(now=NOW))


# --- summary and links from the output folder --------------------------------


def test_summary_and_links_from_output_folder(tmp_path, monkeypatch):
    out = tmp_path / "out" / "pgx"
    out.mkdir(parents=True)
    (out / "report.md").write_text("# r\n", encoding="utf-8")
    (out / "reproducibility").mkdir()
    (out / "result.json").write_text(
        json.dumps({"chat_summary_lines": ["2 samples passed", "1 excluded: too much host"]}),
        encoding="utf-8",
    )
    store = make_store(tmp_path)
    store.feed(end_rec("skill_run", "s1", **{"gen_ai.agent.id": "pgx", "output.value": "out/pgx"}))
    _, node = one_node(store)
    assert node["summary"] == ["2 samples passed", "1 excluded: too much host"]
    assert node["links"] == {
        "report": str(out / "report.md"),
        "result": str(out / "result.json"),
        "reproducibility": str(out / "reproducibility"),
    }


def test_summary_falls_back_to_scalar_summary_block(tmp_path):
    out = tmp_path / "o"
    out.mkdir()
    (out / "result.json").write_text(
        json.dumps({"summary": {"genes_profiled": 13, "drugs_avoid": 1, "nested": {"x": 1}}}),
        encoding="utf-8",
    )
    store = make_store(tmp_path)
    store.feed(end_rec("skill_run", "s1", **{"output.value": str(out)}))
    _, node = one_node(store)
    assert node["summary"] == ["genes profiled: 13", "drugs avoid: 1"]
    assert node["links"] == {"result": str(out / "result.json")}


def test_missing_output_folder_gives_no_summary_or_links(tmp_path):
    store = make_store(tmp_path)
    store.feed(end_rec("skill_run", "s1", **{"output.value": "out/does-not-exist"}))
    _, node = one_node(store)
    assert node["summary"] == [] and node["links"] == {}
    store.feed(end_rec("skill_run", "s2", trace="b" * 32, **{"output.value": "__REDACTED__"}))
    nodes = store.snapshot(now=NOW)["runs"]
    assert all(n["links"] == {} for r in nodes for n in r["nodes"])


# --- prompts from the Claude Code hook ---------------------------------------------


def prompt_rec(session, text, offset):
    return {"event": "agent_prompt", "timestamp": _iso(offset), "agent": "claude-code", "session_id": session, "prompt": text, "cwd_name": "ClawBio"}


def test_a_recorded_prompt_is_shown_without_the_pasted_text_tag(tmp_path):
    store = make_store(tmp_path)
    store.feed(prompt_rec("S1", '<pasted_content id="55bf"> run the pipeline </pasted_content>', -5))
    store.feed(end_rec("skill_run", "s1", **{"gen_ai.agent.id": "x", "session.id": "S1"}))
    prompts = [p for _ts, p, _a in store._prompts["S1"].values()]
    assert prompts == ["run the pipeline"]


def test_run_gets_the_latest_prompt_of_its_session_before_it_started(tmp_path):
    store = make_store(tmp_path)
    store.feed(prompt_rec("S1", "first ask", -30))
    store.feed(prompt_rec("S1", "run pharmgx please", -5))
    store.feed(prompt_rec("S1", "too late", 2))
    store.feed(prompt_rec("S2", "other session", -1))
    store.feed(end_rec("skill_run", "s1", offset=0, **{"gen_ai.agent.id": "pharmgx", "clawbio.caller": "claude-code", "clawbio.caller.session_id": "S1"}))
    snap = store.snapshot(now=NOW)
    assert len(snap["runs"]) == 1, "prompt records are not runs"
    run = snap["runs"][0]
    assert run["caller"] == {"agent": "claude-code", "session_id": "S1", "prompt": "run pharmgx please", "prompt_at": BASE_TS - 5}


def test_run_without_caller_or_without_matching_prompt_has_no_prompt(tmp_path):
    store = make_store(tmp_path)
    store.feed(end_rec("skill_run", "s1", **{"gen_ai.agent.id": "pharmgx"}))
    store.feed(end_rec("skill_run", "s2", trace="b" * 32, **{"gen_ai.agent.id": "pharmgx", "clawbio.caller": "claude-code", "clawbio.caller.session_id": "S9"}))
    runs = {r["trace_id"]: r for r in store.snapshot(now=NOW)["runs"]}
    assert runs["a" * 32]["caller"] is None
    assert runs["b" * 32]["caller"] == {"agent": "claude-code", "session_id": "S9", "prompt": None, "prompt_at": None}


def test_prompt_order_independent_and_idempotent(tmp_path):
    a = make_store(tmp_path); b = make_store(tmp_path)
    run = end_rec("skill_run", "s1", offset=0, **{"clawbio.caller": "claude-code", "clawbio.caller.session_id": "S1"})
    p1, p2 = prompt_rec("S1", "one", -10), prompt_rec("S1", "two", -3)
    for r in (run, p1, p2): a.feed(r)
    for r in (p2, p1, run, p2): b.feed(r)
    assert a.snapshot(now=NOW) == b.snapshot(now=NOW)
    assert a.feed(p2) is False


def test_redacted_prompt_is_kept_as_hidden(tmp_path):
    store = make_store(tmp_path)
    store.feed(prompt_rec("S1", "__REDACTED__", -1))
    store.feed(end_rec("skill_run", "s1", **{"clawbio.caller": "claude-code", "clawbio.caller.session_id": "S1"}))
    assert store.snapshot(now=NOW)["runs"][0]["caller"]["prompt"] == "__REDACTED__"


# --- poll(): incremental reading of both files --------------------------------


def test_poll_reads_both_files_and_reports_change(tmp_path):
    log = tmp_path / "audit.jsonl"
    live = live_path_for(log)
    store = make_store(tmp_path, alive={4242})
    assert store.poll() is False, "no files yet"
    write_lines(live, [start_rec("skill_run", "s1", **{"gen_ai.agent.id": "pgx"})])
    assert store.poll() is True
    assert store.snapshot(now=NOW)["runs"][0]["status"] == "running"
    assert store.poll() is False
    write_lines(log, [end_rec("skill_run", "s1", **{"gen_ai.agent.id": "pgx"})])
    assert store.poll() is True
    assert store.snapshot(now=NOW)["runs"][0]["status"] == "ok"


def test_poll_keeps_a_partial_line_until_it_is_complete(tmp_path):
    log = tmp_path / "audit.jsonl"
    store = make_store(tmp_path)
    text = json.dumps(end_rec("skill_run", "s1", **{"gen_ai.agent.id": "pgx"})) + "\n"
    cut = len(text) // 2
    log.write_text(text[:cut], encoding="utf-8")
    assert store.poll() is False
    assert store.snapshot(now=NOW)["runs"] == []
    with log.open("a", encoding="utf-8") as f:
        f.write(text[cut:])
    assert store.poll() is True
    assert store.snapshot(now=NOW)["runs"][0]["label"] == "pgx"


def test_poll_restarts_a_file_that_shrank(tmp_path):
    log = tmp_path / "audit.jsonl"
    store = make_store(tmp_path)
    write_lines(log, [end_rec("skill_run", "s1", **{"gen_ai.agent.id": "one"}), end_rec("skill_run", "s2", trace="b" * 32, **{"gen_ai.agent.id": "two"})])
    assert store.poll() is True
    write_lines(log, [end_rec("skill_run", "s3", trace="c" * 32, **{"gen_ai.agent.id": "three"})])
    assert store.poll() is True
    labels = {r["label"] for r in store.snapshot(now=NOW)["runs"]}
    assert "three" in labels


def test_poll_skips_malformed_lines(tmp_path):
    log = tmp_path / "audit.jsonl"
    log.write_text(
        "not json\n"
        + json.dumps(["a", "list"]) + "\n"
        + "{\"half\": \n"
        + json.dumps(end_rec("skill_run", "s1", **{"gen_ai.agent.id": "pgx"})) + "\n"
        + "\n",
        encoding="utf-8",
    )
    store = make_store(tmp_path)
    assert store.poll() is True
    assert [r["label"] for r in store.snapshot(now=NOW)["runs"]] == ["pgx"]


def test_poll_handles_invalid_utf8(tmp_path):
    log = tmp_path / "audit.jsonl"
    log.write_bytes(b"\xff\xfe garbage\n" + json.dumps(end_rec("skill_run", "s1")).encode() + b"\n")
    store = make_store(tmp_path)
    assert store.poll() is True
    assert len(store.snapshot(now=NOW)["runs"]) == 1


# --- Hypothesis: order independence and idempotency ----------------------------

_NAMES = ["skill_run", "python run.py", "execute_tool fastp", "custom span"]


@st.composite
def record_sets(draw):
    n = draw(st.integers(min_value=1, max_value=6))
    ids = [f"span{i:02d}" for i in range(n)]
    records = []
    for i, sid in enumerate(ids):
        parent = draw(st.sampled_from([None] + ids[:i])) if i else None
        name = draw(st.sampled_from(_NAMES))
        has_start = draw(st.booleans())
        has_end = draw(st.booleans()) or not has_start
        offset = draw(st.floats(min_value=0, max_value=50, allow_nan=False, allow_infinity=False))
        pid = draw(st.integers(min_value=1, max_value=4))
        host = draw(st.sampled_from(["laptop", "elsewhere"]))
        if has_start:
            records.append(start_rec(name, sid, parent=parent, offset=offset, pid=pid, host=host, **{"a": draw(st.text(max_size=3))}))
        if has_end:
            status = draw(st.sampled_from(["OK", "ERROR", "UNSET"]))
            dur = draw(st.floats(min_value=0, max_value=5000, allow_nan=False, allow_infinity=False))
            records.append(end_rec(name, sid, parent=parent, offset=offset, duration_ms=dur, status=status, **{"a": draw(st.text(max_size=3)), "b": 1}))
    if draw(st.booleans()):
        records.append({"timestamp": _iso(3), "event": "note", "trace_id": TRACE, "n": draw(st.integers())})
    return records


_UNUSED = Path("unused-cwd")


@settings(max_examples=60, deadline=None)
@given(records=record_sets(), data=st.data())
def test_any_permutation_yields_the_same_snapshot(records, data):
    shuffled = data.draw(st.permutations(records))
    a = make_store(_UNUSED, alive={2, 4})
    for rec in records:
        a.feed(rec)
    b = make_store(_UNUSED, alive={2, 4})
    for rec in shuffled:
        b.feed(rec)
    assert a.snapshot(now=NOW) == b.snapshot(now=NOW)


@settings(max_examples=60, deadline=None)
@given(records=record_sets())
def test_feeding_a_record_twice_changes_nothing(records):
    store = make_store(_UNUSED, alive={2, 4})
    for rec in records:
        store.feed(rec)
    before = store.snapshot(now=NOW)
    for rec in records:
        store.feed(rec)
    assert store.snapshot(now=NOW) == before
