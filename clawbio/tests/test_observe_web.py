"""Web page, JSON/SSE API and HTML export for `clawbio observe --web` / `export`."""

from __future__ import annotations

import http.client
import json
import re
import threading
import time
from pathlib import Path

import pytest

from clawbio.observe import web
from clawbio.observe.model import TraceStore

TRACE = "c" * 32


def _end(name, span_id, *, parent=None, trace=TRACE, **attrs):
    rec = {
        "timestamp": "2026-12-05T12:00:00+00:00", "event": name, "trace_id": trace,
        "span_id": span_id, "duration_ms": 1500.0, "status": "OK",
    }
    if parent:
        rec["parent_span_id"] = parent
    rec.update(attrs)
    return rec


def _append(path: Path, record: dict) -> None:
    with path.open("a", encoding="utf-8") as f:
        f.write(json.dumps(record) + "\n")


@pytest.fixture
def served(tmp_path):
    log = tmp_path / "audit.jsonl"
    _append(log, _end("skill_run", "s1", **{"gen_ai.agent.id": "pharmgx", "gen_ai.agent.version": "0.2.0"}))
    _append(log, _end("execute_tool fastp", "t1", parent="s1", **{"tool.name": "fastp", "exit_code": 0}))
    store = TraceStore(log, cwd=tmp_path)
    server = web.make_server(store, port=0)
    thread = threading.Thread(target=server.serve_forever, kwargs={"poll_interval": 0.05}, daemon=True)
    thread.start()
    try:
        yield server, store, log
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)


def _get(server, path, timeout=5):
    conn = http.client.HTTPConnection("127.0.0.1", server.server_address[1], timeout=timeout)
    conn.request("GET", path)
    return conn, conn.getresponse()


def test_root_serves_the_page(served):
    server, _, _ = served
    conn, resp = _get(server, "/")
    body = resp.read().decode("utf-8")
    conn.close()
    assert resp.status == 200
    assert resp.getheader("Content-Type", "").startswith("text/html")
    assert "<title>" in body and "/api/stream" in body


def test_api_snapshot_returns_the_store_snapshot(served):
    server, store, _ = served
    conn, resp = _get(server, "/api/snapshot")
    payload = json.loads(resp.read())
    conn.close()
    assert resp.status == 200
    assert resp.getheader("Content-Type", "").startswith("application/json")
    expected = store.snapshot()
    assert payload["runs"] == expected["runs"]
    assert payload["runs"][0]["label"] == "pharmgx"
    assert [n["kind"] for n in payload["runs"][0]["nodes"]] == ["skill", "tool"]


def test_api_snapshot_honours_level_limit_and_trace(served):
    server, _, log = served
    _append(log, _end("skill_run", "s2", trace="d" * 32, **{"gen_ai.agent.id": "other"}))
    conn, resp = _get(server, "/api/snapshot?level=1")
    payload = json.loads(resp.read())
    conn.close()
    assert len(payload["runs"]) == 2
    kinds = {n["kind"] for r in payload["runs"] for n in r["nodes"]}
    assert kinds == {"skill"}, "level 1 hides tool nodes"

    conn, resp = _get(server, "/api/snapshot?limit=1")
    assert len(json.loads(resp.read())["runs"]) == 1
    conn.close()

    conn, resp = _get(server, f"/api/snapshot?trace={TRACE}")
    runs = json.loads(resp.read())["runs"]
    conn.close()
    assert [r["trace_id"] for r in runs] == [TRACE]

    conn, resp = _get(server, "/api/snapshot?level=zzz&limit=-3")
    assert resp.status == 200
    conn.close()


def test_api_stream_sends_a_snapshot_when_the_log_grows(served):
    server, _, log = served
    conn, resp = _get(server, "/api/stream", timeout=5)
    assert resp.status == 200
    assert resp.getheader("Content-Type", "").startswith("text/event-stream")

    def read_event():
        lines = []
        while True:
            line = resp.readline().decode("utf-8")
            if line in ("\n", "\r\n"):
                if lines:
                    return lines
                continue
            lines.append(line.rstrip("\r\n"))

    first = read_event()
    assert first[0] == "event: snapshot"
    data = json.loads(next(l for l in first if l.startswith("data: "))[6:])
    assert data["runs"][0]["label"] == "pharmgx"

    t0 = time.monotonic()
    _append(log, _end("skill_run", "s9", trace="9" * 32, **{"gen_ai.agent.id": "late-arrival"}))
    event = read_event()
    assert time.monotonic() - t0 < 2.0
    assert event[0] == "event: snapshot"
    data = json.loads(next(l for l in event if l.startswith("data: "))[6:])
    assert {r["label"] for r in data["runs"]} == {"pharmgx", "late-arrival"}
    conn.close()


def test_unknown_path_is_404(served):
    server, _, _ = served
    for path in ("/nope", "/api/other", "/static/index.html", "/../pyproject.toml"):
        conn, resp = _get(server, path)
        resp.read()
        conn.close()
        assert resp.status == 404, path


def test_refuses_a_non_loopback_host(tmp_path):
    store = TraceStore(tmp_path / "audit.jsonl")
    with pytest.raises(ValueError):
        web.make_server(store, port=0, host="0.0.0.0")
    with pytest.raises(ValueError):
        web.serve(store, port=0, host="10.0.0.1", open_browser=False)


def test_make_server_binds_loopback_only(served):
    server, _, _ = served
    assert server.server_address[0] == "127.0.0.1"


# --- export --------------------------------------------------------------------


def _snapshot_with(tmp_path):
    store = TraceStore(tmp_path / "audit.jsonl", cwd=tmp_path)
    out = tmp_path / "out" / "pgx"
    out.mkdir(parents=True)
    (out / "report.md").write_text("# r\n", encoding="utf-8")
    store.feed(_end("skill_run", "s1", **{"gen_ai.agent.id": "pharmgx", "output.value": str(out)}))
    store.feed(_end(
        "execute_tool fastp", "t1", parent="s1",
        **{"tool.name": "fastp", "input.value": f"fastp -i {tmp_path / 'reads.fq'} </script><script>alert(1)</script>"},
    ))
    return store.snapshot(now=1_765_000_000.0)


def test_export_embeds_data_without_closing_the_script(tmp_path):
    html = web.export_html(_snapshot_with(tmp_path))
    assert "window.__CLAWBIO_TRACE__" in html
    assert "</script><script>alert(1)" not in html
    assert "\\u003c/script>" in html
    embedded = re.search(r"window\.__CLAWBIO_TRACE__\s*=\s*(.*?);\s*</script>", html, re.S).group(1)
    data = json.loads(embedded)
    assert data["runs"][0]["label"] == "pharmgx"
    assert "<" not in embedded


def test_export_strips_absolute_paths_unless_keep_paths(tmp_path):
    snap = _snapshot_with(tmp_path)
    stripped = web.export_html(snap)
    assert str(tmp_path) not in stripped
    assert "reads.fq" in stripped and "report.md" in stripped
    kept = web.export_html(snap, keep_paths=True)
    assert json.dumps(str(tmp_path / "reads.fq"))[1:-1] in kept or str(tmp_path / "reads.fq") in kept
    assert str(tmp_path / "out" / "pgx" / "report.md") in kept


def test_strip_paths_helper():
    assert web.strip_paths("fastp -i /data/run1/reads.fq -o /data/out/") == "fastp -i reads.fq -o out"
    assert web.strip_paths({"a": ["/x/y/z.txt", 3, None], "b": "C:\\Users\\me\\f.vcf"}) == {"a": ["z.txt", 3, None], "b": "f.vcf"}
    assert web.strip_paths("no paths here, 1/2 is a fraction") == "no paths here, 1/2 is a fraction"


def test_page_is_self_contained_and_never_uses_innerhtml():
    page = web.INDEX_HTML.read_text(encoding="utf-8")
    assert "innerHTML" not in page
    assert "outerHTML" not in page
    assert "document.write" not in page
    assert not re.search(r"""(src|href)\s*=\s*["']https?://""", page)
    assert "@import" not in page and "url(" not in page
    assert "__CLAWBIO_TRACE__" in page
    assert page.lstrip().lower().startswith("<!doctype html>")
    assert "/api/stream" in page and "/api/snapshot" in page
    assert "file://" not in page


def test_page_shows_the_whole_prompt():
    """The prompt was cut to one line with only a slow browser tooltip on the text itself (6 Dec 2026).
    The run card prints it in full; the one-line row in the runs table shows it in full on hover."""
    page = web.INDEX_HTML.read_text(encoding="utf-8")
    assert "function showPrompt(row, text)" in page and 'row.addEventListener("mouseenter"' in page
    assert ".promptpop { position: fixed;" in page  # fixed: the runs table clips anything inside it
    assert ".runcard .asked .q { white-space: normal;" in page


def test_page_has_the_runs_table_timeline_and_inspect_tabs():
    page = web.INDEX_HTML.read_text(encoding="utf-8")
    # Runs table with sortable columns, search and the failed-only chip
    assert 'id="runs-table"' in page
    for key in ("status", "label", "start", "duration", "steps", "tools", "errors"):
        assert f'data-key="{key}"' in page
    assert 'id="search"' in page and 'id="failed-only"' in page and 'id="count"' in page
    # Timeline: labels, shared axis, bars; legend explains the hatched demo pause
    for element in ('id="timeline"', 'id="labels"', 'id="axis"', 'id="bars"', 'id="legend"', 'id="tip"'):
        assert element in page
    assert "demo pause" in page and "hatch" in page
    # Inspect panel with the four tabs, level buttons and follow toggle
    assert 'id="inspect-tabs"' in page and 'id="pane"' in page
    for tab in ("Overview", "Inputs & outputs", "Environment", "Raw"):
        assert tab in page
    # Two views only: Simple (steps and tools) and Detailed (everything)
    assert '>Simple</button>' in page and '>Detailed</button>' in page
    assert 'data-level="2"' in page and 'data-level="3"' in page
    assert 'data-level="0"' not in page and 'data-level="1"' not in page
    assert 'id="follow"' in page
    # newest-first toggle: the step running now is listed at the top (default on)
    assert 'id="newest"' in page and 'aria-pressed="true" title="Show the newest step first' in page
    assert "none (standard library only)" in page
    assert "navigator.clipboard" in page
    # Theme: dark by default, light via the header toggle, both as token sets on :root
    assert 'id="theme"' in page
    assert ':root[data-theme="light"]' in page
    # The OS setting is not consulted: dark unless the viewer picked light
    assert "prefers-color-scheme" not in page
    assert "clawbio.observe.theme" in page
    # Collapsible runs table and plain-language output links
    assert 'id="runs-toggle"' in page and "clawbio.observe.runs" in page
    assert 'id="runs-summary"' in page and "Show all runs" in page and "Hide runs" in page
    assert "press r to hide or show the runs list" in page
    for text in ("Reproducibility bundle", "Results data", "human-readable findings", "machine-readable numbers"):
        assert text in page
    # Steps: what they get and give
    assert "Gets (inputs)" in page and "Gives (outputs)" in page and "clawbio.step.inputs" in page
    # Runs started by Claude Code show the prompt
    assert "askedLine" in page and '"claude-code": "Claude Code"' in page and "chip caller" in page
    assert '"Asked "' in page and '"via "' in page and '"Started by "' in page and "for the prompt" in page
    # automatic steps: loop count and the function behind the step, never a second ×N
    assert "repeated" in page and "a loop in main()" in page and "detected automatically" in page


def test_export_of_a_paced_run_embeds_steps(tmp_path):
    store = TraceStore(tmp_path / "audit.jsonl", cwd=tmp_path)
    store.feed(_end("skill_run", "s1", **{"gen_ai.agent.id": "pharmgx"}))
    store.feed(_end("python pharmgx.py", "p1", parent="s1", **{"process.runtime.version": "3.12.1", "clawbio.python.packages": "{}"}))
    store.feed(_end("step Read genotypes", "st1", parent="p1", **{"clawbio.step": "Read genotypes", "clawbio.demo_pace_s": 1.0}))
    html = web.export_html(store.snapshot(now=1_765_000_000.0))
    embedded = re.search(r"window\.__CLAWBIO_TRACE__\s*=\s*(.*?);\s*</script>", html, re.S).group(1)
    data = json.loads(embedded)
    kinds = [n["kind"] for n in data["runs"][0]["nodes"]]
    assert kinds == ["skill", "python", "step"]
    assert data["runs"][0]["nodes"][2]["attrs"]["clawbio.demo_pace_s"] == 1.0


def test_api_stream_sends_the_change_to_every_open_page(served):
    """Two pages open at once: both must get the snapshot when the log grows.

    A change the store reported to one stream's poll was never sent to the others, so with the
    page open in two tabs one of them kept showing a finished run as running until reloaded.
    """
    server, _, log = served
    streams = [_get(server, "/api/stream", timeout=5) for _ in range(3)]

    def read_event(resp):
        lines = []
        while True:
            line = resp.readline().decode("utf-8")
            if line in ("\n", "\r\n"):
                if lines:
                    return lines
                continue
            lines.append(line.rstrip("\r\n"))

    for _, resp in streams:
        assert read_event(resp)[0] == "event: snapshot"

    _append(log, _end("skill_run", "s9", trace="9" * 32, **{"gen_ai.agent.id": "late-arrival"}))
    for conn, resp in streams:
        event = read_event(resp)  # times out (5 s) on a stream that was never told
        assert event[0] == "event: snapshot"
        data = json.loads(next(l for l in event if l.startswith("data: "))[6:])
        assert {r["label"] for r in data["runs"]} == {"pharmgx", "late-arrival"}
        conn.close()
