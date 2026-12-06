"""Text views: `render_lines` at each detail level (4.7) and `follow_events`."""

from __future__ import annotations

import copy
from datetime import timedelta, timezone

import pytest

from clawbio.observe.render import SYMBOLS, follow_events, friendly_attrs, node_visible, render_lines, step_io

T0 = 1_765_000_000.0  # 2025-12-06T05:46:40+00:00


def _node(id, kind, name, status, start, end, parent=None, version=None, attrs=None, summary=(), links=None):
    return {
        "id": id, "parent": parent, "kind": kind, "name": name, "status": status,
        "start": start, "end": end, "version": version, "summary": list(summary),
        "links": links or {}, "attrs": attrs or {}, "pid": 4242, "host": "laptop", "children": [],
    }


@pytest.fixture
def snapshot():
    nodes = [
        _node("s1", "skill", "microbiome-host-qc", "ok", T0, T0 + 9.9, version="0.1.0",
              summary=["2 samples passed, 1 excluded: too much host"],
              links={"report": "/abs/out/qc/report.md"},
              attrs={"gen_ai.agent.id": "microbiome-host-qc", "output.value": "/abs/out/qc"}),
        _node("p1", "python", "host_qc.py", "ok", T0 + 0.5, T0 + 9.5, parent="s1", version="3.12.3",
              attrs={"clawbio.python.packages": {"numpy": "2.1.0", "pandas": "2.2.2"}}),
        _node("t1", "tool", "fastp", "ok", T0 + 1.0, T0 + 4.1, parent="p1", version="0.23.4",
              attrs={"tool.name": "fastp", "exit_code": 0, "input.value": "fastp -i a.fq -o b.fq"}),
        _node("t2", "tool", "bowtie2", "error", T0 + 4.2, T0 + 9.0, parent="p1", version="2.5.1",
              attrs={"tool.name": "bowtie2", "exit_code": 1, "input.value": "bowtie2 -x host -U b.fq"}),
        _node("t3", "tool", "samtools", "running", T0 + 9.1, None, parent="p1", version=None,
              attrs={"tool.name": "samtools"}),
    ]
    return {
        "generated_at": T0 + 12.0,
        "runs": [{
            "trace_id": "f" * 32, "label": "microbiome-host-qc", "status": "error",
            "start": T0, "end": None, "duration_s": 12.0,
            "counts": {"skills": 1, "scripts": 1, "tools": 3, "errors": 1},
            "nodes": nodes,
        }],
    }


def test_symbols():
    assert SYMBOLS == {"running": "▶", "ok": "✓", "error": "✗", "lost": "?"}


def test_level_0_is_one_line_per_run_plus_step_summaries(snapshot):
    lines = render_lines(snapshot, 0)
    assert lines == [
        "✗ microbiome-host-qc  12.0 s  1 skill, 1 script, 3 tools, 1 error  [ffffffff]",
        "    2 samples passed, 1 excluded: too much host",
    ]


def test_level_1_adds_skill_and_python_nodes(snapshot):
    lines = render_lines(snapshot, 1)
    assert lines[0].startswith("✗ microbiome-host-qc  12.0 s")
    assert lines[1:] == [
        "  ✓ skill  microbiome-host-qc 0.1.0  9.9 s",
        "      2 samples passed, 1 excluded: too much host",
        "    ✓ python  host_qc.py 3.12.3  9.0 s",
    ]
    assert not any("fastp" in line for line in lines)


def test_level_2_adds_tools_with_exit_code_and_command(snapshot):
    lines = render_lines(snapshot, 2)
    assert lines[4:] == [
        "      ✓ tool  fastp 0.23.4  exit 0  3.1 s",
        "          $ fastp -i a.fq -o b.fq",
        "      ✗ tool  bowtie2 2.5.1  exit 1  4.8 s",
        "          $ bowtie2 -x host -U b.fq",
        "      ▶ tool  samtools  running 2.9 s",
    ]


def test_level_3_adds_attributes_timestamps_packages_and_links(snapshot):
    text = "\n".join(render_lines(snapshot, 3, tz=timezone.utc))
    assert "start 2025-12-06 05:46:40.000 +0000" in text
    assert "end 2025-12-06 05:46:49.900 +0000" in text
    assert "report: /abs/out/qc/report.md" in text
    assert "packages: numpy 2.1.0, pandas 2.2.2" in text
    assert "exit code: 1" in text
    assert "trace f" * 1 in text  # full trace id shown at level 3
    # Friendly labels in the tree; raw keys and internal duplicates are not dumped.
    assert "gen_ai.agent.id" not in text and "openinference.span.kind" not in text
    assert "output folder: /abs/out/qc" in text


def test_level_3_timestamps_follow_the_given_timezone(snapshot):
    plus_two = timezone(timedelta(hours=2))
    text = "\n".join(render_lines(snapshot, 3, tz=plus_two))
    assert "start 2025-12-06 07:46:40.000 +0200" in text


def test_level_3_says_when_a_script_used_no_third_party_packages(snapshot):
    snapshot["runs"][0]["nodes"][1]["attrs"]["clawbio.python.packages"] = "{}"
    text = "\n".join(render_lines(snapshot, 3, tz=timezone.utc))
    assert "packages: none (standard library only)" in text


def test_demo_paced_step_shows_a_badge(snapshot):
    nodes = snapshot["runs"][0]["nodes"]
    nodes.insert(2, _node("st1", "step", "Read genotype file", "ok", T0 + 0.6, T0 + 2.61, parent="p1",
                          attrs={"clawbio.step": "Read genotype file", "clawbio.demo_pace_s": 2.0}))
    nodes.insert(3, _node("st2", "step", "Write report", "ok", T0 + 2.7, T0 + 3.0, parent="p1",
                          attrs={"clawbio.step": "Write report"}))
    lines = render_lines(snapshot, 1, tz=timezone.utc)
    assert "      ✓ step  Read genotype file  2.0 s  demo pace +2.0 s" in lines
    assert "      ✓ step  Write report  0.3 s" in lines
    text = "\n".join(render_lines(snapshot, 3, tz=timezone.utc))
    assert "clawbio.step" not in text
    assert "demo pace: held open 2.0 s for the demo; real work took about 0.0 s" in text


def test_step_inputs_and_outputs_on_the_step_line_at_level_2(snapshot):
    nodes = snapshot["runs"][0]["nodes"]
    nodes.insert(2, _node("st1", "step", "Extract panel SNPs", "ok", T0 + 0.6, T0 + 0.9, parent="p1",
                          attrs={"clawbio.step": "Extract panel SNPs", "clawbio.step.inputs": '["28 variants", "snp_panel.json"]',
                                 "clawbio.step.outputs": '["28 of 28 panel SNPs found"]'}))
    nodes.insert(3, _node("st2", "step", "Write report", "running", T0 + 1.0, None, parent="p1",
                          attrs={"clawbio.step": "Write report", "clawbio.step.inputs": '["scores"]'}))
    nodes.insert(4, _node("st3", "step", "Secret", "ok", T0 + 1.1, T0 + 1.2, parent="p1",
                          attrs={"clawbio.step.inputs": "__REDACTED__", "clawbio.step.outputs": "__REDACTED__"}))
    level1 = render_lines(snapshot, 1, tz=timezone.utc)
    assert not any("in:" in line for line in level1), "level 1 keeps one line per step"
    level2 = render_lines(snapshot, 2, tz=timezone.utc)
    i = level2.index("      ✓ step  Extract panel SNPs  0.3 s")
    assert level2[i + 1] == "          in: 28 variants, snp_panel.json  →  out: 28 of 28 panel SNPs found"
    j = level2.index("      ▶ step  Write report  running 11.0 s")
    assert level2[j + 1] == "          in: scores  →  out: working…"
    k = level2.index("      ✓ step  Secret  0.1 s")
    assert level2[k + 1] == "          in: hidden  →  out: hidden"
    text = "\n".join(render_lines(snapshot, 3, tz=timezone.utc))
    assert "clawbio.step.inputs" not in text and "clawbio.step.outputs" not in text


def test_prompt_line_under_the_run_header(snapshot):
    snapshot["runs"][0]["caller"] = {"agent": "claude-code", "session_id": "S1", "prompt": "run pharmgx on the demo file", "prompt_at": T0 - 2}
    for level in range(4):
        lines = render_lines(snapshot, level, tz=timezone.utc)
        assert lines[1] == '  prompt: "run pharmgx on the demo file"  (via Claude Code)', level
    snapshot["runs"][0]["caller"] = {"agent": "claude-code", "session_id": "S1", "prompt": None, "prompt_at": None}
    assert render_lines(snapshot, 1, tz=timezone.utc)[1] == "  started by Claude Code (no prompt recorded)"
    snapshot["runs"][0]["caller"] = None
    assert "prompt" not in render_lines(snapshot, 1, tz=timezone.utc)[1]


def test_automatic_step_attributes(snapshot):
    nodes = snapshot["runs"][0]["nodes"]
    nodes.insert(2, _node("st1", "step", "annotate", "ok", T0 + 0.6, T0 + 0.9, parent="p1",
                          attrs={"code.function": "annotate", "code.lineno": 42, "clawbio.step.loop_count": 23}))
    lines = render_lines(snapshot, 1, tz=timezone.utc)
    assert "      ✓ step  annotate  0.3 s  ×23" in lines
    assert friendly_attrs(nodes[2]) == [("function", "annotate"), ("line", "42")]
    # probe.py already puts "×N" in an automatic step's label: never print it twice
    nodes[2]["name"] = "Call annotate ×23"
    nodes[2]["attrs"]["clawbio.step.auto"] = True
    lines = render_lines(snapshot, 1, tz=timezone.utc)
    assert "      ✓ step  Call annotate ×23  0.3 s" in lines
    assert not any(l.count("×23") > 1 for l in lines)
    assert friendly_attrs(nodes[2]) == [("function", "annotate"), ("line", "42"), ("detected automatically", "yes")]


def test_step_io_parsing():
    assert step_io({"attrs": {}}) == (None, None)
    assert step_io({"attrs": {"clawbio.step.inputs": '["a", "b"]'}}) == (["a", "b"], None)
    assert step_io({"attrs": {"clawbio.step.outputs": ["x"]}}) == (None, ["x"])
    assert step_io({"attrs": {"clawbio.step.inputs": "__REDACTED__"}}) == (["hidden"], None)
    assert step_io({"attrs": {"clawbio.step.inputs": "not json"}}) == (["not json"], None)
    assert step_io({"attrs": {"clawbio.step.inputs": "[]"}}) == ([], None)


def test_friendly_attrs_labels_and_hides():
    node = {"kind": "skill", "attrs": {
        "gen_ai.agent.id": "pharmgx", "gen_ai.agent.version": "0.1.0", "openinference.span.kind": "CHAIN",
        "clawbio.sandbox.enabled": False, "output.value": "out/pgx", "clawbio.parameter.leiden_resolution": "0.8",
        "custom.key": 3,
    }}
    assert friendly_attrs(node) == [
        ("version", "0.1.0"), ("sandboxed", "no"), ("output folder", "out/pgx"),
        ("parameter leiden_resolution", "0.8"), ("custom.key", "3"),
    ]
    tool = {"kind": "tool", "attrs": {"tool.name": "fastp", "input.value": "fastp -i a", "exit_code": 0,
                                       "clawbio.tool.version": "0.23.4", "clawbio.tool.container": "img:1", "error.type": "NonZeroExit"}}
    assert friendly_attrs(tool) == [
        ("command", "fastp -i a"), ("exit code", "0"), ("tool version", "0.23.4"), ("container", "img:1"), ("error type", "NonZeroExit"),
    ]
    script = {"kind": "python", "attrs": {"code.filepath": "skills/x/x.py", "process.runtime.name": "cpython",
                                          "process.runtime.version": "3.12.1", "clawbio.version": "0.7.1", "clawbio.python.packages": {}}}
    assert friendly_attrs(script) == [
        ("script path", "skills/x/x.py"), ("runtime", "cpython"), ("python version", "3.12.1"), ("clawbio version", "0.7.1"),
    ]


def test_render_lines_rejects_bad_level(snapshot):
    with pytest.raises(ValueError):
        render_lines(snapshot, 4)


def test_empty_snapshot_renders_a_hint():
    assert render_lines({"generated_at": 0, "runs": []}, 1) == ["(no runs recorded yet)"]


def test_node_visible_by_level():
    kinds = {"skill": 1, "python": 1, "step": 1, "span": 1, "event": 1, "tool": 2}
    for kind, first_level in kinds.items():
        for level in range(4):
            assert node_visible({"kind": kind}, level) is (level >= first_level)


def test_follow_events_new_nodes_and_status_changes(snapshot):
    after = snapshot
    before = copy.deepcopy(snapshot)
    before_nodes = before["runs"][0]["nodes"]
    before_nodes.pop()  # samtools not started yet
    before_nodes[3]["status"] = "running"  # bowtie2 was running
    before_nodes[3]["end"] = None
    before_nodes[0]["status"] = "running"
    before_nodes[0]["end"] = None
    lines = follow_events(before, after, tz=timezone.utc)
    # Ordered by the moment each line describes, not by tree position.
    assert lines == [
        "05:46:49 ✗ tool bowtie2 2.5.1 exit 1 (4.8 s)",
        "05:46:49 ▶ tool samtools started",
        "05:46:49 ✓ skill microbiome-host-qc 0.1.0 finished (9.9 s)",
    ]


def test_follow_events_first_sight_of_a_finished_node_reports_the_end(snapshot):
    before = {"generated_at": 0, "runs": []}
    lines = follow_events(before, snapshot, tz=timezone.utc)
    assert lines[0] == "05:46:40 ▶ run microbiome-host-qc started"
    assert lines[1] == "05:46:44 ✓ tool fastp 0.23.4 exit 0 (3.1 s)"
    assert "05:46:49 ▶ tool samtools started" in lines
    assert lines[-1] == "05:46:49 ✓ skill microbiome-host-qc 0.1.0 finished (9.9 s)"


def test_follow_events_nothing_changed(snapshot):
    assert follow_events(snapshot, snapshot, tz=timezone.utc) == []


def test_follow_events_lost(snapshot):
    before = copy.deepcopy(snapshot)
    after = copy.deepcopy(snapshot)
    after["runs"][0]["nodes"][4]["status"] = "lost"
    # A lost step is stamped with the time we noticed it (the snapshot time).
    assert follow_events(before, after, tz=timezone.utc) == ["05:46:52 ? tool samtools lost"]
