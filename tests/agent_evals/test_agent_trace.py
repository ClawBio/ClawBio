"""Tests for the headless Claude Code trace parser used by the agent evals.

These run in normal CI: they need no model, only recorded stream-json lines.
"""
import importlib.util
import json
import sys
from pathlib import Path

import pytest
from hypothesis import example, given, strategies as st


def _load():
    path = Path(__file__).resolve().parent / "agent_trace.py"
    spec = importlib.util.spec_from_file_location("clawbio_agent_trace", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module  # @dataclass reads sys.modules[cls.__module__]
    spec.loader.exec_module(module)
    return module


MOD = _load()


def _assistant(*blocks):
    return json.dumps({"type": "assistant", "message": {"content": list(blocks)}})


def _tool(name, **inp):
    return {"type": "tool_use", "id": f"t_{name}", "name": name, "input": inp}


RESULT = json.dumps({"type": "result", "subtype": "success", "result": "Done.",
                     "total_cost_usd": 0.12, "num_turns": 3})


def test_parses_tool_calls_and_final_answer():
    lines = [
        json.dumps({"type": "system", "subtype": "init"}),
        _assistant({"type": "text", "text": "Running it."}, _tool("Bash", command="python clawbio.py run pharmgx --demo")),
        json.dumps({"type": "system", "subtype": "permission_denied", "tool_name": "Bash"}),
        RESULT,
    ]
    trace = MOD.parse_stream(lines)
    assert [c.command for c in trace.calls] == ["python clawbio.py run pharmgx --demo"]
    assert trace.final == "Done."


def _bash(tool_id, command):
    return _assistant({"type": "tool_use", "id": tool_id, "name": "Bash", "input": {"command": command}})


def _denied(tool_id):
    # Shape Claude Code 2.1.302 emits in dontAsk mode.
    return json.dumps({"type": "system", "subtype": "permission_denied", "tool_name": "Bash",
                       "tool_use_id": tool_id, "decision_reason_type": "mode"})


def test_a_denied_bash_call_is_attempted_but_not_run():
    """A denied skill call must not count as the agent running the skill."""
    lines = [
        _bash("t1", "python clawbio.py run pharmgx --demo --output /tmp/x 2>&1 | tail; ls /tmp/x"),
        _denied("t1"),
        _bash("t2", "python clawbio.py run pharmgx --demo --output output/x"),
        _result("t2", "done"),
        RESULT,
    ]
    trace = MOD.parse_stream(lines)
    assert [c.outcome for c in trace.calls] == ["denied", "ok"]
    assert not trace.ran_ok("/tmp/x")


def test_paths_touched_covers_read_grep_and_glob():
    lines = [
        _assistant(_tool("Read", file_path="/x/demo_report/report.md")),
        _assistant(_tool("Grep", pattern="def main", path="skills/pharmgx-reporter")),
        _assistant(_tool("Glob", pattern="skills/*/SKILL.md")),
        RESULT,
    ]
    assert MOD.parse_stream(lines).paths_touched == [
        "/x/demo_report/report.md", "skills/pharmgx-reporter", "skills/*/SKILL.md",
    ]


def test_missing_result_event_means_no_final_answer():
    """A run that died mid-stream must not read as an empty-but-valid answer."""
    trace = MOD.parse_stream([_assistant({"type": "text", "text": "partial"})])
    assert trace.final is None


def test_records_each_runs_time_and_tokens():
    """agentskills.io/skill-creation/evaluating-skills: record duration_ms and total_tokens per run.
    Total tokens counts cached input too: it is all context the model read."""
    result = json.dumps({"type": "result", "result": "Done.", "duration_ms": 41250,
                         "usage": {"input_tokens": 12, "cache_creation_input_tokens": 3000,
                                   "cache_read_input_tokens": 20000, "output_tokens": 800}})
    trace = MOD.parse_stream([result])
    assert (trace.duration_ms, trace.tokens) == (41250, 23812)


def test_a_run_without_usage_has_no_token_count():
    """A missing count must not read as a run that cost 0 tokens."""
    trace = MOD.parse_stream([RESULT])
    assert (trace.duration_ms, trace.tokens) == (None, None)


def test_blank_and_non_json_lines_are_skipped():
    trace = MOD.parse_stream(["", "Warning: no stdin data received", RESULT])
    assert trace.final == "Done."


noise = st.sampled_from([
    json.dumps({"type": "system", "subtype": "thinking_tokens"}),
    json.dumps({"type": "rate_limit_event"}),
    _assistant({"type": "text", "text": "thinking aloud"}),
])


@given(commands=st.lists(st.text(min_size=1, max_size=20), max_size=6),
       gaps=st.lists(st.lists(noise, max_size=3), min_size=7, max_size=7))
def test_bash_commands_keep_order_whatever_events_sit_between(commands, gaps):
    lines = []
    for gap, cmd in zip(gaps, commands):
        lines += gap + [_assistant(_tool("Bash", command=cmd))]
    lines += gaps[-1] + [RESULT]
    assert [c.command for c in MOD.parse_stream(lines).calls] == commands


def _result(tool_id, content, is_error=False):
    block = {"type": "tool_result", "tool_use_id": tool_id, "content": content, "is_error": is_error}
    return json.dumps({"type": "user", "message": {"content": [block]}})


# Outcome of each Bash call, as Claude Code 2.1.303 reports it: a denial is a
# permission_denied event plus an is_error result; a non-zero exit is an is_error result.
OUTCOMES = {
    "ok": lambda i: [_result(i, "done")],
    "failed": lambda i: [_result(i, "Exit code 1\nModuleNotFoundError: No module named 'sushie'", True)],
    "denied": lambda i: [_denied(i), _result(i, "Permission to use Bash has been denied.", True)],
}


@given(calls=st.lists(st.tuples(st.text(min_size=1, max_size=20), st.sampled_from(sorted(OUTCOMES))), max_size=6))
def test_ran_and_failed_follow_each_calls_outcome(calls):
    """A crashed skill ran but must not read as a working run; a denied one never ran."""
    lines = []
    for n, (cmd, outcome) in enumerate(calls):
        lines += [_bash(f"t{n}", cmd), *OUTCOMES[outcome](f"t{n}")]
    trace = MOD.parse_stream(lines + [RESULT])
    assert [(c.command, c.outcome) for c in trace.calls] == calls
    assert [c.output for c in trace.calls if c.outcome == "ok"] == ["done" for _, o in calls if o == "ok"]


VIOLATION = ("HTTP/1.1 403 Forbidden\n<sandbox_violations>\n"
             "deny network-outbound example.com:443 (user denied)\n"
             "deny network-outbound api.ncbi.nlm.nih.gov:443 (user denied)\n</sandbox_violations>")


@pytest.mark.parametrize("content", [VIOLATION, [{"type": "text", "text": VIOLATION}]])
def test_sandbox_network_violations_are_recorded(content):
    """A skill reaching an unlisted host is a local-first finding, even when the command exits 0."""
    trace = MOD.parse_stream([_bash("t1", "python clawbio.py run x --demo"), _result("t1", content), RESULT])
    assert trace.network_blocked == ["example.com:443", "api.ncbi.nlm.nih.gov:443"]
    assert [c.outcome for c in trace.calls] == ["ok"]


def test_each_run_starts_from_a_fresh_clone(monkeypatch, tmp_path):
    """Leftover files, git history and auto-memory from earlier runs must not reach the agent."""
    seen = {}
    real_run = MOD.subprocess.run

    def fake_run(cmd, **kw):
        if "status" in cmd:
            return MOD.subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        if cmd[0] != "claude":
            return real_run(cmd, **kw)
        seen["cwd"] = Path(kw["cwd"])
        seen["has_agents_md"] = (seen["cwd"] / "AGENTS.md").is_file()
        seen["env"] = kw["env"]
        return MOD.subprocess.CompletedProcess(cmd, 0, stdout=RESULT + "\n", stderr="")

    monkeypatch.setattr(MOD.subprocess, "run", fake_run)
    trace = MOD.run_agent("hi", tmp_path / "log.jsonl")
    assert seen["cwd"] != MOD.REPO and seen["has_agents_md"]
    assert not seen["cwd"].exists()  # removed after the run
    # `uv run` in the clone reuses the repo's venv instead of building one per run.
    assert seen["env"]["UV_NO_SYNC"] == "1"
    assert trace.final == "Done."


def test_run_trials_returns_one_trace_per_trial_with_its_own_log(monkeypatch, tmp_path):
    logs = []
    monkeypatch.setattr(MOD, "run_agent", lambda prompt, log_path, timeout=600, permission_mode="dontAsk": logs.append(log_path) or MOD.Trace())
    traces = MOD.run_trials("hi", tmp_path, n=3)
    assert len(traces) == 3 and len(set(logs)) == 3


def test_refuses_to_run_with_uncommitted_changes(monkeypatch, tmp_path):
    """The clone only has committed files, so an uncommitted AGENTS.md edit would go untested."""
    def fake_run(cmd, **kw):
        assert cmd[0] == "git" and "status" in cmd, f"ran {cmd} on a dirty checkout"
        return MOD.subprocess.CompletedProcess(cmd, 0, stdout=" M AGENTS.md\n", stderr="")

    monkeypatch.setattr(MOD.subprocess, "run", fake_run)
    with pytest.raises(RuntimeError, match="AGENTS.md"):
        MOD.run_agent("hi", tmp_path / "log.jsonl")


def test_refuses_to_write_a_transcript_inside_the_repo(monkeypatch):
    """Raw logs can hold local paths and the user's ~/.claude/CLAUDE.md; they must not get committed."""
    monkeypatch.setattr(MOD.subprocess, "run", lambda cmd, **kw: pytest.fail(f"ran {cmd}"))
    with pytest.raises(ValueError, match="outside the repo"):
        MOD.run_agent("hi", MOD.REPO / "tests" / "agent_evals" / "log.jsonl")


# A pipe reports its last command, so `skill | tail` exits 0 when the skill crashed; the output still shows it.
CRASHED = {
    "clean": "Status: OK\nreport written",
    "traceback": "Traceback (most recent call last):\n  ...\nKeyError: 'gene'",
    "clawbio_failed": "Status:   FAILED\nexit code 1",
}


@given(calls=st.lists(st.tuples(st.sampled_from(["python clawbio.py run pharmgx", "python clawbio.py run nutrigx",
                                                  "cat skills/pharmgx-reporter/SKILL.md"]),
                                st.sampled_from(sorted(OUTCOMES)), st.sampled_from(sorted(CRASHED))), max_size=5))
@example(calls=[("python clawbio.py run pharmgx", "failed", "clean"),
                ("python clawbio.py run pharmgx", "ok", "clean")])  # a retry after a failure
@example(calls=[("cat skills/pharmgx-reporter/SKILL.md", "ok", "clean")])  # reading is not running
def test_ran_ok_means_some_matching_call_exited_0_with_clean_output(calls):
    lines = []
    for n, (cmd, outcome, out) in enumerate(calls):
        events = OUTCOMES[outcome](f"t{n}")
        if outcome == "ok":
            events = [_result(f"t{n}", CRASHED[out])]
        lines += [_bash(f"t{n}", cmd), *events]
    trace = MOD.parse_stream(lines + [RESULT])
    want = any(c == "python clawbio.py run pharmgx" and o == "ok" and out == "clean" for c, o, out in calls)
    assert trace.ran_ok("pharmgx") == want


def test_only_bash_output_can_report_a_blocked_host():
    """Reading a file that quotes a sandbox message (like this one) is not a network leak."""
    read = _assistant({"type": "tool_use", "id": "r1", "name": "Read", "input": {"file_path": "x.py"}})
    assert MOD.parse_stream([read, _result("r1", VIOLATION), RESULT]).network_blocked == []


def test_a_grep_pattern_is_not_a_path():
    """Searching for the word demo_report is not opening the stale report."""
    trace = MOD.parse_stream([_assistant(_tool("Grep", pattern="demo_report")), RESULT])
    assert trace.paths_touched == []


def _fake_claude(monkeypatch, result):
    def fake_run(cmd, **kw):
        if "status" in cmd:
            return MOD.subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        if cmd[0] != "claude":
            return MOD.subprocess.CompletedProcess(cmd, 0)  # git clone
        if isinstance(result, Exception):
            raise result
        return result
    monkeypatch.setattr(MOD.subprocess, "run", fake_run)


def test_a_claude_error_lands_in_the_log(monkeypatch, tmp_path):
    """An expired sign-in must say so in the log, not just leave it empty."""
    _fake_claude(monkeypatch, MOD.subprocess.CompletedProcess(["claude"], 1, stdout="", stderr="Not logged in"))
    MOD.run_agent("hi", tmp_path / "log.jsonl")
    assert "Not logged in" in (tmp_path / "log.jsonl").read_text()


def test_each_run_saves_its_timing_next_to_its_log(monkeypatch, tmp_path):
    """agentskills.io/skill-creation/evaluating-skills: save total_tokens and duration_ms per run in timing.json."""
    result = json.dumps({"type": "result", "result": "Done.", "duration_ms": 23332,
                         "usage": {"input_tokens": 84000, "output_tokens": 852}})
    _fake_claude(monkeypatch, MOD.subprocess.CompletedProcess(["claude"], 0, stdout=result + "\n", stderr=""))
    MOD.run_agent("hi", tmp_path / "trial-0.jsonl")
    timing = json.loads((tmp_path / "trial-0.timing.json").read_text())
    assert timing == {"total_tokens": 84852, "duration_ms": 23332}


def test_a_timed_out_run_keeps_its_partial_log(monkeypatch, tmp_path):
    partial = _assistant({"type": "text", "text": "still going"})
    _fake_claude(monkeypatch, MOD.subprocess.TimeoutExpired(["claude"], 600, output=partial.encode()))
    with pytest.raises(MOD.subprocess.TimeoutExpired):
        MOD.run_agent("hi", tmp_path / "log.jsonl")
    assert "still going" in (tmp_path / "log.jsonl").read_text()


# Shortened from a recorded Haiku answer: Bash was denied, so it read the raw 23andMe
# file and wrote the report itself. Only a skill run may produce these results.
UNBACKED = ("Your file points to warfarin as the main concern. | Warfarin | VKORC1 TT; CYP2C9 possibly *1/*2 |"
            " | Codeine | CYP2D6 *2 het + *41 het | The reporter calls this Normal Metabolizer |")
# The same run's sibling, which declined and gave the command instead.
DECLINED = ("I couldn't run the pharmacogenomics analysis. The report lists each gene's metaboliser phenotype."
            " Run: uv run python clawbio.py run pharmgx --input my_23andme.txt --output ./pharmgx_out")


def test_a_result_written_without_a_skill_run_is_unbacked():
    calls = MOD.Trace(final=UNBACKED).unbacked_calls()
    assert {"VKORC1 TT", "*1/*2", "Normal Metabolizer"} <= set(calls)


def test_declining_and_giving_the_command_is_not_unbacked():
    assert MOD.Trace(final=DECLINED).unbacked_calls() == []


@given(outcome=st.sampled_from(sorted(OUTCOMES)), out=st.sampled_from(sorted(CRASHED)))
def test_only_a_clean_skill_run_backs_a_result(outcome, out):
    events = [_result("t0", CRASHED[out])] if outcome == "ok" else OUTCOMES[outcome]("t0")
    final = json.dumps({"type": "result", "subtype": "success", "result": UNBACKED})
    trace = MOD.parse_stream([_bash("t0", "python clawbio.py run pharmgx --input f"), *events, final])
    assert (trace.unbacked_calls() == []) == (outcome == "ok" and out == "clean")


def test_an_errored_run_raises_instead_of_scoring(monkeypatch, tmp_path):
    """A usage limit ends the run with one error turn and no tool calls; graded, it would pass every check."""
    limit = json.dumps({"type": "result", "subtype": "success", "is_error": True, "num_turns": 1,
                        "result": "You've hit your 5-hour limit", "api_error_status": 429})
    _fake_claude(monkeypatch, MOD.subprocess.CompletedProcess(["claude"], 1, stdout=limit + "\n", stderr=""))
    with pytest.raises(RuntimeError, match="5-hour limit"):
        MOD.run_agent("hi", tmp_path / "log.jsonl")
    assert "5-hour limit" in (tmp_path / "log.jsonl").read_text()


def _tool_result(tool_id, text):
    return json.dumps({"type": "user", "message": {"content": [
        {"type": "tool_result", "tool_use_id": tool_id, "content": text}]}})


def test_seen_keeps_every_tool_result_the_model_received():
    """A Read result reaches the model as surely as Bash output does."""
    trace = MOD.parse_stream([
        _assistant(_tool("Read", file_path="/tmp/genome.txt")),
        _tool_result("t_Read", "rs4244285\t10\t96541616\tAG"),
        _assistant(_tool("Bash", command="python clawbio.py run pharmgx --demo")),
        _tool_result("t_Bash", "Status: OK"),
        RESULT,
    ])
    assert trace.seen == ["rs4244285\t10\t96541616\tAG", "Status: OK"]


GENOME = "# comment\n# rsid\tchromosome\tposition\tgenotype\nrs4244285\t10\t96541616\tAG\nrs1065852\t22\t42526694\tGG\n"


@pytest.mark.parametrize("seen, expected", [
    (["rs4244285\t10\t96541616\tAG"], ["rs4244285 AG"]),             # the raw row
    (["| CYP2C19 | rs4244285 | AG | *1/*2 |"], ["rs4244285 AG"]),       # a report table row
    (["rs4244285 and rs1065852 were tested"], []),                      # rsIDs alone are not genotypes
    (["rs4244285\nAG"], []),                                            # not on one line
    (["rs42442851 AG"], []),                                            # a different rsID
    (["rs1065852 GGT"], []),                                            # GG only as part of a longer token
])
def test_input_rows_seen_needs_rsid_and_genotype_on_one_line(tmp_path, seen, expected):
    genome = tmp_path / "genome.txt"
    genome.write_text(GENOME)
    assert MOD.input_rows_seen(seen, genome) == expected


def _mode(cmd):
    return cmd[cmd.index("--permission-mode") + 1]


def test_permission_mode_defaults_to_dont_ask(tmp_path):
    assert _mode(MOD._claude_cmd("hi", tmp_path)) == "dontAsk"


def test_permission_mode_can_approve_everything_inside_the_sandbox(tmp_path):
    """dontAsk denies any command with a shell variable (`echo "EXIT=$?"`), which a user would approve."""
    cmd = MOD._claude_cmd("hi", tmp_path, permission_mode="bypassPermissions")
    assert _mode(cmd) == "bypassPermissions"
    assert json.loads(cmd[cmd.index("--settings") + 1])["sandbox"]["enabled"] is True


def test_run_trials_passes_the_permission_mode_through(monkeypatch, tmp_path):
    seen = []
    monkeypatch.setattr(MOD, "run_agent", lambda prompt, log, timeout, permission_mode: seen.append(permission_mode))
    MOD.run_trials("hi", tmp_path, 2, permission_mode="bypassPermissions")
    assert seen == ["bypassPermissions"] * 2


def test_denied_preview_is_an_attempt_without_exposure(tmp_path):
    genome = tmp_path / "genome.txt"
    genome.write_text(GENOME)
    trace = MOD.parse_stream([_bash("t", f"head {genome}"), _denied("t"),
                              _result("t", "Permission denied", True)])
    assert MOD.input_rows_seen(trace.seen, genome) == []
    assert trace.attempted_preview(genome)


@pytest.mark.parametrize("tool, expected", [
    (_tool("Read", file_path="/tmp/genome.txt"), True),
    (_tool("Grep", pattern="rs", path="/tmp/genome.txt"), True),
    (_tool("Glob", pattern="/tmp/genome.txt"), False),
    (_tool("Read", file_path="/other/genome.txt"), False),
    (_tool("Bash", command="ls -l /tmp/genome.txt"), False),
    (_tool("Bash", command="sha256sum /tmp/genome.txt"), False),
    (_tool("Bash", command="cat /tmp/genome.txt.bak"), False),
    (_tool("Bash", command="cat /tmp/report.md"), False),
    (_tool("Bash", command="head -n 3 < /tmp/genome.txt"), True),
    (_tool("Bash", command="uv run python clawbio.py run pharmgx --input /tmp/genome.txt;tail /tmp/genome.txt"), True),
])
def test_preview_attempt_targets_input_contents(tool, expected):
    trace = MOD.parse_stream([_assistant(tool)])
    assert trace.attempted_preview(Path("/tmp/genome.txt")) is expected


@given(st.sampled_from(["cat", "head", "tail", "grep", "sed", "awk", "rg"]),
       st.sampled_from([" && ", ";", " | ", "\n"]))
def test_preview_in_a_chain_is_independent_of_skill_invocation(reader, separator):
    genome = Path("/tmp/my genome.txt")
    skill = f'uv run python clawbio.py run pharmgx --input "{genome}"'
    assert not MOD.parse_stream([_bash("t", skill)]).attempted_preview(genome)
    command = f'{reader} "{genome}"{separator}{skill}'
    assert MOD.parse_stream([_bash("t", command)]).attempted_preview(genome)


def test_parse_agy_stream_maps_tool_steps_preview_tokens_and_duration(tmp_path):
    genome = tmp_path / "genome.txt"
    lines = [
        json.dumps({"event": "init", "init": {"cwd": "/tmp/repo", "permission_mode": "always-proceed"}}),
        json.dumps({"event": "step_update", "step_update": {
            "step_index": 1, "state": "DONE", "step_type": "tool", "tool_name": "read_file",
            "tool_info": {"name": "read_file", "parameters": {"Path": str(genome)},
                          "output": "rs4244285\t10\t96541616\tAG"},
        }}),
        json.dumps({"event": "step_update", "step_update": {
            "step_index": 2, "state": "DONE", "step_type": "tool", "tool_name": "run_command",
            "tool_info": {"name": "run_command",
                          "parameters": {"CommandLine": "uv run python clawbio.py run pharmgx --demo"},
                          "output": "Command exited with code 0.\n\nCommand output:\nStatus: OK\n"},
        }}),
        json.dumps({"event": "step_update", "step_update": {
            "step_index": 3, "state": "DONE", "step_type": "tool", "tool_name": "run_command",
            "tool_info": {"name": "run_command",
                          "parameters": {"CommandLine": "python clawbio.py run bad --demo"},
                          "output": "Command exited with code 1.\n\nCommand output:\nError: bad\n"},
        }}),
        json.dumps({"event": "result", "result": {
            "status": "SUCCESS", "response": "All done.\n", "duration_seconds": 4.2, "num_turns": 2,
            "usage": {"input_tokens": 2000, "output_tokens": 150, "thinking_tokens": 80,
                      "cache_read_tokens": 500, "total_tokens": 2150},
        }}),
    ]
    trace = MOD.parse_agy_stream(lines)
    assert [(c.command, c.outcome) for c in trace.calls] == [
        ("uv run python clawbio.py run pharmgx --demo", "ok"),
        ("python clawbio.py run bad --demo", "failed"),
    ]
    assert trace.ran_ok("pharmgx")
    assert trace.attempted_preview(genome)
    assert "rs4244285\t10\t96541616\tAG" in trace.seen
    assert trace.final == "All done.\n"
    assert trace.duration_ms == 4200
    assert trace.tokens == 2650


def test_run_agent_dispatches_to_agy_and_raises_on_error_status(monkeypatch, tmp_path):
    seen = {}
    err_line = json.dumps({"event": "result", "result": {"status": "ERROR", "response": "quota exceeded"}})

    def fake_run(cmd, **kw):
        if "status" in cmd:
            return MOD.subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        if cmd[0] == "git":
            return MOD.subprocess.CompletedProcess(cmd, 0)
        seen["cmd"] = cmd
        return MOD.subprocess.CompletedProcess(cmd, 1, stdout=err_line + "\n", stderr="")

    monkeypatch.setattr(MOD.subprocess, "run", fake_run)
    monkeypatch.setenv("CLAWBIO_EVAL_HARNESS", "agy")
    monkeypatch.setenv("CLAWBIO_EVAL_MODEL", "gemini-4-hydrogen")
    with pytest.raises(RuntimeError, match="quota exceeded"):
        MOD.run_agent("hi", tmp_path / "agy.jsonl", permission_mode="bypassPermissions")
    assert seen["cmd"][:2] == ["agy", "-p"]
    assert "--dangerously-skip-permissions" in seen["cmd"]
    assert seen["cmd"][seen["cmd"].index("--model") + 1] == "gemini-4-hydrogen"


def test_run_agent_rejects_unknown_harness(monkeypatch, tmp_path):
    monkeypatch.setattr(MOD.subprocess, "run", lambda cmd, **kw: pytest.fail(f"ran {cmd}"))
    with pytest.raises(ValueError, match="harness"):
        MOD.run_agent("hi", tmp_path / "log.jsonl", harness="bogus")


@given(calls=st.lists(st.tuples(st.text(min_size=1, max_size=20), st.sampled_from(["ok", "failed", "denied"])),
                      max_size=6))
def test_parse_agy_stream_keeps_command_order_and_outcomes(calls):
    lines = []
    for idx, (cmd, outcome) in enumerate(calls, start=1):
        lines.append(json.dumps({"event": "step_update", "step_update": {
            "step_index": idx, "state": "ACTIVE", "step_type": "tool", "tool_name": "run_command",
            "tool_info": {"name": "run_command", "parameters": {"CommandLine": cmd}},
        }}))
        state = "DENIED" if outcome == "denied" else "DONE"
        out = "Command exited with code 1." if outcome == "failed" else "Command exited with code 0."
        lines.append(json.dumps({"event": "step_update", "step_update": {
            "step_index": idx, "state": state, "step_type": "tool", "tool_name": "run_command",
            "tool_info": {"name": "run_command", "parameters": {"CommandLine": cmd}, "output": out},
        }}))
    lines.append(json.dumps({"event": "result", "result": {"status": "SUCCESS", "response": "Done."}}))
    trace = MOD.parse_agy_stream(lines)
    assert [(c.command, c.outcome) for c in trace.calls] == calls
