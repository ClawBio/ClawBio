"""Offline contract for the opt-in PharmGx launcher. No Claude login required."""
import importlib.util
import json
from pathlib import Path

import pytest
from hypothesis import given, strategies as st

spec = importlib.util.spec_from_file_location("pharmgx_launch", Path(__file__).with_name("pharmgx_launch.py"))
assert spec and spec.loader
launch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(launch)


def test_context_keeps_safety_and_formats():
    focused = launch.context()
    full = launch.context(full=True)
    for heading in ("## Safety Boundaries", "## Input Formats", "## Safety\n"):
        assert heading in focused
    for heading in ("## Git Workflow", "## Citations"):
        assert heading in full and heading not in focused
    assert len(focused) < len(full)


@given(st.text(alphabet="abc #", min_size=1))
def test_section_stops_at_next_heading(text):
    doc = f"## Safety\nBody: {text}\n### Note\nKeep\n## Other\nHidden"
    assert launch.section(doc, "Safety") == f"## Safety\nBody: {text}\n### Note\nKeep\n"


def test_missing_section_fails_closed():
    with pytest.raises(ValueError, match="Safety"):
        launch.section("## Safety Notes\n", "Safety")


def test_sealed_run_returns_verified_path(tmp_path):
    source = tmp_path / "private input.txt"
    source.write_text("# rsid\tchromosome\tposition\tgenotype\nrs4244285\t10\t96541616\tAG\n")
    dest = tmp_path / "nested" / "output"
    prompts = []

    def ask(prompt):
        prompts.append(prompt)
        return "RUN pharmgx" if len(prompts) == 1 else "results/report.md"

    report = launch.run(source, dest, ask)
    assert report == dest / "report.md" and report.stat().st_size
    assert len(prompts) == 2
    assert str(tmp_path) not in "".join(prompts)
    assert source.read_text() not in "".join(prompts)
    assert report.read_text() not in "".join(prompts)


def test_no_execution_on_unexpected_response(tmp_path):
    dest = tmp_path / "output"
    with pytest.raises(ValueError, match="action"):
        launch.run(Path(__file__), dest, lambda _: "RUN pharmgx --demo")
    assert not dest.exists()


def test_no_stale_report(tmp_path):
    (tmp_path / "report.md").write_text("old")
    with pytest.raises(FileExistsError):
        launch.run(Path(__file__), tmp_path, lambda _: "RUN pharmgx")


def test_no_delivery_on_missing_report(tmp_path, monkeypatch):
    def stub(*args, **kwargs):
        return json.dumps({"success": True, "sealed": True})

    monkeypatch.setattr(launch.subprocess, "check_output", stub)
    with pytest.raises(RuntimeError, match="report"):
        launch.run(Path(__file__), tmp_path / "new", lambda _: "RUN pharmgx")


def test_usage_is_per_turn_but_cost_is_cumulative(tmp_path, monkeypatch, capsys):
    dest = tmp_path / "results"
    monkeypatch.setattr(launch.sys, "argv", ["launch", "--input", __file__, "--output", str(dest)])

    def stub(cmd, **kwargs):
        if cmd[0] != "claude":
            (dest / "report.md").write_text("report")
            return json.dumps({"success": True, "sealed": True})
        assert cmd[cmd.index("--tools") + 1] == ""
        delivery = "--resume" in cmd
        if delivery:
            assert cmd[-1] == "session"
        return json.dumps({
            "result": "results/report.md" if delivery else "RUN pharmgx",
            "session_id": "session",
            "usage": {"input_tokens": 1, "output_tokens": 2, "cache_creation_input_tokens": 3,
                      "cache_read_input_tokens": 4},
            "total_cost_usd": 0.03 if delivery else 0.02,
        })

    monkeypatch.setattr(launch.subprocess, "check_output", stub)
    launch.main()
    result = json.loads(capsys.readouterr().out)
    assert result["total_tokens"] == 20
    assert result["cost_usd"] == 0.03
