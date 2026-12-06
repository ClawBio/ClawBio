"""`clawbio observe` command line (work package 4.6), observe side only."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from clawbio.observe import cli, web

TRACE_A = "a" * 32
TRACE_B = "b" * 32


def _rec(name, span_id, *, trace, offset=0, parent=None, status="OK", **attrs):
    rec = {
        "timestamp": f"2026-12-05T12:00:{offset:02d}+00:00", "event": name, "trace_id": trace,
        "span_id": span_id, "duration_ms": 1200.0, "status": status,
    }
    if parent:
        rec["parent_span_id"] = parent
    rec.update(attrs)
    return rec


@pytest.fixture
def log(tmp_path) -> Path:
    path = tmp_path / "audit.jsonl"
    records = [
        _rec("skill_run", "s1", trace=TRACE_A, offset=0, **{"gen_ai.agent.id": "pharmgx", "gen_ai.agent.version": "0.2.0"}),
        _rec("execute_tool fastp", "t1", trace=TRACE_A, offset=1, parent="s1", **{"tool.name": "fastp", "exit_code": 0, "clawbio.tool.version": "0.23.4"}),
        _rec("skill_run", "s2", trace=TRACE_B, offset=30, status="ERROR", **{"gen_ai.agent.id": "microbiome-stats"}),
    ]
    path.write_text("".join(json.dumps(r) + "\n" for r in records), encoding="utf-8")
    return path


def test_plain_prints_the_tree_at_default_level(log, capsys):
    assert cli.main(["--plain", "--log", str(log)]) == 0
    out = capsys.readouterr().out.splitlines()
    assert out[0].startswith("✗ microbiome-stats")
    assert any(line.lstrip().startswith("✓ pharmgx") for line in out)
    assert any("tool  fastp 0.23.4  exit 0" in line for line in out), "default level shows tools"


def test_plain_level_limit_and_trace(log, capsys):
    assert cli.main(["--plain", "--level", "0", "--log", str(log)]) == 0
    out = capsys.readouterr().out.splitlines()
    assert len(out) == 2 and not any("fastp" in line for line in out)

    assert cli.main(["--plain", "--limit", "1", "--log", str(log)]) == 0
    out = capsys.readouterr().out
    assert "microbiome-stats" in out and "pharmgx" not in out

    assert cli.main(["--plain", "--trace", TRACE_A[:12], "--log", str(log)]) == 0
    out = capsys.readouterr().out
    assert "pharmgx" in out and "microbiome-stats" not in out


def test_plain_uses_env_log_when_no_flag(log, capsys, monkeypatch):
    monkeypatch.setenv("CLAWBIO_AUDIT_LOG", str(log))
    assert cli.main(["--plain"]) == 0
    assert "pharmgx" in capsys.readouterr().out


def test_plain_with_missing_log_says_so(tmp_path, capsys):
    assert cli.main(["--plain", "--log", str(tmp_path / "none.jsonl")]) == 0
    assert "(no runs recorded yet)" in capsys.readouterr().out


def test_bad_level_is_a_usage_error(log, capsys):
    assert cli.main(["--plain", "--level", "7", "--log", str(log)]) == 2
    assert "level" in capsys.readouterr().err


def test_export_latest_writes_a_self_contained_file(log, tmp_path):
    target = tmp_path / "run.html"
    assert cli.main(["export", "--latest", "-o", str(target), "--log", str(log)]) == 0
    html = target.read_text(encoding="utf-8")
    assert "window.__CLAWBIO_TRACE__" in html
    embedded = re.search(r"window\.__CLAWBIO_TRACE__\s*=\s*(.*?);\s*</script>", html, re.S).group(1)
    data = json.loads(embedded)
    assert [r["label"] for r in data["runs"]] == ["microbiome-stats"], "--latest exports one run"
    assert str(tmp_path) not in html


def test_export_trace_and_keep_paths(log, tmp_path):
    out = tmp_path / "out-dir"
    out.mkdir()
    (out / "report.md").write_text("# r\n", encoding="utf-8")
    with log.open("a", encoding="utf-8") as f:
        f.write(json.dumps(_rec("skill_run", "s3", trace="c" * 32, offset=40, **{"gen_ai.agent.id": "x", "output.value": str(out)})) + "\n")
    target = tmp_path / "run.html"
    assert cli.main(["export", "--trace", "cccc", "-o", str(target), "--log", str(log)]) == 0
    assert str(out / "report.md") not in target.read_text(encoding="utf-8")
    assert cli.main(["export", "--trace", "cccc", "-o", str(target), "--keep-paths", "--log", str(log)]) == 0
    assert str(out / "report.md") in target.read_text(encoding="utf-8")


def test_export_needs_latest_or_trace(log, tmp_path, capsys):
    assert cli.main(["export", "-o", str(tmp_path / "x.html"), "--log", str(log)]) == 2
    assert cli.main(["export", "--latest", "--trace", "aa", "-o", str(tmp_path / "x.html"), "--log", str(log)]) == 2


def test_export_unknown_trace_fails_cleanly(log, tmp_path, capsys):
    target = tmp_path / "x.html"
    assert cli.main(["export", "--trace", "ffff", "-o", str(target), "--log", str(log)]) == 1
    assert not target.exists()
    assert "no run" in capsys.readouterr().err.lower()


def test_follow_prints_state_then_new_events(log, capsys):
    appended = {"done": False}

    def on_poll(count):
        if not appended["done"]:
            appended["done"] = True
            with log.open("a", encoding="utf-8") as f:
                f.write(json.dumps(_rec("skill_run", "s9", trace="9" * 32, offset=50, **{"gen_ai.agent.id": "late"})) + "\n")

    assert cli.main(["--follow", "--level", "1", "--log", str(log)], max_polls=3, poll_interval=0.0, on_poll=on_poll) == 0
    out = capsys.readouterr().out.splitlines()
    assert out[0].startswith("✗ microbiome-stats")
    assert out[-1].endswith("✓ skill late finished (1.2 s)")
    assert not any("fastp" in line for line in out)


def test_default_mode_is_follow_without_a_tty(log, capsys, monkeypatch):
    monkeypatch.setattr(cli, "_stdout_is_tty", lambda: False)
    assert cli.main(["--log", str(log)], max_polls=0) == 0
    assert "pharmgx" in capsys.readouterr().out


def test_default_mode_on_a_tty_falls_back_to_follow(log, capsys, monkeypatch):
    monkeypatch.setattr(cli, "_stdout_is_tty", lambda: True)
    assert cli.main(["--log", str(log)], max_polls=0) == 0
    assert "pharmgx" in capsys.readouterr().out


def test_web_passes_port_and_browser_flag(log, monkeypatch):
    calls = []

    def fake_serve(store, port=8765, open_browser=True, host="127.0.0.1"):
        calls.append((store.audit_path, port, open_browser, host))
        return 0

    monkeypatch.setattr(web, "serve", fake_serve)
    assert cli.main(["--web", "--port", "9999", "--no-browser", "--log", str(log)]) == 0
    assert calls == [(log, 9999, False, "127.0.0.1")]
    assert cli.main(["--web", "--log", str(log)]) == 0
    assert calls[-1][1:] == (8765, True, "127.0.0.1")


def test_modes_are_exclusive(log, capsys):
    assert cli.main(["--plain", "--web", "--log", str(log)]) == 2


def test_help_lists_the_flags(capsys):
    with pytest.raises(SystemExit) as exc:
        cli.main(["--help"])
    assert exc.value.code == 0
    text = capsys.readouterr().out
    for flag in ("--plain", "--follow", "--web", "--level", "--limit", "--trace", "--port", "--no-browser", "--log", "export"):
        assert flag in text


# Wiring into the main `clawbio` command ------------------------------------


def test_clawbio_help_lists_observe(monkeypatch, capsys):
    from clawbio import cli as clawbio_cli

    monkeypatch.setattr("sys.argv", ["clawbio", "--help"])
    with pytest.raises(SystemExit):
        clawbio_cli.main()
    assert "observe" in capsys.readouterr().out


def test_clawbio_observe_is_dispatched_with_its_arguments(monkeypatch):
    from clawbio import cli as clawbio_cli
    from clawbio.observe import cli as observe_cli

    seen = []
    monkeypatch.setattr(observe_cli, "main", lambda argv: seen.append(argv) or 0)
    monkeypatch.setattr("sys.argv", ["clawbio", "observe", "--plain", "--level", "3"])
    with pytest.raises(SystemExit) as exit_info:
        clawbio_cli.main()
    assert exit_info.value.code == 0
    assert seen == [["--plain", "--level", "3"]]


# --- claude-hook ------------------------------------------------------------------


def test_claude_hook_prints_snippet_and_privacy_note(capsys):
    from clawbio.observe import claude_hook
    assert cli.main(["claude-hook"]) == 0
    out = capsys.readouterr().out
    snippet = json.loads(out[out.index("{"):out.rindex("}") + 1])
    entry = snippet["hooks"]["UserPromptSubmit"][0]["hooks"][0]
    assert entry["type"] == "command"
    assert entry["command"] == f"python3 {Path(claude_hook.__file__).resolve()}"
    assert "locally" in out and "remove the hook" in out.lower()


def test_claude_hook_install_creates_merges_and_is_idempotent(tmp_path, capsys):
    settings = tmp_path / ".claude" / "settings.json"
    assert cli.main(["claude-hook", "--install", str(settings)]) == 0
    data = json.loads(settings.read_text(encoding="utf-8"))
    assert len(data["hooks"]["UserPromptSubmit"]) == 1
    assert "added" in capsys.readouterr().out.lower()
    # existing keys and other hooks survive, and a second install changes nothing
    data["permissions"] = {"allow": ["Bash(ls)"]}
    data["hooks"]["Stop"] = [{"hooks": [{"type": "command", "command": "echo bye"}]}]
    data["hooks"]["UserPromptSubmit"].insert(0, {"hooks": [{"type": "command", "command": "echo other"}]})
    settings.write_text(json.dumps(data), encoding="utf-8")
    assert cli.main(["claude-hook", "--install", str(settings)]) == 0
    assert "already" in capsys.readouterr().out.lower()
    after = json.loads(settings.read_text(encoding="utf-8"))
    assert after["permissions"] == {"allow": ["Bash(ls)"]}
    assert after["hooks"]["Stop"] == data["hooks"]["Stop"]
    assert len(after["hooks"]["UserPromptSubmit"]) == 2
    assert after["hooks"]["UserPromptSubmit"][0]["hooks"][0]["command"] == "echo other"


def test_claude_hook_install_refuses_invalid_json(tmp_path, capsys):
    settings = tmp_path / "settings.json"
    settings.write_text("{not json", encoding="utf-8")
    assert cli.main(["claude-hook", "--install", str(settings)]) == 1
    assert settings.read_text(encoding="utf-8") == "{not json"
