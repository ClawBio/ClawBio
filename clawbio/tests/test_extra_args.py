"""Tests for how ``run_skill`` forwards extra args to a skill.

Extra args reach the skill unchanged and in order; the skill's own argparse
accepts or refuses them. The runner removes only the flags it sets itself
(``--input``, ``--output``, ``--demo``) and makes path-valued flags absolute,
because the skill runs with its own folder as the working directory.
These tests pin the argv handed to ``subprocess.run``.
"""
from __future__ import annotations

import types

import pytest
from hypothesis import given, settings, strategies as st

from clawbio import cli


def _forwarded_cmd(monkeypatch, tmp_path, skill, extra_args):
    """Run ``skill`` with ``extra_args``; return the argv given to subprocess.run."""
    captured: dict[str, list[str]] = {}

    def fake_run(cmd, *args, **kwargs):
        captured["cmd"] = list(cmd)
        return types.SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(cli.subprocess, "run", fake_run)
    result = cli.run_skill(skill, demo=True, output_dir=str(tmp_path / "out"), extra_args=list(extra_args))
    assert "cmd" in captured, f"subprocess.run was never reached: {result['stderr']}"
    return captured["cmd"]


SKILLS_UNDER_TEST = ["pharmgx", "prs", "bigquery", "clinpgx"]


@pytest.mark.parametrize("skill", SKILLS_UNDER_TEST)
def test_any_flag_reaches_the_skill_with_its_value(monkeypatch, tmp_path, skill):
    """The skill's argparse, not the runner, decides whether a flag exists."""
    cmd = _forwarded_cmd(monkeypatch, tmp_path, skill, ["--some-flag", "value"])
    assert cmd[-2:] == ["--some-flag", "value"]


def test_unregistered_folder_forwards_a_flag_beyond_the_standard_three(monkeypatch, tmp_path):
    """ancestry-risk-profiler has no SKILLS entry, yet its own --ancestry must reach it."""
    cmd = _forwarded_cmd(monkeypatch, tmp_path, "ancestry-risk-profiler", ["--ancestry", "EUR"])
    assert cmd[-2:] == ["--ancestry", "EUR"]


@pytest.mark.parametrize("skill", SKILLS_UNDER_TEST)
def test_runner_owned_flags_cannot_be_overridden(monkeypatch, tmp_path, skill):
    cmd = _forwarded_cmd(
        monkeypatch,
        tmp_path,
        skill,
        ["--input", "/etc/passwd", "--output=/tmp/evil", "--demo"],
    )
    assert "/etc/passwd" not in cmd
    assert "/tmp/evil" not in " ".join(cmd)
    assert cmd.count("--output") == 1 and cmd[cmd.index("--output") + 1] == str(tmp_path / "out")
    assert cmd.count("--demo") <= 1


def test_blocked_demo_does_not_swallow_next_flag(monkeypatch, tmp_path):
    cmd = _forwarded_cmd(monkeypatch, tmp_path, "clinpgx", ["--demo", "--gene", "CYP2D6"])
    assert cmd[cmd.index("--gene") + 1] == "CYP2D6"


def test_blocked_flag_after_first_position_skips_only_itself(monkeypatch, tmp_path):
    cmd = _forwarded_cmd(monkeypatch, tmp_path, "clinpgx", ["--no-cache", "--output=/tmp/evil", "--gene", "CYP2D6"])
    assert cmd[-3:] == ["--no-cache", "--gene", "CYP2D6"]


@pytest.mark.parametrize("extra", [["--reference", "ref.fa"], ["--reference=ref.fa"]])
def test_path_flag_value_is_made_absolute(monkeypatch, tmp_path, extra):
    """The skill runs from its own folder, so a relative path must be resolved against the caller's cwd."""
    monkeypatch.chdir(tmp_path)
    cmd = _forwarded_cmd(monkeypatch, tmp_path, "harmonize", extra)
    assert str((tmp_path / "ref.fa").resolve()) in " ".join(cmd)


# Tokens for clinpgx, leaving out the runner-owned flags tested above.
_TOKENS = st.sampled_from(["--gene", "--drug=warfarin", "--no-cache", "--bogus", "CYP2D6", "x"])


@settings(deadline=None)
@given(st.lists(_TOKENS, max_size=6))
def test_every_token_reaches_the_skill_in_order(tmp_path_factory, extra_args):
    """No silent drop and no reordering for any token the runner does not own."""
    tmp_path = tmp_path_factory.mktemp("run")
    with pytest.MonkeyPatch.context() as monkeypatch:
        cmd = _forwarded_cmd(monkeypatch, tmp_path, "clinpgx", extra_args)
    assert cmd[len(cmd) - len(extra_args):] == extra_args
