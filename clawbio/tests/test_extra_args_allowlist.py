"""Tests for the INT-001 extra-args allowlist in ``run_skill``.

A flag outside a skill's ``allowed_extra_flags``, or a stray value, refuses the
run: it is never dropped silently, because a run without the user's option can
still exit 0 with the wrong answer. Runner-owned flags (``--input``,
``--output``, ``--demo``) are still dropped, since the runner sets them itself.
These tests pin the argv handed to ``subprocess.run``.
"""
from __future__ import annotations

import types

import pytest
from hypothesis import given, settings, strategies as st

from clawbio import cli


def _run(monkeypatch, tmp_path, skill, extra_args):
    """Run ``skill`` with ``extra_args``; return (result, argv given to subprocess.run or None)."""
    captured: dict[str, list[str]] = {}

    def fake_run(cmd, *args, **kwargs):
        captured["cmd"] = list(cmd)
        return types.SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(cli.subprocess, "run", fake_run)
    result = cli.run_skill(skill, demo=True, output_dir=str(tmp_path / "out"), extra_args=list(extra_args))
    return result, captured.get("cmd")


def _forwarded_cmd(monkeypatch, tmp_path, skill, extra_args):
    result, cmd = _run(monkeypatch, tmp_path, skill, extra_args)
    assert cmd is not None, f"subprocess.run was never reached: {result['stderr']}"
    return cmd


def _refusal(monkeypatch, tmp_path, skill, extra_args):
    result, cmd = _run(monkeypatch, tmp_path, skill, extra_args)
    assert cmd is None, f"the skill ran without some of {extra_args!r}: {cmd!r}"
    assert result["success"] is False
    return result["stderr"]


# pharmgx has an empty allowlist, prs a value-taking one, bigquery has valueless flags.
SKILLS_UNDER_TEST = ["pharmgx", "prs", "bigquery", "clinpgx"]


@pytest.mark.parametrize("skill", SKILLS_UNDER_TEST)
def test_unlisted_flag_refuses_the_run(monkeypatch, tmp_path, skill):
    message = _refusal(monkeypatch, tmp_path, skill, ["--not-a-real-flag", "evil-value"])
    assert "--not-a-real-flag" in message
    assert "SKILL.md" in message


def test_refusal_never_echoes_the_dropped_value(monkeypatch, tmp_path):
    """The value may be a patient path or sample ID: name the flag, not what followed it."""
    message = _refusal(monkeypatch, tmp_path, "clinpgx", ["--bogus", "/data/patient-42.vcf"])
    assert "patient-42" not in message


def test_unregistered_folder_refuses_a_flag_beyond_the_standard_three(monkeypatch, tmp_path):
    """ancestry-risk-profiler has no SKILLS entry: --ancestry EUR used to vanish and the demo ran as SAS."""
    message = _refusal(monkeypatch, tmp_path, "ancestry-risk-profiler", ["--ancestry", "EUR"])
    assert "--ancestry" in message
    assert "ancestry-risk-profiler" in message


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


def test_allowed_value_flag_forwarded_with_its_value(monkeypatch, tmp_path):
    cmd = _forwarded_cmd(monkeypatch, tmp_path, "clinpgx", ["--gene", "CYP2D6"])
    assert cmd[cmd.index("--gene") + 1] == "CYP2D6"


def test_allowed_flag_beside_an_unlisted_one_still_refuses(monkeypatch, tmp_path):
    message = _refusal(monkeypatch, tmp_path, "clinpgx", ["--gene", "CYP2D6", "--bogus", "x"])
    assert "--bogus" in message


def test_allowed_equals_form_forwarded(monkeypatch, tmp_path):
    cmd = _forwarded_cmd(monkeypatch, tmp_path, "clinpgx", ["--gene=CYP2D6"])
    assert "--gene=CYP2D6" in cmd


def test_blocked_demo_does_not_swallow_next_flag(monkeypatch, tmp_path):
    cmd = _forwarded_cmd(monkeypatch, tmp_path, "clinpgx", ["--demo", "--gene", "CYP2D6"])
    assert cmd[cmd.index("--gene") + 1] == "CYP2D6"


def test_blocked_flag_after_first_position_skips_only_itself(monkeypatch, tmp_path):
    cmd = _forwarded_cmd(monkeypatch, tmp_path, "clinpgx", ["--no-cache", "--output=/tmp/evil", "--gene", "CYP2D6"])
    assert cmd[cmd.index("--gene") + 1] == "CYP2D6"


def test_valueless_flag_forwarded_without_the_next_token(monkeypatch, tmp_path):
    cmd = _forwarded_cmd(monkeypatch, tmp_path, "bigquery", ["--dry-run"])
    assert "--dry-run" in cmd


def test_stray_value_after_a_valueless_flag_refuses(monkeypatch, tmp_path):
    message = _refusal(monkeypatch, tmp_path, "bigquery", ["--dry-run", "swallowed"])
    assert "unexpected value" in message


# Tokens for clinpgx, leaving out the runner-owned flags tested above.
_CLINPGX_TOKENS = st.sampled_from(["--gene", "--drug=warfarin", "--no-cache", "--bogus", "CYP2D6", "x"])


@settings(deadline=None)
@given(st.lists(_CLINPGX_TOKENS, max_size=6))
def test_every_token_is_forwarded_or_the_run_is_refused(tmp_path_factory, extra_args):
    """No silent drop: either every token reaches the skill, in order, or nothing runs."""
    tmp_path = tmp_path_factory.mktemp("run")
    with pytest.MonkeyPatch.context() as monkeypatch:
        result, cmd = _run(monkeypatch, tmp_path, "clinpgx", extra_args)
    if cmd is None:
        assert result["success"] is False
    else:
        assert cmd[len(cmd) - len(extra_args):] == extra_args


def test_fine_mapping_forwards_its_analysis_flags(monkeypatch, tmp_path):
    """Unregistered, `clawbio run fine-mapping` took only --input/--output/--demo, so an agent
    asked for 99% coverage ran fine_mapping.py directly and the run left no skill_run span."""
    flags = ["--coverage", "0.99", "--max-signals", "3", "--min-purity", "0.8",
             "--sumstats", "gwas.tsv", "--ld", "ld.npy", "--no-figures"]
    cmd = _forwarded_cmd(monkeypatch, tmp_path, "fine-mapping", flags)
    assert cmd[-len(flags):] == flags
