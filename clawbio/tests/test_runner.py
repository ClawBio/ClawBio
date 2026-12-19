from __future__ import annotations

import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

import pytest
from hypothesis import given
from hypothesis import strategies as st

# The runner engine lives in clawbio.cli; import it directly so monkeypatching
# its subprocess attribute affects run_skill's behaviour.
from clawbio import cli as clawbio_runner

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def test_run_skill_passes_absolute_output_to_subprocess(monkeypatch, tmp_path):
    captured: dict[str, object] = {}

    class Proc:
        returncode = 0
        stdout = ""
        stderr = ""

    def fake_run(cmd, capture_output, text, timeout, cwd, env=None):
        captured["cmd"] = cmd
        captured["cwd"] = cwd
        return Proc()

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(clawbio_runner.subprocess, "run", fake_run)

    result = clawbio_runner.run_skill(
        skill_name="gwas",
        output_dir="relative_gwas_output",
        extra_args=["--rsid", "rs861539", "--no-cache"],
    )

    expected_output = tmp_path / "relative_gwas_output"
    assert result["success"] is True
    assert result["output_dir"] == str(expected_output)
    cmd = captured["cmd"]
    assert cmd[cmd.index("--output") + 1] == str(expected_output)
    assert captured["cwd"] == str(PROJECT_ROOT / "skills" / "gwas-lookup")


def test_run_skill_passes_absolute_relative_input_to_subprocess(monkeypatch, tmp_path):
    captured: dict[str, object] = {}

    class Proc:
        returncode = 0
        stdout = ""
        stderr = ""

    def fake_run(cmd, capture_output, text, timeout, cwd, env=None):
        captured["cmd"] = cmd
        captured["cwd"] = cwd
        return Proc()

    samplesheet = tmp_path / "samplesheet.csv"
    samplesheet.write_text("patient,sample,lane,fastq_1,fastq_2\n", encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(clawbio_runner.subprocess, "run", fake_run)

    result = clawbio_runner.run_skill(
        skill_name="sarek-pipeline",
        input_path="samplesheet.csv",
        output_dir=str(tmp_path / "sarek_out"),
        extra_args=["--check", "--no-banner"],
    )

    assert result["success"] is True
    cmd = captured["cmd"]
    assert cmd[cmd.index("--input") + 1] == str(samplesheet)
    assert captured["cwd"] == str(PROJECT_ROOT / "skills" / "nfcore-sarek-wrapper")


def _run_gwas(monkeypatch, tmp_path, returncode, stderr="boom"):
    class Proc:
        stdout = ""

    Proc.returncode = returncode
    Proc.stderr = stderr
    monkeypatch.setattr(clawbio_runner.subprocess, "run", lambda *a, **k: Proc())
    clawbio_runner.run_skill(skill_name="gwas", output_dir=str(tmp_path / "out"), extra_args=["--rsid", "rs861539"])
    log = Path(os.environ["CLAWBIO_AUDIT_LOG"])
    return [json.loads(line) for line in log.read_text().splitlines()]


def test_run_skill_writes_an_audit_record(monkeypatch, tmp_path):
    (record,) = _run_gwas(monkeypatch, tmp_path, 0)
    assert record["event"] == "skill_run"
    assert record["gen_ai.agent.id"] == "gwas"
    assert record["status"] == "OK"
    assert record["output.value"] == str(tmp_path / "out")


def test_run_skill_records_the_flags_it_forwarded(monkeypatch, tmp_path):
    (record,) = _run_gwas(monkeypatch, tmp_path, 0)
    assert record["clawbio.parameter.rsid"] == "rs861539"


def test_run_skill_audit_record_marks_a_failed_run(monkeypatch, tmp_path):
    (record,) = _run_gwas(monkeypatch, tmp_path, 2)
    assert record["status"] == "ERROR"
    assert "2" in record["error"]


def _traceback(last_line):
    return (
        "Traceback (most recent call last):\n"
        '  File "gwas_lookup.py", line 1, in <module>\n'
        f"{last_line}\n"
        "\n"
    )


def test_run_skill_audit_record_says_why_a_run_failed(monkeypatch, tmp_path):
    # A traceback ends on the exception line; that line is what error analysis needs.
    stderr = _traceback("ValueError: rsID rs861539 not found in any source")
    (record,) = _run_gwas(monkeypatch, tmp_path, 1, stderr=stderr)
    assert record["error"] == "exit code 1: ValueError: rsID rs861539 not found in any source"


def test_run_skill_audit_record_keeps_a_non_python_error_line(monkeypatch, tmp_path):
    (record,) = _run_gwas(monkeypatch, tmp_path, 1, stderr="[ERROR] No panel SNPs found in input file.\n")
    assert record["error"] == "exit code 1: [ERROR] No panel SNPs found in input file."


def test_hide_inputs_keeps_stderr_out_of_the_audit_record(monkeypatch, tmp_path):
    # The last stderr line can quote the input file, so the hide flag must cover it.
    monkeypatch.setenv("OPENINFERENCE_HIDE_INPUTS", "true")
    (record,) = _run_gwas(monkeypatch, tmp_path, 1, stderr=_traceback("KeyError: 'rs861539 AG'"))
    assert record["error"] == "__REDACTED__"


@pytest.mark.parametrize(
    ("code", "stderr", "expected"),
    [
        (1, "ValueError: bad input", "exit code 1: ValueError: bad input"),
        # Traceback frames and paths above the last line never reach the message.
        (1, _traceback("KeyError: 'rs1'"), "exit code 1: KeyError: 'rs1'"),
        # Trailing blank lines and Windows line endings are skipped.
        (2, "first\r\nlast line  \r\n\r\n   \n", "exit code 2: last line"),
        (1, "", "exit code 1"),
        (1, " \n\t\n", "exit code 1"),
        (-9, "Killed", "exit code -9: Killed"),
    ],
)
def test_failure_message_keeps_only_the_last_non_blank_stderr_line(code, stderr, expected):
    assert clawbio_runner._failure_message(code, stderr) == expected


def test_run_skill_audit_record_carries_the_skill_md_version(monkeypatch, tmp_path):
    (record,) = _run_gwas(monkeypatch, tmp_path, 0)
    frontmatter = (PROJECT_ROOT / "skills" / "gwas-lookup" / "SKILL.md").read_text().split("---")[1]
    version = next(l.split(":", 1)[1].strip() for l in frontmatter.splitlines() if l.strip().startswith("version:"))
    assert record["gen_ai.agent.version"] == version


# --- --sandbox: run the skill under srt with no network and writes only to its output folder ---

needs_srt = pytest.mark.skipif(shutil.which("srt") is None,
                               reason="needs srt (npm install -g @anthropic-ai/sandbox-runtime)")


def _sandboxed_gwas(monkeypatch, tmp_path, stderr="", returncode=0, sandbox=True):
    """Run gwas with a fake srt on PATH; return (result, captured cmd, srt settings seen at launch)."""
    captured: dict[str, object] = {}

    class Proc:
        stdout = ""

    Proc.returncode, Proc.stderr = returncode, stderr

    def fake_run(cmd, capture_output, text, timeout, cwd, env=None):
        captured["cmd"] = cmd
        if "--settings" in cmd:
            captured["settings"] = json.loads(Path(cmd[cmd.index("--settings") + 1]).read_text())
        return Proc()

    monkeypatch.setattr(clawbio_runner.shutil, "which", lambda name: "/fake/bin/srt" if name == "srt" else None)
    monkeypatch.setattr(clawbio_runner.subprocess, "run", fake_run)
    result = clawbio_runner.run_skill(skill_name="gwas", output_dir=str(tmp_path / "out"),
                                      extra_args=["--rsid", "rs861539"], sandbox=sandbox)
    return result, captured.get("cmd"), captured.get("settings")


def _sandboxed_env(monkeypatch, tmp_path, sandbox=True):
    """Run gwas with a fake srt on PATH; return the env passed to subprocess.run (None = inherited)."""
    captured: dict[str, object] = {}

    class Proc:
        stdout = stderr = ""
        returncode = 0

    def fake_run(cmd, capture_output, text, timeout, cwd, env=None):
        captured["env"] = env
        return Proc()

    monkeypatch.setattr(clawbio_runner.shutil, "which", lambda name: "/fake/bin/srt" if name == "srt" else None)
    monkeypatch.setattr(clawbio_runner.subprocess, "run", fake_run)
    clawbio_runner.run_skill(skill_name="gwas", output_dir=str(tmp_path / "out"),
                             extra_args=["--rsid", "rs861539"], sandbox=sandbox)
    return captured["env"]


def test_sandbox_points_numba_cache_at_temp(monkeypatch, tmp_path):
    """numba caches beside the library's source (.venv), which the sandbox cannot write;
    fine-mapping and spatial-transcriptomics crashed on it under --sandbox."""
    monkeypatch.delenv("NUMBA_CACHE_DIR", raising=False)
    env = _sandboxed_env(monkeypatch, tmp_path)
    assert Path(env["NUMBA_CACHE_DIR"]).is_relative_to(tempfile.gettempdir())


def test_sandbox_keeps_a_numba_cache_dir_the_user_set(monkeypatch, tmp_path):
    monkeypatch.setenv("NUMBA_CACHE_DIR", str(tmp_path / "mine"))
    assert _sandboxed_env(monkeypatch, tmp_path)["NUMBA_CACHE_DIR"] == str(tmp_path / "mine")


def test_unsandboxed_run_inherits_the_environment_unchanged(monkeypatch, tmp_path):
    monkeypatch.delenv("NUMBA_CACHE_DIR", raising=False)
    assert _sandboxed_env(monkeypatch, tmp_path, sandbox=False) is None


def test_sandbox_runs_the_skill_under_srt_with_no_network(monkeypatch, tmp_path):
    result, cmd, settings = _sandboxed_gwas(monkeypatch, tmp_path)

    assert result["success"] is True
    assert cmd[0] == "/fake/bin/srt"
    assert cmd[cmd.index("--") + 1:][:2] == [clawbio_runner.PYTHON, str(clawbio_runner.SKILLS["gwas"]["script"])]
    assert settings["network"]["allowedDomains"] == []
    assert str(tmp_path / "out") in settings["filesystem"]["allowWrite"]
    # The checkout stays read-only: a skill may write only under --output (AGENTS.md).
    assert not any(Path(p) == PROJECT_ROOT or PROJECT_ROOT.is_relative_to(p)
                   for p in settings["filesystem"]["allowWrite"])
    assert "~/.ssh" in settings["filesystem"]["denyRead"]


def test_sandbox_settings_file_is_removed_after_the_run(monkeypatch, tmp_path):
    _result, cmd, _settings = _sandboxed_gwas(monkeypatch, tmp_path)
    assert not Path(cmd[cmd.index("--settings") + 1]).exists()


def test_sandbox_without_srt_refuses_instead_of_running_unsandboxed(monkeypatch, tmp_path):
    ran = []
    monkeypatch.setattr(clawbio_runner.shutil, "which", lambda name: None)
    monkeypatch.setattr(clawbio_runner.subprocess, "run", lambda *a, **k: ran.append(a))

    result = clawbio_runner.run_skill(skill_name="gwas", output_dir=str(tmp_path / "out"),
                                      extra_args=["--rsid", "rs861539"], sandbox=True)

    assert result["success"] is False
    assert "srt" in result["stderr"]
    assert ran == []


def test_clawbio_sandbox_env_turns_the_sandbox_on(monkeypatch, tmp_path):
    monkeypatch.setenv("CLAWBIO_SANDBOX", "1")
    _result, cmd, _settings = _sandboxed_gwas(monkeypatch, tmp_path, sandbox=None)
    assert cmd[0] == "/fake/bin/srt"


def test_no_sandbox_by_default(monkeypatch, tmp_path):
    monkeypatch.delenv("CLAWBIO_SANDBOX", raising=False)
    result, cmd, _settings = _sandboxed_gwas(monkeypatch, tmp_path, sandbox=None)
    assert cmd[0] == clawbio_runner.PYTHON
    assert "blocked_hosts" not in result


def test_sandbox_reports_blocked_hosts_and_drops_srt_debug_lines(monkeypatch, tmp_path):
    # Real srt 0.0.83 --debug shape: one-line notes plus a pretty-printed JSON block whose inner lines lack the prefix.
    stderr = ("[SandboxDebug] Initializing sandbox...\n"
              "[SandboxDebug] {\n"
              '  "allowedHosts": []\n'
              "}\n"
              "[SandboxDebug] No matching rule, denying: www.ebi.ac.uk:443\n"
              "[SandboxDebug] Connection blocked to www.ebi.ac.uk:443\n"
              "RuntimeError: GWAS Catalog unreachable\n")
    result, _cmd, _settings = _sandboxed_gwas(monkeypatch, tmp_path, stderr=stderr, returncode=1)

    assert result["blocked_hosts"] == ["www.ebi.ac.uk"]
    assert result["stderr"] == "RuntimeError: GWAS Catalog unreachable\n"


def _last_audit_record():
    return json.loads(Path(os.environ["CLAWBIO_AUDIT_LOG"]).read_text().splitlines()[-1])


_BLOCKED = "[SandboxDebug] Connection blocked to www.ebi.ac.uk:443\n[SandboxDebug] Connection blocked to rest.ensembl.org:443\n"


@pytest.mark.parametrize("sandbox", [True, False])
def test_audit_record_says_whether_the_run_was_sandboxed(monkeypatch, tmp_path, sandbox):
    _sandboxed_gwas(monkeypatch, tmp_path, sandbox=sandbox)
    assert _last_audit_record()["clawbio.sandbox.enabled"] is sandbox


def test_audit_record_names_hosts_blocked_in_a_run_that_still_exited_0(monkeypatch, tmp_path):
    """The case a reader of the trace would miss: status OK, but evidence is missing from the report."""
    _sandboxed_gwas(monkeypatch, tmp_path, stderr=_BLOCKED, returncode=0)
    record = _last_audit_record()
    assert record["status"] == "OK"
    assert record["clawbio.sandbox.blocked_hosts"] == ["rest.ensembl.org", "www.ebi.ac.uk"]


def test_audit_record_names_hosts_blocked_in_a_failed_run(monkeypatch, tmp_path):
    _sandboxed_gwas(monkeypatch, tmp_path, stderr=_BLOCKED + "RuntimeError: unreachable\n", returncode=1)
    record = _last_audit_record()
    assert record["status"] == "ERROR"
    assert record["clawbio.sandbox.blocked_hosts"] == ["rest.ensembl.org", "www.ebi.ac.uk"]


def test_audit_record_has_no_blocked_hosts_when_nothing_was_blocked(monkeypatch, tmp_path):
    _sandboxed_gwas(monkeypatch, tmp_path)
    assert "clawbio.sandbox.blocked_hosts" not in _last_audit_record()


_host = st.from_regex(r"[a-z][a-z0-9-]{0,10}(\.[a-z][a-z0-9-]{0,10}){1,3}", fullmatch=True)


@given(hosts=st.lists(_host, max_size=5), other=st.lists(st.text(alphabet="abc :\t", min_size=1, max_size=20), max_size=5))
def test_split_srt_debug_finds_every_blocked_host_and_keeps_every_skill_line(hosts, other):
    debug = ["[SandboxDebug] {", '  "allowedHosts": []', "}"] + [f"[SandboxDebug] Connection blocked to {h}:443" for h in hosts]
    stderr = "\n".join(debug + other)

    text, found = clawbio_runner._split_srt_debug(stderr)

    assert found == sorted(set(hosts))
    assert "[SandboxDebug]" not in text and "allowedHosts" not in text
    assert text.splitlines() == other


def test_cli_sandbox_flag_reaches_run_skill(monkeypatch, tmp_path):
    seen = {}

    def fake_run_skill(**kwargs):
        seen.update(kwargs)
        return {"skill": "gwas", "success": True, "exit_code": 0, "output_dir": str(tmp_path),
                "files": [], "stdout": "", "stderr": "", "duration_seconds": 0}

    monkeypatch.setattr(clawbio_runner, "run_skill", fake_run_skill)
    monkeypatch.setattr(sys, "argv", ["clawbio", "run", "gwas", "--demo", "--sandbox", "--output", str(tmp_path)])
    with pytest.raises(SystemExit):
        clawbio_runner.main()

    assert seen["sandbox"] is True


@needs_srt
@pytest.mark.slow
def test_sandboxed_offline_demo_still_passes(tmp_path):
    result = clawbio_runner.run_skill("pharmgx", demo=True, output_dir=str(tmp_path / "out"), sandbox=True)
    assert result["success"] is True, result["stderr"][-500:]
    assert (tmp_path / "out" / "report.md").exists()


def test_cli_names_hosts_the_sandbox_blocked_even_when_the_skill_exits_0(monkeypatch, tmp_path, capsys):
    # gwas exits 0 under --sandbox with every source skipped, so the report alone hides the block.
    def fake_run_skill(**kwargs):
        return {"skill": "gwas", "success": True, "exit_code": 0, "output_dir": str(tmp_path), "files": [],
                "stdout": "", "stderr": "", "duration_seconds": 0, "blocked_hosts": ["rest.ensembl.org", "www.ebi.ac.uk"]}

    monkeypatch.setattr(clawbio_runner, "run_skill", fake_run_skill)
    monkeypatch.setattr(sys, "argv", ["clawbio", "run", "gwas", "--demo", "--sandbox", "--output", str(tmp_path)])
    with pytest.raises(SystemExit):
        clawbio_runner.main()

    assert "blocked rest.ensembl.org, www.ebi.ac.uk" in capsys.readouterr().out


def test_sandboxed_full_profile_names_every_host_its_skills_were_blocked_from(monkeypatch, tmp_path, capsys):
    # Each pipeline skill may exit 0 with its remote evidence blocked; the aggregate must keep the hosts.
    blocked = {"pharmgx": ["rest.ensembl.org"], "prs": ["www.pgscatalog.org", "rest.ensembl.org"]}
    real_run_full_profile = clawbio_runner._run_full_profile

    def fake_run_skill(**kwargs):
        name = kwargs["skill_name"]
        if name == "full-profile":
            return real_run_full_profile(input_path=kwargs["input_path"],
                                         output_dir=kwargs["output_dir"], sandbox=kwargs["sandbox"])
        assert kwargs["sandbox"] is True
        result = {"skill": name, "success": True, "exit_code": 0, "files": [], "stdout": "", "stderr": "",
                  "duration_seconds": 0, "blocked_hosts": blocked.get(name, [])}
        return result

    monkeypatch.setattr(clawbio_runner, "run_skill", fake_run_skill)
    monkeypatch.setattr(sys, "argv", ["clawbio", "run", "full-profile", "--input", str(tmp_path / "input.txt"),
                                      "--sandbox", "--output", str(tmp_path / "out")])
    with pytest.raises(SystemExit):
        clawbio_runner.main()

    assert "blocked rest.ensembl.org, www.pgscatalog.org" in capsys.readouterr().out
    summary = json.loads((tmp_path / "out" / "pipeline_summary.json").read_text())
    assert summary["results"]["prs"]["blocked_hosts"] == ["www.pgscatalog.org", "rest.ensembl.org"]


def test_full_profile_passes_input_without_persisting_genotypes(monkeypatch, tmp_path):
    source = tmp_path / "input.txt"
    source.write_text("# rsid\tchromosome\tposition\tgenotype\nrs123\t1\t12\tAG\n")
    calls = []

    def record(**kwargs):
        calls.append((kwargs["skill_name"], kwargs.get("input_path")))
        assert kwargs.get("extra_args") == (selector if kwargs["skill_name"] == "prs" else None)
        return dict(success=True, exit_code=0, files=[], stdout="", stderr="")

    run = clawbio_runner.run_skill
    monkeypatch.setattr(clawbio_runner, "run_skill", record)
    monkeypatch.setattr(clawbio_runner, "PROFILES_DIR", tmp_path / "profiles", raising=False)
    out = tmp_path / "results"
    selector = ["--panel-id", "CLAWBIO-T2D-8"]
    result = run("full-profile", input_path=str(source), output_dir=str(out), extra_args=selector)
    assert result["success"]
    assert calls == [(name, str(source)) for name in clawbio_runner.FULL_PROFILE_PIPELINE]
    assert not (tmp_path / "profiles").exists()
    assert "profile" not in json.loads((out / "pipeline_summary.json").read_text())
