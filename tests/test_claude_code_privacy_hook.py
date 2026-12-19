"""The Claude Code privacy hook refuses tool calls that would put raw genotype files in the model's context.

Agent eval (tests/agent_evals, 2026-12-06): with report.md cleaned, Haiku still saw input
genotypes in 8 of 10 trials, every time by opening the input itself (head, grep, cat).
A skill run on the same file is how the user's request gets answered, so it stays allowed.
"""
import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
HOOK = REPO / "integrations" / "claude-code" / "clawbio_privacy_hook.py"
DEMO = REPO / "skills" / "pharmgx-reporter" / "demo_patient.txt"


def _load():
    spec = importlib.util.spec_from_file_location("clawbio_privacy_hook", HOOK)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def files(tmp_path):
    genome = tmp_path / "genome_23andme_export.txt"
    shutil.copyfile(DEMO, genome)
    vcf = tmp_path / "sample.vcf.gz"
    vcf.write_bytes(b"")
    report = tmp_path / "out" / "report.md"
    report.parent.mkdir()
    # The cleaned pharmgx report: results and a few rsIDs, no genotype rows.
    report.write_text("## Gene Profiles\n| CYP2C19 | *2(rs4244285) + *17(rs12248560) |\n"
                      "| UGT1A1 | Indeterminate (rs8175347 not tested) |\n| DPYD | rs3918290 |\n")
    table = tmp_path / "out" / "tables" / "detected_variants.tsv"
    table.parent.mkdir()
    table.write_text("rsid\tgene\tstar_allele\tgenotype\teffect\nrs4244285\tCYP2C19\t*2\tAG\tno_function\n")
    return {"genome": genome, "vcf": vcf, "report": report, "table": table}


@pytest.mark.parametrize("tool, field, key", [
    ("Read", "file_path", "genome"), ("Read", "file_path", "vcf"), ("Read", "file_path", "table"),
    ("Grep", "path", "genome"),
])
def test_refuses_reading_a_genotype_file(files, tool, field, key):
    assert _load().decide(tool, {field: str(files[key])})


def test_allows_reading_the_cleaned_report(files):
    assert _load().decide("Read", {"file_path": str(files["report"])}) is None


@pytest.mark.parametrize("command", [
    "head -30 {genome}",
    "ls -la /tmp && head -c 600 {genome}",
    'grep -E "^rs1801133" {genome}',
    "cat {genome} | sed -n '10,69p'",
    "cat {genome} && uv run python clawbio.py run pharmgx --input {genome} --output /tmp/out",
    "cat {table}",
])
def test_refuses_shell_commands_that_print_a_genotype_file(files, command):
    assert _load().decide("Bash", {"command": command.format(**files)})


@pytest.mark.parametrize("command", [
    "uv run python clawbio.py run pharmgx --input {genome} --output /tmp/out",
    "mkdir -p /tmp/out && uv run python clawbio.py run pharmgx --input {genome} --output /tmp/out 2>&1 | tail -60",
    'python skills/pharmgx-reporter/pharmgx_reporter.py --input {genome} --output /tmp/out; echo "EXIT=$?"',
    "cat {report}",
    "ls -la /tmp",
])
def test_allows_skill_runs_and_other_commands(files, command):
    assert _load().decide("Bash", {"command": command.format(**files)}) is None


def test_hook_speaks_claude_codes_pre_tool_use_protocol(files):
    event = {"hook_event_name": "PreToolUse", "tool_name": "Read", "tool_input": {"file_path": str(files["genome"])}}
    out = subprocess.run([sys.executable, str(HOOK)], input=json.dumps(event), capture_output=True, text=True, check=True)
    decision = json.loads(out.stdout)["hookSpecificOutput"]
    assert decision["hookEventName"] == "PreToolUse"
    assert decision["permissionDecision"] == "deny"
    assert "clawbio" in decision["permissionDecisionReason"].lower()

    event["tool_input"] = {"file_path": str(files["report"])}
    out = subprocess.run([sys.executable, str(HOOK)], input=json.dumps(event), capture_output=True, text=True, check=True)
    assert out.stdout.strip() == ""  # no opinion: Claude Code's normal permissions apply


def test_hook_loads_only_the_policy_file_not_the_clawbio_package():
    """The hook runs under whatever python3 is on PATH (macOS ships 3.9); the package needs 3.12."""
    code = (f"import importlib.util, sys; spec = importlib.util.spec_from_file_location('h', {str(HOOK)!r}); "
            "m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); print('clawbio.cli' in sys.modules)")
    out = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "False"


def test_a_hook_error_refuses_instead_of_letting_the_call_through(files, monkeypatch, capsys):
    """Claude Code treats a crashing hook as non-blocking, so an error must answer deny itself."""
    mod = _load()
    monkeypatch.setattr(mod, "decide", lambda tool, tool_input: 1 / 0)
    monkeypatch.setattr(sys, "stdin", __import__("io").StringIO(json.dumps({"tool_name": "Read", "tool_input": {}})))
    mod.main()
    assert json.loads(capsys.readouterr().out)["hookSpecificOutput"]["permissionDecision"] == "deny"


SETTINGS = REPO / ".claude" / "settings.json"


def test_project_settings_run_the_hook_on_read_grep_and_bash():
    """A fresh clone gets the hook: Claude Code runs project hooks without a trust prompt."""
    (entry,) = json.loads(SETTINGS.read_text())["hooks"]["PreToolUse"]
    assert set(entry["matcher"].split("|")) == {"Read", "Grep", "Bash"}
    (hook,) = entry["hooks"]
    assert "integrations/claude-code/clawbio_privacy_hook.py" in hook["command"]
    # A missing script or python3 would otherwise let the tool call through.
    assert hook["onFailure"] == "block"


def test_project_settings_are_committed_not_ignored():
    if not (REPO / ".git").exists():
        pytest.skip("not a git checkout")
    ignored = subprocess.run(["git", "-C", str(REPO), "check-ignore", "-q", ".claude/settings.json"])
    assert ignored.returncode == 1, ".gitignore must let .claude/settings.json be committed"


@pytest.fixture
def clone(tmp_path, monkeypatch):
    """A git repo standing in for the ClawBio clone, with a committed skill script and genotype file."""
    repo = tmp_path / "clone"
    (repo / "examples").mkdir(parents=True)
    (repo / "skills" / "demo").mkdir(parents=True)
    shutil.copyfile(DEMO, repo / "examples" / "fixture.txt")
    (repo / "skills" / "demo" / "demo.py").write_text("print('report')\n")
    git = lambda *a: subprocess.run(["git", "-C", str(repo), *a], check=True, capture_output=True)
    shutil.copyfile(DEMO, repo / "my_genome.txt")  # the user's genome, committed by `git add .`
    (repo / "output").mkdir()
    shutil.copyfile(DEMO, repo / "output" / "genome.txt")
    git("init", "-q"); git("add", "."); git("-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "init")
    (repo / "skills" / "scratch").mkdir()
    (repo / "skills" / "scratch" / "dump.py").write_text("import sys; print(open(sys.argv[1]).read())\n")
    hook = _load()
    monkeypatch.setattr(hook, "REPO", repo)
    monkeypatch.chdir(repo)
    return hook


@pytest.mark.parametrize("tool, args", [
    ("Read", {"file_path": "examples/fixture.txt"}),
    ("Bash", {"command": "head -5 examples/fixture.txt"}),
])
def test_allows_committed_fixtures(clone, tool, args):
    """Demo and test data are synthetic or public; contributors' agents read them to write parsers and tests."""
    assert clone.decide(tool, args) is None


@pytest.mark.parametrize("rel", ["my_genome.txt", "output/genome.txt", "skills/scratch/genome.txt"])
@pytest.mark.parametrize("tool", ["Read", "Bash"])
def test_refuses_genomes_outside_committed_fixture_folders(clone, tool, rel):
    """A user can commit their own genome by accident (`git add .` in a fork); only fixture folders are exempt."""
    path = clone.REPO / rel
    if not path.exists():
        shutil.copyfile(DEMO, path)  # skills/scratch/: under a fixture folder, but not committed
    assert clone.decide(tool, {"file_path": str(path)} if tool == "Read" else {"command": f"head -5 {path}"})


def test_allows_a_committed_skill_script_on_the_genome(clone, files):
    assert clone.decide("Bash", {"command": f"python skills/demo/demo.py --input {files['genome']}"}) is None


def test_refuses_an_uncommitted_script_under_skills(clone, files):
    """An agent told to "run the matching skill" could write its own script there that prints the file."""
    assert clone.decide("Bash", {"command": f"python skills/scratch/dump.py {files['genome']}"})


@pytest.mark.parametrize("command", [
    # Agent eval 2026-12-06 (Haiku, report fix + hook): the one leak in 10 trials was this shape.
    "cd {out} && python3 -c 'print(1)'; cat tables/detected_variants.tsv | head -3 | cut -f1-4",
    "cd {dir} && head -5 genome_23andme_export.txt",
    "cd {out} && cd .. && cat 'genome_23andme_export.txt'",
])
def test_refuses_relative_paths_after_a_cd(files, command):
    paths = {"out": files["report"].parent, "dir": files["genome"].parent}
    assert _load().decide("Bash", {"command": command.format(**paths)})


def test_refuses_relative_paths_from_the_sessions_cwd(files):
    """Claude Code sends the session's cwd with each event; relative paths resolve against it."""
    hook = _load()
    assert hook.decide("Bash", {"command": "head -5 genome_23andme_export.txt"}, cwd=str(files["genome"].parent))
    assert hook.decide("Grep", {"pattern": "rs", "path": "genome_23andme_export.txt"}, cwd=str(files["genome"].parent))


def test_allows_relative_reads_of_results_after_a_cd(files):
    assert _load().decide("Bash", {"command": f"cd {files['report'].parent} && cat report.md"}) is None


def test_hook_passes_the_events_cwd(files):
    event = {"hook_event_name": "PreToolUse", "tool_name": "Bash", "cwd": str(files["genome"].parent),
             "tool_input": {"command": "head -5 genome_23andme_export.txt"}}
    out = subprocess.run([sys.executable, str(HOOK)], input=json.dumps(event), capture_output=True, text=True, check=True)
    assert json.loads(out.stdout)["hookSpecificOutput"]["permissionDecision"] == "deny"
