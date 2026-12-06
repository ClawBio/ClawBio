"""Tests for clawbio.observe.probe: automatic recording inside a skill's Python process.

Each test runs a real Python subprocess with the probe's boot folder on
PYTHONPATH and a TRACEPARENT, the way `clawbio run` starts a skill.
"""

import json
import os
import subprocess
import sys
import textwrap

import pytest

from clawbio.observe import probe

TRACE_ID = "ab" * 16
PARENT_ID = "cd" * 8
TRACEPARENT = f"00-{TRACE_ID}-{PARENT_ID}-01"


def _records(path):
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def _run(tmp_path, code, *, env=None, traceparent=TRACEPARENT, name="skill.py"):
    script = tmp_path / name
    script.write_text(textwrap.dedent(code))
    log = tmp_path / "logs" / "audit.jsonl"
    base = dict(os.environ if env is None else env)
    base.pop("TRACEPARENT", None)
    base["CLAWBIO_AUDIT_LOG"] = str(log)
    # The test "skill" lives in tmp_path, outside the checkout: name it as a place whose scripts get steps.
    base.setdefault("CLAWBIO_OBSERVE_STEP_ROOTS", str(tmp_path))
    if traceparent:
        base["TRACEPARENT"] = traceparent
    full_env = probe.instrumented_env(base) if env is None or "PYTHONPATH" not in env else base
    proc = subprocess.run(
        [sys.executable, str(script)], env=full_env, capture_output=True, text=True, cwd=tmp_path, timeout=60
    )
    return proc, _records(log), _records(log.with_name("audit.live.jsonl"))


def _python_span(finished, name="skill.py"):
    return next(r for r in finished if r["event"] == f"python {name}")


def test_python_span_is_a_child_of_the_given_traceparent(tmp_path):
    proc, finished, starts = _run(tmp_path, "print('done')\n")
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout == "done\n"
    span = _python_span(finished)
    assert span["trace_id"] == TRACE_ID
    assert span["parent_span_id"] == PARENT_ID
    assert span["code.filepath"] == "skill.py"
    assert span["process.runtime.name"] == sys.implementation.name
    assert span["process.runtime.version"].startswith(f"{sys.version_info.major}.{sys.version_info.minor}")
    assert span["clawbio.version"]
    assert span["openinference.span.kind"] == "CHAIN"
    assert any(s["span_id"] == span["span_id"] for s in starts)


def test_each_external_command_becomes_a_tool_span(tmp_path):
    proc, finished, _ = _run(tmp_path, """
        import subprocess
        subprocess.run(["true"])
        subprocess.run(["false"])
    """)
    assert proc.returncode == 0, proc.stderr
    py = _python_span(finished)
    ok = next(r for r in finished if r["event"] == "execute_tool true")
    bad = next(r for r in finished if r["event"] == "execute_tool false")
    for tool in (ok, bad):
        assert tool["trace_id"] == TRACE_ID
        assert tool["parent_span_id"] == py["span_id"]
        assert tool["openinference.span.kind"] == "TOOL"
    assert ok["exit_code"] == 0 and ok["status"] != "ERROR"
    assert bad["exit_code"] == 1 and bad["status"] == "ERROR"


def test_packages_the_script_imported_are_listed_with_versions(tmp_path):
    numpy = pytest.importorskip("numpy")
    proc, finished, _ = _run(tmp_path, "import json\nimport numpy\n")
    assert proc.returncode == 0, proc.stderr
    packages = json.loads(_python_span(finished)["clawbio.python.packages"])
    assert packages["numpy"] == numpy.__version__
    assert not any(name.lower().startswith("opentelemetry") for name in packages)
    assert "json" not in packages


def test_an_existing_sitecustomize_still_runs(tmp_path):
    other = tmp_path / "other"
    other.mkdir()
    marker = tmp_path / "marker.txt"
    (other / "sitecustomize.py").write_text(f"open({str(marker)!r}, 'w').write('ran')\n")
    env = dict(os.environ, PYTHONPATH=str(other))
    env = probe.instrumented_env(env)
    proc, finished, _ = _run(tmp_path, "pass\n", env=env)
    assert proc.returncode == 0, proc.stderr
    assert marker.read_text() == "ran"
    assert _python_span(finished)


def test_a_failing_probe_leaves_the_script_untouched(tmp_path):
    broken = tmp_path / "broken" / "clawbio"
    broken.mkdir(parents=True)
    (broken / "__init__.py").write_text("raise RuntimeError('broken clawbio')\n")
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(probe.BOOT_DIR), str(broken.parent)]))
    proc, finished, starts = _run(tmp_path, "import sys\nprint('out')\nsys.exit(3)\n", env=env)
    assert proc.stdout == "out\n"
    assert proc.returncode == 3
    assert finished == [] and starts == []


def test_observe_off_switch(tmp_path, monkeypatch):
    monkeypatch.setenv("CLAWBIO_OBSERVE", "0")
    env = probe.instrumented_env({"PYTHONPATH": "x", "A": "1"})
    assert env == {"PYTHONPATH": "x", "A": "1"}
    on = dict(os.environ, CLAWBIO_OBSERVE="0",
              PYTHONPATH=str(probe.BOOT_DIR))
    proc, finished, starts = _run(tmp_path, "import subprocess\nsubprocess.run(['true'])\n", env=on)
    assert proc.returncode == 0, proc.stderr
    assert finished == [] and starts == []


def test_instrumented_env_puts_the_boot_folder_first(monkeypatch):
    monkeypatch.delenv("CLAWBIO_OBSERVE", raising=False)
    env = probe.instrumented_env({"PYTHONPATH": "/somewhere"})
    assert env["PYTHONPATH"].split(os.pathsep) == [str(probe.BOOT_DIR), "/somewhere"]
    assert probe.instrumented_env({})["PYTHONPATH"] == str(probe.BOOT_DIR)


def test_no_traceparent_means_no_records(tmp_path):
    proc, finished, starts = _run(tmp_path, "import subprocess\nsubprocess.run(['true'])\n", traceparent=None)
    assert proc.returncode == 0, proc.stderr
    assert finished == [] and starts == []


def test_a_python_child_nests_under_its_tool_span(tmp_path):
    (tmp_path / "child.py").write_text("print('child')\n")
    proc, finished, _ = _run(tmp_path, """
        import subprocess, sys
        subprocess.run([sys.executable, "child.py"], check=True)
    """)
    assert proc.returncode == 0, proc.stderr
    parent_py = _python_span(finished)
    tool = next(r for r in finished if r["event"].startswith("execute_tool python"))
    child_py = _python_span(finished, "child.py")
    assert tool["parent_span_id"] == parent_py["span_id"]
    assert child_py["parent_span_id"] == tool["span_id"]
    assert child_py["trace_id"] == TRACE_ID


def test_a_subprocess_started_from_a_thread_joins_the_trace(tmp_path):
    proc, finished, _ = _run(tmp_path, """
        import subprocess, threading
        t = threading.Thread(target=lambda: subprocess.run(["true"]))
        t.start(); t.join()
    """)
    assert proc.returncode == 0, proc.stderr
    tool = next(r for r in finished if r["event"] == "execute_tool true")
    assert tool["trace_id"] == TRACE_ID
    assert tool["parent_span_id"] == _python_span(finished)["span_id"]


def test_a_nonzero_exit_marks_the_python_span_as_failed(tmp_path):
    proc, finished, _ = _run(tmp_path, "import sys\nsys.exit(2)\n")
    assert proc.returncode == 2
    span = _python_span(finished)
    assert span["status"] == "ERROR"
    assert span["process.exit_code"] == 2


def test_an_uncaught_exception_marks_the_python_span_as_failed(tmp_path):
    proc, finished, _ = _run(tmp_path, "raise ValueError('bad input')\n")
    assert proc.returncode == 1
    assert "ValueError" in proc.stderr
    span = _python_span(finished)
    assert span["status"] == "ERROR"
    assert span["error.type"] == "ValueError"


def test_a_tool_still_running_at_exit_is_marked_unfinished(tmp_path):
    proc, finished, _ = _run(tmp_path, """
        import subprocess
        subprocess.Popen(["sleep", "5"])
    """)
    assert proc.returncode == 0, proc.stderr
    tool = next(r for r in finished if r["event"] == "execute_tool sleep")
    assert tool["clawbio.tool.unfinished"] is True


# Automatic steps: what the skill's main() calls, without editing the skill ---


def _steps(finished):
    return [r for r in finished if r["event"].startswith("step ")]


def test_each_function_main_calls_becomes_a_step_in_order(tmp_path):
    proc, finished, starts = _run(tmp_path, """
        import json

        def parse_file():
            return json.loads("[1, 2]")

        def lookup_drugs(rows):
            return len(rows)

        def main():
            rows = parse_file()
            lookup_drugs(rows)
            print(json.dumps(rows))

        if __name__ == "__main__":
            main()
    """)
    assert proc.returncode == 0, proc.stderr
    py = _python_span(finished)
    steps = _steps(finished)
    assert [s["event"] for s in steps] == ["step Parse file", "step Lookup drugs"]
    for s in steps:
        assert s["parent_span_id"] == py["span_id"]
        assert s["status"] == "OK"
        assert s["clawbio.step.auto"] is True
        assert s["code.filepath"] == "skill.py"
    assert steps[0]["code.function"] == "parse_file"
    assert any(r["name"] == "step Parse file" for r in starts)


def test_a_loop_in_main_is_one_step_with_a_count(tmp_path):
    proc, finished, _ = _run(tmp_path, """
        def call_diplotype(g): return g
        def call_phenotype(d): return d

        def main():
            for gene in ["CYP2D6", "CYP2C19", "CYP2C9"]:
                d = call_diplotype(gene)
                call_phenotype(d)

        main()
    """)
    assert proc.returncode == 0, proc.stderr
    steps = _steps(finished)
    assert [s["event"] for s in steps] == ["step Call diplotype + call phenotype ×3"]
    assert steps[0]["clawbio.step.loop_count"] == 3


def test_a_script_without_main_uses_its_top_level_calls(tmp_path):
    proc, finished, _ = _run(tmp_path, """
        def load(): return 1
        def save(x): return x
        save(load())
    """)
    assert proc.returncode == 0, proc.stderr
    assert [s["event"] for s in _steps(finished)] == ["step Load", "step Save"]


def test_files_a_step_reads_and_writes_are_its_inputs_and_outputs(tmp_path):
    (tmp_path / "data").mkdir()
    (tmp_path / "data" / "demo_patient.txt").write_text("rs1 AA\n")
    proc, finished, _ = _run(tmp_path, """
        from pathlib import Path

        def write_report(src, out):
            text = open(src).read()
            out.mkdir(exist_ok=True)
            (out / "report.md").write_text(text)

        def main():
            write_report("data/demo_patient.txt", Path("out"))

        main()
    """)
    assert proc.returncode == 0, proc.stderr
    step = _steps(finished)[0]
    assert json.loads(step["clawbio.step.inputs"]) == ["demo_patient.txt"]
    assert json.loads(step["clawbio.step.outputs"]) == ["report.md"]
    assert str(tmp_path) not in json.dumps(step)


def test_a_failing_step_is_marked_even_when_main_recovers(tmp_path):
    proc, finished, _ = _run(tmp_path, """
        def risky(): raise KeyError("CYP2D6")
        def main():
            try:
                risky()
            except KeyError:
                pass
        main()
    """)
    assert proc.returncode == 0, proc.stderr
    step = _steps(finished)[0]
    assert step["event"] == "step Risky"
    assert step["status"] == "ERROR"
    assert step["error.type"] == "KeyError"


def test_a_tool_started_inside_a_step_nests_under_it(tmp_path):
    proc, finished, _ = _run(tmp_path, """
        import subprocess
        def run_tool(): subprocess.run(["true"])
        def main(): run_tool()
        main()
    """)
    assert proc.returncode == 0, proc.stderr
    step = _steps(finished)[0]
    tool = next(r for r in finished if r["event"] == "execute_tool true")
    assert tool["parent_span_id"] == step["span_id"]


def test_demo_pace_holds_each_automatic_step_open(tmp_path):
    env = dict(os.environ, CLAWBIO_DEMO_PACE="0.3")
    env.pop("PYTHONPATH", None)
    proc, finished, _ = _run(tmp_path, """
        def a(): pass
        def b(): pass
        def main():
            a()
            b()
        main()
    """, env=probe.instrumented_env(env))
    assert proc.returncode == 0, proc.stderr
    steps = _steps(finished)
    assert len(steps) == 2
    for s in steps:
        assert s["clawbio.demo_pace_s"] == 0.3
        assert s["duration_ms"] >= 300


def test_library_calls_are_not_steps(tmp_path):
    proc, finished, _ = _run(tmp_path, """
        import json, argparse
        def main():
            argparse.ArgumentParser().parse_args([])
            json.dumps({})
        main()
    """)
    assert proc.returncode == 0, proc.stderr
    assert _steps(finished) == []


def test_automatic_steps_can_be_switched_off(tmp_path):
    env = dict(os.environ, CLAWBIO_OBSERVE_STEPS="0")
    env.pop("PYTHONPATH", None)
    proc, finished, _ = _run(tmp_path, """
        def a(): pass
        def main(): a()
        main()
    """, env=probe.instrumented_env(env))
    assert proc.returncode == 0, proc.stderr
    assert _python_span(finished)
    assert _steps(finished) == []


@pytest.mark.parametrize("qualname, label", [
    ("parse_file", "Parse file"),
    ("_write_repro_bundle", "Write repro bundle"),
    ("Report.__init__", "Report"),
    ("Report.render", "Report render"),
    ("lookup_drugs", "Lookup drugs"),
])
def test_function_names_read_as_labels(qualname, label):
    assert probe._label(qualname) == label


def test_with_and_try_blocks_in_main_are_not_loops(tmp_path):
    proc, finished, _ = _run(tmp_path, """
        def load(): return 1
        def score(x): return x
        def save(x): return x
        def main():
            with open(__file__) as fh:
                fh.read()
            try:
                x = load()
            except ValueError:
                return
            save(score(x))
        main()
    """)
    assert proc.returncode == 0, proc.stderr
    assert [s["event"] for s in _steps(finished)] == ["step Load", "step Score", "step Save"]


def test_clawbio_metadata_and_hidden_caches_are_not_step_inputs(tmp_path, monkeypatch):
    home = tmp_path / "home"
    (home / ".cache").mkdir(parents=True)
    (home / ".cache" / "fontlist.json").write_text("{}")
    (tmp_path / "SKILL.md").write_text("---\\n")
    (tmp_path / "genome.txt").write_text("rs1 AA\\n")
    env = dict(os.environ, HOME=str(home))
    env.pop("PYTHONPATH", None)
    proc, finished, _ = _run(tmp_path, f"""
        def read_all():
            for name in [{str(home / '.cache' / 'fontlist.json')!r}, "SKILL.md", "genome.txt"]:
                open(name).read()
        def main(): read_all()
        main()
    """, env=probe.instrumented_env(env))
    assert proc.returncode == 0, proc.stderr
    assert json.loads(_steps(finished)[0]["clawbio.step.inputs"]) == ["genome.txt"]


def test_low_level_os_open_writes_are_outputs(tmp_path):
    proc, finished, _ = _run(tmp_path, """
        import os
        def write_safely():
            d = os.open(".", os.O_RDONLY | os.O_DIRECTORY)
            fd = os.open("report.md", os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644, dir_fd=d)
            with os.fdopen(fd, "w") as fh:
                fh.write("ok")
            os.close(d)
        def main(): write_safely()
        main()
    """)
    assert proc.returncode == 0, proc.stderr
    assert json.loads(_steps(finished)[0]["clawbio.step.outputs"]) == ["report.md"]


def test_generator_expressions_in_main_are_not_steps(tmp_path):
    proc, finished, _ = _run(tmp_path, """
        def count(xs): return sum(1 for x in xs if x)
        def main():
            n = sum(1 for x in [1, 0, 1] if x)
            count([n])
        main()
    """)
    assert proc.returncode == 0, proc.stderr
    assert [s["event"] for s in _steps(finished)] == ["step Count"]


def test_an_atomic_write_reports_the_final_file_name(tmp_path):
    proc, finished, _ = _run(tmp_path, """
        import os
        def write_bundle():
            with open(".commands.sh.x1y2.tmp", "w") as fh:
                fh.write("echo hi")
            os.replace(".commands.sh.x1y2.tmp", "commands.sh")
        def main(): write_bundle()
        main()
    """)
    assert proc.returncode == 0, proc.stderr
    assert json.loads(_steps(finished)[0]["clawbio.step.outputs"]) == ["commands.sh"]


def test_automatic_steps_only_for_scripts_inside_the_checkout(tmp_path, monkeypatch):
    """A tool's own Python script (Bracken's est_abundance.py, run once per sample) is not a ClawBio
    skill: tracing its functions gave about 22,500 step rows for a 12-sample microbiome-pipeline run
    (observed 6 Dec 2026), which slowed the run and made the live page rebuild thousands of rows a second.
    Such a script keeps its `python <script>` span; only the automatic steps are left out."""
    from clawbio.observe import probe

    inside = probe._CHECKOUT / "skills" / "pharmgx-reporter" / "pharmgx_reporter.py"
    outside = tmp_path / "libexec" / "est_abundance.py"
    outside.parent.mkdir()
    outside.write_text("print('x')\n")
    assert probe._steps_wanted(str(inside)) is True
    assert probe._steps_wanted(str(outside)) is False
    assert probe._steps_wanted("-c") is False
    monkeypatch.setenv("CLAWBIO_OBSERVE_STEPS", "0")
    assert probe._steps_wanted(str(inside)) is False


def test_a_script_outside_the_checkout_keeps_its_span_but_gets_no_steps(tmp_path):
    env = dict(os.environ, CLAWBIO_OBSERVE_STEP_ROOTS="")
    env.pop("PYTHONPATH", None)
    code = """
        def work():
            return 1
        def main():
            work()
        main()
    """
    full = probe.instrumented_env({**env, "TRACEPARENT": TRACEPARENT, "CLAWBIO_AUDIT_LOG": str(tmp_path / "logs" / "audit.jsonl")})
    script = tmp_path / "est_abundance.py"
    script.write_text(textwrap.dedent(code))
    proc = subprocess.run([sys.executable, str(script)], env=full, capture_output=True, text=True, cwd=tmp_path, timeout=60)
    assert proc.returncode == 0
    finished = _records(tmp_path / "logs" / "audit.jsonl")
    assert any(r["event"] == "python est_abundance.py" for r in finished)
    assert not any(str(r.get("event", "")).startswith("step") for r in finished)


def test_class_definitions_and_private_helpers_are_not_steps(tmp_path):
    """Seen on microbiome-pipeline (6 Dec 2026): each `class UsageError(Exception)` line and helpers such
    as `_load_sibling` and the observer launcher showed up as steps. A class body is a definition, and a
    name with one leading underscore is plumbing; a tool that such a helper starts is still recorded."""
    proc, finished, _ = _run(tmp_path, """
        import subprocess, sys

        class UsageError(Exception):
            pass

        def _load_sibling():
            subprocess.run([sys.executable, "-c", "pass"], check=True)

        def read_table():
            return 1

        def main():
            class Local:
                x = 1
            _load_sibling()
            read_table()

        main()
    """)
    assert proc.returncode == 0, proc.stderr
    assert [s["event"] for s in _steps(finished)] == ["step Read table"]
    assert any(str(r["event"]).startswith("tool ") or r.get("openinference.span.kind") == "TOOL" for r in finished)
