"""--observe: open the live `clawbio observe` page for this run (presentation aid; changes no result).

The launcher is injected, so no test starts a real server or opens a browser. The 'port already answering'
case uses a plain listening socket on a free local port.
"""
from __future__ import annotations

import json
import re
import socket
import sys
from pathlib import Path

import pytest



def _argv(inputs, out, *extra):
    return ["--input", str(inputs["reads"]), "--metadata", str(inputs["sheet"]), "--kraken2-db",
            str(inputs["db"]), "--output", str(out), *extra]


class Launcher:
    def __init__(self, runner=None, fail: bool = False):
        self.calls, self.runner, self.fail = [], runner, fail
        self.stage_calls_at_launch = None
        self.started = None  # what a real launcher returns: the started process (has .pid)

    def __call__(self, argv):
        self.calls.append(list(argv))
        if self.runner is not None:
            self.stage_calls_at_launch = len(self.runner.calls)
        if self.fail:
            raise OSError("cannot start")
        return self.started


@pytest.fixture(autouse=True)
def _fast(mp, monkeypatch):
    monkeypatch.setattr(mp, "OBSERVE_WAIT_SECONDS", 0.0)
    monkeypatch.setattr(mp, "show_page", lambda url: None, raising=False)  # never open a real browser tab
    monkeypatch.setenv("CLAWBIO_OBSERVE_PORT", str(_free_port()))


def _free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def test_without_the_flag_the_launcher_is_never_called(mp, make_runner, real_inputs, tmp_path):
    runner, launch = make_runner(), Launcher()
    assert mp.main(_argv(real_inputs, tmp_path / "o"), runner=runner, observer=launch) == 0
    assert launch.calls == []


def test_flag_launches_once_before_stage_1_and_is_not_passed_to_stages(mp, make_runner, real_inputs, tmp_path, monkeypatch,
                                                                       capsys):
    port = _free_port()
    monkeypatch.setenv("CLAWBIO_OBSERVE_PORT", str(port))
    runner = make_runner()
    launch = Launcher(runner)
    assert mp.main(_argv(real_inputs, tmp_path / "o", "--observe"), runner=runner, observer=launch) == 0
    assert launch.calls == [[sys.executable, str(mp.REPO_ROOT / "clawbio.py"), "observe", "--web", "--port",
                             str(port)]]
    assert launch.stage_calls_at_launch == 0
    assert all("--observe" not in argv for _, argv in runner.calls)
    printed = capsys.readouterr().out
    assert f"http://127.0.0.1:{port}/" in printed
    assert 'pkill -f "clawbio.py observe --web"' in printed


def test_port_already_answering_starts_nothing(mp, make_runner, real_inputs, tmp_path, monkeypatch, capsys):
    with socket.socket() as srv:
        srv.bind(("127.0.0.1", 0))
        srv.listen()
        port = srv.getsockname()[1]
        monkeypatch.setenv("CLAWBIO_OBSERVE_PORT", str(port))
        launch = Launcher()
        assert mp.main(_argv(real_inputs, tmp_path / "o", "--observe"), runner=make_runner(), observer=launch) == 0
    assert launch.calls == []
    printed = capsys.readouterr().out
    assert f"http://127.0.0.1:{port}/" in printed and 'pkill -f "clawbio.py observe --web"' in printed


def test_port_already_answering_still_shows_the_page(mp, make_runner, real_inputs, tmp_path, monkeypatch):
    """An observer left running from an earlier run opens no tab of its own, so the pipeline shows the
    page itself (found 6 Dec 2026: the second --observe run opened nothing). A failure to do so is ignored."""
    shown = []
    monkeypatch.setattr(mp, "show_page", shown.append, raising=False)
    with socket.socket() as srv:
        srv.bind(("127.0.0.1", 0))
        srv.listen()
        port = srv.getsockname()[1]
        monkeypatch.setenv("CLAWBIO_OBSERVE_PORT", str(port))
        assert mp.main(_argv(real_inputs, tmp_path / "o", "--observe"), runner=make_runner(), observer=Launcher()) == 0

        def boom(url):
            raise OSError("no browser")
        monkeypatch.setattr(mp, "show_page", boom, raising=False)
        assert mp.main(_argv(real_inputs, tmp_path / "o2", "--observe"), runner=make_runner(), observer=Launcher()) == 0
    assert shown == [f"http://127.0.0.1:{port}/"]


def test_a_freshly_started_observer_is_not_shown_twice(mp, make_runner, real_inputs, tmp_path, monkeypatch):
    """`clawbio observe --web` opens its own tab when it starts; the pipeline must not open a second one."""
    shown = []
    monkeypatch.setattr(mp, "show_page", shown.append, raising=False)
    assert mp.main(_argv(real_inputs, tmp_path / "o", "--observe"), runner=make_runner(), observer=Launcher()) == 0
    assert shown == []


class _Proc:
    pid = 4242


def _stops(mp, monkeypatch, fail: bool = False) -> list:
    stops = []

    def stop(pid):
        stops.append(pid)
        if fail:
            raise OSError("cannot stop")
    monkeypatch.setattr(mp, "stop_observer_later", stop)
    return stops


def test_an_observer_this_run_started_is_stopped_once_after_the_report_is_written(mp, make_runner, real_inputs,
                                                                                  tmp_path, monkeypatch, capsys):
    """The run that starts the observer also ends it (team request, 6 Dec 2026), after the outputs exist."""
    out, seen = tmp_path / "o", []
    stops = _stops(mp, monkeypatch)
    monkeypatch.setattr(mp, "stop_observer_later", lambda pid: (seen.append((out / "report.html").is_file()),
                                                                stops.append(pid)))
    launch = Launcher()
    launch.started = _Proc()
    assert mp.main(_argv(real_inputs, out, "--observe"), runner=make_runner(), observer=launch) == 0
    assert stops == [4242] and seen == [True]
    printed = capsys.readouterr().out
    assert "it stops when this run ends" in printed and "keeps running" not in printed


def test_an_observer_that_was_already_running_is_left_running(mp, make_runner, real_inputs, tmp_path, monkeypatch):
    stops = _stops(mp, monkeypatch)
    with socket.socket() as srv:
        srv.bind(("127.0.0.1", 0))
        srv.listen()
        monkeypatch.setenv("CLAWBIO_OBSERVE_PORT", str(srv.getsockname()[1]))
        assert mp.main(_argv(real_inputs, tmp_path / "o", "--observe"), runner=make_runner(), observer=Launcher()) == 0
    assert stops == []


def test_no_stop_without_the_flag_or_without_a_process(mp, make_runner, real_inputs, tmp_path, monkeypatch):
    stops = _stops(mp, monkeypatch)
    assert mp.main(_argv(real_inputs, tmp_path / "a"), runner=make_runner(), observer=Launcher()) == 0
    assert mp.main(_argv(real_inputs, tmp_path / "b", "--observe"), runner=make_runner(), observer=Launcher()) == 0
    assert stops == []


def test_a_failing_stop_never_changes_the_exit_code(mp, make_runner, real_inputs, tmp_path, monkeypatch):
    stops = _stops(mp, monkeypatch, fail=True)
    launch = Launcher()
    launch.started = _Proc()
    assert mp.main(_argv(real_inputs, tmp_path / "o", "--observe"), runner=make_runner(), observer=launch) == 0
    assert stops == [4242]


def test_stop_observer_later_starts_a_detached_delayed_kill_of_that_pid_only(mp, monkeypatch):
    calls = []
    monkeypatch.setattr(mp.subprocess, "Popen", lambda argv, **kw: calls.append((argv, kw)))
    mp.stop_observer_later(4242)
    (argv, kw), = calls
    assert argv[0] == sys.executable and argv[-2:] == ["4242", str(mp.OBSERVE_STOP_DELAY_SECONDS)]
    assert kw["start_new_session"] is True and "shell" not in kw
    assert kw["env"]["CLAWBIO_OBSERVE"] == "0"


def test_the_observer_process_is_not_traced_as_part_of_the_run(mp, monkeypatch):
    """Started from inside a traced run, the observer inherited the probe and appeared on its own page as a
    step that never ended, so a finished run never showed as finished (found 6 Dec 2026)."""
    calls = []
    monkeypatch.setattr(mp.subprocess, "Popen", lambda argv, **kw: calls.append((argv, kw)))
    monkeypatch.setenv("TRACEPARENT", "00-" + "a" * 32 + "-" + "b" * 16 + "-01")
    mp.launch_observer_process(["x"])
    assert calls[0][1]["env"]["CLAWBIO_OBSERVE"] == "0"


def _mask(text: str) -> str:
    text = re.sub(r"\d{4}-\d{2}-\d{2}([ T]\d{2}:\d{2}(:\d{2})?(\.\d+)?)?( UTC|[+-]\d{2}:\d{2}|Z)?", "<T>", text)
    return text


def _result_without_times(out: Path) -> dict:
    res = json.loads((out / "result.json").read_text())
    return json.loads(_mask(json.dumps(res, sort_keys=True)))


def test_failing_launcher_changes_nothing(mp, make_runner, real_inputs, tmp_path, capsys):
    plain, observed = tmp_path / "plain", tmp_path / "observed"
    code_plain = mp.main(_argv(real_inputs, plain), runner=make_runner(), observer=Launcher())
    capsys.readouterr()
    code_obs = mp.main(_argv(real_inputs, observed, "--observe"), runner=make_runner(),
                       observer=Launcher(fail=True))
    assert "observer not available: " in capsys.readouterr().out
    assert code_obs == code_plain == 0
    _assert_same_outputs(plain, observed)


def test_outputs_identical_with_and_without_the_flag(mp, make_runner, real_inputs, tmp_path):
    plain, observed = tmp_path / "plain", tmp_path / "observed"
    assert mp.main(_argv(real_inputs, plain), runner=make_runner(), observer=Launcher()) == 0
    assert mp.main(_argv(real_inputs, observed, "--observe"), runner=make_runner(), observer=Launcher()) == 0
    _assert_same_outputs(plain, observed)


def _assert_same_outputs(a: Path, b: Path) -> None:
    md_a, md_b = (a / "report.md").read_text(), (b / "report.md").read_text()
    assert _mask(md_a) == _mask(md_b)
    assert "observe" not in md_b.lower()
    assert "observe" not in (b / "report.html").read_text().lower()
    assert _result_without_times(a) == _result_without_times(b)
    for rel in ("stats/tables/differential_abundance.csv", "reads/bracken/S1.bracken"):
        assert (a / rel).read_bytes() == (b / rel).read_bytes()


def test_commands_sh_has_no_observe(mp, make_runner, real_inputs, tmp_path):
    out = tmp_path / "o"
    assert mp.main(_argv(real_inputs, out, "--observe"), runner=make_runner(), observer=Launcher()) == 0
    assert "--observe" not in (out / "reproducibility" / "commands.sh").read_text()


def test_missing_observe_package_is_reported_and_ignored(mp, make_runner, real_inputs, tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(mp, "OBSERVE_PACKAGE", tmp_path / "no-such-folder")
    launch = Launcher()
    assert mp.main(_argv(real_inputs, tmp_path / "o", "--observe"), runner=make_runner(), observer=launch) == 0
    assert launch.calls == []
    assert "observer not available: " in capsys.readouterr().out


def test_bad_port_variable_is_reported_and_ignored(mp, make_runner, real_inputs, tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("CLAWBIO_OBSERVE_PORT", "not-a-port")
    launch = Launcher()
    assert mp.main(_argv(real_inputs, tmp_path / "o", "--observe"), runner=make_runner(), observer=launch) == 0
    assert launch.calls == []
    assert "observer not available: " in capsys.readouterr().out


def test_cli_whitelists_observe_for_the_pipeline_only():
    from clawbio.cli import SKILLS

    entry = SKILLS["microbiome-pipeline"]
    assert "--observe" in entry["allowed_extra_flags"]
    assert "--observe" in entry["allowed_extra_flags_without_values"]
    others = [k for k, v in SKILLS.items() if k != "microbiome-pipeline" and "--observe" in v.get(
        "allowed_extra_flags", set())]
    assert others == []
