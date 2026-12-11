"""An archive skill's reproducibility/commands.sh must actually reproduce the run.

It used to record only `--command <first command> --output <dir>`: no
accession, no flags, and `--command runs` for a `--demo` run. Replaying it
either failed ("needs --accession") or ran something else. These tests replay
the recorded command with bash and compare the output with the original.
"""
from __future__ import annotations

import os
import shlex
import venv
from pathlib import Path

import pytest

from clawbio.common.tests.replay import assert_replay
from clawbio.common.tests.archive_skills import SKILLS, load_entry_point


def _demo_app(skill: str, monkeypatch):
    """Load a skill's entry point for an in-process --demo run.

    --demo swaps the client's `http_get` for a fixture reader and never puts it
    back, which is fine when each run is its own process. Registering the
    attribute with monkeypatch makes pytest restore the real client at teardown,
    so a later test that patches urlopen still reaches it.
    """
    app = load_entry_point(skill)
    monkeypatch.setattr(app.api, "http_get", app.api.http_get)
    return app


def _recorded_argv(output_dir: Path) -> list[str]:
    line = (output_dir / "reproducibility" / "commands.sh").read_text().splitlines()[1]
    return shlex.split(line)[2:]  # drop `python <script>`


@pytest.mark.parametrize("skill", SKILLS)
def test_demo_run_is_recorded_as_a_demo_run(skill, tmp_path, monkeypatch):
    app = _demo_app(skill, monkeypatch)
    app.main(["--demo", "--output", str(tmp_path)])
    assert _recorded_argv(tmp_path) == ["--demo", "--output", str(tmp_path)]


def test_every_flag_of_a_command_run_is_recorded(tmp_path, monkeypatch):
    app = _demo_app("ena-fetch", monkeypatch)
    argv = ["--demo", "--command", "samplesheet", "--assay", "bulk",
            "--fastq-dir", "/data/fastq", "--output", str(tmp_path)]
    app.main(argv)
    assert _recorded_argv(tmp_path) == argv


@pytest.fixture(scope="module")
def archive_python(tmp_path_factory):
    # The archive recipes declare Python and pip, with no third-party libraries.
    root = tmp_path_factory.mktemp("archive python")
    venv.create(root, with_pip=False)
    return root / ("Scripts/python.exe" if os.name == "nt" else "bin/python")


@pytest.mark.parametrize("skill", SKILLS)
def test_replaying_commands_sh_reproduces_the_report(skill, tmp_path, monkeypatch, archive_python):
    app = _demo_app(skill, monkeypatch)
    output = tmp_path / "demo output"
    app.main(["--demo", "--output", str(output)])
    assert_replay(output, python=archive_python)
