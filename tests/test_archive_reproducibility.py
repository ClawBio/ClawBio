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
    monkeypatch.setenv("CLAWBIO_ROOT", str(Path(__file__).resolve().parents[1]))
    return app


@pytest.mark.parametrize("skill", SKILLS)
def test_moved_demo_replays_without_writing_to_original(skill, tmp_path, monkeypatch):
    app = _demo_app(skill, monkeypatch)
    original = tmp_path / "original output"
    moved = tmp_path / "moved output"
    app.main(["--demo", f"--output={original}"])
    original.rename(moved)
    assert_replay(moved)
    assert not original.exists()
    command = (moved / "reproducibility/commands.sh").read_text()
    assert "--demo" in command
    assert str(tmp_path) not in command
    assert str(Path(__file__).resolve().parents[1]) not in command


def test_every_flag_of_a_command_run_is_recorded(tmp_path, monkeypatch):
    app = _demo_app("ena-fetch", monkeypatch)
    output = tmp_path / "flagged output"
    argv = ["--demo", "--command", "samplesheet", "--assay", "bulk",
            "--fastq-dir", "/data/fastq reads", "--output", str(output)]
    app.main(argv)
    command = (output / "reproducibility/commands.sh").read_text()
    for arg in argv[:-2]:
        assert shlex.quote(arg) in command
    assert_replay(output)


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
