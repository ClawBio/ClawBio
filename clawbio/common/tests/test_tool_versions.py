"""Tests for clawbio.common.tool_versions."""

import subprocess

import pytest
from hypothesis import given, strategies as st

from clawbio.common import tool_versions
from clawbio.common.tool_versions import (
    container_invocation,
    tool_name,
    tool_version,
    version_command,
)


@pytest.fixture(autouse=True)
def _fresh_cache():
    tool_version.cache_clear()
    yield
    tool_version.cache_clear()


def _fake_run(stdout="", stderr="", calls=None, raises=None):
    def run(argv, **kwargs):
        if calls is not None:
            calls.append((argv, kwargs))
        if raises is not None:
            raise raises
        return subprocess.CompletedProcess(argv, 0, stdout=stdout, stderr=stderr)

    return run


# version_command ----------------------------------------------------------


def test_version_command_for_an_allowlisted_tool():
    assert version_command("samtools") == ["samtools", "--version"]


def test_version_command_keeps_the_path_it_was_given():
    assert version_command("/opt/bin/fastp") == ["/opt/bin/fastp", "--version"]


def test_version_command_for_a_tool_without_a_version_flag():
    assert version_command("bwa") == ["bwa"]


def test_version_command_refuses_tools_outside_the_allowlist():
    assert version_command("rm") is None
    assert version_command("my-script.sh") is None


# tool_version ---------------------------------------------------------------


def test_tool_version_takes_the_first_non_blank_stdout_line(monkeypatch):
    monkeypatch.setattr(tool_versions.subprocess, "run", _fake_run(stdout="\n samtools 1.19\nUsing htslib 1.19\n"))
    assert tool_version("samtools") == "samtools 1.19"


def test_tool_version_falls_back_to_stderr(monkeypatch):
    monkeypatch.setattr(tool_versions.subprocess, "run", _fake_run(stdout="", stderr="fastp 0.23.4\n"))
    assert tool_version("fastp") == "fastp 0.23.4"


def test_tool_version_uses_the_regex_when_the_tool_has_no_version_flag(monkeypatch):
    usage = "\nProgram: bwa (alignment via Burrows-Wheeler transformation)\nVersion: 0.7.17-r1188\n"
    monkeypatch.setattr(tool_versions.subprocess, "run", _fake_run(stderr=usage))
    assert tool_version("bwa") == "0.7.17-r1188"


def test_tool_version_is_none_when_the_regex_finds_nothing(monkeypatch):
    monkeypatch.setattr(tool_versions.subprocess, "run", _fake_run(stderr="usage: bwa\n"))
    assert tool_version("bwa") is None


def test_tool_version_reduces_absolute_paths_to_their_last_part(monkeypatch):
    monkeypatch.setattr(
        tool_versions.subprocess, "run", _fake_run(stdout="/opt/homebrew/Cellar/kraken2/bin/kraken2 version 2.1.3\n")
    )
    assert tool_version("kraken2") == "kraken2 version 2.1.3"


def test_tool_version_is_at_most_120_characters(monkeypatch):
    monkeypatch.setattr(tool_versions.subprocess, "run", _fake_run(stdout="v" * 500 + "\n"))
    assert len(tool_version("samtools")) == 120


def test_tool_version_runs_without_a_shell_and_with_a_timeout(monkeypatch):
    calls = []
    monkeypatch.setattr(tool_versions.subprocess, "run", _fake_run(stdout="x 1\n", calls=calls))
    tool_version("samtools")
    argv, kwargs = calls[0]
    assert argv == ["samtools", "--version"]
    assert not kwargs.get("shell")
    assert kwargs["timeout"] == tool_versions._PROBE_TIMEOUT


@pytest.mark.parametrize(
    "error", [FileNotFoundError(), PermissionError(), subprocess.TimeoutExpired("x", 10), OSError()]
)
def test_tool_version_is_none_when_the_probe_fails(monkeypatch, error):
    monkeypatch.setattr(tool_versions.subprocess, "run", _fake_run(raises=error))
    assert tool_version("samtools") is None


def test_tool_version_never_runs_a_tool_outside_the_allowlist(monkeypatch):
    calls = []
    monkeypatch.setattr(tool_versions.subprocess, "run", _fake_run(calls=calls))
    assert tool_version("rm") is None
    assert calls == []


def test_tool_version_is_cached(monkeypatch):
    calls = []
    monkeypatch.setattr(tool_versions.subprocess, "run", _fake_run(stdout="samtools 1.19\n", calls=calls))
    tool_version("samtools")
    tool_version("samtools")
    assert len(calls) == 1


def test_tool_version_runs_its_probe_untraced(monkeypatch):
    from clawbio.common import audit

    seen = []

    def run(argv, **kwargs):
        seen.append(audit.is_untraced())
        return subprocess.CompletedProcess(argv, 0, stdout="samtools 1.19\n", stderr="")

    monkeypatch.setattr(tool_versions.subprocess, "run", run)
    tool_version("samtools")
    assert seen == [True]


# container_invocation ---------------------------------------------------------


@pytest.mark.parametrize(
    "argv, expected",
    [
        (["docker", "run", "--rm", "-v", "/data:/data", "biocontainers/fastp:0.23.4", "fastp", "-i", "x"],
         ("biocontainers/fastp:0.23.4", ["fastp", "-i", "x"])),
        (["podman", "run", "-it", "--env=A=1", "img:1", "samtools"], ("img:1", ["samtools"])),
        (["/usr/bin/docker", "run", "-e", "A=1", "-w", "/w", "img"], ("img", [])),
        (["apptainer", "exec", "--cleanenv", "-B", "/a:/a", "kraken.sif", "kraken2", "--db", "d"],
         ("kraken.sif", ["kraken2", "--db", "d"])),
        (["singularity", "run", "docker://quay.io/x/y:1"], ("docker://quay.io/x/y:1", [])),
    ],
)
def test_container_invocation_finds_the_image_and_the_inner_command(argv, expected):
    assert container_invocation(argv) == expected


@pytest.mark.parametrize(
    "argv",
    [["samtools", "view"], ["docker", "ps"], ["docker"], [], ["apptainer", "build", "x.sif", "x.def"],
     ["docker", "run", "--rm"]],
)
def test_container_invocation_is_none_for_other_commands(argv):
    assert container_invocation(argv) is None


_BOOL_OPT = st.sampled_from(["--rm", "-i", "-t", "-it", "-d", "--init", "--privileged"])
_VALUE_OPT = st.sampled_from(["-v", "-e", "-w", "--name", "--user", "--network", "--platform"])
_WORD = st.from_regex(r"[a-z][a-z0-9_./:-]{0,12}", fullmatch=True)


@given(
    st.lists(st.one_of(_BOOL_OPT.map(lambda o: [o]), st.tuples(_VALUE_OPT, _WORD).map(list)), max_size=5),
    _WORD,
    st.lists(_WORD, max_size=4),
)
def test_container_image_is_found_whatever_options_come_first(options, image, inner):
    """Parsing property: options and their values are skipped, never taken as the image."""
    argv = ["docker", "run", *[t for opt in options for t in opt], image, *inner]
    assert container_invocation(argv) == (image, inner)


# tool_name ----------------------------------------------------------------------


@pytest.mark.parametrize(
    "cmd, expected",
    [
        (["/opt/homebrew/bin/fastp", "-i", "x"], "fastp"),
        ("samtools view -b in.bam", "samtools"),
        (["docker", "run", "--rm", "img:1", "bowtie2", "-x", "idx"], "bowtie2"),
        (["docker", "run", "--rm", "quay.io/biocontainers/fastp:0.23.4"], "fastp"),
        ([], "unknown"),
        ("", "unknown"),
    ],
)
def test_tool_name(cmd, expected):
    assert tool_name(cmd) == expected


@given(st.lists(st.from_regex(r"[a-z0-9][a-z0-9_.-]{0,7}", fullmatch=True), min_size=1, max_size=4))
def test_tool_name_of_a_path_is_its_last_part(parts):
    assert tool_name(["/" + "/".join(parts), "--flag"]) == parts[-1]
