"""Failure cases for the shared replay check."""

import hashlib

import pytest

from clawbio.common.tests.replay import assert_replay


def _bundle(tmp_path, *, recipe='dependencies: [python]', command='exit 0', result='{}'):
    output = tmp_path / "demo output"
    repro = output / "reproducibility"
    repro.mkdir(parents=True)
    files = {
        "report.md": "Original report",
        "result.json": result,
        "reproducibility/environment.yml": recipe,
        "reproducibility/commands.sh": command,
    }
    for name, content in files.items():
        (output / name).write_text(content)
    manifest = repro / "checksums.sha256"
    manifest.write_text("".join(
        f"{hashlib.sha256(content.encode()).hexdigest()}  {name}\n"
        for name, content in files.items()
    ))

    return output


def test_replay_rejects_success_without_report(tmp_path):
    with pytest.raises(AssertionError, match="Missing outputs.*report.md"):
        assert_replay(_bundle(tmp_path))


def test_replay_rejects_invalid_dependency_list(tmp_path):
    with pytest.raises(AssertionError, match="environment dependencies"):
        assert_replay(_bundle(tmp_path, recipe="dependencies: python"))


def test_replay_rejects_bad_checksum(tmp_path):
    output = _bundle(tmp_path)
    (output / "report.md").write_text("Changed after hashing")
    with pytest.raises(AssertionError, match="report.md"):
        assert_replay(output)


def test_replay_rejects_changed_result_with_valid_checksums(tmp_path):
    # Supply a second, internally consistent bundle as the replay output.
    command = 'cp -R "$PWD/../replacement/demo output/." "$(dirname "$0")/../"'
    output = _bundle(tmp_path, command=command, result='{"count": 1}')
    _bundle(tmp_path / "replacement", command=command, result='{"count": 2}')
    with pytest.raises(AssertionError, match="Replay changed result.json"):
        assert_replay(output)
