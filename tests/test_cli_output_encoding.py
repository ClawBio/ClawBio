"""`clawbio run` decodes a skill's captured output as UTF-8 on every platform.

Reproduced live on Windows 11 (2026-12-07): `clawbio run multiqc-reporter`
captured MultiQC's UTF-8 console output with the locale codec (cp1252) and the
reader thread died with "'charmap' codec can't decode byte 0x8d", losing the
skill's stdout. 0x8d is the second byte of 'č' (and of other UTF-8 characters).

The tests run a real skill script, and make text-mode subprocess.run default to
cp1252 when no encoding is passed (as a Windows locale does), so they fail on
Linux CI as well when the CLI relies on the platform default.
"""

import subprocess

import pytest
from hypothesis import HealthCheck, example, given, settings
from hypothesis import strategies as st

from clawbio import cli

SCRIPT = (
    "import argparse, sys\n"
    "from pathlib import Path\n"
    "p = argparse.ArgumentParser()\n"
    "p.add_argument('--input')\np.add_argument('--output')\np.add_argument('--demo', action='store_true')\n"
    "a = p.parse_args()\n"
    "msg = Path(__file__).with_name('message.txt').read_text(encoding='utf-8')\n"
    "sys.stdout.buffer.write(msg.encode('utf-8')); sys.stdout.flush()\n"
    "sys.stderr.buffer.write(msg.encode('utf-8')); sys.stderr.flush()\n"
    "Path(a.output).mkdir(parents=True, exist_ok=True)\n"
    "(Path(a.output) / 'report.md').write_text('# ok\\n', encoding='utf-8')\n"
)


@pytest.fixture
def windows_locale(monkeypatch):
    real_run = subprocess.run

    def run(*args, **kwargs):
        if (kwargs.get("text") or kwargs.get("universal_newlines")) and not kwargs.get("encoding"):
            kwargs["encoding"] = "cp1252"
        return real_run(*args, **kwargs)

    monkeypatch.setattr(cli.subprocess, "run", run)


@pytest.fixture
def utf8_skill(tmp_path, monkeypatch):
    root = tmp_path / "skills"
    d = root / "utf8-skill"
    d.mkdir(parents=True)
    (d / "SKILL.md").write_text(
        "---\nname: utf8-skill\ndescription: test skill\nmetadata:\n  version: 1.0.0\n---\n", encoding="utf-8"
    )
    (d / "utf8_skill.py").write_text(SCRIPT, encoding="utf-8")
    monkeypatch.setattr(cli, "SKILLS_DIR", root)
    return d


def _run(skill_dir, tmp_path, message):
    (skill_dir / "message.txt").write_text(message, encoding="utf-8", newline="")
    return cli.run_skill("utf8-skill", demo=True, output_dir=str(tmp_path / "out"))


def test_multiqc_console_output_survives_a_cp1252_locale(utf8_skill, tmp_path, windows_locale):
    """The bytes that broke the live run: MultiQC box drawing plus a 0x8d byte."""
    message = "│ multiqc │ Dvořák_č ✓\n"
    result = _run(utf8_skill, tmp_path, message)
    assert result["success"] is True
    assert message.strip() in result["stdout"]
    assert message.strip() in result["stderr"]


@settings(deadline=None, max_examples=25, suppress_health_check=[HealthCheck.function_scoped_fixture])
@given(message=st.text(alphabet=st.characters(blacklist_categories=("Cs",)), min_size=1, max_size=40))
@example(message="č")
def test_skill_output_is_never_lost(utf8_skill, tmp_path, windows_locale, message):
    """Property: whatever UTF-8 text a skill prints, the run succeeds and the text
    comes back (modulo newline translation), under a cp1252 default locale.

    The fixtures are safe to share across examples: each example rewrites
    message.txt and the run overwrites the same output folder.
    """
    result = _run(utf8_skill, tmp_path, message)
    assert result["success"] is True
    normalise = lambda s: s.replace("\r\n", "\n").replace("\r", "\n")  # noqa: E731
    assert normalise(message) in normalise(result["stdout"])
