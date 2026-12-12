"""Regression tests for issue #1088: the repo archive must hold no symlinks.

The claude.ai plugin uploader rejects any archive member that is not a regular
file or directory, so one tracked symlink blocks the whole GitHub zip.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
FINE_MAPPING = ROOT / "skills" / "fine-mapping"


def test_repo_tracks_no_symlinks():
    try:
        out = subprocess.run(
            ["git", "ls-files", "-s"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        ).stdout
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("not a git checkout")
    symlinks = [line.split("\t", 1)[1] for line in out.splitlines() if line.startswith("120000 ")]
    assert symlinks == [], f"tracked symlinks break plugin upload: {symlinks}"


def test_fine_mapping_legacy_core_imports_resolve():
    """clawbio_bench's finemapping driver still imports the skill as ``core``."""
    assert not (FINE_MAPPING / "core").is_symlink()
    code = (
        "import sys; sys.path.insert(0, sys.argv[1]);"
        "from core.abf import compute_abf;"
        "from core.credible_sets import build_credible_set_abf, build_credible_sets_susie;"
        "from core.susie import run_susie;"
        "from core.susie_inf import run_susie_inf"
    )
    result = subprocess.run(
        [sys.executable, "-c", code, str(FINE_MAPPING)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
