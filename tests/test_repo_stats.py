import importlib.util
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("repo_stats", ROOT / "scripts" / "repo_stats.py")
repo_stats = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(repo_stats)


def test_github_failure_keeps_local_facts(capsys):
    def broken():
        raise subprocess.CalledProcessError(1, ["gh"])

    facts = repo_stats.repo_stats(github=broken)
    assert {"skills", "demo", "cli", "tests"} <= facts.keys()
    assert "stars" not in facts
    assert "GitHub lookup failed" in capsys.readouterr().err
