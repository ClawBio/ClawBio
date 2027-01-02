"""Count skills, tests, stars, forks and contributors for img/build_stats_hero.py."""
from __future__ import annotations

import json
import re
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = "ClawBio/ClawBio"

sys.path.insert(0, str(ROOT / "scripts"))
from generate_catalog import build_catalog

TEST_DEF = re.compile(r"^\s*def test_", re.MULTILINE)


def _gh(*args: str) -> str:
    return subprocess.run(["gh", *args], capture_output=True, text=True,
                          cwd=ROOT, check=True).stdout


def github_facts() -> dict[str, int]:
    repo = json.loads(_gh("api", f"repos/{REPO}"))
    commit_authors = set(_gh("api", f"repos/{REPO}/contributors", "--paginate",
                             "-q", ".[].login").split())
    merged_pr_authors = set(_gh("pr", "list", "--repo", REPO, "--state", "merged", "--limit", "10000",
                                "--json", "author", "-q", ".[].author.login").split())
    return {"stars": repo["stargazers_count"], "forks": repo["forks_count"],
            "contributors": len(commit_authors | merged_pr_authors)}


def count_tests(root: Path = ROOT) -> int:
    files = subprocess.run(["git", "ls-files", "*.py"], capture_output=True, text=True,
                           cwd=root, check=True).stdout.splitlines()
    return sum(len(TEST_DEF.findall((root / f).read_text(encoding="utf-8", errors="replace")))
               for f in files if (root / f).is_file())


def repo_stats(github: Callable[[], dict[str, int]] = github_facts) -> dict[str, int]:
    """Every number, each from its one source."""
    catalog = build_catalog()
    facts = {
        "skills": len(catalog),
        "demo": sum(1 for s in catalog if s["has_demo"]),
        "cli": sum(1 for s in catalog if s["has_script"]),
        "tests": count_tests(),
    }
    try:
        facts |= github()
    except (subprocess.CalledProcessError, OSError, ValueError, KeyError) as exc:
        print(f"warning: GitHub lookup failed, leaving out stars, forks and contributors: {exc}", file=sys.stderr)
    return facts
