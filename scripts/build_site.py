"""The live numbers clawbio.ai shows: skills, demo and CLI counts, tests, stars, forks, contributors.

The root pages compute them at build time in TypeScript (docs/.vitepress/data/site-facts.ts,
the same counting rules); this Python copy feeds img/build_stats_hero.py, which renders the
stats hero image.

    python scripts/build_site.py --check  # print the facts
"""
from __future__ import annotations

import argparse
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
    # The contributors API misses anyone without an attributed commit, so union it
    # with merged-PR authors (the rule settled in b52ac21a).
    api = set(_gh("api", f"repos/{REPO}/contributors", "--paginate",
                  "-q", ".[].login").split())
    prs = set(_gh("pr", "list", "--repo", REPO, "--state", "merged", "--limit", "10000",
                  "--json", "author", "-q", ".[].author.login").split())
    return {"stars": repo["stargazers_count"], "forks": repo["forks_count"],
            "contributors": len(api | prs)}


def count_tests(root: Path = ROOT) -> int:
    files = subprocess.run(["git", "ls-files", "*.py"], capture_output=True, text=True,
                           cwd=root, check=True).stdout.splitlines()
    return sum(len(TEST_DEF.findall((root / f).read_text(encoding="utf-8", errors="replace")))
               for f in files if (root / f).is_file())


def site_facts(github: Callable[[], dict[str, int]] = github_facts) -> dict[str, int]:
    """Every live number the site shows, each from its one source."""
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
        print(f"warning: GitHub lookup failed, leaving out stars, forks and "
              f"contributors: {exc}", file=sys.stderr)
    return facts


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="print the facts (the default)")
    ap.parse_args()
    print(json.dumps(site_facts(), indent=2))


if __name__ == "__main__":
    main()
