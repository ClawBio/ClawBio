"""The text that describes gwas-lookup must match the sources it queries."""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parent.parent
ROOT = SKILL_DIR.parent.parent
sys.path.insert(0, str(SKILL_DIR))

# Files that describe gwas-lookup to readers.
DESCRIBING_FILES = [
    "AGENTS.md",
    "GENOMEBOOK/DATA/skill_registry.json",
    "README.md",
    "clawbio/cli.py",
    "clawbio/providers/flock.py",
    "docs/CLAWBIO-BRIEF.md",
    "docs/skill-highlights.md",
    "docs/tutorial-first-skill.ipynb",
    "docs/tutorial-gwas-workshop.ipynb",
    "docs/usage.md",
    "index.html",
    "llms.txt",
    "marketplace.html",
    "skills/catalog.json",
    "skills/directory.json",
    "skills/gwas-lookup/SKILL.md",
    "skills/gwas-lookup/gwas_lookup.py",
    "workshop-gwas-slides.html",
]

# "9 databases", "8 genomic databases", "nine federated databases". Two-digit
# counts are left alone: marketplace.html describes another tool that way.
HAND_TYPED_COUNT = re.compile(
    r"\b(?:\d|six|seven|eight|nine) (?:(?:genomic|federated|GWAS) )?databases\b",
    re.IGNORECASE,
)


@pytest.mark.parametrize("relpath", DESCRIBING_FILES)
def test_no_hand_typed_database_count(relpath: str):
    found = HAND_TYPED_COUNT.findall((ROOT / relpath).read_text(encoding="utf-8"))
    assert found == [], f"{relpath} hand-types a database count {found}; name the sources instead"


def test_stated_source_count_matches_dispatchers():
    from gwas_lookup import API_DISPATCHERS
    from gwas_lookup_core.report import generate_markdown

    claim = f"{len(API_DISPATCHERS)} association sources"
    report = generate_markdown({"rsid": "rs1"}, {})
    skill = (ROOT / "skills/gwas-lookup/SKILL.md").read_text(encoding="utf-8")
    assert claim in report
    assert claim in skill
