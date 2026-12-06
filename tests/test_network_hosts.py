"""A skill that goes online declares every host it fetches from in SKILL.md `compatibility`.

`--sandbox` blocks all network today; the declared hosts are what an allow-list will be
built from, so a host the code fetches from but the SKILL.md omits would break a run.
Hosts that only come back in API responses (download links on ftp.*) cannot be read
from the code; their declarations rest on live runs, recorded in each PR.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from clawbio.common.skill_manifest import read_skill_manifest

SKILLS = Path(__file__).resolve().parents[1] / "skills"

# Batch 1: the archive fetch skills.
DECLARED = ["arrayexpress-fetch", "biostudies-fetch", "ena-fetch", "geo-fetch", "pride-fetch"]
# Batch 2.
DECLARED += ["flow-bio"]

# A host the code fetches from: a URL in a constant (`API = "https://..."`) or passed
# straight to a fetch call. Report links and docstrings are not requests.
_CONSTANT = re.compile(r'^[A-Z][A-Z0-9_]* = "https://([a-z0-9.-]+)', re.M)
_CALL = re.compile(r'(?:http_get|urlopen|get_json)\(\s*f?"https://([a-z0-9.-]+)')


def hosts_fetched_in_code(skill: str) -> set[str]:
    hosts: set[str] = set()
    for f in (SKILLS / skill).glob("*.py"):
        text = f.read_text(encoding="utf-8")
        hosts |= set(_CONSTANT.findall(text)) | set(_CALL.findall(text))
    return hosts


@pytest.mark.parametrize("skill", DECLARED)
def test_every_host_the_code_fetches_from_is_declared(skill):
    declared = set(read_skill_manifest(SKILLS / skill).network_hosts)
    missing = hosts_fetched_in_code(skill) - declared
    assert not missing, f"{skill} fetches from {sorted(missing)} but SKILL.md does not declare them"


@pytest.mark.parametrize("skill", DECLARED)
def test_the_scan_finds_at_least_one_host(skill):
    """Guards the regexes: a scan that matched nothing would pass the test above vacuously."""
    assert hosts_fetched_in_code(skill), f"no request URL found in {skill}'s code"
