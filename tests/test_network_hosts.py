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
DECLARED += ["flow-bio", "pathway-enricher", "variant-annotation"]

# A host the code fetches from: a URL assigned to a name at any indent (`API = "https://..."`,
# `url = f"https://..."`, `BASE = (\n    "https://..."`) or passed straight to a fetch call.
# Report links and docstrings are not requests.
_ASSIGNED = re.compile(r'^[ \t]*[A-Za-z_]\w*[ \t]*=[ \t]*\(?\s*f?["\']https://([a-z0-9.-]+)', re.M)
_CALL = re.compile(r'(?:http_get|urlopen|get_json)\(\s*f?"https://([a-z0-9.-]+)')


def hosts_in_source(text: str) -> set[str]:
    return set(_ASSIGNED.findall(text)) | set(_CALL.findall(text))


def hosts_fetched_in_code(skill: str) -> set[str]:
    hosts: set[str] = set()
    for f in (SKILLS / skill).glob("*.py"):
        hosts |= hosts_in_source(f.read_text(encoding="utf-8"))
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


@pytest.mark.parametrize("source, host", [
    # omics-target-evidence-mapper: a local inside a function
    ('def f():\n    url = "https://rest.uniprot.org/uniprotkb/search"\n', "rest.uniprot.org"),
    # pubmed-summariser: private constant, aligned with extra spaces
    ('_EFETCH  = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"\n', "eutils.ncbi.nlm.nih.gov"),
    # proteomics-clock: f-string in brackets on the next line
    ('BASE = (\n    f"https://raw.githubusercontent.com/org/repo/{SHA}/data"\n)\n', "raw.githubusercontent.com"),
    ("API = 'https://www.ebi.ac.uk/ena'\n", "www.ebi.ac.uk"),
])
def test_the_scan_finds_a_url_assigned_to_any_name(source, host):
    assert host in hosts_in_source(source)


def test_the_scan_ignores_urls_that_are_not_assigned_or_fetched():
    source = (
        '"""See https://docs.example.org for details."""\n'
        '# https://comment.example.org\n'
        'row = {"url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"}\n'
        'lines.append(f"[link](https://report.example.org)")\n'
    )
    assert hosts_in_source(source) == set()
