"""What SKILL.md and docs/data-handling.md say about the network matches what the skill's files do."""
from __future__ import annotations

import re
from pathlib import Path

from clawbio.common.skill_manifest import read_skill_manifest

SKILL_DIR = Path(__file__).resolve().parent.parent
ROOT = SKILL_DIR.parents[1]
DOC = ROOT / "docs" / "data-handling.md"


def declared_hosts() -> set[str]:
    return set(read_skill_manifest(SKILL_DIR).network_hosts)


def hosts_in_download_script() -> set[str]:
    text = (SKILL_DIR / "download_references.sh").read_text(encoding="utf-8")
    return set(re.findall(r"https://([a-z0-9.-]+)", text))


def registries_in_image_list() -> set[str]:
    lines = (SKILL_DIR / "bj_expression_2_0_0_sn6_rna_images.txt").read_text().splitlines()
    return {ln.split("/")[0] for ln in lines if ln.strip() and not ln.startswith("#")}


def test_compatibility_declares_a_network_sentence():
    assert declared_hosts(), "SKILL.md `compatibility` must say 'Needs network access to <hosts>'"


def test_every_host_download_references_fetches_from_is_declared():
    assert hosts_in_download_script(), "scan found no host in download_references.sh"
    assert hosts_in_download_script() <= declared_hosts()


def test_every_container_registry_is_declared():
    assert registries_in_image_list() == {"public.ecr.aws", "quay.io"}
    assert registries_in_image_list() <= declared_hosts()


def test_the_default_reference_bucket_is_declared():
    assert "bioskryb-public-data.s3.amazonaws.com" in declared_hosts()


def test_data_handling_row_names_every_declared_host_and_no_github_step():
    row = next(ln for ln in DOC.read_text(encoding="utf-8").splitlines()
               if ln.startswith("| `bj-expression-wrapper`"))
    for host in declared_hosts():
        assert host in row, f"docs/data-handling.md row does not name {host}"
    assert "github.com" not in row and "git clone" not in row, "the pipeline arrives as a zip"
    assert "no network call itself" in row and "email" in row


def test_declared_python_is_the_projects_minimum():
    """CONTRIBUTING: Python 3.12+. The frontmatter must not promise an older interpreter."""
    deps = read_skill_manifest(SKILL_DIR).dependencies
    assert deps["python"] == ">=3.12"
