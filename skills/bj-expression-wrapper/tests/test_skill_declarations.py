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
    assert {"bioskryb-public-data.s3.amazonaws.com"} <= declared_hosts()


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


def _front():
    import yaml
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    return yaml.safe_load(re.match(r"^---\n(.*?)\n---", text, re.S).group(1))


def test_frontmatter_describes_the_single_nucleus_build_without_salmon():
    """2.0.0-sn6 runs no Salmon step (rnaseq.nf has no SALMONQUANT call; real traces show none)."""
    f = _front()
    meta = f["metadata"]
    labels = " ".join([f["description"], *meta["tags"], *meta["openclaw"]["trigger_keywords"]]).lower()
    assert "salmon" not in labels
    assert "single-nucleus" in f["description"].lower() and "2.0.0-sn6" in f["description"]
    assert "intron" in f["description"].lower() and "exon" in f["description"].lower()
    assert len(meta["openclaw"]["trigger_keywords"]) >= 3


def test_trigger_section_and_role_line_match_the_single_nucleus_scope():
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    trigger = text.split("## Trigger", 1)[1].split("## ", 1)[0]
    assert "salmon" not in trigger.lower()
    role = text.split("# 🧫 BJ-Expression Wrapper", 1)[1].split("##", 1)[0]
    assert "single-nucleus" in role.lower() and "bulk" not in role.lower()


def test_chaining_partners_is_its_own_section_naming_real_skills():
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    assert re.search(r"^## Chaining Partners$", text, re.M)
    section = text.split("## Chaining Partners", 1)[1].split("\n## ", 1)[0]
    partners = re.findall(r"`([a-z0-9-]+)`", section)
    assert partners
    for name in partners:
        assert (ROOT / "skills" / name).is_dir(), f"{name} is not a skill in this repo"


def skill_text() -> str:
    return (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")


def test_skill_md_image_count_matches_the_image_list():
    lines = (SKILL_DIR / "bj_expression_2_0_0_sn6_rna_images.txt").read_text().splitlines()
    n = len([ln for ln in lines if ln.strip() and not ln.startswith("#")])
    assert f"builds all {n} images" in skill_text()


def test_skill_md_describes_the_zip_delivery_everywhere():
    text = skill_text()
    assert "your own checkout" not in text.lower()
    assert "checkout of BioSkryb/bj-expression" not in text
    assert "fetches its references at run time" not in text


def test_skill_and_messages_are_platform_neutral_about_docker():
    assert "Carolina" not in skill_text()
    assert "Carolina" not in (SKILL_DIR / "bj_expression_wrapper.py").read_text(encoding="utf-8")


def test_skill_md_states_the_zip_is_for_approved_customers():
    text = skill_text()
    assert "already received approval and accepted BioSkryb's terms of use" in text


def test_skill_md_has_no_repeated_intended_use_paragraph():
    assert "Intended use: single-nucleus expression work" not in skill_text()


def test_skill_md_does_not_cite_unnamed_runs():
    assert "run1" not in skill_text()


def test_reference_archive_is_named_with_its_checksum_and_no_placeholder():
    text = skill_text()
    assert "<GenomeReferences archive>" not in text
    assert "NucleiExpresionSkill.References.tar.gz" in text
    assert "26cad654a400811db22c1b7df152d758c180611cd2ef469c84b3f8154ed6bb0e" in text
    assert "tar -xzf" not in text, "the archive is a plain tar, not gzip"
