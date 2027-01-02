"""A skill's `clawbio run` settings can live in its SKILL.md, under `metadata.runtime`.

The CLI and catalog must see the same entries, including aliases for different modes.
"""
from __future__ import annotations

import string
import sys
from pathlib import Path

import pytest
from hypothesis import example, given, settings, strategies as st

from clawbio import cli
from clawbio.common.skill_manifest import RUNTIME_KEYS, SkillManifestError, runtime_entries

REPO = Path(__file__).resolve().parents[2]
PHARMGX = REPO / "skills" / "pharmgx-reporter"
SCRIPT = PHARMGX / "pharmgx_reporter.py"


def _skill(tmp_path: Path, runtime_yaml: str, name: str = "toy-skill") -> Path:
    folder = tmp_path / name
    folder.mkdir()
    (folder / f"{name.replace('-', '_')}.py").write_text("import argparse\n")
    (folder / "SKILL.md").write_text(
        f"---\nname: {name}\ndescription: A toy skill\nmetadata:\n  version: 0.1.0\n  runtime:\n"
        + "".join(f"    {line}\n" for line in runtime_yaml.strip("\n").splitlines())
        + "---\n# Toy\n"
    )
    return folder


# ---- pharmgx-reporter: the entries it replaced -----------------------------------------------


def test_pharmgx_entry_matches_the_dict_entry_it_replaced():
    assert cli.SKILLS["pharmgx"] == {
        "script": SCRIPT,
        "demo_args": ["--demo"],
        "description": "Pharmacogenomic report from DTC genetic data (23andMe/AncestryDNA) — 12 genes, 31 SNPs, 51 drugs",
        "allowed_extra_flags": set(),
        "api_module": "skills.pharmgx-reporter.api",
        "accepts_genotypes": True,
    }


def test_drugphoto_mode_matches_the_dict_entry_it_replaced():
    assert cli.SKILLS["drugphoto"] == {
        "script": SCRIPT,
        "demo_args": ["--input", str(REPO / "skills" / "genome-compare" / "data" / "manuel_corpas_23andme.txt.gz")],
        "description": "Drug photo analysis (single-drug PGx lookup from photo identification)",
        "allowed_extra_flags": {"--drug", "--dose"},
        "summary_default": True,
        "accepts_genotypes": True,
    }


def test_analyze_fasta_entry_matches_the_dict_entry_it_replaced():
    """Description aside: it now comes from the SKILL.md by design."""
    entry = dict(cli.SKILLS["analyze-fasta"])
    entry.pop("description")
    assert entry == {
        "script": REPO / "skills" / "analyze-fasta" / "analyze_fasta.py",
        "demo_args": ["--demo"],
        "allowed_extra_flags": set(),
        "accepts_genotypes": False,
    }


def test_the_folder_name_still_resolves_to_the_main_alias():
    assert cli.resolve_skill_name("pharmgx-reporter") == "pharmgx"


def test_the_catalog_sees_both_aliases():
    sys.path.insert(0, str(REPO / "scripts"))
    try:
        import generate_catalog
    finally:
        sys.path.remove(str(REPO / "scripts"))
    assert {"pharmgx", "drugphoto"} <= generate_catalog.load_skills_registry()
    assert generate_catalog.load_folder_to_alias()["pharmgx-reporter"] == "pharmgx"


def test_no_alias_is_defined_twice():
    """A runtime block may not shadow an entry still written in cli.py."""
    with pytest.raises(SkillManifestError, match="pharmgx"):
        cli._add_runtime_skills({"pharmgx": {}}, [PHARMGX])


# ---- the parser ------------------------------------------------------------------------------


def test_no_runtime_block_means_no_entries(tmp_path):
    folder = tmp_path / "plain"
    folder.mkdir()
    (folder / "SKILL.md").write_text("---\nname: plain\ndescription: x\n---\n")
    assert runtime_entries(folder) == []


def test_a_relative_demo_path_resolves_from_the_skill_folder(tmp_path):
    folder = _skill(tmp_path, "alias: toy\ndemo_args:\n- --input\n- ./demo.txt\n- --mode\n- fast")
    [(alias, entry)] = runtime_entries(folder)
    assert alias == "toy"
    assert entry["demo_args"] == ["--input", str(folder / "demo.txt"), "--mode", "fast"]
    assert entry["description"] == "A toy skill"


def test_modes_come_after_the_main_alias(tmp_path):
    folder = _skill(tmp_path, "alias: toy\nmodes:\n  toy-fast:\n    description: Fast mode\n    demo_args:\n    - --fast")
    assert [alias for alias, _ in runtime_entries(folder)] == ["toy", "toy-fast"]


def test_an_absolute_demo_path_is_refused(tmp_path):
    folder = _skill(tmp_path, "alias: toy\ndemo_args:\n- --input\n- /etc/passwd")
    with pytest.raises(SkillManifestError, match="relative"):
        runtime_entries(folder)


def test_a_flag_must_be_spelled_with_two_dashes(tmp_path):
    folder = _skill(tmp_path, "alias: toy\nallowed_extra_flags:\n- drug")
    with pytest.raises(SkillManifestError, match="--"):
        runtime_entries(folder)


def test_a_boolean_field_must_be_a_boolean(tmp_path):
    folder = _skill(tmp_path, "alias: toy\naccepts_genotypes: 'yes'")
    with pytest.raises(SkillManifestError, match="accepts_genotypes"):
        runtime_entries(folder)


def test_a_block_without_an_alias_is_refused(tmp_path):
    folder = _skill(tmp_path, "demo_args:\n- --demo")
    with pytest.raises(SkillManifestError, match="alias"):
        runtime_entries(folder)


_KEY = st.text(string.ascii_lowercase + "_", min_size=1, max_size=20).filter(lambda k: k not in RUNTIME_KEYS)


def test_a_misspelt_key_is_named_in_the_refusal(tmp_path):
    folder = _skill(tmp_path, "alias: toy\nallowed_flags:\n- --drug")
    with pytest.raises(SkillManifestError, match="allowed_flags"):
        runtime_entries(folder)


@settings(deadline=None)
@given(key=_KEY)
@example(key="true")  # YAML reads it as a bool key, so the refusal shows it as True
def test_any_unknown_key_is_refused(tmp_path_factory, key):
    """A misspelt key must fail loudly, not leave the default in place."""
    folder = _skill(tmp_path_factory.mktemp("s"), f"alias: toy\n{key}: 1")
    with pytest.raises(SkillManifestError, match="unknown keys"):
        runtime_entries(folder)


@pytest.mark.parametrize(("folder", "alias"), [
    ("rare-disease-rnaseq", "rdoutlier"),
    ("diff-visualizer", "diffviz"),
    ("genome-build-check", "genome-build-check"),
    ("marker-dominance-mapper", "marker-map"),
    ("pubmed-summariser", "pubmed-summariser"),
    ("galaxy-bridge", "galaxy"),
    ("crispr-screen-triage", "crispr-triage"),
    ("flow-bio", "flow"),
])
def test_cli_uses_manifest_registration(folder, alias):
    [(name, entry)] = runtime_entries(REPO / "skills" / folder)
    assert name == cli.resolve_skill_name(folder) == alias
    assert entry == cli.SKILLS[alias]
    assert entry["demo_args"] == ["--demo"]


def test_flow_search_can_still_take_multiple_values_without_input():
    entry = cli.SKILLS["flow"]
    assert entry["no_input_required"] is True
    assert entry["allowed_extra_flags_with_several_values"] == {"--search-samples"}


@pytest.mark.parametrize("setting", [
    "no_input_required: 1",
    "allowed_extra_flags_with_several_values: --search",
    "allowed_extra_flags_with_several_values: [--undeclared]",
])
def test_invalid_run_settings_are_rejected(tmp_path, setting):
    folder = _skill(tmp_path, f"alias: toy\n{setting}")
    with pytest.raises(SkillManifestError):
        runtime_entries(folder)
