"""Tests for clawbio.common.skill_manifest: the one reader of SKILL.md frontmatter."""

import re
import sys
from pathlib import Path

import pytest
from hypothesis import given, strategies as st

from clawbio.common.skill_manifest import SkillManifestError, read_skill_manifest

SKILLS_DIR = Path(__file__).resolve().parents[3] / "skills"

SEMVER = st.tuples(*[st.integers(0, 999)] * 3).map(lambda t: ".".join(map(str, t)))
LICENCE = st.sampled_from(["MIT", "Apache-2.0", "GPL-3.0", "cc-by-nc-sa-4.0"])


def _skill(tmp_path: Path, frontmatter: str, body: str = "") -> Path:
    (tmp_path / "SKILL.md").write_text(f"---\n{frontmatter}\n---\n\n# Demo\n{body}", encoding="utf-8")
    return tmp_path


@given(version=SEMVER, decoy=SEMVER, licence=LICENCE, decoy_licence=LICENCE)
def test_reads_frontmatter_never_the_body(tmp_path_factory, version, decoy, licence, decoy_licence):
    folder = _skill(
        tmp_path_factory.mktemp("s"),
        f"name: demo\nlicense: {licence}\nmetadata:\n  version: {version}",
        body=f"\n---\nlicense: {decoy_licence}\nmetadata:\n  version: {decoy}\n---\n",
    )
    manifest = read_skill_manifest(folder)
    assert manifest.version == version
    assert manifest.license == licence


def test_reads_named_fields_from_metadata(tmp_path):
    folder = _skill(tmp_path, "\n".join([
        "name: demo",
        "description: A demo skill",
        "license: MIT",
        "metadata:",
        "  version: 1.2.3",
        "  tags: [a, b]",
        "  model_license: cc-by-nc-sa-4.0",
        "  data_license: CC0-1.0",
    ]))
    m = read_skill_manifest(folder)
    assert (m.name, m.description, m.license, m.version) == ("demo", "A demo skill", "MIT", "1.2.3")
    assert m.tags == ("a", "b")
    assert (m.model_license, m.data_license) == ("cc-by-nc-sa-4.0", "CC0-1.0")


def test_absent_artefact_licences_are_empty_not_permissive(tmp_path):
    """No third-party artefact declared is not a claim that one is permissive."""
    m = read_skill_manifest(_skill(tmp_path, "name: demo\nlicense: MIT\nmetadata:\n  version: 0.1.0"))
    assert (m.model_license, m.data_license, m.tags) == ("", "", ())


def test_top_level_keys_other_than_the_spec_four_are_not_read(tmp_path):
    """Legacy top-level placement is gone: every skill nests under `metadata:`."""
    m = read_skill_manifest(_skill(tmp_path, "name: demo\nversion: 9.9.9\nmodel_license: x\nmetadata:\n  version: 1.0.0"))
    assert m.version == "1.0.0"
    assert m.model_license == ""


def test_missing_version_raises_only_when_version_is_read(tmp_path):
    m = read_skill_manifest(_skill(tmp_path, "name: demo\nlicense: MIT\nmetadata:\n  tags: [x]"))
    assert (m.license, m.tags) == ("MIT", ("x",))
    with pytest.raises(SkillManifestError, match="metadata.version"):
        m.version


@pytest.mark.parametrize("text", [
    "# no frontmatter\n",
    "---\n- just\n- a list\n---\n",
    "---\nname: s\ndescription: foo: bar\n---\n",  # invalid YAML: callers catch one error type
])
def test_missing_or_non_mapping_frontmatter_raises_on_read(tmp_path, text):
    (tmp_path / "SKILL.md").write_text(text, encoding="utf-8")
    with pytest.raises(SkillManifestError):
        read_skill_manifest(tmp_path)


def test_walks_up_from_a_file_in_a_subfolder(tmp_path):
    _skill(tmp_path, "name: demo\nmetadata:\n  version: 0.3.0")
    (tmp_path / "core").mkdir()
    assert read_skill_manifest(tmp_path / "core" / "report.py").version == "0.3.0"


def test_without_a_skill_md_raises(tmp_path):
    with pytest.raises(SkillManifestError, match="SKILL.md"):
        read_skill_manifest(tmp_path / "orphan.py")


def test_has_no_regex_fallback_without_pyyaml(tmp_path, monkeypatch):
    """Without PyYAML it fails loudly rather than falling back to regexes that
    backtrack catastrophically on crafted frontmatter (ReDoS)."""
    folder = _skill(tmp_path, "name: x\ndependencies:\n" + "  a: 1\n" * 5000)
    monkeypatch.setitem(sys.modules, "yaml", None)
    with pytest.raises(ImportError):
        read_skill_manifest(folder)


def test_every_shipped_skill_has_a_readable_manifest_with_a_version():
    for skill_md in sorted(SKILLS_DIR.glob("*/SKILL.md")):
        assert read_skill_manifest(skill_md.parent).version, skill_md.parent.name


def test_folds_a_block_scalar_description(tmp_path):
    """Moved from bigquery-public's tests, which pinned the old catalog parser."""
    m = read_skill_manifest(_skill(tmp_path, "name: demo\ndescription: >-\n  First line\n  second line\nmetadata:\n  tags: [one, two]"))
    assert m.description == "First line second line"
    assert m.tags == ("one", "two")


# --- network hosts, declared in the spec's free-text `compatibility` field ---

HOST = st.from_regex(r"(\*\.)?[a-z][a-z0-9-]{0,8}(\.[a-z][a-z0-9-]{0,8}){1,3}(:[1-9][0-9]{1,4})?", fullmatch=True)
# srt allow-list syntax: a hostname, optionally `*.` in front and `:port` behind.
_HOSTNAME = re.compile(r"(\*\.)?[a-z0-9-]+(\.[a-z0-9-]+)+(:\d{1,5})?")


def test_reads_network_hosts_from_compatibility(tmp_path):
    folder = _skill(tmp_path, 'name: demo\ncompatibility: "Needs network access to a.org, *.b.org, c.org:8443"\n'
                              "metadata:\n  version: 1.0.0")
    assert read_skill_manifest(folder).network_hosts == ("a.org", "*.b.org", "c.org:8443")


def test_no_compatibility_means_no_network_hosts(tmp_path):
    assert read_skill_manifest(_skill(tmp_path, "name: demo\nmetadata:\n  version: 1.0.0")).network_hosts == ()


def test_network_sentence_can_sit_among_other_requirements(tmp_path):
    folder = _skill(tmp_path, 'name: demo\ncompatibility: "Needs Rscript on PATH; Needs network access to a.org, b.org."\n'
                              "metadata:\n  version: 1.0.0")
    assert read_skill_manifest(folder).network_hosts == ("a.org", "b.org")


@given(hosts=st.lists(HOST, min_size=1, max_size=6, unique=True), before=st.booleans(), after=st.booleans(),
       period=st.booleans())
def test_network_hosts_round_trip_through_the_sentence(tmp_path_factory, hosts, before, after, period):
    sentence = "Needs network access to " + ", ".join(hosts) + ("." if period else "")
    parts = (["Needs Rscript on PATH"] if before else []) + [sentence] + (["Runs on Linux and macOS"] if after else [])
    folder = _skill(tmp_path_factory.mktemp("s"),
                    f'name: demo\ncompatibility: "{"; ".join(parts)}"\nmetadata:\n  version: 1.0.0')
    assert read_skill_manifest(folder).network_hosts == tuple(hosts)


def _skill_folders():
    return sorted(d for d in SKILLS_DIR.iterdir() if (d / "SKILL.md").is_file())


@pytest.mark.parametrize("folder", _skill_folders(), ids=lambda d: d.name)
def test_every_declared_network_host_is_a_hostname_srt_accepts(folder):
    m = read_skill_manifest(folder)
    assert all(_HOSTNAME.fullmatch(h) for h in m.network_hosts), m.network_hosts
    # A compatibility line that talks about the network but parses to no hosts is a typo in the sentence.
    raw = (folder / "SKILL.md").read_text(encoding="utf-8").split("---")[1]
    compat = next((l for l in raw.splitlines() if l.startswith("compatibility:")), "")
    assert "network" not in compat.lower() or m.network_hosts, f"{folder.name}: {compat!r} names no host"


def test_clinical_trial_finder_declares_every_host_its_code_fetches():
    # constants.CT_API, constants.EUCTR_API, gwas_bridge._GWAS_API, opentargets.OT_GRAPHQL
    assert set(read_skill_manifest(SKILLS_DIR / "clinical-trial-finder").network_hosts) == {
        "clinicaltrials.gov", "www.clinicaltrialsregister.eu", "www.ebi.ac.uk", "api.platform.opentargets.org"}
