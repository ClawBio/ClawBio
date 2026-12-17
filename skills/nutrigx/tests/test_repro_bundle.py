"""
test_repro_bundle.py — Tests for the NutriGx reproducibility bundle.

The bundle must reuse the shared clawbio.common reproducibility layer
(write_portable_commands_sh, write_environment_yml, write_checksums, sha256_file)
and write artefacts into <output_dir>/reproducibility/ following the
ClawBio-wide convention.
"""

import json
import subprocess
import sys
from pathlib import Path

from hypothesis import HealthCheck, given, settings
from hypothesis import strategies as st
import yaml

sys.path.insert(0, str(Path(__file__).parent.parent))
_PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

import nutrigx_repro_bundle as repro_bundle
from clawbio.common.checksums import sha256_file as common_sha256_file

SKILL_DIR = Path(__file__).parent.parent
SYNTHETIC = Path(__file__).parent / "synthetic_patient.csv"
PANEL = SKILL_DIR / "data" / "snp_panel.json"


def make_bundle(tmp_path):
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    (output_dir / "nutrigx_report.md").write_text("# report\n")
    repro_bundle.create_reproducibility_bundle(
        input_file=str(SYNTHETIC),
        output_dir=str(output_dir),
        panel_path=str(PANEL),
        args={"input": str(SYNTHETIC), "output": str(output_dir)},
    )
    return output_dir


def test_sha256_delegates_to_common_layer():
    assert repro_bundle.sha256_file is common_sha256_file


def test_commands_sh_in_reproducibility_dir(tmp_path):
    output_dir = make_bundle(tmp_path)
    cmd_path = output_dir / "reproducibility" / "commands.sh"
    assert cmd_path.exists()
    content = cmd_path.read_text()
    flat = content.replace(" \\\n  ", " ")
    assert content.startswith("#!/usr/bin/env bash")
    assert "CLAWBIO_ROOT" in content
    assert "nutrigx.py" in content
    assert '--input "$INPUT_FILE"' in flat
    assert '--output "$OUTPUT_DIR"' in flat
    assert '"${PYTHON:-python3}"' in content
    assert not any(line.startswith("python ") for line in content.splitlines())
    assert str(SKILL_DIR.parents[1]) not in content
    assert cmd_path.stat().st_mode & 0o111, "commands.sh must be executable"


def test_environment_yml_in_reproducibility_dir(tmp_path):
    output_dir = make_bundle(tmp_path)
    env_path = output_dir / "reproducibility" / "environment.yml"
    assert env_path.exists()
    content = env_path.read_text()
    assert "name: nutrigx" in content
    assert "python=3.12" in content
    assert "clawbio" not in content
    parsed = yaml.safe_load(content)
    assert parsed["name"] == "nutrigx"


def test_checksums_are_outputs_only_and_resolve_from_output_dir(tmp_path):
    output_dir = make_bundle(tmp_path)
    checksum_path = output_dir / "reproducibility" / "checksums.sha256"
    assert checksum_path.exists()
    lines = checksum_path.read_text().strip().splitlines()
    assert lines, "manifest must not be empty"
    for line in lines:
        digest, label = line.split("  ", 1)
        target = output_dir / label
        assert target.exists(), f"label {label!r} must resolve from output_dir"
        assert common_sha256_file(target) == digest
    labels = [line.split("  ", 1)[1] for line in lines]
    assert "nutrigx_report.md" in labels
    assert "reproducibility/commands.sh" in labels
    assert "reproducibility/environment.yml" in labels
    assert "reproducibility/provenance.json" in labels
    # Inputs are attested in provenance.json, not the sha256sum manifest.
    assert SYNTHETIC.name not in labels
    assert PANEL.name not in labels


def test_checksums_cover_result_json_and_figures_when_present(tmp_path):
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    (output_dir / "nutrigx_report.md").write_text("# report\n")
    (output_dir / "result.json").write_text("{}\n")
    (output_dir / "nutrigx_radar.png").write_bytes(b"radar")
    (output_dir / "nutrigx_heatmap.png").write_bytes(b"heatmap")
    repro_bundle.create_reproducibility_bundle(
        input_file=str(SYNTHETIC),
        output_dir=str(output_dir),
        panel_path=str(PANEL),
        args={"input": str(SYNTHETIC), "output": str(output_dir)},
    )
    lines = (output_dir / "reproducibility" / "checksums.sha256").read_text().strip().splitlines()
    labels = {line.split("  ", 1)[1] for line in lines}
    assert labels == {
        "nutrigx_report.md",
        "result.json",
        "nutrigx_radar.png",
        "nutrigx_heatmap.png",
        "reproducibility/commands.sh",
        "reproducibility/environment.yml",
        "reproducibility/provenance.json",
    }


def test_checksums_skip_figures_when_no_figures_is_set(tmp_path):
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    (output_dir / "nutrigx_report.md").write_text("# report\n")
    (output_dir / "result.json").write_text("{}\n")
    (output_dir / "nutrigx_radar.png").write_bytes(b"stale")
    repro_bundle.create_reproducibility_bundle(
        input_file=str(SYNTHETIC),
        output_dir=str(output_dir),
        panel_path=str(PANEL),
        args={"input": str(SYNTHETIC), "output": str(output_dir), "no_figures": True},
    )
    lines = (output_dir / "reproducibility" / "checksums.sha256").read_text().strip().splitlines()
    labels = {line.split("  ", 1)[1] for line in lines}
    assert "nutrigx_radar.png" not in labels
    assert "result.json" in labels


def test_cli_run_writes_result_json_before_checksums(tmp_path):
    out_dir = tmp_path / "cli_out"
    proc = subprocess.run(
        [
            sys.executable,
            str(SKILL_DIR / "nutrigx.py"),
            "--input",
            str(SYNTHETIC),
            "--output",
            str(out_dir),
        ],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr
    checksum_path = out_dir / "reproducibility" / "checksums.sha256"
    lines = checksum_path.read_text().strip().splitlines()
    by_label = dict(reversed(line.split("  ", 1)) for line in lines)
    for expected in (
        "nutrigx_report.md",
        "result.json",
        "nutrigx_radar.png",
        "nutrigx_heatmap.png",
        "reproducibility/commands.sh",
        "reproducibility/environment.yml",
        "reproducibility/provenance.json",
    ):
        assert expected in by_label, f"{expected} missing from checksums.sha256"
        assert common_sha256_file(out_dir / expected) == by_label[expected]


def test_missing_report_raises(tmp_path):
    output_dir = tmp_path / "out"
    output_dir.mkdir()  # no nutrigx_report.md on disk
    try:
        repro_bundle.create_reproducibility_bundle(
            input_file=str(SYNTHETIC),
            output_dir=str(output_dir),
            panel_path=str(PANEL),
            args={},
        )
    except FileNotFoundError as exc:
        assert "nutrigx_report.md" in str(exc)
    else:
        raise AssertionError("bundle built without the report it must attest")


def test_provenance_json(tmp_path):
    output_dir = make_bundle(tmp_path)
    prov_path = output_dir / "reproducibility" / "provenance.json"
    assert prov_path.exists()
    prov = json.loads(prov_path.read_text())
    assert prov["tool"] == "ClawBio NutriGx Advisor"
    assert prov["input_file"] == SYNTHETIC.name
    assert prov["input_sha256"] == common_sha256_file(SYNTHETIC)
    assert prov["panel_sha256"] == common_sha256_file(PANEL)
    assert "timestamp" in prov
    assert "args" in prov
    assert b"\r" not in prov_path.read_bytes(), "provenance.json must be LF-only"


def test_version_is_consistent():
    assert repro_bundle.VERSION == "0.2.0"
    skill_md = (SKILL_DIR / "SKILL.md").read_text()
    assert "version: 0.2.0" in skill_md
    nutrigx_src = (SKILL_DIR / "nutrigx.py").read_text()
    assert 'version="0.1.0"' not in nutrigx_src
    assert "version=VERSION" in nutrigx_src


def test_report_footer_points_at_reproducibility_dir():
    import generate_report as gr

    src = Path(gr.__file__).read_text()
    assert "`reproducibility/` subdirectory" in src


def test_commands_sh_is_valid_bash_and_takes_input_from_a_variable(tmp_path):
    import subprocess

    output_dir = make_bundle(tmp_path)
    script = output_dir / "reproducibility" / "commands.sh"
    content = script.read_text()
    flat = content.replace(" \\\n  ", " ")
    assert "<your_genetic_file>" not in content, "angle brackets are shell redirections"
    assert '--input "$INPUT_FILE"' in flat
    assert "--panel" not in content, "no custom panel was used"
    subprocess.run(["bash", "-n", str(script)], check=True)


def test_commands_sh_requires_panel_when_a_custom_panel_was_used(tmp_path):
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    (output_dir / "nutrigx_report.md").write_text("# report\n")
    repro_bundle.create_reproducibility_bundle(
        input_file=str(SYNTHETIC),
        output_dir=str(output_dir),
        panel_path=str(PANEL),
        args={"input": str(SYNTHETIC), "output": str(output_dir), "panel": str(PANEL)},
    )
    content = (output_dir / "reproducibility" / "commands.sh").read_text()
    flat = content.replace(" \\\n  ", " ")
    assert '--panel "$PANEL_FILE"' in flat
    assert str(PANEL) not in content, "the panel path must not be recorded"


def test_safe_write_refuses_symlinked_file_and_parent(tmp_path):
    from path_safety import safe_write_text

    target_dir = tmp_path / "elsewhere"
    target_dir.mkdir()

    link_file = tmp_path / "report.md"
    link_file.symlink_to(target_dir / "hijacked.md")
    try:
        safe_write_text(link_file, "x")
    except ValueError as exc:
        assert "symbolic link" in str(exc)
    else:
        raise AssertionError("wrote through a symlinked file")

    link_dir = tmp_path / "out_link"
    link_dir.symlink_to(target_dir)
    try:
        safe_write_text(link_dir / "report.md", "x")
    except ValueError as exc:
        assert "symbolic link" in str(exc)
    else:
        raise AssertionError("wrote through a symlinked parent directory")

    assert not any(target_dir.iterdir()), "a write escaped to the symlink target"

    real = tmp_path / "real"
    real.mkdir()
    safe_write_text(real / "report.md", "first")
    safe_write_text(real / "report.md", "second")
    assert (real / "report.md").read_text() == "second"


_SAFE_SEGMENT = st.text(
    st.characters(whitelist_categories=("Lu", "Ll", "Nd"), whitelist_characters="_-"),
    min_size=3,
    max_size=16,
)


@settings(max_examples=25, deadline=None, suppress_health_check=[HealthCheck.function_scoped_fixture])
@given(
    fmt=st.sampled_from(["auto", "23andme", "ancestry", "myheritage", "vcf"]),
    no_figures=st.booleans(),
    custom_panel=st.booleans(),
    has_result_json=st.booleans(),
    has_figures=st.booleans(),
    secret_tag=_SAFE_SEGMENT,
)
def test_repro_bundle_invariants_across_options(
    tmp_path_factory,
    fmt: str,
    no_figures: bool,
    custom_panel: bool,
    has_result_json: bool,
    has_figures: bool,
    secret_tag: str,
) -> None:
    """For any flag/output combination, paths never leak and every generated output is checksummed."""
    root = tmp_path_factory.mktemp(f"secret_{secret_tag}")
    output_dir = root / "out"
    output_dir.mkdir()
    (output_dir / "nutrigx_report.md").write_text("# report\n", encoding="utf-8")
    if has_result_json:
        (output_dir / "result.json").write_text('{"ok": true}\n', encoding="utf-8")
    if has_figures:
        (output_dir / "nutrigx_radar.png").write_bytes(b"radar")
        (output_dir / "nutrigx_heatmap.png").write_bytes(b"heatmap")

    args = {
        "input": str(SYNTHETIC),
        "output": str(output_dir),
        "format": fmt,
        "no_figures": no_figures,
    }
    if custom_panel:
        args["panel"] = str(PANEL)

    repro_bundle.create_reproducibility_bundle(
        input_file=str(SYNTHETIC),
        output_dir=str(output_dir),
        panel_path=str(PANEL),
        args=args,
    )

    commands_text = (output_dir / "reproducibility" / "commands.sh").read_text(encoding="utf-8")
    flat = commands_text.replace(" \\\n  ", " ")
    assert secret_tag not in commands_text
    assert str(SYNTHETIC) not in commands_text
    assert str(PANEL) not in commands_text
    assert '--input "$INPUT_FILE"' in flat
    assert '--output "$OUTPUT_DIR"' in flat
    assert (f"--format {fmt}" in flat)
    assert ('--panel "$PANEL_FILE"' in flat) is custom_panel
    assert ("--no-figures" in flat) is no_figures

    env_text = (output_dir / "reproducibility" / "environment.yml").read_text(encoding="utf-8")
    assert "clawbio" not in env_text

    checksum_lines = (output_dir / "reproducibility" / "checksums.sha256").read_text(encoding="utf-8").strip().splitlines()
    by_label = dict(reversed(line.split("  ", 1)) for line in checksum_lines)
    expected_labels = {
        "nutrigx_report.md",
        "reproducibility/commands.sh",
        "reproducibility/environment.yml",
        "reproducibility/provenance.json",
    }
    if has_result_json:
        expected_labels.add("result.json")
    if has_figures and not no_figures:
        expected_labels.update({"nutrigx_radar.png", "nutrigx_heatmap.png"})
    assert set(by_label) == expected_labels
    for label, digest in by_label.items():
        assert common_sha256_file(output_dir / label) == digest
