"""
nutrigx_repro_bundle.py — Creates reproducibility artefacts for NutriGx Advisor

Delegates to the shared clawbio.common reproducibility layer.
Outputs (in <output_dir>/reproducibility/): commands.sh, environment.yml,
checksums.sha256, provenance.json
"""

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

_PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.checksums import sha256_file  # noqa: E402
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    ReproShellArg,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)
from clawbio.common.textio import write_text_lf  # noqa: E402

VERSION = "0.2.0"


def create_reproducibility_bundle(input_file: str, output_dir: str, panel_path: str, args: dict):
    output_dir = Path(output_dir)
    report_path = output_dir / "nutrigx_report.md"
    if not report_path.exists():
        raise FileNotFoundError(
            f"cannot build reproducibility bundle: {report_path} was not generated"
        )
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    # Only non-identifying arguments are echoed into artefacts. args carries
    # --input, --output and --panel, whose paths identify a person or a machine;
    # provenance.json deliberately stores only the input *basename*, so writing
    # the full path into commands.sh and into the args block below undid that.
    SAFE_ARG_KEYS = ("format", "no_figures")
    safe_args = {k: args[k] for k in SAFE_ARG_KEYS if k in args}
    safe_args["custom_panel"] = bool(args.get("panel"))

    preflight = [
        'INPUT_FILE="${INPUT_FILE:?set INPUT_FILE to your genetic data file}"',
    ]
    cmd_args: list[str | ReproPath | ReproShellArg] = [
        "--input",
        ReproShellArg('"$INPUT_FILE"'),
        "--output",
        ReproPath(output_dir, anchor="output_dir"),
    ]
    # A custom panel changes every score, so a replay must use it too. Its path
    # is not recorded either, but the script refuses to run without one.
    if safe_args["custom_panel"]:
        preflight.append(
            'PANEL_FILE="${PANEL_FILE:?set PANEL_FILE to the custom SNP panel used}"'
        )
        cmd_args.extend(["--panel", ReproShellArg('"$PANEL_FILE"')])
    for k in SAFE_ARG_KEYS:
        v = safe_args.get(k)
        if not v:
            continue
        flag = f"--{k.replace('_', '-')}"
        if isinstance(v, bool):
            cmd_args.append(flag)
        else:
            cmd_args.extend([flag, str(v)])

    commands_path = write_portable_commands_sh(
        output_dir,
        ReproCommand(
            script_path=Path("skills/nutrigx/nutrigx.py"),
            args=cmd_args,
            comment=f"NutriGx Advisor v{VERSION} — Reproducibility Script (Generated: {timestamp})",
            preflight=preflight,
        ),
        repo_root=_PROJECT_ROOT,
    )

    # pip_deps stays empty: nutrigx imports clawbio.common via sys.path from the checkout.
    environment_path = write_environment_yml(
        output_dir,
        env_name="nutrigx",
        conda_deps=["numpy>=1.26", "pandas>=2.2", "matplotlib>=3.8", "seaborn>=0.13"],
        pip_deps=[],
    )

    provenance = {
        "tool": "ClawBio NutriGx Advisor",
        "version": VERSION,
        "timestamp": timestamp,
        "input_file": Path(input_file).name,
        "input_sha256": sha256_file(input_file),
        "panel_sha256": sha256_file(panel_path),
        "args": safe_args,
    }
    provenance_path = output_dir / "reproducibility" / "provenance.json"
    write_text_lf(
        provenance_path,
        json.dumps(provenance, indent=2) + "\n",
    )

    # Manifest covers outputs only, labelled relative to output_dir so that
    # `cd <output_dir> && sha256sum -c reproducibility/checksums.sha256` passes.
    # Written last so it covers result.json, figures, and reproducibility files.
    checksum_targets = [
        report_path,
        output_dir / "result.json",
    ]
    if not safe_args.get("no_figures"):
        checksum_targets.extend([
            output_dir / "nutrigx_radar.png",
            output_dir / "nutrigx_heatmap.png",
        ])
    checksum_targets.extend([commands_path, environment_path, provenance_path])
    write_checksums(checksum_targets, output_dir, anchor=output_dir)
