"""Reproducibility helpers for ClawBio skills.

Provides write_checksums, write_environment_yml, write_commands_sh,
write_conda_lock, write_ro_crate (RO-Crate 1.1), and portable-bundle helpers
(ReproPath, ReproShellArg, ReproCommand, write_portable_commands_sh), all
writing into <output_dir>/reproducibility/.
"""

from __future__ import annotations

import json
import shlex
import subprocess
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Union

from clawbio.common.checksums import sha256_file
from clawbio.common.textio import write_text_lf, write_text_lf_atomic


@dataclass
class ReproPath:
    """A path reference that renders portably in reproducibility scripts.

    anchor controls how the path is rendered in commands.sh:
      "repo_root"  → $CLAWBIO_ROOT/<path relative to repo root>
      "output_dir" → $OUTPUT_DIR/<path relative to output dir>
      "auto"       → $CLAWBIO_ROOT/<rel> when inside the repo, else the
                     absolute path (for user-supplied inputs outside the repo)
    """

    path: Path
    anchor: str = "auto"

    def __post_init__(self) -> None:
        self.path = Path(self.path)


@dataclass(frozen=True)
class ReproShellArg:
    """A trusted shell expression that must expand at replay time.

    Quote any literal part separately, e.g. ``'"$INPUT_DIR"/' + shlex.quote(name)``.
    Pass user-supplied values as plain strings instead.
    """

    value: str


@dataclass
class ReproCommand:
    """Structured representation of a reproducibility command.

    Used by write_portable_commands_sh to generate a portable commands.sh.
    Each string in ``args`` is one literal argument. Use ``ReproShellArg`` for
    shell expressions that must expand during replay.
    """

    script_path: Path
    args: list[Union[str, ReproPath, ReproShellArg]] = field(default_factory=list)
    comment: str = ""
    preflight: list[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        self.script_path = Path(self.script_path)


def _make_executable(path: Path) -> None:
    """Add an execute bit wherever the file is already readable.

    A blanket ``| 0o111`` would hand group and other execute on a 0600 file
    written under a restrictive umask; mirroring the read bits keeps 0644 -> 0755
    and 0600 -> 0700.
    """
    mode = path.stat().st_mode
    path.chmod(mode | ((mode & 0o444) >> 2))


# Shell lines that set CLAWBIO_ROOT at replay time. The bundle is shared, so the
# generating machine's checkout path is never written into it: an explicit
# CLAWBIO_ROOT wins, else the nearest folder holding skills/ above the bundle,
# else above the directory the script is run from.
# CLAWBIO_ROOT_SEARCH leaves CLAWBIO_ROOT empty when nothing is found, for a
# script with its own fallback; CLAWBIO_ROOT_LOCATOR also exits with a hint.
CLAWBIO_ROOT_SEARCH = [
    'if [ -z "${CLAWBIO_ROOT:-}" ]; then',
    '  for _start in "$SCRIPT_DIR" "$PWD"; do',
    '    _dir="$_start"',
    '    while [ "$_dir" != "/" ] && [ ! -d "$_dir/skills" ]; do _dir="$(dirname "$_dir")"; done',
    '    if [ -d "$_dir/skills" ]; then CLAWBIO_ROOT="$_dir"; break; fi',
    "  done",
    "fi",
    'CLAWBIO_ROOT="${CLAWBIO_ROOT:-}"',
]
CLAWBIO_ROOT_LOCATOR = [
    *CLAWBIO_ROOT_SEARCH,
    'if [ ! -d "$CLAWBIO_ROOT/skills" ]; then',
    '  echo "Cannot find the ClawBio checkout (CLAWBIO_ROOT=${CLAWBIO_ROOT:-unset})." >&2',
    '  echo "Run this from inside a ClawBio clone, or set CLAWBIO_ROOT=/path/to/ClawBio." >&2',
    "  exit 1",
    "fi",
]


def write_portable_commands_sh(
    output_dir: Path | str,
    command: ReproCommand,
    *,
    repo_root: Path | str | None = None,
) -> Path:
    """Write reproducibility/commands.sh with portable path references.

    The script finds CLAWBIO_ROOT at replay time (CLAWBIO_ROOT_LOCATOR) and
    OUTPUT_DIR from its own location, then renders ReproPath arguments as shell
    variable expansions so the bundle can be replayed on any machine that has
    the repo checked out. The checkout path of the generating machine is never
    written. ``repo_root`` is only used to make paths inside it relative.
    """
    output_dir = Path(output_dir)
    repro_dir = output_dir / "reproducibility"
    repro_dir.mkdir(parents=True, exist_ok=True)

    repo_root_resolved = Path(repo_root).resolve() if repo_root else None

    def render_arg(arg: str | ReproPath | ReproShellArg) -> str:
        if isinstance(arg, ReproShellArg):
            return arg.value
        if not isinstance(arg, ReproPath):
            # Keep literal carriage returns out of the script's LF normalisation.
            return r"$'\r'".join(shlex.quote(part) for part in arg.split("\r"))
        p = arg.path
        if arg.anchor in ("repo_root", "auto") and repo_root_resolved is not None:
            try:
                rel = p.resolve().relative_to(repo_root_resolved)
                return f'"$CLAWBIO_ROOT/{rel.as_posix()}"'
            except ValueError:
                pass
        if arg.anchor == "output_dir":
            if p == output_dir:
                return '"$OUTPUT_DIR"'
            try:
                rel = p.relative_to(output_dir)
                return f'"$OUTPUT_DIR/{rel.as_posix()}"'
            except ValueError:
                pass
        return f'"{p.as_posix()}"'

    rendered = [render_arg(a) for a in command.args]
    script_ref = f'"$CLAWBIO_ROOT/{command.script_path.as_posix()}"'

    parts = [f'"${{PYTHON:-python3}}" {script_ref}'] + rendered
    if len(parts) <= 2:
        cmd_line = " ".join(parts)
    else:
        cmd_line = parts[0] + " \\\n  " + " \\\n  ".join(parts[1:])

    lines = ["#!/usr/bin/env bash"]
    if command.comment:
        lines.append(f"# {command.comment}")
    lines += [
        "set -euo pipefail",
        'SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"',
        'OUTPUT_DIR="$(dirname "$SCRIPT_DIR")"',
        *CLAWBIO_ROOT_LOCATOR,
        "",
    ]
    if command.preflight:
        lines.extend(command.preflight)
        lines.append("")
    lines.append(cmd_line)

    content = "\n".join(lines) + "\n"
    path = repro_dir / "commands.sh"
    write_text_lf_atomic(path, content)
    _make_executable(path)
    return path


def write_checksums(
    paths: list[Path | str],
    output_dir: Path | str,
    anchor: Path | str | None = None,
) -> Path:
    """Write sha256sum-compatible checksums for output files.

    Each line: '<sha256>  <label>'
    - If anchor is None, label is the bare filename.
    - If anchor is given, label is the path relative to anchor.

    Files that do not exist are silently skipped.
    Creates reproducibility/ if it doesn't exist.
    Returns the path of the written checksums.sha256 file.
    """
    output_dir = Path(output_dir)
    repro_dir = output_dir / "reproducibility"
    repro_dir.mkdir(parents=True, exist_ok=True)

    anchor_path = Path(anchor) if anchor is not None else None
    lines: list[str] = []
    for p in paths:
        p = Path(p)
        if not p.exists():
            continue
        if anchor_path is not None:
            try:
                label = p.relative_to(anchor_path).as_posix()
            except ValueError:
                label = p.name
        else:
            label = p.name
        lines.append(f"{sha256_file(p)}  {label}")

    checksum_path = repro_dir / "checksums.sha256"
    write_text_lf(checksum_path, "\n".join(lines) + ("\n" if lines else ""))
    return checksum_path


def write_environment_yml(
    output_dir: Path | str,
    env_name: str,
    pip_deps: list[str],
    conda_deps: list[str] | None = None,
    python_version: str = "3.12",
    channels: list[str] | None = None,
) -> Path:
    """Write reproducibility/environment.yml for a ClawBio skill.

    Args:
        output_dir:     Skill output directory.
        env_name:       Conda environment name (e.g. 'clawbio-cell-detection').
        pip_deps:       Packages to install via pip (e.g. ['cellpose>=4.0']).
        conda_deps:     Extra conda packages beyond python (e.g. ['numpy', 'scipy']).
                        Do not include 'python=X.Y' here — use python_version instead.
        python_version: Python version string (default '3.12', the floor in
                        pyproject.toml's requires-python).
        channels:       Conda channels in priority order (default ['conda-forge']).
                        Pass e.g. ['conda-forge', 'bioconda'] when a conda_dep
                        (such as nextflow) only lives on bioconda, otherwise the
                        recipe cannot be installed.

    Returns the path of the written environment.yml file.
    """
    output_dir = Path(output_dir)
    repro_dir = output_dir / "reproducibility"
    repro_dir.mkdir(parents=True, exist_ok=True)

    # Strip any python= entries from conda_deps to avoid duplicating the python line.
    filtered_conda = [d for d in (conda_deps or []) if not d.lower().startswith("python=")]
    conda_lines = "\n".join(f"  - {dep}" for dep in filtered_conda)
    conda_block = f"\n{conda_lines}" if conda_lines else ""

    # Only emit the pip block when there are pip deps - empty pip: is invalid YAML for conda.
    if pip_deps:
        pip_lines = "\n".join(f"      - {dep}" for dep in pip_deps)
        pip_block = f"  - pip:\n{pip_lines}\n"
    else:
        pip_block = ""

    channel_lines = "\n".join(f"  - {ch}" for ch in (channels or ["conda-forge"]))

    content = f"""name: {env_name}
channels:
{channel_lines}
dependencies:
  - python={python_version}{conda_block}
  - pip
{pip_block}"""
    path = repro_dir / "environment.yml"
    write_text_lf(path, content)
    return path


def write_commands_sh(output_dir: Path | str, command: str) -> Path:
    """Write reproducibility/commands.sh containing the exact command to reproduce a run.

    Args:
        output_dir: Skill output directory.
        command:    The full CLI command string (may be multi-line with continuations).

    Creates reproducibility/ if it doesn't exist.
    Returns the path of the written commands.sh file.
    """
    output_dir = Path(output_dir)
    repro_dir = output_dir / "reproducibility"
    repro_dir.mkdir(parents=True, exist_ok=True)

    content = f"#!/usr/bin/env bash\n{command}\n"
    path = repro_dir / "commands.sh"
    write_text_lf_atomic(path, content)
    _make_executable(path)
    return path


def write_conda_lock(output_dir: Path | str) -> Path:
    """Write reproducibility/conda-lock.yml from an existing environment.yml.

    Runs ``conda-lock lock`` in the reproducibility directory. conda-lock
    defaults to multi-platform resolution and writes conda-lock.yml.

    Args:
        output_dir: Skill output directory containing reproducibility/environment.yml.

    Raises:
        FileNotFoundError: If reproducibility/environment.yml is missing.
        subprocess.CalledProcessError: If conda-lock exits with a non-zero status.

    Returns the path of the written conda-lock.yml file.
    """
    output_dir = Path(output_dir)
    repro_dir = output_dir / "reproducibility"
    if not (repro_dir / "environment.yml").exists():
        raise FileNotFoundError(repro_dir / "environment.yml")

    try:
        subprocess.run(
            ["conda-lock", "lock", "-f", "environment.yml"],
            cwd=repro_dir,
            check=True,
        )
    except FileNotFoundError:
        raise FileNotFoundError(
            "conda-lock is not installed. Install it with: pip install conda-lock"
        )
    return repro_dir / "conda-lock.yml"


def write_ro_crate(
    output_dir: Path | str,
    *,
    skill_name: str,
    skill_version: str,
    script_path: str,
    description: str = "",
    completed_at: str | None = None,
    params: dict | None = None,
) -> Path:
    """Write an RO-Crate 1.1 ro-crate-metadata.json to output_dir.

    Includes a CreateAction for run provenance (schema.org).
    Returns the path of the written file.

    Warning: every file under output_dir is packaged into the crate metadata
    via rglob("*"). Callers must not place sensitive files (credentials, raw
    patient data) in output_dir before calling this function.
    """
    from rocrate.rocrate import ROCrate
    from rocrate.model import ContextEntity

    output_dir = Path(output_dir)
    completed_at = completed_at or datetime.now(timezone.utc).isoformat()
    action_id = "#run"

    crate = ROCrate(version="1.1")
    crate.name = f"{skill_name} run"
    crate.description = description
    crate.root_dataset["version"] = skill_version
    crate.root_dataset["datePublished"] = completed_at
    crate.root_dataset["license"] = {"@id": "https://spdx.org/licenses/MIT.html"}

    # Add output files - library manages hasPart automatically
    result_refs = []
    for f in sorted(output_dir.rglob("*")):
        if f.is_file() and f.name != "ro-crate-metadata.json":
            rel = str(f.relative_to(output_dir))
            crate.add_file(f, dest_path=rel)
            result_refs.append({"@id": rel})

    # Script as contextual entity - not physically in the crate
    crate.add(ContextEntity(crate, script_path, properties={
        "@type": "SoftwareSourceCode",
        "name": skill_name,
        "version": skill_version,
        "programmingLanguage": {"@id": "https://www.python.org/"},
    }))

    # Flatten PropertyValue params as top-level entities
    param_refs = []
    for k, v in (params or {}).items():
        crate.add(ContextEntity(crate, f"#{k}", properties={
            "@type": "PropertyValue",
            "name": k,
            "value": str(v),
        }))
        param_refs.append({"@id": f"#{k}"})

    action_props = {
        "@type": "CreateAction",
        "name": f"{skill_name} execution",
        "instrument": {"@id": script_path},
        "endTime": completed_at,
        "result": result_refs,
    }
    if param_refs:
        action_props["object"] = param_refs
    action = crate.add(ContextEntity(crate, action_id, properties=action_props))
    crate.root_dataset["mentions"] = action

    path = output_dir / "ro-crate-metadata.json"
    path.write_text(json.dumps(crate.metadata.generate(), indent=2))
    return path
