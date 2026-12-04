"""Standalone stand-in for clawbio.common.reproducibility.

The entry point uses ClawBio's own helpers when it runs inside a ClawBio checkout.
Outside one, it uses these, which write the same three files in the same format:
reproducibility/commands.sh, environment.yml and checksums.sha256.
"""
from __future__ import annotations

import hashlib
from dataclasses import dataclass, field
from pathlib import Path

ROOT_LOCATOR = [
    'if [ -z "${CLAWBIO_ROOT:-}" ]; then',
    '  for _start in "$SCRIPT_DIR" "$PWD"; do',
    '    _dir="$_start"',
    '    while [ "$_dir" != "/" ] && [ ! -d "$_dir/skills" ]; do _dir="$(dirname "$_dir")"; done',
    '    if [ -d "$_dir/skills" ]; then CLAWBIO_ROOT="$_dir"; break; fi',
    "  done",
    "fi",
    'CLAWBIO_ROOT="${CLAWBIO_ROOT:-}"',
    'if [ ! -d "$CLAWBIO_ROOT/skills" ]; then',
    '  echo "Cannot find the repository root (CLAWBIO_ROOT=${CLAWBIO_ROOT:-unset})." >&2',
    '  echo "Run this from inside the checkout, or set CLAWBIO_ROOT=/path/to/checkout." >&2',
    "  exit 1",
    "fi",
]


@dataclass
class ReproPath:
    path: Path
    anchor: str = "auto"

    def __post_init__(self) -> None:
        self.path = Path(self.path)


@dataclass
class ReproCommand:
    script_path: Path
    args: list = field(default_factory=list)
    comment: str = ""
    preflight: list = field(default_factory=list)

    def __post_init__(self) -> None:
        self.script_path = Path(self.script_path)


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="\n") as handle:
        handle.write(text)


def write_portable_commands_sh(output_dir, command: ReproCommand, *, repo_root=None) -> Path:
    output_dir = Path(output_dir)
    root = Path(repo_root).resolve() if repo_root else None

    def render(arg):
        if not isinstance(arg, ReproPath):
            return arg
        if arg.anchor in ("repo_root", "auto") and root is not None:
            try:
                return f'"$CLAWBIO_ROOT/{arg.path.resolve().relative_to(root)}"'
            except ValueError:
                pass
        if arg.anchor == "output_dir":
            if arg.path == output_dir:
                return '"$OUTPUT_DIR"'
            try:
                return f'"$OUTPUT_DIR/{arg.path.relative_to(output_dir)}"'
            except ValueError:
                pass
        return f'"{arg.path}"'

    parts = [f'"${{PYTHON:-python3}}" "$CLAWBIO_ROOT/{command.script_path}"']
    parts += [render(arg) for arg in command.args]
    lines = ["#!/usr/bin/env bash"]
    if command.comment:
        lines.append(f"# {command.comment}")
    lines += ["set -euo pipefail",
              'SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"',
              'OUTPUT_DIR="$(dirname "$SCRIPT_DIR")"', *ROOT_LOCATOR, "",
              *command.preflight, parts[0] + "".join(f" \\\n  {part}" for part in parts[1:])]
    path = output_dir / "reproducibility" / "commands.sh"
    _write(path, "\n".join(lines) + "\n")
    path.chmod(path.stat().st_mode | 0o111)
    return path


def write_environment_yml(output_dir, env_name, pip_deps, conda_deps=None,
                          python_version="3.12", channels=None) -> Path:
    conda = "".join(f"\n  - {dep}" for dep in conda_deps or [] if not dep.startswith("python="))
    pip = ("  - pip:\n" + "".join(f"      - {dep}\n" for dep in pip_deps)) if pip_deps else ""
    channel = "\n".join(f"  - {name}" for name in channels or ["conda-forge"])
    path = Path(output_dir) / "reproducibility" / "environment.yml"
    _write(path, f"name: {env_name}\nchannels:\n{channel}\ndependencies:\n"
                 f"  - python={python_version}{conda}\n  - pip\n{pip}")
    return path


def write_checksums(paths, output_dir, anchor=None) -> Path:
    lines = []
    for item in map(Path, paths):
        if not item.exists():
            continue
        try:
            label = item.relative_to(anchor).as_posix() if anchor is not None else item.name
        except ValueError:
            label = item.name
        digest = hashlib.sha256()
        with item.open("rb") as handle:
            for block in iter(lambda: handle.read(1 << 20), b""):
                digest.update(block)
        lines.append(f"{digest.hexdigest()}  {label}")
    path = Path(output_dir) / "reproducibility" / "checksums.sha256"
    _write(path, "\n".join(lines) + ("\n" if lines else ""))
    return path
