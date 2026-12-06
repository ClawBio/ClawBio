"""Version strings for the external tools a skill starts.

Used by the audit log (``tool_call``) and the observe probe, so every
``execute_tool`` span can say which build of a tool produced a result.

Only allowlisted tools are ever run, as an argv list with no shell and a
timeout, and the probe itself is untraced so it never shows up as a step.
"""

from __future__ import annotations

import re
import shlex
import subprocess
from functools import lru_cache
from pathlib import PurePath

_PROBE_TIMEOUT = 10
_MAX_LEN = 120

# tool -> (arguments that print the version, optional regex whose group 1 is the version).
# A regex is for tools with no version flag, which print it inside their usage text.
_ALLOWLIST: dict[str, tuple[list[str], str | None]] = {
    "bcftools": (["--version"], None),
    "bedtools": (["--version"], None),
    "bgzip": (["--version"], None),
    "bowtie2": (["--version"], None),
    "bracken": (["-v"], None),
    "bwa": ([], r"Version:\s*(\S+)"),
    "cutadapt": (["--version"], None),
    "docker": (["--version"], None),
    "fastp": (["--version"], None),
    "fastqc": (["--version"], None),
    "kraken2": (["--version"], None),
    "metaphlan": (["--version"], None),
    "minimap2": (["--version"], None),
    "multiqc": (["--version"], None),
    "nextflow": (["-version"], None),
    "podman": (["--version"], None),
    "R": (["--version"], None),
    "Rscript": (["--version"], None),
    "samtools": (["--version"], None),
    "seqkit": (["version"], None),
    "seqtk": ([], r"Version:\s*(\S+)"),
    "tabix": (["--version"], None),
}

_CONTAINER_ENGINES = {"docker": {"run"}, "podman": {"run"}, "apptainer": {"exec", "run"}, "singularity": {"exec", "run"}}
# Options that take the next word as their value. Anything else starting with "-"
# is a switch; "--opt=value" carries its own value.
_DOCKER_VALUE_OPTS = {
    "-v", "--volume", "-e", "--env", "--env-file", "-w", "--workdir", "--name", "-u", "--user",
    "--entrypoint", "--network", "--net", "--platform", "--mount", "-m", "--memory", "--cpus",
    "--gpus", "-p", "--publish", "--label", "-l", "--pull", "--shm-size", "--ulimit", "-h", "--hostname",
}
_APPTAINER_VALUE_OPTS = {
    "-B", "--bind", "--env", "--env-file", "-H", "--home", "-W", "--workdir", "--pwd",
    "--overlay", "-o", "--security", "--network", "--network-args", "--app",
}
_PATH_TOKEN = re.compile(r"(?<!\S)/\S+")


def _base(exe: str) -> str:
    return PurePath(exe).name


def version_command(exe: str) -> list[str] | None:
    """The argv that prints ``exe``'s version, or None if the tool is not allowlisted."""
    entry = _ALLOWLIST.get(_base(exe))
    if entry is None:
        return None
    return [exe, *entry[0]]


def _clean(line: str) -> str:
    line = _PATH_TOKEN.sub(lambda m: PurePath(m.group(0)).name, line.strip())
    return line[:_MAX_LEN]


@lru_cache(maxsize=None)
def tool_version(exe: str) -> str | None:
    """First version line of an allowlisted tool, or None if unknown or the probe fails."""
    argv = version_command(exe)
    if argv is None:
        return None
    pattern = _ALLOWLIST[_base(exe)][1]
    from clawbio.common.audit import untraced  # deferred: audit imports this module

    try:
        with untraced():
            proc = subprocess.run(argv, capture_output=True, text=True, timeout=_PROBE_TIMEOUT, shell=False)
    except (OSError, subprocess.SubprocessError, ValueError):
        return None
    for stream in (proc.stdout or "", proc.stderr or ""):
        if pattern:
            match = re.search(pattern, stream)
            if match:
                return _clean(match.group(1))
            continue
        for line in stream.splitlines():
            if line.strip():
                return _clean(line)
    return None


def container_invocation(argv: list[str]) -> tuple[str, list[str]] | None:
    """For ``docker run …`` and the like: (image, command inside the container); else None."""
    if len(argv) < 2:
        return None
    engine = _base(argv[0])
    if argv[1] not in _CONTAINER_ENGINES.get(engine, ()):
        return None
    value_opts = _APPTAINER_VALUE_OPTS if engine in ("apptainer", "singularity") else _DOCKER_VALUE_OPTS
    i = 2
    while i < len(argv):
        token = argv[i]
        if not token.startswith("-"):
            return token, list(argv[i + 1:])
        if "=" not in token and token in value_opts:
            i += 1
        i += 1
    return None


def _image_name(image: str) -> str:
    name = image.split("://", 1)[-1].split("@", 1)[0].rsplit("/", 1)[-1]
    return name.split(":", 1)[0]


def tool_name(cmd: list[str] | str) -> str:
    """Short name of what a command runs: the program, or the program inside a container."""
    argv = shlex.split(cmd) if isinstance(cmd, str) else list(cmd)
    if not argv:
        return "unknown"
    container = container_invocation(argv)
    if container is not None:
        image, inner = container
        return _base(inner[0]) if inner else _image_name(image)
    return _base(argv[0]) or "unknown"
