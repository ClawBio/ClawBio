"""Common report generation helpers for ClawBio skills."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from clawbio.common.audit import write as _audit_write
from clawbio.common.checksums import sha256_file
from clawbio.common.skill_manifest import read_skill_manifest

_DEFAULT_AUDIT_LOG = Path.home() / ".clawbio" / "audit.jsonl"

DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device "
    "and does not provide clinical diagnoses. Consult a healthcare "
    "professional before making any medical decisions."
)


def write_audit_log(
    skill: str,
    version: str,
    input_checksum: str,
    output_dir: str,
    log_path: Path | str = _DEFAULT_AUDIT_LOG,
) -> None:
    """Append a skill_run record to the central audit log."""
    _audit_write(
        "skill_run",
        skill=skill,
        version=version,
        input_checksum=input_checksum,
        output_dir=output_dir,
        log_path=log_path,
    )


def generate_report_header(
    title: str,
    skill_name: str,
    skill_version: str = "",
    input_files: list[Path] | None = None,
    extra_metadata: dict[str, str] | None = None,
) -> str:
    """Generate the standard markdown report header.

    Args:
        title: Report title.
        skill_name: Name of the skill that generated the report.
        input_files: List of input file paths (checksums computed automatically).
        extra_metadata: Additional key-value pairs to include in the header.
    """
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")

    checksums = []
    if input_files:
        for f in input_files:
            f = Path(f)
            if f.exists():
                checksums.append(f"- `{f.name}`: `{sha256_file(f)}`")
            else:
                checksums.append(f"- `{f.name}`: (file not found)")

    lines = [
        f"# {title}",
        "",
        f"**Date**: {now}",
        f"**Skill**: {skill_name}",
        f"**Version**: {skill_version}",
    ]
    if extra_metadata:
        for key, val in extra_metadata.items():
            lines.append(f"**{key}**: {val}")
    if checksums:
        lines.append("**Input files**:")
        lines.extend(checksums)
    lines.extend(["", "---", ""])

    return "\n".join(lines)


def generate_report_footer() -> str:
    """Generate the standard markdown report footer with disclaimer."""
    return f"""
---

## Disclaimer

*{DISCLAIMER}*
"""


def skill_version(path: str | Path) -> str:
    """Version of the skill that owns `path`, read from the nearest SKILL.md above it.

    Call it as `skill_version(__file__)`; SKILL.md is the only place a skill's
    version is written. Raises SkillManifestError (a ValueError) when there is
    no SKILL.md or no `metadata.version`: never a silent default.
    """
    return read_skill_manifest(path).version


@dataclass(frozen=True, order=True)
class Dataset:
    """Data a run read beyond its own --input, as an OpenLineage dataset.

    namespace: where the data comes from, as scheme and host
    (``https://api.cpicpgx.org``), even when the skill bundles a copy; ``clawbio``
    for a file with no upstream, whose name is then its repo-relative path.
    version: the source's release where it has one; otherwise the ISO date the
    data was queried (live) or last checked against upstream (bundled copy).
    """

    namespace: str
    name: str
    version: str

    def __post_init__(self) -> None:
        for field in ("namespace", "name", "version"):
            if not getattr(self, field).strip():
                raise ValueError(f"Dataset {field} is empty")
        if Path(self.name).is_absolute():
            # result.json is shared; an absolute path carries the user's name and layout.
            raise ValueError(f"Dataset name must be a relative path, not {self.name!r}")


def normalise_datasets(datasets: list[Dataset]) -> list[Dataset]:
    """Sorted and without repeats, so result.json does not depend on append order."""
    return sorted(set(datasets))


def _written_datasets(datasets: list[Dataset] | dict[str, str] | None) -> list | dict:
    # shortcut: a legacy {name: version} dict is written as given, for the four skills
    # not yet on Dataset; remove once dnasp, snp-phewas, pubmed-summariser and
    # just-prs-mcp pass Dataset entries.
    if isinstance(datasets, dict):
        return datasets
    return [asdict(d) for d in normalise_datasets(datasets or [])]


def write_result_json(
    output_dir: str | Path,
    skill: str,
    version: str,
    summary: dict[str, Any],
    data: dict[str, Any],
    input_checksum: str = "",
    datasets: list[Dataset] | dict[str, str] | None = None,
    status: str | None = None,
    ok: bool | None = None,
) -> Path:
    """Write the standardized result.json envelope alongside report.md.

    Args:
        output_dir: Directory to write result.json to.
        skill: Skill name (e.g., "pharmgx").
        version: Skill version string.
        summary: High-level summary dict (skill-specific).
        data: Full result data dict (skill-specific).
        input_checksum: SHA-256 hex digest of the input file.
        datasets: What the run read beyond its --input (see Dataset).
        status: Optional run status (e.g. "ok"/"error"). When provided it is
            written as a top-level key. Opt-in and backward-compatible: callers
            that omit it get the historical envelope unchanged.
        ok: Optional boolean success discriminator, written as a top-level key
            when provided. Together with ``status`` this is the minimal shared
            contract across the nf-core pipeline wrappers.

    Returns:
        Path to the written result.json file.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    envelope: dict[str, Any] = {}
    if status is not None:
        envelope["status"] = status
    if ok is not None:
        envelope["ok"] = ok
    envelope.update(
        {
            "skill": skill,
            "version": version,
            "completed_at": datetime.now(timezone.utc).isoformat(),
            "input_checksum": f"sha256:{input_checksum}" if input_checksum else "",
            "datasets": _written_datasets(datasets),
            "summary": summary,
            "data": data,
        }
    )

    result_path = output_dir / "result.json"
    result_path.write_text(json.dumps(envelope, indent=2, default=str), encoding="utf-8", newline="\n")
    return result_path
