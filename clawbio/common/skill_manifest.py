"""What one skill folder declares in its SKILL.md frontmatter.

The only reader of SKILL.md frontmatter in ClawBio, apart from hatch_build.py's
licence reader (the build environment has no PyYAML). It reads; it never
validates: `agentskills validate` and the conformance tests own that. The one
exception is `metadata.runtime` (runtime_entries), which holds a skill's INT-001
flag allowlist and so refuses anything it cannot read exactly.

Every field except the top-level keys the agentskills spec allows (name,
description, license, compatibility, metadata) is read from `metadata:` only.

Network hosts live in the spec's free-text `compatibility` field, as one sentence
that people and code both read: "Needs network access to host, *.host, host:port".
Other requirements may sit beside it, separated by "; ".
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

_FRONTMATTER = re.compile(r"^---\s*\n(.*?)\n---", re.S)
_NETWORK = re.compile(r"Needs network access to ([^;]*)")


class SkillManifestError(ValueError):
    """A SKILL.md is missing, has no frontmatter, or lacks a value a caller asked for."""


@dataclass(frozen=True)
class SkillManifest:
    path: Path
    name: str = ""
    description: str = ""
    license: str = ""
    model_license: str = ""
    data_license: str = ""
    tags: tuple[str, ...] = ()
    dependencies: Any = field(default_factory=list)
    openclaw: dict = field(default_factory=dict)
    network_hosts: tuple[str, ...] = ()
    _version: str | None = None

    @property
    def version(self) -> str:
        """`metadata.version`. Raises when absent: never a silent default."""
        if not self._version:
            raise SkillManifestError(f"{self.path} frontmatter has no metadata.version")
        return self._version


def _network_hosts(compatibility: str) -> tuple[str, ...]:
    """The hosts in a "Needs network access to a, b" sentence; () when there is none."""
    match = _NETWORK.search(compatibility)
    if not match:
        return ()
    hosts = (h.strip() for h in match.group(1).split(","))
    return tuple(h.removesuffix(".") for h in hosts if h)


def _find_skill_md(path: Path) -> Path:
    path = Path(path).resolve()
    for folder in (path, *path.parents):
        if (folder / "SKILL.md").is_file():
            return folder / "SKILL.md"
    raise SkillManifestError(f"no SKILL.md at or above {path}")


def read_skill_manifest(path: str | Path) -> SkillManifest:
    """Read the SKILL.md for a skill folder, or for any file inside one."""
    import yaml  # lazy; no regex fallback (ReDoS on crafted frontmatter)

    skill_md = _find_skill_md(Path(path))
    try:
        match = _FRONTMATTER.match(skill_md.read_text(encoding="utf-8"))
        raw = yaml.safe_load(match.group(1)) if match else None
    except (yaml.YAMLError, UnicodeDecodeError) as exc:
        raise SkillManifestError(f"{skill_md} frontmatter is not readable YAML: {exc}") from exc
    if not isinstance(raw, dict):
        raise SkillManifestError(f"{skill_md} has no YAML frontmatter mapping")

    meta = raw.get("metadata") if isinstance(raw.get("metadata"), dict) else {}
    openclaw = meta.get("openclaw") if isinstance(meta.get("openclaw"), dict) else {}
    version = meta.get("version")
    return SkillManifest(
        path=skill_md,
        name=str(raw.get("name") or ""),
        description=str(raw.get("description") or ""),
        license=str(raw.get("license") or ""),
        model_license=str(meta.get("model_license") or ""),
        data_license=str(meta.get("data_license") or ""),
        tags=tuple(str(t) for t in meta.get("tags") or ()),
        dependencies=meta.get("dependencies") or [],
        openclaw=openclaw,
        network_hosts=_network_hosts(str(raw.get("compatibility") or "")),
        _version=str(version) if version else None,
    )


# ---- metadata.runtime: how `clawbio run` launches the skill ----------------------------------

_BOOLS = ("accepts_genotypes", "summary_default", "no_input_required")
_FLAG_SETS = ("allowed_extra_flags", "allowed_extra_flags_with_several_values")
_MODE_KEYS = frozenset({"description", "demo_args", "api_module", *_FLAG_SETS, *_BOOLS})
RUNTIME_KEYS = _MODE_KEYS | {"alias", "modes"}


def _runtime_entry(block: dict, where: str, skill_dir: Path, script: Path, description: str) -> dict:
    """One SKILLS-style entry from a runtime block or one of its modes. Refuses anything it cannot read exactly."""
    unknown = sorted(str(k) for k in block if k not in _MODE_KEYS)  # str: YAML reads `true:` as a bool key
    if unknown:
        raise SkillManifestError(f"{where} has unknown keys: {', '.join(unknown)}")
    entry: dict[str, Any] = {"script": script, "demo_args": [], "description": description}
    for key, value in block.items():
        if key in _FLAG_SETS:
            if not isinstance(value, list) or not all(isinstance(f, str) and f.startswith("--") for f in value):
                raise SkillManifestError(f"{where}.{key} must be a list of flags spelled --name")
            entry[key] = set(value)
        elif key in _BOOLS:
            if not isinstance(value, bool):
                raise SkillManifestError(f"{where}.{key} must be true or false")
            entry[key] = value
        elif key == "demo_args":
            if not isinstance(value, list) or not all(isinstance(a, str) for a in value):
                raise SkillManifestError(f"{where}.demo_args must be a list of strings")
            for arg in value:
                if Path(arg).is_absolute():
                    raise SkillManifestError(f"{where}.demo_args: a path must be relative to the skill folder, not {arg}")
            # ./ and ../ mark a path, resolved from the skill folder so the block works from any checkout.
            entry["demo_args"] = [str((skill_dir / a).resolve()) if a.startswith(("./", "../")) else a for a in value]
        elif not isinstance(value, str) or not value:
            raise SkillManifestError(f"{where}.{key} must be a non-empty string")
        else:
            entry[key] = value
    entry.setdefault("allowed_extra_flags", set())  # INT-001: no extra flags unless listed
    if not entry.get("allowed_extra_flags_with_several_values", set()) <= entry["allowed_extra_flags"]:
        raise SkillManifestError(f"{where}.allowed_extra_flags_with_several_values must be a subset of allowed_extra_flags")
    return entry


def runtime_skill_dirs(skills_dir: str | Path) -> list[Path]:
    """Skill folders under `skills_dir` whose SKILL.md has a `metadata.runtime` block, in name order.

    A text check first, so `import clawbio.cli` parses YAML only for the skills that have one.
    """
    return [
        md.parent for md in sorted(Path(skills_dir).glob("*/SKILL.md"))
        if "\n  runtime:" in md.read_text(encoding="utf-8")
    ]


def runtime_entries(skill_dir: str | Path) -> list[tuple[str, dict]]:
    """`(alias, entry)` for the skill's `metadata.runtime` block and each of its modes, main alias first.

    An entry has the shape of a `clawbio.cli.SKILLS` value. [] when the SKILL.md has no
    runtime block. Unlike the rest of this module it validates, because the block holds
    the skill's INT-001 flag allowlist: a misspelt key must fail, not fall back to a default.
    """
    import yaml  # lazy, as in read_skill_manifest

    from clawbio.common.skill_entry import detect_entry_point

    skill_dir = Path(skill_dir).resolve()
    skill_md = skill_dir / "SKILL.md"
    match = _FRONTMATTER.match(skill_md.read_text(encoding="utf-8"))
    raw = yaml.safe_load(match.group(1)) if match else None
    meta = raw.get("metadata") if isinstance(raw, dict) and isinstance(raw.get("metadata"), dict) else {}
    block = meta.get("runtime")
    if block is None:
        return []
    where = f"{skill_md} metadata.runtime"
    if not isinstance(block, dict):
        raise SkillManifestError(f"{where} must be a mapping")
    unknown = sorted(str(k) for k in block if k not in RUNTIME_KEYS)  # str: YAML reads `true:` as a bool key
    if unknown:
        raise SkillManifestError(f"{where} has unknown keys: {', '.join(unknown)}")
    alias = block.get("alias")
    if not isinstance(alias, str) or not alias:
        raise SkillManifestError(f"{where} needs an alias: the name `clawbio run` takes")
    script = detect_entry_point(skill_dir, skill_dir.name)
    if script is None:
        raise SkillManifestError(f"{where}: {skill_dir.name} has no entry-point script to run")
    description = str(raw.get("description") or "")
    main = {k: v for k, v in block.items() if k not in ("alias", "modes")}
    entries = [(alias, _runtime_entry(main, where, skill_dir, script, description))]
    modes = block.get("modes") or {}
    if not isinstance(modes, dict):
        raise SkillManifestError(f"{where}.modes must map each extra alias to its settings")
    for mode_alias, mode in modes.items():
        if not isinstance(mode, dict):
            raise SkillManifestError(f"{where}.modes.{mode_alias} must be a mapping")
        entries.append((str(mode_alias), _runtime_entry(mode, f"{where}.modes.{mode_alias}", skill_dir, script, description)))
    return entries
