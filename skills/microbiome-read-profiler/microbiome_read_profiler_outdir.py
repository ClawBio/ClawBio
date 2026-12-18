"""Output-folder guard for microbiome-read-profiler.

Rule: the skill never deletes, or writes through, anything it did not itself record writing.
- Any symlink among the paths the skill writes (fixed report files, its sub-folders, files inside its
  per-sample folders) -> refused (exit 2), nothing touched.
- Per-sample files (kreports/, bracken_raw/, bracken/, fastp/) present but no result.json of this
  skill -> refused (e.g. a crashed run or another tool's files).
- Another skill's result.json, or a result.json that is not a JSON object -> refused.
- A file in a per-sample folder that the previous run did not record (`data.run_files` in its
  result.json, else its reproducibility/checksums.sha256) -> refused, nothing deleted.
- --check never deletes: an --output holding per-sample files is refused.
- --output itself a symlink (also a dangling one) -> refused before anything is read or deleted.
- A folder where an output file goes (report.md/, tables/read_summary.csv/ ...) or a file where an output
  folder goes (tables, reproducibility, the per-sample folders) -> refused, nothing changed.
- A fixed output file with more than one hard link -> refused (writing would change the linked file).
Only after every check passes are the recorded files deleted: every path is validated first, then each
is unlinked (never rmtree).
"""
from __future__ import annotations

import json
from pathlib import Path

PER_SAMPLE_DIRS = ("kreports", "bracken_raw", "bracken", "fastp")
FIXED_PATHS = ("report.md", "report.html", "result.json", "sample_sheet.csv", "tables", "tables/read_summary.csv",
               "reproducibility", "reproducibility/commands.sh", "reproducibility/environment.yml",
               "reproducibility/checksums.sha256", *PER_SAMPLE_DIRS)
DIR_PATHS = ("tables", "reproducibility", *PER_SAMPLE_DIRS)
FILE_PATHS = tuple(p for p in FIXED_PATHS if p not in DIR_PATHS)
DELETABLE_TOP = ("sample_sheet.csv",)


class OutputDirError(ValueError):
    """The --output folder cannot be used safely; nothing was changed."""


def _symlinks(out: Path) -> list[str]:
    bad = [rel for rel in FIXED_PATHS if (out / rel).is_symlink()]
    for sub in PER_SAMPLE_DIRS:
        d = out / sub
        if d.is_dir() and not d.is_symlink():
            bad += [f"{sub}/{p.name}" for p in sorted(d.iterdir()) if p.is_symlink()]
    return bad


def _wrong_types(out: Path) -> list[str]:
    """Existing fixed paths of the wrong kind (a folder where a file goes, or the reverse)."""
    bad = [f"{rel} (folder where a file goes)" for rel in FILE_PATHS if (out / rel).is_dir()]
    bad += [f"{rel} (file where a folder goes)" for rel in DIR_PATHS
            if (out / rel).exists() and not (out / rel).is_dir()]
    return bad


def _hard_links(out: Path) -> list[str]:
    """Fixed output files with more than one hard link: writing them would change the other name too."""
    return [rel for rel in FILE_PATHS if (out / rel).is_file() and (out / rel).stat().st_nlink > 1]


def _per_sample_files(out: Path) -> list[str]:
    found = []
    for sub in PER_SAMPLE_DIRS:
        d = out / sub
        if d.is_dir():
            for p in sorted(d.iterdir()):
                if p.is_dir():
                    raise OutputDirError(f"--output {out.name}: unexpected folder {sub}/{p.name}; choose a new --output")
                found.append(f"{sub}/{p.name}")
    return found


def _previous_record(out: Path, skill_name: str) -> dict | None:
    prev = out / "result.json"
    if not prev.exists():
        return None
    try:
        data = json.loads(prev.read_text())
    except (OSError, UnicodeDecodeError, ValueError) as exc:
        raise OutputDirError(f"--output {out.name}: result.json is not readable JSON ({exc.__class__.__name__}); "
                             "choose a new --output") from exc
    if not isinstance(data, dict):
        raise OutputDirError(f"--output {out.name}: result.json is not a JSON object; choose a new --output")
    if data.get("skill") != skill_name:
        raise OutputDirError(f"--output {out.name} holds another skill's results; choose a new --output")
    return data


def _recorded_files(out: Path, record: dict) -> set[str]:
    data = record.get("data") if isinstance(record.get("data"), dict) else {}
    listed = data.get("run_files")
    if isinstance(listed, list) and all(isinstance(x, str) for x in listed):
        return set(listed)
    sums = out / "reproducibility" / "checksums.sha256"  # v0.1 runs: the checksums are the record
    if sums.is_file():
        return {ln.split("  ", 1)[1] for ln in sums.read_text().splitlines() if "  " in ln}
    return set()


def prepare_output_dir(out: Path, skill_name: str, *, check: bool) -> list[str]:
    """Validate --output. Returns the files of this skill's previous run to delete (relative paths);
    deletes nothing. Raises OutputDirError when the folder cannot be used safely."""
    out = Path(out)
    if out.is_symlink():
        raise OutputDirError(f"--output {out.name} is a symlink; nothing was changed; give the real folder or "
                             "choose a new --output")
    if not out.exists():
        return []
    if not out.is_dir():
        raise OutputDirError(f"--output {out.name} is not a folder")
    links = _symlinks(out)
    if links:
        raise OutputDirError(f"--output {out.name}: symlink(s) where this skill writes: {', '.join(links[:5])}; "
                             "nothing was changed; choose a new --output")
    wrong = _wrong_types(out)
    if wrong:
        raise OutputDirError(f"--output {out.name}: {', '.join(wrong[:5])}; nothing was changed; "
                             "move it or choose a new --output")
    hard = _hard_links(out)
    if hard:
        raise OutputDirError(f"--output {out.name}: hard link(s) at {', '.join(hard[:5])} (writing would change the "
                             "linked file); nothing was changed; choose a new --output")
    files = _per_sample_files(out)
    record = _previous_record(out, skill_name)
    if record is None:
        if files:
            raise OutputDirError(f"--output {out.name} holds per-sample files but no result.json from {skill_name} "
                                 f"({', '.join(files[:5])}); nothing was changed; choose a new --output")
        return []
    recorded = _recorded_files(out, record)
    if check:
        if files:
            raise OutputDirError(f"--check never deletes, and --output {out.name} holds files of an earlier run "
                                 f"({len(files)} per-sample file(s)); choose a new --output for --check")
        return []
    unknown = [f for f in files if f not in recorded]
    if unknown:
        raise OutputDirError(f"--output {out.name}: file(s) not written by this skill's earlier run: "
                             f"{', '.join(unknown[:5])}; nothing was changed; move them or choose a new --output")
    extra = [f for f in DELETABLE_TOP if f in recorded and (out / f).is_file()]
    return sorted(files + extra)


def _check_deletable(out: Path, rel: str) -> Path:
    p = out / rel
    if ".." in Path(rel).parts or Path(rel).is_absolute():
        raise OutputDirError(f"refusing to delete {rel}: not inside --output")
    if out.is_symlink() or p.is_symlink() or p.parent.is_symlink() or not p.is_file():
        raise OutputDirError(f"refusing to delete {rel}: not a regular file of this skill")
    return p


def delete_recorded(out: Path, rels: list[str]) -> list[str]:
    """Delete the listed regular files in two phases: validate every path (inside --output, --output and
    the file and its folder not symlinks, a regular file), and only then unlink them."""
    out = Path(out)
    paths = [_check_deletable(out, rel) for rel in rels]
    for p in paths:
        p.unlink()
    return list(rels)
