"""Shared machinery for the archive-fetch skills.

`biostudies-fetch`, `ena-fetch`, `geo-fetch`, `arrayexpress-fetch` and
`pride-fetch` all wrap a vendored, subcommand-driven upstream client the same
way: expose a runner-reachable `--command` form, capture what the upstream
prints, and write ClawBio's output contract around it.

This is a toolkit, not a framework. Each skill keeps its own `main()` and its
own argv translation, because that is where they genuinely differ; everything
below is what would otherwise be copy-pasted five times.

Note the split from the vendored modules: upstream code stays close to its
source so it can be re-synced, and *new* shared code lives here.
"""

from __future__ import annotations

import argparse
import contextlib
import importlib.util
import io
import shlex
import sys
import urllib.parse
from pathlib import Path

from clawbio.common.report import DISCLAIMER
from clawbio.common.reproducibility import (
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

# Artifacts every archive skill promises in its Output Structure tree.
ARTIFACTS = (
    "report.md",
    "result.json",
    "tables/metadata.tsv",
    "reproducibility/commands.sh",
    "reproducibility/environment.yml",
    "reproducibility/checksums.sha256",
)


def load_sibling(skill_dir: Path, name: str):
    """Import a module from the skill directory without a package structure."""
    spec = importlib.util.spec_from_file_location(name, skill_dir / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def common_parser(prog: str, description: str, commands: tuple[str, ...]) -> argparse.ArgumentParser:
    """The flags every archive skill shares.

    `--command` exists because `clawbio/cli.py` filters extra arguments against
    a per-skill allowlist of *flags*; a bare positional subcommand is silently
    dropped, so without it a registered alias could only ever run `--demo`.
    """
    p = argparse.ArgumentParser(
        prog=prog, description=description,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--demo", action="store_true",
                   help="run offline against the bundled fixture")
    p.add_argument("--output", metavar="DIR", help="output directory")
    p.add_argument("--command", choices=commands,
                   help="upstream subcommand to run (runner-reachable form)")
    p.add_argument("--accession", help="archive accession")
    p.add_argument("--query", help="search terms (--command search)")
    # No global default: --limit caps search hits for every skill, but on
    # `ena-fetch --command report` it caps DATA ROWS, where the vendored
    # default is 0 = no limit. A shared default of 20 silently truncated a
    # 95-run file report to 20 rows with status: ok. None means "unset", so
    # each command applies its own default at the call site.
    p.add_argument("--limit", type=int, default=None,
                   help="max hits/rows; each command's own default applies "
                        "when omitted (search: 20)")
    p.add_argument("--json", action="store_true", help="emit raw JSON in the report")
    p.add_argument("--out", metavar="PATH",
                   help="upstream --out alias; resolved under --output, not cwd")
    return p


def expand_positional(argv: list[str], commands: tuple[str, ...],
                      query_commands: tuple[str, ...] = ("search",)) -> list[str]:
    """Translate the upstream positional form into the --command form.

    `metadata S-BSST2074` becomes `--command metadata --accession S-BSST2074`,
    so anyone following upstream's documentation is not stranded.
    """
    if not argv or argv[0] not in commands:
        return argv
    command = argv[0]
    rest = argv[1:]
    flag = "--query" if command in query_commands else "--accession"
    if rest and not rest[0].startswith("-"):
        return ["--command", command, flag, rest[0], *rest[1:]]
    return ["--command", command, *rest]


def resolve_out(user_out: str | None, output_dir: Path, default_rel: str) -> Path:
    """Anchor upstream's cwd-relative --out under --output.

    Upstream defaults land in the working directory (`metadata.tsv`,
    `./ena_out`, `--out .`). Under ClawBio nothing may be written outside the
    directory the caller named. An absolute --out is still honoured.
    """
    if user_out:
        candidate = Path(user_out).expanduser()
        resolved = candidate if candidate.is_absolute() else output_dir / candidate
    else:
        resolved = output_dir / default_rel
    resolved.parent.mkdir(parents=True, exist_ok=True)
    return resolved


def safe_join(base: Path | str, rel: str) -> Path:
    """Join an archive-supplied relative path onto `base`, refusing any escape.

    File paths in BioStudies / ArrayExpress file lists come from the API
    response, not from the user, so `../x`, an absolute path, or a symlink out
    of `base` must never decide where bytes land.
    """
    root = Path(base).resolve()
    dest = (root / rel).resolve()
    if dest != root and root in dest.parents:
        return dest
    raise SystemExit(f"refusing archive file path outside the output directory: {rel!r}")


def trusted_ebi_base(link: object) -> str | None:
    """Return `link` if it is an https URL on an ebi.ac.uk host, else None.

    BioStudies / ArrayExpress advertise the download base as `httpLink` in the
    /studies/{accession}/info response. That is server data, so a value off
    EBI, or not https, must not decide where bytes are fetched from; callers
    fall back to their fixed www.ebi.ac.uk route instead.
    """
    if not isinstance(link, str):
        return None
    parts = urllib.parse.urlsplit(link)
    host = (parts.hostname or "").lower()
    if parts.scheme == "https" and (host == "ebi.ac.uk" or host.endswith(".ebi.ac.uk")):
        return link
    return None


def scrub(text: str, output_dir: Path) -> str:
    """Replace the absolute output path with a stable placeholder.

    Upstream prints the paths it wrote. Left alone those absolute paths land in
    report.md and result.json, so the same run in two directories yields two
    different reports and two different checksums. The report should describe
    what was produced, not where this invocation happened to put it.
    """
    return text.replace(str(output_dir), "<output>")


def run_upstream(api, argv: list[str], output_dir: Path) -> tuple[str, str]:
    """Run the vendored CLI, capturing what it prints.

    The vendored CLIs exit through argparse, which raises `SystemExit` from
    *inside* the redirect. Without catching it the `return` below is never
    reached, so the captured message dies with the StringIO: the caller got a
    bare exit status and no explanation, while any `report.md` from an earlier
    run stayed on disk looking current. Re-raise with the message attached so
    the failure is loud.

    `SystemExit(0)` means the vendored CLI finished normally and must not be
    turned into an error.
    """
    out, err = io.StringIO(), io.StringIO()
    try:
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            api.main(argv)
    except SystemExit as exc:
        if exc.code not in (0, None):
            detail = scrub((err.getvalue() or out.getvalue()).strip(), output_dir)
            raise SystemExit(
                detail or f"{argv[0] if argv else 'command'}: "
                          f"failed with exit status {exc.code}") from None
    return scrub(out.getvalue(), output_dir), scrub(err.getvalue(), output_dir)


def warn_if_overwriting(output_dir: Path, artifacts: tuple[str, ...] = ARTIFACTS) -> None:
    """AGENTS.md Safety Boundary 5: warn before overwriting existing reports."""
    if any((output_dir / name).exists() for name in artifacts):
        print(f"[warning] Existing output files will be overwritten in {output_dir}",
              file=sys.stderr)


def write_report(output_dir: Path, *, title: str, source_url: str,
                 sections: list[tuple[str, str]]) -> Path:
    """Write report.md: one fenced block per command, plus the disclaimer."""
    lines = [f"# {title}", "", f"Source: {source_url}", ""]
    for heading, body in sections:
        lines += [f"## {heading}", "", "```", body.rstrip() or "(no output)", "```", ""]
    lines += ["---", "", f"*{DISCLAIMER}*", ""]
    path = output_dir / "report.md"
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def _without_output(argv: list[str]) -> list[str]:
    """Remove --output and --output=... but preserve upstream's distinct --out."""
    kept, skip = [], False
    for token in argv:
        if skip:
            skip = False
            continue
        if token == "--output":
            skip = True
            continue
        if token.startswith("--output="):
            continue
        kept.append(token)
    return kept


def write_bundle(output_dir: Path, *, script: Path, env_name: str,
                 argv: list[str], written: list[Path]) -> None:
    """Write reproducibility/ through the shared helpers.

    `argv` is what the entry point parsed. commands.sh replays it verbatim
    (only `--output` is re-anchored), so running it repeats this run rather
    than a summary of it.

    Never hand-roll these: the bundle layout, line endings and checksum format
    have to match every other ClawBio skill.
    """
    # Entry points live at skills/<name>/<script> in both checkouts and wheels.
    command = ReproCommand(
        script.relative_to(script.parents[2]),
        [*map(shlex.quote, _without_output(argv)), "--output", ReproPath(output_dir, "output_dir")],
    )
    commands_sh = write_portable_commands_sh(output_dir, command)
    environment_yml = write_environment_yml(
        output_dir, env_name,
        [],  # the vendored clients are standard library only
        python_version=f"{sys.version_info.major}.{sys.version_info.minor}",
    )
    write_checksums([*written, commands_sh, environment_yml], output_dir,
                    anchor=output_dir)
