"""`clawbio observe` (work package 4.6).

    clawbio observe                          # --follow (there is no TUI yet)
    clawbio observe --plain [--level 0-3] [--limit N] [--trace ID]
    clawbio observe --follow [--level 0-3]
    clawbio observe --web [--port 8765] [--no-browser]
    clawbio observe export (--latest | --trace ID) -o run.html [--keep-paths]
    clawbio observe claude-hook [--install SETTINGS_JSON]
    Common: --log PATH  (default: CLAWBIO_AUDIT_LOG or ~/.clawbio/audit.jsonl)

``clawbio/cli.py`` hands the arguments after ``observe`` to :func:`main`.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Callable, Sequence

from clawbio.observe import claude_hook, web
from clawbio.observe.model import TraceStore, default_audit_path
from clawbio.observe.render import follow_events, render_lines

DEFAULT_LEVEL = 2
DEFAULT_LIMIT = 50
DEFAULT_PORT = 8765

_EPILOG = """\
detail levels:
  0  one line per run: status, name, elapsed, counts, result summary
  1  + the skills and python scripts, with versions and durations
  2  + every external tool: version or container, exit code, command (default)
  3  + every recorded attribute, ISO timestamps, python packages, output files

export:
  clawbio observe export (--latest | --trace ID) -o run.html [--keep-paths] [--log PATH]
  writes one run as a single HTML file that opens offline. Absolute paths are
  reduced to their last part unless --keep-paths is given.

claude-hook:
  clawbio observe claude-hook [--install SETTINGS_JSON]
  prints (or installs) the Claude Code hook that records your prompts, so a run
  started from Claude Code shows what you asked.
"""

HOOK_EVENT = "UserPromptSubmit"
_PRIVACY_NOTE = (
    "Privacy: your prompts are stored locally in the observe live log (next to the audit log), "
    "never sent anywhere; this is opt-in - remove the hook from settings.json to stop recording."
)


def _stdout_is_tty() -> bool:
    try:
        return sys.stdout.isatty()
    except (AttributeError, ValueError):
        return False


def _log_option(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--log", type=Path, default=None, metavar="PATH",
        help="audit log to read (default: $CLAWBIO_AUDIT_LOG or ~/.clawbio/audit.jsonl); "
             "the live file <stem>.live<suffix> beside it is read too",
    )


def _main_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="clawbio observe",
        description="Show what ClawBio is running: each skill, the script behind it, the tools it "
                    "started, how long each step took and whether it worked.",
        epilog=_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--plain", action="store_true", help="print the recorded runs once and exit")
    mode.add_argument("--follow", action="store_true", help="print the runs, then one line per new step or status change (default)")
    mode.add_argument("--web", action="store_true", help="serve the live page on 127.0.0.1 and open it")
    parser.add_argument("--level", type=int, choices=(0, 1, 2, 3), default=DEFAULT_LEVEL, metavar="0-3", help=f"detail level (default {DEFAULT_LEVEL})")
    parser.add_argument("--limit", type=int, default=DEFAULT_LIMIT, metavar="N", help=f"newest runs to show (default {DEFAULT_LIMIT})")
    parser.add_argument("--trace", default=None, metavar="ID", help="only this trace id (a prefix is enough)")
    parser.add_argument("--port", type=int, default=DEFAULT_PORT, help=f"--web port (default {DEFAULT_PORT})")
    parser.add_argument("--no-browser", action="store_true", help="--web: do not open a browser")
    _log_option(parser)
    return parser


def _export_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="clawbio observe export",
        description="Write one run as a self-contained HTML page.",
    )
    which = parser.add_mutually_exclusive_group(required=True)
    which.add_argument("--latest", action="store_true", help="the newest run")
    which.add_argument("--trace", default=None, metavar="ID", help="the run with this trace id (a prefix is enough)")
    parser.add_argument("-o", "--output", type=Path, required=True, metavar="FILE", help="where to write the page")
    parser.add_argument("--keep-paths", action="store_true", help="keep absolute paths instead of reducing them to file names")
    _log_option(parser)
    return parser


def _claude_hook_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="clawbio observe claude-hook",
        description="Show (or install) the Claude Code UserPromptSubmit hook that records each prompt "
                    "into the observe live log, so runs started from Claude Code show what you asked.",
    )
    parser.add_argument("--install", type=Path, default=None, metavar="SETTINGS_JSON",
                        help="merge the hook into this Claude Code settings file (created if missing); "
                             "e.g. ~/.claude/settings.json or .claude/settings.local.json")
    return parser


def hook_command() -> str:
    return f"python3 {Path(claude_hook.__file__).resolve()}"


def hook_entry() -> dict:
    return {"hooks": [{"type": "command", "command": hook_command()}]}


def hook_snippet() -> dict:
    return {"hooks": {HOOK_EVENT: [hook_entry()]}}


def _has_hook(groups: list, command: str) -> bool:
    for group in groups:
        if not isinstance(group, dict):
            continue
        for hook in group.get("hooks", []) or []:
            if isinstance(hook, dict) and hook.get("command") == command:
                return True
    return False


def install_hook(settings_path: Path) -> tuple[bool, str]:
    """Merge the hook into ``settings_path``. Returns (changed, message). Keeps every other key."""
    if settings_path.exists():
        try:
            data = json.loads(settings_path.read_text(encoding="utf-8") or "{}")
        except json.JSONDecodeError as exc:
            raise ValueError(f"{settings_path} is not valid JSON ({exc}); nothing changed") from None
        if not isinstance(data, dict):
            raise ValueError(f"{settings_path} does not hold a JSON object; nothing changed")
        created = False
    else:
        data, created = {}, True
    hooks = data.setdefault("hooks", {})
    if not isinstance(hooks, dict):
        raise ValueError(f'"hooks" in {settings_path} is not an object; nothing changed')
    groups = hooks.setdefault(HOOK_EVENT, [])
    if not isinstance(groups, list):
        raise ValueError(f'"hooks.{HOOK_EVENT}" in {settings_path} is not a list; nothing changed')
    command = hook_command()
    if _has_hook(groups, command):
        return False, f"already installed: {HOOK_EVENT} hook in {settings_path} runs {command}"
    groups.append(hook_entry())
    settings_path.parent.mkdir(parents=True, exist_ok=True)
    settings_path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    verb = "created" if created else "updated"
    return True, f"added: {HOOK_EVENT} hook -> {command} ({verb} {settings_path})"


def run_claude_hook(install: Path | None) -> int:
    if install is None:
        print("Add this to your Claude Code settings.json (e.g. ~/.claude/settings.json), or run")
        print("  clawbio observe claude-hook --install ~/.claude/settings.json")
        print()
        print(json.dumps(hook_snippet(), indent=2))
        print()
        print(_PRIVACY_NOTE)
        return 0
    try:
        _changed, message = install_hook(install)
    except (ValueError, OSError) as exc:
        print(f"clawbio observe claude-hook: {exc}", file=sys.stderr)
        return 1
    print(message)
    print(_PRIVACY_NOTE)
    return 0


def _store(log: Path | None) -> TraceStore:
    return TraceStore(log or default_audit_path())


def _print(lines: Sequence[str]) -> None:
    for line in lines:
        print(line)
    sys.stdout.flush()


def _view(store: TraceStore, level: int, limit: int, trace: str | None) -> dict:
    return web.filter_snapshot(store.snapshot(limit=limit, trace=trace), level)


def run_plain(log: Path | None, level: int, limit: int, trace: str | None) -> int:
    store = _store(log)
    store.poll()
    _print(render_lines(_view(store, level, limit, trace), level))
    return 0


def run_follow(
    log: Path | None,
    level: int,
    limit: int,
    trace: str | None,
    *,
    max_polls: int | None = None,
    poll_interval: float = 0.5,
    on_poll: Callable[[int], None] | None = None,
) -> int:
    store = _store(log)
    store.poll()
    current = _view(store, level, limit, trace)
    _print(render_lines(current, level))
    print(f"clawbio observe: watching {store.audit_path} (Ctrl-C to stop)", file=sys.stderr)
    polls = 0
    try:
        while max_polls is None or polls < max_polls:
            if on_poll is not None:
                on_poll(polls)
            if poll_interval:
                time.sleep(poll_interval)
            polls += 1
            if store.poll():
                fresh = _view(store, level, limit, trace)
                _print(follow_events(current, fresh))
                current = fresh
    except KeyboardInterrupt:
        pass
    return 0


def run_web(log: Path | None, port: int, open_browser: bool) -> int:
    store = _store(log)
    return web.serve(store, port=port, open_browser=open_browser)


def run_export(log: Path | None, output: Path, *, latest: bool, trace: str | None, keep_paths: bool) -> int:
    store = _store(log)
    store.poll()
    if latest:
        snapshot = store.snapshot(limit=1)
        if not snapshot["runs"]:
            print(f"clawbio observe: no runs recorded in {store.audit_path}", file=sys.stderr)
            return 1
    else:
        snapshot = store.snapshot(trace=trace)
        if not snapshot["runs"]:
            print(f"clawbio observe: no run matches trace {trace!r} in {store.audit_path}", file=sys.stderr)
            return 1
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(web.export_html(snapshot, keep_paths=keep_paths), encoding="utf-8")
    labels = ", ".join(r["label"] for r in snapshot["runs"])
    print(f"clawbio observe: wrote {output} ({labels})", file=sys.stderr)
    return 0


def main(
    argv: Sequence[str] | None = None,
    *,
    max_polls: int | None = None,
    poll_interval: float = 0.5,
    on_poll: Callable[[int], None] | None = None,
) -> int:
    """Entry point for ``clawbio observe``. The keyword arguments bound ``--follow`` in tests."""
    args = list(sys.argv[1:] if argv is None else argv)
    try:
        if args and args[0] == "export":
            ns = _export_parser().parse_args(args[1:])
            return run_export(ns.log, ns.output, latest=ns.latest, trace=ns.trace, keep_paths=ns.keep_paths)
        if args and args[0] == "claude-hook":
            ns = _claude_hook_parser().parse_args(args[1:])
            return run_claude_hook(ns.install)
        ns = _main_parser().parse_args(args)
    except SystemExit as exc:  # argparse: usage error (2) or --help (0)
        if exc.code in (0, None):
            raise
        return int(exc.code) if isinstance(exc.code, int) else 2
    if ns.plain:
        return run_plain(ns.log, ns.level, ns.limit, ns.trace)
    if ns.web:
        return run_web(ns.log, ns.port, open_browser=not ns.no_browser)
    # --follow, or no mode given: a TTY would get the TUI if one existed; it falls back to --follow.
    _stdout_is_tty()
    return run_follow(
        ns.log, ns.level, ns.limit, ns.trace,
        max_polls=max_polls, poll_interval=poll_interval, on_poll=on_poll,
    )


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
