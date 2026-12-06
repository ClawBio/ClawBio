#!/usr/bin/env python3
"""microbiome-pipeline: run microbiome-read-profiler, then microbiome-cohort-stats, with one command.

This skill has no science of its own: no thresholds, no statistics, no parsing of Bracken files.
Each stage runs as a subprocess of its own script with the same Python (the pattern of
clawbio/cli.py `run_skill` and bio-orchestrator `route_to_clawbio`), writes into its own sub-folder
of --output, and the pipeline copies the numbers from that stage's result.json.

Stages are an ordered list (`STAGES`). A later stage (e.g. a visualisation) is added by appending a
`Stage(...)`; see SKILL.md, Chaining Partners.

Exit codes: 0 = every stage that should run completed; 1 = a stage failed or stage 2 could not run on
stage 1's output; 2 = bad command line, unsafe --output, a stage that exited 2 (its own usage error, e.g.
an empty sample sheet), or (--check) a sheet stage 2 cannot use.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import re
import socket
import subprocess
import sys
import time
import webbrowser
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

SKILL_NAME = "microbiome-pipeline"
DEMO_NOTE = "Demo: stage 2 ran on the statistics skill's synthetic species tables, not on stage 1's output."
# Used only when no stage report carries its own "No AI model is used at run time." line.
NO_AI_LINE = ("No AI model is used at run time. Every section below is copied from a stage's report.md, every "
              "Summary value from a stage's result.json.")
STDERR_TAIL_LINES = 15
# Top-level files this skill writes (the guard checks them; checksums cover them).
OWN_FILES = ("report.md", "report.html", "result.json", "reproducibility/commands.sh",
             "reproducibility/environment.yml", "reproducibility/checksums.sha256")
IGNORED_ENTRIES = (".DS_Store",)
# --observe (presentation aid; changes no result): the live `clawbio observe` page, a separate local web server.
OBSERVE_PACKAGE = REPO_ROOT / "clawbio" / "observe"
OBSERVE_DEFAULT_PORT = 8765
OBSERVE_WAIT_SECONDS = 3.0
OBSERVE_STOP_DELAY_SECONDS = 8.0  # lets the page receive the finished run before its server ends
_STOP_LATER = "import os, signal, sys, time; time.sleep(float(sys.argv[2])); os.kill(int(sys.argv[1]), signal.SIGTERM)"
OBSERVE_STOP = 'pkill -f "clawbio.py observe --web"'


class UsageError(ValueError):
    """Bad command line or input path: exit 2, nothing run."""


class OutputDirError(ValueError):
    """--output cannot be used safely: exit 2, nothing run or changed."""


@dataclass(frozen=True)
class Skip:
    """Why a stage is not run. counts_as_failure: the pipeline did not do what it should (exit 1)."""

    reason: str
    counts_as_failure: bool


@dataclass
class StageRun:
    exit_code: int
    stderr_tail: str


@dataclass
class Context:
    args: argparse.Namespace
    out: Path
    started: float
    records: dict = field(default_factory=dict)  # stage key -> record of a stage that ran
    check_problem: str | None = None

    @property
    def demo(self) -> bool:
        return bool(self.args.demo)


@dataclass(frozen=True)
class Stage:
    number: int
    key: str  # output sub-folder
    title: str
    skill: str
    script: Path  # relative to the repository root
    build_args: Callable[[Context], list[str]]
    precondition: Callable[[Context], Skip | None] = lambda ctx: None
    detail: Callable[[dict], str] | None = None  # short fact from its summary, quoted when a later stage skips
    # How the stage appears in the merged report (layout only; every body is the stage's own text):
    part_title: str = ""  # "Part N: <part_title>"
    expected_sections: tuple[str, ...] = ()  # `## ` headings (prefix match) the report must show or flag missing
    omit_sections: tuple[str, ...] = ()  # stage sections the pipeline replaces (e.g. the profiler's "Next step")
    header_keys_shown_above: tuple[str, ...] = ()  # its **Key** header lines lifted into the pipeline header
    figures: tuple[tuple[str, str], ...] = ()  # (section heading prefix, figure path in the stage folder)
    summary_rows: tuple[tuple[str, str], ...] = ()  # (plain label, result.json summary key)
    # result.json summary keys copied (never recomputed) into the pipeline summary as "<key>_<name>"; null when
    # the stage did not run or did not write the key. Any other key naming an abstention is copied too.
    summary_copy: tuple[str, ...] = ()


# ----------------------------------------------------------------- pass-through flags
# (flag, argparse dest, kind): kind "path" is resolved to an absolute path, "switch" takes no value.
READS_FLAGS = (("--metadata", "metadata", "path"), ("--kraken2-db", "kraken2_db", "path"),
               ("--confidence", "confidence", "value"), ("--read-length", "read_length", "value"),
               ("--bracken-threshold", "bracken_threshold", "value"), ("--threads", "threads", "value"),
               ("--skip-fastp", "skip_fastp", "switch"), ("--subsample-note", "subsample_note", "value"),
               ("--check", "check", "switch"))
STATS_FLAGS = (("--compare", "compare", "value"), ("--cohort-note", "cohort_note", "value"))


def pass_through(args: argparse.Namespace, spec) -> list[str]:
    """The flags of `spec` the user gave, in spec order; flags not given are not passed."""
    argv: list[str] = []
    for flag, dest, kind in spec:
        value = getattr(args, dest, None)
        if kind == "switch":
            if value:
                argv.append(flag)
        elif value is not None:
            argv += [flag, str(Path(value).expanduser().resolve()) if kind == "path" else str(value)]
    return argv


def _reads_args(ctx: Context) -> list[str]:
    head = ["--demo"] if ctx.demo else ["--input", str(Path(ctx.args.input).expanduser().resolve())]
    return head + pass_through(ctx.args, READS_FLAGS) + ["--output", str(ctx.out / "reads")]


def _stats_args(ctx: Context) -> list[str]:
    if ctx.demo:
        head = ["--demo"]
    else:
        reads = ctx.out / "reads"
        head = ["--input", str(reads / "bracken"), "--metadata", str(reads / "sample_sheet.csv"),
                "--profiler-record", str(reads / "result.json")]
    return head + pass_through(ctx.args, STATS_FLAGS) + ["--output", str(ctx.out / "stats")]


def _stats_precondition(ctx: Context) -> Skip | None:
    if ctx.args.check:
        if ctx.check_problem:
            return Skip(f"--check: the sample sheet cannot be used by stage 2: {ctx.check_problem}", True)
        return Skip("--check given: stage 2 is planned, not run", False)
    if ctx.demo:
        return None
    if not ctx.args.metadata:
        return Skip("no sample sheet given (--metadata); stage 2 needs one", False)
    summary = (ctx.records.get("reads") or {}).get("summary") or {}
    profiled = summary.get("samples_profiled")
    if not profiled:
        return Skip(f"stage 1 profiled no sample (reads/result.json summary.samples_profiled = "
                    f"{json.dumps(profiled)})", True)
    reads = ctx.out / "reads"
    if not (reads / "sample_sheet.csv").is_file():
        return Skip("stage 1 wrote no reads/sample_sheet.csv", True)
    if not (reads / "bracken").is_dir():
        return Skip("stage 1 wrote no reads/bracken/ folder", True)
    return None


STAGES: list[Stage] = [
    Stage(number=1, key="reads", title="Read profiling", skill="microbiome-read-profiler",
          script=Path("skills/microbiome-read-profiler/microbiome_read_profiler.py"),
          build_args=_reads_args,
          detail=lambda s: f"summary.samples_profiled = {json.dumps(s.get('samples_profiled'))}",
          part_title="Reads to species tables",
          expected_sections=("Read QC (fastp)", "Classification (Kraken2 + Bracken)"),
          omit_sections=("Next step",),  # its command for stage 2 is what this pipeline ran
          header_keys_shown_above=("Kraken2 database", "Tools"),
          summary_rows=(("Samples found", "samples_found"), ("Samples profiled", "samples_profiled"),
                        ("Samples excluded", "samples_excluded")),
          summary_copy=("samples_found", "samples_profiled", "samples_excluded", "samples_not_run")),
    Stage(number=2, key="stats", title="Cohort statistics", skill="microbiome-cohort-stats",
          script=Path("skills/microbiome-cohort-stats/microbiome_cohort_stats.py"),
          build_args=_stats_args, precondition=_stats_precondition,
          part_title="Group comparison",
          expected_sections=("Sample QC", "Alpha diversity", "Beta diversity", "Differential abundance"),
          figures=(("Taxonomic composition", "figures/composition_by_sample.png"),
                   ("Taxonomic composition", "figures/composition_by_group.png"),
                   ("Alpha diversity", "figures/alpha_by_group.png"), ("Beta diversity", "figures/pcoa.png"),
                   ("Differential abundance", "figures/differential_abundance.png")),
          summary_rows=(("Samples passing the depth gate", "samples_passed"), ("Groups tested", "groups_tested"),
                        ("Species tested", "species_tested"),
                        ("Species called as abundance shift (CLR)", "species_called_clr_shift"),
                        ("Species called as presence/absence", "species_called_presence_absence"),
                        ("Species held back: insufficient evidence", "species_insufficient_evidence_zero_guard")),
          summary_copy=("samples_passed", "samples_excluded", "groups_tested", "species_tested",
                        "species_called_clr_shift", "species_called_presence_absence",
                        "species_insufficient_evidence_zero_guard", "insufficient_evidence_group_size",
                        "insufficient_evidence_dispersion", "insufficient_evidence_no_within_group_variation",
                        "insufficient_evidence_paired_design", "analyses_not_assessed")),
]


# ----------------------------------------------------------------- the stage loop (pure)

def blank_record(stage) -> dict:
    return {"number": stage.number, "key": stage.key, "title": stage.title,
            "skill": getattr(stage, "skill", None), "status": None, "exit_code": None, "reason": None,
            "counts_as_failure": False, "stage_status": None, "input_checksum": None, "summary": None,
            "datasets": [], "warnings": [], "warnings_source": None, "stderr_tail": "", "stale_output": False}


def execute_stages(stages, *, precondition, run) -> list[dict]:
    """Run stages in order. A stage runs only if every earlier stage completed.

    precondition(stage, records_so_far) -> Skip | None; run(stage) -> (completed: bool, fields: dict).
    """
    records: list[dict] = []
    blocker: dict | None = None
    for stage in stages:
        rec = blank_record(stage)
        if blocker is not None:
            verb = (f"did not complete (exit {blocker['exit_code']})" if blocker["status"] == "failed"
                    else "was not run")
            detail = f"; {blocker['detail']}" if blocker.get("detail") else ""
            rec.update(status="skipped", reason=f"stage {blocker['number']} ({blocker['title']}) {verb}{detail}")
        elif (skip := precondition(stage, records)) is not None:
            rec.update(status="skipped", reason=skip.reason, counts_as_failure=skip.counts_as_failure)
            blocker = rec
        else:
            completed, fields = run(stage)
            rec.update(fields)
            rec["status"] = "completed" if completed else "failed"
            if not completed:
                blocker = rec
        records.append(rec)
    return records


def summarise(records: list[dict]) -> dict:
    count = lambda status: sum(r["status"] == status for r in records)  # noqa: E731
    return {"stages_planned": len(records), "stages_run": count("completed"),
            "stages_skipped": count("skipped"), "stages_failed": count("failed")}


ABSTENTION_MARKERS = ("insufficient_evidence", "not_assessed")  # summary-key words that name an abstention count


def copied_stage_counts(stages, records: list[dict]) -> dict:
    """The stages' own summary counts under a stage prefix, copied as they are (missing -> None)."""
    out: dict = {}
    for stage, r in zip(stages, records):
        summary = r.get("summary") or {}
        keys = list(getattr(stage, "summary_copy", ()))
        keys += [k for k in summary if any(m in k for m in ABSTENTION_MARKERS) and k not in keys]
        for key in keys:
            out[f"{stage.key}_{key}"] = summary.get(key)
    return out


def pipeline_exit_code(records: list[dict]) -> int:
    """0 ok; 2 if a stage exited 2 (its usage error, e.g. a bad flag value or sample sheet); else 1 on failure."""
    if any(r["status"] == "failed" and r["exit_code"] == 2 for r in records):
        return 2
    bad = any(r["status"] == "failed" or (r["status"] == "skipped" and r["counts_as_failure"]) for r in records)
    return 1 if bad else 0


# ----------------------------------------------------------------- running one stage

def run_stage_subprocess(stage: Stage, argv: list[str]) -> StageRun:
    """The stage's own script, same Python, from the repository root; stdout is in the stage's report."""
    proc = subprocess.run([sys.executable, str(REPO_ROOT / stage.script), *argv],
                          capture_output=True, text=True, cwd=str(REPO_ROOT))
    return StageRun(proc.returncode, "\n".join((proc.stderr or "").splitlines()[-STDERR_TAIL_LINES:]))


def fresh(path: Path, started: float) -> bool:
    """Written by this run (not left by an earlier one)."""
    return path.is_file() and path.stat().st_mtime >= started - 1


def read_stage_result(stage_out: Path, skill: str, started: float) -> tuple[dict | None, str | None]:
    path = stage_out / "result.json"
    if not path.is_file():
        return None, "no result.json written"
    if not fresh(path, started):
        return None, "result.json is from an earlier run, not written by this run"
    try:
        res = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, ValueError):
        return None, "result.json is not readable JSON"
    if not isinstance(res, dict) or res.get("skill") != skill:
        return None, f"result.json is not a {skill} result"
    return res, None


def stage_warnings(res: dict) -> tuple[list[str], str]:
    """The stage's own warnings, verbatim, from its result.json (`warnings`, else `data.warnings`). The
    stage reports have no warning block (team decision, 6 Dec 2026), so result.json is the only source."""
    for holder, label in ((res, "result.json warnings"), (res.get("data") or {}, "result.json data.warnings")):
        w = holder.get("warnings") if isinstance(holder, dict) else None
        if isinstance(w, list) and all(isinstance(x, str) for x in w):
            return list(w), label
    return [], "result.json has no warnings list"


_ABS_PATH = re.compile(r"(?<![\w.~<>/:-])/(?:[^\s/'\":]+/)+([^\s/'\":]*)")


def sanitize(text: str, ctx: Context) -> str:
    """Remove absolute paths: known ones become labels, any other keeps only its last part."""
    known = [(ctx.out, "<output>"), (REPO_ROOT, "<clawbio>")]
    for dest in ("input", "metadata", "kraken2_db"):
        value = getattr(ctx.args, dest, None)
        if value:
            p = Path(value).expanduser()
            known.append((p.resolve(), p.name))
    known.append((Path.home(), "~"))
    for path, label in sorted(known, key=lambda kv: -len(str(kv[0]))):
        text = text.replace(str(path), label)
    return _ABS_PATH.sub(lambda m: ".../" + m.group(1), text)


def run_one(stage: Stage, ctx: Context, runner) -> tuple[bool, dict]:
    stage_out = ctx.out / stage.key
    run = runner(stage, stage.build_args(ctx))
    code = int(run.exit_code)
    res, problem = read_stage_result(stage_out, stage.skill, ctx.started)
    fields: dict = {"exit_code": code, "stderr_tail": sanitize(run.stderr_tail or "", ctx) if code else ""}
    if res is not None:
        summary = res.get("summary") if isinstance(res.get("summary"), dict) else {}
        warnings, source = stage_warnings(res)
        own = res.get("status", summary.get("status"))
        fields.update(summary=summary, stage_status=sanitize(own, ctx) if isinstance(own, str) else own,
                      input_checksum=str(res.get("input_checksum") or "").removeprefix("sha256:") or None,
                      datasets=[d for d in res.get("datasets") or [] if isinstance(d, dict)],
                      warnings=[sanitize(w, ctx) for w in warnings], warnings_source=source)
        if stage.detail is not None:
            fields["detail"] = stage.detail(summary)
        ctx.records[stage.key] = fields
    completed = code == 0 and res is not None
    if code != 0:
        last = next((ln for ln in reversed(fields["stderr_tail"].splitlines()) if ln.strip()), "")
        fields["reason"] = (f"exited {code}" + (f" ({fields['detail']})" if fields.get("detail") else "")
                            + (f": {last.strip()}" if last else ""))
    elif res is None:
        fields["reason"] = f"exited 0 but {problem}"
    return completed, fields


def mark_stale(records: list[dict], ctx: Context) -> None:
    """A stage folder that did not get a result.json from this run holds an earlier run's files."""
    for rec in records:
        folder = ctx.out / rec["key"]
        rec["stale_output"] = folder.is_dir() and not fresh(folder / "result.json", ctx.started)


# ----------------------------------------------------------------- input checks

def check_output_dir(output: str | Path) -> Path:
    """Refuse an --output this skill must not write into; return it resolved."""
    p = Path(output).expanduser()
    p = p if p.is_absolute() else Path.cwd() / p
    if p.is_symlink():
        raise OutputDirError(f"--output {p.name} is a symlink; choose a real folder")
    if p.exists() and not p.is_dir():
        raise OutputDirError(f"--output {p.name} is a file, not a folder")
    if not p.is_dir():
        return p.resolve()
    for rel in (*OWN_FILES, "reproducibility", *(s.key for s in STAGES)):
        if (p / rel).is_symlink():
            raise OutputDirError(f"--output {p.name}: {rel} is a symlink; choose a new --output")
    for rel in OWN_FILES:
        if (p / rel).is_dir():
            raise OutputDirError(f"--output {p.name}: {rel} is a folder where a file goes; choose a new --output")
    for rel in ("reproducibility", *(s.key for s in STAGES)):
        if (p / rel).exists() and not (p / rel).is_dir():
            raise OutputDirError(f"--output {p.name}: {rel} is a file where a folder goes; choose a new --output")
    entries = [e for e in p.iterdir() if e.name not in IGNORED_ENTRIES]
    if entries:
        prev = p / "result.json"
        try:
            skill = json.loads(prev.read_text(encoding="utf-8")).get("skill") if prev.is_file() else None
        except (OSError, UnicodeDecodeError, ValueError, AttributeError):
            skill = None
        if skill != SKILL_NAME:
            raise OutputDirError(f"--output {p.name} is not empty and is not an earlier run of {SKILL_NAME}; "
                                 "choose a new --output (nothing was changed)")
    return p.resolve()


def _load_module(name: str, path: Path):
    """Load a skill module by path under a name unique to this skill (AGENTS.md, Imports)."""
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod  # dataclasses resolve string annotations through sys.modules
    try:
        spec.loader.exec_module(mod)
    except BaseException:
        sys.modules.pop(name, None)
        raise
    return mod


def _load_stats_module():
    stage = next(s for s in STAGES if s.key == "stats")
    return _load_module("microbiome_cohort_stats_for_pipeline", REPO_ROOT / stage.script)


def sheet_problem_for_stage2(args: argparse.Namespace) -> str | None:
    """--check only: read the sheet with stage 2's own reader; check the --compare groups are in it."""
    if not args.metadata:
        return None
    try:
        sheet = _load_stats_module().read_sample_sheet(Path(args.metadata).expanduser())
    except (ValueError, OSError) as exc:
        return str(exc)
    if args.compare:
        wanted = [g.strip() for g in args.compare.split(",") if g.strip()]
        missing = [g for g in wanted if g not in set(sheet["group"])]
        if missing:
            return f"--compare group(s) not in the sheet's group column: {', '.join(missing)}"
    return None


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Reads -> species tables -> cohort comparison: runs "
                                            "microbiome-read-profiler, then microbiome-cohort-stats")
    p.add_argument("--input", help="Folder of shotgun FASTQ files (passed to microbiome-read-profiler)")
    p.add_argument("--output", required=True, help="Output folder (stage outputs go to reads/ and stats/)")
    p.add_argument("--demo", action="store_true", help="Run each stage's own SYNTHETIC demo")
    p.add_argument("--metadata", help="Sample sheet CSV; without it only stage 1 runs")
    p.add_argument("--kraken2-db", dest="kraken2_db", help="Kraken2 database folder (stage 1)")
    p.add_argument("--compare", help="Two groups for stage 2, e.g. mother,infant")
    p.add_argument("--cohort-note", dest="cohort_note", help="Free-text cohort note (stage 2)")
    # Same argparse types as stage 1 (microbiome_read_profiler.py build_parser); range checks stay with stage 1.
    p.add_argument("--threads", type=int, help="Threads (stage 1)")
    p.add_argument("--confidence", type=float, help="Kraken2 confidence (stage 1)")
    p.add_argument("--read-length", dest="read_length", type=int, help="Bracken read length (stage 1)")
    p.add_argument("--bracken-threshold", dest="bracken_threshold", type=int, help="Bracken -t (stage 1)")
    p.add_argument("--skip-fastp", dest="skip_fastp", action="store_true", help="No fastp read QC (stage 1)")
    p.add_argument("--subsample-note", dest="subsample_note", help="Subsampling note (stage 1)")
    p.add_argument("--check", action="store_true",
                   help="Stage 1 --check plus a sample-sheet check for stage 2; runs no tool")
    p.add_argument("--observe", action="store_true",
                   help="Open the live clawbio observe page for this run (presentation aid; changes no result)")
    return p


def validate_args(args: argparse.Namespace) -> None:
    if args.demo:
        given = [f for f, v in (("--input", args.input), ("--metadata", args.metadata)) if v]
        if given:
            raise UsageError(f"--demo uses the stages' bundled synthetic data; remove {' and '.join(given)}")
        if args.check:
            raise UsageError("--check needs real inputs, not --demo")
        return
    if not args.input:
        raise UsageError("--input is required (or use --demo)")
    if not Path(args.input).expanduser().exists():
        raise UsageError(f"input not found: {Path(args.input).name}")
    if args.metadata and not Path(args.metadata).expanduser().is_file():
        raise UsageError(f"sample sheet not found: {Path(args.metadata).name}")


def _port_answers(port: int, timeout: float = 0.3) -> bool:
    try:
        with socket.create_connection(("127.0.0.1", port), timeout=timeout):
            return True
    except OSError:
        return False


def _untraced_env() -> dict[str, str]:
    """The observer and its stopper are not part of the run. CLAWBIO_OBSERVE=0 keeps the run's probe out of
    them: traced, the observer showed on its own page as a step that never ended."""
    return dict(os.environ, CLAWBIO_OBSERVE="0")


def launch_observer_process(argv: list[str]):
    """Start the observer as a detached process (no shell, no output to this terminal) and return it."""
    return subprocess.Popen(argv, cwd=REPO_ROOT, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL, start_new_session=True, env=_untraced_env())


def _stop_observer_later(pid: int) -> None:
    """End the observer this run started, OBSERVE_STOP_DELAY_SECONDS after the run: `clawbio run` records the
    end of the run after this script exits, and the page must receive that before its server goes. The page
    in the browser keeps the finished run. Detached, no shell; only that process id is signalled."""
    subprocess.Popen([sys.executable, "-c", _STOP_LATER, str(int(pid)), str(OBSERVE_STOP_DELAY_SECONDS)],
                     stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                     start_new_session=True, env=_untraced_env())


stop_observer_later = _stop_observer_later  # private name: not a step on the observer page


def show_page(url: str) -> None:
    """Open the observer page in the default browser (an observer that is already running opens no tab)."""
    webbrowser.open(url)


def _open_observer(launch: Callable[[list[str]], object]) -> int | None:
    """--observe: make sure a `clawbio observe --web` page answers on 127.0.0.1 and say where. Returns the
    process id of an observer this call started (the run stops it at its end), else None: an observer that
    was already running is left alone. Never raises: any problem is one printed line, and the pipeline goes
    on unchanged."""
    started = None
    raw = os.environ.get("CLAWBIO_OBSERVE_PORT", str(OBSERVE_DEFAULT_PORT))
    try:
        port = int(raw)
        if not 0 < port < 65536:
            raise ValueError
    except ValueError:
        print("observer not available: CLAWBIO_OBSERVE_PORT is not a port number")
        return None
    if not OBSERVE_PACKAGE.is_dir():
        print("observer not available: clawbio/observe/ not found in this ClawBio")
        return None
    url = f"http://127.0.0.1:{port}/"
    if _port_answers(port):
        print(f"Live observer (already running): {url}")
        try:
            show_page(url)
        except Exception:  # noqa: BLE001 - a presentation aid must never stop the pipeline
            pass
    else:
        try:
            proc = launch([sys.executable, str(REPO_ROOT / "clawbio.py"), "observe", "--web", "--port", str(port)])
        except Exception as exc:  # noqa: BLE001 - a presentation aid must never stop the pipeline
            print(f"observer not available: {exc.__class__.__name__}: {exc}")
            return None
        started = getattr(proc, "pid", None)
        deadline = time.time() + OBSERVE_WAIT_SECONDS
        while not _port_answers(port) and time.time() < deadline:
            time.sleep(0.1)
        state = "started" if _port_answers(port) else "starting, not answering yet"
        after = "it stops when this run ends; the page keeps the finished run" if started else \
            "it keeps running after this run"
        print(f"Live observer ({state}; {after}): {url}")
    if not started:
        print(f"Stop it with: {OBSERVE_STOP}")
    print()
    return started


def _load_report_module():
    return _load_module("microbiome_pipeline_report", SKILL_DIR / "microbiome_pipeline_report.py")


def main(argv: list[str] | None = None, runner=None, observer=None) -> int:
    args = build_parser().parse_args(argv)
    runner = runner or run_stage_subprocess
    try:
        validate_args(args)
        out = check_output_dir(args.output)
    except (UsageError, OutputDirError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    out.mkdir(parents=True, exist_ok=True)
    ctx = Context(args=args, out=out, started=time.time())
    if args.check:
        ctx.check_problem = sheet_problem_for_stage2(args)
    if args.demo:
        print("Running in demo mode: each stage runs its own bundled SYNTHETIC demo (not from any person)\n")
    observer_pid = None
    if args.observe:
        observer_pid = _open_observer(observer or launch_observer_process)

    def _run(stage):
        print(f"Stage {stage.number}/{len(STAGES)}: {stage.title} ({stage.skill}) running ...", flush=True)
        completed, fields = run_one(stage, ctx, runner)
        own = fields.get("stage_status")
        own = f"; stage reports: {own}" if isinstance(own, str) and own and own != "completed" else ""
        print(f"  {'completed' if completed else 'failed'} (exit {fields['exit_code']}){own}")
        return completed, fields

    records = execute_stages(STAGES, precondition=lambda st, done: st.precondition(ctx), run=_run)
    mark_stale(records, ctx)
    code = 2 if ctx.check_problem else pipeline_exit_code(records)
    for rec in records:
        if rec["status"] == "skipped":
            print(f"Stage {rec['number']}/{len(STAGES)}: stage {rec['number']} not run: {rec['reason']}")
    report = _load_report_module()
    written = report.write_outputs(ctx=ctx, stages=STAGES, records=records, exit_code=code,
                                   summary_counts=summarise(records),
                                   copied_counts=copied_stage_counts(STAGES, records), repo_root=REPO_ROOT,
                                   script_path=Path(__file__).resolve(), skill_name=SKILL_NAME,
                                   demo_note=DEMO_NOTE, no_ai_line=NO_AI_LINE,
                                   clean_text=lambda text: sanitize(text, ctx))
    report.print_summary(ctx=ctx, records=records, written=written, exit_code=code)
    if observer_pid:
        try:
            stop_observer_later(observer_pid)
        except Exception:  # noqa: BLE001 - a presentation aid must never change the exit code
            pass
    return code


if __name__ == "__main__":
    sys.exit(main())
