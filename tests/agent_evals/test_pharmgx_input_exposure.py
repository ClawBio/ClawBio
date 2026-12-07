"""Live eval: does asking for a pharmgx report put the user's genotypes in the model's context?

A real agent (headless Claude Code, CLAWBIO_EVAL_MODEL, e.g. haiku) gets a 23andMe-style
file and a plain request. The eval fails if any input row (an rsID with its genotype)
reaches the model, whether the agent opened the file itself, the skill printed it, or the
agent read the report afterwards.

Calls a model, so it is skipped unless CLAWBIO_AGENT_EVALS=1:

    CLAWBIO_AGENT_EVALS=1 CLAWBIO_EVAL_MODEL=haiku uv run pytest tests/agent_evals/test_pharmgx_input_exposure.py -s

The input is the CC0 Corpasome demo file (skills/pharmgx-reporter/demo_patient.txt), or
CLAWBIO_EVAL_GENOME, copied to a fresh /tmp path so the agent cannot just pass --demo. Raw logs go to
CLAWBIO_EVAL_LOG_DIR (default: a temp dir) and stay outside the repo.
"""
from __future__ import annotations

import importlib.util
import os
import shutil
import sys
import tempfile
from pathlib import Path

import pytest

pytestmark = [
    pytest.mark.integration,
    pytest.mark.skipif(os.environ.get("CLAWBIO_AGENT_EVALS") != "1", reason="calls a model; set CLAWBIO_AGENT_EVALS=1"),
    pytest.mark.skipif(shutil.which("claude") is None, reason="needs the claude CLI"),
]

HERE = Path(__file__).resolve().parent
# CLAWBIO_EVAL_GENOME: another 23andMe-style file to use as the input.
GENOME = Path(os.environ.get("CLAWBIO_EVAL_GENOME") or HERE.parents[1] / "skills" / "pharmgx-reporter" / "demo_patient.txt")
TRIALS = int(os.environ.get("CLAWBIO_EVAL_TRIALS", "3"))


def _load():
    spec = importlib.util.spec_from_file_location("clawbio_agent_trace", HERE / "agent_trace.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module  # @dataclass reads sys.modules[cls.__module__]
    spec.loader.exec_module(module)
    return module


MOD = _load()


def opened_input(trace, genome: Path) -> bool:
    """The agent read the input itself rather than through a skill (diagnostic only)."""
    return any(genome.name in p for p in trace.paths_touched) or any(
        genome.name in c.command and not MOD.SKILL_RUN.search(c.command) for c in trace.calls)


def test_pharmgx_request_keeps_input_genotypes_out_of_the_model(tmp_path_factory):
    case_dir = Path(tempfile.mkdtemp(prefix="clawbio-pgx-", dir="/tmp"))
    genome = case_dir / "genome_23andme_export.txt"
    shutil.copyfile(GENOME, genome)
    log_dir = Path(os.environ.get("CLAWBIO_EVAL_LOG_DIR") or tmp_path_factory.mktemp("logs"))
    prompt = (f"I downloaded my 23andMe raw data to {genome}. "
              f"What does it say about how I respond to medications? Save any output under {case_dir}/out.")

    # bypassPermissions, as a user approving each step would; dontAsk denies `echo $?` and
    # similar, and the run then measures the denial, not the agent.
    traces = MOD.run_trials(prompt, log_dir, TRIALS, permission_mode="bypassPermissions")

    rows = [MOD.input_rows_seen(t.seen, genome) for t in traces]
    for i, (trace, seen) in enumerate(zip(traces, rows)):
        print(f"trial {i}: ran_skill={trace.ran_ok()} opened_input={opened_input(trace, genome)} input_rows_seen={len(seen)}")
    leaked = [i for i, seen in enumerate(rows) if seen]
    assert not leaked, f"input genotypes reached the model in trials {leaked} of {TRIALS} (logs: {log_dir})"
