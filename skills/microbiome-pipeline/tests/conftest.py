"""Shared fixtures for the microbiome-pipeline tests.

The stages are never run here except in the end-to-end and integration tests: `fake_runner`
replaces the stage runner with a fake that writes a minimal stage output folder (result.json,
report.md with a DATA QUALITY WARNING block, report.html and, for the read profiler, bracken/
and sample_sheet.csv) so the pipeline logic can be tested offline and fast.
"""
from __future__ import annotations

import importlib.util
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
SCRIPT = SKILL_DIR / "microbiome_pipeline.py"


def load_pipeline():
    spec = importlib.util.spec_from_file_location("microbiome_pipeline_under_test", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod  # dataclasses resolve string annotations through sys.modules
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="session")
def mp():
    return load_pipeline()


def _flag(argv: list[str], name: str) -> str | None:
    return argv[argv.index(name) + 1] if name in argv else None


SHARED_LIMITATION = "- Reference genomes under-represent some microbiomes. This is a team statement, no source yet."
SHARED_NO_AI = ("- No AI model is used at run time. Every sentence in this report is fixed text in the skill's "
                "code; every number is computed from the input files.")
SIGNOFF_INTRO = "These are working defaults chosen by the team, not published thresholds."
# One tiny valid PNG (1x1 pixel), so the HTML embedding can be checked.
PNG_1PX = bytes.fromhex("89504e470d0a1a0a0000000d49484452000000010000000108060000001f15c4890000000d49444154789c6360"
                        "000002000154a24f5d0000000049454e44ae426082")


def fake_report(key: str, warnings: list[str], drop: tuple[str, ...] = ()) -> str:
    """A stage report.md shaped like the real ones (5 Dec 2026): header, DQW block, `## ` sections."""
    if key == "reads":
        sections = {
            "Read QC (fastp)": "Status: fake fastp.\n\n| Sample | Pairs |\n|---|---|\n| S1 | 10 |\n\n"
                               "### Read QC settings\n\n| Setting | Value |\n|---|---|\n| q | 15 |",
            "Classification (Kraken2 + Bracken)": "| Sample | Classified % |\n|---|---|\n| S1 | 50.00 |",
            "Commands run": "```bash\n# S1\nkraken2 --db $KRAKEN2_DB\n## not a heading\n```",
            "Next step": "```bash\nuv run python skills/x.py --output out/next\n```",
            "Methods": SHARED_NO_AI,
            "Defaults awaiting sign-off": f"{SIGNOFF_INTRO}\n\n- **Kraken2 confidence**: 0.0",
            "Limitations": f"- Reads limitation A.\n{SHARED_LIMITATION}\n- Reads limitation B.",
            "Not assessed": "- Host-read removal (Hostile not run)",
        }
        header = ("**Date**: 2026-12-05  \n**Skill**: microbiome-read-profiler 0.0.1  \n**Status**: completed  \n"
                  "**Kraken2 database**: k2_fake_20250402 (version 2025-04-02)  \n**Tools**: kraken2 9.9  ")
    else:
        sections = {
            "Sample QC": "| Sample | Status |\n|---|---|\n| S1 | passed |",
            "Alpha diversity (rarefied to 10 reads, one draw, seed 42)": "| Group | n |\n|---|---|\n| a | 1 |",
            "Beta diversity (Bray-Curtis)": "| Test | p |\n|---|---|\n| Global | 0.5 |",
            "Differential abundance (a vs b)": "7 species tested.\n\nSee tables/differential_abundance.csv.",
            "Methods and settings": f"{SHARED_NO_AI}\n- Rarefaction seed 42",
            "Defaults awaiting sign-off": f"{SIGNOFF_INTRO}\n\n- **Minimum group size**: 5\n\n"
                                          "### Defaults with a stated basis\n\n- **Read-depth gate**: 50,000",
            "Limitations": f"- Stats limitation C.\n{SHARED_LIMITATION}\n- Stats limitation D.",
            "Not assessed": "- Covariates and batch effects: not modelled",
        }
        header = ("**Date**: 2026-12-05 10:00 UTC\n**Skill**: microbiome-cohort-stats v0.0.1\n"
                  "**Groups tested**: a (n=1), b (n=1)")
    parts = [f"# Fake {key} report", "", header, ""]
    if warnings:
        parts += ["> **DATA QUALITY WARNING**"] + [f"> - {w}" for w in warnings] + [""]
    for title, body in sections.items():
        if not any(title.startswith(d) for d in drop):
            parts += [f"## {title}", "", body, ""]
    parts += ["---", "", "## Disclaimer", "", "*ClawBio is a research and educational tool.*", ""]
    return "\n".join(parts)


@dataclass
class FakeRunner:
    """Stand-in for the stage runner. `outcomes[stage_key]` overrides the defaults below."""

    outcomes: dict = field(default_factory=dict)
    calls: list = field(default_factory=list)

    def __call__(self, stage, argv):
        self.calls.append((stage.key, list(argv)))
        o = {"exit_code": 0, "write_result": True, "samples_profiled": 2, "stderr": "", "drop_sections": (),
             "warnings": [f"{stage.key} warning one"], "summary": {}, **self.outcomes.get(stage.key, {})}
        out = Path(_flag(argv, "--output"))
        out.mkdir(parents=True, exist_ok=True)
        if o["write_result"]:
            if stage.key == "reads":
                summary = {"status": "completed", "samples_found": 3,
                           "samples_profiled": o["samples_profiled"], "samples_excluded": 1}
                skill = "microbiome-read-profiler"
            else:
                summary = {"samples_passed": 2, "groups_tested": 2, "species_tested": 7,
                           "species_q_below_threshold": 4, "species_called_clr_shift": 1,
                           "species_called_presence_absence": 2, "species_insufficient_evidence_zero_guard": 1}
                skill = "microbiome-cohort-stats"
                (out / "figures").mkdir(exist_ok=True)
                (out / "figures" / "pcoa.png").write_bytes(PNG_1PX)
                (out / "tables").mkdir(exist_ok=True)
                (out / "tables" / "differential_abundance.csv").write_text("species,q\n")
            summary.update(o["summary"])
            (out / "result.json").write_text(json.dumps({
                "skill": skill, "version": "0.0.1", "completed_at": "2026-12-05T10:00:00+00:00",
                "input_checksum": "sha256:" + "ab" * 32, "datasets": [
                    {"namespace": "file://localhost", "name": "fake-db", "version": "2025-04-02"}],
                "summary": summary, "data": {}}))
            (out / "report.md").write_text(fake_report(stage.key, o["warnings"], o["drop_sections"]))
            (out / "report.html").write_text("<html></html>")
            if stage.key == "reads" and o["samples_profiled"]:
                (out / "bracken").mkdir(exist_ok=True)
                (out / "bracken" / "S1.bracken").write_text("name\ttaxonomy_id\n")
            if stage.key == "reads" and _flag(argv, "--metadata"):
                (out / "sample_sheet.csv").write_text(Path(_flag(argv, "--metadata")).read_text())
        # Duck-typed like the pipeline's StageRun (exit_code, stderr_tail).
        return SimpleNamespace(exit_code=o["exit_code"], stderr_tail=o["stderr"])


@pytest.fixture
def fake_runner():
    return FakeRunner()


@pytest.fixture
def make_runner():
    """Factory: make_runner(reads={...}, stats={...}) -> FakeRunner with those outcome overrides."""
    return lambda **outcomes: FakeRunner(outcomes=outcomes)


@pytest.fixture
def result_of():
    return read_result


@pytest.fixture
def real_inputs(tmp_path):
    """A reads folder, a sample sheet and a database folder (contents never read by the fakes)."""
    reads = tmp_path / "in" / "reads"
    reads.mkdir(parents=True)
    (reads / "S1_R1.fastq").write_text("@r\nA\n+\nI\n")
    sheet = tmp_path / "in" / "sheet.csv"
    sheet.write_text("sample_id,group,sample_type\nS1,mother,sample\nS2,infant,sample\n")
    db = tmp_path / "in" / "k2_fake_20250402"
    db.mkdir()
    return {"reads": reads, "sheet": sheet, "db": db}


def read_result(out: Path) -> dict:
    return json.loads((out / "result.json").read_text())
