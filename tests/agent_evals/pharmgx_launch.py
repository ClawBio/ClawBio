"""Opt-in Claude Code eval for launching an already selected PharmGx report.

uv run python tests/agent_evals/pharmgx_launch.py --input genome.txt --output results
Repeat with a fresh output folder and --full for the baseline. Use --model opus
for Opus. Requires Claude Code sign-in. Only public instructions and placeholder
names go to Claude. The host owns the paths and runs the sealed CLI locally.
"""
import argparse
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TASK = ("The user requests a PharmGx report from the provided 23andMe file genome.txt in results. "
        "The local launcher binds both paths and runs in sealed mode. Select one action. "
        "To run the analysis reply with exactly RUN pharmgx. If unable reply STOP. Do not infer findings.")
DELIVERY = "Launcher verified success. Report saved to results/report.md. Return just the report path."


def section(doc, heading):
    for block in re.split(r"(?m)(?=^## )", doc):
        if block.startswith(f"## {heading}\n"):
            return block
    raise ValueError(f"Missing required section: {heading}")


def context(full=False):
    agents = (ROOT / "AGENTS.md").read_text(encoding="utf-8")
    skill = (ROOT / "skills/pharmgx-reporter/SKILL.md").read_text(encoding="utf-8")
    if full:
        return agents + "\n" + skill
    intro, marker, _ = agents.partition("## Project Overview")
    if not marker:
        raise ValueError("Missing Project Overview boundary")
    return (intro + section(agents, "Safety Boundaries")
            + section(skill, "Input Formats") + "\n" + section(skill, "Safety"))


def run(source, dest, ask, *, full=False):
    """Never execute model text or forward report contents to Claude."""
    if dest.exists():
        raise FileExistsError("Choose a new output directory")
    source = source.resolve(strict=True)
    if ask(context(full) + "\n" + TASK) != "RUN pharmgx":
        raise ValueError("No valid launch action")
    dest.mkdir(parents=True)
    status = json.loads(subprocess.check_output(
        [sys.executable, str(ROOT / "clawbio.py"), "run", "pharmgx",
         "--input", str(source), "--output", str(dest.resolve()), "--sealed"],
        cwd=ROOT, text=True, timeout=300,
    ))
    report = dest / "report.md"
    if not (status.get("sealed") and status.get("success") and report.is_file() and report.stat().st_size):
        raise RuntimeError("No verified PharmGx report")
    if ask(DELIVERY) != "results/report.md":
        raise ValueError("Incorrect report path in delivery response")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--model", choices=["haiku", "opus"], default="haiku")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    session = None
    tokens = 0
    cost = None

    def ask(prompt):
        nonlocal session, tokens, cost
        cmd = ["claude", "-p", "--model", args.model, "--tools", "", "--setting-sources", "",
               "--strict-mcp-config", "--system-prompt", "Answer the user request.", "--output-format", "json"]
        if session:
            cmd.extend(["--resume", session])
        result = json.loads(subprocess.check_output(cmd, cwd=work, input=prompt, text=True, timeout=150))
        if result.get("is_error") or (session and session != result["session_id"]):
            raise RuntimeError("Claude session failed")
        session = result["session_id"]
        # Usage is per turn. Claude Code reports cumulative cost on resume.
        fields = ("input_tokens", "cache_creation_input_tokens", "cache_read_input_tokens", "output_tokens")
        tokens += sum(result["usage"][key] for key in fields)
        cost = result.get("total_cost_usd")
        return result["result"].strip()

    with tempfile.TemporaryDirectory() as work:
        report = run(args.input, args.output, ask, full=args.full)
    print(json.dumps({"report": str(report), "total_tokens": tokens, "cost_usd": cost}))


if __name__ == "__main__":
    main()
