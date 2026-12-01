---
name: run-demo
description: Run a ClawBio skill demo with built-in sample data
---

Run a demo of a ClawBio skill. The user will specify which skill to demo (e.g., "pharmgx", "genome-compare", "scrna").

Steps:
1. Read `skills/catalog.json` to find the skill and check it has `has_demo: true`
2. Run `uv run python clawbio.py run <name> --demo --output <dir>`. If `clawbio run` refuses the skill, run the `demo_command` from its catalog entry instead
3. Show the generated report to the user and explain the results
4. Open any generated figures

If no skill is specified, show the list of skills that have demos available and ask the user to pick one.
