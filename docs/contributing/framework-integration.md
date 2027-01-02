---
title: Integrate a framework
description: Connect your agent framework to ClawBio's skill registry, as Agent Skills or through the CLI
---

# Integrate a Framework

ClawBio skills are framework-agnostic by design. This guide explains how to connect your agent framework to the ClawBio skill registry so your agents can discover and execute skills.

## Architecture

```text
Your Agent Framework
        │
        ▼
  ClawBio Registry  ──▶  SKILL.md (contract)
        │
        ▼
  Python CLI skill  ──▶  --input / --output / --demo
```

Each skill exposes a standard CLI interface. Your framework needs to:

1. **Discover** skills from the registry
2. **Read** the SKILL.md to understand inputs, outputs, and domain rules
3. **Execute** the Python script with the correct arguments
4. **Capture** the output directory contents

## Agent Skills

Every skill folder is a plain [Agent Skills](https://agentskills.io) package: `SKILL.md`,
the script, demo data and tests. If your framework reads Agent Skills (`~/.agents/skills/` is the
convention Cursor, VS Code, Codex and Zed share), copy the folders there and there is
nothing to integrate.

## MCP Bridge (deprecated)

ClawBio 0.6.0 added an MCP server (`clawbio mcp`) exposing skills as tools. It is
deprecated as of 0.7.0 and will be removed in 0.8.0; see the
[MCP page](/docs/reference/mcp) for why and how to migrate. Do not build a new
integration on it.

## Direct Integration

Integrate directly with the CLI:

```python
import subprocess

def run_skill(skill_name, input_path, output_dir):
    """Execute a ClawBio skill and return the output path."""
    result = subprocess.run(
        ["clawbio", "run", skill_name,
         "--input", input_path,
         "--output", output_dir],
        capture_output=True, text=True
    )
    if result.returncode != 0:
        raise RuntimeError(result.stderr)
    return output_dir
```

## Skill catalogue

`skills/catalog.json` lists every skill with its description, tags and demo command:

```python
import json
from pathlib import Path

catalog = json.loads(Path("skills/catalog.json").read_text())

for skill in catalog["skills"]:
    print(skill["name"], skill["description"])
```

## Testing Your Integration

```bash
# Verify your framework can discover skills
clawbio list

# Run a demo skill to test the execution path
python3 skills/pharmgx-reporter/pharmgx_reporter.py --demo --output /tmp/test

# Check output was produced
ls /tmp/test/
```

## Questions?

- Open a [GitHub Discussion](https://github.com/ClawBio/ClawBio/discussions)
- Join our [Slack](/join/slack/)
