"""Check the missing-input guidance against the shipped catalog."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_demo_guidance_covers_catalog_states():
    skills = json.loads((ROOT / "skills/catalog.json").read_text())["skills"]
    guidance = (ROOT / "AGENTS.md").read_text().split("## Running a Demo\n", 1)[1].split("\n## ", 1)[0]
    # The first two columns are has_demo and has_script, in that order.
    rows = {}
    for line in guidance.splitlines():
        if line.startswith(("| true ", "| false ")):
            demo, script, action = (cell.strip() for cell in line.strip("|").split("|"))
            rows[demo, script] = action

    for skill in skills:
        demo = str(skill["has_demo"]).lower()
        script = str(skill["has_script"]).lower()
        actions = [rows[key] for key in ((demo, script), (demo, "either")) if key in rows]
        assert len(actions) == 1, skill["name"]
        if skill["has_demo"]:
            assert "demo_command" in actions[0]
        elif skill["has_script"]:
            assert "stop" in actions[0].lower()
        else:
            assert "Skill Routing" in actions[0]


def test_analyse_delegates_to_demo_guidance():
    command = (ROOT / "commands/analyse.md").read_text()
    assert "../AGENTS.md#running-a-demo" in command
    assert "demo_command" not in command
