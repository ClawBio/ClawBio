"""Shared entry points for the archive command and replay tests."""

import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SKILLS = ["arrayexpress-fetch", "biostudies-fetch", "ena-fetch",
          "geo-fetch", "pride-fetch"]


def load_entry_point(skill: str):
    """Import a skill's entry point by path, as the skill's own tests do."""
    module_name = skill.replace("-", "_")
    path = ROOT / "skills" / skill / f"{module_name}.py"
    skill_dir = str(path.parent)
    if skill_dir not in sys.path:
        sys.path.insert(0, skill_dir)
    spec = importlib.util.spec_from_file_location(module_name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module
