"""Tests for the public importable clawbio package API."""

from __future__ import annotations


def test_package_exports_documented_symbols():
    from clawbio import __all__, list_skills, run_skill

    assert "upload_profile" not in __all__
    assert "run_skill" in __all__
    assert "list_skills" in __all__
    assert callable(run_skill)
    assert callable(list_skills)


def test_package_exports_same_runner_implementation():
    from clawbio import list_skills, run_skill
    from clawbio import cli as engine

    assert list_skills is engine.list_skills
    assert run_skill is engine.run_skill


def test_list_skills_returns_registry_with_known_skill():
    from clawbio import list_skills

    skills = list_skills()

    assert isinstance(skills, dict)
    assert "pharmgx" in skills


def test_run_skill_unknown_skill_returns_structured_failure():
    from clawbio import run_skill

    result = run_skill("definitely-not-a-real-skill")

    assert result["success"] is False
    assert result["skill"] == "definitely-not-a-real-skill"
    assert "Unknown skill" in result["stderr"]


def test_checkout_shim_defers_cli_discovery_until_access():
    import subprocess
    import sys

    code = """
import importlib.util, sys
spec = importlib.util.spec_from_file_location("checkout_shim", "clawbio.py")
shim = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shim)
import clawbio
assert "clawbio.cli" not in sys.modules
from clawbio import cli
for name in ("list_skills", "run_skill", "main"):
    assert getattr(shim, name) is getattr(cli, name)
"""
    subprocess.run([sys.executable, "-c", code], check=True)
