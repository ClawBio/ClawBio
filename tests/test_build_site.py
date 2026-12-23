import importlib.util
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("build_site", ROOT / "scripts" / "build_site.py")
build_site = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(build_site)


def test_github_failure_keeps_local_facts(capsys):
    def broken():
        raise subprocess.CalledProcessError(1, ["gh"])

    facts = build_site.site_facts(github=broken)
    assert {"skills", "demo", "cli", "tests"} <= facts.keys()
    assert "stars" not in facts
    assert "GitHub lookup failed" in capsys.readouterr().err


def test_count_tests_counts_test_functions(tmp_path):
    subprocess.run(["git", "init", "-q"], cwd=tmp_path, check=True)
    (tmp_path / "test_a.py").write_text("def test_one():\n    pass\n\n    def test_nested():\n        pass\n")
    (tmp_path / "helper.py").write_text("def helper():\n    pass\n")
    subprocess.run(["git", "add", "."], cwd=tmp_path, check=True)
    assert build_site.count_tests(tmp_path) == 2
