"""Execute the saved command to check that custom demo settings survive replay."""
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

pytestmark = pytest.mark.skipif(importlib.util.find_spec("statsmodels") is None,
                              reason="needs affinity-proteomics extra")
REPO = Path(__file__).resolve().parents[3]
SCRIPT = REPO / "skills/affinity-proteomics/affinity_proteomics.py"


@pytest.mark.slow
def test_demo_replay_preserves_custom_options_and_results(tmp_path):
    output = tmp_path / "demo with spaces"
    command = [sys.executable, str(SCRIPT), "--demo", "--platform", "olink",
               "--fdr", ".01", "--fc", "100", "--top-n", "3", "--test", "wilcoxon",
               "--output", str(output)]
    subprocess.run(command, cwd=REPO, check=True, capture_output=True, text=True)
    before = (output / "tables/diff_abundance.tsv").read_bytes()
    assert json.loads((output / "result.json").read_text())["significant_proteins"] == 0
    # Use the current locked interpreter for the saved script's `python` command.
    env = dict(os.environ, PATH=str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"])
    subprocess.run(["bash", str(output / "reproducibility/commands.sh")],
                   cwd=REPO, env=env, check=True, capture_output=True, text=True)
    assert (output / "tables/diff_abundance.tsv").read_bytes() == before
    saved = (output / "reproducibility/commands.sh").read_text()
    for option in ("--fdr 0.01", "--fc 100.0", "--top-n 3", "--test wilcoxon"):
        assert option in saved
