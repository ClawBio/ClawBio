"""Reports must describe the thresholds used by the public pipeline."""
import importlib.util
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.skipif(importlib.util.find_spec("statsmodels") is None,
                              reason="needs affinity-proteomics extra")
SKILL = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL))
from affinity_proteomics import run_pipeline


def test_report_uses_requested_thresholds(tmp_path):
    run_pipeline(
        "olink", SKILL / "example_data/olink_demo_npx.csv",
        SKILL / "example_data/olink_demo_meta.csv", "Group", ("Case", "Control"),
        tmp_path, fdr=.01, fc=100, demo=True,
    )
    report = (tmp_path / "report.md").read_text()
    assert "FDR <= 0.01 and |log2FC| >= 100" in report
    assert "FDR < 0.05 and |log2FC| >= 0.25" not in report
