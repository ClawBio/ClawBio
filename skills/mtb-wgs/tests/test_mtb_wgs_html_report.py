import subprocess
import sys
from pathlib import Path

SKILL = Path(__file__).resolve().parents[1]


def _run_demo(tmp_path):
    out = tmp_path / "out"
    r = subprocess.run(
        [sys.executable, str(SKILL / "mtb_wgs.py"), "--demo", "--output", str(out)],
        capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    return out


def test_demo_writes_html_report(tmp_path):
    out = _run_demo(tmp_path)
    assert (out / "report.html").exists()


def test_report_has_clawbio_disclaimer(tmp_path):
    out = _run_demo(tmp_path)
    text = (out / "report.md").read_text(encoding="utf-8")
    assert "not a medical device" in text


def test_mixed_population_is_never_called_susceptible(tmp_path):
    out = _run_demo(tmp_path)
    text = (out / "report.md").read_text(encoding="utf-8")
    assert "Do not report this drug as susceptible" in text
