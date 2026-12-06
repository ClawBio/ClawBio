import importlib.util
import subprocess
import sys
from pathlib import Path

SKILL = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("mtb_wgs", SKILL / "mtb_wgs.py")
mtb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mtb)


def _v(drug, depth=50):
    return {"gene": "g", "change": "c", "drug": drug, "freq": 1.0, "depth": depth, "confidence": ""}


def _demo(tmp_path):
    out = tmp_path / "out"
    r = subprocess.run([sys.executable, str(SKILL / "mtb_wgs.py"), "--demo", "--output", str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return out


def test_demo_writes_html_and_clawbio_disclaimer(tmp_path):
    out = _demo(tmp_path)
    assert (out / "report.html").exists()
    assert "not a medical device" in (out / "report.md").read_text(encoding="utf-8")


def test_mixed_population_never_called_susceptible(tmp_path):
    text = (_demo(tmp_path) / "report.md").read_text(encoding="utf-8")
    assert "Do not report this drug as susceptible" in text


def test_rr_plus_fq_plus_bedaquiline_is_xdr():
    cat, _ = mtb.classify([_v("rifampicin"), _v("levofloxacin"), _v("bedaquiline")])
    assert cat.startswith("XDR-TB")  # WHO 2021: MDR/RR + fluoroquinolone + Group A drug


def test_low_depth_is_inconclusive_not_counted():
    low = _v("rifampicin", depth=4)
    cat, res = mtb.classify([low])
    assert res == {} and cat == "No known resistance variant detected"
    assert any("Inconclusive" in f for f in mtb.flags([low], {}))
