import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import mtb_wgs as m

def test_demo_is_preXDR_via_minor_fq_variant(tmp_path):
    cat = m.main(["--demo", "--output", str(tmp_path)])
    assert cat.startswith("pre-XDR")
    assert "Heteroresistance" in (tmp_path / "report.md").read_text()

def test_classification():
    v = lambda d: {"drug": d, "gene": "x", "change": "y", "freq": 1.0, "depth": 50, "confidence": ""}
    assert m.classify([v("rifampicin"), v("isoniazid"), v("levofloxacin")])[0].startswith("pre-XDR")
    assert m.classify([v("rifampicin"), v("isoniazid"), v("levofloxacin"), v("bedaquiline")])[0].startswith("XDR")
    assert m.classify([])[0] == "No known resistance variant detected"
    low = dict(v("rifampicin"), depth=4)
    assert m.classify([low])[0] == "No known resistance variant detected"
