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


def test_run_mtb_demo_writes_valid_bundle(tmp_path):
    import hashlib
    out = tmp_path / "run_mtb_out"
    r = subprocess.run([sys.executable, str(SKILL / "run_mtb.py"), "--demo", "--output", str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    for rel in ("report.md", "report.html", "result.json",
                "reproducibility/commands.sh", "reproducibility/environment.yml", "reproducibility/checksums.sha256"):
        assert (out / rel).is_file(), f"missing {rel}"
    for line in (out / "reproducibility/checksums.sha256").read_text(encoding="utf-8").splitlines():
        if line.strip():
            digest, rel = line.split("  ", 1)
            assert hashlib.sha256((out / rel).read_bytes()).hexdigest() == digest


def test_run_mtb_and_mtb_wgs_work_without_pyyaml(tmp_path):
    """Conda/tb-profiler environments often lack PyYAML; stdlib-only routes must still run."""
    out = tmp_path / "no_yaml_out"
    code = (
        "import runpy, sys; "
        "script_path, out_dir = sys.argv[1], sys.argv[2]; "
        "sys.modules['yaml'] = None; "
        "sys.argv = [script_path, '--demo', '--output', out_dir]; "
        "runpy.run_path(script_path, run_name='__main__')"
    )
    for script in ("mtb_wgs.py", "run_mtb.py"):
        r = subprocess.run(
            [sys.executable, "-c", code, str(SKILL / script), str(out / script)],
            capture_output=True,
            text=True,
        )
        assert r.returncode == 0, f"{script} failed without yaml:\n{r.stderr}"
        assert (out / script / "reproducibility" / "checksums.sha256").is_file()
