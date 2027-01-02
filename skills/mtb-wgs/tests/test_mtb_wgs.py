import hashlib, os, sys
import pytest
from inline_snapshot import snapshot
from clawbio.common import demo_runner
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import mtb_wgs as m

def test_demo_is_preXDR_via_minor_fq_variant(tmp_path):
    cat = m.main(["--demo", "--output", str(tmp_path)])
    assert cat.startswith("pre-XDR")
    assert "Heteroresistance" in (tmp_path / "report.md").read_text()

def test_demo_writes_reproducibility_bundle(tmp_path):
    m.main(["--demo", "--output", str(tmp_path)])
    repro = tmp_path / "reproducibility"
    for name in ("commands.sh", "environment.yml", "checksums.sha256"):
        assert (repro / name).is_file(), f"missing reproducibility/{name}"
    checksum_lines = [
        line.split("  ", 1)
        for line in (repro / "checksums.sha256").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    recorded = {rel: digest for digest, rel in checksum_lines}
    assert {"report.md", "result.json", "report.html"} <= set(recorded)
    for rel, digest in recorded.items():
        actual = hashlib.sha256((tmp_path / rel).read_bytes()).hexdigest()
        assert actual == digest

def test_classification():
    v = lambda d: {"drug": d, "gene": "x", "change": "y", "freq": 1.0, "depth": 50, "confidence": ""}
    assert m.classify([v("rifampicin"), v("isoniazid"), v("levofloxacin")])[0].startswith("pre-XDR")
    assert m.classify([v("rifampicin"), v("isoniazid"), v("levofloxacin"), v("bedaquiline")])[0].startswith("XDR")
    assert m.classify([])[0] == "No known resistance variant detected"
    low = dict(v("rifampicin"), depth=4)
    assert m.classify([low])[0] == "No known resistance variant detected"


def test_parse_tbprofiler_null_fields_and_utf8_report(tmp_path):
    import json
    tbp = tmp_path / "sample.results.json"
    tbp.write_text(
        json.dumps({
            "main_lineage": "lineage4",
            "sub_lineage": "lineage4.1.2.1 \u2014 Euro-American",
            "dr_variants": [
                {
                    "gene_name": None,
                    "gene": "rpoB",
                    "change": "p.Ser450Leu",
                    "freq": None,
                    "depth": None,
                    "drugs": [{"drug": "rifampicin", "confidence": "Assoc w R"}],
                }
            ],
            "qc": {"target_median_depth": 45, "percent_reads_mapped": 98.2},
        }),
        encoding="utf-8",
    )
    out = tmp_path / "out"
    cat = m.main(["--input", str(tbp), "--sample", "S1", "--output", str(out)])
    assert cat.startswith("RR-TB")
    assert (out / "report.md").is_file()
    assert (out / "report.html").is_file()
    assert (out / "result.json").is_file()
    assert (out / "reproducibility" / "checksums.sha256").is_file()


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("mtb-wgs", tmp_path) == snapshot({'report.html': """\
<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>M. tuberculosis WGS report - demo_isolate</title>
<style>
:root{--bg:#f6f7f9;--card:#fff;--ink:#14202b;--muted:#5b6b7a;--line:#e3e8ee;--accent:#0b6e75;
--ok:#1f7a4d;--okbg:#e6f4ec;--warn:#9a6700;--warnbg:#fff4d6;--bad:#b42318;--badbg:#fde8e6;
--crit:#fff;--critbg:#8f1d14;--mono:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace}
@media (prefers-color-scheme:dark){:root{--bg:#0e1419;--card:#161e26;--ink:#e8eef3;--muted:#98a7b5;
--line:#26323d;--accent:#4cc3cb;--ok:#6fd3a0;--okbg:#14301f;--warn:#f2c94c;--warnbg:#3a2f0b;
--bad:#ff8a7e;--badbg:#3a1613;--crit:#fff;--critbg:#a02218}}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:15px/1.55 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
.wrap{max-width:1000px;margin:0 auto;padding:28px 18px 60px}
header{display:flex;flex-wrap:wrap;gap:16px;justify-content:space-between;align-items:flex-end;margin-bottom:18px}
h1{font-size:22px;margin:0 0 2px} .sub{color:var(--muted);font-size:13px}
h2{font-size:16px;margin:0 0 12px} h3{font-size:12px;letter-spacing:.06em;text-transform:uppercase;color:var(--muted);margin:14px 0 6px}
section,.hero{background:var(--card);border:1px solid var(--line);border-radius:14px;padding:18px 20px;margin-bottom:16px}
.hero{display:flex;flex-wrap:wrap;gap:18px;align-items:center;border-left:8px solid var(--ok)}
.hero.warn{border-left-color:var(--warn)} .hero.bad{border-left-color:var(--bad)} .hero.crit{border-left-color:var(--critbg)}
.badge{display:inline-block;padding:6px 14px;border-radius:999px;font-weight:700;font-size:17px;background:var(--okbg);color:var(--ok)}
.warn .badge{background:var(--warnbg);color:var(--warn)} .bad .badge{background:var(--badbg);color:var(--bad)}
.crit .badge{background:var(--critbg);color:var(--crit)}
.stats{display:flex;gap:10px;flex-wrap:wrap;margin-left:auto}
.stat{min-width:92px;padding:8px 12px;border:1px solid var(--line);border-radius:10px;text-align:center}
.stat b{display:block;font-size:20px} .stat span{font-size:11px;color:var(--muted);text-transform:uppercase;letter-spacing:.05em}
.scroll{overflow-x:auto} table{border-collapse:collapse;width:100%;font-size:14px}
th{text-align:left;font-size:12px;color:var(--muted);text-transform:uppercase;letter-spacing:.04em}
th,td{padding:9px 10px;border-bottom:1px solid var(--line);vertical-align:middle}
.mono{font-family:var(--mono)} .num{white-space:nowrap} .cap{text-transform:capitalize}
.bar{display:inline-block;vertical-align:middle;margin-left:8px;width:70px;height:7px;border-radius:4px;background:var(--line);overflow:hidden}
.bar i{display:block;height:100%;background:var(--accent)}
.pill{display:inline-block;margin-left:6px;padding:1px 8px;border-radius:999px;font-size:11px;font-weight:600}
.amber{background:var(--warnbg);color:var(--warn)} .grey{background:var(--line);color:var(--muted)}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(190px,1fr));gap:8px}
.cell{border:1px solid var(--line);border-radius:10px;padding:9px 11px;display:flex;flex-direction:column;gap:1px}
.cell span{font-size:13px} .cell small{color:var(--muted);font-size:11.5px;min-height:15px}
.cell.hit{background:var(--badbg);border-color:transparent} .cell.hit span{color:var(--bad);font-weight:600}
.cell.none span{color:var(--muted)}
ul.flags{list-style:none;padding:0;margin:0;display:grid;gap:8px}
.flag{padding:9px 12px;border-radius:10px;border:1px solid var(--line);font-size:14px}
.flag.amber{background:var(--warnbg);border-color:transparent} .flag.red{background:var(--badbg);border-color:transparent}
.kvs{display:grid;grid-template-columns:repeat(auto-fill,minmax(210px,1fr));gap:8px}
.kv{display:flex;justify-content:space-between;gap:10px;border:1px solid var(--line);border-radius:10px;padding:8px 11px;font-size:13px}
.kv span{color:var(--muted);text-transform:capitalize}
pre{background:var(--bg);border:1px solid var(--line);border-radius:10px;padding:12px;overflow:auto;font:12.5px/1.5 var(--mono);margin:0}
.muted{color:var(--muted)} .disc{border-left:4px solid var(--warn);font-size:13.5px}
footer{color:var(--muted);font-size:12px;text-align:center;margin-top:20px}
@media print{body{background:#fff}section,.hero{break-inside:avoid;box-shadow:none}}
</style></head><body><div class="wrap">
<header><div><h1>M. tuberculosis WGS report</h1>
<div class="sub">Sample <b>demo_isolate</b> &middot; generated <TIMESTAMP> UTC &middot; source result.json</div></div>
<div class="sub">mtb-wgs skill &middot; ClawBio hackathon prototype</div></header>

<div class="hero crit">
  <div><div class="sub">Resistance category (WHO 2021 definitions)</div>
  <span class="badge">pre-XDR-TB (WHO 2021)</span>
  <div class="muted" style="margin-top:8px;max-width:520px">MDR/RR plus a fluoroquinolone resistance variant (WHO 2021).</div></div>
  <div class="stats">
    <div class="stat"><b>3</b><span>variants</span></div>
    <div class="stat"><b>3</b><span>drugs</span></div>
    <div class="stat"><b>1</b><span>mixed AF</span></div>
  </div>
</div>

<section><h2>Lineage</h2><div class="kvs"><div class="kv"><span>Lineage</span><b>not determined (use TB-Profiler)</b></div></div></section>



<section><h2>Resistance-associated variants</h2><div class='scroll'><table><thead><tr><th>Drug</th><th>Gene</th><th>Change</th><th>Allele fraction</th><th>Depth</th><th>Catalogue confidence</th></tr></thead><tbody><tr><td class='cap'>isoniazid</td><td><b>katG</b></td><td class='mono'>p.Ser315Thr</td><td class='num'>0.98<div class="bar" role="img" aria-label="allele fraction 0.98"><i style="width:98%"></i></div></td><td class='num'>102</td><td>demo-table (verify vs catalogue) </td></tr>
<tr><td class='cap'>levofloxacin</td><td><b>gyrA</b></td><td class='mono'>p.Asp94Gly</td><td class='num'>0.15<div class="bar" role="img" aria-label="allele fraction 0.15"><i style="width:15%"></i></div></td><td class='num'>64</td><td>demo-table (verify vs catalogue) <span class="pill amber">mixed / hetero</span></td></tr>
<tr><td class='cap'>rifampicin</td><td><b>rpoB</b></td><td class='mono'>p.Ser450Leu</td><td class='num'>1.00<div class="bar" role="img" aria-label="allele fraction 1.00"><i style="width:100%"></i></div></td><td class='num'>88</td><td>demo-table (verify vs catalogue) </td></tr></tbody></table></div>
<p class="muted" style="font-size:12.5px;margin:10px 0 0">Allele fraction (AF) = fraction of reads carrying the variant.
AF between 0.10 and 0.90 may indicate a mixed population (heteroresistance); such drugs must not be reported as susceptible.
Variants of uncertain significance are not counted toward the category.</p></section>

<section><h2>Per-drug overview</h2><h3>First-line</h3><div class='grid'>
<div class='cell hit'><b class='cap'>rifampicin</b><span>Variant detected</span><small>rpoB</small></div>
<div class='cell hit'><b class='cap'>isoniazid</b><span>Variant detected</span><small>katG</small></div>
<div class='cell none'><b class='cap'>ethambutol</b><span>No known variant detected</span><small>phenotypic DST advised</small></div>
<div class='cell none'><b class='cap'>pyrazinamide</b><span>No known variant detected</span><small>phenotypic DST advised</small></div>
</div>
<h3>Fluoroquinolones</h3><div class='grid'>
<div class='cell hit'><b class='cap'>levofloxacin</b><span>Variant detected</span><small>gyrA</small></div>
<div class='cell none'><b class='cap'>moxifloxacin</b><span>No known variant detected</span><small></small></div>
<div class='cell none'><b class='cap'>ofloxacin</b><span>No known variant detected</span><small></small></div>
</div>
<h3>Injectables</h3><div class='grid'>
<div class='cell none'><b class='cap'>amikacin</b><span>No known variant detected</span><small></small></div>
<div class='cell none'><b class='cap'>kanamycin</b><span>No known variant detected</span><small></small></div>
<div class='cell none'><b class='cap'>capreomycin</b><span>No known variant detected</span><small></small></div>
<div class='cell none'><b class='cap'>streptomycin</b><span>No known variant detected</span><small></small></div>
</div>
<h3>Group A/B &amp; newer</h3><div class='grid'>
<div class='cell none'><b class='cap'>bedaquiline</b><span>No known variant detected</span><small>phenotypic DST advised</small></div>
<div class='cell none'><b class='cap'>linezolid</b><span>No known variant detected</span><small>phenotypic DST advised</small></div>
<div class='cell none'><b class='cap'>clofazimine</b><span>No known variant detected</span><small>phenotypic DST advised</small></div>
<div class='cell none'><b class='cap'>delamanid</b><span>No known variant detected</span><small></small></div>
<div class='cell none'><b class='cap'>pretomanid</b><span>No known variant detected</span><small></small></div>
</div>
<h3>Other second-line</h3><div class='grid'>
<div class='cell none'><b class='cap'>ethionamide</b><span>No known variant detected</span><small>phenotypic DST advised</small></div>
<div class='cell none'><b class='cap'>cycloserine</b><span>No known variant detected</span><small>phenotypic DST advised</small></div>
<div class='cell none'><b class='cap'>para-aminosalicylic acid</b><span>No known variant detected</span><small></small></div>
</div>
<p class="muted" style="font-size:12.5px;margin:10px 0 0">&ldquo;No known variant detected&rdquo; is not the same as susceptible. Drugs marked
&ldquo;phenotypic DST advised&rdquo; have poor genotype&ndash;phenotype correlation.</p></section>

<section><h2>Flags</h2><ul class="flags"><li class='flag amber'>Heteroresistance / mixed population: gyrA p.Asp94Gly at AF 0.15 (levofloxacin). Do not report this drug as susceptible; confirm phenotypically.</li>
<li class='flag amber'>rpoB variant present: confirm borderline mutations (L430P, D435Y, H445N/L, I491F) phenotypically.</li></ul></section>

<section><h2>Reproducibility</h2><pre>#!/usr/bin/env bash
# Reproduce mtb-wgs analysis
set -euo pipefail
SCRIPT_DIR=&quot;$(cd &quot;$(dirname &quot;${BASH_SOURCE[0]}&quot;)&quot; &amp;&amp; pwd)&quot;
OUTPUT_DIR=&quot;$(dirname &quot;$SCRIPT_DIR&quot;)&quot;
if [ -z &quot;${CLAWBIO_ROOT:-}&quot; ]; then
  for _start in &quot;$SCRIPT_DIR&quot; &quot;$PWD&quot;; do
    _dir=&quot;$_start&quot;
    while [ &quot;$_dir&quot; != &quot;/&quot; ] &amp;&amp; [ ! -d &quot;$_dir/skills&quot; ]; do _dir=&quot;$(dirname &quot;$_dir&quot;)&quot;; done
    if [ -d &quot;$_dir/skills&quot; ]; then CLAWBIO_ROOT=&quot;$_dir&quot;; break; fi
  done
fi
CLAWBIO_ROOT=&quot;${CLAWBIO_ROOT:-}&quot;
if [ ! -d &quot;$CLAWBIO_ROOT/skills&quot; ]; then
  echo &quot;Cannot find the ClawBio checkout (CLAWBIO_ROOT=${CLAWBIO_ROOT:-unset}).&quot; &gt;&amp;2
  echo &quot;Run this from inside a ClawBio clone, or set CLAWBIO_ROOT=/path/to/ClawBio.&quot; &gt;&amp;2
  exit 1
fi

&quot;${PYTHON:-python3}&quot; &quot;$CLAWBIO_ROOT/skills\\mtb-wgs\\mtb_wgs.py&quot; \\
  --demo \\
  --output \\
  &quot;$OUTPUT_DIR&quot;</pre></section>

<section class="disc"><b>Disclaimer.</b> ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions. Research-use interpretation. Not a clinical diagnostic. Treatment decisions require phenotypic DST, clinician review and the current WHO catalogue/guidelines.</section>
<footer>Self-contained report &middot; no sample data left this machine when produced locally.</footer>
</div></body></html>\
""", 'report.md': """\
# M. tuberculosis WGS report: demo_isolate

Generated: <TIMESTAMP> UTC  \n\
Source: vcf  \n\
Lineage: not determined (use TB-Profiler)

## Resistance category
**pre-XDR-TB (WHO 2021)**

## Resistance-associated variants
| Drug | Gene | Change | AF | Depth | Confidence |
|---|---|---|---|---|---|
| isoniazid | katG | p.Ser315Thr | 0.98 | 102 | demo-table (verify vs catalogue) |
| levofloxacin | gyrA | p.Asp94Gly | 0.15 | 64 | demo-table (verify vs catalogue) |
| rifampicin | rpoB | p.Ser450Leu | 1.00 | 88 | demo-table (verify vs catalogue) |

## Drugs with poor genotype-phenotype correlation (phenotypic DST advised)
bedaquiline, clofazimine, cycloserine, ethambutol, ethionamide, linezolid, pyrazinamide

## Flags
- Heteroresistance / mixed population: gyrA p.Asp94Gly at AF 0.15 (levofloxacin). Do not report this drug as susceptible; confirm phenotypically.
- rpoB variant present: confirm borderline mutations (L430P, D435Y, H445N/L, I491F) phenotypically.

## Disclaimer
ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions. Research-use interpretation. Not a clinical diagnostic. Treatment decisions require phenotypic DST, clinician review and the current WHO catalogue/guidelines.
""", 'result.json': """\
{
  "sample": "demo_isolate",
  "category": "pre-XDR-TB (WHO 2021)",
  "lineage": "not determined (use TB-Profiler)",
  "resistance": {
    "rifampicin": [
      {
        "gene": "rpoB",
        "change": "p.Ser450Leu",
        "drug": "rifampicin",
        "freq": 1.0,
        "depth": 88,
        "confidence": "demo-table (verify vs catalogue)"
      }
    ],
    "isoniazid": [
      {
        "gene": "katG",
        "change": "p.Ser315Thr",
        "drug": "isoniazid",
        "freq": 0.98,
        "depth": 102,
        "confidence": "demo-table (verify vs catalogue)"
      }
    ],
    "levofloxacin": [
      {
        "gene": "gyrA",
        "change": "p.Asp94Gly",
        "drug": "levofloxacin",
        "freq": 0.15,
        "depth": 64,
        "confidence": "demo-table (verify vs catalogue)"
      }
    ]
  },
  "flags": [
    "Heteroresistance / mixed population: gyrA p.Asp94Gly at AF 0.15 (levofloxacin). Do not report this drug as susceptible; confirm phenotypically.",
    "rpoB variant present: confirm borderline mutations (L430P, D435Y, H445N/L, I491F) phenotypically."
  ],
  "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions. Research-use interpretation. Not a clinical diagnostic. Treatment decisions require phenotypic DST, clinician review and the current WHO catalogue/guidelines."
}\
"""})
