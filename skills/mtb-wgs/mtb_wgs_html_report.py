#!/usr/bin/env python3
"""Render an mtb-wgs result.json (optionally + a TB-Profiler results.json) as ONE
self-contained HTML file (no internet, no external fonts/scripts; light + dark; prints cleanly).

Usage:
  python make_html_report.py --result out/result.json
  python make_html_report.py --result out/result.json --tbprofiler out/results/S1.results.json --out out/report.html

Wording follows the skill rules: absence of a known variant is NEVER shown as "susceptible".
"""
import argparse
import datetime
import html
import json
import os

DISCLAIMER_DEFAULT = ("Research-use interpretation. Not a clinical diagnostic. Treatment decisions require "
                      "phenotypic DST, clinician review and the current WHO catalogue/guidelines.")

# (group title, [drugs]) - display order only.
DRUG_GROUPS = [
    ("First-line", ["rifampicin", "isoniazid", "ethambutol", "pyrazinamide"]),
    ("Fluoroquinolones", ["levofloxacin", "moxifloxacin", "ofloxacin"]),
    ("Injectables", ["amikacin", "kanamycin", "capreomycin", "streptomycin"]),
    ("Group A/B & newer", ["bedaquiline", "linezolid", "clofazimine", "delamanid", "pretomanid"]),
    ("Other second-line", ["ethionamide", "cycloserine", "para-aminosalicylic_acid"]),
]
POOR_CORRELATION = {"pyrazinamide", "ethambutol", "ethionamide", "cycloserine",
                    "bedaquiline", "linezolid", "clofazimine"}

CATEGORY_STYLE = [  # (substring, css class, one-line meaning) - most severe first
    ("pre-XDR", "crit", "MDR/RR plus a fluoroquinolone resistance variant (WHO 2021)."),
    ("XDR-TB", "crit", "Pre-XDR plus bedaquiline and/or linezolid resistance variant (WHO 2021)."),
    ("MDR", "bad", "Rifampicin and isoniazid resistance variants both detected."),
    ("RR-TB", "bad", "Rifampicin resistance variant detected."),
    ("Hr-TB", "warn", "Isoniazid resistance variant detected, rifampicin variant not detected."),
    ("Other resistance", "warn", "Resistance variant detected, but no rifampicin or isoniazid pattern."),
]


def esc(x):
    return html.escape("" if x is None else str(x))


def category_style(cat):
    for key, css, meaning in CATEGORY_STYLE:
        if key.lower() in (cat or "").lower():
            return css, meaning
    return "ok", "No known resistance variant detected. This is not proof of susceptibility."


def fmt_af(v):
    try:
        return f"{float(v):.2f}"
    except (TypeError, ValueError):
        return "NA"


def variant_rows(resistance):
    rows = []
    for drug in sorted(resistance):
        for v in resistance[drug]:
            try:
                af = float(v.get("freq"))
            except (TypeError, ValueError):
                af = None
            depth = v.get("depth")
            hetero = af is not None and 0.10 <= af <= 0.90
            low = isinstance(depth, (int, float)) and depth < 10
            tag = ""
            if hetero:
                tag += '<span class="pill amber">mixed / hetero</span>'
            if low:
                tag += '<span class="pill grey">low depth</span>'
            bar = ""
            if af is not None:
                bar = (f'<div class="bar" role="img" aria-label="allele fraction {af:.2f}">'
                       f'<i style="width:{max(0, min(af, 1)) * 100:.0f}%"></i></div>')
            rows.append(
                f"<tr><td class='cap'>{esc(drug)}</td><td><b>{esc(v.get('gene'))}</b></td>"
                f"<td class='mono'>{esc(v.get('change'))}</td>"
                f"<td class='num'>{fmt_af(af)}{bar}</td>"
                f"<td class='num'>{esc(depth if depth not in (None, '') else 'NA')}</td>"
                f"<td>{esc(v.get('confidence') or 'NA')} {tag}</td></tr>")
    return "\n".join(rows)


def drug_grid(resistance):
    cells = []
    seen = set()
    for title, drugs in DRUG_GROUPS:
        cells.append(f"<h3>{esc(title)}</h3><div class='grid'>")
        for d in drugs:
            seen.add(d)
            hits = resistance.get(d, [])
            note = "phenotypic DST advised" if d in POOR_CORRELATION else ""
            if hits:
                genes = ", ".join(sorted({h.get('gene', '?') for h in hits}))
                cells.append(f"<div class='cell hit'><b class='cap'>{esc(d.replace('_', ' '))}</b>"
                             f"<span>Variant detected</span><small>{esc(genes)}</small></div>")
            else:
                cells.append(f"<div class='cell none'><b class='cap'>{esc(d.replace('_', ' '))}</b>"
                             f"<span>No known variant detected</span><small>{esc(note)}</small></div>")
        cells.append("</div>")
    extra = [d for d in resistance if d not in seen]
    if extra:
        cells.append("<h3>Other</h3><div class='grid'>")
        for d in sorted(extra):
            genes = ", ".join(sorted({h.get('gene', '?') for h in resistance[d]}))
            cells.append(f"<div class='cell hit'><b class='cap'>{esc(d)}</b>"
                         f"<span>Variant detected</span><small>{esc(genes)}</small></div>")
        cells.append("</div>")
    return "\n".join(cells)


def flag_items(flags):
    if not flags:
        return "<li class='flag info'>No flags raised.</li>"
    out = []
    for f in flags:
        low = f.lower()
        css = "amber" if ("hetero" in low or "rpob" in low or "mixed" in low) else \
              "red" if ("fail" in low or "contamin" in low) else "info"
        out.append(f"<li class='flag {css}'>{esc(f)}</li>")
    return "\n".join(out)


def tbp_extras(tbp):
    """Defensive extraction from a TB-Profiler results.json (schema differs between versions)."""
    if not tbp:
        return "", ""
    qc_rows = []
    qc = tbp.get("qc") or {}
    if isinstance(qc, dict):
        for k, v in qc.items():
            if isinstance(v, (int, float, str)) and not isinstance(v, bool):
                val = f"{v:,.2f}" if isinstance(v, float) else str(v)
                qc_rows.append(f"<div class='kv'><span>{esc(k.replace('_', ' '))}</span><b>{esc(val)}</b></div>")
    for k in ("tbprofiler_version", "pipeline_version", "db_version"):
        if tbp.get(k):
            qc_rows.append(f"<div class='kv'><span>{esc(k.replace('_', ' '))}</span><b>{esc(tbp[k])}</b></div>")
    lineage = tbp.get("sub_lineage") or tbp.get("main_lineage") or ""
    qc_html = ("<section><h2>Sequencing / pipeline QC</h2><div class='kvs'>" + "".join(qc_rows) +
               "</div></section>") if qc_rows else ""
    return str(lineage), qc_html


def build_html(result, tbp=None, commands=None, source_name=""):
    sample = result.get("sample", "sample")
    cat = result.get("category", "")
    css, meaning = category_style(cat)
    resistance = result.get("resistance") or {}
    lineage_tbp, qc_html = tbp_extras(tbp)
    lineage = lineage_tbp or result.get("lineage") or "not determined"
    if isinstance(lineage, (dict, list)):
        lineage = json.dumps(lineage)
    n_var = sum(len(v) for v in resistance.values())
    n_drugs = len(resistance)
    hetero = sum(1 for vs in resistance.values() for v in vs
                 if isinstance(v.get("freq"), (int, float)) and 0.10 <= v["freq"] <= 0.90)
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    disclaimer = result.get("disclaimer") or DISCLAIMER_DEFAULT

    if n_var:
        table = ("<div class='scroll'><table><thead><tr><th>Drug</th><th>Gene</th><th>Change</th>"
                 "<th>Allele fraction</th><th>Depth</th><th>Catalogue confidence</th></tr></thead><tbody>"
                 + variant_rows(resistance) + "</tbody></table></div>")
    else:
        table = ("<p class='muted'>No known resistance variant detected. "
                 "This is <b>not</b> proof of susceptibility; phenotypic DST remains the reference.</p>")

    cmd_html = ""
    if commands:
        cmd_html = f"<section><h2>Reproducibility</h2><pre>{esc(commands)}</pre></section>"

    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>M. tuberculosis WGS report - {esc(sample)}</title>
<style>
:root{{--bg:#f6f7f9;--card:#fff;--ink:#14202b;--muted:#5b6b7a;--line:#e3e8ee;--accent:#0b6e75;
--ok:#1f7a4d;--okbg:#e6f4ec;--warn:#9a6700;--warnbg:#fff4d6;--bad:#b42318;--badbg:#fde8e6;
--crit:#fff;--critbg:#8f1d14;--mono:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace}}
@media (prefers-color-scheme:dark){{:root{{--bg:#0e1419;--card:#161e26;--ink:#e8eef3;--muted:#98a7b5;
--line:#26323d;--accent:#4cc3cb;--ok:#6fd3a0;--okbg:#14301f;--warn:#f2c94c;--warnbg:#3a2f0b;
--bad:#ff8a7e;--badbg:#3a1613;--crit:#fff;--critbg:#a02218}}}}
*{{box-sizing:border-box}}
body{{margin:0;background:var(--bg);color:var(--ink);font:15px/1.55 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}}
.wrap{{max-width:1000px;margin:0 auto;padding:28px 18px 60px}}
header{{display:flex;flex-wrap:wrap;gap:16px;justify-content:space-between;align-items:flex-end;margin-bottom:18px}}
h1{{font-size:22px;margin:0 0 2px}} .sub{{color:var(--muted);font-size:13px}}
h2{{font-size:16px;margin:0 0 12px}} h3{{font-size:12px;letter-spacing:.06em;text-transform:uppercase;color:var(--muted);margin:14px 0 6px}}
section,.hero{{background:var(--card);border:1px solid var(--line);border-radius:14px;padding:18px 20px;margin-bottom:16px}}
.hero{{display:flex;flex-wrap:wrap;gap:18px;align-items:center;border-left:8px solid var(--ok)}}
.hero.warn{{border-left-color:var(--warn)}} .hero.bad{{border-left-color:var(--bad)}} .hero.crit{{border-left-color:var(--critbg)}}
.badge{{display:inline-block;padding:6px 14px;border-radius:999px;font-weight:700;font-size:17px;background:var(--okbg);color:var(--ok)}}
.warn .badge{{background:var(--warnbg);color:var(--warn)}} .bad .badge{{background:var(--badbg);color:var(--bad)}}
.crit .badge{{background:var(--critbg);color:var(--crit)}}
.stats{{display:flex;gap:10px;flex-wrap:wrap;margin-left:auto}}
.stat{{min-width:92px;padding:8px 12px;border:1px solid var(--line);border-radius:10px;text-align:center}}
.stat b{{display:block;font-size:20px}} .stat span{{font-size:11px;color:var(--muted);text-transform:uppercase;letter-spacing:.05em}}
.scroll{{overflow-x:auto}} table{{border-collapse:collapse;width:100%;font-size:14px}}
th{{text-align:left;font-size:12px;color:var(--muted);text-transform:uppercase;letter-spacing:.04em}}
th,td{{padding:9px 10px;border-bottom:1px solid var(--line);vertical-align:middle}}
.mono{{font-family:var(--mono)}} .num{{white-space:nowrap}} .cap{{text-transform:capitalize}}
.bar{{display:inline-block;vertical-align:middle;margin-left:8px;width:70px;height:7px;border-radius:4px;background:var(--line);overflow:hidden}}
.bar i{{display:block;height:100%;background:var(--accent)}}
.pill{{display:inline-block;margin-left:6px;padding:1px 8px;border-radius:999px;font-size:11px;font-weight:600}}
.amber{{background:var(--warnbg);color:var(--warn)}} .grey{{background:var(--line);color:var(--muted)}}
.grid{{display:grid;grid-template-columns:repeat(auto-fill,minmax(190px,1fr));gap:8px}}
.cell{{border:1px solid var(--line);border-radius:10px;padding:9px 11px;display:flex;flex-direction:column;gap:1px}}
.cell span{{font-size:13px}} .cell small{{color:var(--muted);font-size:11.5px;min-height:15px}}
.cell.hit{{background:var(--badbg);border-color:transparent}} .cell.hit span{{color:var(--bad);font-weight:600}}
.cell.none span{{color:var(--muted)}}
ul.flags{{list-style:none;padding:0;margin:0;display:grid;gap:8px}}
.flag{{padding:9px 12px;border-radius:10px;border:1px solid var(--line);font-size:14px}}
.flag.amber{{background:var(--warnbg);border-color:transparent}} .flag.red{{background:var(--badbg);border-color:transparent}}
.kvs{{display:grid;grid-template-columns:repeat(auto-fill,minmax(210px,1fr));gap:8px}}
.kv{{display:flex;justify-content:space-between;gap:10px;border:1px solid var(--line);border-radius:10px;padding:8px 11px;font-size:13px}}
.kv span{{color:var(--muted);text-transform:capitalize}}
pre{{background:var(--bg);border:1px solid var(--line);border-radius:10px;padding:12px;overflow:auto;font:12.5px/1.5 var(--mono);margin:0}}
.muted{{color:var(--muted)}} .disc{{border-left:4px solid var(--warn);font-size:13.5px}}
footer{{color:var(--muted);font-size:12px;text-align:center;margin-top:20px}}
@media print{{body{{background:#fff}}section,.hero{{break-inside:avoid;box-shadow:none}}}}
</style></head><body><div class="wrap">
<header><div><h1>M. tuberculosis WGS report</h1>
<div class="sub">Sample <b>{esc(sample)}</b> &middot; generated {esc(now)}{(' &middot; source ' + esc(source_name)) if source_name else ''}</div></div>
<div class="sub">mtb-wgs skill &middot; ClawBio hackathon prototype</div></header>

<div class="hero {css}">
  <div><div class="sub">Resistance category (WHO 2021 definitions)</div>
  <span class="badge">{esc(cat) or 'Not classified'}</span>
  <div class="muted" style="margin-top:8px;max-width:520px">{esc(meaning)}</div></div>
  <div class="stats">
    <div class="stat"><b>{n_var}</b><span>variants</span></div>
    <div class="stat"><b>{n_drugs}</b><span>drugs</span></div>
    <div class="stat"><b>{hetero}</b><span>mixed AF</span></div>
  </div>
</div>

<section><h2>Lineage</h2><div class="kvs"><div class="kv"><span>Lineage</span><b>{esc(lineage)}</b></div></div></section>

{qc_html}

<section><h2>Resistance-associated variants</h2>{table}
<p class="muted" style="font-size:12.5px;margin:10px 0 0">Allele fraction (AF) = fraction of reads carrying the variant.
AF between 0.10 and 0.90 may indicate a mixed population (heteroresistance); such drugs must not be reported as susceptible.
Variants of uncertain significance are not counted toward the category.</p></section>

<section><h2>Per-drug overview</h2>{drug_grid(resistance)}
<p class="muted" style="font-size:12.5px;margin:10px 0 0">&ldquo;No known variant detected&rdquo; is not the same as susceptible. Drugs marked
&ldquo;phenotypic DST advised&rdquo; have poor genotype&ndash;phenotype correlation.</p></section>

<section><h2>Flags</h2><ul class="flags">{flag_items(result.get('flags'))}</ul></section>

{cmd_html}

<section class="disc"><b>Disclaimer.</b> {esc(disclaimer)}</section>
<footer>Self-contained report &middot; no sample data left this machine when produced locally.</footer>
</div></body></html>"""


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--result", required=True, help="result.json written by mtb_wgs.py")
    ap.add_argument("--tbprofiler", help="optional TB-Profiler *.results.json for extra QC/lineage")
    ap.add_argument("--out", help="output .html (default: report.html next to result.json)")
    a = ap.parse_args(argv)
    with open(a.result, encoding="utf-8") as fh:
        result = json.load(fh)
    tbp = None
    if a.tbprofiler and os.path.exists(a.tbprofiler):
        with open(a.tbprofiler, encoding="utf-8") as fh:
            tbp = json.load(fh)
    cmds = None
    out_dir = os.path.dirname(os.path.abspath(a.result))
    for cpath in (os.path.join(out_dir, "reproducibility", "commands.sh"), os.path.join(out_dir, "commands.sh")):
        if os.path.exists(cpath):
            with open(cpath, encoding="utf-8") as fh:
                cmds = fh.read().strip()
            break
    out = a.out or os.path.join(os.path.dirname(os.path.abspath(a.result)), "report.html")
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(build_html(result, tbp, cmds, os.path.basename(a.result)))
    print("HTML report:", out)
    return out


if __name__ == "__main__":
    main()
