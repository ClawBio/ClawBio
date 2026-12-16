#!/usr/bin/env python3
"""IEI Navigator form: a doctor ticks signs and types the blood count in a browser page.

    python3 iei_app.py                 # opens http://127.0.0.1:8765 in the browser
    python3 iei_app.py --port 9000 --output my_runs --no-browser

Runs on this computer only (it listens on 127.0.0.1), with the Python standard library. Nothing is sent
anywhere. Each submission is saved as an ordinary run folder (patient.yaml, labs.csv, reports, checksums),
the same files the command line produces, so every result can be rerun and checked.
"""
from __future__ import annotations

import argparse
import email.parser
import email.policy
import html
import re
import sys
import threading
import webbrowser
from datetime import datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Dict, List, Optional, Tuple
from urllib.parse import parse_qs, urlparse

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import iei_navigator as nav  # noqa: E402

# Signs grouped the way a clinician reads a history. Every feature in data/features.csv is in exactly one group
# (checked by the tests).
# Form layout: these groups fill the left column, the others the right.
LEFT_GROUPS = {"Infections", "Fever, inflammation, autoimmunity and blood"}

GROUPS: List[Tuple[str, List[str]]] = [
    ("Infections", ["recurrent_otitis", "recurrent_sinusitis", "recurrent_pneumonia", "antibiotics_no_effect",
                    "iv_antibiotics", "deep_seated_infections", "deep_abscesses", "persistent_thrush",
                    "chronic_mucocutaneous_candidiasis", "invasive_fungal", "invasive_pyogenic_low_crp",
                    "neisserial_infection", "mycobacterial_infection", "bcg_complication", "severe_viral_infection",
                    "hsv_encephalitis", "severe_ebv", "extensive_warts"]),
    ("Growth, gut and family", ["failure_to_thrive", "chronic_diarrhoea", "infantile_colitis", "ipex_picture",
                                "family_history_pid", "sibling_infant_death"]),
    ("Birth, skin, hair and body", ["delayed_cord_separation", "eczema_low_platelets",
                                    "congenital_heart_hypocalcaemia", "partial_albinism", "asplenia",
                                    "candidiasis_endocrine", "fanconi_features", "dkc_features"]),
    ("Fever, inflammation, autoimmunity and blood", ["hlh_features", "periodic_fever", "neonatal_rash_fever",
                                                     "early_stroke_vasculitis", "chilblains_neuro",
                                                     "lymphoproliferation_cytopenias", "childhood_lupus",
                                                     "angioedema_no_hives", "atypical_hus", "pancytopenia"]),
]

# (test code, label, units offered; the first is the default)
LAB_FIELDS = [
    ("ALC", "Lymphocytes", ["10^9/L", "cells/µL"]),
    ("ANC", "Neutrophils", ["10^9/L", "cells/µL"]),
    ("PLT", "Platelets", ["10^9/L", "cells/µL"]),
    ("HB", "Haemoglobin", ["g/L", "g/dL"]),
    ("IgG", "IgG", ["g/L", "mg/dL"]),
    ("IgA", "IgA", ["g/L", "mg/dL"]),
    ("IgM", "IgM", ["g/L", "mg/dL"]),
    ("CD3", "CD3 T cells", ["cells/µL", "10^9/L"]),
    ("CD4", "CD4 T cells", ["cells/µL", "10^9/L"]),
    ("CD8", "CD8 T cells", ["cells/µL", "10^9/L"]),
    ("CD19", "CD19 B cells", ["cells/µL", "10^9/L"]),
    ("NK", "NK cells (CD16/56)", ["cells/µL", "10^9/L"]),
]
FIRST_SUBSET = "CD3"  # the form puts a sub-heading above the lymphocyte subsets

CLASS_OPTIONS = ["", "pathogenic", "likely pathogenic", "uncertain significance", "likely benign", "benign", "negative"]
ZYG_OPTIONS = ["", "homozygous", "heterozygous", "hemizygous", "compound heterozygous"]

DEMO_LABELS = {"scid": "Infant with SCID picture", "msmd": "Child with BCG disease",
               "antibody": "Recurrent chest and ear infections", "hlh": "Infant with HLH picture",
               "fmf": "Periodic fevers"}

STYLE = """
:root{--ink:#10223A;--paper:#F7F5F0;--soft:#4A5568;--accent:#C2410C;--line:#D9D3C7;--card:#FFFDF8}
*{box-sizing:border-box}[hidden]{display:none!important}body{margin:0;font:16px/1.5 system-ui,-apple-system,'Segoe UI',sans-serif;background:var(--paper);color:var(--ink)}
header{background:var(--ink);color:var(--paper);padding:18px 28px;display:flex;align-items:center;gap:18px;flex-wrap:wrap}
header h1{font-size:22px;margin:0}header small{color:#BFD0E0}
main{max-width:1040px;margin:0 auto;padding:24px 20px 80px}
fieldset{border:1px solid var(--line);background:var(--card);border-radius:12px;padding:18px 20px;margin:0 0 20px}
legend{font-weight:700;font-size:18px;padding:0 6px}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(220px,1fr));gap:12px 18px}
label.f{display:flex;flex-direction:column;font-size:14px;color:var(--soft);gap:4px}
input[type=text],input[type=number],select{font:inherit;padding:8px 10px;border:1px solid #B9B2A4;border-radius:8px;background:#fff;color:var(--ink)}
details.grp{border:1px solid var(--line);background:var(--card);border-radius:12px;padding:0 20px;margin:0 0 14px}
details.grp summary{font-weight:700;font-size:17px;padding:14px 0;cursor:pointer}details.grp[open] summary{border-bottom:1px solid #EEE8DC}
.cnt{color:var(--accent);font-weight:600;font-size:15px}
.find{display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin:0 0 14px}.find input{flex:1;min-width:240px}
.mini{background:transparent;color:var(--ink);border:1px solid #B9B2A4;padding:8px 14px;font-weight:600}
.sign{display:flex;gap:10px;align-items:flex-start;padding:8px 6px;border-bottom:1px solid #EEE8DC}
.sign input{margin-top:4px;width:18px;height:18px;flex:none}.sign:last-child{border-bottom:none}
.ws{font-size:12px;font-weight:700;color:var(--accent);border:1px solid var(--accent);border-radius:4px;padding:0 5px;margin-left:6px;white-space:nowrap}
.avail{display:grid;grid-template-columns:1fr 1fr;gap:2px 18px}
.subhead{font-weight:700;margin:18px 0 8px;padding-top:12px;border-top:1px solid #EEE8DC}
.labrow{display:grid;grid-template-columns:170px 140px 130px;gap:10px;align-items:center;margin-bottom:8px}
.cols{display:grid;grid-template-columns:1fr 1fr;gap:0 28px}@media(max-width:760px){.cols{grid-template-columns:1fr}}
button,.btn{font:inherit;font-weight:700;background:var(--accent);color:#fff;border:0;border-radius:8px;padding:12px 22px;cursor:pointer;text-decoration:none;display:inline-block}
.btn.ghost{background:transparent;color:var(--paper);border:1px solid #BFD0E0;font-weight:600;padding:7px 12px}
.btn.ghost.on{background:var(--paper);color:var(--ink)}
.demos{display:flex;gap:8px;flex-wrap:wrap;align-items:center}
.note{font-size:14px;color:var(--soft)}.warn{background:#FFF1E6;border-left:4px solid var(--accent);padding:10px 14px;border-radius:6px;margin-bottom:20px}
.err{background:#FDECEA;border-left:4px solid #C62828;padding:10px 14px;border-radius:6px;margin-bottom:20px}
body.report{height:100vh;display:flex;flex-direction:column}body.report iframe{flex:1;width:100%;border:0;background:#fff}
"""


# Runs in the page, offline: ticked counts per group, a search that filters signs, and open or close all groups.
SIGN_SCRIPT = """<script>
(function () {
  var groups = Array.prototype.slice.call(document.querySelectorAll('details.grp'));
  var search = document.getElementById('signsearch'), none = document.getElementById('nomatch');
  var openAll = document.getElementById('openall');
  function count(g) {
    var n = g.querySelectorAll('input[type=checkbox]:checked').length;
    g.querySelector('.cnt').textContent = n ? '(' + n + ' ticked)' : '';
  }
  groups.forEach(function (g) { g.addEventListener('change', function () { count(g); }); });
  search.addEventListener('input', function () {
    var q = search.value.trim().toLowerCase(), any = false;
    groups.forEach(function (g) {
      var shown = 0;
      g.querySelectorAll('label.sign').forEach(function (l) {
        var hit = !q || l.textContent.toLowerCase().indexOf(q) !== -1;
        l.hidden = !hit; if (hit) { shown++; }
      });
      g.hidden = q !== '' && shown === 0;
      if (q) { g.open = shown > 0; }
      any = any || shown > 0;
    });
    none.hidden = !q || any;
  });
  openAll.addEventListener('click', function () {
    var open = openAll.textContent.indexOf('Open') === 0;
    groups.forEach(function (g) { g.open = open; });
    openAll.textContent = open ? 'Close all groups' : 'Open all groups';
  });
})();
</script>"""


def page(title: str, body: str, head_extra: str = "") -> bytes:
    return (f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' "
            f"content='width=device-width,initial-scale=1'><title>{html.escape(title)}</title><style>{STYLE}</style>"
            f"{head_extra}</head><body>{body}</body></html>").encode("utf-8")


def demo_values(name: str) -> Dict[str, object]:
    """Form values for a demo patient, read from the same files the command-line demo uses."""
    y, l, v = nav.DEMOS[name]
    p = nav.parse_simple_yaml((nav.DEMO / y).read_text(encoding="utf-8"))
    labs: Dict[str, Tuple[str, str]] = {}
    for row in nav.read_csv_path(nav.DEMO / l):
        test = row["test"].strip()
        code = {"IGG": "IgG", "IGA": "IgA", "IGM": "IgM", "HGB": "HB"}.get(test.upper(), test.upper())
        labs[code] = (row["value"].strip(), match_unit(code, row["unit"]))
    cons = p.get("consanguinity")
    return {"demo": name, "id": p.get("id", ""), "age": p.get("age_months", ""), "age_unit": "months",
            "sex": p.get("sex", ""), "country": p.get("country", ""),
            "consanguinity": "yes" if cons is True else "no" if cons is False else "unknown",
            "hiv": str(p.get("hiv") or "unknown"), "malnutrition": str(p.get("malnutrition") or "unknown"),
            "available": nav.load_patient(nav.DEMO / y).get("available") or [],
            "features": [str(f) for f in (p.get("features") or [])], "labs": labs, "demo_vcf": bool(v)}


def match_unit(code: str, unit: str) -> str:
    """The form's spelling of a unit written another way (cells/uL, x10^9/l). Raises if it is not offered."""
    norm = lambda u: u.strip().lower().replace("µ", "u").replace("x", "").replace(" ", "")
    for c, _, units in LAB_FIELDS:
        if c == code:
            for u in units:
                if norm(u) == norm(unit):
                    return u
            raise ValueError(f"{code}: unit '{unit}' is not one of {', '.join(units)}")
    raise ValueError(f"unknown test {code}")


def form_page(values: Optional[Dict[str, object]] = None, error: str = "") -> bytes:
    v = values or {}
    e = html.escape
    feats = {r["feature_id"]: r for r in nav.read_csv("features.csv")}
    ticked = set(v.get("features", []))  # type: ignore[arg-type]
    labs: Dict[str, Tuple[str, str]] = v.get("labs", {})  # type: ignore[assignment]

    def opt(options, chosen):
        return "".join(f"<option{' selected' if o == chosen else ''}>{e(o)}</option>" for o in options)

    def optl(labels, chosen):
        return "".join(f"<option value='{e(k)}'{' selected' if k == chosen else ''}>{e(t)}</option>" for k, t in labels.items())

    hiv_opts = {"unknown": "Not known", "unexposed": "Not exposed (mother HIV-negative)",
                "exposed_uninfected": "Exposed, child HIV-negative", "infected": "Child has HIV infection"}
    nut_opts = {"unknown": "Not assessed", "none": "No malnutrition", "moderate": "Moderate acute malnutrition",
                "severe": "Severe acute malnutrition"}
    avail = set(v.get("available", []))  # type: ignore[arg-type]
    avail_rows = "".join(f"<label class='sign'><input type='checkbox' name='available' value='{e(k)}'{' checked' if k in avail else ''}>"
                         f"<span>{e(t)}</span></label>" for k, t in nav.RESOURCES.items())
    columns = {"left": "", "right": ""}
    for title, ids in GROUPS:
        rows = "".join(
            f"<label class='sign'><input type='checkbox' name='feature' value='{e(i)}'{' checked' if i in ticked else ''}>"
            f"<span>{e(feats[i]['label'])}{'<span class=ws>Warning sign</span>' if feats[i]['warning_sign'] == 'yes' else ''}"
            f"</span></label>" for i in ids)
        n = sum(i in ticked for i in ids)
        # A group with ticked signs opens by itself, so a loaded demo shows its signs straight away.
        columns["left" if title in LEFT_GROUPS else "right"] += (f"<details class='grp'{' open' if n else ''}><summary>{e(title)} "
                        f"<span class='cnt'>{f'({n} ticked)' if n else ''}</span></summary>{rows}</details>")
    lab_rows = "".join(
        ("<p class='subhead'>Lymphocyte subsets by flow cytometry (if done): absolute counts</p>" if code == FIRST_SUBSET else "")
        + f"<div class='labrow'><span>{e(label)}</span>"
        f"<input type='number' step='any' min='0' name='lab_{code}' value='{e(labs.get(code, ('', ''))[0])}' "
        f"aria-label='{e(label)} value'>"
        f"<select name='unit_{code}' aria-label='{e(label)} unit'>{opt(units, labs.get(code, ('', units[0]))[1] or units[0])}</select></div>"
        for code, label, units in LAB_FIELDS)
    gres: List[Tuple[str, str, str]] = list(v.get("genetic", []))  # type: ignore[arg-type]
    gres += [("", "", "")] * (2 - len(gres))
    gene_rows = "".join(
        f"<div class='labrow' style='grid-template-columns:150px 200px 200px'>"
        f"<input type='text' name='gene' value='{e(g)}' placeholder='Gene, e.g. RAG1' aria-label='Gene {i}'>"
        f"<select name='classification' aria-label='Classification {i}'>{opt(CLASS_OPTIONS, c)}</select>"
        f"<select name='zygosity' aria-label='Zygosity {i}'>{opt(ZYG_OPTIONS, z)}</select></div>"
        for i, (g, c, z) in enumerate(gres, 1))
    demos = "".join(f"<a class='btn ghost{' on' if v.get('demo') == d else ''}' href='/?demo={d}'>{e(t)}</a>"
                    for d, t in DEMO_LABELS.items())
    vcf_demo = ("<p class='note'><input type='hidden' name='demo_vcf' value='" + e(str(v.get('demo'))) +
                "'>The demo exome (synthetic) will be used.</p>") if v.get("demo_vcf") else ""
    body = f"""
<header><h1>IEI Navigator</h1><small>Triage for suspected inborn errors of immunity in children · runs on this computer only</small>
<div class='demos' style='margin-left:auto'><small>Synthetic demo patients:</small>{demos}<a class='btn ghost' href='/'>Blank form</a></div></header>
<main>
{f"<div class='err'>{e(error)}</div>" if error else ''}
<div class='warn'>Research tool, not a medical device. Use a study code, never the child’s name. Nothing leaves this computer.</div>
<form method='post' action='/triage' enctype='multipart/form-data'>
<fieldset><legend>The child</legend><div class='grid'>
<label class='f'>Study code<input type='text' name='id' value='{e(str(v.get('id', '')))}' placeholder='e.g. CLINIC-0001'></label>
<label class='f'>Age (required)<span style='display:flex;gap:6px'><input type='number' step='any' min='0' required name='age' value='{e(str(v.get('age', '')))}' style='width:100%'>
<select name='age_unit'>{opt(['months', 'years'], v.get('age_unit', 'months'))}</select></span></label>
<label class='f'>Sex<select name='sex'>{opt(['', 'female', 'male'], v.get('sex', ''))}</select></label>
<label class='f'>Country<input type='text' name='country' value='{e(str(v.get('country', '')))}'></label>
<label class='f'>Parents related (consanguinity)<select name='consanguinity'>{opt(['unknown', 'yes', 'no'], v.get('consanguinity', 'unknown'))}</select></label>
<label class='f'>HIV exposure<select name='hiv'>{optl(hiv_opts, v.get('hiv', 'unknown'))}</select></label>
<label class='f'>Nutrition<select name='malnutrition' title='Severe: weight-for-height below -3 z, MUAC below 115 mm, or bilateral oedema (WHO 2013)'>{optl(nut_opts, v.get('malnutrition', 'unknown'))}</select></label>
</div><p class='note'>Severe acute malnutrition (WHO 2013): weight-for-height below -3 z-score, MUAC below 115 mm, or bilateral oedema.</p></fieldset>
<p class='note'>Tick every sign the child has or has had. Leave the rest blank. Click a group to open it.</p>
<div class='find'><input type='search' id='signsearch' placeholder='Find a sign, e.g. BCG, thrush, eczema' aria-label='Find a sign'>
<button type='button' class='mini' id='openall'>Open all groups</button><span class='note' id='nomatch' hidden>No sign matches.</span></div>
<div class='cols'><div>{columns['left']}</div><div>{columns['right']}</div></div>
<fieldset><legend>Blood results (leave blank if not done)</legend>{lab_rows}
<p class='note'>Choose the unit your lab printed; the tool converts. Every result is compared with the range for the child’s age in the report.</p></fieldset>
<fieldset><legend>Tests this clinic can do (optional)</legend><p class='note'>Tick what you can do here. The next-test list then marks each test as done here or sent to a reference lab. Leave all blank to skip.</p><div class='avail'>{avail_rows}</div></fieldset>
<fieldset><legend>Genetic result, once it is back (optional)</legend>{gene_rows}
<p class='note'>Copy the gene, classification and zygosity from the lab report. Two heterozygous variants in one gene:
use two rows. A negative test: choose “negative” and leave the gene blank.</p></fieldset>
<fieldset><legend>Exome or gene panel (optional)</legend>
<input type='file' name='vcf' accept='.vcf,.gz'> <span class='note'>VEP-annotated VCF. Read on this computer only.</span>{vcf_demo}</fieldset>
<button type='submit'>Get triage report</button>
</form></main>"""
    return page("IEI Navigator", body + SIGN_SCRIPT)


def result_page(run: str, res: Dict[str, object], lang: str) -> bytes:
    e = html.escape
    names = {"en": "English", "fr": "Français", "ar": "العربية"}
    tabs = "".join(f"<a class='btn ghost{' on' if l == lang else ''}' href='/run/{e(run)}?lang={l}'>{n}</a>" for l, n in names.items())
    report = "report.html" if lang == "en" else f"report.{lang}.html"
    letter = "referral_letter.html" if lang == "en" else f"referral_letter.{lang}.html"
    body = (f"<header><h1>IEI Navigator</h1><small>Urgency: <b>{e(str(res['urgency']).upper())}</b></small>"
            f"<div class='demos' style='margin-left:auto'>{tabs}"
            f"<a class='btn ghost' href='/files/{e(run)}/{letter}' target='_blank' rel='noopener'>Referral letter</a>"
            f"<a class='btn ghost' href='/files/{e(run)}/result.json'>result.json</a>"
            f"<a class='btn ghost' href='/'>New patient</a></div></header>"
            f"<iframe src='/files/{e(run)}/{report}' title='Triage report'></iframe>")
    return page("IEI Navigator report", body).replace(b"<body>", b"<body class='report'>", 1)


def parse_multipart(content_type: str, body: bytes) -> Tuple[Dict[str, List[str]], Optional[Tuple[str, bytes]]]:
    msg = email.parser.BytesParser(policy=email.policy.HTTP).parsebytes(
        b"Content-Type: " + content_type.encode("latin-1") + b"\r\n\r\n" + body)
    fields: Dict[str, List[str]] = {}
    upload = None
    for part in msg.iter_parts():
        name = part.get_param("name", header="content-disposition")
        if not name:
            continue
        filename = part.get_filename()
        data = part.get_payload(decode=True) or b""
        if filename is not None:
            if data:
                upload = (filename, data)
        else:
            fields.setdefault(name, []).append(data.decode("utf-8", "replace"))
    return fields, upload


def write_genetic_result(fields: Dict[str, List[str]], folder: Path) -> Optional[Path]:
    """The genetic-result rows of the form as the CSV the command line reads (gene,classification,zygosity)."""
    genes, classes, zygs = (fields.get(k, []) for k in ("gene", "classification", "zygosity"))
    rows = []
    for g, c, z in zip(genes, classes, zygs):
        g = re.sub(r"[^A-Za-z0-9-]", "", g)[:20]
        if not (g or c.strip() or z.strip()):
            continue
        if c not in CLASS_OPTIONS or z not in ZYG_OPTIONS:
            raise ValueError("Genetic result: choose a classification and zygosity from the lists.")
        rows.append(f"{g},{c},{z}")
    if not rows:
        return None
    path = folder / "genetic_result.csv"
    path.write_text("gene,classification,zygosity\n" + "\n".join(rows) + "\n", encoding="utf-8")
    return path


def write_inputs(fields: Dict[str, List[str]], folder: Path) -> Tuple[Path, Optional[Path]]:
    """Turn the form into the same patient.yaml and labs.csv a user would write by hand."""
    get = lambda k: (fields.get(k) or [""])[0].strip()
    try:
        age = float(get("age"))
    except ValueError:
        raise ValueError("Please enter the child’s age.")
    if get("age_unit") == "years":
        age *= 12
    if not 0 <= age <= 215:
        raise ValueError("Age must be between 0 and 17 years.")
    clean = lambda s: re.sub(r"[^\w .,'()-]", "", s)[:60]
    known = {r["feature_id"] for r in nav.read_csv("features.csv")}
    feats = [f for f in fields.get("feature", []) if f in known]
    lines = ["# Written by iei_app.py from the form", f"id: {clean(get('id')) or 'unnamed'}", f"age_months: {age:g}"]
    if get("sex") in ("female", "male"):
        lines.append(f"sex: {get('sex')}")
    if clean(get("country")):
        lines.append(f"country: {clean(get('country'))}")
    lines.append(f"consanguinity: {get('consanguinity') if get('consanguinity') in ('yes', 'no') else 'unknown'}")
    if get("hiv") in nav.HIV_STATUS and get("hiv") != "unknown":
        lines.append(f"hiv: {get('hiv')}")
    if get("malnutrition") in nav.NUTRITION and get("malnutrition") != "unknown":
        lines.append(f"malnutrition: {get('malnutrition')}")
    avail_sel = [a for a in fields.get("available", []) if a in nav.RESOURCES]
    if avail_sel:
        lines.append(f"available: [{', '.join(avail_sel)}]")
    lines.append("features:")
    lines += [f"  - {f}" for f in feats]
    patient = folder / "patient.yaml"
    patient.write_text("\n".join(lines) + "\n", encoding="utf-8")
    rows = []
    for code, _, units in LAB_FIELDS:
        val, unit = get(f"lab_{code}"), get(f"unit_{code}")
        if val:
            try:
                float(val)
            except ValueError:
                raise ValueError(f"{code}: please enter a number.")
            rows.append(f"{code},{val},{match_unit(code, unit)}")
    labs = None
    if rows:
        labs = folder / "labs.csv"
        labs.write_text("test,value,unit\n" + "\n".join(rows) + "\n", encoding="utf-8")
    return patient, labs


class Handler(BaseHTTPRequestHandler):
    runs: Path = Path("iei_runs")

    def log_message(self, fmt, *args):  # keep the terminal quiet: no patient data in logs
        pass

    def send(self, data: bytes, ctype: str = "text/html; charset=utf-8", code: int = 200):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self):
        u = urlparse(self.path)
        q = parse_qs(u.query)
        if u.path == "/":
            d = (q.get("demo") or [""])[0]
            return self.send(form_page(demo_values(d) if d in nav.DEMOS else None))
        m = re.fullmatch(r"/run/([\w-]+)", u.path)
        if m and (self.runs / m.group(1) / "result.json").exists():
            import json
            res = json.loads((self.runs / m.group(1) / "result.json").read_text(encoding="utf-8"))
            lang = (q.get("lang") or ["en"])[0]
            return self.send(result_page(m.group(1), res, lang if lang in ("en", "fr", "ar") else "en"))
        m = re.fullmatch(r"/files/([\w-]+)/((?:report|referral_letter)(?:\.(?:fr|ar))?\.html|result\.json)", u.path)
        if m and (self.runs / m.group(1) / m.group(2)).exists():
            ctype = "application/json" if m.group(2).endswith("json") else "text/html; charset=utf-8"
            return self.send((self.runs / m.group(1) / m.group(2)).read_bytes(), ctype)
        return self.send(b"Not found", "text/plain", 404)

    def do_POST(self):
        if urlparse(self.path).path != "/triage":
            return self.send(b"Not found", "text/plain", 404)
        n = int(self.headers.get("Content-Length") or 0)
        if n > 200 * 1024 * 1024:
            return self.send(b"Upload too large", "text/plain", 413)
        body = self.rfile.read(n)
        ctype = self.headers.get("Content-Type", "")
        if ctype.startswith("multipart/form-data"):
            fields, upload = parse_multipart(ctype, body)
        else:
            fields, upload = parse_qs(body.decode("utf-8"), keep_blank_values=True), None
        stamp = datetime.now().strftime("%Y%m%d-%H%M%S-%f")
        folder = self.runs / stamp
        folder.mkdir(parents=True, exist_ok=True)
        try:
            patient, labs = write_inputs(fields, folder)
            gres = write_genetic_result(fields, folder)
            vcf = None
            demo = (fields.get("demo_vcf") or [""])[0]
            if upload:
                vcf = folder / ("input.vcf.gz" if upload[0].endswith(".gz") else "input.vcf")
                vcf.write_bytes(upload[1])
            elif demo in nav.DEMOS and nav.DEMOS[demo][2]:
                vcf = nav.DEMO / nav.DEMOS[demo][2]
            nav.run(patient, labs, vcf, folder, ["iei_navigator.py", "--input", "patient.yaml"]
                          + (["--labs", "labs.csv"] if labs else []) + (["--vcf", vcf.name] if vcf else [])
                          + (["--genetic-result", gres.name] if gres else [])
                          + ["--lang", "fr,ar", "--output", "."], ("fr", "ar"), gres)
        except Exception as exc:  # show the problem on the form instead of a stack trace
            return self.send(form_page(None, f"Could not run the triage: {exc}"), code=400)
        self.send_response(303)
        self.send_header("Location", f"/run/{stamp}")
        self.end_headers()
        return None


def make_server(port: int, runs: Path) -> ThreadingHTTPServer:
    runs.mkdir(parents=True, exist_ok=True)
    handler = type("BoundHandler", (Handler,), {"runs": runs.resolve()})
    return ThreadingHTTPServer(("127.0.0.1", port), handler)


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="IEI Navigator form, served on this computer only")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--output", type=Path, default=Path("iei_runs"), help="folder for the saved runs")
    ap.add_argument("--no-browser", action="store_true")
    args = ap.parse_args(argv)
    srv = make_server(args.port, args.output)
    url = f"http://127.0.0.1:{srv.server_address[1]}/"
    print(f"IEI Navigator form: {url}  (runs saved in {args.output.resolve()}; press Ctrl+C to stop)")
    if not args.no_browser:
        threading.Timer(0.5, webbrowser.open, [url]).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass  # Ctrl+C is the normal way to stop the form
    return 0


if __name__ == "__main__":
    sys.exit(main())
