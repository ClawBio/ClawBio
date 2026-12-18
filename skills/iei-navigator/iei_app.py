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
nav.steps{display:flex;gap:8px;flex-wrap:wrap;margin:0 0 16px}nav.steps .st{flex:1;min-width:150px;padding:10px 14px;border:1px solid var(--line);border-radius:10px;background:var(--card);color:var(--ink);text-decoration:none}
nav.steps .st.done{border-color:#2e7d32}nav.steps .st.on{background:var(--ink);color:var(--paper);border-color:var(--ink)}
.summary{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:10px 14px;margin:0 0 16px;font-size:14px}
.casebar{padding:12px 20px 4px;background:var(--paper)}nav.views{display:flex;gap:4px;margin-top:10px;border-bottom:2px solid #d9d3c7}nav.views a{padding:6px 14px;border-radius:6px 6px 0 0;text-decoration:none;color:inherit;font-size:14px}nav.views a.on{background:#10223a;color:#fff;font-weight:700}.stepdate{max-width:280px;margin:0 0 12px}.verdict{font-size:14px;max-width:560px}.verdict.go b{color:#2e7d32}.verdict.check b{color:#e65100}.verdict.wait b{color:#1565c0}.verdict.stop b,.verdict.done b{color:#607d8b}.casebar nav.steps{margin-bottom:10px}.btn.ghost.dark{color:var(--ink);border-color:#B9B2A4}
table.cases{border-collapse:collapse;width:100%}table.cases td,table.cases th{text-align:left;padding:8px;border-bottom:1px solid #EEE8DC}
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


HIV_OPTS = {"unknown": "Not known", "unexposed": "Not exposed (mother HIV-negative)",
            "exposed_uninfected": "Exposed, child HIV-negative", "infected": "Child has HIV infection"}
NUT_OPTS = {"unknown": "Not assessed", "none": "No malnutrition", "moderate": "Moderate acute malnutrition",
            "severe": "Severe acute malnutrition"}
FIRST_LABS = ["ALC", "ANC", "PLT", "HB", "IgG", "IgA", "IgM"]  # ESID step 1: blood count and immunoglobulins
STEP_SECTIONS = {1: ["child", "signs", "medicines", "available", "treatment"], 2: ["first_results", "treatment"],
                 3: ["immune_tests", "treatment"], 4: ["genetic", "vcf", "treatment"]}
CODE_RE = re.compile(r"[A-Za-z0-9_-]{1,40}")


def hidden_inputs(v: Dict[str, object], sections: List[str]) -> str:
    """Carry the values of the sections not shown at this step, so every submit holds the whole case."""
    e = html.escape
    out: List[Tuple[str, str]] = []
    labs: Dict[str, Tuple[str, str]] = v.get("labs", {})  # type: ignore[assignment]
    if "child" not in sections:
        out += [(k, str(v.get(k, ""))) for k in ("id", "age", "age_unit", "sex", "country", "consanguinity", "hiv", "malnutrition")]
    if "signs" not in sections:
        out += [("feature", f) for f in v.get("features", [])]  # type: ignore[union-attr]
    if "medicines" not in sections:
        out += [("medicines", m) for m in v.get("medicines", [])]  # type: ignore[union-attr]
    if "available" not in sections:
        out += [("available", a) for a in v.get("available", [])]  # type: ignore[union-attr]
    if "first_results" not in sections:
        out += [(k, str(v.get(k, "unknown"))) for k in ("hiv_test", "albumin", "urine_protein")]
    for code, _, _ in LAB_FIELDS:
        shown = ("first_results" in sections and code in FIRST_LABS) or ("immune_tests" in sections and code not in FIRST_LABS)
        if not shown and code in labs:
            out += [(f"lab_{code}", labs[code][0]), (f"unit_{code}", labs[code][1])]
    if "genetic" not in sections:
        for g, c, z in v.get("genetic", []):  # type: ignore[union-attr]
            out += [("gene", g), ("classification", c), ("zygosity", z)]
    if "treatment" not in sections:
        for t, d, st in v.get("treatments", []):  # type: ignore[union-attr]
            out += [("treatment", t), ("treatment_date", d), ("treatment_status", st)]
    return "".join(f"<input type='hidden' name='{e(k)}' value='{e(val)}'>" for k, val in out)


def step_bar(case_id: str, current: int, visits: List[Dict[str, object]]) -> str:
    e = html.escape
    done = {int(x["step"]) for x in visits}  # type: ignore[arg-type]
    items = "".join(
        f"<a class='st{' on' if n == current else ''}{' done' if n in done else ''}' href='/case?id={e(case_id)}&step={n}'>"
        f"<b>{n}</b> {e(name)}{' ✓' if n in done else ''}</a>" for n, name in nav.STEPS.items())
    return f"<nav class='steps' aria-label='Steps'>{items}</nav>"


def case_summary(v: Dict[str, object], step: int) -> str:
    """What earlier steps recorded, shown above a later step."""
    if step == 1:
        return ""
    e = html.escape
    feats = {r["feature_id"]: r["label"] for r in nav.read_csv("features.csv")}
    signs = [feats[f] for f in v.get("features", []) if f in feats]  # type: ignore[union-attr]
    labs: Dict[str, Tuple[str, str]] = v.get("labs", {})  # type: ignore[assignment]
    res = [f"{nav.LAB_LABEL.get(c, c)} {val} {u}" for c, (val, u) in labs.items()]
    who = " · ".join(x for x in (f"{v.get('age', '')} {v.get('age_unit', '')}", str(v.get("sex") or ""),
                                 str(v.get("country") or "")) if x.strip())
    return (f"<div class='summary'><b>So far</b>: {e(who)}. <b>Signs</b>: {e('; '.join(signs) or 'none')}."
            + (f" <b>Results</b>: {e('; '.join(res))}." if res else "") + "</div>")


def form_page(values: Optional[Dict[str, object]] = None, error: str = "", step: Optional[int] = None,
              visits: Optional[List[Dict[str, object]]] = None) -> bytes:
    """The one-page form, or one step of a case (step 1 to 4) with the rest of the case carried in hidden fields."""
    v = values or {}
    e = html.escape
    feats = {r["feature_id"]: r for r in nav.read_csv("features.csv")}
    ticked = set(v.get("features", []))  # type: ignore[arg-type]
    labs: Dict[str, Tuple[str, str]] = v.get("labs", {})  # type: ignore[assignment]

    def opt(options, chosen):
        return "".join(f"<option{' selected' if o == chosen else ''}>{e(o)}</option>" for o in options)

    def optl(labels, chosen):
        return "".join(f"<option value='{e(k)}'{' selected' if k == chosen else ''}>{e(t)}</option>" for k, t in labels.items())

    def checks(name, labels, chosen):
        return "".join(f"<label class='sign'><input type='checkbox' name='{name}' value='{e(k)}'{' checked' if k in chosen else ''}>"
                       f"<span>{e(t)}</span></label>" for k, t in labels.items())

    def lab_rows(codes):
        return "".join(
            ("<p class='subhead'>Lymphocyte subsets by flow cytometry (if done): absolute counts</p>"
             if code == FIRST_SUBSET and step is None else "")
            + f"<div class='labrow'><span>{e(label)}</span>"
            f"<input type='number' step='any' min='0' name='lab_{code}' value='{e(labs.get(code, ('', ''))[0])}' "
            f"aria-label='{e(label)} value'>"
            f"<select name='unit_{code}' aria-label='{e(label)} unit'>{opt(units, labs.get(code, ('', units[0]))[1] or units[0])}</select></div>"
            for code, label, units in LAB_FIELDS if code in codes)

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
    gres: List[Tuple[str, str, str]] = list(v.get("genetic", []))  # type: ignore[arg-type]
    gres += [("", "", "")] * (2 - len(gres))
    gene_rows = "".join(
        f"<div class='labrow' style='grid-template-columns:150px 200px 200px'>"
        f"<input type='text' name='gene' value='{e(g)}' placeholder='Gene, e.g. RAG1' aria-label='Gene {i}'>"
        f"<select name='classification' aria-label='Classification {i}'>{opt(CLASS_OPTIONS, c)}</select>"
        f"<select name='zygosity' aria-label='Zygosity {i}'>{opt(ZYG_OPTIONS, z)}</select></div>"
        for i, (g, c, z) in enumerate(gres, 1))
    tlist = {k: r["label"] for k, r in nav.treatments().items()}
    today = datetime.now().strftime("%Y-%m-%d")
    trows: List[Tuple[str, str, str]] = list(v.get("treatments", []))  # type: ignore[arg-type]
    trows += [("", "", "started")] * 2
    treat_rows = "".join(
        f"<div class='labrow' style='grid-template-columns:minmax(200px,1fr) 160px 130px'>"
        f"<select name='treatment' aria-label='Treatment {i}'>{optl({'': '', **tlist}, t)}</select>"
        f"<input type='date' name='treatment_date' value='{e(d)}' max='{today}' aria-label='Date {i}'>"
        f"<select name='treatment_status' aria-label='Status {i}'>{optl(nav.TREATMENT_STATUS, st or 'started')}</select></div>"
        for i, (t, d, st) in enumerate(trows, 1))
    step_dates: Dict[str, str] = v.get("step_dates", {})  # type: ignore[assignment]
    all_codes = [c for c, _, _ in LAB_FIELDS]
    code_attr = " readonly" if step is not None and v.get("id") else ""
    sections = {
        "child": f"""<fieldset><legend>The child</legend><div class='grid'>
<label class='f'>Study code{' (required)' if step else ''}<input type='text' name='id' value='{e(str(v.get('id', '')))}' placeholder='e.g. CLINIC-0001'{code_attr}{' required' if step else ''}></label>
<label class='f'>Age (required)<span style='display:flex;gap:6px'><input type='number' step='any' min='0' required name='age' value='{e(str(v.get('age', '')))}' style='width:100%'>
<select name='age_unit'>{opt(['months', 'years'], v.get('age_unit', 'months'))}</select></span></label>
<label class='f'>Sex<select name='sex'>{opt(['', 'female', 'male'], v.get('sex', ''))}</select></label>
<label class='f'>Country<input type='text' name='country' value='{e(str(v.get('country', '')))}'></label>
<label class='f'>Parents related (consanguinity)<select name='consanguinity'>{opt(['unknown', 'yes', 'no'], v.get('consanguinity', 'unknown'))}</select></label>
<label class='f'>HIV exposure<select name='hiv'>{optl(HIV_OPTS, v.get('hiv', 'unknown'))}</select></label>
<label class='f'>Nutrition<select name='malnutrition' title='Severe: weight-for-height below -3 z, MUAC below 115 mm, or bilateral oedema (WHO 2013)'>{optl(NUT_OPTS, v.get('malnutrition', 'unknown'))}</select></label>
</div><p class='note'>Severe acute malnutrition (WHO 2013): weight-for-height below -3 z-score, MUAC below 115 mm, or bilateral oedema.</p></fieldset>""",
        "signs": f"""<p class='note'>Tick every sign the child has or has had. Leave the rest blank. Click a group to open it.</p>
<div class='find'><input type='search' id='signsearch' placeholder='Find a sign, e.g. BCG, thrush, eczema' aria-label='Find a sign'>
<button type='button' class='mini' id='openall'>Open all groups</button><span class='note' id='nomatch' hidden>No sign matches.</span></div>
<div class='cols'><div>{columns['left']}</div><div>{columns['right']}</div></div>""",
        "medicines": f"""<fieldset><legend>Medicines the child takes (optional)</legend><div class='avail'>{checks('medicines', nav.MEDICINES, set(v.get('medicines', [])))}</div>
<p class='note'>These can lower antibodies or white cells, so the report rules them out before an inborn error.</p></fieldset>""",
        "first_results": f"""<fieldset><legend>First results: blood count, immunoglobulins, HIV, albumin, urine</legend>{lab_rows(FIRST_LABS)}
<div class='grid' style='margin-top:12px'>
<label class='f'>HIV test<select name='hiv_test'>{optl({'unknown': 'Not done yet', 'negative': 'Negative', 'positive': 'Positive'}, v.get('hiv_test', 'unknown'))}</select></label>
<label class='f'>Albumin (CMP), against your lab's range<select name='albumin'>{optl({'unknown': 'Not done yet', 'normal': 'Normal', 'low': 'Low'}, v.get('albumin', 'unknown'))}</select></label>
<label class='f'>Urine protein (dipstick)<select name='urine_protein'>{optl({'unknown': 'Not done yet', 'negative': 'Negative', 'trace': 'Trace', '1+': '1+', '2+': '2+', '3+': '3+'}, v.get('urine_protein', 'unknown'))}</select></label>
</div><p class='note'>Choose the unit your lab printed; the tool converts. Leave blank what is not back yet.</p></fieldset>""",
        "immune_tests": f"""<fieldset><legend>Immune tests: lymphocyte subsets by flow cytometry (absolute counts)</legend>{lab_rows([c for c in all_codes if c not in FIRST_LABS])}
<p class='note'>Leave blank what is not back yet. Immunoglobulins are entered at step 2.</p></fieldset>""",
        "labs_all": f"""<fieldset><legend>Blood results (leave blank if not done)</legend>{lab_rows(all_codes)}
<p class='note'>Choose the unit your lab printed; the tool converts. Every result is compared with the range for the child’s age in the report.</p></fieldset>""",
        "available": f"""<fieldset><legend>Tests this clinic can do (optional)</legend><p class='note'>Tick what you can do here. The test lists then mark each test as done here or sent to a reference lab. Leave all blank to skip.</p><div class='avail'>{checks('available', nav.RESOURCES, set(v.get('available', [])))}</div></fieldset>""",
        "treatment": f"""<fieldset><legend>Treatment started, stopped or given (optional)</legend>{treat_rows}
<p class='note'>The log goes into the timeline and the referral letter, and is checked against the results (for example an IgG measured after immunoglobulin replacement). No doses. To remove an entry, choose the empty treatment.</p></fieldset>""",
        "genetic": f"""<fieldset><legend>Genetic result, once it is back (optional)</legend>{gene_rows}
<p class='note'>Copy the gene, classification and zygosity from the lab report. Two heterozygous variants in one gene:
use two rows. A negative test: choose “negative” and leave the gene blank.</p></fieldset>""",
        "vcf": f"""<fieldset><legend>Exome or gene panel (optional)</legend>
<input type='file' name='vcf' accept='.vcf,.gz'> <span class='note'>VEP-annotated VCF. Read on this computer only.</span>"""
               + (("<p class='note'><input type='hidden' name='demo_vcf' value='" + e(str(v.get('demo'))) +
                   "'>The demo exome (synthetic) will be used.</p>") if v.get("demo_vcf") and step is None else "") + "</fieldset>",
    }
    demos = "".join(f"<a class='btn ghost{' on' if v.get('demo') == d and step is None else ''}' href='/?demo={d}'>{e(t)}</a>"
                    for d, t in DEMO_LABELS.items())
    if step is None:
        order = ["child", "signs", "labs_all", "medicines", "treatment", "available", "genetic", "vcf"]
        shown = "".join(sections[k] for k in order)
        top, action, extra, button = "", "/triage", "", "Get triage report"
    else:
        names = STEP_SECTIONS[step]
        shown = "".join(sections[k] for k in names)
        top = step_bar(str(v.get("id", "")), step, visits or []) + case_summary(v, step)
        action, button = "/case", f"Save step {step} and see the report"
        extra = (f"<input type='hidden' name='case_step' value='{step}'>" + hidden_inputs(v, names)
                 + f"<label class='f stepdate'>Date of this step (visit or results)<input type='date' name='step_date' "
                 f"value='{e(step_dates.get(str(step), today))}' max='{today}' required></label>"
                 f"<label class='f stepdate'>Referred to paediatric immunology on (if referred)<input type='date' "
                 f"name='referred_date' value='{e(str(v.get('referred_date') or ''))}' max='{today}'></label>")
    body = f"""
<header><h1>IEI Navigator</h1><small>Triage for suspected inborn errors of immunity in children · runs on this computer only</small>
<div class='demos' style='margin-left:auto'><a class='btn ghost{' on' if step else ''}' href='/cases'>Step-by-step cases</a><small>Synthetic demo patients:</small>{demos}<a class='btn ghost' href='/'>Blank form</a></div></header>
<main>
{f"<div class='err'>{e(error)}</div>" if error else ''}
<div class='warn'>Research tool, not a medical device. Use a study code, never the child’s name. Nothing leaves this computer.</div>
{top}
<form method='post' action='{action}' enctype='multipart/form-data'>{extra}
{shown}
<button type='submit'>{button}</button>
</form></main>"""
    return page("IEI Navigator", body + (SIGN_SCRIPT if "id='signsearch'" in shown else ""))


def result_page(run: str, res: Dict[str, object], lang: str, case: Optional[Dict[str, object]] = None,
                full: bool = False) -> bytes:
    """A saved run. For a case step it opens on the step report (what this step needs); the whole report is one tab away."""
    e = html.escape
    names = {"en": "English", "fr": "Français", "ar": "العربية"}
    stepped = bool(case) and bool((res.get("patient") or {}).get("step"))  # type: ignore[union-attr]
    keep = (f"&case={e(str(case['id']))}" if case else "") + ("&view=full" if full else "")
    tabs = "".join(f"<a class='btn ghost{' on' if l == lang else ''}' href='/run/{e(run)}?lang={l}{keep}'>{n}</a>" for l, n in names.items())
    sfx = "" if lang == "en" else f".{lang}"
    report = f"step_report{sfx}.html" if stepped and not full else f"report{sfx}.html"
    letter = "referral_letter.html" if lang == "en" else f"referral_letter.{lang}.html"
    body = (f"<header><h1>IEI Navigator</h1><small>Urgency: <b>{e(str(res['urgency']).upper())}</b></small>"
            f"<div class='demos' style='margin-left:auto'>{tabs}"
            f"<a class='btn ghost' href='/files/{e(run)}/{letter}' target='_blank' rel='noopener'>Referral letter</a>"
            f"<a class='btn ghost' href='/files/{e(run)}/result.json'>result.json</a>"
            f"<a class='btn ghost' href='{'/cases' if case else '/'}'>{'All cases' if case else 'New patient'}</a></div></header>")
    if case:
        step = int(res.get("patient", {}).get("step") or 1)  # type: ignore[union-attr]
        cid = str(case["id"])
        nxt = (f"<a class='btn' href='/case?id={e(cid)}&step={step + 1}'>Go to step {step + 1}: {e(nav.STEPS[step + 1])}</a>"
               if step < 4 else "")
        urgent = (f"<div class='err'><b>Urgent: refer now.</b> Do not wait for the next step. "
                  f"<a href='/files/{e(run)}/{letter}' target='_blank' rel='noopener'>Open the referral letter</a></div>"
                  if res["urgency"] == "urgent" or (res.get("gate") or {}).get("status") == "refer" else "")  # type: ignore[union-attr]
        g = res.get("gate") or {}
        verdict = (f"<span class='verdict {e(str(g.get('status', '')))}'><b>{e(nav.GATE_STATUS[g['status']])}</b>: "  # type: ignore[index]
                   f"{e(nav.GATE_TEXT[g['key']])}</span>" if g and g.get("status") != "refer" else "")  # type: ignore[index]
        base = f"/run/{e(run)}?case={e(cid)}" + (f"&lang={lang}" if lang != "en" else "")
        views = (f"<nav class='views'><a class='{'' if full else 'on'}' href='{base}'>Step {step} report</a>"
                 f"<a class='{'on' if full else ''}' href='{base}&view=full'>Whole report</a>"
                 f"<a href='/files/{e(run)}/{report}' target='_blank' rel='noopener'>Open to print</a></nav>")
        body += (f"<div class='casebar'>{step_bar(cid, step, case.get('visits', []))}{urgent}"  # type: ignore[arg-type]
                 f"<div class='find'><a class='btn ghost dark' href='/case?id={e(cid)}&step={step}'>Edit step {step}</a>{nxt}{verdict}</div>{views}</div>")
    body += f"<iframe src='/files/{e(run)}/{report}' title='Triage report'></iframe>"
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
    for key, allowed in (("hiv_test", nav.HIV_TEST), ("albumin", nav.ALBUMIN), ("urine_protein", nav.URINE_PROTEIN)):
        if get(key) in allowed and get(key) != "unknown":
            lines.append(f"{key}: {get(key)}")
    meds = [m for m in fields.get("medicines", []) if m in nav.MEDICINES]
    if meds:
        lines.append(f"medicines: [{', '.join(meds)}]")
    if get("case_step") in ("1", "2", "3", "4"):
        lines.append(f"step: {get('case_step')}")
        if re.fullmatch(r"\d{4}-\d{2}-\d{2}", get("step_date")):
            lines.append(f"step_date: {get('step_date')}")
        if re.fullmatch(r"\d{4}-\d{2}-\d{2}", get("referred_date")):
            lines.append(f"referred_date: {get('referred_date')}")
    known_t = nav.treatments()
    logged = [(t, d, st) for t, d, st in zip(fields.get("treatment", []), fields.get("treatment_date", []),
                                             fields.get("treatment_status", []))
              if t in known_t and re.fullmatch(r"\d{4}-\d{2}-\d{2}", d.strip()) and st in nav.TREATMENT_STATUS]
    if logged:
        lines.append("treatments:")
        lines += [f"  - {t} {d.strip()} {st}" for t, d, st in logged]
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


def values_from_fields(fields: Dict[str, List[str]]) -> Dict[str, object]:
    """The form's fields as the values dict form_page reads, to save in the case file."""
    get = lambda k: (fields.get(k) or [""])[0].strip()
    labs = {code: (get(f"lab_{code}"), get(f"unit_{code}")) for code, _, _ in LAB_FIELDS if get(f"lab_{code}")}
    gen = [(g, c, z) for g, c, z in zip(fields.get("gene", []), fields.get("classification", []), fields.get("zygosity", []))
           if g.strip() or c.strip() or z.strip()]
    v: Dict[str, object] = {k: get(k) for k in ("id", "age", "age_unit", "sex", "country", "consanguinity", "hiv",
                                                "malnutrition", "hiv_test", "albumin", "urine_protein", "referred_date")}
    v.update({"features": fields.get("feature", []), "available": fields.get("available", []),
              "medicines": fields.get("medicines", []), "labs": labs, "genetic": gen,
              "treatments": [(t, d.strip(), st) for t, d, st in zip(fields.get("treatment", []), fields.get("treatment_date", []),
                                                                    fields.get("treatment_status", [])) if t.strip()]})
    return v


def case_path(runs: Path, case_id: str) -> Path:
    if not CODE_RE.fullmatch(case_id):
        raise ValueError("Study code: use letters, digits, - or _ (up to 40), never the child's name.")
    return runs / "cases" / f"{case_id}.json"


def load_case(runs: Path, case_id: str) -> Optional[Dict[str, object]]:
    import json
    p = case_path(runs, case_id)
    if not p.exists():
        return None
    c = json.loads(p.read_text(encoding="utf-8"))
    c["values"]["labs"] = {k: tuple(x) for k, x in c["values"].get("labs", {}).items()}
    c["values"]["genetic"] = [tuple(x) for x in c["values"].get("genetic", [])]
    c["values"]["treatments"] = [tuple(x) for x in c["values"].get("treatments", [])]
    return c


def save_case(runs: Path, values: Dict[str, object], step: int, run: str, urgency: str) -> None:
    """One JSON file per study code: the latest values and one line per saved step (date, run folder, urgency)."""
    import json
    case_id = str(values["id"])
    old = load_case(runs, case_id) or {"id": case_id, "visits": []}
    old["values"] = values
    old["visits"].append({"step": step, "date": datetime.now().strftime("%Y-%m-%d"), "run": run, "urgency": urgency})
    p = case_path(runs, case_id)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(old, indent=1, ensure_ascii=False), encoding="utf-8")


DELAY_COLUMNS = ["study_code", "age_first_visit_months", "first_visit", "referral_advised", "days_to_referral_advice",
                 "age_at_referral_advice_months", "referred", "days_advice_to_referral", "days_to_referral",
                 "genetic_diagnosis", "days_to_genetic_diagnosis", "scid_picture", "last_step", "last_urgency"]
SCID_AGE_MONTHS = 3.0  # MSD_SCID: transplant survival is highest when SCID is diagnosed by 3 months of age


def _days(a: Optional[str], b: Optional[str]) -> Optional[int]:
    if not a or not b:
        return None
    from datetime import date
    return (date.fromisoformat(b) - date.fromisoformat(a)).days


def case_delays(runs: Path) -> List[Dict[str, object]]:
    """One row per saved case: the dates of the first visit, of the tool's first 'refer now', of the actual referral
    and of a genetic diagnosis, and the days between them. Study codes and dates only, never a name."""
    import json
    rows = []
    for p in sorted((runs / "cases").glob("*.json")):
        c = json.loads(p.read_text(encoding="utf-8"))
        v, visits = c.get("values", {}), c.get("visits", [])
        if not visits:
            continue
        dates: Dict[str, str] = v.get("step_dates", {})
        when = lambda x: dates.get(str(x["step"])) or x["date"]
        first = min((when(x) for x in visits if x["step"] == 1), default=None) or min(when(x) for x in visits)
        advised, diagnosed, scid = None, None, False
        for x in visits:
            res_path = runs / str(x["run"]) / "result.json"
            res = json.loads(res_path.read_text(encoding="utf-8")) if res_path.exists() else {}
            refer = x["urgency"] == "urgent" or (res.get("gate") or {}).get("status") == "refer"
            if refer and (advised is None or when(x) < advised):
                advised = when(x)
            confirmed = (res.get("genetic_followup") or {}).get("outcome") == "confirmed"
            if confirmed and (diagnosed is None or when(x) < diagnosed):
                diagnosed = when(x)
            scid = scid or any(s["category"] == "scid_cid" and s["level"] == "strong" for s in res.get("suspected", []))
        try:
            age = float(v.get("age") or 0) * (12 if v.get("age_unit") == "years" else 1)
        except ValueError:
            age = 0.0
        to_advice = _days(first, advised)
        referred = v.get("referred_date") or None
        rows.append({"study_code": c["id"], "age_first_visit_months": round(age, 1), "first_visit": first,
                     "referral_advised": advised, "days_to_referral_advice": to_advice,
                     "age_at_referral_advice_months": round(age + to_advice / 30.44, 1) if to_advice is not None else None,
                     "referred": referred, "days_advice_to_referral": _days(advised, referred),
                     "days_to_referral": _days(first, referred), "genetic_diagnosis": diagnosed,
                     "days_to_genetic_diagnosis": _days(first, diagnosed), "scid_picture": scid,
                     "last_step": visits[-1]["step"], "last_urgency": visits[-1]["urgency"]})
    return rows


def delay_medians(rows: List[Dict[str, object]]) -> Dict[str, object]:
    from statistics import median
    out: Dict[str, object] = {"cases": len(rows)}
    for k in ("days_to_referral_advice", "days_advice_to_referral", "days_to_referral", "days_to_genetic_diagnosis"):
        vals = [r[k] for r in rows if r[k] is not None]
        out[k] = {"n": len(vals), "median": median(vals) if vals else None}  # type: ignore[type-var]
    scid = [r for r in rows if r["scid_picture"] and r["age_at_referral_advice_months"] is not None]
    out["scid_advised"] = len(scid)
    out["scid_advised_by_3_months"] = sum(r["age_at_referral_advice_months"] <= SCID_AGE_MONTHS for r in scid)  # type: ignore[operator]
    return out


def delays_csv(rows: List[Dict[str, object]]) -> str:
    import csv
    import io
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=DELAY_COLUMNS, lineterminator="\n")
    w.writeheader()
    w.writerows({k: ("" if r[k] is None else r[k]) for k in DELAY_COLUMNS} for r in rows)
    return buf.getvalue()


def summary_page(runs: Path) -> bytes:
    e = html.escape
    rows = case_delays(runs)
    m = delay_medians(rows)
    show = lambda x: "–" if x is None else str(x)
    stats = "".join(
        f"<tr><td>{e(label)}</td><td>{'–' if m[k]['median'] is None else format(m[k]['median'], 'g')}</td><td>{m[k]['n']}</td></tr>"  # type: ignore[index]
        for k, label in [("days_to_referral_advice", "First visit to the tool advising referral"),
                         ("days_advice_to_referral", "Referral advised to referral made"),
                         ("days_to_referral", "First visit to referral made"),
                         ("days_to_genetic_diagnosis", "First visit to genetic diagnosis")])
    cases = "".join(
        "<tr>" + "".join(f"<td>{e(show(r[k]))}</td>" for k in ("study_code", "age_first_visit_months", "first_visit",
                         "days_to_referral_advice", "age_at_referral_advice_months", "days_advice_to_referral",
                         "days_to_genetic_diagnosis")) + f"<td>{'yes' if r['scid_picture'] else ''}</td></tr>" for r in rows)
    body = f"""<header><h1>IEI Navigator</h1><small>Diagnostic delay · cases on this computer</small>
<div class='demos' style='margin-left:auto'><a class='btn ghost' href='/cases'>All cases</a><a class='btn ghost' href='/summary.csv'>Download CSV</a></div></header><main>
<div class='warn'>Research summary of the cases saved on this computer: study codes and dates only. Days are counted from the date given for each step.</div>
<fieldset><legend>Medians, in days ({m['cases']} cases)</legend><table class='cases'><tr><th>Interval</th><th>Median days</th><th>Cases with both dates</th></tr>{stats}</table>
<p class='note'>Infants with a SCID picture (closest match) where referral was advised: {m['scid_advised']}; advised by 3 months of age: {m['scid_advised_by_3_months']}. Transplant survival is highest when SCID is diagnosed by 3 months of age (MSD Manual, Severe Combined Immunodeficiency).</p></fieldset>
<fieldset><legend>Each case</legend><table class='cases'><tr><th>Study code</th><th>Age at first visit (months)</th><th>First visit</th><th>Days to referral advice</th><th>Age at referral advice (months)</th><th>Days from advice to referral</th><th>Days to genetic diagnosis</th><th>SCID picture</th></tr>{cases}</table>
<p class='note'>“Referral advised” is the first step the tool marked URGENT or ended with “Refer now”. “Referral made” is the date entered as referred. “Genetic diagnosis” is the first step 4 where the genetic result fits the picture.</p></fieldset></main>"""
    return page("IEI Navigator delays", body)


def cases_page(runs: Path, error: str = "") -> bytes:
    import json
    e = html.escape
    rows = []
    for p in sorted((runs / "cases").glob("*.json"), key=lambda x: x.stat().st_mtime, reverse=True):
        c = json.loads(p.read_text(encoding="utf-8"))
        last = c["visits"][-1] if c["visits"] else {}
        nxt = min(int(last.get("step", 0)) + 1, 4)
        rows.append(f"<tr><td><a href='/case?id={e(c['id'])}&step={nxt}'>{e(c['id'])}</a></td>"
                    f"<td>{e(str(last.get('step', '')))}: {e(nav.STEPS.get(int(last.get('step', 1)), ''))}</td>"
                    f"<td>{e(str(last.get('urgency', '')).upper())}</td><td>{e(str(last.get('date', '')))}</td>"
                    f"<td><a href='/run/{e(str(last.get('run', '')))}?case={e(c['id'])}'>last report</a></td></tr>")
    table = ("<table class='cases'><tr><th>Study code</th><th>Last step</th><th>Urgency</th><th>Date</th><th></th></tr>"
             + "".join(rows) + "</table>") if rows else "<p class='note'>No cases yet.</p>"
    steps = "".join(f"<li><b>{n}. {e(t)}</b>: {e(d)}</li>" for n, t, d in [
        (1, "First visit", "the child, signs, medicines. The tool lists the first tests to order (ESID step 1) and any safety alert."),
        (2, "First results", "blood count, immunoglobulins, HIV, albumin, urine. Secondary causes are ruled out; next tests suggested."),
        (3, "Immune tests", "lymphocyte subsets. The lymphocyte pattern and the genes to check."),
        (4, "Genetics", "the genetic result and what to do after it.")])
    body = f"""<header><h1>IEI Navigator</h1><small>Step-by-step cases · saved on this computer only</small>
<div class='demos' style='margin-left:auto'><a class='btn ghost' href='/summary'>Diagnostic delay</a><a class='btn ghost' href='/'>One-page form</a></div></header><main>
{f"<div class='err'>{e(error)}</div>" if error else ''}
<div class='warn'>Research tool, not a medical device. Use a study code, never the child’s name. Nothing leaves this computer.</div>
<fieldset><legend>Start or open a case</legend><form method='get' action='/case' class='find'>
<input type='text' name='id' required pattern='[A-Za-z0-9_\\-]{{1,40}}' placeholder='Study code, e.g. CLINIC-0001' aria-label='Study code'>
<button type='submit'>Open</button></form><ol class='note'>{steps}</ol>
<p class='note'>An urgent result at any step shows the referral letter at once: the steps never delay a referral.</p></fieldset>
<fieldset><legend>Cases on this computer</legend>{table}</fieldset></main>"""
    return page("IEI Navigator cases", body)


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
            cid = (q.get("case") or [""])[0]
            case = load_case(self.runs, cid) if CODE_RE.fullmatch(cid) else None
            full = (q.get("view") or [""])[0] == "full"
            return self.send(result_page(m.group(1), res, lang if lang in ("en", "fr", "ar") else "en", case, full))
        if u.path == "/cases":
            return self.send(cases_page(self.runs))
        if u.path == "/summary":
            return self.send(summary_page(self.runs))
        if u.path == "/summary.csv":
            return self.send(delays_csv(case_delays(self.runs)).encode("utf-8"), "text/csv; charset=utf-8")
        if u.path == "/case":
            cid = (q.get("id") or [""])[0].strip()
            if not CODE_RE.fullmatch(cid):
                return self.send(cases_page(self.runs, "Study code: use letters, digits, - or _ (up to 40), never the child's name."), code=400)
            case = load_case(self.runs, cid)
            visits = case["visits"] if case else []
            last = max([int(x["step"]) for x in visits] or [0])  # type: ignore[arg-type]
            try:
                step = int((q.get("step") or [str(min(last + 1, 4))])[0])
            except ValueError:
                step = 1
            step = step if step in nav.STEPS else 1
            if not case:
                step = 1
            values = case["values"] if case else {"id": cid}
            return self.send(form_page(values, step=step, visits=visits))  # type: ignore[arg-type]
        m = re.fullmatch(r"/files/([\w-]+)/((?:report|step_report|referral_letter)(?:\.(?:fr|ar))?\.html|result\.json)", u.path)
        if m and (self.runs / m.group(1) / m.group(2)).exists():
            ctype = "application/json" if m.group(2).endswith("json") else "text/html; charset=utf-8"
            return self.send((self.runs / m.group(1) / m.group(2)).read_bytes(), ctype)
        return self.send(b"Not found", "text/plain", 404)

    def do_POST(self):
        path = urlparse(self.path).path
        if path not in ("/triage", "/case"):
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
        step = None
        if path == "/case":
            values = values_from_fields(fields)
            try:
                case_path(self.runs, str(values["id"]))
                step = int((fields.get("case_step") or ["1"])[0])
                if step not in nav.STEPS:
                    raise ValueError("unknown step")
                old_case = load_case(self.runs, str(values["id"])) or {}
                dates = dict((old_case.get("values") or {}).get("step_dates", {}))  # type: ignore[union-attr]
                dates[str(step)] = (fields.get("step_date") or [""])[0].strip()
                values["step_dates"] = dates
            except ValueError as exc:
                return self.send(cases_page(self.runs, f"Could not save the case: {exc}"), code=400)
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
            prev = None
            if step is not None:  # compare with the case's last saved step
                old = load_case(self.runs, str(values["id"]))
                last = (old or {}).get("visits") or []
                src = self.runs / str(last[-1]["run"]) / "result.json" if last else None  # type: ignore[index]
                if src and src.exists():
                    prev = folder / "previous_result.json"
                    prev.write_bytes(src.read_bytes())
            res = nav.run(patient, labs, vcf, folder, ["iei_navigator.py", "--input", "patient.yaml"]
                          + (["--labs", "labs.csv"] if labs else []) + (["--vcf", vcf.name] if vcf else [])
                          + (["--genetic-result", gres.name] if gres else [])
                          + (["--previous", prev.name] if prev else [])
                          + ["--lang", "fr,ar", "--output", "."], ("fr", "ar"), gres, prev)
        except Exception as exc:  # show the problem on the form instead of a stack trace
            msg = f"Could not run the triage: {exc}"
            if step is not None:
                case = load_case(self.runs, str(values["id"]))
                return self.send(form_page(values, msg, step=step, visits=case["visits"] if case else []), code=400)
            return self.send(form_page(None, msg), code=400)
        location = f"/run/{stamp}"
        if step is not None:
            save_case(self.runs, values, step, stamp, str(res["urgency"]))
            location += f"?case={values['id']}"
        self.send_response(303)
        self.send_header("Location", location)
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
    ap.add_argument("--summary", action="store_true", help="print the diagnostic-delay table of the saved cases as CSV and stop")
    args = ap.parse_args(argv)
    if args.summary:
        sys.stdout.write(delays_csv(case_delays(args.output)))
        return 0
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
