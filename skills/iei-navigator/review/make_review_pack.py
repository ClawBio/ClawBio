#!/usr/bin/env python3
"""Build the clinician review pack from the skill's live data, so the reviewer sees exactly what the code uses.

    python review/make_review_pack.py

Writes review/clinician_review.html (to read, print or fill in) and review/review_items.csv (one row per item,
with empty decision columns). Rerun after any change to data/ or the script, and review again.
"""
from __future__ import annotations

import csv
import html
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SKILL = HERE.parent
sys.path.insert(0, str(SKILL))
import iei_navigator as nav  # noqa: E402

DECISION_COLS = ["decision (accept / change / unsure)", "proposed value", "comment"]

# Rules that live in code rather than in data files. Kept in step with iei_navigator.py by test_review_pack.
CODE_RULES = [
    ('delay_advice', 'Diagnostic delay', 'Referral advised = the first saved step marked URGENT; days counted from the step-1 date', '-', 'HEURISTIC'),
    ('delay_diagnosis', 'Diagnostic delay', 'Genetic diagnosis = the first step whose genetic result fits the picture (confirmed)', 'confirmed', 'ACMG2015'),
    ('delay_scid_age', 'Diagnostic delay', 'Infants with a SCID closest match: count those whose age when referral was advised is 3 months or less', '3 months', 'MSD_SCID'),
    ('ig_masked', 'Treatment log', "Immunoglobulin replacement started on or before the date of the step with an IgG result: note that the IgG mostly shows the infusion; at step 2 the gate is 'check first' (find a pre-infusion sample)", 'IVIG date <= step date', 'AAAAI_IVIG'),
    ('ig_no_baseline', 'Treatment log', 'Immunoglobulin replacement logged, step 2 or later and no IgG: ask for the pre-infusion result', '-', 'AAAAI_IVIG'),
    ('transfusion_t_cell', 'Treatment log', 'Blood transfusion logged for a child with a SCID/CID match (possible or closest) or T-cell evidence: tell the immunologist, check irradiation, irradiated components only until excluded', '-', 'BSH2020;MSD_SCID'),
    ('care_logged', 'Treatment log', 'Interim-care measures show the matching treatment log entries (data/treatments.csv, care_ids)', '-', 'HEURISTIC'),
    ('timeline', 'Case timeline', 'Each step adds its date, urgency, gate, closest match, results outside the range, lymphocyte pattern; treatments are listed by date; a redone step drops the later steps', '-', 'HEURISTIC'),
    ('gate_refer', 'Step gate', 'Any step before 4 with urgency URGENT: refer now, do not wait for the next step', 'urgent', 'PAI2014;ESID2012'),
    ('gate_wait1', 'Step gate', 'Step 1 always ends waiting for the first-line results', '-', 'ESID2012'),
    ('gate_step2', 'Step gate', 'Step 2: no lymphocyte count and no IgG: wait; a closest match: go to immune tests; low IgG with protein loss or medicines, or HIV infection: check the secondary cause first; any result outside the range or a possible match: go; otherwise immune tests not needed now', 'see rule', 'ESID2012;PATEL2019'),
    ('gate_step3', 'Step gate', 'Step 3: no CD3 count: wait; a lymphocyte pattern or a closest match: genetic testing indicated; otherwise not indicated by these results', 'see rule', 'ESID2012;IUIS2024'),
    ('gate_step4', 'Step gate', 'Step 4: no genetic result: wait; a result that fits (confirmed): done; any other: review with the immunologist and laboratory', 'confirmed', 'ACMG2015'),
    ('changes', 'Step changes', "Each step lists what changed since the case's previous step: urgency, matches moving to or from possible or closest, new results, new alerts, a new lymphocyte pattern, a new genetic verdict, new notes", '-', 'HEURISTIC'),
    ("antibody_cap_secondary", "Score cut-off", "Antibody deficiency cannot be the closest match when IgG is low and "
     "albumin is low, urine protein is 2+ or more, or the child takes steroids or other immune-suppressing medicine: it "
     "is capped at 'possible' with a note to rule out protein loss or the medicine", "albumin low or urine 2+",
     "ESID2012;PATEL2019"),
    ("protein_loss_test", "Next test", "Low IgG with albumin or urine protein not yet known adds 'Albumin and urine protein'",
     "$", "ESID2012;PATEL2019"),
    ("ftt_parallel", "Context note", "Infant under 12 months with failure to thrive: note to do immune tests in parallel "
     "with tests for other causes", "note only", "ESID2012"),
    ("scid_cap_hiv", "Score cut-off", "SCID/CID cannot be the closest match when the child has HIV infection: it is capped "
     "at 'possible', safety alerts still apply, the HIV test is not listed again, and HLA typing is not suggested", "possible",
     "MSD_LYMPHOPENIA"),
    ("context_heu", "Context note", "HIV-exposed, uninfected: note on more severe infections in the first year and less "
     "maternal antibody, and that lymphocyte ranges come from HIV-unexposed children", "note only", "ABURAYA2016;SHEARER2003"),
    ("context_sam", "Context note", "Severe acute malnutrition: note that lymphocyte counts, IgG and IgM are usually not low, "
     "and the vaccine antibody test is marked hard to read until recovery; scores are not changed", "note only",
     "RYTTER2014;WHO_SAM2013"),
    ("context_mam", "Context note", "Moderate malnutrition: note that vaccine antibody responses are usually intact",
     "note only", "RYTTER2014"),
    ("score_strong", "Score cut-off", "A category is 'strong' (shown as 'closest match') at a total score of 6 or more", "6", "HEURISTIC"),
    ("score_possible", "Score cut-off", "A category is 'possible' at 3 to 5, 'weak' at 1 to 2", "3", "HEURISTIC"),
    ("scid_cap", "Score cut-off", "SCID/CID cannot be the closest match when a measured lymphocyte count is normal for age: "
     "it is capped at 'possible', T-cell alerts are not given, and a note asks for lymphocyte subsets before MMR or "
     "other live vaccines", "capped at possible", "HAGUE1994;SHEARER2003;HEURISTIC"),
    ("tests_possible", "Next tests", "All tests for the closest-match categories; for other possible categories only the "
     "cheap tests ($ and $$), so a second pattern is still tested", "$ and $$", "HEURISTIC"),
    ("tests_order", "Next tests", "Within the same cost the HIV test is listed first; a repeat neutrophil count is shown "
     "only when neutrophils are low or not measured, and CD18 testing only when delayed cord separation is ticked",
     "HIV first; triggers", "HEURISTIC"),
    ("report_wording", "Report wording", "Levels are shown as 'closest match', 'possible match', 'weak match'; raw scores "
     "are kept in result.json but not shown; with no match the report says no pattern matched and never that an IEI "
     "is unlikely", "wording", "HEURISTIC"),
    ("urg_scid", "Urgency", "URGENT when infant lymphocytopenia (< 3.0 x10^9/L, under 2 years) occurs with any of: failure to "
     "thrive, persistent thrush, chronic diarrhoea, sibling infant death, BCG complication", "urgent",
     "MSD_SCID;MSD_LYMPHOPENIA;HAGUE1994"),
    ("urg_hlh", "Urgency", "URGENT whenever the HLH clinical picture is ticked, before labs", "urgent", "HLH2004"),
    ("urg_anc", "Urgency", "URGENT when neutrophils are below 0.5 x10^9/L", "urgent", "PCH_NEUTROPENIA;PIR_NEUTROPENIA;MSD_NEUTROPENIA"),
    ("urg_jmf", "Urgency", "HIGH at two or more Jeffrey Modell warning signs", "high", "JMF"),
    ("urg_high_feat", "Urgency", "HIGH for any of: BCG complication, mycobacterial infection, HSV encephalitis, invasive "
     "pyogenic infection with low CRP, neisserial infection, pancytopenia, invasive fungal infection, "
     "lymphoproliferation with cytopenias", "high", "HEURISTIC"),
    ("urg_igg", "Urgency", "HIGH when IgG is below the 2.5th percentile for age; ROUTINE for low IgA or IgM", "high", "PIZA2026"),
    ("bicytopenia", "Lab rule", "Two or more of Hb < 90 g/L, platelets < 100, neutrophils < 1.0 x10^9/L adds 2 points to "
     "immune dysregulation and bone marrow failure, urgency HIGH", "2 points", "HLH2004"),
    ("ig_weights", "Lab rule", "Low IgG adds 3 points to antibody deficiency; low IgA or IgM adds 1", "3 / 1", "HEURISTIC"),
    ("alert_live_t", "Safety alert", "No live vaccines (BCG, rotavirus, OPV, MMR, varicella, yellow fever) fires when "
     "lymphocytes are low for age, or SCID/CID is 'strong' and no lymphocyte count was given", "-",
     "WHO_BCG2018;CDC_ROTA2010;CDC_T81"),
    ("alert_irradiated", "Safety alert", "Irradiated cellular blood components: same trigger as above", "-", "BSH2020"),
    ("alert_refer_scid", "Safety alert", "Refer now to paediatric immunology: same trigger plus infant lymphocytopenia, or "
     "'strong' SCID/CID under 12 months", "-", "MSD_SCID"),
    ("alert_hlh", "Safety alert", "Same-day referral for suspected HLH", "-", "HLH2004"),
    ("alert_lad_chs", "Safety alert", "No live vaccines at all when delayed cord separation or partial albinism is ticked",
     "-", "CDC_T81"),
    ("alert_bact", "Safety alert", "No live bacterial vaccines (BCG, Ty21a) when MSMD or phagocyte defect is 'possible' or "
     "'strong'", "-", "CDC_T81;WHO_BCG2018"),
    ("alert_complement", "Safety alert", "Complement: live vaccines allowed; pneumococcal, Hib, MenACWY from 2 months, MenB "
     "from 10 years", "-", "CDC_T81;ACIP_MEN2020"),
    ("alert_asplenia", "Safety alert", "Asplenia: pneumococcal, meningococcal, Hib; no LAIV", "-", "CDC_T81"),
    ("alert_antibody", "Safety alert", "Antibody deficiency 'possible' or 'strong': avoid OPV, BCG and other listed live "
     "vaccines; use IPV", "-", "CDC_T81"),
    ("note_danc", "Note", "Duffy-null note shown for mild or moderate low neutrophils in a child without HLH, pancytopenia, "
     "bicytopenia or a 'strong' phagocyte picture", "-", "DANC2023"),
    ("var_phenotype", "Variant score", "Phenotype fit adds min(category score, 6) // 2, so at most 3 points", "0-3", "HEURISTIC"),
    ("var_ar_hom", "Variant score", "Homozygous in an autosomal recessive gene +3; parents related +1; inside a run of "
     "homozygosity +2", "+3 / +1 / +2", "HEURISTIC"),
    ("var_xl", "Variant score", "Hemizygous X-linked in a boy +3; heterozygous in a dominant gene +2", "+3 / +2", "HEURISTIC"),
    ("var_impact", "Variant score", "VEP impact HIGH +2, MODERATE +1; ClinVar pathogenic or likely pathogenic +3", "+2 / +1 / +3",
     "HEURISTIC"),
    ("var_af", "Variant score", "gnomAD allele frequency above 1% subtracts 4", "0.01 / -4", "HEURISTIC"),
    ("var_ba1", "Variant score", "Allele frequency above 5% (ACMG BA1): benign by frequency, listed after every other "
     "variant", "0.05", "ACMG2015"),
    ("var_clinvar_benign", "Variant score", "ClinVar benign or likely benign subtracts 3", "-3", "HEURISTIC"),
]

QUESTIONS = [
    ("Children over 2 years use the adult lymphocytopenia cut-off (1.0 x10^9/L). Should there be an age-specific cut-off "
     "for 2 to 5 years?"),
    ("IgG, IgA and IgM cut-offs come from a Brazilian cohort (Piza 2026). Are they acceptable for African "
     "children, or does your lab use other ranges?"),
    "IgA has no cut-off from 1 to 11 months, because low IgA is normal at that age. Do you agree?",
    "Is 'strong' at 6 points and 'possible' at 3 points the right balance between missed cases and over-referral?",
    "Should HLH be URGENT on the clinical picture alone, before any lab result?",
    ("Are the live-vaccine alerts (from CDC Table 8-1 and WHO BCG 2018) consistent with your national schedule, "
     "for example where BCG and OPV are given at birth?"),
    "Are the next tests realistic and correctly ordered by cost in your setting? Which ones are not available?",
    "Is any common presentation in your patients missing from the 42 features?",
]


def sources() -> dict:
    out = {}
    for line in (SKILL / "data" / "sources.md").read_text(encoding="utf-8").splitlines():
        p = [x.strip() for x in line.strip().strip("|").split("|")]
        if len(p) == 3 and p[0] not in ("source_id", "---") and p[0]:
            out[p[0]] = p[1]
    return out


def items() -> list:
    rows = []
    for r in nav.read_csv("lab_rules.csv"):
        age = f"{r['age_min_months']}-{r['age_max_months']} months"
        rows.append({"id": r["rule_id"], "section": "Lab threshold", "item": f"{r['flag_label']} ({age}); adds "
                     f"{r['weight']} to {r['category']}, urgency {r['urgency']}", "current": f"< {r['below']} {r['unit']}",
                     "source": r["source_id"]})
    for r in nav.read_csv("lab_reference.csv"):
        sex = f", {r['sex']}" if r["sex"] else ""
        rng = (f"{r['low']}-{r['high']}" if r["low"] and r["high"] else f">= {r['low']}" if r["low"] else f"<= {r['high']}")
        rows.append({"id": f"ref_{r['analyte']}_{r['age_min_months']}_{r['age_max_months']}{('_' + r['sex']) if r['sex'] else ''}",
                     "section": "Reference range (shown in the report)",
                     "item": f"{nav.LAB_LABEL[r['analyte']]} at {r['age_min_months']}-{r['age_max_months']} months{sex}: "
                     f"{r['basis']}", "current": f"{rng} x10^9/L" if nav.LAB_UNIT[r['analyte']] == "cells/µL" else f"{rng} {nav.LAB_UNIT[r['analyte']]}",
                     "source": r["source_id"]})
    for test in sorted({t for ts in nav.NEXT_TESTS.values() for _, t in ts}):
        res = nav.test_resource(test)
        rows.append({"id": "where_" + re.sub(r"\W+", "_", test.lower())[:40].strip("_"), "section": "Where a test can be done",
                     "item": test, "current": "no lab needed" if res == "none" else res if res != "reference" else "reference lab",
                     "source": "HEURISTIC"})
    for r in nav.read_csv("first_line.csv"):
        rows.append({"id": r["order_id"], "section": "First-visit order (step 1)", "item": r["test"],
                     "current": f"when: {r['when'].replace('_', ' ')}; lab: {r['resource']}", "source": r["source_id"]})
    for r in nav.read_csv("scid_phenotypes.csv"):
        extra = f"; same B-cell pattern, NK not stated: {r['nk_not_stated'].replace(';', ', ')}" if r["nk_not_stated"] else ""
        rows.append({"id": f"pattern_{r['b_cells']}_b_{r['nk_cells']}_nk", "section": "Lymphocyte pattern (low CD3 T cells)",
                     "item": f"{r['pattern']}: B cells {r['b_cells']}, NK cells {r['nk_cells']} (low = below 10th centile)",
                     "current": f"genes: {r['genes'].replace(';', ', ')}{extra}", "source": r["source_id"]})
    for r in nav.read_csv("ig_reference.csv"):
        rows.append({"id": f"{r['analyte']}_{r['age_min_months']}_{r['age_max_months']}", "section": "Immunoglobulin cut-off",
                     "item": f"{r['analyte']} low at {r['age_min_months']}-{r['age_max_months']} months (n={r['n']})",
                     "current": f"< {r['p2_5_g_per_l']} g/L" if r["p2_5_g_per_l"] else "no cut-off", "source": r["source_id"]})
    for rid, sec, text, cur, src in CODE_RULES:
        rows.append({"id": rid, "section": sec, "item": text, "current": cur, "source": src})
    for r in nav.read_csv("features.csv"):
        w = ", ".join(f"{c} {r[c]}" for c in nav.CATEGORIES if int(r[c] or 0))
        rows.append({"id": r["feature_id"], "section": "Feature weights", "item": r["label"]
                     + (" (warning sign)" if r["warning_sign"] == "yes" else ""), "current": w, "source": r["source_id"]})
    for cat, tests in nav.NEXT_TESTS.items():
        for i, (cost, t) in enumerate(tests, 1):
            rows.append({"id": f"test_{cat}_{i}", "section": "Next tests", "item": f"{nav.CATEGORIES[cat]}: {t}",
                         "current": cost, "source": nav.TEST_SOURCES.get(t, "HEURISTIC")})
    for k, v in nav.ROH.items():
        rows.append({"id": f"roh_{k}", "section": "Runs of homozygosity", "item": k.replace("_", " "), "current": str(v),
                     "source": "AUTOMAP2021"})
    for r in nav.read_csv("interim_care.csv"):
        when = "always" if not r["condition"] else "only if " + r["condition"].replace(";", " and ").replace("_", " ")
        rows.append({"id": r["care_id"], "section": "While waiting for results (treatment, no doses)",
                     "item": r["text"], "current": f"{r['category'].replace(';', ', ')}; {when}", "source": r["source_id"]})
    for r in nav.read_csv("genetic_followup.csv"):
        when = r["outcome"].replace(";", ", ")
        scope = "; ".join(x for x in (r["category"].replace(";", ", "), r["genes"].replace(";", ", "),
                                       ("not " + r["except_genes"].replace(";", ", ")) if r["except_genes"] else "",
                                       r["inheritance"]) if x)
        rows.append({"id": r["followup_id"], "section": "After the genetic result", "item": r["text"],
                     "current": f"outcome {when}" + (f"; {scope}" if scope else ""), "source": r["source_id"]})
    return rows


def translations() -> list:
    fr, ar = (json.loads((SKILL / "data" / "i18n" / f"{l}.json").read_text(encoding="utf-8")) for l in ("fr", "ar"))
    rows = [(k, fr["strings"][k], ar["strings"].get(k, "")) for k in fr["strings"]]
    rows += [(f"[template] {k}", v, ar["templates"].get(k, "")) for k, v in fr["templates"].items()]
    return rows


def main() -> None:
    rows, src = items(), sources()
    with (HERE / "review_items.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["id", "section", "item", "current value", "source"] + DECISION_COLS)
        for r in rows:
            w.writerow([r["id"], r["section"], r["item"], r["current"], r["source"], "", "", ""])
    with (HERE / "translation_review.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["english", "french", "arabic", "french ok? (yes / fix)", "arabic ok? (yes / fix)", "correction"])
        for en, f, a in translations():
            w.writerow([en, f, a, "", "", ""])

    e = html.escape
    sections, body = [], []
    for r in rows:
        if r["section"] not in sections:
            sections.append(r["section"])
    for sec in sections:
        trs = "".join(
            f"<tr><td><code>{e(r['id'])}</code></td><td>{e(r['item'])}</td><td><b>{e(r['current'])}</b></td>"
            f"<td><small>{'<br>'.join(e(s) + ': ' + e(src.get(s, '?')) for s in r['source'].split(';'))}</small></td>"
            f"<td class=box>&#9744; accept<br>&#9744; change<br>&#9744; unsure</td><td class=write></td></tr>"
            for r in rows if r["section"] == sec)
        body.append(f"<h2>{e(sec)}</h2><table><tr><th>ID</th><th>Item</th><th>Current</th><th>Source</th><th>Decision</th>"
                    f"<th>Proposed value or comment</th></tr>{trs}</table>")
    tr_rows = "".join(f"<tr><td>{e(en)}</td><td>{e(f)}</td><td dir=rtl lang=ar>{e(a)}</td></tr>" for en, f, a in translations())
    qs = "".join(f"<li>{e(q)}<div class=line></div></li>" for q in QUESTIONS)
    page = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>IEI Navigator: clinician review of cut-offs</title>
<style>body{{font:14px/1.5 system-ui,sans-serif;max-width:1100px;margin:0 auto;padding:24px;color:#10223a}}
h1{{font-size:26px;margin-bottom:4px}}h2{{font-size:18px;margin-top:32px;border-bottom:2px solid #10223a}}
table{{border-collapse:collapse;width:100%}}td,th{{border:1px solid #c9d6e2;padding:5px;vertical-align:top;text-align:left}}
th{{background:#eef3f8}}.box{{white-space:nowrap;font-size:12px}}.write{{min-width:180px}}.line{{border-bottom:1px solid #999;height:28px}}
.note{{background:#fff6e5;border-left:4px solid #e65100;padding:8px 14px}}code{{font-size:12px}}
@media print{{h2{{page-break-before:auto}}tr{{page-break-inside:avoid}}}}</style></head><body>
<h1>IEI Navigator: clinician review of cut-offs</h1>
<p>Skill version {nav.VERSION}. {len(rows)} items generated from the live data files. Please mark each item, answer the
questions, and sign at the end. The same items are in <code>review_items.csv</code> for spreadsheet use.</p>
<p class=note>Thresholds marked with a guideline source were checked against that source by the skill author. Items marked
<b>HEURISTIC</b> are the author's own choices and have not been validated. This review is what turns them into clinically
endorsed defaults. Until it is signed, the skill is a research prototype.</p>
<h2>Questions for the reviewer</h2><ol>{qs}</ol>
{''.join(body)}
<h2>Translation review (French and Arabic)</h2>
<p>For a native-speaking clinician. Mark corrections in <code>translation_review.csv</code>.</p>
<table><tr><th>English</th><th>Français</th><th>العربية</th></tr>{tr_rows}</table>
<h2>Sign-off</h2><table><tr><th>Name</th><th>Specialty and institution</th><th>Country</th><th>Sections reviewed</th><th>Date</th>
<th>Signature</th></tr>{'<tr>' + '<td class=line></td>' * 6 + '</tr>'}{'<tr>' + '<td class=line></td>' * 6 + '</tr>'}</table>
</body></html>"""
    (HERE / "clinician_review.html").write_text(page, encoding="utf-8")
    print(f"{len(rows)} review items, {len(translations())} translation rows -> review/")


if __name__ == "__main__":
    main()
