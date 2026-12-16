#!/usr/bin/env python3
"""IEI Navigator: triage of suspected inborn errors of immunity in children.

Takes what a clinic has (clinical signs, a blood count, immunoglobulins, optionally
an annotated VCF) and writes an urgency level, suspected IUIS-style categories,
the cheapest next tests, a targeted gene list and live-vaccine/blood-product alerts.

Standard library only. Research and triage support tool, not a medical device.

Usage:
    python iei_navigator.py --input patient.yaml [--labs labs.csv] [--vcf variants.vcf] --output out/
    python iei_navigator.py --demo [scid|msmd|antibody|hlh|fmf] --output out/
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import html
import json
import math
import os
import re
import shlex
import sys
from datetime import date, datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

VERSION = "0.1.0"
HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
DEMO = HERE / "demo"
DEMOS = {
    "scid": ("synthetic_scid_infant.yaml", "synthetic_scid_infant_labs.csv", "synthetic_scid_infant.vcf"),
    "msmd": ("synthetic_msmd_child.yaml", "synthetic_msmd_child_labs.csv", None),
    "antibody": ("synthetic_antibody_child.yaml", "synthetic_antibody_child_labs.csv", None),
    "hlh": ("synthetic_hlh_infant.yaml", "synthetic_hlh_infant_labs.csv", None),
    "fmf": ("synthetic_fmf_child.yaml", "synthetic_fmf_child_labs.csv", None),
}
CATEGORIES = {
    "scid_cid": "Severe or combined T- and B-cell immunodeficiency (SCID/CID)",
    "syndromic_cid": "Combined immunodeficiency with syndromic features",
    "antibody": "Predominantly antibody deficiency",
    "phagocyte": "Phagocyte defect (number or function)",
    "msmd": "Mendelian susceptibility to mycobacterial disease (MSMD)",
    "dysregulation": "Disease of immune dysregulation",
    "innate": "Defect of intrinsic or innate immunity",
    "autoinflammatory": "Autoinflammatory disorder",
    "complement": "Complement deficiency",
    "bone_marrow_failure": "Bone marrow failure",
}
URGENCY_ORDER = ["none", "routine", "high", "urgent"]
DISCLAIMER = ("ClawBio is a research tool, not a medical device. This triage supports referral "
              "and test ordering; a clinician makes every clinical decision.")

# Tests with a published source; every other test in NEXT_TESTS is the author's choice (HEURISTIC).
TEST_SOURCES = {
    "TREC count (T-cell receptor excision circles), the newborn screening test for SCID, where available": "DVORAK2023",
    "Maternal T cells in the child's blood (maternal engraftment), which can make the T-cell count look normal": "DVORAK2023",
}

BA1_AF = 0.05  # ACMG 2015 BA1: allele frequency above 5% is stand-alone evidence that a variant is benign

NEXT_TESTS = {
    "scid_cid": [
        ("$", "Repeat full blood count with differential"),
        ("$", "HIV test, to exclude acquired immunodeficiency"),
        ("$$", "IgG, IgA, IgM against age-specific ranges"),
        ("$$", "Lymphocyte subsets by flow cytometry: CD3, CD4, CD8, CD19, CD16/56"),
        ("$$$", "Naive T cells (CD45RA) and T-cell proliferation to mitogens at a reference lab"),
        ("$$$", "TREC count (T-cell receptor excision circles), the newborn screening test for SCID, where available"),
        ("$$$", "Maternal T cells in the child's blood (maternal engraftment), which can make the T-cell count look normal"),
        ("$$$$", "Targeted SCID/CID gene panel (see gene_panel.tsv)"),
    ],
    "syndromic_cid": [
        ("$", "Platelet count and platelet size on the blood film"),
        ("$", "Serum calcium; echocardiogram if heart murmur"),
        ("$", "IgE level"),
        ("$$", "22q11.2 deletion test (FISH or MLPA)"),
        ("$$$$", "Targeted gene panel (see gene_panel.tsv)"),
    ],
    "antibody": [
        ("$", "HIV test, to exclude acquired immunodeficiency"),
        ("$$", "IgG, IgA, IgM against age-specific ranges"),
        ("$$", "Antibody response to vaccines already given (tetanus, pneumococcal)"),
        ("$$", "B-cell count (CD19)"),
        ("$$$$", "Targeted antibody-deficiency gene panel (see gene_panel.tsv)"),
    ],
    "phagocyte": [
        ("$", "Repeat neutrophil count two or three times over weeks"),
        ("$$", "NBT or DHR test for chronic granulomatous disease"),
        ("$$", "CD18 expression by flow cytometry if cord separation was delayed"),
        ("$$$$", "Targeted phagocyte gene panel (see gene_panel.tsv)"),
    ],
    "msmd": [
        ("$", "HIV test, to exclude acquired immunodeficiency"),
        ("$$", "Culture or PCR of the lesion to identify BCG or other mycobacteria"),
        ("$$$", "IFN-gamma/IL-12 axis testing at a reference lab"),
        ("$$$$", "Targeted MSMD gene panel (see gene_panel.tsv)"),
    ],
    "dysregulation": [
        ("$", "Full blood count, ferritin, fasting triglycerides and fibrinogen (HLH-2004 criteria)"),
        ("$$$", "Soluble CD25 (sIL-2R) and NK-cell function or CD107a degranulation at a reference lab"),
        ("$$$", "FOXP3 and regulatory T cells if IPEX is suspected; double-negative T cells if ALPS is suspected"),
        ("$$$$", "Targeted immune dysregulation gene panel (see gene_panel.tsv)"),
    ],
    "innate": [
        ("$", "Blood film for Howell-Jolly bodies if asplenia is suspected"),
        ("$$", "Abdominal ultrasound for spleen size and position"),
        ("$$", "Culture and species identification from any deep fungal infection"),
        ("$$$$", "Targeted innate immunity gene panel (see gene_panel.tsv)"),
    ],
    "autoinflammatory": [
        ("$", "Fever diary over several attacks"),
        ("$", "CRP or ESR during an attack and again when well"),
        ("$$$", "MEFV gene test if attacks fit familial Mediterranean fever"),
        ("$$$$", "Targeted autoinflammatory gene panel (see gene_panel.tsv)"),
    ],
    "complement": [
        ("$", "C3 and C4"),
        ("$$", "CH50 (classical) and AH50 (alternative pathway) function"),
        ("$$", "C1-inhibitor level and function if there is angioedema"),
        ("$$$$", "Complement gene panel (see gene_panel.tsv)"),
    ],
    "bone_marrow_failure": [
        ("$", "Full blood count, reticulocytes and blood film"),
        ("$$$", "Chromosome breakage test with DEB and/or MMC for Fanconi anaemia"),
        ("$$$", "Telomere length in lymphocytes for dyskeratosis congenita"),
        ("$$$$", "Bone marrow failure gene panel (see gene_panel.tsv)"),
    ],
}


# ---------------------------------------------------------------- input parsing
def parse_simple_yaml(text: str) -> Dict[str, Any]:
    """Parse the flat YAML subset used by patient files: `key: value` and `key:` + `- item` lists."""
    try:  # use PyYAML when it is installed
        import yaml  # type: ignore
        data = yaml.safe_load(text)
        return data if isinstance(data, dict) else {}
    except ImportError:
        pass
    out: Dict[str, Any] = {}
    current: Optional[str] = None
    for raw in text.splitlines():
        line = raw.split(" #")[0].rstrip() if not raw.lstrip().startswith("#") else ""
        if not line.strip():
            continue
        stripped = line.strip()
        if stripped.startswith("- ") and current:
            if not isinstance(out.get(current), list):
                out[current] = []
            out[current].append(_scalar(stripped[2:].strip()))
            continue
        if ":" in stripped:
            key, _, val = stripped.partition(":")
            key, val = key.strip(), val.strip()
            current = key
            out[key] = _scalar(val) if val else []
    return out


def _scalar(v: str) -> Any:
    v = v.strip().strip('"').strip("'")
    low = v.lower()
    if low in ("yes", "true"):
        return True
    if low in ("no", "false"):
        return False
    if low in ("", "unknown", "null", "~"):
        return None
    try:
        return int(v)
    except ValueError:
        try:
            return float(v)
        except ValueError:
            return v


# HIV exposure and nutrition: context the clinician gives, so findings are not misread (see context_notes).
HIV_STATUS = {"unknown": "HIV status not known", "unexposed": "HIV-unexposed (mother HIV-negative)",
              "exposed_uninfected": "HIV-exposed, uninfected (mother HIV-positive, child HIV-negative)",
              "infected": "Child has HIV infection"}
NUTRITION = {"unknown": "Nutrition not assessed", "none": "No malnutrition", "moderate": "Moderate acute malnutrition",
             "severe": "Severe acute malnutrition (WHO: weight-for-height below -3 z, MUAC below 115 mm, or "
                       "bilateral oedema)"}
# What the clinic can do itself. Each next test needs one of these; tests without one go to a reference lab.
RESOURCES = {"fbc": "Full blood count and blood film", "hiv": "HIV test",
             "biochem": "Biochemistry and inflammation markers (CRP, ferritin, calcium, C3, C4)",
             "ig": "Immunoglobulins (IgG, IgA, IgM, IgE) and vaccine antibodies",
             "flow": "Flow cytometry (lymphocyte subsets, CD18)", "micro": "Culture and PCR for infections",
             "imaging": "Ultrasound and echocardiogram", "genetic": "Gene panel, sequencing or targeted gene test"}


# Step-by-step mode (iei_app.py case file): which visit this is, and the first results that rule out secondary causes.
STEPS = {1: "First visit", 2: "First results", 3: "Immune tests", 4: "Genetics"}
ALBUMIN = ("unknown", "normal", "low")  # as the lab reports it against its own range
URINE_PROTEIN = ("unknown", "negative", "trace", "1+", "2+", "3+")  # dipstick
HIV_TEST = ("unknown", "negative", "positive")
MEDICINES = {"steroids": "Long-term or high-dose steroids",
             "immunosuppressants": "Other immune-suppressing medicine (for example rituximab or chemotherapy)"}


TREATMENT_STATUS = {"started": "Started", "stopped": "Stopped", "given": "Given"}


def treatments() -> Dict[str, Dict[str, str]]:
    """The treatments a case can log (data/treatments.csv): no doses, no free text."""
    return {r["treatment_id"]: r for r in read_csv("treatments.csv")}


def _iso_date(v: Any, what: str) -> str:
    try:
        d = date.fromisoformat(str(v).strip())
    except ValueError:
        raise ValueError(f"{what}: give the date as YYYY-MM-DD (got '{v}')")
    if d.isoformat() > run_date():
        raise ValueError(f"{what}: {d.isoformat()} is in the future")
    return d.isoformat()


def load_treatments(raw: Any) -> List[Dict[str, str]]:
    """`treatments:` lines like `immunoglobulin 2026-12-10 started` (status: started, stopped or given)."""
    if isinstance(raw, str):
        raw = [x.strip() for x in raw.strip("[]").split(",") if x.strip()]
    known = treatments()
    out = []
    for item in raw or []:
        parts = str(item).split()
        if len(parts) not in (2, 3) or parts[0] not in known:
            raise ValueError(f"treatments: '{item}' should be '<treatment> <YYYY-MM-DD> [started|stopped|given]' "
                             f"with a treatment from {', '.join(known)}")
        status = parts[2] if len(parts) == 3 else "started"
        if status not in TREATMENT_STATUS:
            raise ValueError(f"treatments: status must be started, stopped or given (got '{status}')")
        out.append({"treatment": parts[0], "date": _iso_date(parts[1], f"treatments: {parts[0]}"), "status": status})
    return sorted(out, key=lambda t: t["date"])


def load_patient(path: Path) -> Dict[str, Any]:
    p = parse_simple_yaml(path.read_text(encoding="utf-8"))
    if p.get("age_months") is None:
        raise ValueError("patient file needs age_months")
    p["age_months"] = float(p["age_months"])
    feats = p.get("features") or []
    if isinstance(feats, str):  # "features: []" or a single inline value
        feats = [f.strip() for f in feats.strip("[]").split(",") if f.strip()]
    p["features"] = [str(f) for f in feats]
    for key, allowed in (("hiv", HIV_STATUS), ("malnutrition", NUTRITION)):
        v = str(p.get(key) or "unknown").strip().lower()
        if v not in allowed:
            raise ValueError(f"{key} must be one of {', '.join(allowed)} (got '{v}')")
        p[key] = v
    for key, allowed in (("albumin", ALBUMIN), ("urine_protein", URINE_PROTEIN), ("hiv_test", HIV_TEST)):
        v = str(p.get(key) or "unknown").strip().lower()
        if v not in allowed:
            raise ValueError(f"{key} must be one of {', '.join(allowed)} (got '{v}')")
        p[key] = v
    if p["hiv_test"] == "positive":
        p["hiv"] = "infected"  # a positive test settles the status
    meds = p.get("medicines") or []
    if isinstance(meds, str):
        meds = [m.strip() for m in meds.strip("[]").split(",") if m.strip()]
    bad = [m for m in meds if m not in MEDICINES]
    if bad:
        raise ValueError(f"medicines: unknown {', '.join(map(str, bad))} (use {', '.join(MEDICINES)})")
    p["medicines"] = [str(m) for m in meds]
    if p.get("step") is not None:
        try:
            p["step"] = int(p["step"])
        except (TypeError, ValueError):
            p["step"] = 0
        if p["step"] not in STEPS:
            raise ValueError("step must be 1, 2, 3 or 4")
    p["step_date"] = _iso_date(p["step_date"], "step_date") if p.get("step_date") else run_date()
    p["treatments"] = load_treatments(p.get("treatments"))
    p["referred_date"] = _iso_date(p["referred_date"], "referred_date") if p.get("referred_date") else None
    avail = p.get("available")
    if avail is not None:
        if isinstance(avail, str):
            avail = [a.strip() for a in avail.strip("[]").split(",") if a.strip()]
        bad = [a for a in avail if a not in RESOURCES]
        if bad:
            raise ValueError(f"available: unknown resource {', '.join(map(str, bad))} (use {', '.join(RESOURCES)})")
        p["available"] = [str(a) for a in avail]
    return p


UNIT_TO_E9L = {"10^9/l": 1.0, "x10^9/l": 1.0, "10e9/l": 1.0, "cells/ul": 0.001, "cells/µl": 0.001,
               "/ul": 0.001, "/µl": 0.001, "/mm3": 0.001, "cells/mm3": 0.001, "10^3/ul": 1.0, "10^3/µl": 1.0}
UNIT_TO_GL = {"g/l": 1.0, "mg/dl": 0.01}
# Upper limits of a plausible result after conversion. A value above them almost always means the wrong unit
# (for example 850 cells/µL entered as 850 x10^9/L), so it is refused rather than scored.
PLAUSIBLE_MAX = {"ALC": 300.0, "ANC": 300.0, "WBC": 500.0, "PLT": 3000.0, "HB": 250.0, "IgG": 60.0, "IgA": 20.0, "IgM": 30.0,
                 "CD3": 100.0, "CD4": 100.0, "CD8": 100.0, "CD19": 100.0, "NK": 100.0}
# Lymphocyte subsets by flow cytometry (absolute counts); CD16/56 is entered as NK.
SUBSETS = {"CD3": "CD3", "CD4": "CD4", "CD8": "CD8", "CD19": "CD19", "NK": "NK", "CD16/56": "NK", "CD16/CD56": "NK",
           "CD56": "NK"}


def load_labs(path: Optional[Path]) -> Tuple[Dict[str, float], List[str]]:
    """Read test,value,unit rows; return values in 10^9/L (cells) or g/L (immunoglobulins)."""
    labs: Dict[str, float] = {}
    warnings: List[str] = []
    if not path:
        return labs, warnings
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            test = (row.get("test") or "").strip().upper()
            unit = (row.get("unit") or "").strip().lower().replace(" ", "")
            try:
                val = float(row.get("value", ""))
            except ValueError:
                val = float("nan")
            if not math.isfinite(val) or val < 0:  # "nan", "inf" and negative counts parse as floats but are not results
                warnings.append(f"Skipped {test}: value is not a number")
                continue
            if test in ("ALC", "ANC", "PLT", "WBC"):
                factor = UNIT_TO_E9L.get(unit)
            elif test in SUBSETS:
                factor = UNIT_TO_E9L.get(unit)
                test = SUBSETS[test]
            elif test in ("HB", "HGB"):
                factor = {"g/l": 1.0, "g/dl": 10.0}.get(unit)
                test = "HB"
            elif test in ("IGG", "IGA", "IGM"):
                factor = UNIT_TO_GL.get(unit)
                test = "Ig" + test[2]
            else:
                warnings.append(f"Skipped unknown test {test}")
                continue
            if factor is None:
                warnings.append(f"Skipped {test}: unit '{row.get('unit')}' not recognised")
                continue
            v = round(val * factor, 4)
            limit = PLAUSIBLE_MAX.get(test)
            if limit is not None and v > limit:
                warnings.append(f"Skipped {test}: {val:g} {row.get('unit')} is not a plausible value; check the unit")
                continue
            labs[test] = v
    return labs, warnings


def read_csv(name: str) -> List[Dict[str, str]]:
    return read_csv_path(DATA / name)


def read_csv_path(path: Path) -> List[Dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def read_genes() -> List[Dict[str, str]]:
    """IUIS 2024 genes, one row per gene and category (built by data/build_gene_list.py)."""
    lines = [l for l in (DATA / "iei_genes.tsv").read_text(encoding="utf-8").splitlines() if l and not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def gene_index() -> Dict[str, List[Dict[str, str]]]:
    """Map every symbol and alias to its gene-category rows."""
    idx: Dict[str, List[Dict[str, str]]] = {}
    for g in read_genes():
        for sym in [g["gene"]] + [a for a in g.get("aliases", "").split(",") if a]:
            idx.setdefault(sym, []).append(g)
    return idx


# ---------------------------------------------------------------- triage
def triage(patient: Dict[str, Any], labs: Dict[str, float]) -> Dict[str, Any]:
    age = patient["age_months"]
    scores = {c: 0 for c in CATEGORIES}
    reasons: Dict[str, List[str]] = {c: [] for c in CATEGORIES}
    fired: List[Dict[str, Any]] = []
    unknown = []
    feats = {r["feature_id"]: r for r in read_csv("features.csv")}
    warning_signs = 0
    for f in patient["features"]:
        row = feats.get(f)
        if not row:
            unknown.append(f)
            continue
        if row["warning_sign"] == "yes":
            warning_signs += 1
        for c in CATEGORIES:
            w = int(row.get(c) or 0)
            if w:
                scores[c] += w
                reasons[c].append(row["label"])
        fired.append({"rule": f, "label": row["label"], "source": row["source_id"]})

    urgency = "none"
    lab_flags: List[Dict[str, Any]] = []
    for r in read_csv("lab_rules.csv"):
        v = labs.get(r["analyte"])
        if v is None or not (float(r["age_min_months"]) <= age <= float(r["age_max_months"]) + 0.999):
            continue
        if v < float(r["below"]):
            # neutropenia rules are graded: only the most severe one fires
            if r["analyte"] in ("ANC", "CD3") and any(fl["analyte"] == r["analyte"] for fl in lab_flags):
                continue
            scores[r["category"]] += int(r["weight"])
            reasons[r["category"]].append(f"{r['flag_label']} (measured {v:g} {r['unit']})")
            flag = {"rule": r["rule_id"], "analyte": r["analyte"], "value": v, "label": r["flag_label"],
                    "urgency": r["urgency"], "source": r["source_id"]}
            lab_flags.append(flag)
            fired.append(flag)
            urgency = _max_urgency(urgency, r["urgency"])

    for ig in read_csv("ig_reference.csv"):
        v = labs.get(ig["analyte"])
        if v is None or not ig["p2_5_g_per_l"]:
            continue
        if float(ig["age_min_months"]) <= age < float(ig["age_max_months"]) + 1 and v < float(ig["p2_5_g_per_l"]):
            label = (f"{ig['analyte']} {v:g} g/L is below the 2.5th percentile for age "
                     f"({float(ig['p2_5_g_per_l']):g} g/L)")
            scores["antibody"] += 3 if ig["analyte"] == "IgG" else 1
            reasons["antibody"].append(label)
            flag = {"rule": f"{ig['analyte'].lower()}_low", "analyte": ig["analyte"], "value": v, "label": label,
                    "urgency": "high" if ig["analyte"] == "IgG" else "routine", "source": ig["source_id"]}
            lab_flags.append(flag)
            fired.append(flag)
            urgency = _max_urgency(urgency, flag["urgency"])

    # cytopenia in two or more lines, HLH-2004 thresholds: Hb < 90 g/L (< 100 g/L under 4 weeks), platelets < 100,
    # neutrophils < 1.0 x10^9/L
    hb_cut = 100 if age < 1 else 90
    low_lines = [n for n, k, cut in (("haemoglobin", "HB", hb_cut), ("platelets", "PLT", 100), ("neutrophils", "ANC", 1.0))
                 if labs.get(k) is not None and labs[k] < cut]
    if len(low_lines) >= 2:
        names = ", ".join(low_lines[:-1]) + " and " + low_lines[-1]
        label = "Low " + names + " (cytopenia in two or more lines, HLH-2004 thresholds)"
        for c in ("dysregulation", "bone_marrow_failure"):
            scores[c] += 2
            reasons[c].append(label)
        flag = {"rule": "bicytopenia", "analyte": "CBC", "value": len(low_lines), "label": label,
                "urgency": "high", "source": "HLH2004"}
        lab_flags.append(flag)
        fired.append(flag)
        urgency = _max_urgency(urgency, "high")

    # urgency from the combined picture
    infant_lymphopenia = any(fl["rule"] == "alc_infant" for fl in lab_flags)
    scid_signs = {"failure_to_thrive", "persistent_thrush", "chronic_diarrhoea", "sibling_infant_death", "bcg_complication"}
    if infant_lymphopenia and scid_signs & set(patient["features"]):
        urgency = "urgent"
        fired.append({"rule": "scid_pattern", "label": "Infant lymphocytopenia together with a SCID presenting sign",
                      "source": "MSD_SCID;MSD_LYMPHOPENIA;HAGUE1994"})
    if warning_signs >= 2:
        urgency = _max_urgency(urgency, "high")
        fired.append({"rule": "jmf_two_signs", "label": f"{warning_signs} of the 10 warning signs (two or more: evaluate)",
                      "source": "JMF"})
    if max(scores.values()) > 0:
        urgency = _max_urgency(urgency, "routine")
    high_features = {"bcg_complication", "mycobacterial_infection", "hsv_encephalitis", "invasive_pyogenic_low_crp",
                     "neisserial_infection", "pancytopenia", "invasive_fungal", "lymphoproliferation_cytopenias"}
    if high_features & set(patient["features"]):
        urgency = _max_urgency(urgency, "high")
    if "hlh_features" in patient["features"]:
        urgency = "urgent"
        fired.append({"rule": "hlh_pattern", "label": "Clinical picture of haemophagocytic lymphohistiocytosis",
                      "source": "HLH2004"})

    # A measured lymphocyte count that is normal for age makes classic SCID less likely: signs alone cannot make
    # SCID/CID the closest match then. It stays "possible" (Omenn syndrome, MHC class II deficiency) so subsets are asked for.
    alc_normal = ("ALC" in labs and not any(f["analyte"] == "ALC" for f in lab_flags)
                  and not any(f["analyte"] == "CD3" for f in lab_flags))  # low T cells despite a normal total count
    suspected = []
    for c, s in scores.items():
        if s <= 0:
            continue
        level = "strong" if s >= 6 else "possible" if s >= 3 else "weak"
        capped = c == "scid_cid" and level == "strong" and alc_normal
        if c == "antibody" and level == "strong" and secondary_igg(patient, lab_flags):
            level = "possible"
            reasons[c].append(SECONDARY_IGG_REASON)
            fired.append({"rule": "antibody_capped_secondary", "label": SECONDARY_IGG_REASON, "source": "ESID2012;PATEL2019"})
        if c == "scid_cid" and level == "strong" and patient.get("hiv") == "infected":
            level = "possible"
            reasons[c].append(HIV_CAP_REASON)
            fired.append({"rule": "scid_capped_hiv", "label": HIV_CAP_REASON, "source": "MSD_LYMPHOPENIA"})
        if capped:
            level = "possible"
            reasons[c].append(SCID_CAP_REASON)
            fired.append({"rule": "scid_capped_normal_alc", "label": SCID_CAP_REASON, "source": "HAGUE1994;SHEARER2003"})
        suspected.append({"category": c, "name": CATEGORIES[c], "score": s, "level": level, "reasons": reasons[c],
                          "capped": capped})
    rank = {"strong": 0, "possible": 1, "weak": 2}
    suspected.sort(key=lambda x: (rank[x["level"]], -x["score"]))

    return {
        "urgency": urgency,
        "warning_signs": warning_signs,
        "suspected": suspected,
        "lab_flags": lab_flags,
        "rules_fired": fired,
        "unknown_features": unknown,
        "alerts": safety_alerts(patient, suspected, lab_flags, labs),
        "notes": context_notes(patient, lab_flags, suspected, labs),
        "first_line": first_line_orders(patient, suspected, labs),
        "next_tests": next_tests(suspected, labs, patient, lab_flags),
        "interim_care": interim_care(patient, suspected, lab_flags, labs),
        "lab_results": lab_results(patient, labs),
        "lymphocyte_pattern": lymphocyte_pattern(patient, labs, lab_flags),
    }


LAB_ORDER = ["ALC", "ANC", "PLT", "HB", "IgG", "IgA", "IgM", "CD3", "CD4", "CD8", "CD19", "NK"]
LAB_LABEL = {"ALC": "Lymphocytes", "ANC": "Neutrophils", "PLT": "Platelets", "HB": "Haemoglobin",
             "IgG": "IgG", "IgA": "IgA", "IgM": "IgM", "CD3": "CD3 T cells", "CD4": "CD4 T cells", "CD8": "CD8 T cells",
             "CD19": "CD19 B cells", "NK": "NK cells (CD16/56)"}
LAB_UNIT = {"ALC": "x10^9/L", "ANC": "x10^9/L", "PLT": "x10^9/L", "HB": "g/L", "IgG": "g/L", "IgA": "g/L", "IgM": "g/L",
            "CD3": "cells/µL", "CD4": "cells/µL", "CD8": "cells/µL", "CD19": "cells/µL", "NK": "cells/µL"}
DISPLAY_FACTOR = {"cells/µL": 1000}  # subsets are scored in 10^9/L but read by clinicians in cells/µL
PATTERN_SENTENCES = {
    "T−B+NK−": "T cells low, B cells present, NK cells low (below the 10th centile for age).",
    "T−B+NK+": "T cells low, B cells and NK cells present.",
    "T−B−NK+": "T cells and B cells low (below the 10th centile for age), NK cells present.",
    "T−B−NK−": "T cells, B cells and NK cells all low (below the 10th centile for age).",
}
PATTERN_NOTE = ("A guide for reading the gene panel, not a diagnosis: maternal T cells can raise the T-cell count, and "
                "leaky SCID and Omenn syndrome can have T cells.")


def lymphocyte_pattern(patient, labs, lab_flags) -> Optional[Dict[str, object]]:
    """With low CD3 T cells and measured B and NK cells: the SCID pattern (T-B+NK-, ...) and the genes IUIS 2024
    lists for it (data/scid_phenotypes.csv). B and NK count as low below the 10th centile for age."""
    if not any(f["analyte"] == "CD3" for f in lab_flags) or "CD19" not in labs or "NK" not in labs:
        return None
    flags = {x["test"]: x["flag"] for x in lab_results(patient, {k: labs[k] for k in ("CD19", "NK")})}
    b = "low" if flags.get("CD19") == "below 10th centile" else "normal"
    nk = "low" if flags.get("NK") == "below 10th centile" else "normal"
    row = next(r for r in read_csv("scid_phenotypes.csv") if r["b_cells"] == b and r["nk_cells"] == nk)
    return {"pattern": row["pattern"], "genes": row["genes"].split(";"),
            "nk_not_stated": [g for g in row["nk_not_stated"].split(";") if g], "source": row["source_id"]}


def lab_results(patient, labs) -> List[Dict[str, object]]:
    """Each lab value with its reference for the child's age (data/lab_reference.csv, ig_reference.csv). Display only:
    scoring uses the cut-offs in lab_rules.csv and the 2.5th percentile in ig_reference.csv."""
    age, sex = patient["age_months"], patient.get("sex")
    refs = [dict(r, low=r["low"], high=r["high"]) for r in read_csv("lab_reference.csv")]
    refs += [{"analyte": r["analyte"], "age_min_months": r["age_min_months"], "age_max_months": r["age_max_months"],
              "sex": "", "low": r["p2_5_g_per_l"], "high": r["p97_5_g_per_l"],
              "basis": "2.5th–97.5th centile" if r["p2_5_g_per_l"] else "97.5th centile",
              "source_id": r["source_id"]} for r in read_csv("ig_reference.csv")]
    out = []
    for test in sorted(labs, key=lambda t: LAB_ORDER.index(t) if t in LAB_ORDER else len(LAB_ORDER)):
        v = labs[test]
        ref = next((r for r in refs if r["analyte"] == test
                    and float(r["age_min_months"]) <= age < float(r["age_max_months"]) + 1
                    and r["sex"] in ("", sex)), None)
        k = DISPLAY_FACTOR.get(LAB_UNIT.get(test, ""), 1)
        v = round(v * k, 4)
        low = round(float(ref["low"]) * k, 4) if ref and ref["low"] else None
        high = round(float(ref["high"]) * k, 4) if ref and ref["high"] else None
        flag = "low" if low is not None and v < low else "high" if high is not None and v > high else ""
        if flag and ref and ref["basis"].startswith("10th"):
            flag = {"low": "below 10th centile", "high": "above 90th centile"}[flag]
        out.append({"test": test, "value": v, "unit": LAB_UNIT.get(test, ""), "low": low, "high": high,
                    "basis": ref["basis"] if ref else "", "flag": flag, "source": ref["source_id"] if ref else ""})
    return out


def lab_num(v: float, T: "Translator", unit: str = "") -> str:
    """A cell count keeps one decimal (9.0, 1.0); 140 g/L or 450 x10^9/L stay whole. Decimal mark per language."""
    text = f"{v:.1f}" if unit == "x10^9/L" and v < 100 and float(v).is_integer() else f"{v:g}"
    return text.replace(".", T.templates.get("decimal", "."))


def ref_text(x: Dict[str, object], T: "Translator", inline: bool = False) -> str:
    """The reference column: '3.9-9.0 (10th-90th centile)', '>= 1.0 (lower limit)', or why there is none."""
    num = lambda v: lab_num(v, T, x["unit"])
    if x["low"] is None and x["high"] is None:
        return T("No reference for this age")
    rng = (f"{num(x['low'])}–{num(x['high'])}" if x["low"] is not None and x["high"] is not None
           else f"≥ {num(x['low'])}" if x["low"] is not None else f"≤ {num(x['high'])}")
    return f"{rng}; {T(x['basis'])}" if inline else f"{rng} ({T(x['basis'])})"


LEVEL_LABEL = {"strong": "closest match", "possible": "possible match", "weak": "weak match"}
NO_MATCH = ("No pattern matched. This does not rule out an inborn error of immunity: if you are still concerned, "
            "refer to a paediatric immunologist.")
MATCH_NOTE = ("Pattern match, not a diagnosis: the sign weights are the author's choices, listed in the clinician "
              "review pack for validation.")


def panels_by_category(r) -> List[Tuple[str, List[str]]]:
    """The gene panel split per category, in the order of the suspected list."""
    cats = {}
    for g in read_genes():
        cats.setdefault(g["category"], []).append(g["gene"])
    shown = [s for s in r["suspected"] if s["category"] in {g for g in r.get("gene_panel_categories", [])}]
    return [(s["name"], sorted(set(cats.get(s["category"], [])))) for s in shown]


SECONDARY_IGG_REASON = ("Low IgG may be secondary (protein loss or medicines): antibody deficiency stays a possible "
                        "match until this is ruled out")


def protein_loss(patient) -> bool:
    return patient.get("albumin") == "low" or patient.get("urine_protein") in ("2+", "3+")


def secondary_igg(patient, lab_flags) -> bool:
    """A low IgG that protein loss or medicines could explain (ESID: rule these out before antibody deficiency)."""
    igg_low = any(f["analyte"] == "IgG" for f in lab_flags)
    return igg_low and (protein_loss(patient) or bool(patient.get("medicines")))


HIV_CAP_REASON = ("Child has HIV infection, which can itself cause low T cells and these infections: SCID/CID stays "
                  "a possible match, not the closest")
SCID_CAP_REASON = ("Lymphocyte count normal for age: classic SCID less likely, so this stays a possible match "
                   "(Omenn syndrome and MHC class II deficiency can have normal counts)")


def _max_urgency(a: str, b: str) -> str:
    return a if URGENCY_ORDER.index(a) >= URGENCY_ORDER.index(b) else b


def safety_alerts(patient: Dict[str, Any], suspected: List[Dict[str, Any]], lab_flags, labs) -> List[Dict[str, str]]:
    cats = {s["category"]: s["level"] for s in suspected}
    alerts: List[Dict[str, str]] = []
    # T-cell alerts need T-cell evidence: low lymphocytes, or a strong SCID/CID picture.
    # Recurrent infections alone (antibody-type picture) do not trigger them.
    # A measured, normal lymphocyte count does not exclude combined immunodeficiency, but then the
    # SCID alerts wait for lymphocyte subsets (see notes) instead of firing on clinical signs alone.
    t_cell = t_cell_evidence(suspected, lab_flags, labs)
    if t_cell:
        alerts.append({"alert": "Give no live vaccines (BCG, rotavirus, oral polio, MMR, varicella, yellow fever) "
                                "until T-cell immunity has been checked.",
                       "source": "WHO_BCG2018;CDC_ROTA2010;CDC_T81"})
        alerts.append({"alert": "If a transfusion is needed, use irradiated cellular blood components while tests are "
                                "under way; follow local policy on CMV-safe components.",
                       "source": "BSH2020"})
    if t_cell and (any(f["rule"] in ("alc_infant", "cd3_typical_scid") for f in lab_flags)
                   or (cats.get("scid_cid") == "strong" and patient["age_months"] < 12)):
        alerts.append({"alert": "Refer now to paediatric immunology. Survival after transplant for SCID was 94% when the "
                                "transplant was done at 3.5 months of age or younger.",
                       "source": "PAI2014"})
    feats = set(patient["features"])
    if "hlh_features" in feats:
        alerts.insert(0, {"alert": "Suspected HLH is life-threatening: refer the same day to a paediatric haematology or "
                                   "immunology centre and check ferritin, triglycerides and fibrinogen now.",
                          "source": "HLH2004"})
    lad_or_chs = {"delayed_cord_separation", "partial_albinism"} & feats
    if not t_cell and lad_or_chs:
        alerts.append({"alert": "Give no live vaccines, bacterial or viral: leukocyte adhesion deficiency and "
                                "Chediak-Higashi syndrome are listed with all live vaccines contraindicated.",
                       "source": "CDC_T81"})
    elif not t_cell and (cats.get("msmd") in ("strong", "possible") or cats.get("phagocyte") in ("strong", "possible")):
        alerts.append({"alert": "Give no live bacterial vaccines (BCG, oral typhoid Ty21a). Do not revaccinate with BCG.",
                       "source": "CDC_T81;WHO_BCG2018"})
    if cats.get("complement") in ("strong", "possible"):
        alerts.append({"alert": "Complement deficiency does not contraindicate live vaccines. Give pneumococcal, Hib and "
                                "meningococcal vaccines (MenACWY from 2 months; MenB from 10 years), per national schedule.",
                       "source": "CDC_T81;ACIP_MEN2020"})
    if "asplenia" in feats:
        alerts.append({"alert": "Absent spleen: give pneumococcal, meningococcal and Hib vaccines; do not give live "
                                "attenuated influenza vaccine (LAIV).",
                       "source": "CDC_T81"})
    if not t_cell and cats.get("antibody") in ("strong", "possible"):
        alerts.append({"alert": "Until assessed, avoid oral polio vaccine, BCG and the other live vaccines listed for "
                                "severe antibody deficiency; use inactivated polio vaccine.",
                       "source": "CDC_T81"})
    return alerts


def context_notes(patient, lab_flags, suspected, labs) -> List[Dict[str, str]]:
    notes = []
    scid = next((x for x in suspected if x["category"] == "scid_cid"), None)
    if scid and scid.get("capped"):
        notes.append({"note": "Lymphocytes are normal for age, so no T-cell alerts are given. This does not rule out a "
                              "combined immunodeficiency: check lymphocyte subsets before MMR, varicella or any other "
                              "live vaccine.", "source": "MSD_SCID;HAGUE1994;SHEARER2003"})
    if patient.get("consanguinity") is True:
        notes.append({"note": "Parents are related: autosomal recessive disorders are more likely, so homozygous "
                              "variants are ranked higher in VCF mode.", "source": "IUIS2024"})
    anc = [f for f in lab_flags if f["analyte"] == "ANC" and f["rule"] != "anc_severe"]
    unwell = {"hlh_features", "pancytopenia"} & set(patient["features"]) or any(f["rule"] == "bicytopenia" for f in lab_flags)
    if anc and not unwell and not any(s["category"] == "phagocyte" and s["level"] == "strong" for s in suspected):
        notes.append({"note": "Mild or moderate low neutrophils in a well child can be a Duffy-null associated "
                              "neutrophil count. This depends on genotype, not ancestry; repeat the count before "
                              "labelling it neutropenia.", "source": "DANC2023"})
    hiv, nut = patient.get("hiv", "unknown"), patient.get("malnutrition", "unknown")
    igg_low = any(f["analyte"] == "IgG" for f in lab_flags)
    if igg_low and protein_loss(patient):
        notes.append({"note": "Low IgG with low albumin or protein in the urine: IgG may be lost through the kidneys or gut. "
                              "Rule out protein loss before calling this antibody deficiency; children who lose IgG often "
                              "still make specific antibodies.", "source": "ESID2012;PATEL2019"})
    if igg_low and patient.get("medicines"):
        notes.append({"note": "Low IgG in a child on steroids or other immune-suppressing medicine can be caused by the "
                              "medicine. Rule this out before calling it antibody deficiency.", "source": "ESID2012;PATEL2019"})
    if any(f["analyte"] == "ANC" for f in lab_flags) and patient.get("medicines"):
        notes.append({"note": "Low neutrophils in a child on medicines: consider the medicine as a cause before a "
                              "phagocyte disorder.", "source": "ESID2012"})
    if "failure_to_thrive" in patient["features"] and patient["age_months"] < 12:
        notes.append({"note": "Infant with failure to thrive: do the immune tests in parallel with tests for other causes, "
                              "not after them. Delay in diagnosing SCID greatly reduces survival after transplant.",
                      "source": "ESID2012"})
    if hiv == "infected":
        notes.append({"note": "Child has HIV infection: low lymphocyte and CD4 counts and many of these infections can be "
                              "caused by HIV itself. An inborn error is not excluded; consider it if the picture does not "
                              "fit HIV or persists once HIV is controlled.", "source": "MSD_LYMPHOPENIA"})
    elif hiv == "exposed_uninfected":
        notes.append({"note": "HIV-exposed, uninfected: these babies have more severe infections in the first year than "
                              "unexposed babies, and in many settings receive less maternal antibody across the placenta, "
                              "which can lower IgG in the first months. The lymphocyte ranges in this report come from "
                              "HIV-unexposed children.", "source": "ABURAYA2016;SHEARER2003"})
    if nut == "severe":
        notes.append({"note": "Severe acute malnutrition shrinks the thymus and weakens the Mantoux skin test and vaccine "
                              "antibody responses, but in most studies lymphocyte counts, IgG and IgM were not low. Do not "
                              "put a low lymphocyte count or low IgG down to malnutrition alone; read vaccine responses "
                              "after nutritional recovery.", "source": "RYTTER2014;WHO_SAM2013"})
    elif nut == "moderate":
        notes.append({"note": "Moderate malnutrition: vaccine antibody responses were intact in most studies, so a poor "
                              "response is not explained by moderate malnutrition.", "source": "RYTTER2014"})
    if any(f["analyte"] == "ALC" for f in lab_flags) and hiv != "infected":
        notes.append({"note": "Exclude HIV infection, malnutrition and acute viral illness as causes of a low "
                              "lymphocyte count; repeat the count when the child is well.", "source": "MSD_LYMPHOPENIA"})
    notes += treatment_notes(patient, lab_flags, suspected, labs)
    return notes


IG_AFTER_INFUSION = ("Immunoglobulin replacement was started before this IgG result: the level mostly shows the "
                     "infusion, so it cannot show whether the child makes antibodies, and vaccine responses cannot be "
                     "judged. Use a result from a sample taken before the first infusion if there is one.")
IG_NO_BASELINE = ("Immunoglobulin replacement was started and no IgG is recorded: if blood was taken before the first "
                  "infusion, enter that result.")
TRANSFUSION_T_CELL = ("A blood transfusion is logged for a child who may have a T-cell immunodeficiency: tell the "
                      "immunologist and check whether it was irradiated, because non-irradiated blood can cause "
                      "graft-versus-host disease. Give only irradiated cellular blood components until a T-cell "
                      "immunodeficiency is excluded.")


def ig_masked(patient, labs) -> bool:
    """IgG entered at a step dated on or after the first immunoglobulin infusion."""
    first = [t["date"] for t in patient.get("treatments", []) if t["treatment"] == "immunoglobulin" and t["status"] != "stopped"]
    return "IgG" in labs and bool(first) and min(first) <= patient.get("step_date", run_date())


def treatment_notes(patient, lab_flags, suspected, labs) -> List[Dict[str, str]]:
    """What the treatment log changes in reading the results (AAAAI_IVIG, BSH2020)."""
    logged = {t["treatment"] for t in patient.get("treatments", [])}
    notes = []
    if ig_masked(patient, labs):
        notes.append({"note": IG_AFTER_INFUSION, "source": "AAAAI_IVIG"})
    elif "immunoglobulin" in logged and "IgG" not in labs and (patient.get("step") or 0) >= 2:
        notes.append({"note": IG_NO_BASELINE, "source": "AAAAI_IVIG"})
    scid = any(s["category"] == "scid_cid" and s["level"] != "weak" for s in suspected)
    if "transfusion" in logged and (scid or t_cell_evidence(suspected, lab_flags, labs)):
        notes.append({"note": TRANSFUSION_T_CELL, "source": "BSH2020;MSD_SCID"})
    return notes


INTERIM_NOTE = "For the treating specialist to confirm. No doses are given: follow local protocols."


def t_cell_evidence(suspected, lab_flags, labs) -> bool:
    """Low lymphocytes, or a strong SCID/CID picture with no lymphocyte count: the gate for T-cell measures."""
    cats = {s["category"]: s["level"] for s in suspected}
    return (any(f["analyte"] in ("ALC", "CD3") for f in lab_flags)
            or (cats.get("scid_cid") == "strong" and "ALC" not in labs))


def interim_care(patient: Dict[str, Any], suspected: List[Dict[str, Any]], lab_flags=(), labs=None) -> List[Dict[str, str]]:
    """First-line measures while confirmatory and genetic results are pending (data/interim_care.csv)."""
    if not suspected:
        return []
    cats = {s["category"] for s in focus(suspected)}
    feats = set(patient["features"])
    conditions = {
        "": True,
        "t_cell": t_cell_evidence(suspected, lab_flags, labs or {}),
        "bcg": patient.get("bcg_given") is True or "bcg_complication" in feats,
        "hlh": "hlh_features" in feats,
        "asplenia": "asplenia" in feats,
        "periodic_fever": "periodic_fever" in feats,
        "no_hiv": patient.get("hiv") != "infected",
    }
    out = []
    for r in read_csv("interim_care.csv"):
        wanted = set(r["category"].split(";"))
        if ("all" in wanted or wanted & cats) and all(conditions.get(c, False) for c in r["condition"].split(";")):
            out.append({"id": r["care_id"], "care": r["text"], "category": r["category"],
                        "source": r["source_id"], "evidence": r["evidence"]})
    known = treatments()
    for item in out:  # what the treatment log already records for this measure
        item["logged"] = [t for t in patient.get("treatments", []) if item["id"] in known[t["treatment"]]["care_ids"].split(";")]
    return out


def treatment_text(t: Dict[str, str], T: "Translator") -> str:
    return f"{T(TREATMENT_STATUS[t['status']])}: {T(treatments()[t['treatment']]['label'])}"


def care_text(c: Dict[str, Any], T: "Translator") -> str:
    logged = "; ".join(f"{treatment_text(t, T)} {t['date']}" for t in c.get("logged", []))
    return T(c["care"]) + (f" [{T('In the treatment log')}: {logged}]" if logged else "")


# ---------------------------------------------------------------- after the genetic result
CLASSES = {"pathogenic": "pathogenic", "p": "pathogenic", "likely pathogenic": "likely pathogenic",
           "lp": "likely pathogenic", "vus": "uncertain significance", "uncertain significance": "uncertain significance",
           "uncertain": "uncertain significance", "likely benign": "likely benign", "lb": "likely benign",
           "benign": "benign", "b": "benign", "negative": "negative", "none": "negative"}
ZYGOSITY = {"homozygous": 2, "compound heterozygous": 2, "heterozygous": 1, "hemizygous": 1}
FOLLOWUP_NOTE = ("For the treating specialist and a clinical geneticist to confirm. The tool checks the result against "
                 "the inheritance pattern and the clinical picture; it does not reclassify variants.")
VERDICTS = {
    "confirmed": "Genetic diagnosis: the result fits the inheritance pattern and the clinical picture.",
    "mismatch": "Harmful variant that does not fit the clinical picture.",
    "one_hit": "One harmful variant in a recessive gene: not enough for a diagnosis on its own.",
    "xl_carrier": "One variant in an X-linked gene in a girl: usually a carrier.",
    "vus": "Variant of uncertain significance: not a diagnosis.",
    "negative": "No harmful variant found: an inborn error of immunity is not ruled out.",
    "not_iuis": "Harmful variant in a gene outside the IUIS 2024 tables.",
}


def load_genetic_result(path: Path) -> Tuple[List[Dict[str, str]], List[str]]:
    """Read gene,classification,zygosity rows from the lab report. Two heterozygous rows in one gene count as two hits.
    A row that cannot be read stops the run: a skipped row must never turn into a negative result."""
    rows, seen = [], 0
    for n, r in enumerate(read_csv_path(path), 2):
        r = {k.strip().lower(): (v or "").strip() for k, v in r.items() if k}
        if not any(r.values()):
            continue
        seen += 1
        cls = CLASSES.get(r.get("classification", "").lower().replace("_", " "))
        zyg = r.get("zygosity", "").lower().replace("_", " ")
        gene = r.get("gene", "").upper()
        if cls is None:
            raise ValueError(f"genetic result line {n}: classification '{r.get('classification', '')}' is not one of "
                             "pathogenic, likely pathogenic, uncertain significance, likely benign, benign, negative")
        if cls == "negative":
            continue
        if not gene or zyg not in ZYGOSITY:
            raise ValueError(f"genetic result line {n}: give the gene and a zygosity (homozygous, heterozygous, "
                             "hemizygous, compound heterozygous)")
        rows.append({"gene": gene, "classification": cls, "zygosity": zyg})
    if not seen:
        raise ValueError("genetic result file is empty: write 'none,negative,' for a negative test")
    return rows, []


def _judge_gene(gene: str, variants: List[Dict[str, str]], patient, suspected) -> Dict[str, Any]:
    hits = sum(ZYGOSITY[v["zygosity"]] for v in variants if v["classification"] in ("pathogenic", "likely pathogenic"))
    entries = gene_index().get(gene, [])
    if not entries:
        return {"gene": gene, "outcome": "not_iuis" if hits else "vus", "category": "", "inheritance": ""}
    suspected_cats = [s["category"] for s in suspected]
    entry = next((e for c in suspected_cats for e in entries if e["category"] == c), entries[0])
    inh = set(entry["inheritance"].split(";"))
    out = {"gene": entry["gene"], "category": entry["category"], "inheritance": entry["inheritance"]}
    if not hits:
        return {**out, "outcome": "vus" if any(v["classification"] == "uncertain significance" for v in variants) else "negative"}
    hemi = any(v["zygosity"] == "hemizygous" for v in variants)
    if inh == {"XL"} and not hemi and hits < 2 and patient.get("sex") != "male":
        return {**out, "outcome": "xl_carrier"}
    if inh == {"AR"} and hits < 2:
        return {**out, "outcome": "one_hit"}
    fits = entry["category"] in suspected_cats
    return {**out, "outcome": "confirmed" if fits else "mismatch"}


ORDER = ["confirmed", "xl_carrier", "one_hit", "mismatch", "not_iuis", "vus", "negative"]


def genetic_followup(patient, suspected, variants: List[Dict[str, str]]) -> Dict[str, Any]:
    by_gene: Dict[str, List[Dict[str, str]]] = {}
    for v in variants:
        by_gene.setdefault(v["gene"], []).append(v)
    judged = [_judge_gene(g, vs, patient, suspected) for g, vs in by_gene.items()]
    best = min(judged, key=lambda j: ORDER.index(j["outcome"])) if judged else \
        {"gene": "", "category": "", "inheritance": "", "outcome": "negative"}
    actions = []
    for r in read_csv("genetic_followup.csv"):
        outs, cats = set(r["outcome"].split(";")), set(filter(None, r["category"].split(";")))
        genes, skip = set(filter(None, r["genes"].split(";"))), set(filter(None, r["except_genes"].split(";")))
        if not ("all" in outs or best["outcome"] in outs):
            continue
        if (cats and best["category"] not in cats) or (genes and best["gene"] not in genes) or best["gene"] in skip:
            continue
        if r["inheritance"] and r["inheritance"] not in best["inheritance"].split(";"):
            continue
        actions.append({"id": r["followup_id"], "action": r["text"], "source": r["source_id"], "evidence": r["evidence"],
                        "specific": bool(cats or genes or r["inheritance"])})
    actions.sort(key=lambda a: not a.pop("specific"))  # gene- and category-specific steps first, stable otherwise
    return {**best, "verdict": VERDICTS[best["outcome"]], "variants": variants, "genes_judged": judged,
            "actions": actions}


def focus(suspected) -> List[Dict[str, Any]]:
    """Categories to act on: the strong ones if any, else the possible ones, else all."""
    for level in ("strong", "possible"):
        picked = [s for s in suspected if s["level"] == level]
        if picked:
            return picked
    return list(suspected)


# A test listed here is shown only when its trigger is present (patient, lab flags, labs).
TEST_RESOURCE = {
    "Repeat full blood count with differential": "fbc", "HIV test, to exclude acquired immunodeficiency": "hiv",
    "IgG, IgA, IgM against age-specific ranges": "ig", "IgE level": "ig",
    "Antibody response to vaccines already given (tetanus, pneumococcal)": "ig",
    "Lymphocyte subsets by flow cytometry: CD3, CD4, CD8, CD19, CD16/56": "flow", "B-cell count (CD19)": "flow",
    "CD18 expression by flow cytometry if cord separation was delayed": "flow",
    "Platelet count and platelet size on the blood film": "fbc", "Repeat neutrophil count two or three times over weeks": "fbc",
    "Blood film for Howell-Jolly bodies if asplenia is suspected": "fbc", "Full blood count, reticulocytes and blood film": "fbc",
    "Full blood count, ferritin, fasting triglycerides and fibrinogen (HLH-2004 criteria)": "biochem",
    "Serum calcium; echocardiogram if heart murmur": "biochem", "CRP or ESR during an attack and again when well": "biochem",
    "C3 and C4": "biochem", "Culture or PCR of the lesion to identify BCG or other mycobacteria": "micro",
    "Culture and species identification from any deep fungal infection": "micro",
    "Abdominal ultrasound for spleen size and position": "imaging", "Fever diary over several attacks": "none",
    "22q11.2 deletion test (FISH or MLPA)": "genetic", "MEFV gene test if attacks fit familial Mediterranean fever": "genetic",
}  # gene panels ("see gene_panel.tsv") are "genetic"; anything else needs a reference lab
PROTEIN_LOSS_TEST = "Albumin and urine protein, to rule out IgG loss through the kidneys or gut"
TEST_SOURCES[PROTEIN_LOSS_TEST] = "ESID2012;PATEL2019"
SEVERE_MALNUTRITION_TESTS = {"Antibody response to vaccines already given (tetanus, pneumococcal)"}


WHERE_LABEL = {"here": "can be done here", "send": "send to a reference lab"}


def context_labels(patient, T: Optional["Translator"] = None) -> List[str]:
    """HIV, nutrition, medicines and the first non-immune results the clinician gave (unknown is left out), translated."""
    T = T or Translator()
    out = [T(d[patient[k]]) for k, d in (("hiv", HIV_STATUS), ("malnutrition", NUTRITION))
           if patient.get(k, "unknown") != "unknown"]
    out += [T(MEDICINES[m]) for m in patient.get("medicines", [])]
    for key, label in (("hiv_test", "HIV test"), ("albumin", "Albumin"), ("urine_protein", "Urine protein")):
        if patient.get(key, "unknown") != "unknown":
            out.append(f"{T(label)}: {T(patient[key])}")
    return out


def test_line(t: Dict[str, str], T: "Translator") -> str:
    """The test, then its caveat and where it can be done, as plain text."""
    extra = [T(t["caveat"])] if t.get("caveat") else []
    extra += [T(WHERE_LABEL[t["where"]])] if t.get("where") and "reference lab" not in t["test"] else []
    return T(t["test"]) + (f" ({'; '.join(extra)})" if extra else "")


def first_line_orders(patient, suspected, labs) -> List[Dict[str, str]]:
    """What to order at the first visit (data/first_line.csv, ESID 2012 step 1), leaving out results already in."""
    cats = {s["category"] for s in suspected if s["level"] != "weak"}
    feats = set(patient["features"])
    scid_signs = {"failure_to_thrive", "persistent_thrush", "chronic_diarrhoea", "sibling_infant_death", "bcg_complication"}
    when = {
        "always": True,
        "hiv_not_known": patient.get("hiv") != "infected" and patient.get("hiv_test", "unknown") == "unknown",
        "scid_picture": "scid_cid" in cats or (patient["age_months"] < 12 and bool(scid_signs & feats)),
        "chronic_diarrhoea": "chronic_diarrhoea" in feats,
    }
    done = {"fl_fbc": "ALC" in labs, "fl_ig": all(k in labs for k in ("IgG", "IgA", "IgM")), "fl_subsets": "CD3" in labs,
            "fl_albumin": patient.get("albumin", "unknown") != "unknown",
            "fl_urine": patient.get("urine_protein", "unknown") != "unknown"}
    out = []
    for r in read_csv("first_line.csv"):
        if not when[r["when"]] or done.get(r["order_id"]):
            continue
        item = {"id": r["order_id"], "test": r["test"], "source": r["source_id"]}
        if patient.get("available") is not None:
            item["where"] = "here" if r["resource"] in patient["available"] else "send"
        out.append(item)
    return out


FIRST_LINE_NOTE = ("Widely available screening tests first (ESID step 1). Enter the results at step 2: the tool then "
                   "rules out secondary causes and suggests the next tests.")


def first_line_text(o: Dict[str, str], T: "Translator") -> str:
    return T(o["test"]) + (f" ({T(WHERE_LABEL[o['where']])})" if o.get("where") else "")


def test_resource(test: str) -> str:
    return TEST_RESOURCE.get(test) or ("genetic" if "gene panel" in test else "reference")


TEST_TRIGGERS = {
    "Repeat neutrophil count two or three times over weeks":
        lambda p, flags, labs: "ANC" not in labs or any(f["analyte"] == "ANC" for f in flags),
    "CD18 expression by flow cytometry if cord separation was delayed":
        lambda p, flags, labs: "delayed_cord_separation" in p.get("features", []),
}


def next_tests(suspected, labs: Dict[str, float], patient=None, lab_flags=()) -> List[Dict[str, str]]:
    """All tests for the categories in focus, plus the cheap tests ($ and $$) of every other possible category,
    so a second pattern (for example CGD beside MSMD after a BCG complication) is not left untested.
    Tests with a trigger in TEST_TRIGGERS appear only when it is present. Within the same cost,
    the HIV test comes first: it must be excluded before an inborn error is considered."""
    patient = patient or {}
    main = focus(suspected)
    extra = [s for s in suspected if s["level"] == "possible" and s not in main]
    seen, out = set(), []
    if all(k in labs for k in ("IgG", "IgA", "IgM")):
        seen.add("IgG, IgA, IgM against age-specific ranges")  # already done
    if "CD3" in labs:
        seen.add("Lymphocyte subsets by flow cytometry: CD3, CD4, CD8, CD19, CD16/56")  # already done
    if "CD19" in labs:
        seen.add("B-cell count (CD19)")
    if patient.get("hiv") in ("infected",) or patient.get("hiv_test", "unknown") != "unknown":
        seen.add("HIV test, to exclude acquired immunodeficiency")  # already known
    for s, cheap_only in [(x, False) for x in main] + [(x, True) for x in extra]:
        for cost, test in NEXT_TESTS.get(s["category"], []):
            if cheap_only and len(cost) > 2:
                continue
            trigger = TEST_TRIGGERS.get(test)
            if trigger and not trigger(patient, lab_flags, labs):
                continue
            if test not in seen:
                seen.add(test)
                item = {"cost": cost, "test": test, "for": s["category"]}
                avail = patient.get("available")
                if avail is not None:
                    res = test_resource(test)
                    item["where"] = "here" if res == "none" or res in avail else "send"
                if patient.get("malnutrition") == "severe" and test in SEVERE_MALNUTRITION_TESTS:
                    item["caveat"] = "hard to read during severe malnutrition; repeat after recovery"
                out.append(item)
    if any(f["analyte"] == "IgG" for f in lab_flags) and "unknown" in (patient.get("albumin", "unknown"),
                                                                       patient.get("urine_protein", "unknown")):
        item = {"cost": "$", "test": PROTEIN_LOSS_TEST, "for": "antibody"}
        if patient.get("available") is not None:
            item["where"] = "here" if "biochem" in patient["available"] else "send"
        out.append(item)
    return sorted(out, key=lambda t: (len(t["cost"]), not t["test"].startswith("HIV test")))


def gene_panel(suspected) -> List[Dict[str, str]]:
    cats = [s["category"] for s in focus(suspected)]
    return [g for g in read_genes() if g["category"] in cats]


# ---------------------------------------------------------------- VCF mode
def rank_variants(vcf: Path, patient, suspected, roh: Optional[Dict[str, Any]] = None) -> Tuple[List[Dict[str, Any]], List[str]]:
    regions = (roh or {}).get("regions", [])
    genes = gene_index()
    sus = {s["category"]: s["score"] for s in suspected}
    opener = gzip.open if str(vcf).endswith(".gz") else open
    csq_fields: List[str] = []
    out, warnings = [], []
    male = str(patient.get("sex", "")).lower() in ("male", "m", "boy")
    with opener(vcf, "rt", encoding="utf-8") as fh:  # type: ignore[operator]
        for line in fh:
            if line.startswith("##INFO=<ID=CSQ"):
                csq_fields = line.split("Format: ")[-1].rstrip('">\n').split("|")
                continue
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 10:
                warnings.append("VCF has no sample column; skipped genotype-less records")
                break
            info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in cols[7].split(";"))
            ann = _annotation(info, csq_fields)
            gene = ann.get("SYMBOL") or info.get("GENE")
            if not gene or gene not in genes:
                continue
            fmt = cols[8].split(":")
            gt = dict(zip(fmt, cols[9].split(":"))).get("GT", "./.").replace("|", "/")
            zyg = "homozygous" if gt in ("1/1",) else "heterozygous" if gt in ("0/1", "1/0") else \
                  "hemizygous" if gt == "1" else "unknown"
            # a gene can sit in several IUIS categories: use the one that best fits the phenotype
            g = max(genes[gene], key=lambda r: sus.get(r["category"], 0))
            # phenotype fit adds at most 3 points so variant evidence still decides the order
            score, why = min(sus.get(g["category"], 0), 6) // 2, []
            inh = g["inheritance"].split(";")
            if inh == ["NR"]:
                why.append("inheritance not reported by IUIS")
            if "AR" in inh and zyg == "homozygous":
                score += 3; why.append("homozygous in a recessive gene")
                if patient.get("consanguinity") is True:
                    score += 1; why.append("fits parental relatedness")
                region = in_roh(cols[0], int(cols[1]), regions)
                if region:
                    score += 2; why.append(f"inside a {region['size_mb']:g} Mb run of homozygosity")
                elif roh is not None:
                    why.append("not inside a detected run of homozygosity")
            elif "XL" in inh and (zyg == "hemizygous" or (male and zyg == "homozygous")):
                score += 3; why.append("hemizygous X-linked in a boy")
            elif "AD" in inh and zyg == "heterozygous":
                score += 2; why.append("heterozygous in a dominant gene")
            elif "AR" in inh and zyg == "heterozygous":
                why.append("single heterozygous call in a recessive gene: look for a second variant")
            impact = ann.get("IMPACT", "")
            score += {"HIGH": 2, "MODERATE": 1}.get(impact, 0)
            if impact in ("HIGH", "MODERATE"):
                why.insert(0, f"{impact.lower()}-impact change")
            clin = str(ann.get("CLIN_SIG") or info.get("CLNSIG") or "").lower()
            if "pathogenic" in clin and "conflicting" not in clin:
                score += 3; why.append(f"ClinVar: {clin}")
            elif "benign" in clin and "conflicting" not in clin:
                score -= 3; why.append(f"ClinVar: {clin}")
            af = _float(ann.get("gnomADe_AF") or ann.get("MAX_AF") or info.get("AF_gnomad"))
            benign_by_frequency = af is not None and af > BA1_AF
            if benign_by_frequency:
                score -= 4; why.append(f"benign by frequency (AF {af:g}, above 5%, ACMG BA1)")
            elif af is not None and af > 0.01:
                score -= 4; why.append(f"common in gnomAD (AF {af:g})")
            out.append({"gene": g["gene"], "chrom": cols[0], "pos": cols[1], "ref": cols[3], "alt": cols[4],
                        "zygosity": zyg, "category": g["category"], "disorder": g["disorder"],
                        "inheritance": g["inheritance"], "consequence": ann.get("Consequence", ""),
                        "impact": impact, "clinvar": clin, "gnomad_af": "" if af is None else af,
                        "score": score, "benign_by_frequency": benign_by_frequency, "why": "; ".join(why)})
    out.sort(key=lambda r: (r["benign_by_frequency"], -r["score"]))  # BA1 variants are never candidates: listed last
    if not csq_fields:
        warnings.append("No VEP CSQ header found: ranking used INFO GENE/CLNSIG only. Annotate with vcf-annotator first.")
    if any(r["gnomad_af"] == "" for r in out):
        warnings.append("Some variants have no population frequency; absence from gnomAD is weak evidence for "
                        "African children, whose genetic diversity is under-represented there.")
    return out, warnings


# ---------------------------------------------------------------- runs of homozygosity
# Re-implementation of the core of AutoMap (Quinodoz et al., Nat Commun 2021;12:518) with its defaults.
# Not included: AutoMap's repeat-region filter, binomial allele-balance test and 1 Mb region extension.
ROH = {"min_dp": 8, "af_low": 0.25, "af_high": 0.75, "window": 7, "window_hom": 5, "max_gap_mb": 10.0,
       "min_size_mb": 1.0, "min_variants": 25, "min_pct_hom": 88.0, "min_input_variants": 10000}


def _roh_calls(vcf: Path) -> Tuple[List[Tuple[str, int, str]], int]:
    """Return filtered (chrom, pos, 'hom'|'het') autosomal calls and the number of usable input calls."""
    opener = gzip.open if str(vcf).endswith(".gz") else open
    calls, usable = [], 0
    with opener(vcf, "rt", encoding="utf-8") as fh:  # type: ignore[operator]
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 10 or "," in c[4]:
                continue
            chrom = c[0].replace("chr", "")
            if not chrom.isdigit():
                continue  # autosomes only, as AutoMap's total
            f = dict(zip(c[8].split(":"), c[9].split(":")))
            gt = f.get("GT", "").replace("|", "/")
            if gt not in ("0/1", "1/0", "1/1"):
                continue
            usable += 1
            ad = [int(x) for x in f.get("AD", "").split(",") if x.isdigit()]
            dp = sum(ad) if len(ad) >= 2 else int(f["DP"]) if f.get("DP", "").isdigit() else None
            if dp is not None and dp < ROH["min_dp"]:
                continue
            zyg = "hom" if gt == "1/1" else "het"
            if zyg == "het" and len(ad) >= 2 and dp:
                af = ad[1] / dp
                if not ROH["af_low"] <= af <= ROH["af_high"]:
                    continue
            calls.append((chrom, int(c[1]), zyg))
    calls.sort(key=lambda x: (int(x[0]), x[1]))
    return calls, usable


def find_roh(vcf: Path) -> Dict[str, Any]:
    calls, usable = _roh_calls(vcf)
    regions: List[Dict[str, Any]] = []
    by_chrom: Dict[str, List[Tuple[int, str]]] = {}
    for chrom, pos, z in calls:
        by_chrom.setdefault(chrom, []).append((pos, z))
    w, need = ROH["window"], ROH["window_hom"]
    for chrom, v in by_chrom.items():
        n = len(v)
        hom = [1 if z == "hom" else 0 for _, z in v]
        yes = [False] * n
        for start in range(0, max(n - w + 1, 1)):
            if sum(hom[start:start + w]) >= need:
                for k in range(start, min(start + w, n)):
                    yes[k] = True
        for order in (range(n), range(n - 1, -1, -1)):  # trim heterozygous calls at region edges
            prev = False
            for k in order:
                if yes[k] and not prev and not hom[k]:
                    yes[k] = False
                prev = yes[k]
        run: List[int] = []
        for k in range(n + 1):
            close = k == n or not yes[k] or (run and v[k][0] - v[run[-1]][0] >= ROH["max_gap_mb"] * 1e6)
            if close and run:
                size = (v[run[-1]][0] - v[run[0]][0]) / 1e6
                nh = sum(hom[i] for i in run)
                pct = 100.0 * nh / len(run)
                if size > ROH["min_size_mb"] and len(run) > ROH["min_variants"] and pct > ROH["min_pct_hom"]:
                    regions.append({"chrom": chrom, "start": v[run[0]][0], "end": v[run[-1]][0],
                                    "size_mb": round(size, 2), "variants": len(run), "pct_hom": round(pct, 2)})
                run = []
            if k < n and yes[k]:
                run.append(k)
    warnings = []
    if usable < ROH["min_input_variants"]:
        warnings.append(f"Only {usable} usable genotype calls; AutoMap requires at least 10,000 for reliable runs "
                        "of homozygosity. Treat the ROH result as indicative only.")
    return {"regions": regions, "total_mb": round(sum(r["size_mb"] for r in regions), 2),
            "usable_calls": usable, "warnings": warnings, "parameters": dict(ROH)}


def in_roh(chrom: str, pos: int, regions: List[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    c = chrom.replace("chr", "")
    return next((r for r in regions if r["chrom"] == c and r["start"] <= pos <= r["end"]), None)


def _annotation(info, fields) -> Dict[str, str]:
    if "CSQ" not in info or not fields:
        return {}
    first = str(info["CSQ"]).split(",")[0].split("|")
    return dict(zip(fields, first))


def _float(v) -> Optional[float]:
    try:
        return float(str(v).split("&")[0])
    except (TypeError, ValueError):
        return None


# ---------------------------------------------------------------- outputs
def source_url(reference: str) -> str:
    """The web address for a reference in sources.md: its first link, else its DOI, else its PMC id."""
    def tidy(u: str) -> str:
        u = u.rstrip(".,;")
        while u.endswith(")") and u.count(")") > u.count("("):  # a link written inside brackets
            u = u[:-1].rstrip(".,;")
        return u

    m = re.search(r"https?://\S+", reference)
    if m:
        return tidy(m.group(0))
    m = re.search(r"doi:\s*(10\.\S+)", reference)
    if m:
        return "https://doi.org/" + tidy(m.group(1))
    m = re.search(r"\b(PMC\d+)", reference)
    return f"https://pmc.ncbi.nlm.nih.gov/articles/{m.group(1)}/" if m else ""


def cite_md(src: str, links: Dict[str, str]) -> str:
    return ", ".join(f"[{s}]({links[s]})" if links.get(s) else s for s in src.split(";"))


def cite_html(src: str, links: Dict[str, str]) -> str:
    e = html.escape
    return ", ".join(f'<a href="{e(links[s])}" target="_blank" rel="noopener">{e(s)}</a>' if links.get(s) else e(s)
                     for s in src.split(";"))


def write_outputs(outdir: Path, patient, res, panel, candidates, inputs, argv, warnings, langs=()) -> List[Path]:
    (outdir / "tables").mkdir(parents=True, exist_ok=True)
    written = []
    sources = {}
    for line in (DATA / "sources.md").read_text(encoding="utf-8").splitlines():
        parts = [p.strip() for p in line.strip("|").split("|")]
        if len(parts) == 3 and parts[0] and parts[0] not in ("source_id", "---"):
            sources[parts[0]] = parts[2]
    gf = res.get("genetic_followup")
    used = {s for item in res["rules_fired"] + res["alerts"] + res["notes"] + res["interim_care"]
            + res.get("lab_results", []) + res.get("first_line", []) + (gf["actions"] if gf else [])
            + ([res["gate"]] if res.get("gate") else [])
            for s in item["source"].split(";") if s}
    if res.get("roh") is not None:
        used.add("AUTOMAP2021")
    used = sorted(used)
    result = {"skill": "iei-navigator", "version": VERSION, "date": run_date(), "data_sha256": data_fingerprint(),
              "patient": {k: patient.get(k) for k in ("id", "age_months", "sex", "country", "consanguinity", "hiv",
                                                    "malnutrition", "available", "step", "hiv_test", "albumin",
                                                    "urine_protein", "medicines", "step_date", "treatments", "referred_date")},
              **res, "gene_panel": [g["gene"] for g in panel],
              "gene_panel_categories": sorted({g["category"] for g in panel}), "candidates": candidates,
              "warnings": warnings, "sources": {s: sources.get(s, "") for s in used},
              "source_links": {s: source_url(sources.get(s, "")) for s in used if source_url(sources.get(s, ""))},
              "disclaimer": DISCLAIMER}
    p = outdir / "result.json"; p.write_text(json.dumps(result, indent=2), encoding="utf-8"); written.append(p)
    p = outdir / "tables" / "gene_panel.tsv"
    with p.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["gene", "category", "iuis_table", "disorder", "inheritance"], delimiter="\t",
                           lineterminator="\n", extrasaction="ignore")
        w.writeheader(); w.writerows(panel)
    written.append(p)
    if candidates:
        p = outdir / "tables" / "candidates.tsv"
        with p.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(candidates[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader(); w.writerows(candidates)
        written.append(p)
    if res.get("roh") is not None:
        p = outdir / "tables" / "roh.tsv"
        with p.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["chrom", "start", "end", "size_mb", "variants", "pct_hom"],
                               delimiter="\t", lineterminator="\n")
            w.writeheader(); w.writerows(res["roh"]["regions"])
        written.append(p)
    p = outdir / "report.md"; p.write_text(render_markdown(patient, result), encoding="utf-8"); written.append(p)
    p = outdir / "report.html"; p.write_text(render_html(patient, result), encoding="utf-8"); written.append(p)
    if patient.get("step"):
        p = outdir / "step_report.html"; p.write_text(render_html(patient, result, step_view=True), encoding="utf-8"); written.append(p)
    p = outdir / "referral_letter.html"; p.write_text(render_letter(patient, result), encoding="utf-8"); written.append(p)
    for lang in langs:
        T = Translator(lang)
        p = outdir / f"referral_letter.{lang}.html"; p.write_text(render_letter(patient, result, T), encoding="utf-8"); written.append(p)
        p = outdir / f"report.{lang}.md"; p.write_text(render_markdown(patient, result, T), encoding="utf-8"); written.append(p)
        p = outdir / f"report.{lang}.html"; p.write_text(render_html(patient, result, T), encoding="utf-8"); written.append(p)
        if patient.get("step"):
            p = outdir / f"step_report.{lang}.html"
            p.write_text(render_html(patient, result, T, step_view=True), encoding="utf-8"); written.append(p)
        if T.missing:
            result.setdefault("untranslated", {})[lang] = sorted(set(T.missing))
            (outdir / "result.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    written += write_repro(outdir, inputs, argv, written)
    return written


class Translator:
    """English by default. Other languages come from data/i18n/<lang>.json: exact strings plus templates."""

    PATTERNS = [  # (template key, regex on the English text); groups are re-translated where marked
        ("measured", r"^(?P<label>.+) \(measured (?P<value>[\d.]+) (?P<unit>\S+)\)$"),
        ("ig_low", r"^(?P<ig>Ig[GAM]) (?P<value>[\d.]+) g/L is below the 2\.5th percentile for age \((?P<limit>[\d.]+) g/L\)$"),
        ("cytopenia", r"^Low (?P<lines>.+) \(cytopenia in two or more lines, HLH-2004 thresholds\)$"),
        ("roh_inside", r"^inside a (?P<mb>[\d.]+) Mb run of homozygosity$"),
        ("gnomad_common", r"^common in gnomAD \(AF (?P<af>[\d.e-]+)\)$"),
        ("ba1", r"^benign by frequency \(AF (?P<af>[\d.e-]+), above 5%, ACMG BA1\)$"),
        ("clinvar", r"^ClinVar: (?P<sig>.+)$"),
        ("few_calls", r"^Only (?P<n>\d+) usable genotype calls; AutoMap requires at least 10,000 for reliable runs of homozygosity\. Treat the ROH result as indicative only\.$"),
        ("warning_signs", r"^(?P<n>\d+) of the 10 warning signs \(two or more: evaluate\)$"),
        ("skip_nan", r"^Skipped (?P<test>\S+): value is not a number$"),
        ("skip_unknown", r"^Skipped unknown test (?P<test>\S+)$"),
        ("skip_unit", r"^Skipped (?P<test>\S+): unit '(?P<unit>.*)' not recognised$"),
        ("implausible", r"^Skipped (?P<test>\S+): (?P<value>\S+) (?P<unit>.*) is not a plausible value; check the unit$"),
    ]

    def __init__(self, lang: str = "en"):
        self.lang = lang
        self.strings: Dict[str, str] = {}
        self.templates: Dict[str, str] = {}
        self.missing: List[str] = []
        if lang != "en":
            data = json.loads((DATA / "i18n" / f"{lang}.json").read_text(encoding="utf-8"))
            self.strings, self.templates = data["strings"], data["templates"]

    def __call__(self, text: str) -> str:
        if self.lang == "en" or not text:
            return text
        if text in self.strings:
            return self.strings[text]
        for key, rx in self.PATTERNS:
            m = re.match(rx, text)
            if m and key in self.templates:
                dec = self.templates.get("decimal", ".")
                g = {k: (self(v) if k == "label" else v.replace(".", dec) if k in ("value", "limit", "mb") else v)
                     for k, v in m.groupdict().items()}
                if key == "cytopenia":
                    parts = [self(x) for x in re.split(r", | and ", m.group("lines"))]
                    g["lines"] = self.templates["list_sep"].join(parts[:-1]) + self.templates["and"] + parts[-1]
                return self.templates[key].format(**g)
        self.missing.append(text)
        return text

    def num(self, v: float) -> str:
        return f"{v:g}".replace(".", self.templates.get("decimal", "."))

    def age(self, months) -> str:
        return f"{months:g} months" if self.lang == "en" else self.templates["age"].format(n=f"{months:g}")

    def join_why(self, why: str) -> str:
        return self.templates.get("sep", "; ").join(self(x) for x in why.split("; ")) if why else ""


def render_markdown(patient, r, T: Optional["Translator"] = None) -> str:
    T = T or Translator()
    sep = T.templates.get("sep", "; ")
    roh = r.get("roh")
    links = r.get("source_links", {})
    L = [f"# {T('IEI Navigator triage report')}", "",
         f"**{T('Patient')}**: {patient.get('id', '')}, {T.age(patient['age_months'])}, "
         f"{T(str(patient.get('sex', '')))}, {patient.get('country', '')}  ",
         f"**{T('Date')}**: {r['date']}  ", f"**{T('Urgency')}**: **{T(r['urgency'].upper())}**", ""]
    if context_labels(patient):
        L[-2:] = [L[-2] + "  ", f"**{T('Context')}**: {'; '.join(context_labels(patient, T))}", ""]
    if patient.get("step"):
        L[-2:] = [L[-2] + "  ", f"**{T('Step')}**: {patient['step']}/4, {T(STEPS[patient['step']])} ({patient['step_date']})", ""]
    if r.get("gate"):
        g = r["gate"]
        L += [f"## {T('End of this step')}: {T(GATE_STATUS[g['status']])}", "", f"**{T(GATE_TEXT[g['key']])}** _({cite_md(g['source'], links)})_"]
        L += [f"- {T(i)}" for i in g["items"]] + [""]
    if r.get("changes") is not None:
        L += [f"## {T('What changed since step')} {r['previous_step']}", ""]
        L += [f"- {change_text(c, T)}" for c in r["changes"]] or [f"- {T('Nothing new in urgency, matches, results or alerts.')}"]
        L += [""]
    if r["alerts"]:
        L += [f"## {T('Safety alerts')}", ""] + [f"- {T(a['alert'])} _({cite_md(a['source'], links)})_" for a in r["alerts"]] + [""]
    if patient.get("step") == 1 and r.get("first_line"):
        L += [f"## {T('Order now (first visit)')}", "", f"*{T(FIRST_LINE_NOTE)}*", ""]
        L += [f"- {first_line_text(o, T)} _({cite_md(o['source'], links)})_" for o in r["first_line"]] + [""]
    if r.get("lab_results"):
        L += [f"## {T('Blood results')}", "", f"| {T('Test')} | {T('Result')} | {T('Reference for age')} | {T('Source')} |",
              "|---|---|---|---|"]
        L += [f"| {T(LAB_LABEL.get(x['test'], x['test']))} | {T.num(x['value'])} {x['unit']}"
              + (f" **{T(x['flag'])}**" if x["flag"] else "") + f" | {ref_text(x, T)} | "
              + (cite_md(x["source"], links) if x["source"] else "") + " |" for x in r["lab_results"]]
        L += [""]
    lp = r.get("lymphocyte_pattern")
    if lp:
        L += [f"## {T('Lymphocyte pattern')}", "", f"**{lp['pattern']}**: {T(PATTERN_SENTENCES[lp['pattern']])}", "",
              f"{T('Genes IUIS 2024 lists with this pattern')}: *{', '.join(lp['genes'])}*"
              + (f"; {T('same B-cell pattern, NK cells not stated')}: *{', '.join(lp['nk_not_stated'])}*" if lp["nk_not_stated"] else "")
              + f" _({cite_md(lp['source'], links)})_", "", f"*{T(PATTERN_NOTE)}*", ""]
    L += [f"## {T('Suspected categories')}", ""]
    if any(s["level"] != "weak" for s in r["suspected"]):
        L += [f"*{T(MATCH_NOTE)}*", "", f"| {T('Category')} | {T('Pattern match')} | {T('Why')} |", "|---|---|---|"]
        L += [f"| {T(s['name'])} | {T(LEVEL_LABEL[s['level']])} | {sep.join(T(x) for x in s['reasons'])} |"
              for s in r["suspected"]]
    else:
        L += [f"**{T(NO_MATCH)}**"]
    if patient.get("step") != 1:
        L += ["", f"## {T('Next tests, cheapest first')}", "", f"| {T('Cost')} | {T('Test')} |", "|---|---|"]
        L += [f"| {t['cost']} | {test_line(t, T)} |" for t in r["next_tests"]]
    if r.get("interim_care"):
        L += ["", f"## {T('While waiting for results')}", "", f"*{T(INTERIM_NOTE)}*", ""]
        L += [f"- {care_text(c, T)} _({cite_md(c['source'], links)}; {T(c['evidence'])})_" for c in r["interim_care"]]
    tl = timeline_rows(patient, r, T)
    if tl:
        L += ["", f"## {T('Case timeline')}", "", f"| {T('Date')} | {T('What happened')} |", "|---|---|"]
        L += [f"| {d} | {text} |" for d, text in tl]
    gf = r.get("genetic_followup")
    if gf:
        shown = ", ".join(f"{v['gene']} ({T(v['classification'])}, {T(v['zygosity'])})" for v in gf["variants"]) or T("no variant reported")
        L += ["", f"## {T('After the genetic result')}", "", f"*{T(FOLLOWUP_NOTE)}*", "",
              f"**{T('Genetic result')}**: {shown}  ", f"**{T('Interpretation')}**: {T(gf['verdict'])}", ""]
        L += [f"- {T(a['action'])} _({cite_md(a['source'], links)}; {T(a['evidence'])})_" for a in gf["actions"]]
    if r["notes"]:
        L += ["", f"## {T('Notes')}", ""] + [f"- {T(n['note'])} _({cite_md(n['source'], links)})_" for n in r["notes"]]
    if r["gene_panel"]:
        L += ["", f"## {T('Gene panel')}", "", T("Genes from the IUIS 2024 tables, one panel per category:"), ""]
        L += [f"- **{T(name)}** ({len(genes)}): {', '.join(genes)}" for name, genes in panels_by_category(r)]
    if r["candidates"]:
        L += ["", f"## {T('Ranked variants')}", "",
              f"| {T('Gene')} | {T('Variant')} | {T('Zygosity')} | {T('Rank points')} | {T('Why')} |", "|---|---|---|---|---|"]
        L += [f"| {c['gene']} | {c['chrom']}:{c['pos']} {c['ref']}>{c['alt']}{' (' + c['consequence'].replace('_', ' ') + ')' if c.get('consequence') else ''} | {T(c['zygosity'])} | {c['score']} | {T.join_why(c['why'])} |"
              for c in r["candidates"][:10]]
    if roh:
        L += ["", f"## {T('Runs of homozygosity')}", "", roh_sentence(roh, T) + f" _({cite_md('AUTOMAP2021', links)})_", ""]
        if roh["regions"]:
            L += [f"| {T('Chromosome')} | {T('Start')} | {T('End')} | {T('Size (Mb)')} | {T('Variants')} | {T('% homozygous')} |",
                  "|---|---|---|---|---|---|"]
            L += [f"| {g['chrom']} | {g['start']} | {g['end']} | {g['size_mb']:g} | {g['variants']} | {g['pct_hom']:g} |"
                  for g in roh["regions"]]
    if r["warnings"] or r["unknown_features"]:
        L += ["", f"## {T('Warnings')}", ""] + [f"- {T(w)}" for w in r["warnings"]]
        L += [f"- {T('Unknown feature ignored:')} {f}" for f in r["unknown_features"]]
    L += ["", f"## {T('Sources')}", ""] + [f"- **{cite_md(k, links)}**: {v}" for k, v in r["sources"].items()]
    L += ["", f"*{T(DISCLAIMER)}*", ""]
    if T.lang != "en":
        L += [f"*{T('Translated from the English report; the English version is the reference.')}*", ""]
    return "\n".join(L)


def roh_sentence(roh, T) -> str:
    n, mb = len(roh["regions"]), f"{roh['total_mb']:g}"
    if T.lang == "en":
        return (f"{n} autosomal run{'s' if n != 1 else ''} of homozygosity, {mb} Mb in total (AutoMap method). "
                "In AutoMap's validation cohort of patients from consanguineous families, the median total was "
                "234.8 Mb (range 90.6 to 819.5 Mb, measured on SNP arrays).")
    return T.templates["roh_summary"].format(n=n, mb=mb.replace(".", T.templates.get("decimal", ".")))


STEP_VIEW_NOTE = "This page shows what matters at this step. The whole report has every result, category, gene and source."


def render_html(patient, r, T: Optional["Translator"] = None, step_view: bool = False) -> str:
    """The whole triage report, or (step_view) only what the current step of a case needs, linked to the whole report."""
    T = T or Translator()
    e = html.escape
    step_html = (f"<p class=\"ctx\"><b>{e(T('Step'))}</b>: {patient['step']}/4, {e(T(STEPS[patient['step']]))} (<bdi>{e(patient['step_date'])}</bdi>)</p>"
                 if patient.get("step") else "")
    first_html = (f"<h2>{e(T('Order now (first visit)'))}</h2><p><small>{e(T(FIRST_LINE_NOTE))}</small></p><ul>"
                  + "".join(f"<li>{e(first_line_text(o, T))} <small>({cite_html(o['source'], r.get('source_links', {}))})</small></li>"
                            for o in r.get("first_line", [])) + "</ul>") if patient.get("step") == 1 and r.get("first_line") else ""
    tl = timeline_rows(patient, r, T)
    timeline_html = (f"<h2>{e(T('Case timeline'))}</h2><table><tr><th>{e(T('Date'))}</th><th>{e(T('What happened'))}</th></tr>"
                     + "".join(f"<tr><td><bdi>{e(d)}</bdi></td><td>{e(text)}</td></tr>" for d, text in tl) + "</table>") if tl else ""
    g = r.get("gate")
    gate_html = (f"<div class=\"gate {e(g['status'])}\"><h2>{e(T('End of this step'))}: {e(T(GATE_STATUS[g['status']]))}</h2>"
                 f"<p><b>{e(T(GATE_TEXT[g['key']]))}</b> <small>({cite_html(g['source'], r.get('source_links', {}))})</small></p>"
                 + (f"<ul>{''.join(f'<li>{e(T(i))}</li>' for i in g['items'])}</ul>" if g["items"] else "") + "</div>") if g else ""
    ch = r.get("changes")
    changes_html = (f"<h2>{e(T('What changed since step'))} {e(str(r.get('previous_step')))}</h2><ul class=\"changes\">"
                    + ("".join(f"<li>{e(change_text(c, T))}</li>" for c in ch)
                       or f"<li>{e(T('Nothing new in urgency, matches, results or alerts.'))}</li>") + "</ul>") if ch is not None else ""
    ctx_html = step_html + (f"<p class=\"ctx\"><b>{e(T('Context'))}</b>: {e('; '.join(context_labels(patient, T)))}</p>"
                if context_labels(patient) else "")
    sep = T.templates.get("sep", "; ")
    rtl = T.lang == "ar"
    colour = {"urgent": "#c62828", "high": "#e65100", "routine": "#1565c0", "none": "#2e7d32"}[r["urgency"]]
    rows = "".join(f"<tr><td>{e(T(s['name']))}</td><td>{e(T(LEVEL_LABEL[s['level']]))}</td>"
                   f"<td>{e(sep.join(T(x) for x in s['reasons']))}</td></tr>" for s in r["suspected"])
    matched = any(s["level"] != "weak" for s in r["suspected"])
    suspected_html = (f"<p><small>{e(T(MATCH_NOTE))}</small></p><div class=\"wrap\"><table><tr><th>{e(T('Category'))}</th>"
                      f"<th>{e(T('Pattern match'))}</th><th>{e(T('Why'))}</th></tr>{rows}</table></div>" if matched
                      else f"<p class=\"nomatch\"><b>{e(T(NO_MATCH))}</b></p>")
    panel_html = "".join(f"<p><b>{e(T(name))}</b> ({len(genes)}): <bdi dir=\"ltr\">{e(', '.join(genes))}</bdi></p>"
                         for name, genes in panels_by_category(r))
    tests = "".join(f"<li class=\"{e(t.get('where', ''))}\"><b>{e(t['cost'])}</b> {e(test_line(t, T))}</li>" for t in r["next_tests"])
    tests_html = "" if patient.get("step") == 1 else f"<h2>{e(T('Next tests, cheapest first'))}</h2><ul>{tests}</ul>"
    links = r.get("source_links", {})
    lab_rows = "".join(f"<tr><td>{e(T(LAB_LABEL.get(x['test'], x['test'])))}</td>"
                       f"<td><bdi dir=\"ltr\">{e(T.num(x['value']))} {e(x['unit'])}</bdi>"
                       + (f" <b class=\"flag\">{e(T(x['flag']))}</b>" if x["flag"] else "") + "</td>"
                       f"<td>{e(ref_text(x, T))}</td><td><small>{cite_html(x['source'], links) if x['source'] else ''}</small></td></tr>"
                       for x in r.get("lab_results", []))
    lab_html = (f"<h2>{e(T('Blood results'))}</h2><div class=\"wrap\"><table><tr><th>{e(T('Test'))}</th><th>{e(T('Result'))}</th>"
                f"<th>{e(T('Reference for age'))}</th><th>{e(T('Source'))}</th></tr>{lab_rows}</table></div>") if lab_rows else ""
    lp = r.get("lymphocyte_pattern")
    pattern_html = (f"<h2>{e(T('Lymphocyte pattern'))}</h2><p><b dir=\"ltr\">{e(lp['pattern'])}</b>: {e(T(PATTERN_SENTENCES[lp['pattern']]))}</p>"
                    f"<p>{e(T('Genes IUIS 2024 lists with this pattern'))}: <i dir=\"ltr\">{e(', '.join(lp['genes']))}</i>"
                    + (f"; {e(T('same B-cell pattern, NK cells not stated'))}: <i dir=\"ltr\">{e(', '.join(lp['nk_not_stated']))}</i>"
                       if lp["nk_not_stated"] else "")
                    + f" <small>({cite_html(lp['source'], links)})</small></p><p><small>{e(T(PATTERN_NOTE))}</small></p>") if lp else ""
    alerts = "".join(f"<li>{e(T(a['alert']))} <small>({cite_html(a['source'], links)})</small></li>" for a in r["alerts"])
    notes = "".join(f"<li>{e(T(n['note']))} <small>({cite_html(n['source'], links)})</small></li>" for n in r["notes"])
    interim = "".join(f"<li>{e(care_text(c, T))} <small>({cite_html(c['source'], links)}; {e(T(c['evidence']))})</small></li>"
                      for c in r.get("interim_care", []))
    warns = "".join(f"<li>{e(T(w))}</li>" for w in r["warnings"])
    gf = r.get("genetic_followup")
    gf_html = ""
    if gf:
        shown = ", ".join(f"{v['gene']} ({T(v['classification'])}, {T(v['zygosity'])})" for v in gf["variants"]) or T("no variant reported")
        acts = "".join(f"<li>{e(T(a['action']))} <small>({cite_html(a['source'], links)}; {e(T(a['evidence']))})</small></li>"
                       for a in gf["actions"])
        gf_html = (f"<h2>{e(T('After the genetic result'))}</h2><p><small>{e(T(FOLLOWUP_NOTE))}</small></p>"
                   f"<p><b>{e(T('Genetic result'))}</b>: <bdi dir=\"ltr\">{e(shown)}</bdi><br><b>{e(T('Interpretation'))}</b>: "
                   f"<span class=\"verdict {e(gf['outcome'])}\">{e(T(gf['verdict']))}</span></p><ul class=\"after\">{acts}</ul>")
    cands = "".join(f"<tr><td><i>{e(c['gene'])}</i></td><td dir=\"ltr\">{e(c['chrom'])}:{e(c['pos'])} {e(c['ref'])}&gt;{e(c['alt'])}{' (' + e(c['consequence'].replace('_', ' ')) + ')' if c.get('consequence') else ''}</td>"
                    f"<td>{e(T(c['zygosity']))}</td><td>{c['score']}</td><td>{e(T.join_why(c['why']))}</td></tr>" for c in r["candidates"][:10])
    roh_html = ""
    if r.get("roh"):
        rr = r["roh"]
        rows_roh = "".join(f"<tr><td>{e(g['chrom'])}</td><td>{g['start']}</td><td>{g['end']}</td><td>{g['size_mb']:g}</td>"
                           f"<td>{g['variants']}</td><td>{g['pct_hom']:g}</td></tr>" for g in rr["regions"])
        roh_html = (f"<h2>{e(T('Runs of homozygosity'))}</h2><p>{e(roh_sentence(rr, T))} <small>({cite_html('AUTOMAP2021', links)})</small></p>"
                    + (f'<div class="wrap"><table><tr><th>{e(T("Chromosome"))}</th><th>{e(T("Start"))}</th><th>{e(T("End"))}</th>'
                       f'<th>{e(T("Size (Mb)"))}</th><th>{e(T("Variants"))}</th><th>{e(T("% homozygous"))}</th></tr>{rows_roh}</table></div>'
                       if rows_roh else ""))
    srcs = "".join(f'<li id="src-{e(k)}"><b>{cite_html(k, links)}</b>: <bdi dir="ltr">{e(v)}</bdi></li>'
                   for k, v in r.get("sources", {}).items())
    full = f"""{gate_html}{changes_html}
{f'<h2>{e(T("Safety alerts"))}</h2><ul class="alert">{alerts}</ul>' if alerts else ''}
{first_html}
{lab_html}
{pattern_html}
<h2>{e(T('Suspected categories'))}</h2>{suspected_html}
{tests_html}
{f'<h2>{e(T("While waiting for results"))}</h2><p><small>{e(T(INTERIM_NOTE))}</small></p><ul class="care">{interim}</ul>' if interim else ''}
{timeline_html}
{gf_html}
{f'<h2>{e(T("Notes"))}</h2><ul>{notes}</ul>' if notes else ''}
{f'<h2>{e(T("Gene panel"))}</h2><p><small>{e(T("Genes from the IUIS 2024 tables, one panel per category:"))}</small></p>{panel_html}' if panel_html else ''}
{f'<h2>{e(T("Ranked variants"))}</h2><div class="wrap"><table><tr><th>{e(T("Gene"))}</th><th>{e(T("Variant"))}</th><th>{e(T("Zygosity"))}</th><th>{e(T("Rank points"))}</th><th>{e(T("Why"))}</th></tr>{cands}</table></div>' if cands else ''}
{roh_html}
{f'<h2>{e(T("Warnings"))}</h2><ul>{warns}</ul>' if warns else ''}
{f'<h2>{e(T("Sources"))}</h2><ul class="sources">{srcs}</ul>' if srcs else ''}
"""
    content, title = full, T('IEI Navigator triage report')
    step = patient.get("step")
    if step_view and step:
        g_short = (f"<div class=\"gate {e(g['status'])}\"><h2>{e(T(GATE_STATUS[g['status']]))}</h2>"
                   f"<p><b>{e(T(GATE_TEXT[g['key']]))}</b> <small>({cite_html(g['source'], links)})</small></p></div>") if g else ""
        main = [x for x in r["suspected"] if x["level"] != "weak"]
        so_far = (f"<p><b>{e(T('Closest pattern so far'))}</b>: " + e(sep.join(f"{T(x['name'])} ({T(LEVEL_LABEL[x['level']])})" for x in main))
                  + f" <small>({e(T('pattern match, not a diagnosis'))})</small></p>") if main else f"<p class=\"nomatch\">{e(T(NO_MATCH))}</p>"
        subsets = set(SUBSETS.values())
        def labs_for(keep):
            rows = [x for x in r.get("lab_results", []) if keep(x["test"])]
            body = "".join(f"<tr><td>{e(T(LAB_LABEL.get(x['test'], x['test'])))}</td><td><bdi dir=\"ltr\">{e(T.num(x['value']))} {e(x['unit'])}</bdi>"
                           + (f" <b class=\"flag\">{e(T(x['flag']))}</b>" if x["flag"] else "") + f"</td><td>{e(ref_text(x, T))}</td></tr>" for x in rows)
            return (f"<h2>{e(T('Results'))}</h2><div class=\"wrap\"><table><tr><th>{e(T('Test'))}</th><th>{e(T('Result'))}</th>"
                    f"<th>{e(T('Reference for age'))}</th></tr>{body}</table></div>") if body else ""
        alerts_html = f'<h2>{e(T("Safety alerts"))}</h2><ul class="alert">{alerts}</ul>' if alerts else ""
        notes_html = f'<h2>{e(T("Warnings and notes"))}</h2><ul>{notes}</ul>' if notes else ""
        new = r.get("new_care")
        care = [c for c in r.get("interim_care", []) if new is None or c["id"] in new]
        earlier = len(r.get("interim_care", [])) - len(care)
        care_html = ((f'<h2>{e(T("Meanwhile"))}</h2><p><small>{e(T(INTERIM_NOTE))}</small></p>'
                      + (f'<ul class="care">' + "".join(f"<li>{e(care_text(c, T))} <small>({cite_html(c['source'], links)}; "
                                                        f"{e(T(c['evidence']))})</small></li>" for c in care) + "</ul>" if care else "")
                      + (f"<p><small>{e(T('Measures from earlier steps that still apply'))}: {earlier} "
                         f"({e(T('see the whole report'))}).</small></p>" if earlier else ""))
                     if r.get("interim_care") and step < 4 else "")
        genes_short = ("<h2>" + e(T("If genetic testing is done")) + "</h2><ul>" + "".join(
            f"<li><b>{e(T(name))}</b>: {len(genes)} {e(T('genes'))}</li>" for name, genes in panels_by_category(r))
            + f"</ul><p><small>{e(T('The gene lists are in the whole report.'))}</small></p>") if panel_html else ""
        parts = {1: [g_short, alerts_html, first_html, so_far, notes_html, care_html],
                 2: [g_short, changes_html, labs_for(lambda t: t not in subsets), alerts_html, notes_html, so_far, tests_html, care_html],
                 3: [g_short, changes_html, labs_for(lambda t: t in subsets), pattern_html, so_far, tests_html, genes_short,
                     alerts_html, notes_html, care_html],
                 4: [g_short, changes_html, gf_html or tests_html, so_far, alerts_html, notes_html]}[step]
        content = "\n".join(x for x in parts + [timeline_html] if x)
        title = f"{T('Step')} {step}/4: {T(STEPS[step])}"
    other = ("report" if step_view else "step_report") + ("" if T.lang == "en" else f".{T.lang}") + ".html"
    switch = (f"<p class=\"switch\"><small>{e(T(STEP_VIEW_NOTE))}</small> <a href=\"{other}\">{e(T('Open the whole report'))}</a></p>" if step_view and step
              else (f"<p class=\"switch\"><a href=\"{other}\">{e(T('Back to this step'))}</a></p>" if step else ""))
    font = "'Noto Naskh Arabic','Segoe UI',Tahoma,sans-serif" if rtl else "system-ui,sans-serif"
    trans_note = f"<p><small>{e(T('Translated from the English report; the English version is the reference.'))}</small></p>" if T.lang != "en" else ""
    return f"""<!DOCTYPE html><html lang="{T.lang}" dir="{'rtl' if rtl else 'ltr'}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{e(title)}</title><style>
body{{font:16px/1.6 {font};max-width:880px;margin:0 auto;padding:24px 16px;color:#10223a}}
h1{{font-size:28px;margin:0 0 4px}}h2{{font-size:19px;margin-top:28px}}
.u{{display:inline-block;background:{colour};color:#fff;padding:6px 14px;border-radius:6px;font-weight:700}}
.alert{{background:#fff1e6;border-inline-start:4px solid #ff7a1a;padding:8px 14px;padding-inline-start:28px}}
.gate{{border:1px solid #d9d3c7;border-inline-start:6px solid #1565c0;border-radius:8px;padding:4px 16px 8px;margin:14px 0}}.gate h2{{margin-top:8px}}.gate.refer{{border-inline-start-color:#c62828;background:#fdecea}}.gate.go{{border-inline-start-color:#2e7d32}}.gate.check{{border-inline-start-color:#e65100;background:#fff8f0}}.gate.stop,.gate.done{{border-inline-start-color:#607d8b}}.gate.wait{{border-inline-start-color:#1565c0}}
table{{border-collapse:collapse;width:100%;font-size:14px}}td,th{{border-bottom:1px solid #d5e3ee;padding:6px;text-align:start;vertical-align:top}}
.wrap{{overflow-x:auto}}.care{{background:#eef6f3;border-inline-start:4px solid #1F6F5C;padding:8px 14px;padding-inline-start:28px}}.after{{background:#eef2fb;border-inline-start:4px solid #3949ab;padding:8px 14px;padding-inline-start:28px}}
.verdict{{font-weight:700}}.verdict.confirmed{{color:#1F6F5C}}.verdict.vus,.verdict.negative,.verdict.one_hit{{color:#8a5a00}}.nomatch{{background:#fff6e5;border-inline-start:4px solid #e65100;padding:8px 14px}}small{{color:#4a5b72}}a{{color:#1F5FA8}}.sources{{font-size:13px;color:#4a5b72}}footer{{margin-top:32px;font-size:13px;color:#4a5b72}}.flag{{color:#c62828}}.switch{{background:#f2f6fa;border-radius:6px;padding:6px 12px}}
</style></head><body>
<h1>{e(title)}</h1>
<p><bdi>{e(str(patient.get('id', '')))}</bdi> · <bdi>{e(T.age(patient['age_months']))}</bdi> · {e(T(str(patient.get('sex', ''))))} · <bdi>{e(str(patient.get('country', '')))}</bdi> · <bdi>{e(r['date'])}</bdi></p>{ctx_html}
<p><span class="u">{e(T('Urgency'))}: {e(T(r['urgency'].upper()))}</span></p>{switch}
{content}
<footer>{e(T(DISCLAIMER))}{trans_note}</footer></body></html>"""


LETTER_NOTE = ("Prepared with IEI Navigator, a research tool that is not a medical device. The full triage report, with "
               "every source, goes with this letter.")


def render_letter(patient, r, T: Optional["Translator"] = None) -> str:
    """A one-page referral letter to paediatric immunology, to print and sign. Who sends it and to whom are left
    blank: the tool never fills in a clinician, a hospital or a phone number."""
    T = T or Translator()
    e = html.escape
    rtl = T.lang == "ar"
    labels = {f["feature_id"]: f["label"] for f in read_csv("features.csv")}
    cons = {True: "yes", False: "no"}.get(patient.get("consanguinity"), "unknown")
    main = [s for s in r["suspected"] if s["level"] != "weak"]
    reason = (f"{e(T('Suspected inborn error of immunity. Closest pattern match'))}: <b>{e(T(main[0]['name']))}</b>"
              f" <small>({e(T('pattern match, not a diagnosis'))})</small>" if main else e(T(NO_MATCH)))
    signs = "".join(f"<li>{e(T(labels[f]))}</li>" for f in patient["features"] if f in labels)
    abnormal = "".join(
        f"<li>{e(T(LAB_LABEL.get(x['test'], x['test'])))}: <bdi dir=\"ltr\">{e(T.num(x['value']))} {e(x['unit'])}</bdi> "
        f"<b>{e(T(x['flag']))}</b> <small>({e(T('reference'))} {e(ref_text(x, T, inline=True))})</small></li>"
        for x in r.get("lab_results", []) if x["flag"])
    lp = r.get("lymphocyte_pattern")
    gf = r.get("genetic_followup")
    alerts = "".join(f"<li>☐ {e(T(a['alert']))}</li>" for a in r["alerts"])
    tests = ("".join(f"<li>{e(first_line_text(o, T))}</li>" for o in r.get("first_line", [])) if patient.get("step") == 1
             else "".join(f"<li>{e(test_line(t, T))}</li>" for t in r["next_tests"]))
    blank = "<span class=\"blank\"></span>"
    sections = [
        f"<p class=\"u {e(r['urgency'])}\">{e(T('Urgency'))}: {e(T(r['urgency'].upper()))}</p>",
        f"<table class=\"who\"><tr><th>{e(T('To'))}</th><td>{blank}</td></tr>"
        f"<tr><th>{e(T('From (clinician, hospital, phone)'))}</th><td>{blank}</td></tr>"
        f"<tr><th>{e(T('Date'))}</th><td><bdi>{e(r['date'])}</bdi></td></tr></table>",
        f"<h2>{e(T('Patient'))}</h2><p>{e(T('Study code'))}: <bdi>{e(str(patient.get('id', '')))}</bdi> · "
        f"{e(T.age(patient['age_months']))} · {e(T(str(patient.get('sex') or 'sex not given')))} · "
        f"<bdi>{e(str(patient.get('country') or ''))}</bdi> · {e(T('Parents related'))}: {e(T(cons))}"
        + "".join(f" · {e(c)}" for c in context_labels(patient, T)) + "</p>",
        f"<h2>{e(T('Reason for referral'))}</h2><p>{reason}</p>",
    ]
    if signs:
        sections.append(f"<h2>{e(T('Signs'))}</h2><ul class=\"two\">{signs}</ul>")
    sections.append(f"<h2>{e(T('Blood results outside the range for age'))}</h2>"
                    + (f"<ul>{abnormal}</ul>" if abnormal else f"<p>{e(T('None, or no blood results given.'))}</p>"))
    if lp:
        sections.append(f"<h2>{e(T('Lymphocyte pattern'))}</h2><p><b dir=\"ltr\">{e(lp['pattern'])}</b>. "
                        f"{e(T('Genes IUIS 2024 lists with this pattern'))}: <i dir=\"ltr\">{e(', '.join(lp['genes']))}</i></p>")
    if gf:
        shown = ", ".join(f"{v['gene']} ({T(v['classification'])}, {T(v['zygosity'])})" for v in gf["variants"]) or T("no variant reported")
        sections.append(f"<h2>{e(T('Genetic result'))}</h2><p><bdi dir=\"ltr\">{e(shown)}</bdi>. {e(T(gf['verdict']))}</p>")
    tl = timeline_rows(patient, r, T)
    given = [t for t in patient.get("treatments", [])]
    if tl:
        sections.append(f"<h2>{e(T('Case timeline'))}</h2><ul class=\"tl\">"
                        + "".join(f"<li><bdi>{e(d)}</bdi>: {e(text)}</li>" for d, text in tl) + "</ul>")
    elif given:
        sections.append(f"<h2>{e(T('Treatment so far'))}</h2><ul>"
                        + "".join(f"<li><bdi>{e(t['date'])}</bdi>: {e(treatment_text(t, T))}</li>" for t in given) + "</ul>")
    if alerts:
        sections.append(f"<h2>{e(T('Safety measures advised (tick when done)'))}</h2><ul class=\"tick\">{alerts}</ul>")
    if tests:
        sections.append(f"<h2>{e(T('Tests requested or still to do'))}</h2><ul class=\"two\">{tests}</ul>")
    sections.append(f"<table class=\"who sign\"><tr><th>{e(T('Name and signature'))}</th><td>{blank}</td></tr></table>")
    return f"""<!DOCTYPE html><html lang="{T.lang}"{' dir="rtl"' if rtl else ''}><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{e(T('Referral to paediatric immunology'))}</title><style>
@page{{size:A4;margin:14mm}}body{{font:13px/1.45 system-ui,-apple-system,'Segoe UI',sans-serif;color:#10223A;max-width:780px;margin:24px auto;padding:0 18px}}
h1{{font-size:21px;margin:0 0 6px}}h2{{font-size:14px;margin:14px 0 4px;color:#1F5FA8;text-transform:uppercase;letter-spacing:.03em}}
p,ul{{margin:4px 0}}ul{{padding-inline-start:20px}}ul.tick{{list-style:none;padding-inline-start:4px}}ul.two{{columns:2;column-gap:28px}}
.u{{display:inline-block;color:#fff;font-weight:700;padding:3px 10px;border-radius:5px;background:#1565c0}}.u.urgent{{background:#c62828}}.u.high{{background:#e65100}}.u.none{{background:#2e7d32}}
table.who{{border-collapse:collapse;width:100%;margin-top:8px}}.who th{{text-align:start;font-weight:600;width:38%;padding:6px 0;vertical-align:bottom}}
.blank{{display:block;border-bottom:1px solid #10223A;height:20px}}.sign{{margin-top:22px}}small{{color:#4a5b72}}footer{{margin-top:16px;font-size:11px;color:#4a5b72}}
.noprint{{margin:0 0 14px}}.noprint button{{font:inherit;font-weight:700;background:#C2410C;color:#fff;border:0;border-radius:6px;padding:8px 16px;cursor:pointer}}
@media print{{.noprint{{display:none}}body{{margin:0;max-width:none;font-size:11.5px;line-height:1.35}}h1{{font-size:18px}}h2{{font-size:12px;margin:9px 0 2px}}.who th{{padding:3px 0}}.blank{{height:16px}}.sign{{margin-top:14px}}}}
</style></head><body>
<div class="noprint"><button onclick="window.print()">{e(T('Print or save as PDF'))}</button></div>
<h1>{e(T('Referral to paediatric immunology'))}</h1>
{''.join(sections)}
<footer>{e(T(LETTER_NOTE))}</footer></body></html>"""


def run_date() -> str:
    """Today, or the date in SOURCE_DATE_EPOCH (the reproducible-builds convention) so a rerun is byte-identical."""
    epoch = os.environ.get("SOURCE_DATE_EPOCH")
    if epoch and epoch.isdigit():
        return datetime.fromtimestamp(int(epoch), tz=timezone.utc).date().isoformat()
    return date.today().isoformat()


def data_files() -> List[Path]:
    return sorted(f for f in DATA.rglob("*") if f.is_file() and f.suffix in (".csv", ".tsv", ".md", ".json", ".psv"))


def sha256(f: Path) -> str:
    return hashlib.sha256(f.read_bytes()).hexdigest()


def data_fingerprint() -> str:
    """One SHA-256 over every rule, reference and translation file: same value means the same rule set."""
    h = hashlib.sha256()
    for f in data_files():
        h.update(f.relative_to(DATA).as_posix().encode() + b"\0" + f.read_bytes())
    return h.hexdigest()


def clawbio_repro():
    """ClawBio's shared reproducibility writers when the skill sits inside the ClawBio repository, else None.

    The skill also runs on its own (offline, standard library only, Python 3.9+); then it writes the same files itself."""
    root = Path(__file__).resolve().parents[2]
    if not (root / "clawbio" / "common" / "reproducibility.py").is_file():
        return None
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    try:
        from clawbio.common import reproducibility
    except Exception:  # an older Python or a partial checkout: fall back to the skill's own writer
        return None
    return reproducibility


def write_repro(outdir: Path, inputs: List[Path], argv: List[str], written: List[Path]) -> List[Path]:
    rd = outdir / "reproducibility"; rd.mkdir(exist_ok=True)
    command = ("# IEI Navigator " + VERSION + f" (rule set {data_fingerprint()[:12]})\n"
               "# Rerun with the same SOURCE_DATE_EPOCH for byte-identical outputs, then check them with:\n"
               "#   cd <output dir> && shasum -a 256 -c reproducibility/checksums.sha256\n"
               + (f"export SOURCE_DATE_EPOCH={os.environ['SOURCE_DATE_EPOCH']}\n" if os.environ.get("SOURCE_DATE_EPOCH") else "")
               + "python3 " + " ".join(shlex.quote(a) for a in argv))
    python = f"{sys.version_info.major}.{sys.version_info.minor}"
    rp = clawbio_repro()
    if rp:
        cmd = rp.write_commands_sh(outdir, command)
        env = rp.write_environment_yml(outdir, "clawbio-iei-navigator", [], python_version=python)
        sums = rp.write_checksums(written + [env], outdir, anchor=outdir)
    else:
        cmd = rd / "commands.sh"
        cmd.write_text("#!/usr/bin/env bash\n" + command + "\n", encoding="utf-8")
        env = rd / "environment.yml"
        env.write_text(f"name: clawbio-iei-navigator\nchannels:\n  - conda-forge\ndependencies:\n  - python={python}\n  - pip\n",
                       encoding="utf-8")
        sums = rd / "checksums.sha256"  # outputs only, relative to the output folder, so `shasum -c` works there
        sums.write_text("".join(f"{sha256(f)}  {f.relative_to(outdir).as_posix()}\n" for f in written + [env]), encoding="utf-8")
    ins = rd / "inputs.sha256"  # what went in: patient files and the skill's rule set
    ins.write_text("".join(f"{sha256(f)}  {f.name}\n" for f in inputs)
                   + "".join(f"{sha256(f)}  data/{f.relative_to(DATA).as_posix()}\n" for f in data_files()), encoding="utf-8")
    return [cmd, env, sums, ins]


# ---------------------------------------------------------------- CLI
LEVEL_OR_NONE = {**LEVEL_LABEL, "none": "not suggested"}


def changes_since(prev: Dict[str, Any], res: Dict[str, Any]) -> List[Dict[str, Any]]:
    """What moved between the previous step's result.json and this one: urgency, matches, results, alerts."""
    out: List[Dict[str, Any]] = []
    if prev.get("urgency") != res["urgency"]:
        out.append({"kind": "urgency", "from": prev.get("urgency", "none"), "to": res["urgency"]})
    before = {s["category"]: s["level"] for s in prev.get("suspected", [])}
    now = {s["category"]: s["level"] for s in res["suspected"]}
    for c in CATEGORIES:
        a, b = before.get(c, "none"), now.get(c, "none")
        if a != b and {"strong", "possible"} & {a, b}:
            out.append({"kind": "category", "name": CATEGORIES[c], "from": a, "to": b})
    old = {x["test"]: x for x in prev.get("lab_results", [])}
    fresh = [x for x in res.get("lab_results", []) if x["test"] not in old or old[x["test"]]["value"] != x["value"]]
    out += [{"kind": "result", "test": x["test"], "value": x["value"], "unit": x["unit"], "flag": x["flag"]} for x in fresh if x["flag"]]
    normal = [x["test"] for x in fresh if not x["flag"]]
    if normal:
        out.append({"kind": "normal", "tests": normal})
    seen = {a["alert"] for a in prev.get("alerts", [])}
    out += [{"kind": "alert", "text": a["alert"]} for a in res["alerts"] if a["alert"] not in seen]
    if res.get("lymphocyte_pattern") and not prev.get("lymphocyte_pattern"):
        out.append({"kind": "pattern", "pattern": res["lymphocyte_pattern"]["pattern"]})
    gf = res.get("genetic_followup")
    if gf and gf["verdict"] != (prev.get("genetic_followup") or {}).get("verdict"):
        out.append({"kind": "genetic", "text": gf["verdict"]})
    seen = {n["note"] for n in prev.get("notes", [])}
    out += [{"kind": "note", "text": n["note"]} for n in res["notes"] if n["note"] not in seen]
    return out


def change_text(c: Dict[str, Any], T: "Translator") -> str:
    k = c["kind"]
    if k == "urgency":
        return f"{T('Urgency')}: {T(c['from'].upper())} → {T(c['to'].upper())}"
    if k == "category":
        return f"{T(c['name'])}: {T(LEVEL_OR_NONE[c['from']])} → {T(LEVEL_OR_NONE[c['to']])}"
    if k == "result":
        return (f"{T('New result outside the range for age')}: {T(LAB_LABEL.get(c['test'], c['test']))} "
                f"{T.num(c['value'])} {c['unit']} ({T(c['flag'])})")
    if k == "normal":
        return f"{T('New results within the range for age')}: {', '.join(T(LAB_LABEL.get(t, t)) for t in c['tests'])}"
    if k == "pattern":
        return f"{T('Lymphocyte pattern')}: {c['pattern']}"
    label = {"alert": "New safety alert", "genetic": "Genetic result", "note": "New note"}[k]
    return f"{T(label)}: {T(c['text'])}"


# The verdict at the end of each step (ESID 2012 multi-stage protocol; the rules are this tool's, listed for review).
GATE_TEXT = {
    "refer": "Refer now to paediatric immunology. Do not wait for the next step: send the referral letter and do the "
             "remaining tests with the immunologist.",
    "wait1": "Go to step 2 when these first results are back.",
    "wait2": "Enter the blood count and immunoglobulins to decide whether immune tests are needed.",
    "check2": "Rule out the secondary cause first; repeat the immunoglobulins once it is treated or excluded.",
    "go2": "Immune tests are indicated: go to step 3.",
    "check2_ig": "The IgG was measured after immunoglobulin replacement started, so it cannot be read: find a sample "
                 "from before the first infusion, and discuss with the immunologist which tests still work.",
    "stop2": "No immune tests are needed now. Review again if infections continue or the family history is positive.",
    "wait3": "Enter the lymphocyte subsets to decide whether genetic testing is needed.",
    "go3": "Genetic testing is indicated: go to step 4 and plan it with the immunologist.",
    "stop3": "These results do not point to genetic testing. Discuss with the immunologist if problems continue.",
    "wait4": "Enter the genetic result when it is back.",
    "done4": "Genetic diagnosis made: follow the actions after the genetic result.",
    "check4": "The genetic result does not settle the diagnosis: review it with the immunologist and the laboratory.",
}
GATE_STATUS = {"refer": "Refer now", "wait": "Waiting for results", "check": "Check first", "go": "Go to the next step",
               "stop": "Not needed now", "done": "Done"}


def step_gate(patient: Dict[str, Any], res: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """One verdict for the end of the step: refer, wait, check, go, stop or done, with what it rests on."""
    step = patient.get("step")
    if not step:
        return None
    gene_tests = [t["test"] for t in res["next_tests"] if len(t["cost"]) == 4]
    other_tests = [t["test"] for t in res["next_tests"] if len(t["cost"]) < 4]
    strong = [s for s in res["suspected"] if s["level"] == "strong"]
    flagged = [x for x in res.get("lab_results", []) if x["flag"]]
    shown = {x["test"] for x in res.get("lab_results", [])}
    refer_alert = any(a["source"] in ("PAI2014", "HLH2004") for a in res["alerts"])  # same-day referral alerts
    if (res["urgency"] == "urgent" or refer_alert) and step < 4:
        items = [o["test"] for o in res.get("first_line", [])] if step == 1 else other_tests + gene_tests
        return {"status": "refer", "key": "refer", "items": items, "source": "PAI2014;ESID2012"}
    if step == 1:
        return {"status": "wait", "key": "wait1", "items": [o["test"] for o in res.get("first_line", [])], "source": "ESID2012"}
    if step == 2:
        if not ({"ALC", "IgG"} & shown):
            return {"status": "wait", "key": "wait2", "items": [], "source": "ESID2012"}
        if strong:
            return {"status": "go", "key": "go2", "items": other_tests, "source": "ESID2012"}
        if ig_masked(patient, {x["test"]: x["value"] for x in res.get("lab_results", [])}):
            return {"status": "check", "key": "check2_ig", "items": other_tests, "source": "AAAAI_IVIG"}
        if secondary_igg(patient, res["lab_flags"]) or patient.get("hiv") == "infected":
            return {"status": "check", "key": "check2", "items": other_tests, "source": "ESID2012;PATEL2019"}
        if flagged or any(s["level"] == "possible" for s in res["suspected"]):
            return {"status": "go", "key": "go2", "items": other_tests, "source": "ESID2012"}
        return {"status": "stop", "key": "stop2", "items": [], "source": "ESID2012"}
    if step == 3:
        if "CD3" not in shown:
            return {"status": "wait", "key": "wait3", "items": [], "source": "ESID2012"}
        if res.get("lymphocyte_pattern") or strong:
            return {"status": "go", "key": "go3", "items": gene_tests, "source": "ESID2012;IUIS2024"}
        return {"status": "stop", "key": "stop3", "items": [], "source": "ESID2012"}
    gf = res.get("genetic_followup")
    if not gf:
        return {"status": "wait", "key": "wait4", "items": gene_tests, "source": "ESID2012"}
    return ({"status": "done", "key": "done4", "items": [], "source": "ACMG2015"} if gf["outcome"] == "confirmed"
            else {"status": "check", "key": "check4", "items": [], "source": "ACMG2015"})


def timeline_entry(patient: Dict[str, Any], res: Dict[str, Any]) -> Dict[str, Any]:
    main = [s for s in res["suspected"] if s["level"] != "weak"]
    return {"step": patient["step"], "date": patient["step_date"], "urgency": res["urgency"],
            "gate": (res.get("gate") or {}).get("status", ""),
            "match": main[0]["name"] if main else "", "level": main[0]["level"] if main else "",
            "flagged": [x["test"] for x in res.get("lab_results", []) if x["flag"]],
            "pattern": (res.get("lymphocyte_pattern") or {}).get("pattern", ""),
            "genetic": (res.get("genetic_followup") or {}).get("outcome", "")}


def timeline_rows(patient: Dict[str, Any], r: Dict[str, Any], T: "Translator") -> List[Tuple[str, str]]:
    """The case so far, by date: each step's verdict and every logged treatment."""
    rows = []
    for t in r.get("timeline") or []:
        bits = [f"{T('Step')} {t['step']}, {T(STEPS[t['step']])}", T(t["urgency"].upper())]
        if t["gate"]:
            bits.append(T(GATE_STATUS[t["gate"]]))
        if t["match"]:
            bits.append(f"{T(LEVEL_LABEL[t['level']])}: {T(t['match'])}")
        if t["flagged"]:
            bits.append(f"{T('outside the range')}: {', '.join(T(LAB_LABEL.get(x, x)) for x in t['flagged'])}")
        if t["pattern"]:
            bits.append(t["pattern"])
        rows.append((t["date"], 0, " · ".join(bits)))
    rows += [(t["date"], 1, treatment_text(t, T)) for t in patient.get("treatments", [])]
    if patient.get("referred_date") and r.get("timeline"):
        rows.append((patient["referred_date"], 2, T("Referred to paediatric immunology")))
    return [(d, text) for d, _, text in sorted(rows)]


def run(patient_path: Path, labs_path: Optional[Path], vcf_path: Optional[Path], outdir: Path, argv: List[str],
        langs: Tuple[str, ...] = (), result_path: Optional[Path] = None, previous_path: Optional[Path] = None) -> Dict[str, Any]:
    patient = load_patient(patient_path)
    labs, warnings = load_labs(labs_path)
    res = triage(patient, labs)
    panel = gene_panel(res["suspected"])
    candidates: List[Dict[str, Any]] = []
    roh: Optional[Dict[str, Any]] = None
    if vcf_path:
        roh = find_roh(vcf_path)
        candidates, vw = rank_variants(vcf_path, patient, res["suspected"], roh)
        warnings += vw + roh["warnings"]
    res["roh"] = roh
    res["genetic_followup"] = None
    if result_path:
        variants, gw = load_genetic_result(result_path)
        warnings += gw
        res["genetic_followup"] = genetic_followup(patient, res["suspected"], variants)
    res["gate"] = step_gate(patient, res)
    res["changes"], res["previous_step"], res["new_care"] = None, None, None
    prev: Dict[str, Any] = {}
    if previous_path:
        prev = json.loads(previous_path.read_text(encoding="utf-8"))
        res["changes"] = changes_since(prev, res)
        res["previous_step"] = (prev.get("patient") or {}).get("step")
        res["new_care"] = [c["id"] for c in res["interim_care"] if c["id"] not in {x["id"] for x in prev.get("interim_care", [])}]
    res["timeline"] = None
    if patient.get("step"):  # earlier steps from the previous result; a redone step replaces its later ones
        before = [t for t in (prev.get("timeline") or []) if t["step"] < patient["step"]]
        res["timeline"] = before + [timeline_entry(patient, res)]
    outdir.mkdir(parents=True, exist_ok=True)
    inputs = [p for p in (patient_path, labs_path, vcf_path, result_path, previous_path) if p]
    write_outputs(outdir, patient, res, panel, candidates, inputs, argv, warnings, langs)
    return json.loads((outdir / "result.json").read_text(encoding="utf-8"))


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="IEI Navigator: paediatric inborn errors of immunity triage")
    ap.add_argument("--input", type=Path, help="patient.yaml")
    ap.add_argument("--labs", type=Path, help="labs.csv with columns test,value,unit")
    ap.add_argument("--vcf", type=Path, help="VEP-annotated VCF (optional)")
    ap.add_argument("--output", type=Path, default=Path("iei_navigator_report"))
    ap.add_argument("--demo", nargs="?", const="scid", choices=sorted(DEMOS), help="run a synthetic demo case")
    ap.add_argument("--genetic-result", type=Path, help="genetic report as CSV: gene,classification,zygosity")
    ap.add_argument("--lang", default="", help="extra report languages, comma-separated: fr, ar")
    ap.add_argument("--previous", type=Path, help="result.json of the case's previous step, to list what changed")
    args = ap.parse_args(argv)
    if args.demo:
        y, l, v = DEMOS[args.demo]
        args.input, args.labs, args.vcf = DEMO / y, DEMO / l, (DEMO / v if v else None)
    if not args.input:
        ap.error("--input is required (or use --demo)")
    for p in (args.input, args.labs, args.vcf, args.genetic_result):
        if p and not p.exists():
            print(f"Error: file not found: {p}", file=sys.stderr)
            return 1
    langs = tuple(l.strip() for l in args.lang.split(",") if l.strip())
    for l in langs:
        if not (DATA / "i18n" / f"{l}.json").exists():
            print(f"Error: no translation file for language '{l}' (available: fr, ar)", file=sys.stderr)
            return 1
    try:
        res = run(args.input, args.labs, args.vcf, args.output, [str(Path(__file__).name)] + (argv if argv is not None else sys.argv[1:]), langs,
              args.genetic_result, args.previous)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    top = res["suspected"][0]["name"] if res["suspected"] else "no category"
    print(f"Urgency: {res['urgency'].upper()} | top: {top} | report: {args.output / 'report.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
