#!/usr/bin/env python3
"""pgx-prescription-checker: does the patient's genotype change what a new prescription does?

The doctor names a drug. The skill checks it against the patient's stored
pharmacogenomic results (CYP2C19, CYP2D6, HLA-B alleles) and current medicines:

- drug-gene: the drug needs an enzyme the patient lacks (clopidogrel in a CYP2C19
  poor metabolizer) or carries an allele that makes it dangerous (abacavir with
  HLA-B*57:01).
- drug-drug-gene: another medicine blocks or speeds up the enzyme, so the
  patient behaves like a different phenotype (phenoconversion), for example
  omeprazole turning a CYP2C19 intermediate metabolizer into a poor one.

Adapted from the ClawBio Doha hackathon team's PGx-DDI CDS prototype. The
engine is deterministic, standard library only, and returns CDS Hooks cards.

Usage:
    python pgx_prescription_checker.py --input patient.json --prescribe clopidogrel --output out/
    python pgx_prescription_checker.py --demo --output out/
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import re
import sys
import uuid
from dataclasses import asdict, dataclass, field
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from clawbio.common.report import DISCLAIMER, Dataset, write_result_json  # noqa: E402
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

SKILL_NAME = "pgx-prescription-checker"
VERSION = "0.1.0"
KB_VERSION = "pgx-kb-0.1.0"
KB_CHECKED = "2026-12-06"
DEMO_PATIENT = SKILL_DIR / "demo_patient.json"
DEMO_PRESCRIPTION = "clopidogrel"

CPIC = {
    "clopidogrel|CYP2C19": ("CPIC clopidogrel and CYP2C19 (Lee et al. 2022)",
                            "https://cpicpgx.org/guidelines/guideline-for-clopidogrel-and-cyp2c19/"),
    "codeine|CYP2D6": ("CPIC opioids and CYP2D6 (Crews et al. 2021)",
                       "https://cpicpgx.org/guidelines/guideline-for-codeine-and-cyp2d6/"),
    "abacavir|HLA-B*57:01": ("CPIC abacavir and HLA-B (Martin et al. 2014); FDA abacavir boxed warning",
                             "https://cpicpgx.org/guidelines/guideline-for-abacavir-and-hla-b/"),
    "carbamazepine|HLA-B*15:02": ("CPIC carbamazepine and HLA-B/HLA-A (Phillips et al. 2018)",
                                  "https://cpicpgx.org/guidelines/guideline-for-carbamazepine-and-hla-b/"),
}

# ---------------------------------------------------------------- knowledge base
# Ordered from highest to lowest enzyme function.
PHENOTYPES = ["UM", "RM", "NM", "IM", "PM"]
PHENOTYPE_WORDS = {
    "ultrarapid metabolizer": "UM", "rapid metabolizer": "RM", "normal metabolizer": "NM",
    "extensive metabolizer": "NM", "intermediate metabolizer": "IM", "poor metabolizer": "PM",
}

DRUGS = {
    "clopidogrel": {"rxcui": "32968", "aliases": ["plavix"]},
    "omeprazole": {"rxcui": "7646", "aliases": ["prilosec", "losec"]},
    "esomeprazole": {"rxcui": "283742", "aliases": ["nexium"]},
    "pantoprazole": {"rxcui": "40790", "aliases": ["protonix"]},
    "prasugrel": {"rxcui": "613391", "aliases": ["effient"]},
    "ticagrelor": {"rxcui": "1116632", "aliases": ["brilinta"]},
    "codeine": {"rxcui": "2670", "aliases": []},
    "morphine": {"rxcui": "7052", "aliases": []},
    "paroxetine": {"rxcui": "32937", "aliases": ["paxil"]},
    "sertraline": {"rxcui": "36437", "aliases": ["zoloft"]},
    "fluoxetine": {"rxcui": "4493", "aliases": ["prozac"]},
    "bupropion": {"rxcui": "42347", "aliases": ["wellbutrin"]},
    "fluvoxamine": {"rxcui": "42355", "aliases": ["luvox"]},
    "rifampin": {"rxcui": "9384", "aliases": ["rifampicin", "rifadin"]},
    "tacrolimus": {"rxcui": "42316", "aliases": ["prograf"]},
    "abacavir": {"rxcui": "190521", "aliases": ["ziagen"]},
    "carbamazepine": {"rxcui": "2002", "aliases": ["tegretol"]},
}

# How a gene product acts on a drug.
#   activation: the enzyme turns a prodrug into its active form; inactivation: it clears the drug.
#   concern: which change in active drug matters. actionable: a genotype changes the recommendation.
#   direct: tier for the drug alone at each effective phenotype (CPIC recommendation strength).
ROLES = {
    "clopidogrel|CYP2C19": {
        "role": "activation", "concern": ["decreased"], "actionable": True,
        "direct": {"PM": "critical", "IM": "warning"},
        "advice": {
            "PM": "CPIC: avoid standard-dose clopidogrel; use prasugrel or ticagrelor if not contraindicated "
                  "(strong recommendation for ACS/PCI).",
            "IM": "CPIC: avoid standard-dose clopidogrel; use prasugrel or ticagrelor if not contraindicated "
                  "(moderate recommendation for ACS/PCI).",
        },
    },
    "codeine|CYP2D6": {
        "role": "activation", "concern": ["decreased", "increased"], "actionable": True,
        "direct": {"PM": "critical", "UM": "critical", "IM": "info"},
        "advice": {
            "PM": "CPIC: avoid codeine because of possible lack of effect; use a non-tramadol opioid or a "
                  "non-opioid analgesic.",
            "UM": "CPIC: avoid codeine because of the risk of serious toxicity (too much morphine); use a "
                  "non-tramadol opioid or a non-opioid analgesic.",
            "IM": "CPIC: use the labelled dose; if there is no response, use a non-tramadol opioid.",
        },
    },
    "tacrolimus|CYP3A4": {
        "role": "inactivation", "concern": ["decreased", "increased"], "actionable": False,
        "direct": {}, "advice": {},
        "guideline": "No CYP3A4 genotype guideline; management by trough monitoring",
    },
}

# Drugs that inhibit or induce a gene's product (FDA table of CYP inhibitors and inducers).
MODULATORS = {
    "omeprazole": [{"gene": "CYP2C19", "effect": "inhibits", "strength": "moderate",
                    "caveat": "Strength classification differs between sources."}],
    "esomeprazole": [{"gene": "CYP2C19", "effect": "inhibits", "strength": "moderate", "caveat": ""}],
    "pantoprazole": [{"gene": "CYP2C19", "effect": "inhibits", "strength": "weak", "caveat": ""}],
    "paroxetine": [{"gene": "CYP2D6", "effect": "inhibits", "strength": "strong", "caveat": ""}],
    "fluoxetine": [{"gene": "CYP2D6", "effect": "inhibits", "strength": "strong", "caveat": ""},
                   {"gene": "CYP2C19", "effect": "inhibits", "strength": "strong", "caveat": ""}],
    "bupropion": [{"gene": "CYP2D6", "effect": "inhibits", "strength": "strong", "caveat": ""}],
    "fluvoxamine": [{"gene": "CYP2C19", "effect": "inhibits", "strength": "strong", "caveat": ""}],
    "sertraline": [{"gene": "CYP2D6", "effect": "inhibits", "strength": "weak", "caveat": ""}],
    "rifampin": [{"gene": "CYP3A4", "effect": "induces", "strength": "strong", "caveat": ""},
                 {"gene": "CYP2C19", "effect": "induces", "strength": "strong", "caveat": ""}],
}
FDA_CYP_TABLE = ("FDA Drug Development and Drug Interactions: Table of Substrates, Inhibitors and Inducers",
                 "https://www.fda.gov/drugs/drug-interactions-labeling/"
                 "healthcare-professionals-fdas-examples-drugs-interact-cyp-enzymes-and-transporter-systems")

# Curated drug-drug entries; key is the two names sorted and joined by "|".
DDI = {
    "clopidogrel|omeprazole": {
        "severity": "major",
        "short": "omeprazole may reduce clopidogrel's antiplatelet effect",
        "mechanism": "Omeprazole inhibits CYP2C19, which converts clopidogrel to its active metabolite.",
        "management": "Avoid the combination; if acid suppression is needed, use a PPI with weaker CYP2C19 "
                      "inhibition such as pantoprazole.",
        "sources": ["FDA clopidogrel (Plavix) label, section 7", "CPIC clopidogrel/CYP2C19 guideline"],
    },
    "clopidogrel|esomeprazole": {
        "severity": "major",
        "short": "esomeprazole may reduce clopidogrel's antiplatelet effect",
        "mechanism": "Esomeprazole inhibits CYP2C19, which converts clopidogrel to its active metabolite.",
        "management": "Avoid the combination; consider pantoprazole.",
        "sources": ["FDA clopidogrel (Plavix) label, section 7"],
    },
    "clopidogrel|pantoprazole": {
        "severity": "minor", "short": "pantoprazole has weak CYP2C19 inhibition",
        "mechanism": "Weak CYP2C19 inhibition.", "management": "No change generally needed.",
        "sources": ["FDA clopidogrel (Plavix) label"],
    },
    "codeine|paroxetine": {
        "severity": "major",
        "short": "paroxetine blocks conversion of codeine to morphine",
        "mechanism": "Paroxetine strongly inhibits CYP2D6, which converts codeine to morphine; pain relief "
                     "may be lost.",
        "management": "Avoid the combination or use an analgesic that does not need CYP2D6 activation.",
        "sources": ["FDA codeine label", "CPIC opioids/CYP2D6 guideline"],
    },
    "codeine|sertraline": {
        "severity": "minor", "short": "sertraline has weak CYP2D6 inhibition",
        "mechanism": "Weak CYP2D6 inhibition.", "management": "No change generally needed.",
        "sources": ["FDA table of CYP inhibitors"],
    },
    "rifampin|tacrolimus": {
        "severity": "major",
        "short": "rifampin lowers tacrolimus levels",
        "mechanism": "Rifampin induces CYP3A4, increasing tacrolimus clearance.",
        "management": "Avoid if possible; otherwise monitor tacrolimus troughs closely and adjust the dose, "
                      "including after rifampin is stopped.",
        "sources": ["FDA tacrolimus (Prograf) label"],
    },
}

# Alleles whose presence makes a drug dangerous (HLA hypersensitivity).
ALLELE_RULES = {
    "abacavir": {
        "allele": "HLA-B*57:01", "positive": "critical", "untested": "warning",
        "why_positive": "HLA-B*57:01 carriers have a high risk of abacavir hypersensitivity, which can be fatal. "
                        "CPIC and the FDA label: do not use abacavir.",
        "why_untested": "Screen for HLA-B*57:01 before starting abacavir (FDA label, CPIC).",
    },
    "carbamazepine": {
        "allele": "HLA-B*15:02", "positive": "critical", "untested": "info",
        "why_positive": "HLA-B*15:02 carriers have a raised risk of Stevens-Johnson syndrome / toxic epidermal "
                        "necrolysis. CPIC: if carbamazepine-naive, do not use carbamazepine.",
        "why_untested": "Testing for HLA-B*15:02 is recommended before starting carbamazepine in patients with "
                        "ancestry where the allele is common (FDA label, CPIC).",
    },
}

ALT_MODULATOR = {
    "omeprazole": [{"drug": "pantoprazole", "note": "weaker CYP2C19 inhibition"}],
    "esomeprazole": [{"drug": "pantoprazole", "note": "weaker CYP2C19 inhibition"}],
    "paroxetine": [{"drug": "sertraline", "note": "weaker CYP2D6 inhibition; psychiatric suitability is the "
                                                  "prescriber's decision"}],
    "fluoxetine": [{"drug": "sertraline", "note": "weaker CYP2D6/CYP2C19 inhibition; psychiatric suitability "
                                                  "is the prescriber's decision"}],
}
ALT_SUBSTRATE = {
    "clopidogrel|CYP2C19": [
        {"drug": "prasugrel", "requires_indication": "ACS_PCI",
         "note": "not dependent on CYP2C19 activation; check contraindications"},
        {"drug": "ticagrelor", "requires_indication": "ACS_PCI",
         "note": "not dependent on CYP2C19 activation; check contraindications"},
    ],
    "codeine|CYP2D6": [
        {"drug": "morphine", "requires_indication": None,
         "note": "not dependent on CYP2D6 activation; a non-opioid analgesic is another option"},
    ],
}

# Used only when a lab reports a diplotype without a phenotype (CPIC CYP2C19 allele function table).
DIPLOTYPE_PHENOTYPE = {
    "CYP2C19": {
        "*1/*1": "NM", "*1/*2": "IM", "*1/*3": "IM", "*2/*2": "PM", "*2/*3": "PM", "*3/*3": "PM",
        "*1/*17": "RM", "*17/*17": "UM", "*2/*17": "IM", "*3/*17": "IM",
    },
}

CONDITION_KEYWORDS = {"acute coronary": "ACS_PCI", "pci": "ACS_PCI", "coronary stent": "ACS_PCI",
                      "percutaneous coronary": "ACS_PCI", "myocardial infarction": "ACS_PCI"}

OVERRIDE_REASONS = [
    {"code": "benefit-outweighs", "display": "Benefit outweighs risk"},
    {"code": "no-alternative", "display": "No suitable alternative"},
    {"code": "monitoring-planned", "display": "Monitoring or genotyping planned"},
    {"code": "already-reviewed", "display": "Interaction already reviewed"},
]

TIER = {"none": 0, "info": 1, "warning": 2, "critical": 3}
STRENGTH = {"none": 0, "weak": 1, "moderate": 2, "strong": 3}
SEVERITY_TO_TIER = {"major": "warning", "moderate": "info", "minor": "none"}
SUMMARY_LIMIT = 140  # CDS Hooks card summary limit


def load_kb() -> dict:
    """A fresh copy of the knowledge base, so tests can change it safely."""
    return copy.deepcopy({
        "version": KB_VERSION, "drugs": DRUGS, "roles": ROLES, "modulators": MODULATORS, "ddi": DDI,
        "allele_rules": ALLELE_RULES, "alt_modulator": ALT_MODULATOR, "alt_substrate": ALT_SUBSTRATE,
        "diplotype_phenotype": DIPLOTYPE_PHENOTYPE, "condition_keywords": CONDITION_KEYWORDS,
        "override_reasons": OVERRIDE_REASONS,
    })


# ---------------------------------------------------------------- patient

@dataclass
class Patient:
    id: str
    active_meds: list
    pgx: dict = field(default_factory=dict)          # gene or allele -> result dict
    indications: set = field(default_factory=set)


def load_patient(path: Path, kb: dict | None = None) -> Patient:
    kb = kb or load_kb()
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError("patient file must hold a JSON object")
    meds = data.get("current_medications", [])
    meds = [m.get("name", "") if isinstance(m, dict) else str(m) for m in meds]
    indications = set(data.get("indications", []))
    for condition in data.get("conditions", []):
        text = (condition.get("name", "") if isinstance(condition, dict) else str(condition)).lower()
        for word, tag in kb["condition_keywords"].items():
            if re.search(rf"\b{re.escape(word)}\b", text):
                indications.add(tag)
    pgx = data.get("pgx", {})
    if not isinstance(pgx, dict):
        raise ValueError("'pgx' must be an object keyed by gene or allele")
    return Patient(id=str(data.get("patient_id", "")), active_meds=meds, pgx=pgx, indications=indications)


# ---------------------------------------------------------------- normalization

def _index(kb):
    if "_idx" not in kb:
        names = {}
        for n, d in kb["drugs"].items():
            names[n] = n
            for a in d["aliases"]:
                names[a] = n
        kb["_idx"] = names
    return kb["_idx"]


def normalize(name, kb):
    """Map a free-text drug name or brand ("Plavix 75 mg") to a knowledge-base name, else None."""
    if not name:
        return None
    names = _index(kb)
    s = str(name).lower().strip()
    if s in names:
        return names[s]
    for tok in re.split(r"[\s,/\-()]+", s):
        if tok in names:
            return names[tok]
    return None


# ---------------------------------------------------------------- genotype logic

def _phenotype(value):
    if not value:
        return None
    v = str(value).strip()
    if v.upper() in PHENOTYPES:
        return v.upper()
    return PHENOTYPE_WORDS.get(v.lower())


def genotype_state(patient, gene, kb):
    """(state, phenotype, reason): state is known, unknown or unusable."""
    e = patient.pgx.get(gene)
    if not e:
        return "unknown", None, "no result on file"
    if not e.get("structured", True):
        return "unusable", None, e.get("reason") or "result is not structured data"
    ph = _phenotype(e.get("phenotype"))
    if ph:
        return "known", ph, None
    dip = e.get("diplotype")
    if dip:
        table = kb["diplotype_phenotype"].get(gene, {})
        parts = str(dip).replace(" ", "").split("/")
        for key in ("/".join(parts), "/".join(reversed(parts))):
            if key in table:
                return "known", table[key], None
    return "unusable", None, "phenotype could not be determined from the stored result"


def allele_state(patient, allele):
    """(state, result): state is known, unknown or unusable; result is positive or negative."""
    e = patient.pgx.get(allele)
    if not e:
        return "unknown", None
    result = str(e.get("result", "")).strip().lower()
    if e.get("structured", True) and result in ("positive", "negative"):
        return "known", result
    return "unusable", None


def _step(pheno, n):
    """Move n steps along the function scale (positive = lower function), clamped."""
    i = PHENOTYPES.index(pheno) + n
    return PHENOTYPES[max(0, min(len(PHENOTYPES) - 1, i))]


def modulators_of(gene, drugs, kb):
    return [{"drug": d, **m} for d in drugs for m in kb["modulators"].get(d, []) if m["gene"] == gene]


def effective_phenotype(baseline, mods):
    """Phenoconversion heuristic: strong inhibitor -> PM; moderate inhibitor or inducer -> one step."""
    inh = [m for m in mods if m["effect"] == "inhibits" and STRENGTH[m["strength"]] >= 2]
    ind = [m for m in mods if m["effect"] == "induces" and STRENGTH[m["strength"]] >= 2]
    strong = [m["drug"] for m in inh if m["strength"] == "strong"]
    if strong:
        return "PM", True, [f"{', '.join(strong)} is a strong inhibitor, so the patient is functionally a poor "
                            "metabolizer whatever the genotype"]
    if inh:
        names = ", ".join(m["drug"] for m in inh)
        if baseline is None:
            return None, False, [f"{names} inhibits the enzyme, but the baseline genotype is unknown so the "
                                 "effective phenotype cannot be determined"]
        eff = _step(baseline, 1)
        if eff != baseline:
            return eff, False, [f"{names} inhibits the enzyme, shifting the phenotype from {baseline} to {eff} "
                                "(phenoconversion)"]
        return eff, False, [f"{names} inhibits the enzyme; baseline {baseline} cannot fall further"]
    if ind:
        names = ", ".join(m["drug"] for m in ind)
        if baseline is None:
            return None, False, [f"{names} induces the enzyme, but the baseline genotype is unknown"]
        eff = _step(baseline, -1)
        return eff, False, [f"{names} induces the enzyme, shifting the phenotype from {baseline} to {eff}"]
    return baseline, False, []


def _direction(role, effective):
    if effective in ("IM", "PM"):
        return "decreased" if role == "activation" else "increased"
    if effective in ("RM", "UM"):
        return "increased" if role == "activation" else "decreased"
    return None


def _modulation_direction(role, effect):
    if role == "activation":
        return "decreased" if effect == "inhibits" else "increased"
    return "increased" if effect == "inhibits" else "decreased"


# ---------------------------------------------------------------- findings

@dataclass
class Finding:
    kind: str                            # drug-gene | drug-drug-gene | drug-drug | drug-allele
    pair: tuple
    substrate: str | None = None
    modulator: str | None = None
    gene: str | None = None
    role: str | None = None
    effect: str | None = None
    strength: str | None = None
    ddi: dict | None = None
    inferred: bool = False
    actionable: bool = False
    state: str | None = None             # known | unknown | unusable | not_applicable
    state_reason: str | None = None
    baseline: str | None = None
    effective: str | None = None
    forced: bool = False                 # a strong inhibitor forces PM whatever the genotype
    direction: str | None = None         # decreased | increased
    tier: str = "none"
    notes: list = field(default_factory=list)
    advice: str | None = None
    source: tuple | None = None


def _source(substrate, gene):
    return CPIC.get(f"{substrate}|{gene}")


def _pair_findings(a, b, patient, kb, all_meds):
    ddi = kb["ddi"].get("|".join(sorted((a, b))))
    candidates, seen = [], set()
    for s, m in ((a, b), (b, a)):
        for mod in kb["modulators"].get(m, []):
            g = mod["gene"]
            if STRENGTH[mod["strength"]] >= 2 and f"{s}|{g}" in kb["roles"] and (s, m, g) not in seen:
                seen.add((s, m, g))
                candidates.append((s, m, g, mod))

    if not candidates:
        if not ddi or SEVERITY_TO_TIER[ddi["severity"]] == "none":
            return []
        return [Finding(kind="drug-drug", pair=(a, b), ddi=ddi, tier=SEVERITY_TO_TIER[ddi["severity"]])]

    out = []
    for s, m, g, mod in candidates:
        role = kb["roles"][f"{s}|{g}"]
        f = Finding(kind="drug-drug-gene", pair=(a, b), substrate=s, modulator=m, gene=g, role=role["role"],
                    effect=mod["effect"], strength=mod["strength"], ddi=ddi, inferred=ddi is None,
                    actionable=role["actionable"], source=_source(s, g))
        if mod.get("caveat"):
            f.notes.append(f"Source caveat: {mod['caveat']}")
        ddi_tier = SEVERITY_TO_TIER[ddi["severity"]] if ddi else "info"
        geno_tier = "none"
        if role["actionable"]:
            state, baseline, reason = genotype_state(patient, g, kb)
            others = [d for d in all_meds if d != s]
            eff, forced, notes = effective_phenotype(baseline, modulators_of(g, others, kb))
            f.state, f.state_reason, f.baseline, f.effective, f.forced = state, reason, baseline, eff, forced
            f.notes += notes
            if eff:
                f.direction = _direction(role["role"], eff)
                if f.direction in role["concern"]:
                    geno_tier = "critical" if eff in ("PM", "UM") else "warning"
                    f.advice = role["advice"].get(eff)
        else:
            f.state = "not_applicable"
            f.notes.append(role.get("guideline", ""))
        if f.direction is None:
            f.direction = _modulation_direction(role["role"], mod["effect"])
        tier = max(ddi_tier, geno_tier, key=TIER.get)
        if f.inferred and TIER[tier] > TIER["warning"]:
            tier = "warning"
            f.notes.append("Alert capped at warning because there is no curated interaction entry for this pair")
        f.tier = tier
        if tier != "none":
            out.append(f)
    return out


def _direct_findings(draft, active, patient, kb):
    """Drug-gene findings for the drug alone: the patient's own (or phenoconverted) phenotype."""
    out = []
    for key, role in kb["roles"].items():
        substrate, gene = key.split("|")
        if substrate != draft or not role["actionable"]:
            continue
        state, baseline, reason = genotype_state(patient, gene, kb)
        if state != "known":
            continue
        eff, forced, notes = effective_phenotype(baseline, modulators_of(gene, [d for d in active if d != draft], kb))
        direction = _direction(role["role"], eff)
        tier = role["direct"].get(eff, "none") if direction in role["concern"] else "none"
        if tier == "none":
            continue
        out.append(Finding(kind="drug-gene", pair=(draft,), substrate=draft, gene=gene, role=role["role"],
                           actionable=True, state=state, baseline=baseline, effective=eff, forced=forced,
                           direction=direction, tier=tier, notes=notes, advice=role["advice"].get(eff),
                           source=_source(draft, gene)))
    rule = kb["allele_rules"].get(draft)
    if rule:
        state, result = allele_state(patient, rule["allele"])
        if state == "known" and result == "positive":
            tier, why = rule["positive"], rule["why_positive"]
        elif state != "known":
            tier, why = rule["untested"], rule["why_untested"]
            if state == "unusable":
                why = f"A {rule['allele']} result exists but cannot be read. " + why
        else:
            tier, why = "none", ""
        if tier != "none":
            out.append(Finding(kind="drug-allele", pair=(draft,), substrate=draft, gene=rule["allele"],
                               actionable=True, state=state, baseline=result, tier=tier, advice=why,
                               source=_source(draft, rule["allele"])))
    return out


def evaluate_core(draft, active, patient, kb):
    """All findings for one drug against the other medicines and the patient's genotype."""
    all_meds = list(active) + [draft]
    findings = []
    for other in active:
        if other != draft:
            findings += _pair_findings(draft, other, patient, kb, all_meds)
    best = {}
    for f in findings:  # keep the highest tier per (pair, gene, substrate)
        k = (tuple(sorted(f.pair)), f.gene, f.substrate)
        if k not in best or TIER[f.tier] > TIER[best[k].tier]:
            best[k] = f
    covered = {(f.substrate, f.gene) for f in best.values() if f.substrate == draft and TIER[f.tier] >= 2}
    direct = [f for f in _direct_findings(draft, active, patient, kb) if (f.substrate, f.gene) not in covered]
    return sorted(list(best.values()) + direct, key=lambda f: (-TIER[f.tier], f.kind, f.pair))


# ---------------------------------------------------------------- suggestions

def _alt_is_safe(alt, replaced, draft, active, patient, kb):
    """Offer an alternative only if it raises no warning-level finding with the rest of the regimen."""
    regimen = [d for d in active if d != replaced]
    if draft != replaced:
        regimen.append(draft)
    return not [f for f in evaluate_core(alt, regimen, patient, kb) if TIER[f.tier] >= TIER["warning"]]


def _draft_swap(draft_id, patient_id, alt, kb, note):
    rx = kb["drugs"][alt]["rxcui"]
    return {
        "label": f"Replace with {alt}" + (f" ({note})" if note else ""),
        "actions": [
            {"type": "delete", "description": "Remove the draft order", "resourceId": draft_id},
            {"type": "create", "description": f"Create draft order for {alt}",
             "resource": {"resourceType": "MedicationRequest", "status": "draft", "intent": "order",
                          "subject": {"reference": f"Patient/{patient_id}"},
                          "medicationCodeableConcept": {"coding": [{
                              "system": "http://www.nlm.nih.gov/research/umls/rxnorm",
                              "code": rx, "display": alt}]}}},
        ],
    }


def _suggestions(f, draft, draft_id, active, patient, kb):
    sug = []
    if not f.gene or f.kind == "drug-allele":
        return sug
    if f.modulator:
        mod_strength = max([STRENGTH[m["strength"]] for m in kb["modulators"].get(f.modulator, [])
                            if m["gene"] == f.gene] or [0])
        for alt in kb["alt_modulator"].get(f.modulator, []):
            a = alt["drug"]
            a_str = max([STRENGTH[m["strength"]] for m in kb["modulators"].get(a, []) if m["gene"] == f.gene] or [0])
            if a_str >= mod_strength or not _alt_is_safe(a, f.modulator, draft, active, patient, kb):
                continue
            if f.modulator == draft:
                sug.append(_draft_swap(draft_id, patient.id, a, kb, alt["note"]))
            else:
                sug.append({"label": f"Review {f.modulator}: consider {a} ({alt['note']})", "actions": []})

    role = kb["roles"][f"{f.substrate}|{f.gene}"]
    if f.actionable and f.direction in role["concern"] and TIER[f.tier] >= TIER["warning"]:
        for alt in kb["alt_substrate"].get(f"{f.substrate}|{f.gene}", []):
            need = alt.get("requires_indication")
            if need and need not in patient.indications:
                continue
            a = alt["drug"]
            if not _alt_is_safe(a, f.substrate, draft, active, patient, kb):
                continue
            if f.substrate == draft:
                sug.append(_draft_swap(draft_id, patient.id, a, kb, alt["note"]))
            else:
                sug.append({"label": f"Review {f.substrate}: consider {a} ({alt['note']})", "actions": []})

    if f.actionable and f.state in ("unknown", "unusable") and not f.forced:
        sug.append({"label": f"Consider {f.gene} genotyping to refine this alert", "actions": []})
    return sug


# ---------------------------------------------------------------- cards

def _cap(s):
    return s[:1].upper() + s[1:]


def summary_line(f):
    if f.kind == "drug-allele":
        s = f"{_cap(f.substrate)}: {f.gene} " + ("positive" if f.baseline == "positive" else "not tested")
    elif f.kind == "drug-gene":
        word = "reduced" if f.direction == "decreased" else "increased"
        noun = "activation" if f.role == "activation" else "exposure"
        s = f"{_cap(f.substrate)}: {noun} {word} in a {f.gene} {f.effective}"
        if f.effective != f.baseline:
            s += f" (genotype {f.baseline}, shifted by co-medication)"
    elif not f.gene:
        a, b = (_cap(x) for x in f.pair)
        s = f"{a} + {b}: {f.ddi['short']}"
    else:
        a, b = (_cap(x) for x in f.pair)
        word = "reduced" if f.direction == "decreased" else "increased"
        tail = f" (functional {f.gene} {f.effective})" if f.effective in PHENOTYPES else f" ({f.gene})"
        noun = "activation" if f.role == "activation" else "exposure"
        s = f"{a} + {b}: {_cap(f.substrate)} {noun} {word} by {f.modulator}{tail}"
    return s if len(s) <= SUMMARY_LIMIT else s[:SUMMARY_LIMIT - 1] + "…"


def detail_text(f, kb):
    lines = []
    if f.kind == "drug-allele":
        lines.append(f"**Genotype:** {f.gene} {f.baseline or 'not on file'}.")
    elif f.gene and f.modulator:
        verb = {"inhibits": "inhibits", "induces": "induces"}[f.effect]
        what = "activates" if f.role == "activation" else "clears"
        lines.append(f"**Mechanism:** {f.modulator} {verb} {f.gene}, whose product {what} {f.substrate}. "
                     f"Expected effect: {f.direction} {'active drug' if f.role == 'activation' else 'drug exposure'}.")
    elif f.gene:
        what = "activates" if f.role == "activation" else "clears"
        lines.append(f"**Mechanism:** {f.gene}'s enzyme {what} {f.substrate}. Expected effect: {f.direction} "
                     f"{'active drug' if f.role == 'activation' else 'drug exposure'}.")
    else:
        lines.append(f"**Mechanism:** {f.ddi['mechanism']}")
    if f.kind in ("drug-gene", "drug-drug-gene") and f.actionable:
        if f.state == "known":
            lines.append(f"**Genotype:** {f.gene} baseline phenotype {f.baseline}; effective phenotype with "
                         f"current medicines {f.effective}.")
        elif f.state == "unusable":
            lines.append(f"**Genotype:** a {f.gene} result exists but cannot be used ({f.state_reason}). "
                         "Treated as unknown.")
        else:
            lines.append(f"**Genotype:** no {f.gene} result on file; patient-specific risk cannot be confirmed.")
    lines += [f"- {n}" for n in f.notes if n]
    if f.advice:
        lines.append(f"**Recommendation:** {f.advice}")
    if f.ddi:
        lines.append(f"**Management:** {f.ddi['management']}")
        lines.append(f"**Sources:** {'; '.join(f.ddi['sources'])}")
    elif f.kind == "drug-drug-gene":
        lines.append("**Evidence:** no curated interaction entry; inferred from the enzyme inhibitor/inducer "
                     "classification (lower confidence).")
    if f.source:
        lines.append(f"**Guideline:** [{f.source[0]}]({f.source[1]})")
    lines.append(f"_Advisory only. Knowledge base {kb['version']}._")
    return "\n\n".join(lines)


def make_card(f, draft, draft_id, active, patient, kb):
    sug = _suggestions(f, draft, draft_id, active, patient, kb)
    key = json.dumps([patient.id, draft, sorted(f.pair), f.gene, f.tier, kb["version"]])
    return {
        "uuid": str(uuid.uuid5(uuid.NAMESPACE_URL, hashlib.sha256(key.encode()).hexdigest())),
        "summary": summary_line(f),
        "indicator": f.tier,
        "detail": detail_text(f, kb),
        "source": {"label": f"ClawBio {SKILL_NAME} (KB {kb['version']})"},
        "suggestions": sug,
        "overrideReasons": kb["override_reasons"],
        "selectionBehavior": "at-most-one",
    }


def evaluate(patient, draft_name, draft_id="draft", kb=None):
    """Main entry: {'draft', 'findings', 'cards', 'unrecognized'}; draft is None when it can't be read."""
    kb = kb or load_kb()
    unrecognized = []
    draft = normalize(draft_name, kb)
    active = []
    for m in patient.active_meds:
        c = normalize(m, kb)
        if c is None:
            unrecognized.append(m)
        elif c not in active:
            active.append(c)
    if draft is None:
        return {"draft": None, "findings": [], "cards": [], "unrecognized": [draft_name] + unrecognized}
    findings = evaluate_core(draft, active, patient, kb)
    cards = [make_card(f, draft, draft_id, active, patient, kb) for f in findings]
    return {"draft": draft, "findings": findings, "cards": cards, "unrecognized": unrecognized}


def verdict(result) -> str:
    if result["draft"] is None:
        return "UNKNOWN DRUG"
    if not result["findings"]:
        return "NO FLAG FOUND"
    return f"FLAGGED ({result['findings'][0].tier.upper()})"


# ---------------------------------------------------------------- outputs

def _cell(text) -> str:
    return str(text).replace("|", "\\|").replace("\n", " ")


def render_report(patient, prescribed, result, kb) -> str:
    gene_lines = []
    for key in sorted(patient.pgx):
        entry = patient.pgx[key] or {}
        shown = entry.get("phenotype") or entry.get("diplotype") or entry.get("result") or "unreadable"
        if entry.get("structured", True) is False:
            shown = "unreadable (not structured)"
        gene_lines.append(f"{key} {shown}")
    lines = [
        "# Pharmacogenomic prescription check",
        "",
        f"- **Patient**: {patient.id or 'no id'}",
        f"- **Prescribed**: {prescribed}",
        f"- **Current medicines**: {', '.join(patient.active_meds) or 'none'}",
        f"- **Genotype results on file**: {', '.join(gene_lines) or 'none'}",
        f"- **Indications**: {', '.join(sorted(patient.indications)) or 'none'}",
        "",
        f"## Verdict: {verdict(result)}",
        "",
    ]
    if result["draft"] is None:
        lines.append(f"`{prescribed}` is not in the knowledge base, so it was not checked. This is not a clean result.")
    elif not result["findings"]:
        lines.append(f"No drug-gene or drug-drug-gene flag for {result['draft']} in this knowledge base. "
                     "This is not proof of safety.")
    for card, f in zip(result["cards"], result["findings"]):
        lines += [f"### {f.tier.upper()}: {card['summary']}", "", f"Type: {f.kind}", "", card["detail"], ""]
        if card["suggestions"]:
            lines.append("Suggestions:")
            lines += [f"- {s['label']}" for s in card["suggestions"]]
            lines.append("")
    if result["unrecognized"]:
        lines += ["## Not checked", "", "Names not in the knowledge base:", ""]
        lines += [f"- {_cell(n)}" for n in result["unrecognized"]]
        lines.append("")
    lines += [
        "## Data used",
        "",
        f"- Knowledge base {kb['version']} (checked {KB_CHECKED}): {len(kb['drugs'])} drugs, "
        f"{len(kb['roles'])} drug-gene roles, {len(kb['allele_rules'])} HLA allele rules, "
        f"{len(kb['ddi'])} curated drug-drug entries",
        "- Recommendations: CPIC guidelines (cpicpgx.org); inhibitor and inducer strengths: FDA table of CYP "
        "inhibitors and inducers",
        "",
        "---",
        "",
        f"*{DISCLAIMER}*",
        "",
    ]
    return "\n".join(lines)


def write_outputs(output_dir: Path, *, patient, patient_path: Path, prescribed: str, result, kb,
                  command_args: list) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "report.md").write_text(render_report(patient, prescribed, result, kb), encoding="utf-8")
    (output_dir / "cards.json").write_text(json.dumps({"cards": result["cards"]}, indent=2) + "\n",
                                           encoding="utf-8")
    write_result_json(
        output_dir,
        skill=SKILL_NAME,
        version=VERSION,
        summary={
            "verdict": verdict(result),
            "prescribed": result["draft"],
            "n_findings": len(result["findings"]),
            "top_tier": result["findings"][0].tier if result["findings"] else None,
            "unrecognized": result["unrecognized"],
        },
        data={"findings": [asdict(f) for f in result["findings"]]},
        input_checksum=hashlib.sha256(Path(patient_path).read_bytes()).hexdigest(),
        datasets=[Dataset("https://cpicpgx.org", "cpic-guidelines", KB_CHECKED),
                  Dataset("https://www.fda.gov", "fda-cyp-inhibitor-inducer-table", KB_CHECKED)],
    )
    write_portable_commands_sh(
        output_dir,
        ReproCommand(Path("skills") / SKILL_DIR.name / Path(__file__).name, command_args,
                     comment="Re-run the pharmacogenomic prescription check"),
        repo_root=REPO_ROOT,
    )
    write_environment_yml(output_dir, "clawbio-pgx-prescription-checker", pip_deps=[])
    write_checksums([output_dir / n for n in ("report.md", "result.json", "cards.json")], output_dir,
                    anchor=output_dir)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Check a new prescription against the patient's "
                                                 "pharmacogenomic results and current medicines.")
    parser.add_argument("--input", "--patient", dest="patient", type=Path,
                        help="Patient JSON (current_medications, pgx, conditions or indications)")
    parser.add_argument("--prescribe", default="", help="Drug the doctor intends to prescribe")
    parser.add_argument("--demo", action="store_true", help="Synthetic post-PCI patient on omeprazole, clopidogrel")
    parser.add_argument("--output", type=Path, required=True, help="Output folder")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    prescribe = args.prescribe.strip()
    kb = load_kb()
    try:
        if args.demo:
            patient_path = DEMO_PATIENT
            prescribe = prescribe or DEMO_PRESCRIPTION
        elif args.patient is None:
            raise ValueError("give --input (or --patient) with a patient JSON file, or --demo")
        else:
            patient_path = args.patient
        if not prescribe:
            raise ValueError("give --prescribe with the drug to check")
        patient = load_patient(patient_path, kb)
    except (OSError, ValueError) as exc:
        print(f"{SKILL_NAME}: {exc}", file=sys.stderr)
        return 2

    result = evaluate(patient, prescribe, kb=kb)
    command_args: list = ["--demo"] if args.demo else ["--input", ReproPath(patient_path)]
    if args.prescribe:
        command_args += ["--prescribe", args.prescribe]
    command_args += ["--output", ReproPath(args.output, anchor="output_dir")]
    write_outputs(args.output, patient=patient, patient_path=patient_path, prescribed=prescribe, result=result,
                  kb=kb, command_args=command_args)

    print(f"Verdict: {verdict(result)} ({len(result['findings'])} findings)")
    for f, card in zip(result["findings"], result["cards"]):
        print(f"  {f.tier:8} {f.kind:14} {card['summary']}")
    print(f"Report: {args.output.name}/report.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
