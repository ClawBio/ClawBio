#!/usr/bin/env python3
"""pgx-prescription-checker: does the patient's genotype change what a new prescription does?

The doctor names a drug. The skill checks it against the patient's stored
pharmacogenomic results (CYP2C19, CYP2D6, HLA-B alleles) and current medicines:

- drug-gene: the drug needs an enzyme the patient lacks (clopidogrel in a CYP2C19
  poor metabolizer) or carries an allele that makes it dangerous (abacavir with
  HLA-B*57:01).
- drug-drug-gene: another medicine is a strong inhibitor or inducer of the
  enzyme (FDA table), so the patient behaves like a different phenotype
  (phenoconversion), for example paroxetine with codeine.
- drug-drug: every pair is looked up in DDInter, and the DDInter grade and
  record IDs are shown as they are.

Every fact comes from a named source: CPIC recommendations (api.cpicpgx.org),
the FDA table of CYP inhibitors and inducers, FDA labels, and DDInter. The
skill writes no interaction text of its own.

Adapted from the ClawBio Doha hackathon team's PGx-DDI CDS prototype. The
engine is deterministic, standard library only, and returns CDS Hooks cards.

Usage:
    python pgx_prescription_checker.py --input patient.json --prescribe clopidogrel --output out/
    python pgx_prescription_checker.py --demo --output out/
"""

from __future__ import annotations

import argparse
import codecs
import copy
import csv
import hashlib
import json
import os
import re
import sys
import urllib.request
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
VERSION = "0.2.0"
KB_VERSION = "pgx-kb-0.2.0"
KB_CHECKED = "2026-12-06"  # date every entry below was checked against its source
DEMO_PATIENT = SKILL_DIR / "demo_patient.json"
DEMO_PRESCRIPTION = "clopidogrel"

# DDInter (https://ddinter.scbdd.com/), CC BY-NC-SA 4.0.
DDINTER_URL = "https://ddinter.scbdd.com/"
DDINTER_CODES = "A B C D G H J L M N P R S V".split()
DDINTER_FILE_URL = "https://ddinter.scbdd.com/static/media/download/ddinter_downloads_code_{}.csv"
DDINTER_CACHE = Path(os.environ.get("CLAWBIO_DDINTER_DIR") or Path.home() / ".cache" / "clawbio" / "ddinter")
DDINTER_SUBSET = SKILL_DIR / "data" / "ddinter_pgx_subset.csv"
DDINTER_CAPTURED = "2026-12-05"  # date the bundled subset was cut from the DDInter download
DDINTER_COLUMNS = ("DDInterID_A", "Drug_A", "DDInterID_B", "Drug_B", "Level")
DDINTER_LEVELS = ("Major", "Moderate", "Minor", "Unknown")  # most to least severe
# How a DDInter grade becomes a CDS Hooks indicator. This mapping is the skill's choice; the grade itself is
# DDInter's. Unknown means DDInter lists the pair without a grade.
LEVEL_TO_TIER = {"Major": "warning", "Moderate": "info", "Minor": "none", "Unknown": "info"}

CPIC = {
    "clopidogrel|CYP2C19": ("CPIC clopidogrel and CYP2C19 (Lee et al. 2022)",
                            "https://cpicpgx.org/guidelines/guideline-for-clopidogrel-and-cyp2c19/"),
    "codeine|CYP2D6": ("CPIC opioids and CYP2D6 (Crews et al. 2021)",
                       "https://cpicpgx.org/guidelines/guideline-for-codeine-and-cyp2d6/"),
    "abacavir|HLA-B*57:01": ("CPIC abacavir and HLA-B (Martin et al. 2014); FDA Ziagen label, boxed warning",
                             "https://cpicpgx.org/guidelines/guideline-for-abacavir-and-hla-b/"),
    "carbamazepine|HLA-B*15:02": ("CPIC carbamazepine and HLA-B/HLA-A (Phillips et al. 2018); FDA Tegretol label, "
                                  "boxed warning",
                                  "https://cpicpgx.org/guidelines/guideline-for-carbamazepine-and-hla-b/"),
}
PLAVIX_LABEL = "FDA Plavix (clopidogrel) label, section 7"

# ---------------------------------------------------------------- knowledge base
# Ordered from highest to lowest enzyme function.
PHENOTYPES = ["UM", "RM", "NM", "IM", "PM"]
PHENOTYPE_WORDS = {
    "ultrarapid metabolizer": "UM", "rapid metabolizer": "RM", "normal metabolizer": "NM",
    "extensive metabolizer": "NM", "intermediate metabolizer": "IM", "poor metabolizer": "PM",
}

DRUGS = {
    # rxcui checked against RxNav; ddinter is the name in the DDInter download when it differs.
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
    "rifampin": {"rxcui": "9384", "aliases": ["rifampicin", "rifadin"], "ddinter": "rifampicin"},
    "tacrolimus": {"rxcui": "42316", "aliases": ["prograf"]},
    "abacavir": {"rxcui": "190521", "aliases": ["ziagen"]},
    "carbamazepine": {"rxcui": "2002", "aliases": ["tegretol"]},
}

# How a gene product acts on a drug.
#   activation: the enzyme turns a prodrug into its active form; inactivation: it clears the drug.
#   concern: which change in active drug matters. actionable: a genotype changes the recommendation.
#   direct: CDS tier for the drug alone at each effective phenotype (the skill's mapping of CPIC's advice).
#   advice: CPIC recommendation text, word for word from api.cpicpgx.org, as
#   (population tag, population, CPIC classification, text). A tag of None applies to everyone.
#   indication: when set, lines tagged with it are shown alone if the patient has it, and direct_other is
#   used for the tier when the patient does not.
ROLES = {
    "clopidogrel|CYP2C19": {
        "role": "activation", "concern": ["decreased"], "actionable": True, "indication": "ACS_PCI",
        "direct": {"PM": "critical", "IM": "warning"},
        "direct_other": {"PM": "critical", "IM": "info"},
        "advice": {
            "PM": [
                ("ACS_PCI", "ACS or PCI", "Strong",
                 "Avoid clopidogrel if possible. Use prasugrel or ticagrelor at standard dose if no contraindication."),
                ("other", "other cardiovascular indications", "Moderate",
                 "Avoid clopidogrel if possible. Use prasugrel or ticagrelor at standard dose if no contraindication."),
                ("other", "neurovascular indications", "Moderate",
                 "Avoid clopidogrel if possible. Consider an alternative P2Y12 inhibitor at standard dose if "
                 "clinically indicated and no contraindication."),
            ],
            "IM": [
                ("ACS_PCI", "ACS or PCI", "Strong",
                 "Avoid standard dose (75 mg) clopidogrel if possible. Use prasugrel or ticagrelor at standard dose "
                 "if no contraindication."),
                ("other", "other cardiovascular indications", "No Recommendation", "No recommendation"),
                ("other", "neurovascular indications", "Moderate",
                 "Consider an alternative P2Y12 inhibitor at standard dose if clinically indicated and no "
                 "contraindication."),
            ],
        },
    },
    "codeine|CYP2D6": {
        "role": "activation", "concern": ["decreased", "increased"], "actionable": True,
        "direct": {"PM": "critical", "UM": "critical", "IM": "info"},
        "advice": {
            "PM": [(None, "", "Strong", "Avoid codeine use because of possibility of diminished analgesia. If "
                                        "opioid use is warranted, consider a non-tramadol opioid.")],
            "UM": [(None, "", "Strong", "Avoid codeine use because of potential for serious toxicity. If opioid "
                                        "use is warranted, consider a non-tramadol opioid.")],
            "IM": [(None, "", "Moderate", "Use codeine label recommended age- or weight-specific dosing. If no "
                                          "response and opioid use is warranted, consider a non-tramadol opioid.")],
        },
    },
    "tacrolimus|CYP3A": {
        "role": "inactivation", "concern": ["decreased", "increased"], "actionable": False,
        "direct": {}, "advice": {},
        "guideline": "CPIC's tacrolimus guideline is for CYP3A5 genotype; this skill gives no genotype advice "
                     "for tacrolimus.",
    },
}

# Inhibitors and inducers, copied from the FDA table (checked 2026-12-06). Only the genes in ROLES are kept.
# Esomeprazole and pantoprazole are not in the FDA table, so they are not listed.
MODULATORS = {
    "omeprazole": [{"gene": "CYP2C19", "effect": "inhibits", "strength": "weak"}],
    "paroxetine": [{"gene": "CYP2D6", "effect": "inhibits", "strength": "strong"}],
    "fluoxetine": [{"gene": "CYP2D6", "effect": "inhibits", "strength": "strong"},
                   {"gene": "CYP2C19", "effect": "inhibits", "strength": "strong"}],
    "bupropion": [{"gene": "CYP2D6", "effect": "inhibits", "strength": "strong"}],
    "fluvoxamine": [{"gene": "CYP2C19", "effect": "inhibits", "strength": "strong"},
                    {"gene": "CYP2D6", "effect": "inhibits", "strength": "weak"}],
    "sertraline": [{"gene": "CYP2D6", "effect": "inhibits", "strength": "weak"}],
    "rifampin": [{"gene": "CYP3A", "effect": "induces", "strength": "strong"},
                 {"gene": "CYP2C19", "effect": "induces", "strength": "strong"}],
}
FDA_CYP_TABLE = ("FDA Drug Development and Drug Interactions: Table of Substrates, Inhibitors and Inducers",
                 "https://www.fda.gov/drugs/drug-interactions-labeling/"
                 "healthcare-professionals-fdas-examples-drugs-interact-cyp-enzymes-and-transporter-systems")
PHENOCONVERSION_RULE = ("Phenoconversion here is this skill's rule of thumb, not a guideline rule: a strong "
                        "inhibitor in the FDA table makes the patient a functional poor metabolizer, a moderate one "
                        "moves the phenotype one step, and weak ones are not counted.")

# Alleles whose presence makes a drug dangerous (HLA hypersensitivity). Text from CPIC and the FDA labels.
ALLELE_RULES = {
    "abacavir": {
        "allele": "HLA-B*57:01", "positive": "critical", "untested": "warning",
        "why_positive": "CPIC (Strong): Abacavir is not recommended.",
        "why_untested": "FDA Ziagen label, boxed warning: screen all patients for the HLA-B*5701 allele before "
                        "starting or restarting abacavir, unless a previous HLA-B*5701 result is documented.",
    },
    "carbamazepine": {
        "allele": "HLA-B*15:02", "positive": "critical", "untested": "info",
        "why_positive": "CPIC (Strong): If patient is carbamazepine-naive, do not use carbamazepine. FDA Tegretol "
                        "label: patients testing positive should not be treated unless the benefit clearly "
                        "outweighs the risk.",
        "why_untested": "FDA Tegretol label, boxed warning: patients with ancestry in genetically at-risk "
                        "populations should be screened for HLA-B*1502 before starting carbamazepine.",
    },
}

# Swaps offered for a drug-drug pair, each backed by a label statement: (drug to replace, partner) -> options.
ALT_PAIR = {
    "omeprazole|clopidogrel": [{"drug": "pantoprazole", "note": f"{PLAVIX_LABEL}: pantoprazole had less effect on "
                                                                "clopidogrel's antiplatelet activity than omeprazole"}],
    "esomeprazole|clopidogrel": [{"drug": "pantoprazole", "note": f"{PLAVIX_LABEL}: pantoprazole had less effect on "
                                                                  "clopidogrel's antiplatelet activity than "
                                                                  "esomeprazole"}],
}
# Swaps for an enzyme inhibitor: offered only when the FDA table rates the alternative weaker for that gene.
ALT_MODULATOR = {
    "paroxetine": [{"drug": "sertraline", "note": "a weak CYP2D6 inhibitor in the FDA table; psychiatric "
                                                  "suitability is the prescriber's decision"}],
    "fluoxetine": [{"drug": "sertraline", "note": "a weak CYP2D6 inhibitor in the FDA table and not listed for "
                                                  "CYP2C19; psychiatric suitability is the prescriber's decision"}],
}
# Alternatives named in the CPIC recommendation text.
ALT_SUBSTRATE = {
    "clopidogrel|CYP2C19": [
        {"drug": "prasugrel", "requires_indication": "ACS_PCI", "note": "CPIC: if no contraindication"},
        {"drug": "ticagrelor", "requires_indication": "ACS_PCI", "note": "CPIC: if no contraindication"},
    ],
    "codeine|CYP2D6": [
        {"drug": "morphine", "requires_indication": None,
         "note": "a non-tramadol opioid, as CPIC advises if opioid use is warranted"},
    ],
}

# Used only when a lab reports a diplotype without a phenotype. Checked against CPIC's diplotype table
# (api.cpicpgx.org) on 2026-12-06.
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
KIND_ORDER = {"drug-allele": 0, "drug-gene": 1, "drug-drug-gene": 2, "drug-drug": 3}
SUMMARY_LIMIT = 140  # CDS Hooks card summary limit


def load_kb() -> dict:
    """A fresh copy of the knowledge base, so tests can change it safely."""
    return copy.deepcopy({
        "version": KB_VERSION, "drugs": DRUGS, "roles": ROLES, "modulators": MODULATORS,
        "allele_rules": ALLELE_RULES, "alt_pair": ALT_PAIR, "alt_modulator": ALT_MODULATOR,
        "alt_substrate": ALT_SUBSTRATE,
        "diplotype_phenotype": DIPLOTYPE_PHENOTYPE, "condition_keywords": CONDITION_KEYWORDS,
        "override_reasons": OVERRIDE_REASONS,
    })


# ---------------------------------------------------------------- DDInter

@dataclass(frozen=True)
class Record:
    level: str
    ids: tuple


def _id_key(ddinter_id):
    digits = re.search(r"\d+", ddinter_id)
    return (int(digits.group()) if digits else 0, ddinter_id)


class DDInter:
    """DDInter pairs keyed by the two lowercase drug names in sorted order."""

    def __init__(self, pairs: dict, files: list):
        self.pairs = pairs
        self.files = files
        self.names = {name for pair in pairs for name in pair}

    @classmethod
    def load(cls, paths) -> "DDInter":
        pairs, files = {}, []
        for path in map(Path, paths):
            with path.open(newline="", encoding="utf-8-sig") as handle:
                reader = csv.DictReader(handle)
                missing = [c for c in DDINTER_COLUMNS if c not in (reader.fieldnames or [])]
                if missing:
                    raise ValueError(f"{path.name} is not a DDInter download file (missing {', '.join(missing)})")
                for row in reader:
                    a, b = row["Drug_A"].strip().lower(), row["Drug_B"].strip().lower()
                    if not a or not b or a == b:
                        continue
                    level = row["Level"].strip().capitalize()
                    level = level if level in DDINTER_LEVELS else "Unknown"
                    ids = tuple(sorted((row["DDInterID_A"].strip(), row["DDInterID_B"].strip()), key=_id_key))
                    key = (a, b) if a <= b else (b, a)
                    old = pairs.get(key)
                    if old is None or DDINTER_LEVELS.index(level) < DDINTER_LEVELS.index(old.level):
                        pairs[key] = Record(level, ids)
            files.append(path.name)
        return cls(pairs, files)

    def get(self, a, b):
        a, b = a.lower(), b.lower()
        return self.pairs.get((a, b) if a <= b else (b, a))


_SUBSET = None


def demo_ddinter() -> DDInter:
    """The bundled DDInter rows between the knowledge-base drugs (and the demo patient's medicines)."""
    global _SUBSET
    if _SUBSET is None:
        _SUBSET = DDInter.load([DDINTER_SUBSET])
    return _SUBSET


def fetch_ddinter(folder: Path, opener=urllib.request.urlopen) -> list:
    """Download any of the 14 DDInter files missing from folder; return all 14 paths."""
    folder.mkdir(parents=True, exist_ok=True)
    files = []
    for code in DDINTER_CODES:
        dest = folder / f"code_{code}.csv"
        if not dest.exists():
            print(f"Downloading DDInter code_{code}.csv", file=sys.stderr)
            request = urllib.request.Request(DDINTER_FILE_URL.format(code),
                                             headers={"User-Agent": f"clawbio-{SKILL_NAME}"})
            with opener(request, timeout=120) as response:
                body = response.read()
            if not body.removeprefix(codecs.BOM_UTF8).startswith(b"DDInterID_A"):
                raise ValueError(f"DDInter code_{code}.csv did not download as the expected CSV")
            part = dest.with_suffix(".part")
            part.write_bytes(body)
            part.replace(dest)
        files.append(dest)
    return files


def ddinter_files(folder: Path) -> list:
    if not folder.is_dir():
        raise ValueError(f"--ddinter-dir {folder.name} is not a folder")
    files = sorted(folder.glob("code_*.csv")) or sorted(folder.glob("*.csv"))
    if not files:
        raise ValueError(f"no .csv files in {folder.name}")
    return files


def ddinter_name(drug, kb):
    """The name DDInter uses for a drug (knowledge-base drugs can differ, e.g. rifampin/rifampicin)."""
    return kb["drugs"].get(drug, {}).get("ddinter", drug)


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


def normalize(name, kb, ddi=None):
    """Map a free-text drug name or brand ("Plavix 75 mg") to a knowledge-base name.

    A name outside the knowledge base is kept if DDInter knows it (lowercase DDInter name), so it is still
    checked drug-drug. Otherwise None.
    """
    if not name:
        return None
    names = _index(kb)
    s = str(name).lower().strip()
    if s in names:
        return names[s]
    for tok in re.split(r"[\s,/\-()]+", s):
        if tok in names:
            return names[tok]
    if ddi is not None:
        words = re.sub(r"\(.*?\)", " ", s)
        words = re.split(r"\d", words)[0].strip()  # drop the dose and anything after it
        if words in ddi.names:
            return words
        for tok in re.split(r"[\s,/\-]+", words):
            if tok in ddi.names:
                return tok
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
    """Phenoconversion rule of thumb (PHENOCONVERSION_RULE): strong inhibitor -> PM; moderate inhibitor or
    a moderate or strong inducer -> one step; weak modulators are not counted."""
    eff, forced, notes = _effective(baseline, mods)
    weak = sorted({m["drug"] for m in mods if m["strength"] == "weak"})
    if weak:
        notes.append(f"{', '.join(weak)}: weak {mods[0]['gene']} modulator in the FDA table, not counted")
    if notes:
        notes.append(PHENOCONVERSION_RULE)
    return eff, forced, notes


def _effective(baseline, mods):
    inh = [m for m in mods if m["effect"] == "inhibits" and STRENGTH[m["strength"]] >= 2]
    ind = [m for m in mods if m["effect"] == "induces" and STRENGTH[m["strength"]] >= 2]
    strong = [m["drug"] for m in inh if m["strength"] == "strong"]
    if strong:
        return "PM", True, [f"{', '.join(strong)} is a strong inhibitor in the FDA table, so the patient is "
                            "treated as a functional poor metabolizer whatever the genotype"]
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


def _record(a, b, kb, ddi):
    record = ddi.get(ddinter_name(a, kb), ddinter_name(b, kb))
    return {"level": record.level, "ids": list(record.ids)} if record else None


def cpic_advice(role, phenotype, indications):
    """CPIC text for a phenotype, narrowed to the patient's indication when the role depends on one."""
    lines = role["advice"].get(phenotype, [])
    need = role.get("indication")
    if need and need in indications:
        lines = [x for x in lines if x[0] == need]
    if not lines:
        return None
    return " ".join(f"CPIC ({cls}{', ' + pop if pop else ''}): {text}" for _, pop, cls, text in lines)


def direct_tier(role, phenotype, indications):
    need = role.get("indication")
    table = role["direct"] if not need or need in indications else role.get("direct_other", role["direct"])
    return table.get(phenotype, "none")


def _pair_findings(a, b, patient, kb, ddi, all_meds):
    record = _record(a, b, kb, ddi)
    candidates, seen = [], set()
    for s, m in ((a, b), (b, a)):
        for mod in kb["modulators"].get(m, []):
            g = mod["gene"]
            if STRENGTH[mod["strength"]] >= 2 and f"{s}|{g}" in kb["roles"] and (s, m, g) not in seen:
                seen.add((s, m, g))
                candidates.append((s, m, g, mod))

    if not candidates:
        if not record or LEVEL_TO_TIER[record["level"]] == "none":
            return []
        return [Finding(kind="drug-drug", pair=(a, b), ddi=record, tier=LEVEL_TO_TIER[record["level"]])]

    out = []
    for s, m, g, mod in candidates:
        role = kb["roles"][f"{s}|{g}"]
        f = Finding(kind="drug-drug-gene", pair=(a, b), substrate=s, modulator=m, gene=g, role=role["role"],
                    effect=mod["effect"], strength=mod["strength"], ddi=record, inferred=record is None,
                    actionable=role["actionable"], source=_source(s, g))
        ddi_tier = LEVEL_TO_TIER[record["level"]] if record else "info"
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
                    geno_tier = direct_tier(role, eff, patient.indications)
                    f.advice = cpic_advice(role, eff, patient.indications)
        else:
            f.state = "not_applicable"
            f.notes.append(role.get("guideline", ""))
        if f.direction is None:
            f.direction = _modulation_direction(role["role"], mod["effect"])
        tier = max(ddi_tier, geno_tier, key=TIER.get)
        if f.inferred and TIER[tier] > TIER["warning"]:
            tier = "warning"
            f.notes.append("Alert capped at warning because DDInter has no record for this pair")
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
        tier = direct_tier(role, eff, patient.indications) if direction in role["concern"] else "none"
        if tier == "none":
            continue
        out.append(Finding(kind="drug-gene", pair=(draft,), substrate=draft, gene=gene, role=role["role"],
                           actionable=True, state=state, baseline=baseline, effective=eff, forced=forced,
                           direction=direction, tier=tier, notes=notes, advice=cpic_advice(role, eff, patient.indications),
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


def evaluate_core(draft, active, patient, kb, ddi):
    """All findings for one drug against the other medicines and the patient's genotype."""
    all_meds = list(active) + [draft]
    findings = []
    for other in active:
        if other != draft:
            findings += _pair_findings(draft, other, patient, kb, ddi, all_meds)
    best = {}
    for f in findings:  # keep the highest tier per (pair, gene, substrate)
        k = (tuple(sorted(f.pair)), f.gene, f.substrate)
        if k not in best or TIER[f.tier] > TIER[best[k].tier]:
            best[k] = f
    covered = {(f.substrate, f.gene) for f in best.values() if f.substrate == draft and TIER[f.tier] >= 2}
    direct = [f for f in _direct_findings(draft, active, patient, kb) if (f.substrate, f.gene) not in covered]
    return sorted(list(best.values()) + direct, key=lambda f: (-TIER[f.tier], KIND_ORDER[f.kind], f.pair))


# ---------------------------------------------------------------- suggestions

def _alt_is_safe(alt, replaced, draft, active, patient, kb, ddi):
    """Offer an alternative only if it raises no warning-level finding with the rest of the regimen."""
    regimen = [d for d in active if d != replaced]
    if draft != replaced:
        regimen.append(draft)
    return not [f for f in evaluate_core(alt, regimen, patient, kb, ddi) if TIER[f.tier] >= TIER["warning"]]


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


def _strength(drug, gene, kb):
    return max([STRENGTH[m["strength"]] for m in kb["modulators"].get(drug, []) if m["gene"] == gene] or [0])


def _offer(sug, alt, replaced, draft, draft_id, active, patient, kb, ddi):
    if not _alt_is_safe(alt["drug"], replaced, draft, active, patient, kb, ddi):
        return
    if replaced == draft:
        sug.append(_draft_swap(draft_id, patient.id, alt["drug"], kb, alt["note"]))
    else:
        sug.append({"label": f"Review {replaced}: consider {alt['drug']} ({alt['note']})", "actions": []})


def _suggestions(f, draft, draft_id, active, patient, kb, ddi):
    sug = []
    if f.kind == "drug-allele":
        return sug
    if f.kind == "drug-drug":
        if TIER[f.tier] >= TIER["warning"]:
            a, b = f.pair
            for replaced, partner in ((a, b), (b, a)):
                for alt in kb["alt_pair"].get(f"{replaced}|{partner}", []):
                    _offer(sug, alt, replaced, draft, draft_id, active, patient, kb, ddi)
        return sug
    if f.modulator:
        for alt in kb["alt_modulator"].get(f.modulator, []):
            if _strength(alt["drug"], f.gene, kb) < _strength(f.modulator, f.gene, kb):
                _offer(sug, alt, f.modulator, draft, draft_id, active, patient, kb, ddi)

    role = kb["roles"][f"{f.substrate}|{f.gene}"]
    if f.actionable and f.direction in role["concern"] and TIER[f.tier] >= TIER["warning"]:
        for alt in kb["alt_substrate"].get(f"{f.substrate}|{f.gene}", []):
            need = alt.get("requires_indication")
            if need and need not in patient.indications:
                continue
            _offer(sug, alt, f.substrate, draft, draft_id, active, patient, kb, ddi)

    if f.actionable and f.state in ("unknown", "unusable") and not f.forced:
        sug.append({"label": f"Consider {f.gene} genotyping to refine this alert", "actions": []})
    return sug


# ---------------------------------------------------------------- cards

def _cap(s):
    return s[:1].upper() + s[1:]


def _ddinter_text(record):
    return f"DDInter {record['level']} ({' + '.join(record['ids'])})"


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
        grade = "listed without a grade" if f.ddi["level"] == "Unknown" else f"graded {f.ddi['level']}"
        s = f"{a} + {b}: DDInter interaction, {grade}"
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
        what = "activates" if f.role == "activation" else "clears"
        lines.append(f"**Mechanism:** {f.modulator} is a {f.strength} {f.gene} "
                     f"{'inhibitor' if f.effect == 'inhibits' else 'inducer'} in the FDA table, and the "
                     f"{f.gene} enzyme {what} {f.substrate}. Expected effect: {f.direction} "
                     f"{'active drug' if f.role == 'activation' else 'drug exposure'}.")
    elif f.gene:
        what = "activates" if f.role == "activation" else "clears"
        lines.append(f"**Mechanism:** the {f.gene} enzyme {what} {f.substrate}. Expected effect: {f.direction} "
                     f"{'active drug' if f.role == 'activation' else 'drug exposure'}.")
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
        lines.append(f"**Drug-drug:** [{_ddinter_text(f.ddi)}]({DDINTER_URL}). See DDInter for its description "
                     "and management advice.")
    elif f.kind == "drug-drug-gene":
        lines.append("**Drug-drug:** DDInter has no record for this pair; this alert comes from the FDA "
                     "inhibitor/inducer table only.")
    if f.gene and f.modulator:
        lines.append(f"**Inhibitor/inducer strength:** [{FDA_CYP_TABLE[0]}]({FDA_CYP_TABLE[1]})")
    if f.source:
        lines.append(f"**Guideline:** [{f.source[0]}]({f.source[1]})")
    lines.append(f"_Advisory only. Knowledge base {kb['version']}._")
    return "\n\n".join(lines)


def make_card(f, draft, draft_id, active, patient, kb, ddi):
    sug = _suggestions(f, draft, draft_id, active, patient, kb, ddi)
    key = json.dumps([patient.id, draft, sorted(f.pair), f.gene, f.tier, kb["version"]])
    return {
        "uuid": str(uuid.uuid5(uuid.NAMESPACE_URL, hashlib.sha256(key.encode()).hexdigest())),
        "summary": summary_line(f),
        "indicator": f.tier,
        "detail": detail_text(f, kb),
        "source": {"label": f"ClawBio {SKILL_NAME} (KB {kb['version']}, DDInter)", "url": DDINTER_URL},
        "suggestions": sug,
        "overrideReasons": kb["override_reasons"],
        "selectionBehavior": "at-most-one",
    }


def evaluate(patient, draft_name, draft_id="draft", kb=None, ddi=None):
    """Main entry: {'draft', 'findings', 'cards', 'unrecognized', 'no_record'}; draft is None when unread.

    ddi defaults to the bundled DDInter subset.
    """
    kb = kb or load_kb()
    ddi = ddi or demo_ddinter()
    unrecognized = []
    draft = normalize(draft_name, kb, ddi)
    active = []
    for m in patient.active_meds:
        c = normalize(m, kb, ddi)
        if c is None:
            unrecognized.append(m)
        elif c not in active:
            active.append(c)
    if draft is None:
        return {"draft": None, "findings": [], "cards": [], "unrecognized": [draft_name] + unrecognized,
                "no_record": []}
    findings = evaluate_core(draft, active, patient, kb, ddi)
    cards = [make_card(f, draft, draft_id, active, patient, kb, ddi) for f in findings]
    no_record = [m for m in active if m != draft and _record(draft, m, kb, ddi) is None]
    return {"draft": draft, "findings": findings, "cards": cards, "unrecognized": unrecognized,
            "no_record": no_record}


def verdict(result) -> str:
    if result["draft"] is None:
        return "UNKNOWN DRUG"
    if not result["findings"]:
        return "NO FLAG FOUND"
    return f"FLAGGED ({result['findings'][0].tier.upper()})"


# ---------------------------------------------------------------- outputs

def _cell(text) -> str:
    return str(text).replace("|", "\\|").replace("\n", " ")


def render_report(patient, prescribed, result, kb, ddi, ddinter_label, warnings=()) -> str:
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
    ]
    lines += [f"> **Warning:** {w}" for w in warnings]
    if warnings:
        lines.append("")
    lines += [f"## Verdict: {verdict(result)}", ""]
    if result["draft"] is None:
        lines.append(f"`{prescribed}` is not in the knowledge base or DDInter, so it was not checked. This is not a "
                     "clean result.")
    elif not result["findings"]:
        lines.append(f"No drug-gene, drug-drug-gene or graded DDInter flag for {result['draft']}. This is not proof "
                     "of safety.")
    if result["draft"] is not None and result["draft"] not in kb["drugs"]:
        lines += ["", f"{result['draft']} is not in the pharmacogenomic knowledge base, so only DDInter "
                  "drug-drug pairs were checked."]
    lines.append("")
    for card, f in zip(result["cards"], result["findings"]):
        lines += [f"### {f.tier.upper()}: {card['summary']}", "", f"Type: {f.kind}", "", card["detail"], ""]
        if card["suggestions"]:
            lines.append("Suggestions:")
            lines += [f"- {s['label']}" for s in card["suggestions"]]
            lines.append("")
    if result["no_record"]:
        lines += ["## Pairs with no DDInter record", "",
                  "No record is not the same as no interaction.", ""]
        lines += [f"- {result['draft']} + {_cell(m)}" for m in result["no_record"]]
        lines.append("")
    if result["unrecognized"]:
        lines += ["## Not checked", "", "Names found in neither the knowledge base nor DDInter:", ""]
        lines += [f"- {_cell(n)}" for n in result["unrecognized"]]
        lines.append("")
    lines += [
        "## Data used",
        "",
        f"- Knowledge base {kb['version']} (checked {KB_CHECKED}): {len(kb['drugs'])} drugs, "
        f"{len(kb['roles'])} drug-gene roles, {len(kb['allele_rules'])} HLA allele rules",
        "- Recommendations: CPIC (api.cpicpgx.org), quoted word for word; HLA screening: FDA Ziagen and Tegretol "
        "labels",
        f"- Inhibitor and inducer strengths: [{FDA_CYP_TABLE[0]}]({FDA_CYP_TABLE[1]})",
        f"- Drug-drug grades: {ddinter_label}: {len(ddi.files)} file(s), {len(ddi.pairs):,} drug pairs; "
        f"[DDInter]({DDINTER_URL}), CC BY-NC-SA 4.0. DDInter Major is shown as warning, Moderate and "
        "ungraded as info; Minor is not shown.",
        "",
        "---",
        "",
        f"*{DISCLAIMER}*",
        "",
    ]
    return "\n".join(lines)


def write_outputs(output_dir: Path, *, patient, patient_path: Path, prescribed: str, result, kb, ddi,
                  ddinter_label: str, ddinter_dataset, warnings, command_args: list) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "report.md").write_text(render_report(patient, prescribed, result, kb, ddi, ddinter_label,
                                                        warnings), encoding="utf-8")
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
            "no_ddinter_record": result["no_record"],
            "warnings": list(warnings),
        },
        data={"findings": [asdict(f) for f in result["findings"]]},
        input_checksum=hashlib.sha256(Path(patient_path).read_bytes()).hexdigest(),
        datasets=[Dataset("https://cpicpgx.org", "cpic-guidelines", KB_CHECKED),
                  Dataset("https://www.fda.gov", "fda-cyp-inhibitor-inducer-table", KB_CHECKED),
                  ddinter_dataset],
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
    parser.add_argument("--ddinter-dir", type=Path, help="Folder with the DDInter download (code_*.csv)")
    parser.add_argument("--no-fetch", action="store_true",
                        help="Do not download DDInter; use --ddinter-dir as is, or the bundled subset")
    parser.add_argument("--demo", action="store_true",
                        help="Synthetic post-PCI patient on omeprazole, clopidogrel, bundled DDInter subset")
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
        ddinter_dir = args.ddinter_dir
        if ddinter_dir is None and not args.demo and not args.no_fetch:
            ddinter_dir = DDINTER_CACHE
        if ddinter_dir is not None and not args.no_fetch:
            fetch_ddinter(ddinter_dir)
        if ddinter_dir is not None:
            ddi = DDInter.load(ddinter_files(ddinter_dir))
            ddinter_label = "DDInter download"
            dataset = Dataset("https://ddinter.scbdd.com", "ddinter-download", "local copy")
        else:
            ddi = demo_ddinter()
            ddinter_label = f"DDInter subset bundled with the skill (captured {DDINTER_CAPTURED})"
            dataset = Dataset("https://ddinter.scbdd.com", "ddinter-download (pgx subset)", DDINTER_CAPTURED)
    except (OSError, ValueError) as exc:
        print(f"{SKILL_NAME}: {exc}", file=sys.stderr)
        if isinstance(exc, OSError) and not args.no_fetch:
            print("Could not download DDInter. Pass --ddinter-dir with a local copy, or --no-fetch to use the "
                  "bundled subset.", file=sys.stderr)
        return 2

    result = evaluate(patient, prescribe, kb=kb, ddi=ddi)
    warnings = []
    if ddinter_dir is None and not args.demo:
        warnings.append("Drug-drug pairs were checked against the bundled DDInter subset, which only holds pairs "
                        "between the knowledge-base drugs and atorvastatin (--no-fetch). Drop --no-fetch to "
                        "download the full DDInter tables.")
        print(f"WARNING: {warnings[-1]}", file=sys.stderr)

    command_args: list = ["--demo"] if args.demo else ["--input", ReproPath(patient_path)]
    if args.prescribe:
        command_args += ["--prescribe", args.prescribe]
    if args.ddinter_dir:
        command_args += ["--ddinter-dir", ReproPath(args.ddinter_dir)]
    if args.no_fetch:
        command_args.append("--no-fetch")
    command_args += ["--output", ReproPath(args.output, anchor="output_dir")]
    write_outputs(args.output, patient=patient, patient_path=patient_path, prescribed=prescribe, result=result,
                  kb=kb, ddi=ddi, ddinter_label=ddinter_label, ddinter_dataset=dataset, warnings=warnings,
                  command_args=command_args)

    print(f"Verdict: {verdict(result)} ({len(result['findings'])} findings)")
    for f, card in zip(result["findings"], result["cards"]):
        print(f"  {f.tier:8} {f.kind:14} {card['summary']}")
    print(f"Report: {args.output.name}/report.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
