#!/usr/bin/env python3
"""pgx-prescription-checker: does the patient's genotype change what a new prescription does?

The doctor names a drug. The skill checks it against the patient's genotype,
read from a 23andMe or AncestryDNA file by the pharmgx-reporter skill
(--genotypes) or from a patient JSON, and against CPIC:

- CPIC: for every CPIC level A or B gene of the drug where the patient has a
  phenotype, CPIC's own recommendation text for that phenotype is shown.
- drug-gene rules checked by hand: the drug needs an enzyme the patient lacks
  (clopidogrel in a CYP2C19 poor metabolizer) or an allele makes it dangerous
  (abacavir with HLA-B*57:01). These set the alert level.
- phenoconversion: another medicine is a strong inhibitor or inducer of the
  enzyme (FDA table), so the patient behaves like a different phenotype, for
  example paroxetine with codeine.

Drug-drug interactions are not checked here; that is the prescription-checker
skill's job (ClawBio PR #1087).

Every fact comes from a named source. Drug-gene links and CPIC recommendation
text are read live from CPIC's API (api.cpicpgx.org), with DGIdb (dgidb.org) as a
cross-check; only drug names are sent, never genotypes. The rest comes from the
FDA table of CYP inhibitors and inducers and FDA labels. The skill writes no
advice of its own.

Offline use: if CPIC or DGIdb cannot be reached, the run falls back to the
snapshot bundled in data/ and says so (stdout, report.md and result.json). A drug name the skill cannot read is never guessed: it gets a
short "did you mean" list for the prescriber to confirm. A real drug with no
drug-gene rule in this skill is reported as such, not as safe.

Adapted from the ClawBio Doha hackathon team's PGx-DDI CDS prototype. The
engine is deterministic, standard library only, and returns CDS Hooks cards.

Usage:
    python pgx_prescription_checker.py --genotypes 23andme.txt --prescribe clopidogrel --output out/
    python pgx_prescription_checker.py --input patient.json --prescribe clopidogrel --output out/
    python pgx_prescription_checker.py --demo --output out/
"""

from __future__ import annotations

import argparse
import copy
import difflib
import hashlib
import importlib.util
import json
import re
import sys
import urllib.parse
import urllib.request
import uuid
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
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
PHARMGX = REPO_ROOT / "skills" / "pharmgx-reporter" / "pharmgx_reporter.py"
PHARMGX_SOURCE = "pharmgx-reporter"
DRUG_DRUG_SKILL = "prescription-checker (ClawBio PR #1087)"


# ---------------------------------------------------------------- knowledge base
# Ordered from highest to lowest enzyme function.
PHENOTYPES = ["UM", "RM", "NM", "IM", "PM"]
PHENOTYPE_WORDS = {
    "ultrarapid metabolizer": "UM", "rapid metabolizer": "RM", "normal metabolizer": "NM",
    "extensive metabolizer": "NM", "intermediate metabolizer": "IM", "poor metabolizer": "PM",
}

DRUGS = {
    # rxcui checked against RxNav.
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
#   direct: CDS tier for the drug alone at each effective phenotype (the skill's mapping of CPIC's advice).
#   CPIC recommendation text is not stored here: it is read from CPIC's API at run time (see Evidence).
#   indication and population: when the patient has the indication, only CPIC recommendations for that
#   population are shown; when not, the others are, and direct_other gives the tier.
ROLES = {
    "clopidogrel|CYP2C19": {
        "role": "activation", "concern": ["decreased"], "actionable": True,
        "indication": "ACS_PCI", "population": "CVI ACS PCI",
        "direct": {"PM": "critical", "IM": "warning"},
        "direct_other": {"PM": "critical", "IM": "info"},
    },
    "codeine|CYP2D6": {
        "role": "activation", "concern": ["decreased", "increased"], "actionable": True,
        "direct": {"PM": "critical", "UM": "critical", "IM": "info"},
    },
    "tacrolimus|CYP3A": {
        "role": "inactivation", "concern": ["decreased", "increased"], "actionable": False, "direct": {},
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
    # CPIC's text for a positive result is read from CPIC's API at run time; label text is quoted here.
    "abacavir": {
        "allele": "HLA-B*57:01", "positive": "critical", "untested": "warning", "label_positive": None,
        "why_untested": "FDA Ziagen label, boxed warning: screen all patients for the HLA-B*5701 allele before "
                        "starting or restarting abacavir, unless a previous HLA-B*5701 result is documented.",
    },
    "carbamazepine": {
        "allele": "HLA-B*15:02", "positive": "critical", "untested": "info",
        "label_positive": "FDA Tegretol label: patients testing positive should not be treated unless the benefit "
                          "clearly outweighs the risk.",
        "why_untested": "FDA Tegretol label, boxed warning: patients with ancestry in genetically at-risk "
                        "populations should be screened for HLA-B*1502 before starting carbamazepine.",
    },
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
KIND_ORDER = {"drug-allele": 0, "drug-gene": 1, "drug-drug-gene": 2, "cpic": 3}
SUMMARY_LIMIT = 140  # CDS Hooks card summary limit


def load_kb() -> dict:
    """A fresh copy of the knowledge base, so tests can change it safely."""
    return copy.deepcopy({
        "version": KB_VERSION, "drugs": DRUGS, "roles": ROLES, "modulators": MODULATORS,
        "allele_rules": ALLELE_RULES, "alt_modulator": ALT_MODULATOR,
        "alt_substrate": ALT_SUBSTRATE,
        "diplotype_phenotype": DIPLOTYPE_PHENOTYPE, "condition_keywords": CONDITION_KEYWORDS,
        "override_reasons": OVERRIDE_REASONS,
    })


# ---------------------------------------------------------------- live drug-gene sources (CPIC, DGIdb)
# Drug-gene links are checked at run time against CPIC's API and DGIdb. Only drug names are sent.
# --demo and --no-fetch use the snapshot in data/, which records the date it was taken.

CPIC_API = "https://api.cpicpgx.org/v1"
CPIC_PAIR_FIELDS = ("cpiclevel", "guidelinename", "guidelineurl", "pgxtesting")
CPIC_REC_FIELDS = ("phenotypes", "lookupkey", "classification", "population", "drugrecommendation")
CPIC_WORD = {"UM": "Ultrarapid Metabolizer", "RM": "Rapid Metabolizer", "NM": "Normal Metabolizer",
             "IM": "Intermediate Metabolizer", "PM": "Poor Metabolizer"}
CPIC_GENE = {"CYP3A": "CYP3A5"}  # the tacrolimus role covers CYP3A; CPIC's tacrolimus pair is CYP3A5
CPIC_LEVELS = ("A", "B")  # CPIC levels with prescribing recommendations
DGIDB_URL = "https://dgidb.org/api/graphql"
DGIDB_FIELDS = "nodes { interactions { gene { name } sources { sourceDbName } } }"
LIVE_SNAPSHOT = SKILL_DIR / "data" / "pgx_live_snapshot.json"


def _user_agent():
    return {"User-Agent": f"clawbio-{SKILL_NAME}"}


def _open_json(request, opener):
    with opener(request, timeout=60) as response:
        return json.loads(response.read())


def fetch_cpic(drugs, opener=urllib.request.urlopen) -> dict:
    """CPIC pairs and recommendations per drug: {drug: {"pairs": {gene: {...}}, "recommendations": [...]}}."""
    drugs = sorted(set(drugs))
    out = {d: {"pairs": {}, "recommendations": []} for d in drugs}
    if not drugs:
        return out
    names = urllib.parse.quote("in.(" + ",".join(json.dumps(d) for d in drugs) + ")", safe="(),")
    for view, fields in (("pair_view", ("genesymbol",) + CPIC_PAIR_FIELDS),
                         ("recommendation_view", CPIC_REC_FIELDS)):
        url = f"{CPIC_API}/{view}?drugname={names}&select=drugname,{','.join(fields)}"
        rows = _open_json(urllib.request.Request(url, headers=_user_agent()), opener)
        if not isinstance(rows, list):
            raise ValueError(f"CPIC {view} did not return a list")
        for row in rows:
            entry = out.get(row.get("drugname"))
            if entry is None:
                continue
            if view == "pair_view":
                entry["pairs"][row["genesymbol"]] = {k: row.get(k) for k in CPIC_PAIR_FIELDS}
            else:
                entry["recommendations"].append({k: row.get(k) for k in CPIC_REC_FIELDS})
    for entry in out.values():
        entry["recommendations"].sort(key=lambda r: json.dumps(r, sort_keys=True))
    return out


def fetch_dgidb(drugs, opener=urllib.request.urlopen) -> dict:
    """Genes DGIdb links to each drug, with its source databases: {drug: {gene: [sources]}}.

    Every salt or form DGIdb returns for a name is merged.
    """
    drugs = sorted(set(drugs))
    if not drugs:
        return {}
    parts = [f"d{i}: drugs(names: {json.dumps([d.upper()])}) {{ {DGIDB_FIELDS} }}" for i, d in enumerate(drugs)]
    request = urllib.request.Request(DGIDB_URL, data=json.dumps({"query": "{ " + " ".join(parts) + " }"}).encode(),
                                     headers={"Content-Type": "application/json", **_user_agent()})
    body = _open_json(request, opener)
    if body.get("errors") or not isinstance(body.get("data"), dict):
        raise ValueError("DGIdb did not return the expected data")
    out = {}
    for i, drug in enumerate(drugs):
        genes = {}
        for node in (body["data"].get(f"d{i}") or {}).get("nodes", []):
            for hit in node.get("interactions", []):
                genes.setdefault(hit["gene"]["name"], set()).update(s["sourceDbName"] for s in hit.get("sources", []))
        out[drug] = {g: sorted(s) for g, s in sorted(genes.items())}
    return out


@dataclass
class Evidence:
    """Drug-gene evidence for one run, live or from the bundled snapshot."""
    cpic: dict
    dgidb: dict
    label: str
    captured: str
    live: bool = False

    def pair(self, drug, gene):
        g = CPIC_GENE.get(gene, gene.split("*")[0])
        found = self.cpic.get(drug, {}).get("pairs", {}).get(g)
        return dict(found, gene=g) if found else None

    def recommendations(self, drug):
        return self.cpic.get(drug, {}).get("recommendations", [])


def fetch_evidence(drugs, opener=urllib.request.urlopen) -> Evidence:
    day = datetime.now(timezone.utc).date().isoformat()
    return Evidence(fetch_cpic(drugs, opener), fetch_dgidb(drugs, opener),
                    f"CPIC API and DGIdb, queried live on {day}", day, live=True)


def snapshot_evidence() -> Evidence:
    data = json.loads(LIVE_SNAPSHOT.read_text(encoding="utf-8"))
    return Evidence(data["cpic"], data["dgidb"],
                    f"CPIC and DGIdb snapshot bundled with the skill (captured {data['captured']})",
                    data["captured"])


def cpic_confirms(kb, drug, gene):
    """True when CPIC lists the drug and gene as a level A or B pair."""
    found = kb["evidence"].pair(drug, gene)
    return bool(found and found.get("cpiclevel") in CPIC_LEVELS)


def _advice_text(recs):
    seen, parts = set(), []
    for r in recs:
        pop = (r.get("population") or "").strip()
        key = (r.get("classification"), pop, r.get("drugrecommendation"))
        if key in seen or not key[2]:
            continue
        seen.add(key)
        parts.append(f"CPIC ({key[0]}{'' if pop in ('', 'general', 'n/a') else ', ' + pop}): {key[2]}")
    return " ".join(parts) or None


def cpic_advice(kb, drug, gene, role, phenotype, indications):
    """CPIC's own recommendation text for a phenotype, narrowed to the patient's indication if the role has one."""
    gene = CPIC_GENE.get(gene, gene)
    recs = [r for r in kb["evidence"].recommendations(drug)
            if (r.get("phenotypes") or {}).get(gene) == CPIC_WORD.get(phenotype)]
    pop = role.get("population")
    if pop:
        has = role["indication"] in indications
        recs = [r for r in recs if ((r.get("population") or "").strip() == pop) == has]
    return _advice_text(recs)


def cpic_allele_advice(kb, drug, allele, positive):
    """CPIC text for an HLA result when the other genes CPIC asks about have no result."""
    gene, star = allele.split("*", 1)
    want = f"*{star} {'positive' if positive else 'negative'}"
    recs = [r for r in kb["evidence"].recommendations(drug)
            if (r.get("lookupkey") or {}).get(gene) == want
            and all(v == "No Result" for k, v in (r.get("lookupkey") or {}).items() if k != gene)]
    return _advice_text(recs)


def dgidb_text(kb, drug, gene):
    genes = kb["evidence"].dgidb.get(drug)
    if genes is None:
        return f"DGIdb was not queried for {drug}."
    want = gene.split("*")[0]
    links = [(g, s) for g, s in genes.items() if (g.startswith(want) if want == "CYP3A" else g == want)]
    if not links:
        return f"DGIdb lists no {drug} and {want} interaction."
    return "; ".join(f"DGIdb lists {drug} and {g} (sources: {', '.join(s) or 'none named'})"
                     for g, s in links) + "."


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


def _load_pharmgx():
    spec = importlib.util.spec_from_file_location("clawbio_pharmgx_reporter", PHARMGX)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def genotype_profiles(path: Path, pgr=None) -> dict:
    """Diplotype and phenotype per gene from a 23andMe or AncestryDNA file, called by pharmgx-reporter.

    Runs on this machine; nothing is sent anywhere. Applies the same post-processing as pharmgx-reporter's own
    main(): a file whose coordinates match no known build is withheld, and UGT1A1 without rs8175347 is
    indeterminate.
    """
    pgr = pgr or _load_pharmgx()
    _fmt, _total, snps, ref_genome = pgr.parse_file(str(path))
    if not snps:
        raise ValueError(f"{Path(path).name}: no pharmacogenomic SNPs found; is it a 23andMe or AncestryDNA export?")
    profiles = {}
    for gene in pgr.GENE_DEFS:
        diplotype = pgr.call_diplotype(gene, snps)
        profiles[gene] = {"diplotype": diplotype, "phenotype": pgr.call_phenotype(gene, diplotype)}
    if ref_genome == "unknown_build":
        for gene in profiles:
            profiles[gene] = {"diplotype": "Indeterminate (coordinates match no known build)",
                              "phenotype": "Indeterminate (unrecognised reference genome)"}
    elif "UGT1A1" in profiles and "rs8175347" not in snps:
        profiles["UGT1A1"] = {"diplotype": "Indeterminate (rs8175347 not tested)",
                              "phenotype": "Indeterminate (rs8175347 not tested)"}
    return profiles


def profiles_to_pgx(profiles: dict) -> dict:
    """pharmgx-reporter calls as patient pgx entries. Not tested genes are left out (unknown); an
    indeterminate or unmapped call is kept as unusable, with the reporter's own words as the reason."""
    out = {}
    for gene, call in profiles.items():
        diplotype, phenotype = call["diplotype"], call["phenotype"]
        if diplotype == "NOT_TESTED":
            continue
        entry = {"diplotype": diplotype, "phenotype": phenotype, "source": PHARMGX_SOURCE}
        if phenotype.startswith(("Indeterminate", "Unknown")):
            entry.update(structured=False, reason=f"pharmgx-reporter: {phenotype}")
        out[gene] = entry
    return out


def _disagree(old, new):
    if old.get("phenotype"):
        return not _same_phenotype(old["phenotype"], new["phenotype"])
    return str(old.get("diplotype", "")).replace(" ", "") != str(new["diplotype"]).replace(" ", "")


def merge_genotypes(patient: Patient, file_pgx: dict) -> list:
    """Put the genotype file's calls into the patient record. The file wins; returns one warning per gene
    where the patient JSON said something else."""
    warnings = []
    for gene, entry in file_pgx.items():
        old = patient.pgx.get(gene)
        if old and _disagree(old, entry):
            said = old.get("phenotype") or old.get("diplotype") or "an unreadable result"
            gives = entry["phenotype"] + ("" if entry["diplotype"] == entry["phenotype"] else f" ({entry['diplotype']})")
            warnings.append(f"{gene}: the patient JSON says {said}, the genotype file gives {gives}. "
                            "Used the genotype file.")
        patient.pgx[gene] = entry
    return warnings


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


def normalize(name, kb, known=()):
    """Map a free-text drug name or brand ("Plavix 75 mg") to a knowledge-base name.

    A name outside the knowledge base is kept if it is in `known` (drug names CPIC returned in this run's
    evidence). Otherwise None.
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
    if known:
        words = re.sub(r"\(.*?\)", " ", s)
        words = re.split(r"\d", words)[0].strip()  # drop the dose and anything after it
        if words in known:
            return words
        for tok in re.split(r"[\s,/\-]+", words):
            if tok in known:
                return tok
    return None


RXNAV_URL = "https://rxnav.nlm.nih.gov/REST/rxcui.json"
RXNAV_SOURCE = "RxNav (US National Library of Medicine)"
DID_YOU_MEAN_LIMIT = 3


def clean_name(name) -> str:
    """Lowercase drug name without the dose and anything after it ("Plavix 75 mg" -> "plavix")."""
    s = re.sub(r"\(.*?\)", " ", str(name or "").lower())
    return re.split(r"\d", s)[0].strip(" ,/-.")


def did_you_mean(name, kb, known=(), limit=DID_YOU_MEAN_LIMIT) -> list:
    """Up to `limit` names the skill knows that look like `name`: names starting with it, then close spellings.

    Only a spelling hint for the prescriber to confirm. It is never used as the reading of the name.
    """
    text = clean_name(name)
    if len(text) < 2:
        return []
    canonical = {}
    for drug, info in kb["drugs"].items():
        canonical[drug] = drug
        for alias in info["aliases"]:
            canonical[alias] = drug
    for other in sorted(known):
        canonical.setdefault(other, other)
    pool = sorted(canonical)
    starts = [c for c in pool if len(text) >= 3 and c.startswith(text)]
    close = difflib.get_close_matches(text, pool, n=10, cutoff=0.6)
    out = []
    for candidate in starts + close:
        target = canonical[candidate]
        if target not in out:
            out.append(target)
        if len(out) == limit:
            break
    return out


def rxnav_knows(name, opener=urllib.request.urlopen) -> bool:
    """True if RxNav finds `name` as a drug name. Sends the drug name only; any failure counts as not found."""
    text = clean_name(name)
    if not text:
        return False
    url = f"{RXNAV_URL}?name={urllib.parse.quote(text)}&search=1"
    try:
        with opener(urllib.request.Request(url, headers=_user_agent()), timeout=20) as response:
            body = json.loads(response.read())
    except (OSError, ValueError):
        return False
    ids = body.get("idGroup", {}).get("rxnormId") if isinstance(body, dict) else None
    return bool(ids)


def cpic_pairs(kb, drug) -> dict:
    """CPIC level A or B pairs for a drug: {gene: pair}."""
    pairs = kb["evidence"].cpic.get(drug, {}).get("pairs", {})
    return {g: p for g, p in sorted(pairs.items()) if p.get("cpiclevel") in CPIC_LEVELS}


def known_names(evidence) -> set:
    """Drug names CPIC has data for in this run's evidence."""
    return {d for d, e in evidence.cpic.items() if e.get("pairs") or e.get("recommendations")}


def rule_status(drug, kb) -> str:
    """"rule" if the skill has a hand-checked drug-gene rule for the drug, "cpic" if CPIC has a level A or B
    pair for it, "modulator" if the skill only knows it as an enzyme inhibitor or inducer, "none" otherwise."""
    if any(key.split("|")[0] == drug for key in kb["roles"]) or drug in kb["allele_rules"]:
        return "rule"
    if cpic_pairs(kb, drug):
        return "cpic"
    return "modulator" if drug in kb["modulators"] else "none"


# ---------------------------------------------------------------- genotype logic

def _phenotype(value):
    if not value:
        return None
    v = re.sub(r"\s*\(.*?\)", "", str(value)).strip()  # "Poor Metabolizer (inferred)" -> "Poor Metabolizer"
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


def _clean_phenotype(text):
    return re.sub(r"\s*\(.*?\)", "", str(text or "")).strip()


def phenotype_text(patient, gene, kb):
    """(state, phenotype as words, reason) for matching CPIC's recommendation table."""
    e = patient.pgx.get(gene)
    if e and e.get("structured", True) and e.get("phenotype") and not _phenotype(e["phenotype"]):
        text = _clean_phenotype(e["phenotype"])
        if text and not text.startswith(("Indeterminate", "Unknown")):
            return "known", text, None
    state, code, reason = genotype_state(patient, gene, kb)
    return state, (CPIC_WORD[code] if code else None), reason


def _same_phenotype(a, b):
    a, b = _clean_phenotype(a), _clean_phenotype(b)
    return a.lower() == b.lower() or (_phenotype(a) is not None and _phenotype(a) == _phenotype(b))


def cpic_matches(kb, drug, patient):
    """CPIC recommendation rows for a drug whose every gene phenotype matches the patient's."""
    out = []
    for r in kb["evidence"].recommendations(drug):
        wanted = r.get("phenotypes") or {}
        if wanted and all(phenotype_text(patient, g, kb)[0] == "known"
                          and _same_phenotype(phenotype_text(patient, g, kb)[1], v) for g, v in wanted.items()):
            out.append(r)
    return out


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


def _source(substrate, gene, kb):
    """The CPIC guideline for a pair, as CPIC's API names it."""
    found = kb["evidence"].pair(substrate, gene)
    if not found:
        return None
    name = found.get("guidelinename") or f"{substrate} and {found['gene']}"
    return (f"CPIC: {name}, level {found.get('cpiclevel')}",
            found.get("guidelineurl") or "https://cpicpgx.org/guidelines/")


def _no_pair_note(kb, drug, gene):
    return (f"{kb['evidence'].label}: no CPIC level A or B pair for {drug} and {gene}, so the genotype raises "
            "no alert here.")


def direct_tier(role, phenotype, indications):
    need = role.get("indication")
    table = role["direct"] if not need or need in indications else role.get("direct_other", role["direct"])
    return table.get(phenotype, "none")


def _pair_findings(a, b, patient, kb, all_meds):
    candidates, seen = [], set()
    for s, m in ((a, b), (b, a)):
        for mod in kb["modulators"].get(m, []):
            g = mod["gene"]
            if STRENGTH[mod["strength"]] >= 2 and f"{s}|{g}" in kb["roles"] and (s, m, g) not in seen:
                seen.add((s, m, g))
                candidates.append((s, m, g, mod))

    out = []
    for s, m, g, mod in candidates:
        role = kb["roles"][f"{s}|{g}"]
        f = Finding(kind="drug-drug-gene", pair=(a, b), substrate=s, modulator=m, gene=g, role=role["role"],
                    effect=mod["effect"], strength=mod["strength"], actionable=role["actionable"], source=_source(s, g, kb))
        geno_tier = "none"
        if role["actionable"] and not cpic_confirms(kb, s, g):
            f.actionable, f.state = False, "not_applicable"
            f.notes.append(_no_pair_note(kb, s, g))
        elif role["actionable"]:
            state, baseline, reason = genotype_state(patient, g, kb)
            others = [d for d in all_meds if d != s]
            eff, forced, notes = effective_phenotype(baseline, modulators_of(g, others, kb))
            f.state, f.state_reason, f.baseline, f.effective, f.forced = state, reason, baseline, eff, forced
            f.notes += notes
            if eff:
                f.direction = _direction(role["role"], eff)
                if f.direction in role["concern"]:
                    geno_tier = direct_tier(role, eff, patient.indications)
                    f.advice = cpic_advice(kb, s, g, role, eff, patient.indications)
        else:
            f.state = "not_applicable"
            f.notes.append(role.get("guideline", ""))
        if f.direction is None:
            f.direction = _modulation_direction(role["role"], mod["effect"])
        # Phenoconversion is always worth knowing (info); the genotype rule can raise it.
        tier = max("info", geno_tier, key=TIER.get)
        f.tier = tier
        if tier != "none":
            out.append(f)
    return out


def _direct_findings(draft, active, patient, kb):
    """Drug-gene findings for the drug alone: the patient's own (or phenoconverted) phenotype."""
    out = []
    for key, role in kb["roles"].items():
        substrate, gene = key.split("|")
        if substrate != draft or not role["actionable"] or not cpic_confirms(kb, substrate, gene):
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
                           direction=direction, tier=tier, notes=notes,
                           advice=cpic_advice(kb, draft, gene, role, eff, patient.indications),
                           source=_source(draft, gene, kb)))
    rule = kb["allele_rules"].get(draft)
    if rule:
        state, result = allele_state(patient, rule["allele"])
        if state == "known" and result == "positive":
            why = " ".join(x for x in (cpic_allele_advice(kb, draft, rule["allele"], True)
                                       if cpic_confirms(kb, draft, rule["allele"]) else None,
                                       rule["label_positive"]) if x)
            tier = rule["positive"] if why else "none"
        elif state != "known":
            tier, why = rule["untested"], rule["why_untested"]
            if state == "unusable":
                why = f"A {rule['allele']} result exists but cannot be read. " + why
        else:
            tier, why = "none", ""
        if tier != "none":
            out.append(Finding(kind="drug-allele", pair=(draft,), substrate=draft, gene=rule["allele"],
                               actionable=True, state=state, baseline=result, tier=tier, advice=why,
                               source=_source(draft, rule["allele"], kb)))
    return out


def _cpic_findings(draft, patient, kb, covered):
    """A finding for every CPIC level A or B gene of the drug where the patient's phenotype matches a CPIC
    recommendation row. Shown at info level with CPIC's own words; the skill adds no advice."""
    out = []
    for gene in cpic_pairs(kb, draft):
        if (draft, gene) in covered:
            continue
        recs = [r for r in cpic_matches(kb, draft, patient) if gene in (r.get("phenotypes") or {})]
        advice = _advice_text(recs)
        if not advice:
            continue
        _, text, _ = phenotype_text(patient, gene, kb)
        out.append(Finding(kind="cpic", pair=(draft,), substrate=draft, gene=gene, state="known", baseline=text,
                           effective=text, tier="info", advice=advice, source=_source(draft, gene, kb),
                           notes=[f"Genotype source: {patient.pgx[gene].get('source', 'patient record')}."]))
    return out


def cpic_gene_status(draft, patient, kb, findings):
    """For each CPIC level A or B gene of the drug with no finding: why not (no result, unusable, no row)."""
    shown = {(f.substrate, CPIC_GENE.get(f.gene, f.gene)) for f in findings}
    out = []
    for gene, pair in cpic_pairs(kb, draft).items():
        if (draft, gene) in shown:
            continue
        rule = kb["allele_rules"].get(draft)
        if rule and rule["allele"].split("*")[0] == gene:
            state, res = allele_state(patient, rule["allele"])
            why = (f"{rule['allele']} {res}: checked by the allele rule, nothing to flag" if state == "known"
                   else f"no usable {rule['allele']} result")
        else:
            state, text, reason = phenotype_text(patient, gene, kb)
            why = {"known": f"{gene} {text}: no CPIC recommendation row matches it, or the rule found nothing "
                            "to flag",
                   "unusable": f"{gene} result cannot be used ({reason})"}.get(state, f"no {gene} result")
        out.append({"drug": draft, "gene": gene, "cpiclevel": pair["cpiclevel"],
                    "guideline": pair.get("guidelinename"), "url": pair.get("guidelineurl"), "state": state,
                    "status": why})
    return out


def evaluate_core(draft, active, patient, kb, cpic=False):
    """All findings for one drug against the other medicines and the patient's genotype.

    With cpic=True, CPIC recommendation findings are added for the genes the hand-checked rules did not flag.
    """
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
    findings = list(best.values()) + direct
    if cpic:
        flagged = {(f.substrate, CPIC_GENE.get(f.gene, f.gene).split("*")[0]) for f in findings}
        findings += _cpic_findings(draft, patient, kb, flagged)
    return sorted(findings, key=lambda f: (-TIER[f.tier], KIND_ORDER[f.kind], f.pair))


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


def _strength(drug, gene, kb):
    return max([STRENGTH[m["strength"]] for m in kb["modulators"].get(drug, []) if m["gene"] == gene] or [0])


def _offer(sug, alt, replaced, draft, draft_id, active, patient, kb):
    if not _alt_is_safe(alt["drug"], replaced, draft, active, patient, kb):
        return
    if replaced == draft:
        sug.append(_draft_swap(draft_id, patient.id, alt["drug"], kb, alt["note"]))
    else:
        sug.append({"label": f"Review {replaced}: consider {alt['drug']} ({alt['note']})", "actions": []})


def _suggestions(f, draft, draft_id, active, patient, kb):
    sug = []
    if f.kind in ("drug-allele", "cpic"):
        return sug
    if f.modulator:
        for alt in kb["alt_modulator"].get(f.modulator, []):
            if _strength(alt["drug"], f.gene, kb) < _strength(f.modulator, f.gene, kb):
                _offer(sug, alt, f.modulator, draft, draft_id, active, patient, kb)

    role = kb["roles"][f"{f.substrate}|{f.gene}"]
    if f.actionable and f.direction in role["concern"] and TIER[f.tier] >= TIER["warning"]:
        for alt in kb["alt_substrate"].get(f"{f.substrate}|{f.gene}", []):
            need = alt.get("requires_indication")
            if need and need not in patient.indications:
                continue
            _offer(sug, alt, f.substrate, draft, draft_id, active, patient, kb)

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
    elif f.kind == "cpic":
        s = f"{_cap(f.substrate)}: CPIC recommendation for {f.gene} {f.effective}"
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
    elif f.kind == "cpic":
        lines.append(f"**Genotype:** {f.gene} {f.baseline}. CPIC's recommendation for this phenotype is quoted "
                     "below; this skill adds no advice of its own.")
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
    if f.gene and f.modulator:
        lines.append(f"**Inhibitor/inducer strength:** [{FDA_CYP_TABLE[0]}]({FDA_CYP_TABLE[1]})")
    if f.source:
        lines.append(f"**Guideline:** [{f.source[0]}]({f.source[1]})")
    if f.gene and f.substrate:
        lines.append(f"**DGIdb cross-check:** {dgidb_text(kb, f.substrate, f.gene)}")
    lines.append(f"_Advisory only. Knowledge base {kb['version']}; drug-gene evidence: {kb['evidence'].label}._")
    return "\n\n".join(lines)


def make_card(f, draft, draft_id, active, patient, kb):
    sug = _suggestions(f, draft, draft_id, active, patient, kb)
    key = json.dumps([patient.id, draft, sorted(f.pair), f.gene, f.tier, kb["version"]])
    return {
        "uuid": str(uuid.uuid5(uuid.NAMESPACE_URL, hashlib.sha256(key.encode()).hexdigest())),
        "summary": summary_line(f),
        "indicator": f.tier,
        "detail": detail_text(f, kb),
        "source": {"label": f"ClawBio {SKILL_NAME} (KB {kb['version']}, CPIC, DGIdb)",
                   "url": "https://cpicpgx.org/"},
        "suggestions": sug,
        "overrideReasons": kb["override_reasons"],
        "selectionBehavior": "at-most-one",
    }


def evaluate(patient, draft_name, draft_id="draft", kb=None, evidence=None, confirmed=None):
    """Main entry: {'draft', 'findings', 'cards', 'unrecognized', 'cpic_unconfirmed', 'cpic_genes', ...}.

    draft is None when the name cannot be read. evidence defaults to the bundled CPIC and DGIdb snapshot; the
    command line queries CPIC and DGIdb live.
    confirmed maps a cleaned drug name that an outside source recognised (RxNav) to that source's name; such a
    name is kept as a real drug without a drug-gene rule. did_you_mean lists close names when draft is None.
    """
    kb = {**(kb or load_kb()), "evidence": evidence or snapshot_evidence()}
    known = known_names(kb["evidence"])
    unrecognized = []
    draft = normalize(draft_name, kb, known)
    name_source = None
    if draft is None and clean_name(draft_name) in (confirmed or {}):
        draft = clean_name(draft_name)
        name_source = confirmed[draft]
    active = []
    for m in patient.active_meds:
        c = normalize(m, kb, known)
        if c is None:
            unrecognized.append(m)
        elif c not in active:
            active.append(c)
    if draft is None:
        return {"draft": None, "findings": [], "cards": [], "unrecognized": [draft_name] + unrecognized,
                "cpic_unconfirmed": [], "cpic_genes": [], "cpic_other": [], "cpic_missing": False,
                "evidence": kb["evidence"], "did_you_mean": did_you_mean(draft_name, kb, known),
                "rule_status": None, "name_source": None}
    findings = evaluate_core(draft, active, patient, kb, cpic=True)
    cards = [make_card(f, draft, draft_id, active, patient, kb) for f in findings]
    meds = [draft] + active
    unconfirmed = sorted(key.replace("|", " and ") for key, role in kb["roles"].items()
                         if key.split("|")[0] in meds and role["actionable"] and not cpic_confirms(kb, *key.split("|")))
    return {"draft": draft, "findings": findings, "cards": cards, "unrecognized": unrecognized,
            "cpic_unconfirmed": unconfirmed, "cpic_genes": cpic_gene_status(draft, patient, kb, findings),
            "cpic_other": cpic_other(kb, [m for m in active if m != draft]),
            "cpic_missing": draft not in kb["evidence"].cpic, "evidence": kb["evidence"], "did_you_mean": [], "rule_status": rule_status(draft, kb),
            "name_source": name_source}


def cpic_other(kb, meds):
    """CPIC level A or B pairs for the current medicines that the skill has no rule for. Listed, never
    alerted: the check is about the drug being prescribed."""
    covered = {(k.split("|")[0], CPIC_GENE.get(k.split("|")[1], k.split("|")[1])) for k in kb["roles"]}
    covered |= {(d, r["allele"].split("*")[0]) for d, r in kb["allele_rules"].items()}
    out = []
    for drug in meds:
        for gene, found in sorted(kb["evidence"].cpic.get(drug, {}).get("pairs", {}).items()):
            if found.get("cpiclevel") in CPIC_LEVELS and (drug, gene) not in covered:
                out.append({"drug": drug, "gene": gene, "cpiclevel": found["cpiclevel"],
                            "guideline": found.get("guidelinename"), "url": found.get("guidelineurl")})
    return out


def verdict(result) -> str:
    if result["draft"] is None:
        return "UNKNOWN DRUG"
    if not result["findings"]:
        if any(o["state"] != "known" for o in result["cpic_genes"]):
            return "GENOTYPE NEEDED"
        return "NO PGX RULE" if result["rule_status"] == "none" and not result["cpic_genes"] else "NO FLAG FOUND"
    return f"FLAGGED ({result['findings'][0].tier.upper()})"


# ---------------------------------------------------------------- outputs

def _cell(text) -> str:
    return str(text).replace("|", "\\|").replace("\n", " ")


def render_report(patient, prescribed, result, kb, warnings=()) -> str:
    gene_lines = []
    for key in sorted(patient.pgx):
        entry = patient.pgx[key] or {}
        shown = entry.get("phenotype") or entry.get("diplotype") or entry.get("result") or "unreadable"
        if entry.get("structured", True) is False:
            shown = f"unusable ({entry.get('reason') or 'not structured'})"
        if entry.get("source"):
            shown += f" [{entry['source']}]"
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
        lines.append(f"`{prescribed}` is not in the knowledge base or in the CPIC data used in this run, so it was "
                     "not checked. This is not a clean result.")
        if result["did_you_mean"]:
            lines += ["", "Did you mean: " + ", ".join(result["did_you_mean"]) + "? This is a spelling hint only; "
                      "it was not used as the reading of the name. The prescriber must confirm the drug and run "
                      "the check again."]
        lines += ["", "If the name is spelled correctly, this skill has no drug-gene rule for it, so no genotype "
                  "check was done. That is not a statement that the drug is safe."]
    elif not result["findings"] and verdict(result) == "GENOTYPE NEEDED":
        lines.append(f"CPIC has a level A or B gene for {result['draft']} with no usable result for this patient "
                     "(listed below), so the check could not be done. This is not a clean result.")
    elif not result["findings"]:
        lines.append(f"No drug-gene flag and no matching CPIC recommendation for {result['draft']}. This is not "
                     "proof of safety.")
    if result["cpic_missing"]:
        lines += ["", f"The {result['evidence'].label} does not cover {result['draft']}, so CPIC was not checked "
                  "for it. Run with network access to query CPIC live."]
    if result["rule_status"] == "none":
        lines += ["", f"{result['draft']} is a real drug name but CPIC lists no level A or B gene for it and this "
                  "skill has no drug-gene rule for it, so no genotype check was done. This is not a statement "
                  "that the drug is safe for this patient."]
        if result["name_source"]:
            lines += [f"The name was recognised by {result['name_source']}, not by this skill's own data."]
    elif result["rule_status"] == "modulator":
        genes = sorted({m["gene"] for m in kb["modulators"][result["draft"]]})
        lines += ["", f"{result['draft']} has no drug-gene rule of its own in this skill, so the patient's genotype "
                  f"was not checked against {result['draft']} itself. It was checked only as an inhibitor or "
                  f"inducer of {', '.join(genes)} for the current medicines. This is not a "
                  "statement that the drug is safe for this patient."]
    lines.append("")
    for card, f in zip(result["cards"], result["findings"]):
        lines += [f"### {f.tier.upper()}: {card['summary']}", "", f"Type: {f.kind}", "", card["detail"], ""]
        if card["suggestions"]:
            lines.append("Suggestions:")
            lines += [f"- {s['label']}" for s in card["suggestions"]]
            lines.append("")
    if result["cpic_genes"]:
        lines += ["## CPIC genes for this drug with no recommendation shown", ""]
        for o in result["cpic_genes"]:
            name = f"[{_cell(o['guideline'])}]({o['url']})" if o["guideline"] and o["url"] else "no guideline listed"
            lines.append(f"- {o['gene']} (CPIC level {o['cpiclevel']}, {name}): {_cell(o['status'])}")
        lines.append("")
    if result["cpic_unconfirmed"]:
        lines += ["## Drug-gene pairs CPIC did not confirm", "",
                  f"{result['evidence'].label} lists none of these as a level A or B pair, so no genotype alert "
                  "was raised for them:", ""]
        lines += [f"- {p}" for p in result["cpic_unconfirmed"]]
        lines.append("")
    if result["cpic_other"]:
        lines += ["## CPIC pairs with no rule in this skill", "",
                  f"{result['evidence'].label} lists these level A or B pairs for the current medicines. They "
                  "are not the drug being prescribed, so they raise no alert; check the guideline against the "
                  "patient's results.", ""]
        for o in result["cpic_other"]:
            name = f"[{_cell(o['guideline'])}]({o['url']})" if o["guideline"] and o["url"] else "no guideline listed"
            lines.append(f"- {o['drug']} and {o['gene']}: CPIC level {o['cpiclevel']}, {name}")
        lines.append("")
    if result["unrecognized"]:
        lines += ["## Not checked", "", "Names found in neither the knowledge base nor the CPIC data used in this run:", ""]
        lines += [f"- {_cell(n)}" for n in result["unrecognized"]]
        lines.append("")
    lines += [
        "## Data used",
        "",
        f"- Knowledge base {kb['version']} (checked {KB_CHECKED}): {len(kb['drugs'])} drugs, "
        f"{len(kb['roles'])} drug-gene roles, {len(kb['allele_rules'])} HLA allele rules",
        f"- Drug-gene evidence: {result['evidence'].label}. A genotype alert needs CPIC (api.cpicpgx.org) to "
        "list the pair at level A or B, and all recommendation text is CPIC's, word for word. A CPIC match "
        "with no hand-checked rule behind it is shown at info level. DGIdb (dgidb.org) "
        "is shown as a cross-check and raises no alert. Only drug names are sent.",
        "- HLA screening: FDA Ziagen and Tegretol labels",
        f"- Inhibitor and inducer strengths: [{FDA_CYP_TABLE[0]}]({FDA_CYP_TABLE[1]})",
        "- Genotype calls from a 23andMe or AncestryDNA file are made by the pharmgx-reporter skill on this "
        "machine; nothing is sent anywhere.",
        f"- Drug-drug interactions are not checked here. Use {DRUG_DRUG_SKILL}.",
        "",
        "---",
        "",
        f"*{DISCLAIMER}*",
        "",
    ]
    return "\n".join(lines)


def write_outputs(output_dir: Path, *, patient, input_paths: list, prescribed: str, result, kb, warnings,
                  command_args: list) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "report.md").write_text(render_report(patient, prescribed, result, kb, warnings),
                                          encoding="utf-8")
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
            "did_you_mean": result["did_you_mean"],
            "drug_gene_rule": result["rule_status"] == "rule",
            "drug_gene_rule_status": result["rule_status"],
            "drug_name_recognised_by": result["name_source"],
            "genotype_source": sorted({e.get("source", "patient record") for e in patient.pgx.values()
                                       if isinstance(e, dict)}),
            "cpic_snapshot_missing_drug": result["cpic_missing"],
            "cpic_genes_without_recommendation": result["cpic_genes"],
            "drug_gene_evidence": result["evidence"].label,
            "cpic_unconfirmed": result["cpic_unconfirmed"],
            "cpic_pairs_without_rule": result["cpic_other"],
            "warnings": list(warnings),
        },
        data={"findings": [asdict(f) for f in result["findings"]]},
        input_checksum=hashlib.sha256(b"".join(Path(p).read_bytes() for p in input_paths)).hexdigest(),
        datasets=[Dataset(CPIC_API, "cpic-api" + ("" if result["evidence"].live else " (snapshot)"),
                          result["evidence"].captured),
                  Dataset(DGIDB_URL, "dgidb-graphql" + ("" if result["evidence"].live else " (snapshot)"),
                          result["evidence"].captured),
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
                        help="Patient JSON (current_medications, pgx, conditions or indications); optional "
                             "with --genotypes")
    parser.add_argument("--genotypes", type=Path,
                        help="23andMe or AncestryDNA file; genes are called locally by pharmgx-reporter and "
                             "override the patient JSON")
    parser.add_argument("--prescribe", default="", help="Drug the doctor intends to prescribe")
    parser.add_argument("--no-fetch", action="store_true",
                        help="Work offline: use the bundled CPIC and DGIdb snapshot instead of querying them")
    parser.add_argument("--demo", action="store_true",
                        help="Synthetic post-PCI patient on omeprazole, prescribed clopidogrel")
    parser.add_argument("--output", type=Path, required=True, help="Output folder")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    prescribe = args.prescribe.strip()
    kb = load_kb()
    warnings = []
    try:
        if args.demo:
            patient_path = DEMO_PATIENT
            prescribe = prescribe or DEMO_PRESCRIPTION
        elif args.patient is None and args.genotypes is None:
            raise ValueError("give --genotypes (a 23andMe or AncestryDNA file), --input (a patient JSON), "
                             "or --demo")
        else:
            patient_path = args.patient
        if not prescribe:
            raise ValueError("give --prescribe with the drug to check")
        patient = load_patient(patient_path, kb) if patient_path else Patient(id="", active_meds=[])
        if args.genotypes:
            warnings += merge_genotypes(patient, profiles_to_pgx(genotype_profiles(args.genotypes)))
    except (OSError, ValueError) as exc:
        print(f"{SKILL_NAME}: {exc}", file=sys.stderr)
        return 2

    confirmed = {}
    if args.demo or args.no_fetch:
        evidence = snapshot_evidence()
    else:
        names = [normalize(n, kb) or clean_name(n) for n in [prescribe] + list(patient.active_meds)]
        try:
            evidence = fetch_evidence([n for n in names if n])
        except (OSError, ValueError) as exc:
            evidence = snapshot_evidence()
            warnings.append(f"Could not reach CPIC or DGIdb ({exc}); used the bundled snapshot captured "
                            f"{evidence.captured}.")
        else:
            # A name neither this skill nor CPIC knows may still be a real drug. Ask RxNav, with the drug name
            # only, but only when the network is up (CPIC just answered).
            if normalize(prescribe, kb, known_names(evidence)) is None and rxnav_knows(prescribe):
                confirmed[clean_name(prescribe)] = RXNAV_SOURCE

    if args.no_fetch and not args.demo:
        warnings.append(f"Drug-gene links were checked against the {evidence.label}, not live CPIC and DGIdb "
                        "(--no-fetch).")
    drafted = normalize(prescribe, kb, known_names(evidence))
    if not evidence.live and drafted and drafted not in evidence.cpic:
        warnings.append(f"The bundled CPIC snapshot does not cover {drafted}; CPIC was not checked for it.")
    for w in warnings:
        print(f"WARNING: {w}")

    result = evaluate(patient, prescribe, kb=kb, evidence=evidence, confirmed=confirmed)

    command_args: list = ["--demo"] if args.demo else []
    if patient_path and not args.demo:
        command_args += ["--input", ReproPath(patient_path)]
    if args.genotypes:
        command_args += ["--genotypes", ReproPath(args.genotypes)]
    if args.prescribe:
        command_args += ["--prescribe", args.prescribe]
    if args.no_fetch:
        command_args.append("--no-fetch")
    command_args += ["--output", ReproPath(args.output, anchor="output_dir")]
    write_outputs(args.output, patient=patient, input_paths=[p for p in (patient_path, args.genotypes) if p],
                  prescribed=prescribe, result=result, kb=kb, warnings=warnings, command_args=command_args)

    print(f"Verdict: {verdict(result)} ({len(result['findings'])} findings)")
    for f, card in zip(result["findings"], result["cards"]):
        print(f"  {f.tier:8} {f.kind:14} {card['summary']}")
    if result["draft"] is None:
        print(f"  NOT READ  {prescribe!r} is not a drug name this skill knows. If it is spelled correctly, the "
              "skill has no drug-gene rule for it, so no genotype check was done; that is not a safety statement.")
        if result["did_you_mean"]:
            print(f"  Did you mean: {', '.join(result['did_you_mean'])}? (hint only, not used; confirm and re-run)")
    elif result["rule_status"] == "none":
        print(f"  NO RULE   {result['draft']} has no drug-gene rule in this skill, so no genotype check was done; "
              "that is not a safety statement.")
    elif result["rule_status"] == "modulator":
        print(f"  NOTE      {result['draft']} has no drug-gene rule of its own here; it was checked only as an "
              "enzyme inhibitor or inducer.")
    for o in result["cpic_genes"]:
        print(f"  CPIC      {o['gene']} (level {o['cpiclevel']}): {o['status']}")
    print(f"  Drug-drug interactions are not checked here; use {DRUG_DRUG_SKILL}.")
    print(f"Report: {args.output.name}/report.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
