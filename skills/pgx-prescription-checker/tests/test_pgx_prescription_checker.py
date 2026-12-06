"""Tests for pgx-prescription-checker.

Scenarios S1-S13 come from the hackathon team's PGx-DDI CDS prototype, where the
expected tiers were fixed before the engine was run. All patients are synthetic.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner

SKILL_DIR = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location("pgx_prescription_checker", SKILL_DIR / "pgx_prescription_checker.py")
pgx = importlib.util.module_from_spec(_SPEC)
sys.modules["pgx_prescription_checker"] = pgx
_SPEC.loader.exec_module(pgx)


def result(gene, phenotype=None, diplotype=None, structured=True, reason=None):
    return {gene: {"phenotype": phenotype, "diplotype": diplotype, "structured": structured, "reason": reason}}


def patient(meds, genes=None, ind=()):
    return pgx.Patient(id="synthetic", active_meds=list(meds), pgx=genes or {}, indications=set(ind))


def top(draft, meds, genes=None, ind=()):
    out = pgx.evaluate(patient(meds, genes, ind), draft)
    return out["findings"][0] if out["findings"] else None


SCENARIOS = [
    ("S1", "omeprazole", ["clopidogrel"], {}, (), "warning", "unknown", None),
    ("S2", "omeprazole", ["clopidogrel"], result("CYP2C19", "NM"), (), "warning", "known", "IM"),
    ("S3", "omeprazole", ["clopidogrel"], result("CYP2C19", "IM"), (), "critical", "known", "PM"),
    ("S4", "omeprazole", ["clopidogrel"], result("CYP2C19", "PM"), ("ACS_PCI",), "critical", "known", "PM"),
    ("S5", "clopidogrel", ["omeprazole"], result("CYP2C19", None, "*1/*2"), ("ACS_PCI",), "critical", "known", "PM"),
    ("S6", "pantoprazole", ["clopidogrel"], result("CYP2C19", "PM"), (), None, None, None),
    ("S7", "omeprazole", ["clopidogrel"], result("CYP2C19", structured=False, reason="free text"), (),
     "warning", "unusable", None),
    ("S8", "paroxetine", ["codeine"], {}, (), "critical", "unknown", "PM"),
    ("S9", "sertraline", ["codeine"], result("CYP2D6", "PM"), (), None, None, None),
    ("S10", "fluoxetine", ["codeine"], {}, (), "warning", "unknown", "PM"),
    ("S11", "rifampin", ["tacrolimus"], {}, (), "warning", "not_applicable", None),
    ("S12", "Prilosec 20 mg", ["Plavix 75 mg"], result("CYP2C19", "PM"), (), "critical", "known", "PM"),
    ("S13", "zzzdrug", ["clopidogrel"], {}, (), None, None, None),
]


@pytest.mark.parametrize("name,draft,meds,genes,ind,tier,state,eff", SCENARIOS, ids=[s[0] for s in SCENARIOS])
def test_prototype_scenarios(name, draft, meds, genes, ind, tier, state, eff):
    f = top(draft, meds, genes, ind)
    if tier is None:
        assert f is None
        return
    assert (f.tier, f.state, f.effective) == (tier, state, eff)


def test_unrecognized_drug_is_reported_not_cleared():
    out = pgx.evaluate(patient(["clopidogrel"]), "zzzdrug")
    assert pgx.verdict(out) == "UNKNOWN DRUG"
    assert out["unrecognized"] == ["zzzdrug"]


# ---- drug-gene with no interacting medicine (the doctor's drug against the genotype alone)

@pytest.mark.parametrize("phenotype,tier", [("PM", "critical"), ("IM", "warning"), ("NM", None), ("RM", None),
                                            ("UM", None)])
def test_clopidogrel_alone_follows_cpic(phenotype, tier):
    """CPIC clopidogrel/CYP2C19 (Lee et al. 2022): alternative antiplatelet for PM (strong) and IM (moderate)."""
    f = top("clopidogrel", [], result("CYP2C19", phenotype))
    assert (f.tier if f else None) == tier
    if f:
        assert f.kind == "drug-gene" and "prasugrel" in f.advice


@pytest.mark.parametrize("phenotype,tier", [("PM", "critical"), ("UM", "critical"), ("IM", "info"), ("NM", None)])
def test_codeine_alone_follows_cpic(phenotype, tier):
    """CPIC opioids/CYP2D6 (Crews et al. 2021): avoid codeine in PM and UM; labelled dose in IM."""
    f = top("codeine", [], result("CYP2D6", phenotype))
    assert (f.tier if f else None) == tier


def test_codeine_um_warns_of_toxicity_not_lack_of_effect():
    f = top("codeine", [], result("CYP2D6", "UM"))
    assert f.direction == "increased" and "toxicity" in f.advice


def test_no_genotype_and_no_interacting_drug_gives_no_flag():
    assert top("clopidogrel", [], {}) is None


def test_phenotype_words_are_read():
    f = top("clopidogrel", [], result("CYP2C19", "Poor metabolizer"))
    assert f.tier == "critical" and f.baseline == "PM"


def test_reversed_diplotype_is_read():
    f = top("clopidogrel", [], result("CYP2C19", None, "*2/*1"))
    assert f.baseline == "IM"


def test_direct_finding_not_duplicated_when_pair_finding_exists():
    out = pgx.evaluate(patient(["omeprazole"], result("CYP2C19", "PM")), "clopidogrel")
    assert [f.kind for f in out["findings"]] == ["drug-drug-gene"]


def test_strong_inhibitor_on_list_phenoconverts_direct_finding():
    """A CYP2D6 NM on bupropion (strong CYP2D6 inhibitor, FDA table) behaves as a PM for codeine."""
    f = top("codeine", ["bupropion"], result("CYP2D6", "NM"))
    assert f.tier == "warning" and f.effective == "PM" and f.inferred


# ---- HLA alleles

def test_abacavir_hla_b5701_positive_is_critical():
    """CPIC abacavir/HLA-B and the FDA boxed warning: do not use abacavir in HLA-B*57:01 carriers."""
    f = top("abacavir", [], {"HLA-B*57:01": {"result": "positive"}})
    assert (f.kind, f.tier) == ("drug-allele", "critical")


def test_abacavir_untested_asks_for_screening():
    f = top("abacavir", [], {})
    assert f.tier == "warning" and "Screen" in f.advice


def test_abacavir_negative_gives_no_flag():
    assert top("abacavir", [], {"HLA-B*57:01": {"result": "negative"}}) is None


def test_carbamazepine_hla_b1502_positive_is_critical():
    f = top("carbamazepine", [], {"HLA-B*15:02": {"result": "Positive"}})
    assert f.tier == "critical"


# ---- suggestions and cards

def test_alternatives_need_indication():
    no_ind = pgx.evaluate(patient(["omeprazole"], result("CYP2C19", "PM")), "clopidogrel")
    acs = pgx.evaluate(patient(["omeprazole"], result("CYP2C19", "PM"), ["ACS_PCI"]), "clopidogrel")
    labels = lambda out: " ".join(s["label"] for s in out["cards"][0]["suggestions"])  # noqa: E731
    assert "prasugrel" not in labels(no_ind)
    assert "Replace with prasugrel" in labels(acs) and "Review omeprazole: consider pantoprazole" in labels(acs)


def test_swap_to_pantoprazole_is_actionable():
    out = pgx.evaluate(patient(["clopidogrel"], result("CYP2C19", "IM")), "omeprazole", draft_id="req-1")
    swap = out["cards"][0]["suggestions"][0]
    assert [a["type"] for a in swap["actions"]] == ["delete", "create"]
    assert swap["actions"][1]["resource"]["medicationCodeableConcept"]["coding"][0]["display"] == "pantoprazole"


def test_cards_are_deterministic_and_short():
    p = patient(["omeprazole"], result("CYP2C19", "IM"), ["ACS_PCI"])
    a, b = pgx.evaluate(p, "clopidogrel")["cards"], pgx.evaluate(p, "clopidogrel")["cards"]
    assert a == b and all(len(c["summary"]) <= pgx.SUMMARY_LIMIT for c in a)


def test_load_patient_reads_conditions_into_indications(tmp_path):
    path = tmp_path / "p.json"
    path.write_text(json.dumps({"conditions": ["STEMI treated with PCI"], "current_medications": [
        {"name": "Plavix 75 mg"}], "pgx": {}}), encoding="utf-8")
    p = pgx.load_patient(path)
    assert p.indications == {"ACS_PCI"} and p.active_meds == ["Plavix 75 mg"]


def test_main_rejects_missing_prescription(tmp_path):
    assert pgx.main(["--input", str(SKILL_DIR / "demo_patient.json"), "--output", str(tmp_path / "o")]) == 2


# ---- properties

DRUG_NAMES = sorted(pgx.DRUGS)
GENES = st.fixed_dictionaries({}, optional={
    "CYP2C19": st.builds(lambda p: {"phenotype": p}, st.sampled_from(pgx.PHENOTYPES)),
    "CYP2D6": st.builds(lambda p: {"phenotype": p}, st.sampled_from(pgx.PHENOTYPES)),
})


@settings(max_examples=150, deadline=None)
@given(st.sampled_from(DRUG_NAMES), st.lists(st.sampled_from(DRUG_NAMES), max_size=4, unique=True), GENES,
       st.randoms())
def test_findings_do_not_depend_on_medicine_order(draft, meds, genes, rnd):
    shuffled = list(meds)
    rnd.shuffle(shuffled)
    key = lambda out: sorted((f.kind, f.tier, f.gene, tuple(sorted(f.pair))) for f in out["findings"])  # noqa: E731
    assert key(pgx.evaluate(patient(meds, genes), draft)) == key(pgx.evaluate(patient(shuffled, genes), draft))


@settings(max_examples=150, deadline=None)
@given(st.sampled_from(DRUG_NAMES), st.sampled_from(pgx.PHENOTYPES))
def test_effective_phenotype_never_better_than_baseline_with_inhibitors(drug, baseline):
    mods = [m for m in pgx.modulators_of("CYP2C19", [drug], pgx.load_kb()) if m["effect"] == "inhibits"]
    eff, _, _ = pgx.effective_phenotype(baseline, mods)
    assert pgx.PHENOTYPES.index(eff) >= pgx.PHENOTYPES.index(baseline)


@given(st.sampled_from(DRUG_NAMES), st.sampled_from(["", " 75 mg", " tablet", " (generic)"]),
       st.sampled_from([str.lower, str.upper, str.title]))
def test_normalize_reads_names_with_doses_and_case(drug, suffix, case):
    assert pgx.normalize(case(drug) + suffix, pgx.load_kb()) == drug


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("pgx-prescription-checker", tmp_path) == snapshot({'cards.json': """\
{
  "cards": [
    {
      "uuid": "0d9980b2-2c96-5102-ab44-9b1e37837820",
      "summary": "Clopidogrel + Omeprazole: Clopidogrel activation reduced by omeprazole (functional CYP2C19 PM)",
      "indicator": "critical",
      "detail": "**Mechanism:** omeprazole inhibits CYP2C19, whose product activates clopidogrel. Expected effect: decreased active drug.\\n\\n**Genotype:** CYP2C19 baseline phenotype IM; effective phenotype with current medicines PM.\\n\\n- Source caveat: Strength classification differs between sources.\\n\\n- omeprazole inhibits the enzyme, shifting the phenotype from IM to PM (phenoconversion)\\n\\n**Recommendation:** CPIC: avoid standard-dose clopidogrel; use prasugrel or ticagrelor if not contraindicated (strong recommendation for ACS/PCI).\\n\\n**Management:** Avoid the combination; if acid suppression is needed, use a PPI with weaker CYP2C19 inhibition such as pantoprazole.\\n\\n**Sources:** FDA clopidogrel (Plavix) label, section 7; CPIC clopidogrel/CYP2C19 guideline\\n\\n**Guideline:** [CPIC clopidogrel and CYP2C19 (Lee et al. 2022)](https://cpicpgx.org/guidelines/guideline-for-clopidogrel-and-cyp2c19/)\\n\\n_Advisory only. Knowledge base pgx-kb-0.1.0._",
      "source": {
        "label": "ClawBio pgx-prescription-checker (KB pgx-kb-0.1.0)"
      },
      "suggestions": [
        {
          "label": "Review omeprazole: consider pantoprazole (weaker CYP2C19 inhibition)",
          "actions": []
        },
        {
          "label": "Replace with prasugrel (not dependent on CYP2C19 activation; check contraindications)",
          "actions": [
            {
              "type": "delete",
              "description": "Remove the draft order",
              "resourceId": "draft"
            },
            {
              "type": "create",
              "description": "Create draft order for prasugrel",
              "resource": {
                "resourceType": "MedicationRequest",
                "status": "draft",
                "intent": "order",
                "subject": {
                  "reference": "Patient/SYNTH-PGX-001"
                },
                "medicationCodeableConcept": {
                  "coding": [
                    {
                      "system": "http://www.nlm.nih.gov/research/umls/rxnorm",
                      "code": "613391",
                      "display": "prasugrel"
                    }
                  ]
                }
              }
            }
          ]
        },
        {
          "label": "Replace with ticagrelor (not dependent on CYP2C19 activation; check contraindications)",
          "actions": [
            {
              "type": "delete",
              "description": "Remove the draft order",
              "resourceId": "draft"
            },
            {
              "type": "create",
              "description": "Create draft order for ticagrelor",
              "resource": {
                "resourceType": "MedicationRequest",
                "status": "draft",
                "intent": "order",
                "subject": {
                  "reference": "Patient/SYNTH-PGX-001"
                },
                "medicationCodeableConcept": {
                  "coding": [
                    {
                      "system": "http://www.nlm.nih.gov/research/umls/rxnorm",
                      "code": "1116632",
                      "display": "ticagrelor"
                    }
                  ]
                }
              }
            }
          ]
        }
      ],
      "overrideReasons": [
        {
          "code": "benefit-outweighs",
          "display": "Benefit outweighs risk"
        },
        {
          "code": "no-alternative",
          "display": "No suitable alternative"
        },
        {
          "code": "monitoring-planned",
          "display": "Monitoring or genotyping planned"
        },
        {
          "code": "already-reviewed",
          "display": "Interaction already reviewed"
        }
      ],
      "selectionBehavior": "at-most-one"
    }
  ]
}
""", 'report.md': """\
# Pharmacogenomic prescription check

- **Patient**: SYNTH-PGX-001
- **Prescribed**: clopidogrel
- **Current medicines**: Omeprazole 20 mg daily, Atorvastatin 80 mg daily
- **Genotype results on file**: CYP2C19 *1/*2, CYP2D6 NM, HLA-B*57:01 negative
- **Indications**: ACS_PCI

## Verdict: FLAGGED (CRITICAL)

### CRITICAL: Clopidogrel + Omeprazole: Clopidogrel activation reduced by omeprazole (functional CYP2C19 PM)

Type: drug-drug-gene

**Mechanism:** omeprazole inhibits CYP2C19, whose product activates clopidogrel. Expected effect: decreased active drug.

**Genotype:** CYP2C19 baseline phenotype IM; effective phenotype with current medicines PM.

- Source caveat: Strength classification differs between sources.

- omeprazole inhibits the enzyme, shifting the phenotype from IM to PM (phenoconversion)

**Recommendation:** CPIC: avoid standard-dose clopidogrel; use prasugrel or ticagrelor if not contraindicated (strong recommendation for ACS/PCI).

**Management:** Avoid the combination; if acid suppression is needed, use a PPI with weaker CYP2C19 inhibition such as pantoprazole.

**Sources:** FDA clopidogrel (Plavix) label, section 7; CPIC clopidogrel/CYP2C19 guideline

**Guideline:** [CPIC clopidogrel and CYP2C19 (Lee et al. 2022)](https://cpicpgx.org/guidelines/guideline-for-clopidogrel-and-cyp2c19/)

_Advisory only. Knowledge base pgx-kb-0.1.0._

Suggestions:
- Review omeprazole: consider pantoprazole (weaker CYP2C19 inhibition)
- Replace with prasugrel (not dependent on CYP2C19 activation; check contraindications)
- Replace with ticagrelor (not dependent on CYP2C19 activation; check contraindications)

## Not checked

Names not in the knowledge base:

- Atorvastatin 80 mg daily

## Data used

- Knowledge base pgx-kb-0.1.0 (checked 2026-12-06): 17 drugs, 3 drug-gene roles, 2 HLA allele rules, 6 curated drug-drug entries
- Recommendations: CPIC guidelines (cpicpgx.org); inhibitor and inducer strengths: FDA table of CYP inhibitors and inducers

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "pgx-prescription-checker",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:34c304a8e7dfa5f6710fd0eeddb79d77d2df069c229f6972e54c16c9ddd45881",
  "datasets": [
    {
      "namespace": "https://cpicpgx.org",
      "name": "cpic-guidelines",
      "version": "2026-12-06"
    },
    {
      "namespace": "https://www.fda.gov",
      "name": "fda-cyp-inhibitor-inducer-table",
      "version": "2026-12-06"
    }
  ],
  "summary": {
    "verdict": "FLAGGED (CRITICAL)",
    "prescribed": "clopidogrel",
    "n_findings": 1,
    "top_tier": "critical",
    "unrecognized": [
      "Atorvastatin 80 mg daily"
    ]
  },
  "data": {
    "findings": [
      {
        "kind": "drug-drug-gene",
        "pair": [
          "clopidogrel",
          "omeprazole"
        ],
        "substrate": "clopidogrel",
        "modulator": "omeprazole",
        "gene": "CYP2C19",
        "role": "activation",
        "effect": "inhibits",
        "strength": "moderate",
        "ddi": {
          "severity": "major",
          "short": "omeprazole may reduce clopidogrel's antiplatelet effect",
          "mechanism": "Omeprazole inhibits CYP2C19, which converts clopidogrel to its active metabolite.",
          "management": "Avoid the combination; if acid suppression is needed, use a PPI with weaker CYP2C19 inhibition such as pantoprazole.",
          "sources": [
            "FDA clopidogrel (Plavix) label, section 7",
            "CPIC clopidogrel/CYP2C19 guideline"
          ]
        },
        "inferred": false,
        "actionable": true,
        "state": "known",
        "state_reason": null,
        "baseline": "IM",
        "effective": "PM",
        "forced": false,
        "direction": "decreased",
        "tier": "critical",
        "notes": [
          "Source caveat: Strength classification differs between sources.",
          "omeprazole inhibits the enzyme, shifting the phenotype from IM to PM (phenoconversion)"
        ],
        "advice": "CPIC: avoid standard-dose clopidogrel; use prasugrel or ticagrelor if not contraindicated (strong recommendation for ACS/PCI).",
        "source": [
          "CPIC clopidogrel and CYP2C19 (Lee et al. 2022)",
          "https://cpicpgx.org/guidelines/guideline-for-clopidogrel-and-cyp2c19/"
        ]
      }
    ]
  }
}\
"""})
