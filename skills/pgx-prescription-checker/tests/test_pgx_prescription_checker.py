"""Tests for pgx-prescription-checker.

Scenarios S1-S13 come from the hackathon team's PGx-DDI CDS prototype. Their expected
results were re-derived from the checked sources: DDInter grades (bundled subset), FDA
inhibitor strengths (omeprazole is weak for CYP2C19) and CPIC text. Drug-gene evidence comes from
the bundled CPIC and DGIdb snapshot; fetch tests use fake responses. All patients are synthetic.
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
    ("S1", "omeprazole", ["clopidogrel"], {}, (), "warning", None, None),
    ("S2", "omeprazole", ["clopidogrel"], result("CYP2C19", "NM"), (), "warning", None, None),
    ("S3", "omeprazole", ["clopidogrel"], result("CYP2C19", "IM"), (), "warning", None, None),
    ("S4", "omeprazole", ["clopidogrel"], result("CYP2C19", "PM"), ("ACS_PCI",), "warning", None, None),
    ("S5", "clopidogrel", ["omeprazole"], result("CYP2C19", None, "*1/*2"), ("ACS_PCI",), "warning", "known", "IM"),
    ("S6", "pantoprazole", ["clopidogrel"], result("CYP2C19", "PM"), (), "info", None, None),
    ("S7", "omeprazole", ["clopidogrel"], result("CYP2C19", structured=False, reason="free text"), (),
     "warning", None, None),
    ("S8", "paroxetine", ["codeine"], {}, (), "critical", "unknown", "PM"),
    ("S9", "sertraline", ["codeine"], result("CYP2D6", "PM"), (), "info", None, None),
    ("S10", "fluoxetine", ["codeine"], {}, (), "critical", "unknown", "PM"),
    ("S11", "rifampin", ["tacrolimus"], {}, (), "warning", "not_applicable", None),
    ("S12", "Prilosec 20 mg", ["Plavix 75 mg"], result("CYP2C19", "PM"), (), "warning", None, None),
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
    """CPIC clopidogrel/CYP2C19 (Lee et al. 2022), ACS/PCI: avoid in PM and IM (both Strong)."""
    f = top("clopidogrel", [], result("CYP2C19", phenotype), ["ACS_PCI"])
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


def test_clopidogrel_im_without_acs_is_info():
    """CPIC gives no recommendation for IM in other cardiovascular uses, so the tier drops to info."""
    assert top("clopidogrel", [], result("CYP2C19", "IM")).tier == "info"


def test_direct_finding_not_duplicated_when_pair_finding_exists():
    out = pgx.evaluate(patient(["paroxetine"], result("CYP2D6", "PM")), "codeine")
    assert [f.kind for f in out["findings"]] == ["drug-drug-gene"]


def test_strong_inhibitor_on_list_phenoconverts_direct_finding():
    """A CYP2D6 NM on bupropion (strong CYP2D6 inhibitor, FDA table) behaves as a PM for codeine."""
    f = top("codeine", ["bupropion"], result("CYP2D6", "NM"))
    assert f.tier == "critical" and f.effective == "PM" and not f.inferred
    assert f.ddi == {"level": "Major", "ids": ["DDInter252", "DDInter429"]}


def test_no_ddinter_record_caps_at_warning():
    out = pgx.evaluate(patient(["bupropion"], result("CYP2D6", "NM")), "codeine", ddi=pgx.DDInter({}, []))
    assert out["findings"][0].tier == "warning" and out["findings"][0].inferred
    assert out["no_record"] == ["bupropion"]


def test_drug_outside_kb_is_checked_against_ddinter():
    out = pgx.evaluate(patient(["Atorvastatin 80 mg", "ibuprofen"]), "clopidogrel")
    assert [(f.kind, f.ddi["level"]) for f in out["findings"]] == [("drug-drug", "Moderate")]
    assert out["unrecognized"] == ["ibuprofen"]


def test_omeprazole_is_weak_for_cyp2c19_in_the_fda_table():
    assert pgx.MODULATORS["omeprazole"] == [{"gene": "CYP2C19", "effect": "inhibits", "strength": "weak"}]


# ---- HLA alleles

def test_abacavir_hla_b5701_positive_is_critical():
    """CPIC abacavir/HLA-B and the FDA boxed warning: do not use abacavir in HLA-B*57:01 carriers."""
    f = top("abacavir", [], {"HLA-B*57:01": {"result": "positive"}})
    assert (f.kind, f.tier) == ("drug-allele", "critical")


def test_abacavir_untested_asks_for_screening():
    f = top("abacavir", [], {})
    assert f.tier == "warning" and "screen" in f.advice


def test_abacavir_negative_gives_no_flag():
    assert top("abacavir", [], {"HLA-B*57:01": {"result": "negative"}}) is None


def test_carbamazepine_hla_b1502_positive_is_critical():
    f = top("carbamazepine", [], {"HLA-B*15:02": {"result": "Positive"}})
    assert f.tier == "critical"


# ---- suggestions and cards

def test_alternatives_need_indication():
    no_ind = pgx.evaluate(patient(["omeprazole"], result("CYP2C19", "PM")), "clopidogrel")
    acs = pgx.evaluate(patient(["omeprazole"], result("CYP2C19", "PM"), ["ACS_PCI"]), "clopidogrel")
    labels = lambda out: " ".join(s["label"] for c in out["cards"] for s in c["suggestions"])  # noqa: E731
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


def test_no_fetch_run_warns_about_the_subset(tmp_path):
    out = tmp_path / "o"
    assert pgx.main(["--input", str(SKILL_DIR / "demo_patient.json"), "--prescribe", "codeine", "--no-fetch",
                     "--output", str(out)]) == 0
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "bundled DDInter subset" in report and "not live CPIC and DGIdb" in report


class _FakeResponse:
    def __init__(self, body):
        self.body = body

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def read(self):
        return self.body


def test_fetch_ddinter_downloads_missing_files_only(tmp_path):
    asked = []

    def opener(request, timeout):
        asked.append(request.full_url)
        return _FakeResponse(b"DDInterID_A,Drug_A,DDInterID_B,Drug_B,Level")

    (tmp_path / "code_A.csv").write_text("DDInterID_A,Drug_A,DDInterID_B,Drug_B,Level", encoding="utf-8")
    files = pgx.fetch_ddinter(tmp_path, opener=opener)
    assert [f.name for f in files] == [f"code_{c}.csv" for c in pgx.DDINTER_CODES]
    assert len(asked) == 13 and all(u.startswith("https://ddinter.scbdd.com/") for u in asked)


def test_fetch_ddinter_rejects_a_page_that_is_not_the_csv(tmp_path):
    with pytest.raises(ValueError, match="expected CSV"):
        pgx.fetch_ddinter(tmp_path, opener=lambda request, timeout: _FakeResponse(b"<html>error</html>"))
    assert not list(tmp_path.glob("code_*.csv"))


# ---- live drug-gene evidence (CPIC, DGIdb)

def _evidence(cpic, dgidb=None):
    return pgx.Evidence(cpic=cpic, dgidb=dgidb or {}, label="test evidence", captured="2026-12-06")


def test_genotype_alert_needs_a_cpic_pair():
    """No CPIC level A or B pair for clopidogrel and CYP2C19 in the evidence: no genotype alert."""
    p = patient([], result("CYP2C19", "PM"), ["ACS_PCI"])
    out = pgx.evaluate(p, "clopidogrel", evidence=_evidence({"clopidogrel": {"pairs": {}, "recommendations": []}}))
    assert out["findings"] == [] and out["cpic_unconfirmed"] == ["clopidogrel and CYP2C19"]


def test_level_c_pair_raises_no_genotype_alert():
    level_c = {"clopidogrel": {"pairs": {"CYP2C19": {"cpiclevel": "C"}}, "recommendations": []}}
    out = pgx.evaluate(patient([], result("CYP2C19", "PM")), "clopidogrel", evidence=_evidence(level_c))
    assert out["findings"] == []


def test_recommendation_text_is_read_from_cpic():
    """The advice is CPIC's text from the evidence, not text stored in the skill."""
    rec = {"phenotypes": {"CYP2D6": "Poor Metabolizer"}, "lookupkey": {"CYP2D6": "0.0"}, "classification": "Strong",
           "population": "general", "drugrecommendation": "TEXT AS CPIC RETURNS IT"}
    ev = _evidence({"codeine": {"pairs": {"CYP2D6": {"cpiclevel": "A", "guidelinename": "G", "guidelineurl": "u"}},
                                "recommendations": [rec, dict(rec, lookupkey={"CYP2D6": "0.25"})]}})
    f = pgx.evaluate(patient([], result("CYP2D6", "PM")), "codeine", evidence=ev)["findings"][0]
    assert f.advice == "CPIC (Strong): TEXT AS CPIC RETURNS IT" and f.source == ("CPIC: G, level A", "u")


def test_snapshot_advice_matches_cpic_for_hla_b():
    f = pgx.evaluate(patient([], {"HLA-B*57:01": {"result": "positive"}}), "abacavir")["findings"][0]
    assert f.tier == "critical" and f.advice == "CPIC (Strong): Abacavir is not recommended"


def test_unruled_cpic_pairs_are_listed_not_alerted():
    out = pgx.evaluate(patient(["atorvastatin"]), "codeine")
    assert {"drug": "atorvastatin", "gene": "SLCO1B1"}.items() <= out["cpic_other"][0].items()
    assert all(f.gene != "SLCO1B1" for f in out["findings"])


def test_fetch_cpic_sends_drug_names_only():
    asked = []
    pairs = [{"drugname": "codeine", "genesymbol": "CYP2D6", "cpiclevel": "A", "guidelinename": "G",
              "guidelineurl": "u", "pgxtesting": None}]
    recs = [{"drugname": "codeine", "phenotypes": {}, "lookupkey": {}, "classification": "Strong",
             "population": "general", "drugrecommendation": "x"}]

    def opener(request, timeout):
        asked.append(request.full_url)
        return _FakeResponse(json.dumps(pairs if "pair_view" in request.full_url else recs).encode())

    out = pgx.fetch_cpic(["codeine", "acetylsalicylic acid"], opener=opener)
    assert out["codeine"]["pairs"]["CYP2D6"]["cpiclevel"] == "A" and len(out["codeine"]["recommendations"]) == 1
    assert out["acetylsalicylic acid"] == {"pairs": {}, "recommendations": []}
    assert all(u.startswith("https://api.cpicpgx.org/v1/") for u in asked)
    assert all("in.(%22acetylsalicylic%20acid%22,%22codeine%22)" in u for u in asked)


def test_fetch_dgidb_merges_drug_forms():
    body = {"data": {"d0": {"nodes": [
        {"interactions": [{"gene": {"name": "CYP2D6"}, "sources": [{"sourceDbName": "FDA"}]}]},
        {"interactions": [{"gene": {"name": "CYP2D6"}, "sources": [{"sourceDbName": "ClinPGx"}]}]}]}}}
    sent = []

    def opener(request, timeout):
        sent.append(json.loads(request.data))
        return _FakeResponse(json.dumps(body).encode())

    assert pgx.fetch_dgidb(["codeine"], opener=opener) == {"codeine": {"CYP2D6": ["ClinPGx", "FDA"]}}
    assert '"CODEINE"' in sent[0]["query"]


def test_dgidb_errors_are_raised():
    with pytest.raises(ValueError, match="DGIdb"):
        pgx.fetch_dgidb(["codeine"], opener=lambda r, timeout: _FakeResponse(b'{"errors": [{}]}'))


def test_main_queries_live_sources_by_default(tmp_path, monkeypatch):
    called = []
    monkeypatch.setattr(pgx, "fetch_ddinter", lambda folder: [])
    monkeypatch.setattr(pgx, "ddinter_files", lambda folder: [])
    subset = pgx.demo_ddinter()
    monkeypatch.setattr(pgx.DDInter, "load", staticmethod(lambda files: subset))
    monkeypatch.setattr(pgx, "fetch_evidence", lambda drugs: called.append(sorted(drugs)) or pgx.snapshot_evidence())
    assert pgx.main(["--input", str(SKILL_DIR / "demo_patient.json"), "--prescribe", "codeine",
                     "--output", str(tmp_path / "o")]) == 0
    assert called == [["atorvastatin", "codeine", "omeprazole"]]  # drug names only


def _stub_ddinter(monkeypatch):
    monkeypatch.setattr(pgx, "fetch_ddinter", lambda folder: [])
    monkeypatch.setattr(pgx, "ddinter_files", lambda folder: [])
    subset = pgx.demo_ddinter()
    monkeypatch.setattr(pgx.DDInter, "load", staticmethod(lambda files: subset))


def _no_network(monkeypatch):
    def down(*args, **kwargs):
        raise OSError("no network")

    monkeypatch.setattr(pgx, "fetch_ddinter", down)
    monkeypatch.setattr(pgx, "fetch_evidence", down)
    monkeypatch.setattr(pgx.urllib.request, "urlopen", down)


def test_main_falls_back_to_the_snapshot_when_cpic_cannot_be_reached(tmp_path, monkeypatch, capsys):
    def down(drugs):
        raise OSError("no network")

    _stub_ddinter(monkeypatch)
    monkeypatch.setattr(pgx, "fetch_evidence", down)
    out = tmp_path / "o"
    assert pgx.main(["--input", str(SKILL_DIR / "demo_patient.json"), "--prescribe", "codeine",
                     "--output", str(out)]) == 0
    snap = pgx.snapshot_evidence()
    warning = f"Could not reach CPIC or DGIdb (no network); used the bundled snapshot captured {snap.captured}."
    assert warning in capsys.readouterr().out
    assert warning in (out / "report.md").read_text(encoding="utf-8")
    summary = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
    assert warning in summary["warnings"]
    assert summary["drug_gene_evidence"] == snap.label


def test_main_runs_with_no_network_at_all(tmp_path, monkeypatch, capsys):
    _no_network(monkeypatch)
    monkeypatch.setenv("CLAWBIO_DDINTER_DIR", str(tmp_path / "cache"))
    monkeypatch.setattr(pgx, "DDINTER_CACHE", tmp_path / "cache")
    out = tmp_path / "o"
    assert pgx.main(["--input", str(SKILL_DIR / "demo_patient.json"), "--prescribe", "clopidogrel",
                     "--output", str(out)]) == 0
    shown = capsys.readouterr().out
    assert "Could not download DDInter (no network)" in shown and "Could not reach CPIC or DGIdb" in shown
    summary = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
    assert summary["verdict"].startswith("FLAGGED")
    assert len(summary["warnings"]) == 2


def test_did_you_mean_lists_close_names_and_is_never_the_reading(monkeypatch):
    kb = pgx.load_kb()
    assert pgx.did_you_mean("clopidogrl", kb) == ["clopidogrel"]
    assert pgx.did_you_mean("Plavx 75 mg", kb)[0] == "clopidogrel"  # a brand name shows its knowledge-base drug
    assert pgx.did_you_mean("ome", kb)[0] == "omeprazole"  # names starting with the text come first
    assert len(pgx.did_you_mean("pro", kb)) <= 3
    assert pgx.did_you_mean("liraglutide", kb) == []
    out = pgx.evaluate(patient(["omeprazole"], result("CYP2C19", "PM")), "clopidogrl")
    assert out["draft"] is None and out["findings"] == []  # not read as clopidogrel
    assert pgx.verdict(out) == "UNKNOWN DRUG"
    assert out["did_you_mean"] == ["clopidogrel"]


def test_did_you_mean_reaches_stdout_report_and_result_json(tmp_path, capsys):
    out = tmp_path / "o"
    assert pgx.main(["--input", str(SKILL_DIR / "demo_patient.json"), "--prescribe", "clopidogrl", "--no-fetch",
                     "--output", str(out)]) == 0
    assert "Did you mean: clopidogrel" in capsys.readouterr().out
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "Did you mean: clopidogrel?" in report and "not used as the reading" in report
    summary = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
    assert summary["did_you_mean"] == ["clopidogrel"] and summary["prescribed"] is None


def test_real_drug_without_a_rule_is_said_plainly():
    out = pgx.evaluate(patient(["clopidogrel"], result("CYP2C19", "PM")), "liraglutide", confirmed={
        "liraglutide": pgx.RXNAV_SOURCE})
    assert out["draft"] == "liraglutide" and out["rule_status"] == "none"
    assert pgx.verdict(out) == "NO PGX RULE"
    kb = pgx.load_kb()
    report = pgx.render_report(patient(["clopidogrel"]), "liraglutide", out, kb, pgx.demo_ddinter(), "x")
    assert "real drug name but this skill has no drug-gene rule for it, so no genotype check was done" in report
    assert "not a statement that the drug is safe" in report and "RxNav" in report


def test_rxnav_lookup_sends_the_drug_name_only():
    seen = []

    def opener(request, timeout):
        seen.append(request.full_url)
        return _FakeResponse(b'{"idGroup": {"rxnormId": ["475968"]}}')

    assert pgx.rxnav_knows("Liraglutide 1.8 mg", opener=opener)
    assert seen == [f"{pgx.RXNAV_URL}?name=liraglutide&search=1"]
    assert not pgx.rxnav_knows("zzzdrug", opener=lambda r, timeout: _FakeResponse(b'{"idGroup": {}}'))

    def down(request, timeout):
        raise OSError("no network")

    assert not pgx.rxnav_knows("liraglutide", opener=down)


def test_main_asks_rxnav_only_for_names_it_cannot_read(tmp_path, monkeypatch):
    asked = []
    _stub_ddinter(monkeypatch)
    monkeypatch.setattr(pgx, "fetch_evidence", lambda drugs: pgx.snapshot_evidence())
    monkeypatch.setattr(pgx, "rxnav_knows", lambda name: asked.append(name) or name == "liraglutide")
    out = tmp_path / "o"
    assert pgx.main(["--input", str(SKILL_DIR / "demo_patient.json"), "--prescribe", "liraglutide",
                     "--output", str(out)]) == 0
    assert pgx.main(["--input", str(SKILL_DIR / "demo_patient.json"), "--prescribe", "codeine",
                     "--output", str(tmp_path / "p")]) == 0
    assert asked == ["liraglutide"]
    summary = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
    assert summary["verdict"] == "NO PGX RULE" and summary["drug_gene_rule"] is False
    assert summary["drug_name_recognised_by"] == pgx.RXNAV_SOURCE


def test_rifampin_is_checked_only_as_an_inducer_and_says_so():
    out = pgx.evaluate(patient(["tacrolimus"]), "rifampin")
    assert out["rule_status"] == "modulator"
    report = pgx.render_report(patient(["tacrolimus"]), "rifampin", out, pgx.load_kb(), pgx.demo_ddinter(), "x")
    assert "no drug-gene rule of its own" in report and "CYP2C19, CYP3A" in report
    assert "not a statement that the drug is safe" in report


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
      "uuid": "413755a0-483c-550c-80a1-ba0dc846cf60",
      "summary": "Clopidogrel: activation reduced in a CYP2C19 IM",
      "indicator": "warning",
      "detail": "**Mechanism:** the CYP2C19 enzyme activates clopidogrel. Expected effect: decreased active drug.\\n\\n**Genotype:** CYP2C19 baseline phenotype IM; effective phenotype with current medicines IM.\\n\\n- omeprazole: weak CYP2C19 modulator in the FDA table, not counted\\n\\n- Phenoconversion here is this skill's rule of thumb, not a guideline rule: a strong inhibitor in the FDA table makes the patient a functional poor metabolizer, a moderate one moves the phenotype one step, and weak ones are not counted.\\n\\n**Recommendation:** CPIC (Strong, CVI ACS PCI): Avoid standard dose (75 mg) clopidogrel if possible. Use prasugrel or ticagrelor at standard dose if no contraindication.\\n\\n**Guideline:** [CPIC: CYP2C19 and Clopidogrel, level A](https://www.clinpgx.org/guideline/PA166251443)\\n\\n**DGIdb cross-check:** DGIdb lists clopidogrel and CYP2C19 (sources: DTC, Drug Repurposing Hub, FDA).\\n\\n_Advisory only. Knowledge base pgx-kb-0.2.0; drug-gene evidence: CPIC and DGIdb snapshot bundled with the skill (captured 2026-12-06)._",
      "source": {
        "label": "ClawBio pgx-prescription-checker (KB pgx-kb-0.2.0, CPIC, DGIdb, DDInter)",
        "url": "https://cpicpgx.org/"
      },
      "suggestions": [
        {
          "label": "Replace with prasugrel (CPIC: if no contraindication)",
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
          "label": "Replace with ticagrelor (CPIC: if no contraindication)",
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
    },
    {
      "uuid": "4a85e06e-35fa-53b9-a865-9d0033e67cde",
      "summary": "Clopidogrel + Omeprazole: DDInter interaction, graded Major",
      "indicator": "warning",
      "detail": "**Drug-drug:** [DDInter Major (DDInter413 + DDInter1340)](https://ddinter.scbdd.com/). See DDInter for its description and management advice.\\n\\n_Advisory only. Knowledge base pgx-kb-0.2.0; drug-gene evidence: CPIC and DGIdb snapshot bundled with the skill (captured 2026-12-06)._",
      "source": {
        "label": "ClawBio pgx-prescription-checker (KB pgx-kb-0.2.0, CPIC, DGIdb, DDInter)",
        "url": "https://cpicpgx.org/"
      },
      "suggestions": [
        {
          "label": "Review omeprazole: consider pantoprazole (FDA Plavix (clopidogrel) label, section 7: pantoprazole had less effect on clopidogrel's antiplatelet activity than omeprazole)",
          "actions": []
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
    },
    {
      "uuid": "dd58d9ab-abac-51d1-9d43-1cbe383e666e",
      "summary": "Clopidogrel + Atorvastatin: DDInter interaction, graded Moderate",
      "indicator": "info",
      "detail": "**Drug-drug:** [DDInter Moderate (DDInter133 + DDInter413)](https://ddinter.scbdd.com/). See DDInter for its description and management advice.\\n\\n_Advisory only. Knowledge base pgx-kb-0.2.0; drug-gene evidence: CPIC and DGIdb snapshot bundled with the skill (captured 2026-12-06)._",
      "source": {
        "label": "ClawBio pgx-prescription-checker (KB pgx-kb-0.2.0, CPIC, DGIdb, DDInter)",
        "url": "https://cpicpgx.org/"
      },
      "suggestions": [],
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

## Verdict: FLAGGED (WARNING)


### WARNING: Clopidogrel: activation reduced in a CYP2C19 IM

Type: drug-gene

**Mechanism:** the CYP2C19 enzyme activates clopidogrel. Expected effect: decreased active drug.

**Genotype:** CYP2C19 baseline phenotype IM; effective phenotype with current medicines IM.

- omeprazole: weak CYP2C19 modulator in the FDA table, not counted

- Phenoconversion here is this skill's rule of thumb, not a guideline rule: a strong inhibitor in the FDA table makes the patient a functional poor metabolizer, a moderate one moves the phenotype one step, and weak ones are not counted.

**Recommendation:** CPIC (Strong, CVI ACS PCI): Avoid standard dose (75 mg) clopidogrel if possible. Use prasugrel or ticagrelor at standard dose if no contraindication.

**Guideline:** [CPIC: CYP2C19 and Clopidogrel, level A](https://www.clinpgx.org/guideline/PA166251443)

**DGIdb cross-check:** DGIdb lists clopidogrel and CYP2C19 (sources: DTC, Drug Repurposing Hub, FDA).

_Advisory only. Knowledge base pgx-kb-0.2.0; drug-gene evidence: CPIC and DGIdb snapshot bundled with the skill (captured 2026-12-06)._

Suggestions:
- Replace with prasugrel (CPIC: if no contraindication)
- Replace with ticagrelor (CPIC: if no contraindication)

### WARNING: Clopidogrel + Omeprazole: DDInter interaction, graded Major

Type: drug-drug

**Drug-drug:** [DDInter Major (DDInter413 + DDInter1340)](https://ddinter.scbdd.com/). See DDInter for its description and management advice.

_Advisory only. Knowledge base pgx-kb-0.2.0; drug-gene evidence: CPIC and DGIdb snapshot bundled with the skill (captured 2026-12-06)._

Suggestions:
- Review omeprazole: consider pantoprazole (FDA Plavix (clopidogrel) label, section 7: pantoprazole had less effect on clopidogrel's antiplatelet activity than omeprazole)

### INFO: Clopidogrel + Atorvastatin: DDInter interaction, graded Moderate

Type: drug-drug

**Drug-drug:** [DDInter Moderate (DDInter133 + DDInter413)](https://ddinter.scbdd.com/). See DDInter for its description and management advice.

_Advisory only. Knowledge base pgx-kb-0.2.0; drug-gene evidence: CPIC and DGIdb snapshot bundled with the skill (captured 2026-12-06)._

## CPIC pairs with no rule in this skill

CPIC and DGIdb snapshot bundled with the skill (captured 2026-12-06) lists these level A or B pairs for the medicines above. This skill has no rule for them, so they raise no alert; check the guideline against the patient's results.

- omeprazole and CYP2C19: CPIC level A, [CYP2C19 and Proton Pump Inhibitors](https://www.clinpgx.org/guideline/PA166251441)
- atorvastatin and SLCO1B1: CPIC level A, [SLCO1B1, ABCG2, CYP2C9, and Statins](https://www.clinpgx.org/guideline/PA166264281)

## Data used

- Knowledge base pgx-kb-0.2.0 (checked 2026-12-06): 17 drugs, 3 drug-gene roles, 2 HLA allele rules
- Drug-gene evidence: CPIC and DGIdb snapshot bundled with the skill (captured 2026-12-06). A genotype alert needs CPIC (api.cpicpgx.org) to list the pair at level A or B, and its recommendation text is CPIC's, word for word. DGIdb (dgidb.org) is shown as a cross-check and raises no alert. Only drug names are sent.
- HLA screening: FDA Ziagen and Tegretol labels
- Inhibitor and inducer strengths: [FDA Drug Development and Drug Interactions: Table of Substrates, Inhibitors and Inducers](https://www.fda.gov/drugs/drug-interactions-labeling/healthcare-professionals-fdas-examples-drugs-interact-cyp-enzymes-and-transporter-systems)
- Drug-drug grades: DDInter subset bundled with the skill (captured 2026-12-05): 1 file(s), 126 drug pairs; [DDInter](https://ddinter.scbdd.com/), CC BY-NC-SA 4.0. DDInter Major is shown as warning, Moderate and ungraded as info; Minor is not shown.

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "pgx-prescription-checker",
  "version": "0.2.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:34c304a8e7dfa5f6710fd0eeddb79d77d2df069c229f6972e54c16c9ddd45881",
  "datasets": [
    {
      "namespace": "https://api.cpicpgx.org/v1",
      "name": "cpic-api (snapshot)",
      "version": "2026-12-06"
    },
    {
      "namespace": "https://ddinter.scbdd.com",
      "name": "ddinter-download (pgx subset)",
      "version": "2026-12-05"
    },
    {
      "namespace": "https://dgidb.org/api/graphql",
      "name": "dgidb-graphql (snapshot)",
      "version": "2026-12-06"
    },
    {
      "namespace": "https://www.fda.gov",
      "name": "fda-cyp-inhibitor-inducer-table",
      "version": "2026-12-06"
    }
  ],
  "summary": {
    "verdict": "FLAGGED (WARNING)",
    "prescribed": "clopidogrel",
    "n_findings": 3,
    "top_tier": "warning",
    "unrecognized": [],
    "did_you_mean": [],
    "drug_gene_rule": true,
    "drug_gene_rule_status": "rule",
    "drug_name_recognised_by": null,
    "no_ddinter_record": [],
    "drug_gene_evidence": "CPIC and DGIdb snapshot bundled with the skill (captured 2026-12-06)",
    "cpic_unconfirmed": [],
    "cpic_pairs_without_rule": [
      {
        "drug": "omeprazole",
        "gene": "CYP2C19",
        "cpiclevel": "A",
        "guideline": "CYP2C19 and Proton Pump Inhibitors",
        "url": "https://www.clinpgx.org/guideline/PA166251441"
      },
      {
        "drug": "atorvastatin",
        "gene": "SLCO1B1",
        "cpiclevel": "A",
        "guideline": "SLCO1B1, ABCG2, CYP2C9, and Statins",
        "url": "https://www.clinpgx.org/guideline/PA166264281"
      }
    ],
    "warnings": []
  },
  "data": {
    "findings": [
      {
        "kind": "drug-gene",
        "pair": [
          "clopidogrel"
        ],
        "substrate": "clopidogrel",
        "modulator": null,
        "gene": "CYP2C19",
        "role": "activation",
        "effect": null,
        "strength": null,
        "ddi": null,
        "inferred": false,
        "actionable": true,
        "state": "known",
        "state_reason": null,
        "baseline": "IM",
        "effective": "IM",
        "forced": false,
        "direction": "decreased",
        "tier": "warning",
        "notes": [
          "omeprazole: weak CYP2C19 modulator in the FDA table, not counted",
          "Phenoconversion here is this skill's rule of thumb, not a guideline rule: a strong inhibitor in the FDA table makes the patient a functional poor metabolizer, a moderate one moves the phenotype one step, and weak ones are not counted."
        ],
        "advice": "CPIC (Strong, CVI ACS PCI): Avoid standard dose (75 mg) clopidogrel if possible. Use prasugrel or ticagrelor at standard dose if no contraindication.",
        "source": [
          "CPIC: CYP2C19 and Clopidogrel, level A",
          "https://www.clinpgx.org/guideline/PA166251443"
        ]
      },
      {
        "kind": "drug-drug",
        "pair": [
          "clopidogrel",
          "omeprazole"
        ],
        "substrate": null,
        "modulator": null,
        "gene": null,
        "role": null,
        "effect": null,
        "strength": null,
        "ddi": {
          "level": "Major",
          "ids": [
            "DDInter413",
            "DDInter1340"
          ]
        },
        "inferred": false,
        "actionable": false,
        "state": null,
        "state_reason": null,
        "baseline": null,
        "effective": null,
        "forced": false,
        "direction": null,
        "tier": "warning",
        "notes": [],
        "advice": null,
        "source": null
      },
      {
        "kind": "drug-drug",
        "pair": [
          "clopidogrel",
          "atorvastatin"
        ],
        "substrate": null,
        "modulator": null,
        "gene": null,
        "role": null,
        "effect": null,
        "strength": null,
        "ddi": {
          "level": "Moderate",
          "ids": [
            "DDInter133",
            "DDInter413"
          ]
        },
        "inferred": false,
        "actionable": false,
        "state": null,
        "state_reason": null,
        "baseline": null,
        "effective": null,
        "forced": false,
        "direction": null,
        "tier": "info",
        "notes": [],
        "advice": null,
        "source": null
      }
    ]
  }
}\
"""})
