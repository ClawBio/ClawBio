"""Tests for pgx-prescription-checker.

Scenarios S1-S13 come from the hackathon team's PGx-DDI CDS prototype. Their expected
results were re-derived for a drug-gene check only (drug-drug is prescription-checker's
job): FDA inhibitor strengths (omeprazole is weak for CYP2C19) and CPIC text. Drug-gene evidence comes from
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


# (id, drug, current medicines, genotype, indications, verdict, top finding as (kind, tier, effective) or None)
SCENARIOS = [
    ("S1", "omeprazole", ["clopidogrel"], {}, (), "GENOTYPE NEEDED", None),
    ("S2", "omeprazole", ["clopidogrel"], result("CYP2C19", "NM"), (), "FLAGGED (INFO)",
     ("cpic", "info", "Normal Metabolizer")),
    ("S3", "omeprazole", ["clopidogrel"], result("CYP2C19", "IM"), (), "FLAGGED (INFO)",
     ("cpic", "info", "Intermediate Metabolizer")),
    ("S4", "omeprazole", ["clopidogrel"], result("CYP2C19", "PM"), ("ACS_PCI",), "FLAGGED (INFO)",
     ("cpic", "info", "Poor Metabolizer")),
    ("S5", "clopidogrel", ["omeprazole"], result("CYP2C19", None, "*1/*2"), ("ACS_PCI",), "FLAGGED (WARNING)",
     ("drug-gene", "warning", "IM")),
    ("S6", "pantoprazole", ["clopidogrel"], result("CYP2C19", "PM"), (), "FLAGGED (INFO)",
     ("cpic", "info", "Poor Metabolizer")),
    ("S7", "omeprazole", ["clopidogrel"], result("CYP2C19", structured=False, reason="free text"), (),
     "GENOTYPE NEEDED", None),
    ("S8", "paroxetine", ["codeine"], {}, (), "FLAGGED (CRITICAL)", ("drug-drug-gene", "critical", "PM")),
    ("S9", "sertraline", ["codeine"], result("CYP2D6", "PM"), (), "GENOTYPE NEEDED", None),
    ("S10", "fluoxetine", ["codeine"], {}, (), "FLAGGED (CRITICAL)", ("drug-drug-gene", "critical", "PM")),
    ("S11", "rifampin", ["tacrolimus"], {}, (), "FLAGGED (INFO)", ("drug-drug-gene", "info", None)),
    ("S12", "Prilosec 20 mg", ["Plavix 75 mg"], result("CYP2C19", "PM"), (), "FLAGGED (INFO)",
     ("cpic", "info", "Poor Metabolizer")),
    ("S13", "zzzdrug", ["clopidogrel"], {}, (), "UNKNOWN DRUG", None),
]


@pytest.mark.parametrize("name,draft,meds,genes,ind,verdict,first", SCENARIOS, ids=[s[0] for s in SCENARIOS])
def test_prototype_scenarios(name, draft, meds, genes, ind, verdict, first):
    out = pgx.evaluate(patient(meds, genes, ind), draft)
    assert pgx.verdict(out) == verdict
    f = out["findings"][0] if out["findings"] else None
    assert ((f.kind, f.tier, f.effective) if f else None) == first
    assert all(f.kind != "drug-drug" for f in out["findings"])


def test_unrecognized_drug_is_reported_not_cleared():
    out = pgx.evaluate(patient(["clopidogrel"]), "zzzdrug")
    assert pgx.verdict(out) == "UNKNOWN DRUG"
    assert out["unrecognized"] == ["zzzdrug"]


# ---- drug-gene with no interacting medicine (the doctor's drug against the genotype alone)

@pytest.mark.parametrize("phenotype,kind,tier", [("PM", "drug-gene", "critical"), ("IM", "drug-gene", "warning"),
                                                 ("NM", "cpic", "info"), ("RM", "cpic", "info"),
                                                 ("UM", "cpic", "info")])
def test_clopidogrel_alone_follows_cpic(phenotype, kind, tier):
    """CPIC clopidogrel/CYP2C19 (Lee et al. 2022), ACS/PCI: avoid in PM and IM (both Strong). Other phenotypes get
    CPIC's own text at info level."""
    f = top("clopidogrel", [], result("CYP2C19", phenotype), ["ACS_PCI"])
    assert (f.kind, f.tier) == (kind, tier) and f.advice.startswith("CPIC (")
    if kind == "drug-gene":
        assert "prasugrel" in f.advice


@pytest.mark.parametrize("phenotype,kind,tier", [("PM", "drug-gene", "critical"), ("UM", "drug-gene", "critical"),
                                                 ("IM", "drug-gene", "info"), ("NM", "cpic", "info")])
def test_codeine_alone_follows_cpic(phenotype, kind, tier):
    """CPIC opioids/CYP2D6 (Crews et al. 2021): avoid codeine in PM and UM; labelled dose in IM."""
    f = top("codeine", [], result("CYP2D6", phenotype))
    assert (f.kind, f.tier) == (kind, tier)


def test_codeine_um_warns_of_toxicity_not_lack_of_effect():
    f = top("codeine", [], result("CYP2D6", "UM"))
    assert f.direction == "increased" and "toxicity" in f.advice


def test_no_genotype_asks_for_one_instead_of_clearing_the_drug():
    out = pgx.evaluate(patient([]), "clopidogrel")
    assert out["findings"] == [] and pgx.verdict(out) == "GENOTYPE NEEDED"
    assert out["cpic_genes"][0]["gene"] == "CYP2C19" and out["cpic_genes"][0]["status"] == "no CYP2C19 result"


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
    assert (f.kind, f.tier, f.effective) == ("drug-drug-gene", "critical", "PM")


def test_no_drug_drug_check():
    """Drug-drug interactions are prescription-checker's job: no DDInter, no drug-drug findings."""
    assert not hasattr(pgx, "DDInter") and not hasattr(pgx, "fetch_ddinter")
    out = pgx.evaluate(patient(["Atorvastatin 80 mg", "ibuprofen"], result("CYP2C19", "IM")), "clopidogrel")
    assert all(f.substrate == "clopidogrel" for f in out["findings"])
    assert out["unrecognized"] == ["ibuprofen"]  # not a CPIC or knowledge-base drug, so not read offline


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
    acs = pgx.evaluate(patient(["omeprazole"], result("CYP2C19", "PM"), ["ACS_PCI"]), "clopidogrel", draft_id="req-1")
    labels = lambda out: " ".join(s["label"] for c in out["cards"] for s in c["suggestions"])  # noqa: E731
    assert "prasugrel" not in labels(no_ind)
    assert "Replace with prasugrel" in labels(acs) and "pantoprazole" not in labels(acs)
    swap = acs["cards"][0]["suggestions"][0]
    assert [a["type"] for a in swap["actions"]] == ["delete", "create"]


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


def test_no_fetch_run_warns_about_the_snapshot(tmp_path):
    out = tmp_path / "o"
    assert pgx.main(["--input", str(SKILL_DIR / "demo_patient.json"), "--prescribe", "codeine", "--no-fetch",
                     "--output", str(out)]) == 0
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "not live CPIC and DGIdb" in report and "prescription-checker" in report


class _FakeResponse:
    def __init__(self, body):
        self.body = body

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def read(self):
        return self.body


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


def test_unruled_cpic_pairs_of_other_medicines_are_listed_not_alerted():
    out = pgx.evaluate(patient(["atorvastatin"], result("SLCO1B1", "Poor Function")), "codeine")
    assert {"drug": "atorvastatin", "gene": "SLCO1B1"}.items() <= out["cpic_other"][0].items()
    assert all(f.gene != "SLCO1B1" for f in out["findings"])


def test_generic_cpic_match_quotes_cpic_at_info_level():
    """A CPIC level A or B pair with no hand-checked rule: CPIC's text for the patient's phenotype, at info."""
    rec = {"phenotypes": {"GENEX": "Poor Function"}, "lookupkey": {}, "classification": "Moderate",
           "population": "general", "drugrecommendation": "CPIC TEXT FOR POOR FUNCTION"}
    other = dict(rec, phenotypes={"GENEX": "Normal Function"}, drugrecommendation="NOT THIS ONE")
    ev = _evidence({"newdrug": {"pairs": {"GENEX": {"cpiclevel": "B", "guidelinename": "G", "guidelineurl": "u"}},
                                "recommendations": [rec, other]}})
    out = pgx.evaluate(patient([], result("GENEX", "Poor Function (inferred)")), "Newdrug 10 mg", evidence=ev)
    assert out["draft"] == "newdrug" and out["rule_status"] == "cpic"
    [f] = out["findings"]
    assert (f.kind, f.tier, f.gene, f.effective) == ("cpic", "info", "GENEX", "Poor Function")
    assert f.advice == "CPIC (Moderate): CPIC TEXT FOR POOR FUNCTION" and f.source == ("CPIC: G, level B", "u")
    assert out["cards"][0]["suggestions"] == []  # the skill adds nothing of its own


def test_generic_cpic_match_needs_every_gene_of_the_row():
    rec = {"phenotypes": {"GENEX": "Poor Function", "GENEY": "Normal Metabolizer"}, "lookupkey": {},
           "classification": "Strong", "population": "general", "drugrecommendation": "TWO-GENE TEXT"}
    ev = _evidence({"newdrug": {"pairs": {g: {"cpiclevel": "A"} for g in ("GENEX", "GENEY")},
                                "recommendations": [rec]}})
    out = pgx.evaluate(patient([], result("GENEX", "Poor Function")), "newdrug", evidence=ev)
    assert out["findings"] == [] and pgx.verdict(out) == "GENOTYPE NEEDED"
    both = {**result("GENEX", "Poor Function"), **result("GENEY", "NM")}
    out = pgx.evaluate(patient([], both), "newdrug", evidence=ev)
    assert [f.gene for f in out["findings"]] == ["GENEX", "GENEY"]


def test_cpic_snapshot_without_the_drug_is_said(tmp_path, capsys, monkeypatch):
    snap = pgx.snapshot_evidence()
    monkeypatch.setattr(pgx, "snapshot_evidence", lambda: pgx.Evidence(
        {k: v for k, v in snap.cpic.items() if k != "codeine"}, snap.dgidb, snap.label, snap.captured))
    out = tmp_path / "o"
    assert pgx.main(["--input", str(SKILL_DIR / "demo_patient.json"), "--prescribe", "codeine", "--no-fetch",
                     "--output", str(out)]) == 0
    assert "The bundled CPIC snapshot does not cover codeine" in capsys.readouterr().out
    assert "does not cover codeine, so CPIC was not checked" in (out / "report.md").read_text(encoding="utf-8")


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
    monkeypatch.setattr(pgx, "fetch_evidence", lambda drugs: called.append(sorted(drugs)) or pgx.snapshot_evidence())
    assert pgx.main(["--input", str(SKILL_DIR / "demo_patient.json"), "--prescribe", "codeine",
                     "--output", str(tmp_path / "o")]) == 0
    assert called == [["atorvastatin", "codeine", "omeprazole"]]  # drug names only


def _no_network(monkeypatch):
    def down(*args, **kwargs):
        raise OSError("no network")

    monkeypatch.setattr(pgx, "fetch_evidence", down)
    monkeypatch.setattr(pgx.urllib.request, "urlopen", down)


def test_main_falls_back_to_the_snapshot_when_cpic_cannot_be_reached(tmp_path, monkeypatch, capsys):
    def down(drugs):
        raise OSError("no network")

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
    out = tmp_path / "o"
    assert pgx.main(["--input", str(SKILL_DIR / "demo_patient.json"), "--prescribe", "clopidogrel",
                     "--output", str(out)]) == 0
    shown = capsys.readouterr().out
    assert "Could not reach CPIC or DGIdb" in shown
    summary = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
    assert summary["verdict"].startswith("FLAGGED")
    assert len(summary["warnings"]) == 1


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
    report = pgx.render_report(patient(["clopidogrel"]), "liraglutide", out, kb)
    assert "this skill has no drug-gene rule for it, so no genotype check was done" in report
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
    report = pgx.render_report(patient(["tacrolimus"]), "rifampin", out, pgx.load_kb())
    assert "no drug-gene rule of its own" in report and "CYP2C19, CYP3A" in report
    assert "not a statement that the drug is safe" in report


# ---- genotype files (pharmgx-reporter)

PHARMGX_DEMO = SKILL_DIR.parent / "pharmgx-reporter" / "demo_patient.txt"


def test_genotype_file_is_called_by_pharmgx_reporter():
    pgx_entries = pgx.profiles_to_pgx(pgx.genotype_profiles(PHARMGX_DEMO))
    assert pgx_entries["CYP2C9"] == {"diplotype": "*1/*2", "phenotype": "Intermediate Metabolizer",
                                     "source": "pharmgx-reporter"}
    # The demo file has both *2 and *17 SNPs: pharmgx-reporter calls it indeterminate, and so does this skill.
    assert pgx_entries["CYP2C19"]["structured"] is False
    assert pgx_entries["CYP2C19"]["reason"].startswith("pharmgx-reporter: Indeterminate (phase ambiguity")


def test_not_tested_is_unknown_and_indeterminate_is_unusable():
    entries = pgx.profiles_to_pgx({"CYP2D6": {"diplotype": "NOT_TESTED", "phenotype": "Indeterminate (not genotyped)"},
                                   "TPMT": {"diplotype": "*1/*1 (2/3 SNPs tested)",
                                            "phenotype": "Indeterminate (incomplete coverage: 2/3 SNPs tested)"},
                                   "CYP2C19": {"diplotype": "*2/*2", "phenotype": "Poor Metabolizer"}})
    assert "CYP2D6" not in entries
    assert entries["TPMT"]["structured"] is False and "incomplete coverage" in entries["TPMT"]["reason"]
    p = patient([], entries)
    assert pgx.genotype_state(p, "CYP2C19", pgx.load_kb())[:2] == ("known", "PM")
    assert pgx.genotype_state(p, "TPMT", pgx.load_kb())[0] == "unusable"


class _FakeReporter:
    GENE_DEFS = {"CYP2C19": {}, "UGT1A1": {}}

    def __init__(self, build):
        self.build = build

    def parse_file(self, path):
        return "23andme", 3, {"rs4244285": {"genotype": "AA"}}, self.build

    def call_diplotype(self, gene, snps):
        return "*2/*2"

    def call_phenotype(self, gene, diplotype):
        return "Poor Metabolizer"


def test_genotype_file_post_processing_matches_pharmgx_reporter():
    calls = pgx.genotype_profiles("x.txt", _FakeReporter("GRCh37"))
    assert calls["CYP2C19"]["phenotype"] == "Poor Metabolizer"
    assert calls["UGT1A1"]["phenotype"] == "Indeterminate (rs8175347 not tested)"
    unknown = pgx.genotype_profiles("x.txt", _FakeReporter("unknown_build"))
    assert {c["phenotype"] for c in unknown.values()} == {"Indeterminate (unrecognised reference genome)"}


def test_genotype_file_wins_over_the_patient_json_and_says_so():
    p = patient([], {**result("CYP2C19", None, "*1/*2"), **result("CYP2D6", "NM")})
    warnings = pgx.merge_genotypes(p, {"CYP2C19": {"diplotype": "*2/*2", "phenotype": "Poor Metabolizer",
                                                   "source": "pharmgx-reporter"},
                                       "CYP2D6": {"diplotype": "*1/*1", "phenotype": "Normal Metabolizer",
                                                  "source": "pharmgx-reporter"}})
    assert p.pgx["CYP2C19"]["phenotype"] == "Poor Metabolizer"
    assert len(warnings) == 1 and warnings[0].startswith("CYP2C19: the patient JSON says *1/*2")


def test_main_with_only_a_genotype_file(tmp_path, capsys):
    out = tmp_path / "o"
    assert pgx.main(["--genotypes", str(PHARMGX_DEMO), "--prescribe", "clopidogrel", "--no-fetch",
                     "--output", str(out)]) == 0
    shown = capsys.readouterr().out
    assert "Verdict: GENOTYPE NEEDED" in shown and "phase ambiguity" in shown
    summary = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
    assert summary["genotype_source"] == ["pharmgx-reporter"]
    assert "--genotypes" in (out / "reproducibility" / "commands.sh").read_text(encoding="utf-8")


def test_main_with_a_genotype_file_flags_clopidogrel_for_a_poor_metabolizer(tmp_path, capsys):
    """A CYP2C19 *2/*2 call from a 23andMe file goes through the clopidogrel rule."""
    rows = ["# rsid\tchromosome\tposition\tgenotype", "rs4244285\t10\t96541616\tAA",
            "rs4986893\t10\t96540410\tGG", "rs12248560\t10\t96521657\tCC"]
    raw = tmp_path / "genome.txt"
    raw.write_text("\n".join(rows) + "\n", encoding="utf-8")
    assert pgx.main(["--genotypes", str(raw), "--prescribe", "Plavix 75 mg", "--no-fetch",
                     "--output", str(tmp_path / "o")]) == 0
    shown = capsys.readouterr().out
    assert "Verdict: FLAGGED (CRITICAL)" in shown and "CYP2C19 PM" in shown


def test_main_needs_a_genotype_file_or_patient(tmp_path):
    assert pgx.main(["--prescribe", "codeine", "--output", str(tmp_path / "o")]) == 2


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
        "label": "ClawBio pgx-prescription-checker (KB pgx-kb-0.2.0, CPIC, DGIdb)",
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

## CPIC pairs with no rule in this skill

CPIC and DGIdb snapshot bundled with the skill (captured 2026-12-06) lists these level A or B pairs for the current medicines. They are not the drug being prescribed, so they raise no alert; check the guideline against the patient's results.

- omeprazole and CYP2C19: CPIC level A, [CYP2C19 and Proton Pump Inhibitors](https://www.clinpgx.org/guideline/PA166251441)
- atorvastatin and SLCO1B1: CPIC level A, [SLCO1B1, ABCG2, CYP2C9, and Statins](https://www.clinpgx.org/guideline/PA166264281)

## Data used

- Knowledge base pgx-kb-0.2.0 (checked 2026-12-06): 17 drugs, 3 drug-gene roles, 2 HLA allele rules
- Drug-gene evidence: CPIC and DGIdb snapshot bundled with the skill (captured 2026-12-06). A genotype alert needs CPIC (api.cpicpgx.org) to list the pair at level A or B, and all recommendation text is CPIC's, word for word. A CPIC match with no hand-checked rule behind it is shown at info level. DGIdb (dgidb.org) is shown as a cross-check and raises no alert. Only drug names are sent.
- HLA screening: FDA Ziagen and Tegretol labels
- Inhibitor and inducer strengths: [FDA Drug Development and Drug Interactions: Table of Substrates, Inhibitors and Inducers](https://www.fda.gov/drugs/drug-interactions-labeling/healthcare-professionals-fdas-examples-drugs-interact-cyp-enzymes-and-transporter-systems)
- Genotype calls from a 23andMe or AncestryDNA file are made by the pharmgx-reporter skill on this machine; nothing is sent anywhere.
- Drug-drug interactions are not checked here. Use prescription-checker (ClawBio PR #1087).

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
    "n_findings": 1,
    "top_tier": "warning",
    "unrecognized": [],
    "did_you_mean": [],
    "drug_gene_rule": true,
    "drug_gene_rule_status": "rule",
    "drug_name_recognised_by": null,
    "genotype_source": [
      "patient record"
    ],
    "cpic_snapshot_missing_drug": false,
    "cpic_genes_without_recommendation": [],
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
      }
    ]
  }
}\
"""})
