"""Tests for prescription-checker.

Unit tests build small synthetic DDInter tables in tmp_path. Known-answer tests
use the bundled subset, whose rows are copied unchanged from the DDInter
download (https://ddinter.scbdd.com/download/, captured 2026-12-05).
"""

from __future__ import annotations

import csv
import functools
import importlib.util
import json
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner
from clawbio.common.report import DISCLAIMER

SKILL_DIR = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location("prescription_checker", SKILL_DIR / "prescription_checker.py")
rx = importlib.util.module_from_spec(_SPEC)
sys.modules["prescription_checker"] = rx
_SPEC.loader.exec_module(rx)


@functools.lru_cache(maxsize=1)
def bundled():
    ddi = rx.DDInter.load([rx.DEMO_SUBSET])
    return ddi, rx.load_rules(ddi)


def synthetic(tmp_path, rows):
    path = tmp_path / "code_X.csv"
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(rx.DDINTER_COLUMNS)
        writer.writerows(rows)
    ddi = rx.DDInter.load([path])
    return ddi, rx.load_rules(ddi)


def patient(**fields):
    record = {"patient_id": "T1", "age_years": 50, "current_medications": []}
    record.update(fields)
    return rx.patient_from_dict(record)


def refs(result):
    return {flag.ref for flag in result.flags}


# --- reading drug names -------------------------------------------------------


@pytest.mark.parametrize(
    "written, expected",
    [
        ("Ibuprofen 400mg", ["ibuprofen"]),
        ("Metoprolol succinate 47.5 mg XL tablets", ["metoprolol"]),
        ("Advil", ["ibuprofen"]),
        ("Co-careldopa 25/100", ["levodopa", "carbidopa"]),
        ("Levodopa/carbidopa 100/25 mg", ["levodopa", "carbidopa"]),
        ("Timolol 0.5% eye drops", ["timolol"]),
        ("ibuprofin", ["ibuprofen"]),
        ("Aspirin 75 mg (for AF)", ["acetylsalicylic acid"]),
    ],
)
def test_names_are_read_after_removing_doses_forms_and_salts(written, expected):
    _, rules = bundled()
    assert [name.drug for name in rules.lexicon.resolve(written)] == expected


def test_typo_is_accepted_only_when_exactly_one_name_is_within_two_edits():
    lexicon = rx.Lexicon({"abcdefg", "abcdefh", "qrstuvw"}, {})
    assert lexicon.resolve("qrstuvx")[0].drug == "qrstuvw"
    ambiguous = lexicon.resolve("abcdefk")[0]
    assert ambiguous.drug is None and ambiguous.how.startswith("ambiguous")
    assert lexicon.resolve("abcxyzq")[0].drug is None


# --- drug-drug ----------------------------------------------------------------


@pytest.mark.parametrize(
    "level, expected",
    [("Major", "AVOID"), ("Moderate", "CAUTION"), ("Minor", "MONITOR"), ("Unknown", "REVIEW")],
)
def test_ddinter_severity_maps_to_flag_level(tmp_path, level, expected):
    ddi, rules = synthetic(tmp_path, [("DDInter2", "Drugone", "DDInter1", "Drugtwo", level)])
    result = rx.check(patient(current_medications=["drugtwo"]), ["drugone"], ddi, rules)
    assert [(f.level, f.type, f.ref) for f in result.flags] == [(expected, "drug-drug", "DDInter1 + DDInter2")]


def test_missing_pair_is_reported_as_no_record_never_as_safe(tmp_path):
    rows = [("DDInter1", "Drugone", "DDInter3", "Drugthree", "Minor"), ("DDInter2", "Drugtwo", "DDInter3", "Drugthree", "Minor")]
    ddi, rules = synthetic(tmp_path, rows)
    result = rx.check(patient(current_medications=["drugtwo"]), ["drugone"], ddi, rules)
    assert result.verdict == "NO FLAG FOUND"
    assert result.no_record == [("drugone", "drugtwo")]


def test_unknown_prescribed_name_gives_unknown_drug_verdict():
    ddi, rules = bundled()
    result = rx.check(patient(current_medications=["apixaban"]), ["qqqzzzxxxk"], ddi, rules)
    assert result.verdict == "UNKNOWN DRUG"


def test_ddinter_drug_in_the_names_file_but_not_in_the_loaded_data_is_not_checked_never_unknown():
    ddi, rules = bundled()
    assert "ethosuximide" in rules.ddinter_names and "ethosuximide" not in ddi.names
    result = rx.check(patient(current_medications=["apixaban"]), ["Ethosuximide 250 mg"], ddi, rules)
    assert result.verdict == rx.NOT_CHECKED_VERDICT
    assert result.ddinter_unloaded == ["ethosuximide"]
    assert result.prescribed[0].drug == "ethosuximide"
    text = rx.render_report(patient(), ["ethosuximide"], result, [], [])
    assert "No flag found" not in text and "--ddinter-dir" in text and "ddinter.scbdd.com/download" in text


def test_unread_name_wins_over_not_checked_and_a_flag_wins_over_both():
    ddi, rules = bundled()
    result = rx.check(patient(), ["ethosuximide", "qqqzzzxxxk"], ddi, rules)
    assert result.verdict == "UNKNOWN DRUG" and result.ddinter_unloaded == ["ethosuximide"]
    flagged = rx.check(patient(allergies=["ethosuximide"]), ["ethosuximide"], ddi, rules)
    assert flagged.verdict == "FLAGGED (AVOID)" and flagged.ddinter_unloaded == ["ethosuximide"]


def test_garbage_name_is_still_unknown_drug_and_names_file_is_clean():
    ddi, rules = bundled()
    result = rx.check(patient(), ["qqqzzzxxxk"], ddi, rules)
    assert result.verdict == "UNKNOWN DRUG" and result.ddinter_unloaded == []
    with (rx.DATA_DIR / "ddinter_drug_names.csv").open(newline="", encoding="utf-8") as handle:
        names = [row["name"] for row in csv.DictReader(handle)]
    assert len(names) == len(set(names)) > 1900 and all(n == n.strip().lower() and n for n in names)


def test_failed_download_falls_back_to_the_subset_with_a_warning(tmp_path, monkeypatch, capsys):
    def offline(folder, opener=None):
        raise OSError("no network in this test")

    monkeypatch.setattr(rx, "fetch_ddinter", offline)
    monkeypatch.setattr(rx, "DDINTER_CACHE", tmp_path / "cache")
    out = tmp_path / "out"
    assert rx.main(["--demo", "--prescribe", "ethosuximide", "--output", str(out)]) == 0
    shown = capsys.readouterr().out
    assert rx.NOT_CHECKED_VERDICT in shown and "NOT CHECKED" in shown
    # --demo never downloads, so use a patient file to reach the download path
    patient_file = tmp_path / "patient.json"
    patient_file.write_text(rx.DEMO_PATIENT.read_text(encoding="utf-8"), encoding="utf-8")
    out = tmp_path / "out2"
    assert rx.main(["--input", str(patient_file), "--prescribe", "ethosuximide", "--output", str(out)]) == 0
    shown = capsys.readouterr().out
    assert "WARNING: Could not download DDInter (OSError: no network in this test)" in shown
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "Could not download DDInter" in report and rx.NOT_CHECKED_VERDICT in report
    summary = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
    assert summary["verdict"] == rx.NOT_CHECKED_VERDICT
    assert summary["not_checked_ddinter_not_loaded"] == ["ethosuximide"] and summary["unknown_drugs"] == []


def test_unread_name_suggests_the_closest_names_but_does_not_use_them():
    lexicon = rx.Lexicon({"clopidogrel", "amlodipine", "amiloride", "furosemide"}, {"lasix": ["furosemide"]})
    name = lexicon.resolve("clopidogrl xyz 75 mg")[0]
    assert name.drug is None
    assert name.suggestions[0] == "clopidogrel"
    assert lexicon.resolve("amlo")[0].suggestions[0] == "amlodipine"
    assert lexicon.resolve("lasx")[0].suggestions == ("furosemide (as 'lasix')",)
    assert lexicon.resolve("qqqzzzxxxk")[0].suggestions == ()


def test_rxnorm_brand_names_are_read_and_each_has_an_rxcui():
    _, rules = bundled()
    assert [n.drug for n in rules.lexicon.resolve("Plavix 75 mg")] == ["clopidogrel"]
    assert sorted(n.drug for n in rules.lexicon.resolve("Percocet")) == ["acetaminophen", "oxycodone"]
    with (rx.DATA_DIR / "brand_names_rxnorm.csv").open() as handle:
        rows = list(csv.DictReader(handle))
    assert rows and all(row["rxcui"].isdigit() for row in rows)


def test_unknown_drug_report_asks_the_prescriber_to_confirm():
    ddi, rules = bundled()
    result = rx.check(patient(current_medications=["apixaban"]), ["clopidogrl xyz"], ddi, rules)
    assert result.verdict == "UNKNOWN DRUG" and not result.flags
    [line] = rx.unread_lines(result)
    assert "Did you mean clopidogrel?" in line and "Confirm" in line


def test_class_rule_fills_a_gap_in_ddinter(tmp_path):
    ddi, rules = synthetic(tmp_path, [("DDInter1", "Abacavir", "DDInter2", "Orlistat", "Moderate")])
    result = rx.check(patient(current_medications=["Diazepam 5 mg"]), ["oxycodone"], ddi, rules)
    flag = result.flags[0]
    assert (flag.level, flag.type, flag.ref) == ("AVOID", "drug-drug", "cr-opioid-benzodiazepine")
    assert flag.source_url.startswith("https://www.fda.gov/")


def test_class_rule_is_not_repeated_when_ddinter_is_as_severe(tmp_path):
    ddi, rules = synthetic(tmp_path, [("DDInter1", "Oxycodone", "DDInter2", "Diazepam", "Major")])
    result = rx.check(patient(current_medications=["diazepam"]), ["oxycodone"], ddi, rules)
    assert [f.ref for f in result.flags] == ["DDInter1 + DDInter2"]


# --- drug-condition -----------------------------------------------------------


def test_bracketed_context_does_not_trigger_the_pregnancy_rule():
    ddi, rules = bundled()
    on_hold = patient(age_years=24, conditions=["Acne (on hold during pregnancy)"])
    assert "dc-isotretinoin-pregnancy" not in refs(rx.check(on_hold, ["isotretinoin"], ddi, rules))
    pregnant = patient(age_years=24, pregnant=True, conditions=["Acne"])
    assert "dc-isotretinoin-pregnancy" in refs(rx.check(pregnant, ["isotretinoin"], ddi, rules))


def test_egfr_below_30_from_labs_triggers_kidney_rules():
    ddi, rules = bundled()
    low = patient(age_years=60, recent_labs={"eGFR": 24})
    assert {"dc-nsaid-egfr-30", "dc-metformin-egfr-30"} <= refs(rx.check(low, ["naproxen", "metformin"], ddi, rules))
    normal = patient(age_years=60, recent_labs={"eGFR": 75})
    assert not {"dc-nsaid-egfr-30", "dc-metformin-egfr-30"} & refs(rx.check(normal, ["naproxen", "metformin"], ddi, rules))


@pytest.mark.parametrize("age, flagged", [(70, True), (65, True), (64, False)])
def test_beers_rules_apply_from_65(age, flagged):
    ddi, rules = bundled()
    result = rx.check(patient(age_years=age, conditions=["Dementia"]), ["lorazepam"], ddi, rules)
    assert ("dc-benzodiazepine-dementia" in refs(result)) is flagged


@pytest.mark.parametrize("age, flagged", [(12, True), (18, True), (19, False)])
def test_reye_rule_applies_to_18_and_under(age, flagged):
    ddi, rules = bundled()
    result = rx.check(patient(age_years=age), ["aspirin"], ddi, rules)
    assert ("dc-aspirin-reye" in refs(result)) is flagged


def test_age_limited_rule_is_listed_as_not_checked_when_age_is_missing():
    ddi, rules = bundled()
    result = rx.check(rx.patient_from_dict({"current_medications": [], "conditions": ["Dementia"]}), ["lorazepam"], ddi, rules)
    assert "dc-benzodiazepine-dementia" not in refs(result)
    assert any("age" in line for line in result.not_checked)


# --- allergy ------------------------------------------------------------------


def test_penicillin_allergy_flags_amoxicillin():
    ddi, rules = bundled()
    result = rx.check(patient(allergies=[{"substance": "Penicillin", "reaction": "hives"}]), ["Amoxicillin 500 mg capsules"], ddi, rules)
    assert [(f.level, f.type, f.ref) for f in result.flags] == [("AVOID", "allergy", "ag-penicillins")]


def test_sulfa_allergy_flags_co_trimoxazole():
    ddi, rules = bundled()
    result = rx.check(patient(allergies=["Sulfa drugs"]), ["Co-trimoxazole"], ddi, rules)
    assert ("AVOID", "allergy", "sulfamethoxazole") in {(f.level, f.type, f.new_drug) for f in result.flags}


# --- known answers ------------------------------------------------------------


def test_bundled_subset_row_matches_the_ddinter_download():
    """DDInter download file code_B.csv, captured 2026-12-05 from
    https://ddinter.scbdd.com/download/, holds the row
    DDInter900,Ibuprofen,DDInter108,Apixaban,Major."""
    ddi, _ = bundled()
    record = ddi.get("ibuprofen", "apixaban")
    assert (record.level, record.ids) == ("Major", ("DDInter108", "DDInter900"))


def test_demo_known_answer_for_ibuprofen():
    """Expected flags come from outside this repo.

    DDInter download (captured 2026-12-05): Ibuprofen (DDInter900) with Apixaban
    (DDInter108) is Major; with Alendronic acid (DDInter42), Digoxin (DDInter554),
    Furosemide (DDInter790), Lisinopril (DDInter1079) and Metoprolol
    (DDInter1200) it is Moderate. Page et al. 2016 (AHA scientific statement,
    doi:10.1161/CIR.0000000000000426) list NSAIDs among drugs that can worsen
    heart failure. KDIGO 2012 (section 4.4) advises against prolonged NSAID use
    when GFR is below 60.
    """
    ddi, rules = bundled()
    result = rx.check(rx.load_patient(rx.DEMO_PATIENT), ["ibuprofen"], ddi, rules)
    assert result.verdict == "FLAGGED (AVOID)"
    assert [(f.level, f.type, f.clashes_with, f.ref) for f in result.flags] == [
        ("AVOID", "drug-condition", "Congestive heart failure", "dc-nsaid-heart-failure"),
        ("AVOID", "drug-drug", "apixaban", "DDInter108 + DDInter900"),
        ("CAUTION", "drug-condition", "Chronic kidney disease stage 3a", "dc-nsaid-ckd"),
        ("CAUTION", "drug-drug", "alendronic acid", "DDInter42 + DDInter900"),
        ("CAUTION", "drug-drug", "digoxin", "DDInter554 + DDInter900"),
        ("CAUTION", "drug-drug", "furosemide", "DDInter790 + DDInter900"),
        ("CAUTION", "drug-drug", "lisinopril", "DDInter900 + DDInter1079"),
        ("CAUTION", "drug-drug", "metoprolol", "DDInter900 + DDInter1200"),
    ]


# --- rule tables --------------------------------------------------------------


def test_every_rule_has_a_known_level_and_a_cited_source():
    _, rules = bundled()
    entries = [*rules.condition_rules, *rules.class_rules, *rules.allergy_groups]
    assert len({entry.rule_id for entry in entries}) == len(entries)
    for entry in entries:
        assert entry.level in rx.LEVELS, entry.rule_id
        assert entry.source_name and entry.source_url.startswith("https://"), entry.rule_id
        assert entry.drugs, entry.rule_id


# --- properties ---------------------------------------------------------------


@settings(max_examples=200, deadline=None)
@given(st.text(alphabet=st.characters(min_codepoint=32, max_codepoint=126), max_size=40))
def test_cleaning_a_name_twice_changes_nothing(text):
    once = rx.clean_name(text)
    assert rx.clean_name(once) == once


@settings(max_examples=30, deadline=None)
@given(st.permutations(range(6)), st.permutations(range(5)))
def test_flags_do_not_depend_on_list_order(med_order, condition_order):
    ddi, rules = bundled()
    record = json.loads(rx.DEMO_PATIENT.read_text(encoding="utf-8"))
    expected = rx.check(rx.patient_from_dict(record), ["ibuprofen"], ddi, rules).flags
    record["current_medications"] = [record["current_medications"][i] for i in med_order]
    record["conditions"] = [record["conditions"][i] for i in condition_order]
    assert rx.check(rx.patient_from_dict(record), ["ibuprofen"], ddi, rules).flags == expected


@settings(max_examples=60, deadline=None)
@given(st.lists(st.text(alphabet="abcdefghijklmnopqrstuvwxyz ", max_size=14), min_size=1, max_size=3))
def test_no_flag_found_only_when_every_prescribed_name_was_read(names):
    ddi, rules = bundled()
    result = rx.check(rx.load_patient(rx.DEMO_PATIENT), names, ddi, rules)
    unread = [n for n in result.prescribed if n.drug is None]
    if result.verdict == "NO FLAG FOUND":
        assert not result.flags and not unread
    if unread and not result.flags:
        assert result.verdict == "UNKNOWN DRUG"


# --- command line -------------------------------------------------------------


def test_cli_writes_every_output_without_absolute_paths(tmp_path):
    patient_file = tmp_path / "patient.json"
    patient_file.write_text(rx.DEMO_PATIENT.read_text(encoding="utf-8"), encoding="utf-8")
    out = tmp_path / "out"
    assert rx.main(["--patient", str(patient_file), "--prescribe", "ibuprofen", "--no-fetch", "--output", str(out)]) == 0
    for name in ("report.md", "result.json", "flags.csv", "avoid_list.csv", "reproducibility/commands.sh",
                 "reproducibility/environment.yml", "reproducibility/checksums.sha256"):
        assert (out / name).is_file(), name
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "Verdict: FLAGGED (AVOID)" in report and DISCLAIMER in report
    for name in ("report.md", "result.json"):
        assert str(tmp_path) not in (out / name).read_text(encoding="utf-8")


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
    files = rx.fetch_ddinter(tmp_path, opener=opener)
    assert [f.name for f in files] == [f"code_{c}.csv" for c in rx.DDINTER_CODES]
    assert len(asked) == 13 and all(u.startswith("https://ddinter.scbdd.com/") for u in asked)
    assert rx.fetch_ddinter(tmp_path, opener=opener) == files and len(asked) == 13


def test_fetch_ddinter_rejects_a_page_that_is_not_the_csv(tmp_path):
    with pytest.raises(ValueError, match="expected CSV"):
        rx.fetch_ddinter(tmp_path, opener=lambda request, timeout: _FakeResponse(b"<html>error</html>"))
    assert not list(tmp_path.glob("code_*.csv"))


def test_cli_rejects_a_patient_without_a_medication_list(tmp_path):
    bad = tmp_path / "bad.json"
    bad.write_text('{"age_years": 40}', encoding="utf-8")
    assert rx.main(["--input", str(bad), "--output", str(tmp_path / "out")]) == 2


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("prescription-checker", tmp_path) == snapshot({'avoid_list.csv': """\
drug,major_interaction_with
abciximab,apixaban
acalabrutinib,apixaban
acetylsalicylic acid,apixaban
adenosine,digoxin
aliskiren,lisinopril
allopurinol,lisinopril
alteplase,apixaban
amikacin,furosemide
amikacin (liposome),furosemide
amiloride,lisinopril
aminolevulinic acid,furosemide
aminophylline,metoprolol
amiodarone,digoxin; furosemide
anagrelide,apixaban
anisindione,apixaban
anistreplase,apixaban
antithrombin alfa,apixaban
antithrombin iii human,apixaban
apalutamide,apixaban
arbutamine,digoxin
ardeparin,apixaban
argatroban,apixaban
arsenic trioxide,furosemide
atazanavir,digoxin; metoprolol
avapritinib,apixaban
azilsartan medoxomil,lisinopril
betrixaban,apixaban
bivalirudin,apixaban
boceprevir,apixaban
bromfenac,apixaban
cabozantinib,apixaban
calcium chloride,digoxin
calcium glucoheptonate,digoxin
calcium gluconate,digoxin
cangrelor,apixaban
caplacizumab,apixaban
carbamazepine,apixaban
ceritinib,digoxin; metoprolol
cilostazol,apixaban
cisapride,furosemide
clarithromycin,digoxin
clonidine,metoprolol
clopidogrel,apixaban
cobicistat,apixaban
conivaptan,apixaban
dalteparin,apixaban
danaparoid,apixaban
dasatinib,apixaban
deferasirox,alendronic acid; apixaban
defibrotide,apixaban
desirudin,apixaban
desmopressin,furosemide
dextran (-1),apixaban
dextran (high molecular weight),apixaban
dextran (low molecular weight),apixaban
diclofenac,apixaban
dicoumarol,apixaban
diflunisal,apixaban
diltiazem,metoprolol
dipyridamole,apixaban
disopyramide,metoprolol
dofetilide,furosemide
dolasetron,digoxin; furosemide; metoprolol
dronedarone,digoxin; furosemide
droperidol,furosemide
drotrecogin alfa,apixaban
dyphylline,metoprolol
edoxaban,apixaban
enoxaparin,apixaban
enzalutamide,apixaban
epoprostenol,apixaban
eprosartan,lisinopril
eptifibatide,apixaban
etacrynic acid,furosemide
etelcalcetide,alendronic acid; furosemide
etodolac,apixaban
fenoprofen,apixaban
fingolimod,digoxin; metoprolol
flibanserin,digoxin
flurbiprofen,apixaban
fondaparinux,apixaban
fosphenytoin,apixaban
gentamicin,furosemide
heparin,apixaban
ibritumomab tiuxetan,apixaban
ibrutinib,apixaban
ibuprofen,apixaban
iloprost,apixaban
indomethacin,apixaban
inotersen,apixaban
ipilimumab,apixaban
irbesartan,lisinopril
iron dextran,lisinopril
itraconazole,apixaban; digoxin
kanamycin,furosemide
ketoconazole,apixaban
ketoprofen,apixaban
ketorolac,apixaban
lapatinib,digoxin
leflunomide,lisinopril
lepirudin,apixaban
levacetylmethadol,furosemide
lithium carbonate,furosemide; lisinopril
lomitapide,lisinopril
lonafarnib,apixaban
losartan,lisinopril
lumacaftor,apixaban
meclofenamic acid,apixaban
mefenamic acid,apixaban
meloxicam,apixaban
methacholine,metoprolol
mifepristone,apixaban
mipomersen,lisinopril
monopotassium phosphate,lisinopril
nabumetone,apixaban
naproxen,apixaban
nelfinavir,apixaban
neomycin,furosemide
netilmicin,furosemide
olmesartan,lisinopril
omacetaxine mepesuccinate,apixaban
oxaprozin,apixaban
oxtriphylline,metoprolol
panobinostat,apixaban
parathyroid hormone,digoxin
pexidartinib,lisinopril
phenobarbital,apixaban
phenylbutazone,apixaban
phenytoin,apixaban
pimozide,furosemide
piroxicam,apixaban
plazomicin,furosemide
plicamycin,apixaban
ponatinib,apixaban
posaconazole,apixaban
potassium acetate,lisinopril
potassium bicarbonate,lisinopril
potassium chloride,lisinopril
potassium citrate,lisinopril
potassium gluconate,lisinopril
potassium iodide,lisinopril
prasugrel,apixaban
primidone,apixaban
quinidine,digoxin
ramucirumab,apixaban
regorafenib,apixaban
reteplase,apixaban
rifampicin,apixaban
rifapentine,apixaban
ritodrine,metoprolol
ritonavir,apixaban
rivaroxaban,apixaban
ruxolitinib,apixaban
saquinavir,apixaban; digoxin; metoprolol
siponimod,digoxin; metoprolol
spironolactone,lisinopril
st. john's wort,apixaban
streptokinase,apixaban
streptomycin,furosemide
sulfinpyrazone,apixaban
sulindac,apixaban
tazemetostat,apixaban
telaprevir,apixaban
telithromycin,apixaban
telmisartan,lisinopril
temsirolimus,apixaban
tenecteplase,apixaban
teriflunomide,lisinopril
theophylline,metoprolol
ticagrelor,apixaban
ticlopidine,apixaban
tinzaparin,apixaban
tipranavir,apixaban
tirofiban,apixaban
tizanidine,furosemide; lisinopril; metoprolol
tobramycin,furosemide
tolmetin,apixaban
tositumomab,apixaban
tositumomab (i-131),apixaban
trastuzumab emtansine,apixaban
treprostinil,apixaban
triamterene,lisinopril
trimethoprim,lisinopril
tucatinib,apixaban
urokinase,apixaban
valsartan,lisinopril
verapamil,metoprolol
vorapaxar,apixaban
voriconazole,apixaban
warfarin,apixaban
zanubrutinib,apixaban
ziprasidone,furosemide
""", 'flags.csv': """\
level,type,new_drug,clashes_with,why,source_name,source_url,ref
AVOID,drug-condition,ibuprofen,Congestive heart failure,NSAIDs cause sodium and fluid retention and can worsen heart failure,AHA scientific statement (Page et al. 2016),https://doi.org/10.1161/CIR.0000000000000426,dc-nsaid-heart-failure
AVOID,drug-drug,ibuprofen,apixaban,DDInter severity: Major,DDInter,https://ddinter.scbdd.com/,DDInter108 + DDInter900
CAUTION,drug-condition,ibuprofen,Chronic kidney disease stage 3a,NSAIDs reduce kidney blood flow; prolonged use is not advised when GFR is below 60,KDIGO 2012 CKD guideline (section 4.4),https://kdigo.org/wp-content/uploads/2017/02/KDIGO_2012_CKD_GL.pdf,dc-nsaid-ckd
CAUTION,drug-drug,ibuprofen,alendronic acid,DDInter severity: Moderate,DDInter,https://ddinter.scbdd.com/,DDInter42 + DDInter900
CAUTION,drug-drug,ibuprofen,digoxin,DDInter severity: Moderate,DDInter,https://ddinter.scbdd.com/,DDInter554 + DDInter900
CAUTION,drug-drug,ibuprofen,furosemide,DDInter severity: Moderate,DDInter,https://ddinter.scbdd.com/,DDInter790 + DDInter900
CAUTION,drug-drug,ibuprofen,lisinopril,DDInter severity: Moderate,DDInter,https://ddinter.scbdd.com/,DDInter900 + DDInter1079
CAUTION,drug-drug,ibuprofen,metoprolol,DDInter severity: Moderate,DDInter,https://ddinter.scbdd.com/,DDInter900 + DDInter1200
""", 'report.md': """\
# Prescription check

- **Patient**: DEMO-RX-001 (85 years, female)
- **Prescribed**: ibuprofen
- **Checked against**: 6 current medicines, 5 conditions, 1 allergy, labs: egfr, potassium

## Verdict: FLAGGED (AVOID)

| Level | Type | New drug | Clashes with | Why | Source |
|---|---|---|---|---|---|
| **AVOID** | drug-condition | ibuprofen | Congestive heart failure | NSAIDs cause sodium and fluid retention and can worsen heart failure | [AHA scientific statement (Page et al. 2016)](https://doi.org/10.1161/CIR.0000000000000426) `dc-nsaid-heart-failure` |
| **AVOID** | drug-drug | ibuprofen | apixaban | DDInter severity: Major | [DDInter](https://ddinter.scbdd.com/) `DDInter108 + DDInter900` |
| **CAUTION** | drug-condition | ibuprofen | Chronic kidney disease stage 3a | NSAIDs reduce kidney blood flow; prolonged use is not advised when GFR is below 60 | [KDIGO 2012 CKD guideline (section 4.4)](https://kdigo.org/wp-content/uploads/2017/02/KDIGO_2012_CKD_GL.pdf) `dc-nsaid-ckd` |
| **CAUTION** | drug-drug | ibuprofen | alendronic acid | DDInter severity: Moderate | [DDInter](https://ddinter.scbdd.com/) `DDInter42 + DDInter900` |
| **CAUTION** | drug-drug | ibuprofen | digoxin | DDInter severity: Moderate | [DDInter](https://ddinter.scbdd.com/) `DDInter554 + DDInter900` |
| **CAUTION** | drug-drug | ibuprofen | furosemide | DDInter severity: Moderate | [DDInter](https://ddinter.scbdd.com/) `DDInter790 + DDInter900` |
| **CAUTION** | drug-drug | ibuprofen | lisinopril | DDInter severity: Moderate | [DDInter](https://ddinter.scbdd.com/) `DDInter900 + DDInter1079` |
| **CAUTION** | drug-drug | ibuprofen | metoprolol | DDInter severity: Moderate | [DDInter](https://ddinter.scbdd.com/) `DDInter900 + DDInter1200` |

## Names as read

| List | Written | Read as | How |
|---|---|---|---|
| prescribed | ibuprofen | ibuprofen | exact |
| current | Apixaban 2.5 mg | apixaban | exact |
| current | Furosemide 40 mg | furosemide | exact |
| current | Lisinopril 10 mg | lisinopril | exact |
| current | Digoxin 62.5 micrograms | digoxin | exact |
| current | Metoprolol succinate XL 47.5 mg | metoprolol | salt word removed |
| current | Alendronic acid 70 mg | alendronic acid | exact |

## Pairs with no DDInter record

None: every pair checked has a DDInter record.

## Avoid list

192 drugs have a Major DDInter interaction with the current medicines. The first 30 are below; all are in `avoid_list.csv`.

- abciximab: with apixaban
- acalabrutinib: with apixaban
- acetylsalicylic acid: with apixaban
- adenosine: with digoxin
- aliskiren: with lisinopril
- allopurinol: with lisinopril
- alteplase: with apixaban
- amikacin: with furosemide
- amikacin (liposome): with furosemide
- amiloride: with lisinopril
- aminolevulinic acid: with furosemide
- aminophylline: with metoprolol
- amiodarone: with digoxin, furosemide
- anagrelide: with apixaban
- anisindione: with apixaban
- anistreplase: with apixaban
- antithrombin alfa: with apixaban
- antithrombin iii human: with apixaban
- apalutamide: with apixaban
- arbutamine: with digoxin
- ardeparin: with apixaban
- argatroban: with apixaban
- arsenic trioxide: with furosemide
- atazanavir: with digoxin, metoprolol
- avapritinib: with apixaban
- azilsartan medoxomil: with lisinopril
- betrixaban: with apixaban
- bivalirudin: with apixaban
- boceprevir: with apixaban
- bromfenac: with apixaban

## Data used

- DDInter demo subset (captured 2026-12-05): 1 file, 3,734 drug pairs; [DDInter](https://ddinter.scbdd.com/), CC BY-NC-SA 4.0
- Rule tables in skills/prescription-checker/data/ (checked 2026-12-06): 30 drug-condition rules, 5 class rules, 4 allergy groups, 158 names in synonyms.csv

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "prescription-checker",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:b6178c6ad9043fd2f8ff150da1351953d28acef1217ed3a9b86a37f11d004558",
  "datasets": [
    {
      "namespace": "clawbio",
      "name": "skills/prescription-checker/data/allergy_groups.csv",
      "version": "2026-12-06"
    },
    {
      "namespace": "clawbio",
      "name": "skills/prescription-checker/data/brand_names_rxnorm.csv",
      "version": "2026-12-06"
    },
    {
      "namespace": "clawbio",
      "name": "skills/prescription-checker/data/class_interaction_rules.csv",
      "version": "2026-12-06"
    },
    {
      "namespace": "clawbio",
      "name": "skills/prescription-checker/data/ddinter_drug_names.csv",
      "version": "2026-12-06"
    },
    {
      "namespace": "clawbio",
      "name": "skills/prescription-checker/data/drug_condition_rules.csv",
      "version": "2026-12-06"
    },
    {
      "namespace": "clawbio",
      "name": "skills/prescription-checker/data/synonyms.csv",
      "version": "2026-12-06"
    },
    {
      "namespace": "https://ddinter.scbdd.com",
      "name": "ddinter-download (demo subset)",
      "version": "2026-12-05"
    }
  ],
  "summary": {
    "verdict": "FLAGGED (AVOID)",
    "top_level": "AVOID",
    "n_flags": 8,
    "prescribed": [
      "ibuprofen"
    ],
    "unknown_drugs": [],
    "not_checked_ddinter_not_loaded": [],
    "did_you_mean": {}
  },
  "data": {
    "flags": [
      {
        "level": "AVOID",
        "type": "drug-condition",
        "new_drug": "ibuprofen",
        "clashes_with": "Congestive heart failure",
        "why": "NSAIDs cause sodium and fluid retention and can worsen heart failure",
        "source_name": "AHA scientific statement (Page et al. 2016)",
        "source_url": "https://doi.org/10.1161/CIR.0000000000000426",
        "ref": "dc-nsaid-heart-failure"
      },
      {
        "level": "AVOID",
        "type": "drug-drug",
        "new_drug": "ibuprofen",
        "clashes_with": "apixaban",
        "why": "DDInter severity: Major",
        "source_name": "DDInter",
        "source_url": "https://ddinter.scbdd.com/",
        "ref": "DDInter108 + DDInter900"
      },
      {
        "level": "CAUTION",
        "type": "drug-condition",
        "new_drug": "ibuprofen",
        "clashes_with": "Chronic kidney disease stage 3a",
        "why": "NSAIDs reduce kidney blood flow; prolonged use is not advised when GFR is below 60",
        "source_name": "KDIGO 2012 CKD guideline (section 4.4)",
        "source_url": "https://kdigo.org/wp-content/uploads/2017/02/KDIGO_2012_CKD_GL.pdf",
        "ref": "dc-nsaid-ckd"
      },
      {
        "level": "CAUTION",
        "type": "drug-drug",
        "new_drug": "ibuprofen",
        "clashes_with": "alendronic acid",
        "why": "DDInter severity: Moderate",
        "source_name": "DDInter",
        "source_url": "https://ddinter.scbdd.com/",
        "ref": "DDInter42 + DDInter900"
      },
      {
        "level": "CAUTION",
        "type": "drug-drug",
        "new_drug": "ibuprofen",
        "clashes_with": "digoxin",
        "why": "DDInter severity: Moderate",
        "source_name": "DDInter",
        "source_url": "https://ddinter.scbdd.com/",
        "ref": "DDInter554 + DDInter900"
      },
      {
        "level": "CAUTION",
        "type": "drug-drug",
        "new_drug": "ibuprofen",
        "clashes_with": "furosemide",
        "why": "DDInter severity: Moderate",
        "source_name": "DDInter",
        "source_url": "https://ddinter.scbdd.com/",
        "ref": "DDInter790 + DDInter900"
      },
      {
        "level": "CAUTION",
        "type": "drug-drug",
        "new_drug": "ibuprofen",
        "clashes_with": "lisinopril",
        "why": "DDInter severity: Moderate",
        "source_name": "DDInter",
        "source_url": "https://ddinter.scbdd.com/",
        "ref": "DDInter900 + DDInter1079"
      },
      {
        "level": "CAUTION",
        "type": "drug-drug",
        "new_drug": "ibuprofen",
        "clashes_with": "metoprolol",
        "why": "DDInter severity: Moderate",
        "source_name": "DDInter",
        "source_url": "https://ddinter.scbdd.com/",
        "ref": "DDInter900 + DDInter1200"
      }
    ],
    "names": [
      {
        "list": "prescribed",
        "written": "ibuprofen",
        "drug": "ibuprofen",
        "how": "exact",
        "suggestions": []
      },
      {
        "list": "current",
        "written": "Apixaban 2.5 mg",
        "drug": "apixaban",
        "how": "exact",
        "suggestions": []
      },
      {
        "list": "current",
        "written": "Furosemide 40 mg",
        "drug": "furosemide",
        "how": "exact",
        "suggestions": []
      },
      {
        "list": "current",
        "written": "Lisinopril 10 mg",
        "drug": "lisinopril",
        "how": "exact",
        "suggestions": []
      },
      {
        "list": "current",
        "written": "Digoxin 62.5 micrograms",
        "drug": "digoxin",
        "how": "exact",
        "suggestions": []
      },
      {
        "list": "current",
        "written": "Metoprolol succinate XL 47.5 mg",
        "drug": "metoprolol",
        "how": "salt word removed",
        "suggestions": []
      },
      {
        "list": "current",
        "written": "Alendronic acid 70 mg",
        "drug": "alendronic acid",
        "how": "exact",
        "suggestions": []
      }
    ],
    "no_record_pairs": [],
    "not_checked": [],
    "avoid_list_count": 192,
    "warnings": []
  }
}\
"""})
