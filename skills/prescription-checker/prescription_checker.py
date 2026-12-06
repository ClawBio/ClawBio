#!/usr/bin/env python3
"""prescription-checker: flag a new prescription against a patient's medicines,
conditions and allergies.

Drug-drug severities come from the DDInter download. Drug-condition, class and
allergy rules come from the cited tables in data/. Standard library only.

Usage:
    python prescription_checker.py --input patient.json --prescribe ibuprofen --output out/
    python prescription_checker.py --demo --output out/
"""

from __future__ import annotations

import argparse
import codecs
import csv
import difflib
import hashlib
import json
import math
import os
import re
import sys
import urllib.request
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from clawbio.common.report import DISCLAIMER, Dataset, skill_version, write_result_json  # noqa: E402
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

SKILL_NAME = "prescription-checker"
VERSION = skill_version(__file__)

DATA_DIR = SKILL_DIR / "data"
DEMO_PATIENT = SKILL_DIR / "demo_patient.json"
DEMO_SUBSET = DATA_DIR / "ddinter_demo_subset.csv"
DEMO_PRESCRIPTION = "ibuprofen"
RULE_FILES = ("ddinter_drug_names.csv", "synonyms.csv", "brand_names_rxnorm.csv", "class_interaction_rules.csv", "drug_condition_rules.csv", "allergy_groups.csv")
DDINTER_CAPTURED = "2026-12-05"  # date the bundled subset was cut from the DDInter download
RULES_CHECKED = "2026-12-06"  # date the rule tables and their sources were last checked
DDINTER_URL = "https://ddinter.scbdd.com/"
# The 14 ATC files of the public DDInter download (https://ddinter.scbdd.com/download/).
DDINTER_CODES = "A B C D G H J L M N P R S V".split()
DDINTER_FILE_URL = "https://ddinter.scbdd.com/static/media/download/ddinter_downloads_code_{}.csv"
DDINTER_CACHE = Path(os.environ.get("CLAWBIO_DDINTER_DIR") or Path.home() / ".cache" / "clawbio" / "ddinter")
AVOID_LIST_SHOWN = 30

DDINTER_COLUMNS = ("DDInterID_A", "Drug_A", "DDInterID_B", "Drug_B", "Level")
DDINTER_DOWNLOAD_PAGE = "https://ddinter.scbdd.com/download/"
NOT_CHECKED_VERDICT = "NOT CHECKED (full DDInter not loaded)"
DDINTER_LEVEL = {"Major": "AVOID", "Moderate": "CAUTION", "Minor": "MONITOR", "Unknown": "REVIEW"}
LEVELS = ("AVOID", "CAUTION", "MONITOR", "REVIEW")
RANK = {level: i for i, level in enumerate(LEVELS)}

# --- reading drug names -------------------------------------------------------

FORM_WORDS = (
    "tablets", "tablet", "tabs", "tab", "capsules", "capsule", "caps", "cap", "inhaler", "inhalation",
    "inhaled", "nebuliser", "nebulizer", "eye drops", "ear drops", "nasal spray", "drops", "drop", "cream",
    "ointment", "gel", "patches", "patch", "injection", "infusion", "solution", "suspension", "syrup", "elixir",
    "oral", "iv", "im", "sc", "subcutaneous", "intravenous", "intramuscular", "topical", "xl", "sr", "er",
    "mr", "la", "cr", "xr", "ec", "cd", "prolonged-release", "modified-release", "extended-release",
    "sustained-release", "delayed-release", "gastro-resistant", "film-coated", "chewable", "dispersible",
    "effervescent", "soluble", "liquid", "spray", "sachets", "sachet", "puffs", "puff", "once", "twice",
    "three times", "four times", "daily", "a day", "per day", "weekly", "monthly", "nightly", "at night",
    "in the morning", "morning", "night", "bd", "bid", "od", "tds", "tid", "qds", "qid", "prn", "nocte",
    "mane", "stat", "as needed", "as required", "when required", "every", "hours", "hourly", "doses", "dose", "x",
)
SALT_WORDS = frozenset(
    "succinate tartrate hydrochloride hcl dihydrochloride besylate besilate maleate mesylate mesilate citrate "
    "acetate sodium disodium potassium calcium magnesium sulfate sulphate phosphate fumarate hemifumarate bromide "
    "hydrobromide dihydrate monohydrate trihydrate anhydrous hyclate propionate dipropionate valerate furoate "
    "bitartrate tosylate napsylate lactate gluconate carbonate chloride medoxomil cilexetil axetil pivoxil "
    "trometamol tromethamine embonate pamoate decanoate enanthate stearate estolate ethylsuccinate base".split()
)
_BRACKET_PAIR = re.compile(r"\([^()]*\)|\[[^\[\]]*\]|\{[^{}]*\}")
_DOSE = re.compile(
    r"\d+(?:[.,]\d+)?\s*(?:mg|mcg|ug|micrograms?|milligrams?|grams?|g|ml|millilitres?|milliliters?|units?|iu|"
    r"mmol|meq|%)(?![a-z])"
)
_NUMBER = re.compile(r"\d+(?:[.,]\d+)*")
_FORM = re.compile(
    r"(?<![a-z-])(?:" + "|".join(re.escape(w) for w in sorted(FORM_WORDS, key=len, reverse=True)) + r")(?![a-z-])"
)
_OTHER = re.compile(r"[^a-z0-9 /+'.\-]")
_SPLIT = re.compile(r"\s*(?:/|\+|\bwith\b)\s*")


def strip_brackets(text: str) -> str:
    """Drop bracketed context, innermost first: "Acne (on hold during pregnancy)" -> "Acne"."""
    while True:
        new = _BRACKET_PAIR.sub(" ", text)
        if new == text:
            break
        text = new
    return re.sub(r"\s+", " ", re.sub(r"[()\[\]{}]", " ", text)).strip()


def _clean_once(text: str) -> str:
    text = strip_brackets(text.lower())
    text = _DOSE.sub(" ", text)
    text = _FORM.sub(" ", text)
    text = _NUMBER.sub(" ", text)
    text = _OTHER.sub(" ", text)
    text = re.sub(r"\s*([/+])\s*", r"\1", text)
    text = re.sub(r"([/+])[/+]+", r"\1", text)
    return re.sub(r"\s+", " ", text).strip(" -/+.'")


def clean_name(text: str) -> str:
    """Lowercase a written drug name and drop brackets, doses, forms and stray numbers."""
    text = str(text)
    for _ in range(50):
        new = _clean_once(text)
        if new == text:
            break
        text = new
    return text


def _edits(a: str, b: str, limit: int) -> int:
    """Levenshtein distance, or limit + 1 once it is certain to exceed limit."""
    if abs(len(a) - len(b)) > limit:
        return limit + 1
    previous = list(range(len(b) + 1))
    for i, char_a in enumerate(a, 1):
        current = [i] + [0] * len(b)
        for j, char_b in enumerate(b, 1):
            current[j] = min(previous[j] + 1, current[j - 1] + 1, previous[j - 1] + (char_a != char_b))
        if min(current) > limit:
            return limit + 1
        previous = current
    return previous[-1]


@dataclass(frozen=True)
class Name:
    written: str
    drug: str | None
    how: str
    suggestions: tuple[str, ...] = ()


class Lexicon:
    """Turns written drug names into DDInter names."""

    def __init__(self, names, synonyms):
        self.synonyms = {alias: tuple(drugs) for alias, drugs in synonyms.items()}
        self.names = set(names) | {drug for drugs in self.synonyms.values() for drug in drugs}
        self._by_length: dict[int, list[str]] = {}
        for candidate in sorted(self.names | set(self.synonyms)):
            self._by_length.setdefault(len(candidate), []).append(candidate)

    def _lookup(self, text: str) -> list[tuple[str | None, str]]:
        if text in self.synonyms:
            return [(drug, f"brand or alias: {text}") for drug in self.synonyms[text]]
        if text in self.names:
            return [(text, "exact")]
        stripped = " ".join(word for word in text.split() if word not in SALT_WORDS)
        if stripped and stripped != text:
            if stripped in self.synonyms:
                return [(drug, f"salt word removed, alias: {stripped}") for drug in self.synonyms[stripped]]
            if stripped in self.names:
                return [(stripped, "salt word removed")]
        return []

    def _fuzzy(self, text: str) -> list[tuple[str | None, str]]:
        if len(text) < 5:
            return []
        hits: dict[tuple[str, ...], tuple[int, str]] = {}
        for length in range(len(text) - 2, len(text) + 3):
            for candidate in self._by_length.get(length, ()):
                distance = _edits(text, candidate, 2)
                if distance <= 2:
                    target = self.synonyms.get(candidate, (candidate,))
                    if target not in hits or distance < hits[target][0]:
                        hits[target] = (distance, candidate)
        if len(hits) > 1:
            names = sorted(candidate for _, candidate in hits.values())
            return [(None, "ambiguous: " + " or ".join(names[:3]))]
        if not hits:
            return []
        (target, (distance, candidate)), = hits.items()
        how = f"typo: read as {candidate} ({distance} edit{'s' if distance > 1 else ''})"
        return [(drug, how) for drug in target]

    def _label(self, candidate: str) -> str:
        if candidate in self.synonyms:
            return f"{' + '.join(self.synonyms[candidate])} (as '{candidate}')"
        return candidate

    def suggest(self, text: str, limit: int = 3) -> tuple[str, ...]:
        """Closest known names to an unread one, for the prescriber to confirm. Never used as a reading."""
        if len(text) < 3:
            return ()
        pool = sorted(self.names | set(self.synonyms))
        starts = [candidate for candidate in pool if candidate.startswith(text)]
        close = difflib.get_close_matches(text, pool, n=10, cutoff=0.6)
        out: list[str] = []
        seen: set[tuple[str, ...]] = set()
        for candidate in starts + close:
            target = self.synonyms.get(candidate, (candidate,))
            if target in seen:
                continue
            seen.add(target)
            out.append(self._label(candidate))
            if len(out) == limit:
                break
        return tuple(out)

    def resolve(self, written: str, fuzzy: bool = True) -> list[Name]:
        text = clean_name(written)
        if not text:
            return []
        found = self._lookup(text)
        if found:
            return [Name(written, drug, how) for drug, how in found]
        names = []
        for part in _SPLIT.split(text):
            part = part.strip(" -.'")
            if not part:
                continue
            found = self._lookup(part) or (self._fuzzy(part) if fuzzy else []) or [(None, "not found")]
            for drug, how in found:
                hint = self.suggest(part) if drug is None and fuzzy else ()
                names.append(Name(written, drug, how, hint))
        return names


# --- DDInter --------------------------------------------------------------------


@dataclass(frozen=True)
class Record:
    level: str
    ids: tuple[str, str]


def _id_key(ddinter_id: str) -> tuple[int, str]:
    digits = re.search(r"\d+", ddinter_id)
    return (int(digits.group()) if digits else 0, ddinter_id)


class DDInter:
    """DDInter pairs keyed by the two lowercase drug names in sorted order."""

    def __init__(self, pairs: dict[tuple[str, str], Record], files: list[str]):
        self.pairs = pairs
        self.files = files
        self.names = {name for pair in pairs for name in pair}
        self._partners: dict[str, list[tuple[str, Record]]] = {}
        for (a, b), record in sorted(pairs.items()):
            self._partners.setdefault(a, []).append((b, record))
            self._partners.setdefault(b, []).append((a, record))

    @classmethod
    def load(cls, paths) -> "DDInter":
        pairs: dict[tuple[str, str], Record] = {}
        files = []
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
                    level = level if level in DDINTER_LEVEL else "Unknown"
                    ids = tuple(sorted((row["DDInterID_A"].strip(), row["DDInterID_B"].strip()), key=_id_key))
                    key = (a, b) if a <= b else (b, a)
                    old = pairs.get(key)
                    if old is None or RANK[DDINTER_LEVEL[level]] < RANK[DDINTER_LEVEL[old.level]]:
                        pairs[key] = Record(level, ids)
            files.append(path.name)
        return cls(pairs, files)

    def get(self, a: str, b: str) -> Record | None:
        a, b = a.lower(), b.lower()
        return self.pairs.get((a, b) if a <= b else (b, a))

    def partners(self, drug: str) -> list[tuple[str, Record]]:
        return self._partners.get(drug.lower(), [])


# --- rule tables ----------------------------------------------------------------


@dataclass(frozen=True)
class ConditionRule:
    rule_id: str
    drugs: frozenset
    pattern: re.Pattern | None
    min_age: int | None
    max_age: int | None
    level: str
    why: str
    source_name: str
    source_url: str


@dataclass(frozen=True)
class ClassRule:
    rule_id: str
    drugs_a: frozenset
    drugs_b: frozenset
    level: str
    why: str
    source_name: str
    source_url: str

    @property
    def drugs(self) -> frozenset:
        return self.drugs_a | self.drugs_b


@dataclass(frozen=True)
class AllergyGroup:
    rule_id: str
    pattern: re.Pattern
    drugs: frozenset
    level: str
    why: str
    source_name: str
    source_url: str


@dataclass
class Rules:
    lexicon: Lexicon
    condition_rules: list[ConditionRule]
    class_rules: list[ClassRule]
    allergy_groups: list[AllergyGroup]
    ddinter_names: frozenset = frozenset()  # every drug name in the full DDInter download


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return [{k: (v or "").strip() for k, v in row.items()} for row in csv.DictReader(handle)]


def load_rules(ddi: DDInter, data_dir: Path = DATA_DIR) -> Rules:
    synonyms = {
        row["name"].lower(): tuple(d.strip().lower() for d in row["drug"].split("+") if d.strip())
        for row in _read_csv(data_dir / "synonyms.csv")
    }
    for row in _read_csv(data_dir / "brand_names_rxnorm.csv"):  # checked against RxNorm, see data/README.md
        synonyms.setdefault(row["name"].lower(), tuple(d.strip().lower() for d in row["drug"].split("+") if d.strip()))

    def drugs(text: str) -> frozenset:
        out: set[str] = set()
        for drug in text.split(";"):
            drug = drug.strip().lower()
            if drug:
                out.update(synonyms.get(drug, (drug,)))
        return frozenset(out)

    def age(text: str) -> int | None:
        return int(text) if text else None

    condition_rules = [
        ConditionRule(r["rule_id"], drugs(r["drugs"]), re.compile(r["condition_regex"]) if r["condition_regex"] else None,
                      age(r["min_age"]), age(r["max_age"]), r["level"], r["why"], r["source_name"], r["source_url"])
        for r in _read_csv(data_dir / "drug_condition_rules.csv")
    ]
    class_rules = [
        ClassRule(r["rule_id"], drugs(r["drugs_a"]), drugs(r["drugs_b"]), r["level"], r["why"], r["source_name"],
                  r["source_url"])
        for r in _read_csv(data_dir / "class_interaction_rules.csv")
    ]
    allergy_groups = [
        AllergyGroup(r["rule_id"], re.compile(r["allergy_regex"]), drugs(r["drugs"]), r["level"], r["why"],
                     r["source_name"], r["source_url"])
        for r in _read_csv(data_dir / "allergy_groups.csv")
    ]
    ddinter_names = frozenset(row["name"].lower() for row in _read_csv(data_dir / "ddinter_drug_names.csv")
                              if row["name"])
    vocabulary = set(ddi.names) | ddinter_names
    for rule in (*condition_rules, *class_rules, *allergy_groups):
        vocabulary |= rule.drugs
    return Rules(Lexicon(vocabulary, synonyms), condition_rules, class_rules, allergy_groups, ddinter_names)


# --- patient --------------------------------------------------------------------


@dataclass
class Patient:
    patient_id: str
    age: float | None
    sex: str
    pregnant: bool
    conditions: list[str]
    allergies: list[str]
    medications: list[str]
    labs: dict[str, float]


def _texts(items, keys: tuple[str, ...]) -> list[str]:
    out = []
    for item in items or []:
        if isinstance(item, dict):
            item = next((item[k] for k in keys if isinstance(item.get(k), str) and item[k].strip()), "")
        if isinstance(item, str) and item.strip():
            out.append(item.strip())
    return out


def _labs(raw) -> dict[str, float]:
    if isinstance(raw, dict):
        items = list(raw.items())
    elif isinstance(raw, list):
        items = [(i.get("name") or i.get("code"), i) for i in raw if isinstance(i, dict)]
    else:
        items = []
    labs = {}
    for key, value in items:
        if isinstance(value, dict):
            value = value.get("value")
        try:
            number = float(value)
        except (TypeError, ValueError):
            continue
        if key and math.isfinite(number):
            labs[str(key).strip().lower()] = number
    return labs


def patient_from_dict(record: dict) -> Patient:
    if not isinstance(record, dict):
        raise ValueError("the patient file must hold one JSON object")
    if not isinstance(record.get("current_medications"), list):
        raise ValueError("the patient file needs a current_medications list (it may be empty)")
    age = record.get("age_years", record.get("age"))
    try:
        age = float(age) if age is not None else None
    except (TypeError, ValueError):
        age = None
    pregnant = record.get("pregnant") is True or str(record.get("pregnant", "")).lower() in {"true", "yes"}
    return Patient(
        patient_id=str(record.get("patient_id", "")),
        age=age,
        sex=str(record.get("sex", "") or ""),
        pregnant=pregnant,
        conditions=_texts(record.get("conditions"), ("name", "display", "condition")),
        allergies=_texts(record.get("allergies"), ("substance", "name", "display")),
        medications=_texts(record.get("current_medications"), ("name", "drug", "medication", "display")),
        labs=_labs(record.get("recent_labs", record.get("labs"))),
    )


def load_patient(path: Path) -> Patient:
    return patient_from_dict(json.loads(Path(path).read_text(encoding="utf-8")))


def _lab(labs: dict[str, float], *names: str) -> float | None:
    for key, value in sorted(labs.items()):
        if any(key == n or (len(n) > 1 and n in key) for n in names):
            return value
    return None


def patient_conditions(patient: Patient) -> list[tuple[str, str]]:
    """(text to match, text to show) for each condition, the pregnancy flag and lab findings."""
    out = [(strip_brackets(text).lower(), text) for text in patient.conditions]
    if patient.pregnant:
        out.append(("pregnancy", "Pregnancy (recorded)"))
    egfr = _lab(patient.labs, "egfr", "gfr")
    if egfr is not None and egfr < 30:
        out.append(("egfr below 30", f"eGFR {egfr:g} (below 30)"))
    potassium = _lab(patient.labs, "potassium", "k", "k+")
    if potassium is not None and potassium > 5.0:
        out.append(("potassium above 5.0", f"Potassium {potassium:g} mmol/L (above 5.0)"))
    qtc = _lab(patient.labs, "qtc")
    if qtc is not None and qtc >= 470:
        out.append(("qtc 470 or more", f"QTc {qtc:g} ms (470 or more)"))
    return out


# --- the check --------------------------------------------------------------------


@dataclass(frozen=True)
class Flag:
    level: str
    type: str
    new_drug: str
    clashes_with: str
    why: str
    source_name: str
    source_url: str
    ref: str


@dataclass
class Result:
    verdict: str
    flags: list[Flag]
    prescribed: list[Name]
    current: list[Name]
    no_record: list[tuple[str, str]]
    avoid_list: list[tuple[str, list[str]]]
    not_checked: list[str]
    ddinter_unloaded: list[str] = field(default_factory=list)  # real DDInter drugs with no rows in the loaded data


def _age_text(rule: ConditionRule) -> str:
    if rule.min_age is not None:
        return f"applies from age {rule.min_age}"
    return f"applies up to age {rule.max_age}"


def check(patient: Patient, prescribed: list[str], ddi: DDInter, rules: Rules) -> Result:
    lexicon = rules.lexicon
    names = [name for text in prescribed for name in lexicon.resolve(text)]
    current = [name for text in patient.medications for name in lexicon.resolve(text)]
    new_drugs = sorted({n.drug for n in names if n.drug})
    current_drugs = sorted({n.drug for n in current if n.drug})
    conditions = patient_conditions(patient)
    age = math.floor(patient.age) if patient.age is not None else None
    flags: set[Flag] = set()
    no_record: set[tuple[str, str]] = set()
    not_checked: set[str] = set()

    for name in current:
        if name.drug is None:
            not_checked.add(f"current medicine '{name.written}' was not recognised ({name.how})")

    def pair(drug: str, other: str, shown: str) -> None:
        record = ddi.get(drug, other)
        if record:
            flags.add(Flag(DDINTER_LEVEL[record.level], "drug-drug", drug, shown, f"DDInter severity: {record.level}",
                           "DDInter", DDINTER_URL, " + ".join(record.ids)))
        else:
            no_record.add((drug, other))
        ddinter_rank = RANK[DDINTER_LEVEL[record.level]] if record and record.level != "Unknown" else len(LEVELS)
        for rule in rules.class_rules:
            matches = (drug in rule.drugs_a and other in rule.drugs_b) or (drug in rule.drugs_b and other in rule.drugs_a)
            if matches and RANK[rule.level] < ddinter_rank:
                flags.add(Flag(rule.level, "drug-drug", drug, shown, rule.why, rule.source_name, rule.source_url,
                               rule.rule_id))

    for drug in new_drugs:
        for other in current_drugs:
            if other != drug:
                pair(drug, other, other)
        for other in new_drugs:
            if other > drug:
                pair(drug, other, f"{other} (also prescribed)")

        for rule in rules.condition_rules:
            if drug not in rule.drugs:
                continue
            hits = sorted({shown for text, shown in conditions if rule.pattern and rule.pattern.search(text)})
            if rule.min_age is not None or rule.max_age is not None:
                if age is None:
                    if rule.pattern is None or hits:
                        not_checked.add(f"{rule.rule_id} for {drug} needs the patient's age ({_age_text(rule)})")
                    continue
                if (rule.min_age is not None and age < rule.min_age) or (rule.max_age is not None and age > rule.max_age):
                    continue
            if rule.pattern is None:
                hits = [f"age {age}"]
            if hits:
                flags.add(Flag(rule.level, "drug-condition", drug, "; ".join(hits), rule.why, rule.source_name,
                               rule.source_url, rule.rule_id))

    for allergy in patient.allergies:
        text = strip_brackets(allergy).lower()
        read = {n.drug for n in lexicon.resolve(allergy, fuzzy=False) if n.drug}
        if not read and not any(group.pattern.search(text) for group in rules.allergy_groups):
            not_checked.add(f"allergy '{allergy}' is not a drug or drug group this skill knows")
        for drug in new_drugs:
            if drug in read:
                flags.add(Flag("AVOID", "allergy", drug, allergy, "Recorded allergy to this drug",
                               "Patient allergy record", "", "allergy-record"))
                continue
            for group in rules.allergy_groups:
                if drug in group.drugs and group.pattern.search(text):
                    flags.add(Flag(group.level, "allergy", drug, allergy, group.why, group.source_name,
                                   group.source_url, group.rule_id))

    avoid: dict[str, set[str]] = {}
    for drug in current_drugs:
        for partner, record in ddi.partners(drug):
            if record.level == "Major" and partner not in current_drugs:
                avoid.setdefault(partner, set()).add(drug)

    def unloaded(drug: str) -> bool:
        return drug in rules.ddinter_names and drug not in ddi.names

    ddinter_unloaded = sorted(d for d in new_drugs if unloaded(d))
    for drug in current_drugs:
        if unloaded(drug):
            not_checked.add(f"current medicine '{drug}' is a DDInter drug with no rows in the DDInter data loaded, "
                            "so its interactions were not checked")

    ordered = sorted(flags, key=lambda f: (RANK[f.level], f.type, f.new_drug, f.clashes_with, f.ref))
    unread = [n for n in names if n.drug is None]
    if ordered:
        verdict = f"FLAGGED ({ordered[0].level})"
    elif unread:
        verdict = "UNKNOWN DRUG"
    elif ddinter_unloaded:
        verdict = NOT_CHECKED_VERDICT
    elif not names:
        verdict = "NO PRESCRIPTION (avoid list only)"
    else:
        verdict = "NO FLAG FOUND"
    return Result(verdict, ordered, names, current, sorted(no_record),
                  sorted((p, sorted(c)) for p, c in avoid.items()), sorted(not_checked), ddinter_unloaded)


# --- outputs --------------------------------------------------------------------


def _cell(text: str) -> str:
    return str(text).replace("|", "\\|").replace("\n", " ")


def _count(n: int, word: str, plural: str = "") -> str:
    return f"{n:,} {word if n == 1 else (plural or word + 's')}"


def unread_lines(result: Result) -> list[str]:
    """One line per prescribed name that was not read, with the closest names for the prescriber to confirm."""
    out = []
    for name in result.prescribed:
        if name.drug is not None:
            continue
        line = f"'{name.written}' was not read, so it was not checked."
        if name.suggestions:
            line += f" Did you mean {' or '.join(name.suggestions)}? Confirm the drug and run the check again with that name."
        else:
            line += " No similar name was found; check the spelling."
        out.append(line)
    return out


def unloaded_lines(result: Result) -> list[str]:
    """One line per prescribed drug that DDInter holds but whose rows were not loaded."""
    return [f"'{drug}' is a DDInter drug, but only part of DDInter was loaded (the bundled demo subset, or an "
            "incomplete download), so its drug-drug interactions were not checked. Run the skill once with internet "
            "access (it downloads DDInter to ~/.cache/clawbio/ddinter) or pass --ddinter-dir with the 14 CSV files "
            f"from {DDINTER_DOWNLOAD_PAGE}. Drug-condition and allergy rules were still checked."
            for drug in result.ddinter_unloaded]


def render_report(patient: Patient, prescribed: list[str], result: Result, data_lines: list[str],
                  warnings: list[str]) -> str:
    about = [f"{patient.age:g} years" if patient.age is not None else "age not given"]
    if patient.sex:
        about.append(patient.sex)
    if patient.pregnant:
        about.append("pregnant")
    lines = [
        "# Prescription check",
        "",
        f"- **Patient**: {patient.patient_id or 'no id'} ({', '.join(about)})",
        f"- **Prescribed**: {', '.join(prescribed) if prescribed else 'nothing (avoid list only)'}",
        f"- **Checked against**: {_count(len(patient.medications), 'current medicine')}, "
        f"{_count(len(patient.conditions), 'condition')}, {_count(len(patient.allergies), 'allergy', 'allergies')}, "
        f"labs: {', '.join(sorted(patient.labs)) or 'none'}",
    ]
    for warning in warnings:
        lines += ["", f"> **Warning**: {warning}"]
    lines += ["", f"## Verdict: {result.verdict}", ""]
    if result.flags:
        lines += ["| Level | Type | New drug | Clashes with | Why | Source |", "|---|---|---|---|---|---|"]
        for flag in result.flags:
            source = f"[{flag.source_name}]({flag.source_url})" if flag.source_url else flag.source_name
            lines.append(f"| **{flag.level}** | {flag.type} | {_cell(flag.new_drug)} | {_cell(flag.clashes_with)} | "
                         f"{_cell(flag.why)} | {_cell(source)} `{flag.ref}` |")
    elif prescribed and not unread_lines(result) and not result.ddinter_unloaded:
        lines.append("No flag found in DDInter or the rule tables. This is not proof of safety.")
    unread = unread_lines(result)
    if unread:
        lines += ["", "### Names that were not read", ""] + [f"- {line}" for line in unread]
    unloaded = unloaded_lines(result)
    if unloaded:
        lines += ["", "### Not checked against DDInter", ""] + [f"- {line}" for line in unloaded]
    lines += ["", "## Names as read", "", "| List | Written | Read as | How |", "|---|---|---|---|"]
    for label, group in (("prescribed", result.prescribed), ("current", result.current)):
        for name in group:
            how = name.how + (f"; closest: {', '.join(name.suggestions)}" if name.suggestions else "")
            lines.append(f"| {label} | {_cell(name.written)} | {_cell(name.drug or 'NOT READ')} | {_cell(how)} |")
    lines += ["", "## Pairs with no DDInter record", ""]
    if result.no_record:
        lines.append("No record is not proof of safety: DDInter may simply not hold the pair.")
        lines.append("")
        lines += [f"- {a} + {b}" for a, b in result.no_record]
    else:
        lines.append("None: every pair checked has a DDInter record.")
    if result.not_checked:
        lines += ["", "## Not checked", ""] + [f"- {line}" for line in result.not_checked]
    lines += ["", "## Avoid list", ""]
    if result.avoid_list:
        lines.append(f"{len(result.avoid_list)} drugs have a Major DDInter interaction with the current medicines. "
                     f"The first {min(AVOID_LIST_SHOWN, len(result.avoid_list))} are below; all are in `avoid_list.csv`.")
        lines.append("")
        lines += [f"- {drug}: with {', '.join(clash)}" for drug, clash in result.avoid_list[:AVOID_LIST_SHOWN]]
    else:
        lines.append("No drug has a Major DDInter interaction with the current medicines.")
    lines += ["", "## Data used", ""] + [f"- {line}" for line in data_lines]
    lines += ["", "---", "", f"*{DISCLAIMER}*", ""]
    return "\n".join(lines)


def _write_csv(path: Path, header: list[str], rows) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def fetch_ddinter(folder: Path, opener=urllib.request.urlopen) -> list[Path]:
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


def _ddinter_files(folder: Path) -> list[Path]:
    if not folder.is_dir():
        raise ValueError(f"--ddinter-dir {folder.name} is not a folder")
    files = sorted(folder.glob("code_*.csv")) or sorted(folder.glob("*.csv"))
    if not files:
        raise ValueError(f"no .csv files in {folder.name}")
    return files


def write_outputs(output_dir: Path, *, patient: Patient, patient_path: Path, prescribed: list[str], result: Result,
                  ddi: DDInter, ddinter_files: list[Path], ddinter_dir: Path | None, rules: Rules,
                  warnings: list[str], command_args: list) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    rule_counts = (f"{len(rules.condition_rules)} drug-condition rules, {len(rules.class_rules)} class rules, "
                   f"{len(rules.allergy_groups)} allergy groups, {len(rules.lexicon.synonyms)} names in synonyms.csv")
    if ddinter_dir:
        newest = max(p.stat().st_mtime for p in ddinter_files)
        ddinter = Dataset("https://ddinter.scbdd.com", "ddinter-download",
                          datetime.fromtimestamp(newest, timezone.utc).date().isoformat())
        ddinter_text = "DDInter download"
    else:
        ddinter = Dataset("https://ddinter.scbdd.com", "ddinter-download (demo subset)", DDINTER_CAPTURED)
        ddinter_text = f"DDInter demo subset (captured {DDINTER_CAPTURED})"
    data_lines = [
        f"{ddinter_text}: {_count(len(ddi.files), 'file')}, {len(ddi.pairs):,} drug pairs; [DDInter]({DDINTER_URL}), "
        "CC BY-NC-SA 4.0",
        f"Rule tables in skills/{SKILL_NAME}/data/ (checked {RULES_CHECKED}): {rule_counts}",
    ]
    (output_dir / "report.md").write_text(render_report(patient, prescribed, result, data_lines, warnings),
                                          encoding="utf-8")
    _write_csv(output_dir / "flags.csv",
               ["level", "type", "new_drug", "clashes_with", "why", "source_name", "source_url", "ref"],
               ([f.level, f.type, f.new_drug, f.clashes_with, f.why, f.source_name, f.source_url, f.ref]
                for f in result.flags))
    _write_csv(output_dir / "avoid_list.csv", ["drug", "major_interaction_with"],
               ([drug, "; ".join(clash)] for drug, clash in result.avoid_list))
    unread = [n.written for n in result.prescribed if n.drug is None]
    write_result_json(
        output_dir,
        skill=SKILL_NAME,
        version=VERSION,
        summary={
            "verdict": result.verdict,
            "top_level": result.flags[0].level if result.flags else None,
            "n_flags": len(result.flags),
            "prescribed": sorted({n.drug for n in result.prescribed if n.drug}),
            "unknown_drugs": unread,
            "not_checked_ddinter_not_loaded": result.ddinter_unloaded,
            "did_you_mean": {n.written: list(n.suggestions) for n in result.prescribed if n.drug is None},
        },
        data={
            "flags": [asdict(f) for f in result.flags],
            "names": [{"list": label, **asdict(n)} for label, group in
                      (("prescribed", result.prescribed), ("current", result.current)) for n in group],
            "no_record_pairs": [list(p) for p in result.no_record],
            "not_checked": result.not_checked,
            "avoid_list_count": len(result.avoid_list),
            "warnings": warnings,
        },
        input_checksum=hashlib.sha256(Path(patient_path).read_bytes()).hexdigest(),
        datasets=[ddinter] + [Dataset("clawbio", f"skills/{SKILL_NAME}/data/{name}", RULES_CHECKED)
                              for name in RULE_FILES],
    )
    write_portable_commands_sh(
        output_dir,
        ReproCommand(Path("skills") / SKILL_DIR.name / Path(__file__).name, command_args, comment="Re-run the prescription check"),
        repo_root=REPO_ROOT,
    )
    write_environment_yml(output_dir, "clawbio-prescription-checker", pip_deps=[])
    write_checksums([output_dir / n for n in ("report.md", "result.json", "flags.csv", "avoid_list.csv")],
                    output_dir, anchor=output_dir)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Flag a new prescription against a patient's medicines, "
                                                 "conditions and allergies.")
    parser.add_argument("--input", "--patient", dest="patient", type=Path,
                        help="Patient JSON (current_medications, conditions, allergies, labs)")
    parser.add_argument("--prescribe", default="", help="Drug(s) to check, comma-separated")
    parser.add_argument("--ddinter-dir", type=Path, help="Folder with the DDInter download (code_*.csv)")
    parser.add_argument("--no-fetch", action="store_true",
                        help="Do not download DDInter; use --ddinter-dir as is, or the bundled demo subset")
    parser.add_argument("--demo", action="store_true", help="Synthetic 85-year-old, ibuprofen, bundled subset")
    parser.add_argument("--output", type=Path, required=True, help="Output folder")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    prescribe = args.prescribe
    try:
        if args.demo:
            patient_path = DEMO_PATIENT
            prescribe = prescribe or DEMO_PRESCRIPTION
        elif args.patient is None:
            raise ValueError("give --input (or --patient) with a patient JSON file, or --demo")
        else:
            patient_path = args.patient
        patient = load_patient(patient_path)
        fetch_error = ""
        ddinter_dir = args.ddinter_dir
        if ddinter_dir is None and not args.demo and not args.no_fetch:
            ddinter_dir = DDINTER_CACHE
        if ddinter_dir is not None and not args.no_fetch:
            try:
                fetch_ddinter(ddinter_dir)
            except (OSError, ValueError) as exc:
                fetch_error = f"{type(exc).__name__}: {exc}"
                ddinter_dir = None  # fall back to the bundled subset, with a warning below
        ddinter_files = _ddinter_files(ddinter_dir) if ddinter_dir else [DEMO_SUBSET]
        ddi = DDInter.load(ddinter_files)
        rules = load_rules(ddi)
    except (OSError, ValueError) as exc:
        print(f"prescription-checker: {exc}", file=sys.stderr)
        return 2

    prescribed = [part.strip() for part in prescribe.split(",") if part.strip()]
    result = check(patient, prescribed, ddi, rules)
    warnings = []
    if fetch_error:
        warnings.append(f"Could not download DDInter ({fetch_error}). Falling back to the bundled demo subset, which "
                        "only holds pairs with the demo patient's six medicines, so drugs outside it are reported as "
                        "not checked. Run the skill once with internet access (it downloads DDInter to "
                        f"~/.cache/clawbio/ddinter) or pass --ddinter-dir with the 14 CSV files from {DDINTER_DOWNLOAD_PAGE}.")
    elif not ddinter_dir and not args.demo:
        warnings.append("Drug-drug pairs were checked against the bundled DDInter demo subset, which only holds "
                        "pairs with the demo patient's six medicines (--no-fetch). Drop --no-fetch to download the full "
                        "DDInter tables.")
    for warning in warnings:
        print(f"WARNING: {warning}")

    command_args: list = ["--demo"] if args.demo else ["--input", ReproPath(patient_path)]
    if args.prescribe:
        command_args += ["--prescribe", args.prescribe]
    if args.ddinter_dir:
        command_args += ["--ddinter-dir", ReproPath(args.ddinter_dir)]
    if args.no_fetch:
        command_args.append("--no-fetch")
    command_args += ["--output", ReproPath(args.output, anchor="output_dir")]
    write_outputs(args.output, patient=patient, patient_path=patient_path, prescribed=prescribed, result=result,
                  ddi=ddi, ddinter_files=ddinter_files, ddinter_dir=ddinter_dir, rules=rules,
                  warnings=warnings, command_args=command_args)

    print(f"Verdict: {result.verdict} ({len(result.flags)} flags)")
    for flag in result.flags:
        print(f"  {flag.level:8} {flag.type:15} {flag.new_drug} x {flag.clashes_with} [{flag.ref}]")
    for line in unread_lines(result):
        print(f"  NOT READ {line}")
    for line in unloaded_lines(result):
        print(f"  NOT CHECKED {line}")
    print(f"Report: {args.output.name}/report.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
