"""
test_pharmgx.py — Automated test suite for PharmGx Reporter

Run with: pytest skills/pharmgx-reporter/tests/test_pharmgx.py -v

Uses the FIXED demo patient (demo_patient.txt) with known genotypes
so that all assertions are deterministic and reproducible.
"""

import re
import json
import subprocess
import sys
from pathlib import Path

import pytest
from hypothesis import example, given, settings, strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner

sys.path.insert(0, str(Path(__file__).parent.parent))

from pharmgx_reporter import (
    CPIC_TABLES_CHECKED,
    PGX_SNPS,
    GENE_DEFS,
    GUIDELINES,
    _EVIDENCE_BADGE_CLASS,
    detect_format,
    parse_file,
    call_diplotype,
    call_phenotype,
    phenotype_to_key,
    get_warfarin_rec,
    lookup_drugs,
    lookup_single_drug,
    format_dosage_card,
    generate_report,
    generate_html_report,
    enrich_with_clinpgx,
    _evidence_cell_html,
    _evidence_level_html,
    _normalise_chrom,
    flip_genotype,
)

DEMO = Path(__file__).parent.parent / "demo_patient.txt"


# ── Parsing ────────────────────────────────────────────────────────────────────

def test_detect_format_23andme():
    lines = DEMO.read_text().split("\n")
    assert detect_format(lines) == "23andme"


def test_parse_file_finds_all_pgx_snps():
    fmt, total_snps, pgx_snps, _ref = parse_file(str(DEMO))
    assert fmt == "23andme"
    assert total_snps == 23  # 23 PGx SNPs present on the 23andMe v5 chip (Corpasome, incl. MTHFR)
    assert len(pgx_snps) == 23, (
        f"Expected 23 PGx SNPs (Corpasome v5 chip coverage), got {len(pgx_snps)}"
    )


def test_parse_file_genotype_values():
    _, _, pgx, _ = parse_file(str(DEMO))
    # CYP2C19 *2 het
    assert pgx["rs4244285"]["genotype"] == "AG"
    # CYP2D6 *4 ref (Corpasome: no *4 variant)
    assert pgx["rs3892097"]["genotype"] == "CC"
    # VKORC1 hom variant (Corpasome: TT = high warfarin sensitivity)
    assert pgx["rs9923231"]["genotype"] == "TT"


# ── Star Allele Calling ───────────────────────────────────────────────────────

def _profiles():
    """Build profiles from demo patient for reuse across tests."""
    _, _, pgx, _ = parse_file(str(DEMO))
    profiles = {}
    for gene in GENE_DEFS:
        diplotype = call_diplotype(gene, pgx)
        phenotype = call_phenotype(gene, diplotype)
        profiles[gene] = {"diplotype": diplotype, "phenotype": phenotype}
    return profiles


def test_cyp2c19_diplotype():
    """Demo patient: rs4244285 AG (*2 het) + rs12248560 CT (*17 het) → *2/*17."""
    p = _profiles()
    assert p["CYP2C19"]["diplotype"] == "*2/*17"  # CPIC star order, not *17/*2


def test_cyp2d6_diplotype():
    """Demo patient: rs16947 AG (*2 het) + rs28371725 CT (*41 het) → *2/*41."""
    p = _profiles()
    assert p["CYP2D6"]["diplotype"] == "*2/*41"


def test_vkorc1_genotype():
    """Demo patient: rs9923231 TT → TT diplotype (hom variant)."""
    p = _profiles()
    assert p["VKORC1"]["diplotype"] == "TT"


@pytest.mark.parametrize("gt,effect,phenotype", [
    ("TT", "not carried", "Normal Function"),
    ("CT", "no_function", "Decreased Function"),
    ("TC", "no_function", "Decreased Function"),
    ("CC", "no_function", "Poor Function"),
])
def test_slco1b1_clinical_allele_effect(gt, effect, phenotype):
    """CPIC allele 779286 (clinicalfunctionalstatus), statin guideline Table 1, PMID 35152405."""
    gene = "SLCO1B1"
    assert GENE_DEFS[gene]["variants"]["rs4149056"]["effect"] == "no_function"
    _, _, pgx, _ = parse_file(str(DEMO))
    pgx["rs4149056"]["genotype"] = gt
    diplotype = call_diplotype(gene, pgx)
    profiles = _profiles()
    profiles[gene] = {"diplotype": diplotype, "phenotype": call_phenotype(gene, diplotype)}
    assert profiles[gene]["phenotype"] == phenotype

    args = (str(DEMO), "23andme", len(pgx), pgx, profiles, lookup_drugs(profiles))
    assert f"| rs4149056 | SLCO1B1 | *5 | {gt} | {effect} |" in generate_report(*args)
    row = f"<td>rs4149056</td><td>SLCO1B1</td><td>*5</td><td>{gt}</td><td>{effect}</td>"
    assert row in generate_html_report(*args)


def test_slco1b1_genotype():
    """Demo patient: rs4149056 TT → TT diplotype (ref, normal function)."""
    p = _profiles()
    assert p["SLCO1B1"]["diplotype"] == "TT"


def test_cyp3a5_diplotype():
    """Demo patient: rs776746 GG (*3 hom) → *3/*3."""
    p = _profiles()
    assert p["CYP3A5"]["diplotype"] == "*3/*3"


# ── Phenotype Assignment ──────────────────────────────────────────────────────

def test_nudt15_clinical_allele_effect():
    """CPIC clinicalfunctionalstatus, allele 779071, definition 779070 (2026-12-15)."""
    variant = GENE_DEFS["NUDT15"]["variants"]["rs147390019"]
    assert variant == {"allele": "*4", "alt": "A", "effect": "no_function"}
    _, _, pgx, _ = parse_file(str(DEMO))
    pgx["rs147390019"] = {**PGX_SNPS["rs147390019"], "genotype": "GA"}
    profiles = _profiles()
    diplotype = call_diplotype("NUDT15", pgx)
    profiles["NUDT15"] = {"diplotype": diplotype, "phenotype": call_phenotype("NUDT15", diplotype)}
    args = (str(DEMO), "23andme", len(pgx), pgx, profiles, lookup_drugs(profiles))
    assert "| rs147390019 | NUDT15 | *4 | GA | no_function |" in generate_report(*args)
    row = "<td>rs147390019</td><td>NUDT15</td><td>*4</td><td>GA</td><td>no_function</td>"
    assert row in generate_html_report(*args)


@pytest.mark.parametrize("gene,calls,diplotype,phenotype", [
    ("NUDT15", {"rs116855232": "CC", "rs147390019": "GA"}, "*1/*4", "Intermediate Metabolizer"),
    ("NUDT15", {"rs116855232": "CC", "rs147390019": "AA"}, "*4/*4", "Poor Metabolizer"),
])
def test_nudt15_clinical_phenotypes(gene, calls, diplotype, phenotype):
    """CPIC /v1/diplotype, 2026-12-15."""
    snps = {key: {"genotype": gt} for key, gt in calls.items()}
    assert call_diplotype(gene, snps) == diplotype
    assert call_phenotype(gene, diplotype) == phenotype


def test_nudt15_known_pair_and_unphased_markers():
    """CPIC /v1/diplotype NUDT15 *3/*4. Unphased input must keep the phase guard."""
    assert call_phenotype("NUDT15", "*3/*4") == "Poor Metabolizer"
    calls = {"rs116855232": {"genotype": "CT"}, "rs147390019": {"genotype": "GA"}}
    assert call_diplotype("NUDT15", calls).startswith("Indeterminate (phase ambiguity")


def test_cyp2c19_intermediate():
    """CYP2C19 *2 het + *17 het: CPIC diplotype table assigns *2/*17 Intermediate (#989)."""
    p = _profiles()
    assert p["CYP2C19"]["phenotype"] == "Intermediate Metabolizer"


# Each pair is a no-function allele with a normal/increased-function allele, so
# cis and trans give the same phenotype and the CPIC diplotype table applies.
# Expected values from api.cpicpgx.org/v1/diplotype (generesult), e.g.
# genesymbol=eq.CYP2C19&diplotype=eq.*2/*17 -> "Intermediate Metabolizer".
@pytest.mark.parametrize("gene, genotypes, diplotype, phenotype", [
    ("CYP2C19", {"rs4244285": "AG", "rs12248560": "CT"}, "*2/*17", "Intermediate Metabolizer"),
    ("CYP2C19", {"rs4986893": "AG", "rs12248560": "CT"}, "*3/*17", "Intermediate Metabolizer"),
    ("CYP2C19", {"rs28399504": "AG", "rs12248560": "CT"}, "*4/*17", "Intermediate Metabolizer"),
    ("CYP2D6", {"rs3892097": "CT", "rs16947": "AG"}, "*2/*4", "Intermediate Metabolizer"),
    ("CYP2D6", {"rs5030655": "AC", "rs16947": "AG"}, "*2/*6", "Intermediate Metabolizer"),
])
def test_no_function_with_normal_or_increased_het_takes_cpic_call(gene, genotypes, diplotype, phenotype):
    """Phase cannot change these phenotypes, so they are not withheld as phase-ambiguous (#989)."""
    d = call_diplotype(gene, {r: {"genotype": g} for r, g in genotypes.items()})
    assert d == diplotype
    assert call_phenotype(gene, d) == phenotype


def _reports_for(genotypes):
    pgx = {r: {**PGX_SNPS[r], "genotype": g} for r, g in genotypes.items()}
    p = {}
    for gene in GENE_DEFS:
        d = call_diplotype(gene, pgx)
        p[gene] = {"diplotype": d, "phenotype": call_phenotype(gene, d)}
    results = lookup_drugs(p)
    return (generate_report(str(DEMO), "23andme", len(pgx), pgx, p, results),
            generate_html_report(str(DEMO), "23andme", len(pgx), pgx, p, results))


@pytest.mark.parametrize("genotypes, note", [
    ({"rs4244285": "AG", "rs12248560": "CT"}, "CYP2C19 \\*2/\\*17: genotype data cannot tell"),
    ({"rs3892097": "CT", "rs16947": "AG"}, "CYP2D6 \\*2/\\*4: genotype data cannot tell"),
])
def test_phase_note_beside_released_het_het_call(genotypes, note):
    """A released het/het call carries a cis/trans note in both reports (#989)."""
    md, html = _reports_for(genotypes)
    assert f"**Phase note**: {note}" in md
    assert note.replace("\\", "") in html


@pytest.mark.parametrize("genotypes", [
    {"rs4244285": "AG", "rs12248560": "TT"},   # CYP2C19 *17 hom + *2 het
    {"rs3892097": "CT", "rs16947": "AA"},      # CYP2D6 *2 hom + *4 het
    {"rs4244285": "AG"},                       # CYP2C19 *1/*2
])
def test_no_phase_note_without_het_het_release(genotypes):
    """Homozygous-plus-heterozygous and ordinary calls get no phase note."""
    md, html = _reports_for(genotypes)
    assert "Phase note" not in md
    assert "Phase note" not in html


@pytest.mark.parametrize("gene, genotypes", [
    ("CYP2C19", {"rs4244285": "AG", "rs4986893": "AG"}),   # *2/*3 (PM) vs *1/(*2+*3) (IM)
    ("TPMT", {"rs1800460": "CT", "rs1142345": "CT"}),      # *3B/*3C (PM) vs *1/*3A (IM)
    ("CYP2B6", {"rs28399499": "CT", "rs3745274": "GT"}),    # *9/*18 (PM) vs *1/(*9+*18) (IM)
])
def test_two_reduced_function_hets_stay_phase_ambiguous(gene, genotypes):
    """Two heterozygous no/decreased-function alleles are still withheld (phase-dependent here)."""
    d = call_diplotype(gene, {r: {"genotype": g} for r, g in genotypes.items()})
    assert d.startswith("Indeterminate (phase ambiguity")


def test_cyp2d6_star2_star41_is_normal():
    """CYP2D6 *2/*41: activity score 1 + 0.5 = 1.5 → Normal Metabolizer (CPIC)."""
    p = _profiles()
    assert p["CYP2D6"]["phenotype"] == "Normal Metabolizer"


# CYP2D6 *41 (rs28371725) and *10 (rs1065852) sit on a *2 backbone, so rs16947 (the
# panel's *2 marker) is usually also present. The decreased-function allele must not be
# dropped in favour of *2. Expected calls: CPIC CYP2D6 guideline (Caudle et al. 2020,
# PMID 31647186) — *41/*41 and *10/*10 are Intermediate Metabolizers, *2/*41 and *2/*10 Normal.
_CYP2D6_REF = {"rs3892097": "CC", "rs5030655": "TT", "rs16947": "GG",
               "rs1065852": "CC", "rs28371725": "CC"}


def _cyp2d6(**changes):
    """(diplotype, phenotype) for CYP2D6 from the reference panel with rsid=genotype overrides."""
    pgx = {r: {"genotype": g} for r, g in {**_CYP2D6_REF, **changes}.items()}
    d = call_diplotype("CYP2D6", pgx)
    return d, call_phenotype("CYP2D6", d)


@pytest.mark.parametrize("changes, alleles, phenotype", [
    ({"rs16947": "AA", "rs28371725": "TT"}, {"*41"}, "Intermediate Metabolizer"),
    ({"rs16947": "AA", "rs1065852": "TT"}, {"*10"}, "Intermediate Metabolizer"),
    ({"rs16947": "AG", "rs28371725": "TT"}, {"*41"}, "Intermediate Metabolizer"),
    ({"rs16947": "AA", "rs28371725": "CT"}, {"*2", "*41"}, "Normal Metabolizer"),
    ({"rs16947": "AA", "rs1065852": "CT"}, {"*2", "*10"}, "Normal Metabolizer"),
    ({"rs16947": "AA", "rs1065852": "CT", "rs28371725": "CT"}, {"*10", "*41"}, "Intermediate Metabolizer"),
    ({"rs16947": "AG", "rs28371725": "CT"}, {"*2", "*41"}, "Normal Metabolizer"),
    ({"rs16947": "AA"}, {"*2"}, "Normal Metabolizer"),
])
def test_cyp2d6_decreased_function_wins_over_star2_backbone(changes, alleles, phenotype):
    diplotype, pheno = _cyp2d6(**changes)
    assert set(diplotype.split("/")) == alleles, diplotype
    assert pheno == phenotype


def test_cyp2d6_star41_homozygous_on_star2_backbone_cautions_substrates():
    """Issue #1080: *2 backbone + *41/*41 was called *2/*2 and 14 substrates read STANDARD."""
    profiles = {"CYP2D6": dict(zip(("diplotype", "phenotype"),
                                   _cyp2d6(rs16947="AA", rs28371725="TT")))}
    results = lookup_drugs(profiles)
    cautioned = {d["drug"] for d in results["caution"] if d["gene"] == "CYP2D6"}
    assert cautioned == {
        "Codeine", "Tramadol", "Hydrocodone", "Tamoxifen", "Amitriptyline", "Nortriptyline",
        "Desipramine", "Imipramine", "Doxepin", "Trimipramine", "Clomipramine", "Risperidone",
        "Haloperidol", "Propafenone",
    }


@given(marker=st.sampled_from([("rs1065852", "*10"), ("rs28371725", "*41")]),
       copies=st.integers(0, 2),
       backbone=st.sampled_from(["GG", "AG", "AA"]))
@example(marker=("rs28371725", "*41"), copies=2, backbone="AA")
@example(marker=("rs1065852", "*10"), copies=2, backbone="AA")
@settings(deadline=None)
def test_cyp2d6_decreased_function_copies_never_dropped(marker, copies, backbone):
    """Every *10 or *41 copy is reported whatever the rs16947 (*2) genotype is."""
    rsid, allele = marker
    diplotype, _ = _cyp2d6(rs16947=backbone, **{rsid: "C" * (2 - copies) + "T" * copies})
    assert diplotype.split("/").count(allele) == copies, diplotype


def test_vkorc1_high_sensitivity():
    """VKORC1 TT (hom variant) → High Warfarin Sensitivity per CPIC."""
    p = _profiles()
    assert p["VKORC1"]["phenotype"] == "High Warfarin Sensitivity"


def test_slco1b1_normal():
    """SLCO1B1 TT (ref) → Normal Function per CPIC."""
    p = _profiles()
    assert p["SLCO1B1"]["phenotype"] == "Normal Function"


def test_cyp3a5_nonexpressor():
    p = _profiles()
    assert p["CYP3A5"]["phenotype"] == "CYP3A5 Non-expressor"


def test_mthfr_forward_strand_conversion_hom_1298():
    """677GG/1298GG (raw 23andMe fwd-strand) → CPIC 677CC/1298CC."""
    pgx = {
        "rs1801133": {"genotype": "GG", "gene": "MTHFR", "allele": "677T", "effect": "decreased_function"},
        "rs1801131": {"genotype": "GG", "gene": "MTHFR", "allele": "1298C", "effect": "decreased_function"},
    }
    diplotype = call_diplotype("MTHFR", pgx)
    assert diplotype == "677CC/1298CC", f"Expected 677CC/1298CC, got {diplotype}"


def test_mthfr_forward_strand_conversion_corpas():
    """Manuel Corpas fwd-strand rs1801133=GG, rs1801131=GT → CPIC 677CC/1298AC → Intermediate Activity."""
    pgx = {
        "rs1801133": {"genotype": "GG", "gene": "MTHFR", "allele": "677T", "effect": "decreased_function"},
        "rs1801131": {"genotype": "GT", "gene": "MTHFR", "allele": "1298C", "effect": "decreased_function"},
    }
    diplotype = call_diplotype("MTHFR", pgx)
    assert diplotype == "677CC/1298AC", f"Expected 677CC/1298AC, got {diplotype}"
    assert call_phenotype("MTHFR", diplotype) == "Reduced MTHFR enzyme activity (677CT)"


def test_mthfr_level2_reduced():
    """MTHFR 677TT/1298AA: DPWG guideline: Strongly reduced MTHFR enzyme activity."""
    assert call_phenotype("MTHFR", "677TT/1298AA") == "Strongly reduced MTHFR enzyme activity (677TT)"


def test_mthfr_level2_intermediate():
    """MTHFR 677CT/1298AA: DPWG guideline: Reduced MTHFR enzyme activity."""
    assert call_phenotype("MTHFR", "677CT/1298AA") == "Reduced MTHFR enzyme activity (677CT)"


def test_dpyd_normal_or_indeterminate():
    """DPYD with no risk alleles: Normal if fully covered, Indeterminate if partial."""
    p = _profiles()
    pheno = p["DPYD"]["phenotype"]
    assert "Normal" in pheno or "Indeterminate" in pheno, f"Unexpected DPYD phenotype: {pheno}"


def test_tpmt_normal_or_indeterminate():
    """TPMT with no risk alleles: Normal if fully covered, Indeterminate if partial."""
    p = _profiles()
    pheno = p["TPMT"]["phenotype"]
    assert "Normal" in pheno or "Indeterminate" in pheno, f"Unexpected TPMT phenotype: {pheno}"


# ── Drug Recommendations ──────────────────────────────────────────────────────

def test_drug_lookup_returns_all_categories():
    p = _profiles()
    results = lookup_drugs(p)
    assert "standard" in results
    assert "caution" in results
    assert "avoid" in results
    total = sum(len(v) for v in results.values())
    assert total > 0


def test_clopidogrel_caution_for_cyp2c19_star2_star17():
    """CYP2C19 *2/*17 is Intermediate (CPIC) -> Clopidogrel caution, not indeterminate (#989)."""
    p = _profiles()
    results = lookup_drugs(p)
    clop = [d for d in results["caution"] if d["drug"] == "Clopidogrel"]
    assert len(clop) == 1, "Clopidogrel should be caution for a CYP2C19 Intermediate Metabolizer"


def test_codeine_standard_for_normal_cyp2d6():
    """CYP2D6 *2/*41 → Normal Metabolizer → Codeine should be standard."""
    p = _profiles()
    results = lookup_drugs(p)
    codeine = [d for d in results["standard"] if d["drug"] == "Codeine"]
    assert len(codeine) == 1, "Codeine should be in standard list for CYP2D6 NM"


def test_simvastatin_standard_for_normal_slco1b1():
    """SLCO1B1 TT → Normal Function → Simvastatin should be standard."""
    p = _profiles()
    results = lookup_drugs(p)
    simva = [d for d in results["standard"] if d["drug"] == "Simvastatin"]
    assert len(simva) == 1, "Simvastatin should be in standard list for SLCO1B1 Normal Function"


def test_warfarin_avoid_for_high_vkorc1_sensitivity():
    """Demo patient VKORC1 TT → High Warfarin Sensitivity → warfarin should be avoid."""
    p = _profiles()
    results = lookup_drugs(p)
    warfarin = [d for d in results.get("avoid", []) if d["drug"].lower() == "warfarin"]
    assert len(warfarin) == 1, "Warfarin should be in avoid list for High Warfarin Sensitivity"


# ── get_warfarin_rec ──────────────────────────────────────────────────────────

def test_get_warfarin_rec_returns_tuple():
    """get_warfarin_rec must always return a (classification, note) tuple."""
    result = get_warfarin_rec(_profiles())
    assert isinstance(result, tuple) and len(result) == 2


def test_get_warfarin_rec_standard():
    profiles = {
        "CYP2C9": {"phenotype": "Normal Metabolizer"},
        "VKORC1": {"phenotype": "Normal Sensitivity"},
    }
    cls, note = get_warfarin_rec(profiles)
    assert cls == "standard"
    assert note is None


def test_get_warfarin_rec_avoid_high_vkorc1():
    profiles = {
        "CYP2C9": {"phenotype": "Normal Metabolizer"},
        "VKORC1": {"phenotype": "High Warfarin Sensitivity"},
    }
    cls, note = get_warfarin_rec(profiles)
    assert cls == "avoid"
    assert note is None


def test_get_warfarin_rec_avoid_poor_cyp2c9():
    profiles = {
        "CYP2C9": {"phenotype": "Poor Metabolizer"},
        "VKORC1": {"phenotype": "Normal Sensitivity"},
    }
    cls, note = get_warfarin_rec(profiles)
    assert cls == "avoid"
    assert note is None


def test_get_warfarin_rec_indeterminate_missing_cyp2c9():
    """Missing CYP2C9 → indeterminate with a non-None note."""
    cls, note = get_warfarin_rec({"VKORC1": {"phenotype": "Normal Sensitivity"}})
    assert cls == "indeterminate"
    assert note is not None and "CYP2C9" in note


def test_get_warfarin_rec_indeterminate_missing_vkorc1():
    """Missing VKORC1 → indeterminate with a non-None note."""
    cls, note = get_warfarin_rec({"CYP2C9": {"phenotype": "Normal Metabolizer"}})
    assert cls == "indeterminate"
    assert note is not None and "VKORC1" in note


def test_lookup_drugs_warfarin_note_field_when_indeterminate():
    """When warfarin is indeterminate, the entry must carry a 'note' key."""
    p = _profiles()
    p["CYP2C9"] = {"diplotype": "?", "phenotype": ""}
    p["VKORC1"] = {"diplotype": "?", "phenotype": ""}
    results = lookup_drugs(p)
    warfarin_entries = [
        d for cat in results.values() for d in cat if d["drug"].lower() == "warfarin"
    ]
    assert len(warfarin_entries) == 1
    assert "note" in warfarin_entries[0]
    assert warfarin_entries[0]["note"]


def test_lookup_drugs_warfarin_no_note_when_avoid():
    """When warfarin is avoid (no note), the 'note' key should be absent."""
    profiles = {
        "CYP2C9": {"phenotype": "Normal Metabolizer"},
        "VKORC1": {"phenotype": "High Warfarin Sensitivity"},
    }
    # Merge with full profiles so non-warfarin lookups don't KeyError
    p = _profiles()
    p["CYP2C9"] = profiles["CYP2C9"]
    p["VKORC1"] = profiles["VKORC1"]
    results = lookup_drugs(p)
    warfarin_entries = [d for d in results.get("avoid", []) if d["drug"].lower() == "warfarin"]
    assert len(warfarin_entries) == 1
    assert "note" not in warfarin_entries[0]


# ── format_dosage_card note override ─────────────────────────────────────────

def _minimal_result(classification, note=None):
    r = {
        "drug": "Warfarin", "brand": "Coumadin", "class": "Anticoagulant",
        "gene": "CYP2C9 + VKORC1",
        "diplotype": "CYP2C9 *1/*1 / VKORC1 TT",
        "phenotype": "Normal / High Warfarin Sensitivity",
        "classification": classification,
    }
    if note:
        r["note"] = note
    return r


def test_format_dosage_card_uses_note_over_default_text():
    # Note is word-wrapped in the card; check a substring that fits on one line.
    custom_note = "CYP2C9 not genotyped. Clinical testing recommended."
    card = format_dosage_card(_minimal_result("indeterminate", note=custom_note))
    assert "CYP2C9 not genotyped" in card
    assert "Insufficient data" not in card  # default text should be suppressed


def test_format_dosage_card_falls_back_to_cls_text_without_note():
    card = format_dosage_card(_minimal_result("caution"))
    assert "Dose adjustment" in card


# ── Phenotype Key Mapping ─────────────────────────────────────────────────────

def test_phenotype_key_mapping():
    assert phenotype_to_key("Normal Metabolizer") == "normal_metabolizer"
    assert phenotype_to_key("Poor Metabolizer") == "poor_metabolizer"
    assert phenotype_to_key("High Warfarin Sensitivity") == "high_warfarin_sensitivity"
    assert phenotype_to_key("CYP3A5 Non-expressor") == "poor_metabolizer"
    assert phenotype_to_key("Normal (inferred)") == "normal_metabolizer"


# ── Report Generation ─────────────────────────────────────────────────────────

def test_report_contains_key_sections():
    _, _, pgx, _ = parse_file(str(DEMO))
    p = _profiles()
    results = lookup_drugs(p)
    report = generate_report(str(DEMO), "23andme", 31, pgx, p, results)
    assert "# ClawBio PharmGx Report" in report
    assert "Drug Response Summary" in report
    assert "Gene Profiles" in report
    assert "Detected Variants" in report
    assert "Disclaimer" in report
    assert "Methods" in report
    assert "Reproducibility" in report


def test_report_contains_disclaimer():
    _, _, pgx, _ = parse_file(str(DEMO))
    p = _profiles()
    results = lookup_drugs(p)
    report = generate_report(str(DEMO), "23andme", 31, pgx, p, results)
    # The exact ClawBio wording (AGENTS.md); report.md is now sent on its own, with no PDF footer to add it.
    from clawbio.common.report import DISCLAIMER

    assert DISCLAIMER in report


def test_genes_not_assessed_table_excludes_panel_genes():
    """A gene the SNP panel genotypes must not also be listed as not assessed.

    Regression: the table listed CYP2B6 while the same report called it *1/*9
    from rs3745274 and flagged efavirenz and methadone on it.
    """
    _, _, pgx, _ = parse_file(str(DEMO))
    p = _profiles()
    report = generate_report(str(DEMO), "23andme", 31, pgx, p, lookup_drugs(p))
    section = report.split("## Genes Not Assessed by This Panel", 1)[1].split("\n---\n", 1)[0]
    listed = {row.split("|")[1].strip().split("\\*")[0] for row in section.splitlines()
              if row.startswith("| ") and not row.startswith("| Gene ")}
    panel_genes = {snp["gene"] for snp in PGX_SNPS.values()}
    assert listed, "table should still list the genes the panel cannot assess"
    assert not listed & panel_genes


def test_report_renders_standard_classification_token():
    """Standard-classified drugs must render the literal STANDARD token, not 'OK'.

    Regression for Tessl eval 019e83b8 scenario 1: the STANDARD bucket scored
    0/8 because standard drugs displayed as 'OK', so no STANDARD token appeared
    anywhere in the report (avoid/caution/indeterminate all rendered correctly).
    """
    _, _, pgx, _ = parse_file(str(DEMO))
    p = _profiles()
    results = lookup_drugs(p)
    assert len(results["standard"]) > 0, "demo patient should have >=1 standard drug"
    report = generate_report(str(DEMO), "23andme", 31, pgx, p, results)
    assert "STANDARD" in report, "report must label standard-dosing drugs as STANDARD"


@pytest.mark.parametrize(("extra", "missing"), [
    ("", "*5, *6, *8 or *11"),
    ("rs28371686\t10\t1\tCC\nrs9332131\t10\t2\t--\n", "*6, *8 or *11"),
    ("rs28371686\t10\t1\tCC\nrs9332131\t10\t2\tII\n"
     "rs7900194\t10\t3\tGG\nrs28371685\t10\t4\tCC\n", None),
])
def test_warfarin_coverage_html(tmp_path, extra, missing):
    """CPIC warfarin (2017), p. 16. Check input coverage before panel filtering."""
    source = tmp_path / "input.txt"
    source.write_text(DEMO.read_text() + "\n" + extra)
    subprocess.run([sys.executable, str(DEMO.with_name("pharmgx_reporter.py")),
                    "--input", str(source), "--no-enrich", "--output", str(tmp_path)],
                   check=True, capture_output=True)
    html = (tmp_path / "report.html").read_text()
    prefix = "Warfarin · The input file has no results for CYP2C9 "
    assert html.count(prefix) == int(missing is not None)
    if missing:
        assert prefix + missing + "." in html


def test_variant_table_marks_uncarried_alleles_not_carried():
    """Homozygous reference calls must read 'not carried', never a variant effect."""
    _, _, pgx, _ = parse_file(str(DEMO))
    p = _profiles()
    results = lookup_drugs(p)
    report = generate_report(str(DEMO), "23andme", 31, pgx, p, results)
    html = generate_html_report(str(DEMO), "23andme", 31, pgx, p, results)

    rows = {}
    in_table = False
    for line in report.splitlines():
        if line.startswith("## Detected Variants"):
            in_table = True
        elif in_table and line.startswith("---"):
            break
        elif in_table and line.startswith("| rs"):
            cells = [c.strip() for c in line.strip("|").split("|")]
            rows[cells[0]] = cells

    assert rows["rs4986893"][4] == "not carried"
    assert rows["rs1801133"][4] == "not carried"
    assert rows["rs4244285"][4] == "no_function"
    assert rows["rs776746"][4] == "no_function"
    assert rows["rs9923231"][4] == "decreased_expression"
    assert rows["rs1801131"][4] == "decreased_function"

    assert "<td>rs4986893</td><td>CYP2C19</td><td>*3</td><td>GG</td><td>not carried</td>" in html
    assert "<td>rs1801133</td><td>MTHFR</td><td>677T</td><td>GG</td><td>not carried</td>" in html


@settings(deadline=None)
@given(
    rsid=st.sampled_from(sorted(PGX_SNPS)),
    a1=st.sampled_from("ACGT"),
    a2=st.sampled_from("ACGT"),
)
def test_variant_table_never_pairs_hom_ref_with_variant_effect(rsid, a1, a2):
    """Any genotype without the panel alt allele must report 'not carried'."""
    info = PGX_SNPS[rsid]
    gene = info["gene"]
    alt = GENE_DEFS[gene]["variants"][rsid]["alt"].upper()
    gt = a1 + a2
    pgx = {rsid: {"genotype": gt, **info}}

    profiles = {g: {"diplotype": "NOT_TESTED", "phenotype": "Indeterminate (not genotyped)"} for g in GENE_DEFS}
    diplotype = call_diplotype(gene, pgx)
    profiles[gene] = {"diplotype": diplotype, "phenotype": call_phenotype(gene, diplotype)}
    report = generate_report(str(DEMO), "23andme", 1, pgx, profiles, lookup_drugs(profiles))

    row_line = next(line for line in report.splitlines() if line.startswith(f"| {rsid} |"))
    effect_cell = [c.strip() for c in row_line.strip("|").split("|")][4]

    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    norm_gt = gt
    if (
        (rsid == "rs1801133" and set(gt) <= {"G", "A"})
        or (rsid == "rs1801131" and set(gt) <= {"T", "G"})
        or (rsid == "rs9923231" and set(gt) <= {"C", "T"})
    ):
        norm_gt = "".join(comp[b] for b in gt)

    if alt in norm_gt:
        assert effect_cell == info["effect"]
    else:
        assert effect_cell == "not carried"


# ── Output contract (SKILL.md must match what the skill actually produces) ─────

def _parse_output_contract(skill_md):
    """Extract files promised in the SKILL.md '## Output Structure' tree.

    Directory lines, and any entry whose inline comment contains 'optional', are
    skipped. Returns [] when there is no parseable section.
    """
    if not skill_md.exists():
        return []
    m = re.search(r"##\s*Output Structure\s*\n+```[^\n]*\n(.*?)\n```",
                  skill_md.read_text(), re.S)
    if not m:
        return []
    files, parents = [], {}
    for raw in m.group(1).splitlines():
        if not raw.strip():
            continue
        parts = re.split(r"\s+#", raw, maxsplit=1)
        entry, comment = parts[0], (parts[1] if len(parts) > 1 else "")
        mm = re.match(r"^([\s│├└─]*)(.*)$", entry)
        prefix, name = mm.group(1), mm.group(2).strip()
        if not name:
            continue
        depth = len(prefix) // 4
        if depth == 0:
            continue
        if name.endswith("/"):
            parents[depth] = name.rstrip("/")
            for d in [k for k in parents if k > depth]:
                del parents[d]
            continue
        if "optional" in comment.lower():
            continue
        rel = "/".join(parents[d] for d in sorted(parents) if d < depth)
        files.append(rel + "/" + name if rel else name)
    return files


def test_documented_outputs_are_produced(tmp_path):
    """Every artifact in the SKILL.md Output Structure must be produced by a demo run.

    Deterministic, local capture of the doc/code drift the Tessl eval surfaced:
    reproducibility/commands.sh was documented but never written. This test would
    have failed before that fix.
    """
    skill_dir = Path(__file__).resolve().parent.parent
    promised = _parse_output_contract(skill_dir / "SKILL.md")
    assert promised, "expected a parseable '## Output Structure' section in SKILL.md"
    result = subprocess.run(
        [sys.executable, str(skill_dir / "pharmgx_reporter.py"),
         "--demo", "--output", str(tmp_path), "--no-enrich"],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, f"demo run failed: {result.stderr}"
    missing = [p for p in promised if not (tmp_path / p).exists()]
    assert not missing, (
        "SKILL.md Output Structure promises artifacts the skill did not produce: "
        f"{missing}"
    )


def test_report_states_cpic_tables_checked():
    _, _, pgx, _ = parse_file(str(DEMO))
    p = _profiles()
    report = generate_report(str(DEMO), "23andme", 31, pgx, p, lookup_drugs(p))
    assert CPIC_TABLES_CHECKED in report


def test_result_json_records_cpic_tables_checked(tmp_path):
    skill_dir = Path(__file__).resolve().parent.parent
    subprocess.run(
        [sys.executable, str(skill_dir / "pharmgx_reporter.py"),
         "--demo", "--output", str(tmp_path), "--no-enrich"],
        capture_output=True, text=True, check=True,
    )
    data = json.loads((tmp_path / "result.json").read_text())["data"]
    assert data["cpic_tables_checked"] == CPIC_TABLES_CHECKED


# ── Data Integrity ─────────────────────────────────────────────────────────────

def test_all_genes_have_phenotype_mappings():
    """Every gene in GENE_DEFS must have at least one phenotype."""
    for gene, gdef in GENE_DEFS.items():
        assert "phenotypes" in gdef, f"{gene} missing phenotypes"
        assert len(gdef["phenotypes"]) >= 2, f"{gene} has fewer than 2 phenotypes"


def test_all_guideline_drugs_reference_valid_genes():
    """Every drug in GUIDELINES must reference a gene in GENE_DEFS."""
    for drug, info in GUIDELINES.items():
        if info.get("special") == "warfarin":
            continue
        gene = info["gene"]
        assert gene in GENE_DEFS, f"{drug} references unknown gene {gene}"


# ── CPIC Compliance (clawbio_bench v0.1.4 findings) ─────────────────────────

def test_cyp2c19_rapid_metabolizer_clopidogrel_standard():
    """CYP2C19 Rapid Metabolizer (*1/*17) should map to standard for Clopidogrel."""
    profiles = _profiles()
    profiles["CYP2C19"] = {"diplotype": "*1/*17", "phenotype": "Rapid Metabolizer"}
    results = lookup_drugs(profiles)
    clop = [d for cat in results.values() for d in cat if d["drug"] == "Clopidogrel"]
    assert clop[0]["classification"] == "standard", (
        "CYP2C19 Rapid Metabolizer should get standard for Clopidogrel per CPIC"
    )


def test_cyp2c19_rapid_metabolizer_voriconazole_caution():
    """CYP2C19 Rapid Metabolizer (*1/*17) should map to caution for Voriconazole."""
    profiles = _profiles()
    profiles["CYP2C19"] = {"diplotype": "*1/*17", "phenotype": "Rapid Metabolizer"}
    results = lookup_drugs(profiles)
    vori = [d for cat in results.values() for d in cat if d["drug"] == "Voriconazole"]
    assert vori[0]["classification"] == "caution", (
        "CYP2C19 Rapid Metabolizer should get caution for Voriconazole per CPIC"
    )


def test_diclofenac_no_avoid_for_cyp2c9_pm():
    """Diclofenac should NOT be 'avoid' for CYP2C9 PM (CPIC Theken 2020: no recommendation)."""
    profiles = _profiles()
    profiles["CYP2C9"] = {"diplotype": "*3/*3", "phenotype": "Poor Metabolizer"}
    results = lookup_drugs(profiles)
    diclo = [d for cat in results.values() for d in cat if d["drug"] == "Diclofenac"]
    assert diclo[0]["classification"] != "avoid", (
        "Diclofenac should not be avoid for CYP2C9 PM per CPIC Table S9 (Theken 2020)"
    )


def test_slco1b1_decreased_function_simvastatin_caution():
    """SLCO1B1 Decreased Function (TC) should map to caution for Simvastatin."""
    profiles = _profiles()
    profiles["SLCO1B1"] = {"diplotype": "TC", "phenotype": "Decreased Function"}
    results = lookup_drugs(profiles)
    simva = [d for cat in results.values() for d in cat if d["drug"] == "Simvastatin"]
    assert simva[0]["classification"] == "caution", (
        "SLCO1B1 Decreased Function should get caution for Simvastatin per CPIC 2022"
    )


def test_phenotype_to_key_decreased_function():
    """Decreased Function (CPIC 2022 SLCO1B1 term) must map correctly."""
    assert phenotype_to_key("Decreased Function") == "decreased_function"


def test_cyp2d6_star1_star10_is_normal_metabolizer():
    """CYP2D6 *1/*10 should be Normal Metabolizer per CPIC 2020 (AS >= 1.25)."""
    pheno = call_phenotype("CYP2D6", "*1/*10")
    assert pheno == "Normal Metabolizer", (
        f"CYP2D6 *1/*10 should be NM per CPIC 2020 (Caudle, PMID 31647186), got {pheno}"
    )


# ── ClinPGx Evidence Enrichment ──────────────────────────────────────────────

def test_enrich_returns_dict():
    """enrich_with_clinpgx returns a dict even when ClinPGx is unavailable."""
    # Pass empty drug results — should return {} without error
    result = enrich_with_clinpgx({"standard": [], "caution": [], "avoid": [], "indeterminate": []})
    assert isinstance(result, {})  if False else True
    assert isinstance(result, dict)


def test_evidence_cell_html_empty():
    """Empty enrichment entry with classification renders fallback summary."""
    html = _evidence_cell_html({}, classification="caution")
    assert "Dose adjustment" in html
    assert "evidence-rec-text" in html


def test_evidence_cell_html_no_data():
    """No enrichment and no classification renders empty."""
    assert _evidence_cell_html({}) == ""


def test_evidence_cell_html_full():
    """Full enrichment entry renders multi-source recs with source acronyms."""
    entry = {
        "evidence_level": "1A",
        "sources": ["CPIC", "DPWG"],
        "verified": True,
        "guideline_name": "Test Guideline",
        "source_recs": [
            {"source": "CPIC", "rec": "Reduce dose by 50% for poor metabolizers.", "strength": "Strong"},
            {"source": "DPWG", "rec": "Use 75% of standard dose.", "strength": ""},
        ],
    }
    html = _evidence_cell_html(entry)
    assert "CPIC" in html
    assert "Reduce dose" in html
    assert "evidence-recs" in html
    assert "DPWG" in html  # second source
    assert "75% of standard dose" in html  # DPWG rec
    assert "title=" in html  # acronym tooltip


def test_evidence_level_html_verified():
    """Evidence level renders badge + checkmark."""
    entry = {"evidence_level": "1A", "verified": True}
    html = _evidence_level_html(entry)
    assert "1A" in html
    assert "badge-evidence-high" in html
    assert "&#10003;" in html


def test_evidence_level_html_unverified():
    """Unverified entry has no checkmark."""
    entry = {"evidence_level": "3", "verified": False}
    html = _evidence_level_html(entry)
    assert "&#10003;" not in html
    assert "badge-evidence-low" in html


def test_evidence_level_html_empty():
    """No enrichment returns empty string."""
    assert _evidence_level_html({}) == ""


def test_extract_phenotype_rec():
    """extract_phenotype_rec extracts matching recommendation from HTML table."""
    from clawbio.common.rec_shortener import extract_phenotype_rec
    html_table = """
    <table>
    <tr><th>Phenotype</th><th>Recommendation</th><th>Classification</th></tr>
    <tr><td>Normal Metabolizer</td><td>Use standard dose.</td><td>Strong</td></tr>
    <tr><td>Intermediate Metabolizer</td><td>Consider dose reduction.</td><td>Moderate</td></tr>
    <tr><td>Poor Metabolizer</td><td>Use alternative drug.</td><td>Strong</td></tr>
    </table>
    """
    rec, strength = extract_phenotype_rec(html_table, "Intermediate Metabolizer")
    assert rec == "Consider dose reduction."
    assert strength == "Moderate"


def test_extract_phenotype_rec_no_match():
    """Returns empty strings when phenotype not found."""
    from clawbio.common.rec_shortener import extract_phenotype_rec
    html_table = """
    <table>
    <tr><th>Phenotype</th><th>Recommendation</th><th>Classification</th></tr>
    <tr><td>Normal Metabolizer</td><td>Use standard dose.</td><td>Strong</td></tr>
    </table>
    """
    rec, strength = extract_phenotype_rec(html_table, "Poor Metabolizer")
    assert rec == ""
    assert strength == ""


def test_evidence_badge_class_mapping():
    """Badge class mapping covers all expected levels."""
    assert _EVIDENCE_BADGE_CLASS["1A"] == "badge-evidence-high"
    assert _EVIDENCE_BADGE_CLASS["1B"] == "badge-evidence-high"
    assert _EVIDENCE_BADGE_CLASS["2A"] == "badge-evidence-moderate"
    assert _EVIDENCE_BADGE_CLASS["2B"] == "badge-evidence-moderate"
    assert _EVIDENCE_BADGE_CLASS["3"] == "badge-evidence-low"
    assert _EVIDENCE_BADGE_CLASS["4"] == "badge-evidence-minimal"


def test_html_report_with_enrichment():
    """Evidence data renders when enrichment is provided."""
    _, _, pgx, _ = parse_file(str(DEMO))
    p = _profiles()
    results = lookup_drugs(p)
    enrichment = {
        "clopidogrel": {
            "evidence_level": "1A", "sources": ["CPIC"], "verified": True,
            "source_recs": [
                {"source": "CPIC", "rec": "Use alternative antiplatelet therapy.", "strength": "Strong"},
            ],
        },
        "codeine": {
            "evidence_level": "1A", "sources": ["CPIC", "DPWG"], "verified": True,
            "source_recs": [
                {"source": "CPIC", "rec": "Use codeine label recommended dosing.", "strength": "Moderate"},
                {"source": "DPWG", "rec": "Monitor for reduced efficacy.", "strength": ""},
            ],
        },
    }
    html = generate_html_report(str(DEMO), "23andme", 21, pgx, p, results,
                                clinpgx_enrichment=enrichment)
    assert "badge-evidence-high" in html
    assert "&#10003;" in html  # checkmark
    assert "alternative antiplatelet" in html
    assert "evidence-recs" in html


def test_html_report_without_enrichment():
    """No evidence data when enrichment is None — still renders fine."""
    _, _, pgx, _ = parse_file(str(DEMO))
    p = _profiles()
    results = lookup_drugs(p)
    html = generate_html_report(str(DEMO), "23andme", 21, pgx, p, results,
                                clinpgx_enrichment=None)
    # The body content should have no evidence badges (CSS classes exist in stylesheet, that's fine)
    body = html.split("<body>")[1]
    assert "badge-evidence-high" not in body
    assert "evidence-rec-source" not in body


# --------------------------------------------------------------------------
# Reference-build detection
#
# Expected coordinates are asserted against dbSNP/Ensembl (see the citation
# block on _PGX_BUILD_POSITIONS), NOT read back from the module under test.
# Deriving them from the module would be tautological: the test would pass for
# any pair of values, including the GRCh37 contamination it exists to catch.
# --------------------------------------------------------------------------

# rsid -> (chrom, GRCh37 pos, GRCh38 pos). Verified against Ensembl REST
# (rest.ensembl.org for GRCh38, grch37.rest.ensembl.org for GRCh37).
_BUILD_TRUTH = {
    "rs4244285":  ("10", 96541616, 94781859),   # CYP2C19*2
    "rs3892097":  ("22", 42524947, 42128945),   # CYP2D6*4
    "rs1799853":  ("10", 96702047, 94942290),   # CYP2C9*2
    "rs9923231":  ("16", 31107689, 31096368),   # VKORC1 -1639G>A
    "rs1801133":  ("1",  11856378, 11796321),   # MTHFR C677T
}


def _positions(build_index, rsids=None, chrom=True):
    """Build a positions dict at GRCh37 (index 1) or GRCh38 (index 2)."""
    out = {}
    for rsid, row in _BUILD_TRUTH.items():
        if rsids is not None and rsid not in rsids:
            continue
        out[rsid] = {"pos": row[build_index]}
        if chrom:
            out[rsid]["chrom"] = row[0]
    return out


def test_build_table_holds_both_builds_with_correct_coordinates():
    """Each panel SNP carries the true GRCh37 and GRCh38 coordinate."""
    from pharmgx_reporter import _PGX_BUILD_POSITIONS
    for rsid, (chrom, pos37, pos38) in _BUILD_TRUTH.items():
        entry = _PGX_BUILD_POSITIONS[rsid]
        assert entry["chrom"] == chrom, f"{rsid} wrong chromosome"
        assert entry["GRCh37"] == pos37, f"{rsid} GRCh37 coordinate wrong"
        assert entry["GRCh38"] == pos38, f"{rsid} GRCh38 coordinate wrong"
        assert pos37 != pos38, f"{rsid} builds must differ to be discriminative"


def test_grch38_input_detected_as_grch38():
    from pharmgx_reporter import detect_reference_genome
    assert detect_reference_genome(_positions(2)) == "GRCh38"


def test_grch37_input_detected_as_grch37_not_unknown():
    """The assertion that fails against a GRCh37-contaminated table."""
    from pharmgx_reporter import detect_reference_genome
    assert detect_reference_genome(_positions(1)) == "GRCh37"


def test_single_snp_is_enough_to_identify_the_build():
    """A sparse targeted panel must not silently fall through to GRCh38."""
    from pharmgx_reporter import detect_reference_genome
    assert detect_reference_genome(_positions(1, {"rs9923231"})) == "GRCh37"
    assert detect_reference_genome(_positions(2, {"rs9923231"})) == "GRCh38"


def test_right_position_on_wrong_chromosome_is_not_a_match():
    from pharmgx_reporter import detect_reference_genome
    pos = _positions(2)
    for rsid in pos:
        pos[rsid]["chrom"] = "21"       # no panel SNP lives on chr21
    assert detect_reference_genome(pos) == "unknown_build"


def test_chromosome_prefixes_and_missing_chrom_are_tolerated():
    from pharmgx_reporter import detect_reference_genome
    prefixed = _positions(2)
    for rsid in prefixed:
        prefixed[rsid]["chrom"] = "chr" + prefixed[rsid]["chrom"]
    assert detect_reference_genome(prefixed) == "GRCh38"
    assert detect_reference_genome(_positions(2, chrom=False)) == "GRCh38"


def test_coordinates_matching_neither_build_are_unknown():
    from pharmgx_reporter import detect_reference_genome
    junk = {rsid: {"chrom": row[0], "pos": 12345} for rsid, row in _BUILD_TRUTH.items()}
    assert detect_reference_genome(junk) == "unknown_build"


def test_no_usable_positions_returns_none():
    from pharmgx_reporter import detect_reference_genome
    assert detect_reference_genome({}) is None
    assert detect_reference_genome({"rs4244285": {"pos": 0}}) is None
    assert detect_reference_genome({"rs9999999": {"pos": 123}}) is None


def test_demo_file_is_grch37_and_still_yields_real_diplotypes():
    """End-to-end: allele calling is rsID-based, so GRCh37 input is callable.

    The demo is genuine GRCh37 23andMe data. Detecting its build must not
    collapse every gene to Indeterminate.
    """
    from pharmgx_reporter import call_diplotype, call_phenotype
    _, _, pgx, ref_genome = parse_file(str(DEMO))
    assert ref_genome == "GRCh37"

    calls = {gene: call_diplotype(gene, pgx) for gene in GENE_DEFS}
    # No gene may be withheld for a build reason.
    assert not [g for g, d in calls.items() if "build" in d.lower()]
    # CYP2C9 *1/*2 is determinate in this sample and is the call the blanket
    # GRCh37 override used to destroy.
    assert "Indeterminate" not in calls["CYP2C9"]
    assert "Indeterminate" not in call_phenotype("CYP2C9", calls["CYP2C9"])
    # Remaining Indeterminates must be scientific (e.g. incomplete coverage),
    # never coordinate-related.
    determinate = [g for g, d in calls.items() if "Indeterminate" not in d]
    assert len(determinate) >= 8, f"only {len(determinate)} genes called: {calls}"


def test_grch38_lifted_demo_yields_the_same_calls_as_grch37(tmp_path):
    """Build affects only the reported build, never the calls."""
    from pharmgx_reporter import call_diplotype
    lifted = []
    for line in DEMO.read_text().splitlines():
        parts = line.split("\t")
        if len(parts) == 4 and parts[0] in _BUILD_TRUTH:
            parts[2] = str(_BUILD_TRUTH[parts[0]][2])
            line = "\t".join(parts)
        lifted.append(line)
    target = tmp_path / "demo_grch38.txt"
    target.write_text("\n".join(lifted) + "\n")

    _, _, pgx37, ref37 = parse_file(str(DEMO))
    _, _, pgx38, ref38 = parse_file(str(target))
    assert (ref37, ref38) == ("GRCh37", "GRCh38")
    for gene in GENE_DEFS:
        assert call_diplotype(gene, pgx37) == call_diplotype(gene, pgx38), gene


def test_unknown_build_still_forces_indeterminate_end_to_end(tmp_path):
    """Coordinates matching no known build remain a hard stop."""
    corrupt = []
    for line in DEMO.read_text().splitlines():
        parts = line.split("\t")
        if len(parts) == 4 and parts[0] in _BUILD_TRUTH:
            parts[2] = "999999"
            line = "\t".join(parts)
        corrupt.append(line)
    target = tmp_path / "corrupt.txt"
    target.write_text("\n".join(corrupt) + "\n")

    _, _, _, ref_genome = parse_file(str(target))
    assert ref_genome == "unknown_build"

    result = subprocess.run(
        [sys.executable, str(Path(__file__).parent.parent / "pharmgx_reporter.py"),
         "--input", str(target), "--output", str(tmp_path / "out")],
        capture_output=True, text=True,
    )
    combined = (result.stdout + result.stderr).lower()
    assert "unknown_build" in combined


def test_confident_phenotype_accounts_for_every_detected_allele():
    """Exhaustive check that no detected allele is silently dropped.

    For every star-allele/DPYD gene and every fully genotyped input with at most
    two alt copies in total, a non-Indeterminate phenotype must come from a
    diplotype that names every detected allele. Regression: DPYD *2A + *13
    compound hets were reported as Normal/*2A (Intermediate).
    """
    from itertools import product

    failures = []
    for gene, gdef in GENE_DEFS.items():
        if gdef.get("type") in ("genotype", "mthfr"):
            continue
        variants = list(gdef["variants"].items())
        for copies in product((0, 1, 2), repeat=len(variants)):
            if sum(copies) > 2:
                continue
            pgx = {rsid: {"genotype": vdef["alt"] * n + "N" * (2 - n)}
                   for (rsid, vdef), n in zip(variants, copies)}
            diplotype = call_diplotype(gene, pgx)
            phenotype = call_phenotype(gene, diplotype)
            # Unmapped diplotypes are only asserted for DPYD in this test.
            if gene == "DPYD" and phenotype.startswith("Unknown"):
                failures.append((gene, copies, diplotype, phenotype))
            if phenotype.startswith(("Indeterminate", "Unknown")):
                continue
            called = set(diplotype.split(" (")[0].split("/"))
            detected = {vdef["allele"] for (_, vdef), n in zip(variants, copies) if n}
            if not detected <= called:
                failures.append((gene, copies, diplotype, phenotype))
    assert not failures, failures


# Phenotypes from the CPIC diplotype-phenotype tables (files.cpicpgx.org,
# data/report/current/diplotype_phenotype/<GENE>_Diplotype_Phenotype_Table.xlsx).
CPIC_PHENOTYPES = [
    ("CYP2C19", "*3/*17", "Intermediate Metabolizer"),
    ("CYP2C19", "*4/*17", "Intermediate Metabolizer"),
    ("CYP2D6", "*1/*41", "Normal Metabolizer"),
    ("CYP2D6", "*2/*41", "Normal Metabolizer"),
    ("CYP2D6", "*4/*41", "Intermediate Metabolizer"),
    ("CYP2D6", "*1/*6", "Intermediate Metabolizer"),
    ("CYP2D6", "*2/*10", "Normal Metabolizer"),
    ("CYP2D6", "*2/*4", "Intermediate Metabolizer"),
    ("CYP2D6", "*2/*6", "Intermediate Metabolizer"),
    ("CYP2D6", "*6/*10", "Intermediate Metabolizer"),
    ("CYP2D6", "*6/*41", "Intermediate Metabolizer"),
    ("CYP2B6", "*9/*18", "Poor Metabolizer"),
    ("UGT1A1", "*6/*28", "Poor Metabolizer"),
    ("CYP3A5", "*7/*7", "CYP3A5 Non-expressor"),
    ("CYP3A5", "*6/*7", "CYP3A5 Non-expressor"),
    ("DPYD", "D949V/D949V", "Intermediate Metabolizer"),
    ("DPYD", "*2A/*13", "Poor Metabolizer"),
    ("DPYD", "*2A/D949V", "Poor Metabolizer"),
    ("DPYD", "*13/D949V", "Poor Metabolizer"),
    # HapB3 (c.1129-5923C>G): CPIC DPYD_Diplotype_Phenotype_Table.xlsx, generated 2026-08-07
    ("DPYD", "Normal/HapB3", "Intermediate Metabolizer"),  # AS 1.5
    ("DPYD", "HapB3/HapB3", "Intermediate Metabolizer"),   # AS 1.0
    ("DPYD", "D949V/HapB3", "Intermediate Metabolizer"),   # AS 1.0
    ("DPYD", "*2A/HapB3", "Poor Metabolizer"),             # AS 0.5
    ("DPYD", "*13/HapB3", "Poor Metabolizer"),             # AS 0.5
]


@pytest.mark.parametrize("gene,diplotype,expected", CPIC_PHENOTYPES)
def test_phenotype_matches_cpic(gene, diplotype, expected):
    assert call_phenotype(gene, diplotype) == expected


@pytest.mark.parametrize("rsids", [
    ("rs3918290", "rs55886062"),   # *2A + *13
    ("rs3918290", "rs67376798"),   # *2A + D949V
    ("rs55886062", "rs67376798"),  # *13 + D949V
])
def test_dpyd_compound_heterozygote_is_poor_metabolizer(rsids):
    """CPIC presumes two different DPYD variants lie on different gene copies."""
    variants = GENE_DEFS["DPYD"]["variants"]
    pgx = {r: {"genotype": (v["alt"] + "N") if r in rsids else "NN"} for r, v in variants.items()}
    assert call_phenotype("DPYD", call_diplotype("DPYD", pgx)) == "Poor Metabolizer"


def _dpyd(genotypes):
    """call_phenotype(call_diplotype) for DPYD from {rsid: genotype}."""
    d = call_diplotype("DPYD", {r: {"genotype": g} for r, g in genotypes.items()})
    return d, call_phenotype("DPYD", d)


@pytest.mark.parametrize("genotypes", [
    {"rs3918290": "TT", "rs55886062": "AC", "rs67376798": "TT"},   # *2A/*2A + *13 het
    {"rs3918290": "CT", "rs55886062": "CC", "rs67376798": "TT"},   # *13/*13 + *2A het
    {"rs3918290": "TT", "rs55886062": "AA", "rs67376798": "TA"},   # *2A/*2A + D949V het
    {"rs3918290": "CT", "rs55886062": "AA", "rs67376798": "AA"},   # D949V/D949V + *2A het
])
def test_dpyd_more_than_two_variant_alleles_stays_poor(genotypes):
    """Two no/decreased-function alleles with a no-function one is Poor under any phase."""
    assert _dpyd(genotypes)[1] == "Poor Metabolizer"


def test_dpyd_homozygous_d949v_is_intermediate():
    genotypes = {"rs3918290": "CC", "rs55886062": "AA", "rs67376798": "AA", "rs75017182": "GG"}
    assert _dpyd(genotypes)[1] == "Intermediate Metabolizer"


def test_dpyd_partial_panel_with_detected_variant_is_flagged():
    """An untested DPYD SNP could turn a single-variant Intermediate into Poor (#602/#991)."""
    diplotype, phenotype = _dpyd({"rs3918290": "CT"})
    assert "1/4 SNPs tested" in diplotype
    assert phenotype.startswith("Intermediate or Poor Metabolizer")


def test_dpyd_partial_panel_poor_is_not_downgraded():
    """Two no-function alleles are Poor whatever else is untested."""
    assert _dpyd({"rs3918290": "TT"})[1] == "Poor Metabolizer"


_DPYD_REF = {"rs3918290": "CC", "rs55886062": "AA", "rs67376798": "TT", "rs75017182": "GG"}


def test_dpyd_hapb3_carrier_is_intermediate():
    """HapB3 (rs75017182 G>C) is CPIC's most common decreased-function DPYD variant."""
    diplotype, phenotype = _dpyd({**_DPYD_REF, "rs75017182": "GC"})
    assert diplotype == "Normal/HapB3"
    assert phenotype == "Intermediate Metabolizer"


def test_dpyd_without_hapb3_is_not_called_normal():
    """Testing only *2A/*13/D949V cannot rule out HapB3, so it must not read Normal."""
    genotypes = {r: g for r, g in _DPYD_REF.items() if r != "rs75017182"}
    assert _dpyd(genotypes)[1].startswith("Indeterminate")


# --- #991 & #603: detected reduced/no-function DPYD allele with untested SNPs ---
# CPIC DPYD activity score bands (api.cpicpgx.org gene_result):
# AS 2.0 Normal; AS 1.0 and 1.5 Intermediate; AS 0.5 and 0.0 Poor.
# CPIC fluoropyrimidine recommendation: AS 1.0/1.5 reduce starting dose by 50%;
# AS 0.5 avoid (or strongly reduced dose with early TDM if no alternative).

_NO_HAPB3 = {r: g for r, g in _DPYD_REF.items() if r != "rs75017182"}
_NO_STAR13 = {r: g for r, g in _DPYD_REF.items() if r != "rs55886062"}
_DPYD_REF_BASE = {"rs3918290": "C", "rs55886062": "A", "rs67376798": "T", "rs75017182": "G"}
_DPYD_RSIDS = list(_DPYD_REF_BASE.keys())


def test_issue_991_hapb3_het_with_star13_untested_is_not_indeterminate():
    """#991: HapB3 het (AS 1.5) with *13 untested is at least Intermediate, possibly Poor."""
    diplotype, phenotype = _dpyd({**_NO_STAR13, "rs75017182": "GC"})
    assert diplotype == "Normal/HapB3 (3/4 SNPs tested; *13 not tested)"
    assert phenotype == "Intermediate or Poor Metabolizer (*13 not tested)"

    profiles = {"DPYD": {"diplotype": diplotype, "phenotype": phenotype}}
    drugs = lookup_drugs(profiles)
    for name in ("Fluorouracil", "Capecitabine"):
        entry = next(e for e in drugs["caution"] if e["drug"] == name)
        assert "50%" in entry["note"]
        assert "activity score 1.5 or lower" in entry["note"]
        assert "Poor Metabolizer because *13 was not tested" in entry["note"]
        assert "strongly reduced dose" in entry["note"]
        single = lookup_single_drug(name, profiles)
        assert single["classification"] == "caution"
        assert single["note"] == entry["note"]
    assert not any(e["gene"] == "DPYD" for e in drugs["indeterminate"])


def test_issue_991_hapb3_het_with_d949v_untested_is_intermediate():
    """HapB3 het (AS 1.5) with only D949V untested has worst case D949V/HapB3 (AS 1.0): both IM."""
    g = {r: g for r, g in _DPYD_REF.items() if r != "rs67376798"}
    diplotype, phenotype = _dpyd({**g, "rs75017182": "GC"})
    assert diplotype == "Normal/HapB3 (3/4 SNPs tested; D949V not tested)"
    assert phenotype == "Intermediate Metabolizer (D949V not tested)"
    assert phenotype_to_key(phenotype) == "intermediate_metabolizer"


def test_issue_603_2a_het_with_hapb3_untested_is_im_or_pm():
    """#603 mirror case: *2A het (AS 1.0) with HapB3 untested reaches AS 0.5 (Poor)."""
    diplotype, phenotype = _dpyd({**_NO_HAPB3, "rs3918290": "CT"})
    assert phenotype == "Intermediate or Poor Metabolizer (HapB3 not tested)"
    entry = _batch_entry({"DPYD": {"diplotype": diplotype, "phenotype": phenotype}}, "Fluorouracil")
    assert entry["classification"] == "caution"
    assert "activity score 1.0 or lower" in entry["note"]
    assert "HapB3 was not tested" in entry["note"]
    assert "strongly reduced dose" in entry["note"]


def test_issue_603_2a_het_with_star13_untested_omits_as05_fallback():
    """*2A het with *13 untested has worst case *2A/*13 (AS 0.0): avoid only, no AS 0.5 fallback."""
    diplotype, phenotype = _dpyd({**_NO_STAR13, "rs3918290": "CT"})
    assert phenotype == "Intermediate or Poor Metabolizer (*13 not tested)"
    entry = _batch_entry({"DPYD": {"diplotype": diplotype, "phenotype": phenotype}}, "Fluorouracil")
    assert "Poor Metabolizer because *13 was not tested" in entry["note"]
    assert "strongly reduced dose" not in entry["note"]


def test_issue_991_cli_repro_hapb3_report(tmp_path, monkeypatch):
    """End-to-end #991 repro: demo_patient + rs75017182 GC reports IM/PM + CAUTION."""
    from pharmgx_reporter import main as pharmgx_main

    inp = tmp_path / "hapb3.txt"
    inp.write_text(DEMO.read_text() + "\nrs75017182\t1\t98045449\tGC\n")
    out = tmp_path / "out"
    monkeypatch.setattr(
        sys, "argv",
        ["pharmgx_reporter.py", "--input", str(inp), "--output", str(out), "--no-enrich"],
    )
    pharmgx_main()
    report = (out / "report.md").read_text()
    dpyd_row = next(l for l in report.splitlines() if l.startswith("| DPYD |"))
    assert "Normal/HapB3 (3/4 SNPs tested; *13 not tested)" in dpyd_row
    assert "Intermediate or Poor Metabolizer (*13 not tested)" in dpyd_row
    for drug in ("Capecitabine", "Fluorouracil"):
        drug_row = next(l for l in report.splitlines() if l.startswith(f"| {drug} |"))
        assert "| CAUTION " in drug_row
        assert "*13 was not tested" in drug_row
        assert "INSUFFICIENT DATA" not in drug_row


def _dpyd_gt_from_counts(counts):
    variants = GENE_DEFS["DPYD"]["variants"]
    return {
        rsid: (_DPYD_REF_BASE[rsid] * (2 - c)) + (variants[rsid]["alt"] * c)
        for rsid, c in zip(_DPYD_RSIDS, counts)
    }


@given(
    counts=st.tuples(
        st.integers(0, 2), st.integers(0, 2), st.integers(0, 2), st.integers(0, 2),
    ).filter(lambda c: sum(c) >= 1),
    drop_mask=st.tuples(
        st.booleans(), st.booleans(), st.booleans(), st.booleans(),
    ),
)
@example(counts=(0, 0, 0, 1), drop_mask=(False, True, False, False))
@settings(deadline=None)
def test_dpyd_untested_snps_never_weaken_detected_variant(counts, drop_mask):
    """#991 property: adding untested SNPs when a reduced/no-function allele remains tested
    never yields Normal, Indeterminate, or Unknown — always at least Intermediate Metabolizer."""
    full_gt = _dpyd_gt_from_counts(counts)
    partial_gt = {
        rsid: full_gt[rsid]
        for rsid, c, drop in zip(_DPYD_RSIDS, counts, drop_mask)
        if not drop
    }
    # Only consider panels where at least one detected variant allele remains tested.
    remaining_variants = sum(
        c for c, drop in zip(counts, drop_mask) if not drop
    )
    if remaining_variants == 0:
        return

    diplotype, phenotype = _dpyd(partial_gt)
    assert not phenotype.startswith(("Normal", "Indeterminate", "Unknown")), (diplotype, phenotype)
    key = phenotype_to_key(phenotype)
    assert key in {
        "intermediate_metabolizer",
        "intermediate_or_poor_metabolizer",
        "poor_metabolizer",
    }, (diplotype, phenotype, key)

    drugs = lookup_drugs({"DPYD": {"diplotype": diplotype, "phenotype": phenotype}})
    for drug_name in ("Fluorouracil", "Capecitabine"):
        assert any(
            d["drug"] == drug_name
            for d in drugs["caution"] + drugs["avoid"]
        ), (drug_name, phenotype, drugs)


# CPIC fluorouracil/capecitabine recommendation at DPYD activity score 1.0
# (api.cpicpgx.org/v1/recommendation, RxNorm:4492 and RxNorm:194000).
_CPIC_D949V_HOM = ("Patients with the c.2846A>T/c.2846A>T genotype may require "
                   ">50% reduction in starting dose.")


def _dpyd_profiles(genotypes):
    diplotype, phenotype = _dpyd(genotypes)
    return {"DPYD": {"diplotype": diplotype, "phenotype": phenotype}}


def _batch_entry(profiles, drug):
    return next(d for cat in lookup_drugs(profiles).values() for d in cat if d["drug"] == drug)


@pytest.mark.parametrize("drug", ["Fluorouracil", "Capecitabine"])
def test_dpyd_homozygous_d949v_carries_cpic_caveat(drug):
    """CPIC: c.2846A>T homozygotes (AS 1.0) may need more than the standard 50% reduction."""
    profiles = _dpyd_profiles({**_DPYD_REF, "rs67376798": "AA"})
    assert profiles["DPYD"]["diplotype"] == "D949V/D949V"
    batch = _batch_entry(profiles, drug)
    single = lookup_single_drug(drug, profiles)
    for entry in (batch, single):
        assert entry["classification"] == "caution"
        assert _CPIC_D949V_HOM in entry.get("note", "")


@pytest.mark.parametrize("genotypes", [
    {**_DPYD_REF, "rs67376798": "TA"},                         # Normal/D949V, AS 1.5
    {**_DPYD_REF, "rs3918290": "CT"},                          # Normal/*2A, AS 1.0
    {**_DPYD_REF, "rs75017182": "CC"},                         # HapB3/HapB3, AS 1.0
    {**_DPYD_REF, "rs67376798": "TA", "rs75017182": "GC"},     # D949V/HapB3, AS 1.0
])
@pytest.mark.parametrize("drug", ["Fluorouracil", "Capecitabine"])
def test_dpyd_caveat_only_for_homozygous_d949v(genotypes, drug):
    profiles = _dpyd_profiles(genotypes)
    for entry in (_batch_entry(profiles, drug), lookup_single_drug(drug, profiles)):
        assert not entry.get("note")


def test_dpyd_d949v_caveat_reaches_dosage_card():
    profiles = _dpyd_profiles({**_DPYD_REF, "rs67376798": "AA"})
    card = format_dosage_card(lookup_single_drug("Capecitabine", profiles))
    assert ">50% reduction in starting dose" in " ".join(card.split())


def test_dpyd_d949v_caveat_survives_dose_aware_card():
    """A visible dose rewrites the recommendation line; the CPIC caveat must stay on the card."""
    profiles = _dpyd_profiles({**_DPYD_REF, "rs67376798": "AA"})
    card = " ".join(format_dosage_card(lookup_single_drug("Capecitabine", profiles), visible_dose="500 mg").split())
    assert "500 mg may need adjustment." in card
    assert ">50% reduction in starting dose" in card


@pytest.mark.parametrize("phenotype", [
    "Intermediate Metabolizer",
    "Intermediate Metabolizer (HapB3 not tested)",
])
def test_dpyd_d949v_caveat_survives_phenotype_qualifier(phenotype):
    """#603: a partly genotyped D949V/D949V can carry a qualifier on the phenotype."""
    from pharmgx_reporter import _dpyd_note, _DPYD_D949V_HOM_NOTE
    profile = {"phenotype": phenotype, "diplotype": "D949V/D949V"}
    assert _dpyd_note("DPYD", profile) == _DPYD_D949V_HOM_NOTE


def test_dpyd_d949v_caveat_not_for_other_phenotypes():
    from pharmgx_reporter import _dpyd_note
    for phenotype in ("Poor Metabolizer", "Normal Metabolizer", "Indeterminate"):
        assert _dpyd_note("DPYD", {"phenotype": phenotype, "diplotype": "D949V/D949V"}) is None


# ── Demo runs offline ─────────────────────────────────────────────────────────


def test_script_demo_looks_up_no_host(tmp_path, monkeypatch):
    """A demo must run offline. HOME is empty so a warm ClinPGx cache cannot hide a call."""
    import socket

    import pharmgx_reporter

    looked_up = []

    def refuse(host, *args, **kwargs):
        looked_up.append(host)
        raise socket.gaierror("network disabled in this test")

    monkeypatch.setattr(socket, "getaddrinfo", refuse)
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setattr(sys, "argv", ["pharmgx_reporter.py", "--demo", "--output", str(tmp_path / "out")])
    pharmgx_reporter.main()
    assert looked_up == []
    assert (tmp_path / "out" / "report.md").exists()


def test_clawbio_run_demo_skips_clinpgx(tmp_path, monkeypatch):
    """`clawbio run pharmgx --demo` is the path users and agents take; it must reach the offline demo too."""
    from clawbio.cli import run_skill

    monkeypatch.setenv("HOME", str(tmp_path))
    result = run_skill("pharmgx", demo=True, output_dir=str(tmp_path / "out"))
    assert result["success"], result["stderr"][-2000:]
    assert "Querying ClinPGx" not in result["stdout"]


def test_enriched_run_records_clinpgx_dataset(tmp_path, monkeypatch):
    """A run that enriches from ClinPGx lists it in result.json beside the CPIC tables, dated today."""
    from datetime import datetime, timezone

    from pharmgx_reporter import CPIC_DATASETS, main

    monkeypatch.setattr("pharmgx_reporter.enrich_with_clinpgx", lambda drug_results: {"warfarin": {}})
    monkeypatch.setattr("pharmgx_reporter.extract_phenotype_recs", lambda *a, **k: None)
    demo = Path(__file__).parent.parent / "demo_patient.txt"
    monkeypatch.setattr(sys, "argv", ["pharmgx_reporter.py", "--input", str(demo), "--output", str(tmp_path / "out")])
    main()
    datasets = json.loads((tmp_path / "out" / "result.json").read_text())["datasets"]
    today = datetime.now(timezone.utc).date().isoformat()
    assert {"namespace": "https://api.clinpgx.org", "name": "clinpgx", "version": today} in datasets
    assert len(datasets) == len(CPIC_DATASETS) + 1


# ── Demo output snapshot ──────────────────────────────────────────────────────
# Fails when a code change alters any demo number. If the change is intended,
# run `pytest skills/pharmgx-reporter/tests --inline-snapshot=fix`; it rewrites the
# snapshot() values below, and the PR diff shows which numbers moved.

@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("pharmgx-reporter", tmp_path) == snapshot({'report.md': """\
# ClawBio PharmGx Report

**Date**: <TIMESTAMP> UTC
**Input**: `demo_patient.txt`
**Format detected**: 23andme
**Checksum (SHA-256)**: `ffe44b340edfbb21abf648f00c2ce68715f5c9453a590caef753bc25e316c5cc`
**Total SNPs in file**: 23
**Pharmacogenomic SNPs found**: 23/33
**Genes profiled**: 13
**Drugs assessed**: 59

---

## DATA QUALITY WARNING

**4 gene(s) have unmapped diplotypes**: DPYD, TPMT, UGT1A1, NUDT15. These diplotypes could not be matched to a known phenotype. Clinical pharmacogenomic testing is recommended.

**Gene-Specific Limitations:**

- CYP2D6: Copy number variation (gene deletion CYP2D6*5, duplication CYP2D6*1xN/*2xN, hybrid alleles CYP2D6*13/*36) cannot be detected from DTC genotyping data. Phenotype assignment may be incomplete. Clinical-grade CYP2D6 testing includes CNV analysis.
- CYP3A5: The CYP3A5*7 allele (rs41303343) is an insertion/deletion variant. DTC genotyping platforms use proxy SNP calls that may not accurately detect this allele.
- UGT1A1: The UGT1A1*28 allele (rs8175347) is a TA-repeat polymorphism that cannot be reliably genotyped by SNP arrays. If rs8175347 is present in the input, the reported genotype is a proxy SNP call and may not reflect true TA repeat count.

---

## Panel Limitations

This report uses **SNP-based genotyping only** from a panel of 33 pharmacogenomic variants. The following cannot be detected:

- **Copy number variants (CNVs)**: Gene deletions (e.g. CYP2D6\\*5) and duplications (e.g. CYP2D6\\*1xN, \\*2xN)
- **Structural variants**: CYP2D6-CYP2D7 hybrid alleles (e.g. \\*13, \\*36)
- **Repeat polymorphisms**: UGT1A1\\*28 (TA7 repeat in rs8175347)
- **HLA typing**: HLA-B\\*57:01 (abacavir hypersensitivity)
- **Mitochondrial variants**: MT-RNR1 m.1555A>G (aminoglycoside ototoxicity)
- **G6PD deficiency**: G6PD A- and Mediterranean variants

For CYP2D6, a result of 'Normal Metabolizer' does NOT rule out gene deletions or duplications that alter metabolizer status. Clinical-grade CYP2D6 testing includes CNV analysis.

## Genes Not Assessed by This Panel

The following clinically relevant pharmacogenomic genes are **not included** in this panel. Consider targeted testing if indicated:

| Gene | Clinical Relevance | CPIC Guideline |
|------|-------------------|----------------|
| HLA-B\\*57:01 | Abacavir hypersensitivity | CPIC Abacavir (2014, updated 2020) |
| HLA-B\\*58:01 | Allopurinol hypersensitivity (SJS/TEN) | CPIC Allopurinol (Hershfield 2013, updated 2015) |
| G6PD | Rasburicase, chloroquine contraindication | CPIC G6PD (2014) |
| MT-RNR1 | Aminoglycoside ototoxicity | FDA label |
| HLA-A\\*31:01 | Carbamazepine hypersensitivity | CPIC Carbamazepine (2017) |

---

## Drug Response Summary

| Category | Count |
|----------|-------|
| Standard dosing | 40 |
| Use with caution | 11 |
| Avoid / use alternative | 1 |
| Insufficient data | 7 |

### Actionable Alerts

**AVOID / USE ALTERNATIVE:**

- **Warfarin** (Coumadin) [CYP2C9+VKORC1]

**USE WITH CAUTION:**

- **Clopidogrel** (Plavix) [CYP2C19]
- **Phenytoin** (Dilantin) [CYP2C9]
- **Celecoxib** (Celebrex) [CYP2C9]
- **Flurbiprofen** (Ansaid) [CYP2C9]
- **Piroxicam** (Feldene) [CYP2C9]
- **Meloxicam** (Mobic) [CYP2C9]
- **Efavirenz** (Sustiva) [CYP2B6]
- **Methotrexate** (Rheumatrex / Trexall) [MTHFR]
- **Ibuprofen** (Advil / Motrin) [CYP2C9]
- **Naproxen** (Aleve / Naprosyn) [CYP2C9]
- **Methadone** (Dolophine) [CYP2B6]

---

## Gene Profiles

| Gene | Full Name | Diplotype | Phenotype |
|------|-----------|-----------|-----------|
| CYP2C19 | Cytochrome P450 2C19 | *2/*17 | Intermediate Metabolizer |
| CYP2D6 | Cytochrome P450 2D6 | *2/*41 | Normal Metabolizer |
| CYP2C9 | Cytochrome P450 2C9 | *1/*2 | Intermediate Metabolizer |
| VKORC1 | Vitamin K Epoxide Reductase | TT | High Warfarin Sensitivity |
| SLCO1B1 | Solute Carrier Organic Anion Transporter 1B1 | TT | Normal Function |
| DPYD | Dihydropyrimidine Dehydrogenase | Normal/Normal (2/4 SNPs tested) | Indeterminate (incomplete coverage: 2/4 SNPs tested) |
| TPMT | Thiopurine S-Methyltransferase | *1/*1 (2/3 SNPs tested) | Indeterminate (incomplete coverage: 2/3 SNPs tested) |
| UGT1A1 | UDP-Glucuronosyltransferase 1A1 | Indeterminate (rs8175347 not tested) | Indeterminate (rs8175347 not tested) |
| CYP3A5 | Cytochrome P450 3A5 | *3/*3 | CYP3A5 Non-expressor |
| CYP2B6 | Cytochrome P450 2B6 | *1/*9 | Intermediate Metabolizer |
| NUDT15 | Nudix Hydrolase 15 | *1/*1 (1/2 SNPs tested) | Indeterminate (incomplete coverage: 1/2 SNPs tested) |
| CYP1A2 | Cytochrome P450 1A2 | *1/*1F | Normal Metabolizer |
| MTHFR | Methylenetetrahydrofolate Reductase | 677CC/1298AC | Reduced MTHFR enzyme activity (677CT) |
| HLA-B | HLA-B*57:01 | Not assessed | Indeterminate (not in panel) |
| MT-RNR1 | MT-RNR1 (mitochondrial) | Not assessed | Indeterminate (not in panel) |
| G6PD | Glucose-6-Phosphate Dehydrogenase | Not assessed | Indeterminate (not in panel) |
| HLA-A | HLA-A*31:01 | Not assessed | Indeterminate (not in panel) |

**Phase note**: CYP2C19 \\*2/\\*17: genotype data cannot tell whether \\*2 and \\*17 are in cis or trans; in cis the alleles would be \\*1 plus a no-function haplotype carrying both. The reported phenotype is the same either way.

## Detected Variants

| rsID | Gene | Star Allele | Genotype | Effect |
|------|------|-------------|----------|--------|
| rs762551 | CYP1A2 | *1F | AC | increased_function |
| rs2069514 | CYP1A2 | *1C | GG | not carried |
| rs3745274 | CYP2B6 | *9 | GT | decreased_function |
| rs4244285 | CYP2C19 | *2 | AG | no_function |
| rs4986893 | CYP2C19 | *3 | GG | not carried |
| rs12248560 | CYP2C19 | *17 | CT | increased_function |
| rs1799853 | CYP2C9 | *2 | CT | decreased_function |
| rs1057910 | CYP2C9 | *3 | AA | not carried |
| rs3892097 | CYP2D6 | *4 | CC | not carried |
| rs16947 | CYP2D6 | *2 | AG | normal_function |
| rs1065852 | CYP2D6 | *10 | CC | not carried |
| rs28371725 | CYP2D6 | *41 | CT | decreased_function |
| rs776746 | CYP3A5 | *3 | GG | no_function |
| rs3918290 | DPYD | *2A | CC | not carried |
| rs67376798 | DPYD | D949V | TT | not carried |
| rs1801133 | MTHFR | 677T | GG | not carried |
| rs1801131 | MTHFR | 1298C | GT | decreased_function |
| rs116855232 | NUDT15 | *3 | CC | not carried |
| rs4149056 | SLCO1B1 | *5 | TT | not carried |
| rs1800460 | TPMT | *3B | CC | not carried |
| rs1142345 | TPMT | *3C | AA | not carried |
| rs4148323 | UGT1A1 | *6 | GG | not carried |
| rs9923231 | VKORC1 | -1639G>A | TT | decreased_expression |

---

## Complete Drug Recommendations

| Drug | Brand | Class | Gene | Status |
|------|-------|-------|------|--------|
| Warfarin | Coumadin | Anticoagulant | CYP2C9+VKORC1 | AVOID |
| Celecoxib | Celebrex | NSAID | CYP2C9 | CAUTION |
| Clopidogrel | Plavix | Antiplatelet Agent | CYP2C19 | CAUTION |
| Efavirenz | Sustiva | Antiretroviral | CYP2B6 | CAUTION |
| Flurbiprofen | Ansaid | NSAID | CYP2C9 | CAUTION |
| Ibuprofen | Advil / Motrin | NSAID | CYP2C9 | CAUTION |
| Meloxicam | Mobic | NSAID | CYP2C9 | CAUTION |
| Methadone | Dolophine | Opioid Analgesic | CYP2B6 | CAUTION |
| Methotrexate | Rheumatrex / Trexall | DMARD / Antineoplastic | MTHFR | CAUTION |
| Naproxen | Aleve / Naprosyn | NSAID | CYP2C9 | CAUTION |
| Phenytoin | Dilantin | Antiepileptic | CYP2C9 | CAUTION |
| Piroxicam | Feldene | NSAID | CYP2C9 | CAUTION |
| Atazanavir | Reyataz | Antiretroviral | UGT1A1 | INDETERMINATE - INSUFFICIENT DATA |
| Azathioprine | Imuran | Immunosuppressant | TPMT | INDETERMINATE - INSUFFICIENT DATA |
| Capecitabine | Xeloda | Antineoplastic | DPYD | INDETERMINATE - INSUFFICIENT DATA |
| Fluorouracil | 5-FU | Antineoplastic | DPYD | INDETERMINATE - INSUFFICIENT DATA |
| Irinotecan | Camptosar | Antineoplastic | UGT1A1 | INDETERMINATE - INSUFFICIENT DATA |
| Mercaptopurine | Purinethol | Immunosuppressant | TPMT | INDETERMINATE - INSUFFICIENT DATA |
| Thioguanine | Tabloid | Immunosuppressant | TPMT | INDETERMINATE - INSUFFICIENT DATA |
| Amitriptyline | Elavil | Tricyclic Antidepressant | CYP2D6 | STANDARD |
| Aripiprazole | Abilify | Antipsychotic | CYP2D6 | STANDARD |
| Atomoxetine | Strattera | ADHD Medication | CYP2D6 | STANDARD |
| Atorvastatin | Lipitor | Statin | SLCO1B1 | STANDARD |
| Bupropion | Wellbutrin / Zyban | Antidepressant / Smoking Cessation | CYP2B6 | STANDARD |
| Citalopram | Celexa | SSRI Antidepressant | CYP2C19 | STANDARD |
| Clomipramine | Anafranil | Tricyclic Antidepressant | CYP2D6 | STANDARD |
| Clozapine | Clozaril | Antipsychotic | CYP1A2 | STANDARD |
| Codeine | Tylenol w/ Codeine | Opioid Analgesic | CYP2D6 | STANDARD |
| Desipramine | Norpramin | Tricyclic Antidepressant | CYP2D6 | STANDARD |
| Dexlansoprazole | Dexilant | Proton Pump Inhibitor | CYP2C19 | STANDARD |
| Dextromethorphan | Robitussin DM | Antitussive | CYP2D6 | STANDARD |
| Diclofenac | Voltaren | NSAID | CYP2C9 | STANDARD |
| Doxepin | Sinequan | Tricyclic Antidepressant | CYP2D6 | STANDARD |
| Escitalopram | Lexapro | SSRI Antidepressant | CYP2C19 | STANDARD |
| Esomeprazole | Nexium | Proton Pump Inhibitor | CYP2C19 | STANDARD |
| Fluoxetine | Prozac | SSRI Antidepressant | CYP2D6 | STANDARD |
| Haloperidol | Haldol | Antipsychotic | CYP2D6 | STANDARD |
| Hydrocodone | Vicodin | Opioid Analgesic | CYP2D6 | STANDARD |
| Imipramine | Tofranil | Tricyclic Antidepressant | CYP2D6 | STANDARD |
| Lansoprazole | Prevacid | Proton Pump Inhibitor | CYP2C19 | STANDARD |
| Metoprolol | Lopressor | Beta-Blocker | CYP2D6 | STANDARD |
| Nortriptyline | Pamelor | Tricyclic Antidepressant | CYP2D6 | STANDARD |
| Omeprazole | Prilosec | Proton Pump Inhibitor | CYP2C19 | STANDARD |
| Ondansetron | Zofran | Antiemetic | CYP2D6 | STANDARD |
| Oxycodone | OxyContin | Opioid Analgesic | CYP2D6 | STANDARD |
| Pantoprazole | Protonix | Proton Pump Inhibitor | CYP2C19 | STANDARD |
| Paroxetine | Paxil | SSRI Antidepressant | CYP2D6 | STANDARD |
| Pravastatin | Pravachol | Statin | SLCO1B1 | STANDARD |
| Propafenone | Rythmol | Antiarrhythmic | CYP2D6 | STANDARD |
| Risperidone | Risperdal | Antipsychotic | CYP2D6 | STANDARD |
| Rosuvastatin | Crestor | Statin | SLCO1B1 | STANDARD |
| Sertraline | Zoloft | SSRI Antidepressant | CYP2C19 | STANDARD |
| Simvastatin | Zocor | Statin | SLCO1B1 | STANDARD |
| Tacrolimus | Prograf | Immunosuppressant | CYP3A5 | STANDARD |
| Tamoxifen | Nolvadex | SERM (Oncology) | CYP2D6 | STANDARD |
| Tramadol | Ultram | Opioid Analgesic | CYP2D6 | STANDARD |
| Trimipramine | Surmontil | Tricyclic Antidepressant | CYP2D6 | STANDARD |
| Venlafaxine | Effexor | SNRI Antidepressant | CYP2D6 | STANDARD |
| Voriconazole | Vfend | Antifungal | CYP2C19 | STANDARD |

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*

Pharmacogenomic recommendations are based on CPIC guidelines (cpicpgx.org). DTC genetic tests have limitations: they may not detect all relevant variants, and results should be confirmed by clinical-grade testing before clinical use.

## Methods

- **Tool**: ClawBio PharmGx Reporter v0.2.0
- **SNP panel**: 33 pharmacogenomic variants across 13 genes
- **Star allele calling**: Simplified DTC-compatible algorithm (single-SNP per allele)
- **Phenotype assignment**: CPIC-based diplotype-to-phenotype mapping
- **Drug guidelines**: 59 drugs in the lookup table, simplified for DTC context

## Reproducibility

```bash
python pharmgx_reporter.py --input demo_patient.txt --output report
```

**Input checksum**: `ffe44b340edfbb21abf648f00c2ce68715f5c9453a590caef753bc25e316c5cc`

## References

- Corpas, M. (2026). ClawBio. https://github.com/ClawBio/ClawBio
- CPIC. Clinical Pharmacogenetics Implementation Consortium. https://cpicpgx.org/
- Diplotype-to-phenotype tables checked against CPIC (api.cpicpgx.org, 2026-10-05; DPYD against CPIC DPYD_Diplotype_Phenotype_Table.xlsx generated 2026-08-07); CYP1A2 and MTHFR not covered (no CPIC guideline).
- Caudle, K.E. et al. (2014). Standardizing terms for clinical pharmacogenetic test results. Genet Med, 16(9), 655-663.
- PharmGKB. https://www.pharmgkb.org/
""", 'result.json': """\
{
  "skill": "pharmgx",
  "version": "0.2.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:ffe44b340edfbb21",
  "datasets": [
    {
      "namespace": "https://api.cpicpgx.org",
      "name": "diplotype_phenotype",
      "version": "2026-10-05"
    },
    {
      "namespace": "https://files.cpicpgx.org",
      "name": "DPYD_Diplotype_Phenotype_Table.xlsx",
      "version": "2026-08-07"
    }
  ],
  "summary": {
    "total_snps_in_file": 23,
    "pgx_snps_found": 23,
    "pgx_snps_total": 33,
    "genes_profiled": 13,
    "drugs_assessed": 59,
    "drugs_standard": 40,
    "drugs_caution": 11,
    "drugs_avoid": 1,
    "drugs_indeterminate": 7,
    "clinpgx_enriched": 0
  },
  "data": {
    "gene_profiles": {
      "CYP2C19": {
        "diplotype": "*2/*17",
        "phenotype": "Intermediate Metabolizer"
      },
      "CYP2D6": {
        "diplotype": "*2/*41",
        "phenotype": "Normal Metabolizer"
      },
      "CYP2C9": {
        "diplotype": "*1/*2",
        "phenotype": "Intermediate Metabolizer"
      },
      "VKORC1": {
        "diplotype": "TT",
        "phenotype": "High Warfarin Sensitivity"
      },
      "SLCO1B1": {
        "diplotype": "TT",
        "phenotype": "Normal Function"
      },
      "DPYD": {
        "diplotype": "Normal/Normal (2/4 SNPs tested)",
        "phenotype": "Indeterminate (incomplete coverage: 2/4 SNPs tested)"
      },
      "TPMT": {
        "diplotype": "*1/*1 (2/3 SNPs tested)",
        "phenotype": "Indeterminate (incomplete coverage: 2/3 SNPs tested)"
      },
      "UGT1A1": {
        "diplotype": "Indeterminate (rs8175347 not tested)",
        "phenotype": "Indeterminate (rs8175347 not tested)"
      },
      "CYP3A5": {
        "diplotype": "*3/*3",
        "phenotype": "CYP3A5 Non-expressor"
      },
      "CYP2B6": {
        "diplotype": "*1/*9",
        "phenotype": "Intermediate Metabolizer"
      },
      "NUDT15": {
        "diplotype": "*1/*1 (1/2 SNPs tested)",
        "phenotype": "Indeterminate (incomplete coverage: 1/2 SNPs tested)"
      },
      "CYP1A2": {
        "diplotype": "*1/*1F",
        "phenotype": "Normal Metabolizer"
      },
      "MTHFR": {
        "diplotype": "677CC/1298AC",
        "phenotype": "Reduced MTHFR enzyme activity (677CT)"
      }
    },
    "drug_recommendations": {
      "standard": [
        {
          "drug": "Omeprazole",
          "brand": "Prilosec",
          "class": "Proton Pump Inhibitor",
          "gene": "CYP2C19",
          "classification": "standard"
        },
        {
          "drug": "Pantoprazole",
          "brand": "Protonix",
          "class": "Proton Pump Inhibitor",
          "gene": "CYP2C19",
          "classification": "standard"
        },
        {
          "drug": "Lansoprazole",
          "brand": "Prevacid",
          "class": "Proton Pump Inhibitor",
          "gene": "CYP2C19",
          "classification": "standard"
        },
        {
          "drug": "Esomeprazole",
          "brand": "Nexium",
          "class": "Proton Pump Inhibitor",
          "gene": "CYP2C19",
          "classification": "standard"
        },
        {
          "drug": "Dexlansoprazole",
          "brand": "Dexilant",
          "class": "Proton Pump Inhibitor",
          "gene": "CYP2C19",
          "classification": "standard"
        },
        {
          "drug": "Citalopram",
          "brand": "Celexa",
          "class": "SSRI Antidepressant",
          "gene": "CYP2C19",
          "classification": "standard"
        },
        {
          "drug": "Escitalopram",
          "brand": "Lexapro",
          "class": "SSRI Antidepressant",
          "gene": "CYP2C19",
          "classification": "standard"
        },
        {
          "drug": "Sertraline",
          "brand": "Zoloft",
          "class": "SSRI Antidepressant",
          "gene": "CYP2C19",
          "classification": "standard"
        },
        {
          "drug": "Voriconazole",
          "brand": "Vfend",
          "class": "Antifungal",
          "gene": "CYP2C19",
          "classification": "standard"
        },
        {
          "drug": "Codeine",
          "brand": "Tylenol w/ Codeine",
          "class": "Opioid Analgesic",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Tramadol",
          "brand": "Ultram",
          "class": "Opioid Analgesic",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Hydrocodone",
          "brand": "Vicodin",
          "class": "Opioid Analgesic",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Oxycodone",
          "brand": "OxyContin",
          "class": "Opioid Analgesic",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Tamoxifen",
          "brand": "Nolvadex",
          "class": "SERM (Oncology)",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Amitriptyline",
          "brand": "Elavil",
          "class": "Tricyclic Antidepressant",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Nortriptyline",
          "brand": "Pamelor",
          "class": "Tricyclic Antidepressant",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Desipramine",
          "brand": "Norpramin",
          "class": "Tricyclic Antidepressant",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Imipramine",
          "brand": "Tofranil",
          "class": "Tricyclic Antidepressant",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Doxepin",
          "brand": "Sinequan",
          "class": "Tricyclic Antidepressant",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Trimipramine",
          "brand": "Surmontil",
          "class": "Tricyclic Antidepressant",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Clomipramine",
          "brand": "Anafranil",
          "class": "Tricyclic Antidepressant",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Paroxetine",
          "brand": "Paxil",
          "class": "SSRI Antidepressant",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Fluoxetine",
          "brand": "Prozac",
          "class": "SSRI Antidepressant",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Venlafaxine",
          "brand": "Effexor",
          "class": "SNRI Antidepressant",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Metoprolol",
          "brand": "Lopressor",
          "class": "Beta-Blocker",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Ondansetron",
          "brand": "Zofran",
          "class": "Antiemetic",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Risperidone",
          "brand": "Risperdal",
          "class": "Antipsychotic",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Aripiprazole",
          "brand": "Abilify",
          "class": "Antipsychotic",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Haloperidol",
          "brand": "Haldol",
          "class": "Antipsychotic",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Atomoxetine",
          "brand": "Strattera",
          "class": "ADHD Medication",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Simvastatin",
          "brand": "Zocor",
          "class": "Statin",
          "gene": "SLCO1B1",
          "classification": "standard"
        },
        {
          "drug": "Atorvastatin",
          "brand": "Lipitor",
          "class": "Statin",
          "gene": "SLCO1B1",
          "classification": "standard"
        },
        {
          "drug": "Rosuvastatin",
          "brand": "Crestor",
          "class": "Statin",
          "gene": "SLCO1B1",
          "classification": "standard"
        },
        {
          "drug": "Pravastatin",
          "brand": "Pravachol",
          "class": "Statin",
          "gene": "SLCO1B1",
          "classification": "standard"
        },
        {
          "drug": "Tacrolimus",
          "brand": "Prograf",
          "class": "Immunosuppressant",
          "gene": "CYP3A5",
          "classification": "standard"
        },
        {
          "drug": "Clozapine",
          "brand": "Clozaril",
          "class": "Antipsychotic",
          "gene": "CYP1A2",
          "classification": "standard"
        },
        {
          "drug": "Diclofenac",
          "brand": "Voltaren",
          "class": "NSAID",
          "gene": "CYP2C9",
          "classification": "standard"
        },
        {
          "drug": "Dextromethorphan",
          "brand": "Robitussin DM",
          "class": "Antitussive",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Propafenone",
          "brand": "Rythmol",
          "class": "Antiarrhythmic",
          "gene": "CYP2D6",
          "classification": "standard"
        },
        {
          "drug": "Bupropion",
          "brand": "Wellbutrin / Zyban",
          "class": "Antidepressant / Smoking Cessation",
          "gene": "CYP2B6",
          "classification": "standard"
        }
      ],
      "caution": [
        {
          "drug": "Clopidogrel",
          "brand": "Plavix",
          "class": "Antiplatelet Agent",
          "gene": "CYP2C19",
          "classification": "caution"
        },
        {
          "drug": "Phenytoin",
          "brand": "Dilantin",
          "class": "Antiepileptic",
          "gene": "CYP2C9",
          "classification": "caution"
        },
        {
          "drug": "Celecoxib",
          "brand": "Celebrex",
          "class": "NSAID",
          "gene": "CYP2C9",
          "classification": "caution"
        },
        {
          "drug": "Flurbiprofen",
          "brand": "Ansaid",
          "class": "NSAID",
          "gene": "CYP2C9",
          "classification": "caution"
        },
        {
          "drug": "Piroxicam",
          "brand": "Feldene",
          "class": "NSAID",
          "gene": "CYP2C9",
          "classification": "caution"
        },
        {
          "drug": "Meloxicam",
          "brand": "Mobic",
          "class": "NSAID",
          "gene": "CYP2C9",
          "classification": "caution"
        },
        {
          "drug": "Efavirenz",
          "brand": "Sustiva",
          "class": "Antiretroviral",
          "gene": "CYP2B6",
          "classification": "caution"
        },
        {
          "drug": "Methotrexate",
          "brand": "Rheumatrex / Trexall",
          "class": "DMARD / Antineoplastic",
          "gene": "MTHFR",
          "classification": "caution"
        },
        {
          "drug": "Ibuprofen",
          "brand": "Advil / Motrin",
          "class": "NSAID",
          "gene": "CYP2C9",
          "classification": "caution"
        },
        {
          "drug": "Naproxen",
          "brand": "Aleve / Naprosyn",
          "class": "NSAID",
          "gene": "CYP2C9",
          "classification": "caution"
        },
        {
          "drug": "Methadone",
          "brand": "Dolophine",
          "class": "Opioid Analgesic",
          "gene": "CYP2B6",
          "classification": "caution"
        }
      ],
      "avoid": [
        {
          "drug": "Warfarin",
          "brand": "Coumadin",
          "class": "Anticoagulant",
          "gene": "CYP2C9+VKORC1",
          "classification": "avoid"
        }
      ],
      "indeterminate": [
        {
          "drug": "Fluorouracil",
          "brand": "5-FU",
          "class": "Antineoplastic",
          "gene": "DPYD",
          "classification": "indeterminate"
        },
        {
          "drug": "Capecitabine",
          "brand": "Xeloda",
          "class": "Antineoplastic",
          "gene": "DPYD",
          "classification": "indeterminate"
        },
        {
          "drug": "Azathioprine",
          "brand": "Imuran",
          "class": "Immunosuppressant",
          "gene": "TPMT",
          "classification": "indeterminate"
        },
        {
          "drug": "Mercaptopurine",
          "brand": "Purinethol",
          "class": "Immunosuppressant",
          "gene": "TPMT",
          "classification": "indeterminate"
        },
        {
          "drug": "Thioguanine",
          "brand": "Tabloid",
          "class": "Immunosuppressant",
          "gene": "TPMT",
          "classification": "indeterminate"
        },
        {
          "drug": "Irinotecan",
          "brand": "Camptosar",
          "class": "Antineoplastic",
          "gene": "UGT1A1",
          "classification": "indeterminate"
        },
        {
          "drug": "Atazanavir",
          "brand": "Reyataz",
          "class": "Antiretroviral",
          "gene": "UGT1A1",
          "classification": "indeterminate"
        }
      ]
    },
    "cpic_tables_checked": "api.cpicpgx.org, 2026-10-05; DPYD against CPIC DPYD_Diplotype_Phenotype_Table.xlsx generated 2026-08-07"
  }
}\
"""})


def test_every_variant_alt_is_a_single_base():
    """call_diplotype counts the alt base in a two-letter genotype, so an alt such as
    'DEL' or 'TA7' would never be counted and the allele would silently go uncalled."""
    bad = [(gene, rsid, v["alt"]) for gene, gdef in GENE_DEFS.items()
           for rsid, v in gdef.get("variants", {}).items() if v["alt"] not in ("A", "C", "G", "T")]
    assert not bad


# ── Calling-logic gaps found by mutation testing (mutmut 3.10) ────────────────

_BASES = "ACGT"


@given(st.text(alphabet=_BASES + "-DI", max_size=4))
def test_flip_genotype_round_trips(genotype):
    """Flipping twice restores any genotype; no-call and indel codes pass through."""
    assert flip_genotype(flip_genotype(genotype)) == genotype


def test_flip_genotype_keeps_non_nucleotide_calls():
    """23andMe writes no-calls as '--' and indels as 'D'/'I': they have no complement."""
    assert flip_genotype("--") == "--"
    assert flip_genotype("DI") == "DI"


_PHENOTYPE_PAIRS = [
    (gene, desc, cond)
    for gene, gdef in GENE_DEFS.items()
    for desc, conds in gdef.get("phenotypes", {}).items()
    for cond in conds
    if cond.count("/") == 1
]


@given(st.sampled_from(_PHENOTYPE_PAIRS))
def test_call_phenotype_ignores_allele_order(case):
    """Unphased data gives no allele order, so '*2/*1' must call the same as '*1/*2'."""
    gene, desc, cond = case
    a, b = cond.split("/")
    assert call_phenotype(gene, f"{b}/{a}") == desc


def test_call_phenotype_untested_gene_is_indeterminate():
    """A gene with no panel SNPs in the file gets no phenotype, and drives no drug rec."""
    assert call_diplotype("CYP2C19", {}) == "NOT_TESTED"
    phenotype = call_phenotype("CYP2C19", "NOT_TESTED")
    assert phenotype == "Indeterminate (not genotyped)"
    assert phenotype_to_key(phenotype) == "indeterminate"


def test_call_phenotype_full_coverage_annotation_is_not_incomplete():
    """Only a tested count below the total means incomplete coverage."""
    assert call_phenotype("TPMT", "*1/*1 (3/3 SNPs tested)") == "Normal Metabolizer"
    assert call_phenotype("TPMT", "*1/*1 (2/3 SNPs tested)").startswith(
        "Indeterminate (incomplete coverage")


def test_every_gene_phenotype_maps_to_a_rec_for_each_of_its_drugs():
    """A phenotype label with no GUIDELINES key would silently drop every drug for that gene."""
    for gene, gdef in GENE_DEFS.items():
        drugs = [name for name, g in GUIDELINES.items() if g.get("gene") == gene]
        for label in gdef.get("phenotypes", {}):
            key = phenotype_to_key(label)
            assert key != "indeterminate", f"{gene}: {label!r} maps to no key"
            for drug in drugs:
                assert key in GUIDELINES[drug]["recs"], f"{drug}: no rec for {gene} {label!r}"


def test_phenotype_to_key_strips_qualifier():
    """'(HapB3 not tested)'-style qualifiers must not hide the phenotype (#603)."""
    assert phenotype_to_key("Intermediate Metabolizer (HapB3 not tested)") == "intermediate_metabolizer"


def test_get_warfarin_rec_indeterminate_cyp2c9_phenotype():
    """An Indeterminate CYP2C9 call (not just a missing one) gives no genotype-guided dose."""
    cls, note = get_warfarin_rec({
        "CYP2C9": {"phenotype": "Indeterminate (incomplete coverage: 2/4 SNPs tested)"},
        "VKORC1": {"phenotype": "Normal Warfarin Sensitivity"},
    })
    assert cls == "indeterminate" and "CYP2C9" in note


def test_get_warfarin_rec_indeterminate_vkorc1_phenotype():
    cls, note = get_warfarin_rec({
        "CYP2C9": {"phenotype": "Normal Metabolizer"},
        "VKORC1": {"phenotype": "Indeterminate (not genotyped)"},
    })
    assert cls == "indeterminate" and "VKORC1" in note


@pytest.mark.parametrize("cyp2c9, vkorc1", [
    ("Unknown (unmapped diplotype: *1/*99)", "Normal Warfarin Sensitivity"),
    ("Normal Metabolizer", "Unknown (unmapped diplotype: CC)"),
])
def test_get_warfarin_rec_unknown_in_either_gene(cyp2c9, vkorc1):
    cls, note = get_warfarin_rec({"CYP2C9": {"phenotype": cyp2c9}, "VKORC1": {"phenotype": vkorc1}})
    assert cls == "indeterminate" and note


def test_get_warfarin_rec_caution_for_cyp2c9_intermediate():
    """CPIC warfarin (Johnson et al. 2017, Clin Pharmacol Ther 102:397): a CYP2C9 decreased-
    function genotype lowers the dose requirement, so IM with normal VKORC1 is neither the
    standard dose nor avoidance."""
    cls, note = get_warfarin_rec({
        "CYP2C9": {"phenotype": "Intermediate Metabolizer"},
        "VKORC1": {"phenotype": "Normal Warfarin Sensitivity"},
    })
    assert (cls, note) == ("caution", None)


def test_dpyd_keeps_the_two_lowest_function_alleles():
    """*2A het + c.2846A>T (D949V) hom is three variant alleles; call_diplotype documents that
    it keeps the two lowest-function ones so it never under-calls. CPIC DPYD (Amstutz et al.
    2018, Clin Pharmacol Ther 103:210): *2A (AS 0) + D949V (AS 0.5) = AS 0.5, Poor Metabolizer.
    Keeping D949V/D949V would give AS 1.0, Intermediate."""
    snps = {
        "rs3918290": {"genotype": "CT"},   # *2A het
        "rs55886062": {"genotype": "AA"},  # *13 ref
        "rs67376798": {"genotype": "AA"},  # D949V hom
        "rs75017182": {"genotype": "GG"},  # HapB3 ref
    }
    diplotype = call_diplotype("DPYD", snps)
    assert diplotype == "*2A/D949V"
    assert call_phenotype("DPYD", diplotype) == "Poor Metabolizer"


def test_parse_file_drops_no_calls(tmp_path):
    """23andMe writes a failed call as '--'; it is not a genotype and must not count."""
    lines = DEMO.read_text().splitlines()
    nocall_rsid = "rs4244285"
    edited = [
        "\t".join(line.split("\t")[:3] + ["--"]) if line.startswith(nocall_rsid + "\t") else line
        for line in lines
    ]
    assert edited != lines, f"{nocall_rsid} not in the demo file; the test would edit nothing"
    f = tmp_path / "nocall.txt"
    f.write_text("\n".join(edited) + "\n")
    _, total, pgx, _ = parse_file(str(f))
    _, demo_total, _, _ = parse_file(str(DEMO))
    assert nocall_rsid not in pgx
    assert total == demo_total - 1


@pytest.mark.parametrize("value, expected", [
    ("chr10", "10"), ("CHRX", "X"), ("10", "10"), (10, "10"), ("chr", None), (None, None),
])
def test_normalise_chrom(value, expected):
    """Docstring contract: 'chr10', '10', 10 -> '10'; unusable -> None."""
    assert _normalise_chrom(value) == expected


def test_methods_counts_match_definitions():
    fmt, total, pgx, _ = parse_file(str(DEMO))
    profiles = _profiles()
    report = generate_report(str(DEMO), fmt, total, pgx, profiles, lookup_drugs(profiles))
    methods = report.split("## Methods")[1].split("## ")[0]
    assert f"{len(PGX_SNPS)} pharmacogenomic variants across {len(GENE_DEFS)} genes" in methods
    assert f"**Drug guidelines**: {len(GUIDELINES)} drugs" in methods
