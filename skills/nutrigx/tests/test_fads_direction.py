"""
test_fads_direction.py — FADS1 rs174546 T and FADS2 rs1535 G are the
lower-desaturation alleles.

rs174546: in the panel's citation (Zietemann et al. 2010, PMID 20691134),
estimated D5D and D6D activity "strongly decreased with increasing number of
the minor T-allele". rs1535: in its citation (Lemaitre et al. 2011, PMID
21829377), the ALA-EPA association in GG carriers was less than half that in
AA carriers. The panel scored C and A as the risk alleles, so a CC / AA sample
came out at maximum omega-3 risk. The SNPs are C/T and A/G on the plus strand in
GRCh37 and GRCh38 and are not palindromic, so minus-strand calls must resolve to
the same counts.
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from extract_genotypes import extract_snp_genotypes
from score_variants import compute_nutrient_risk_scores

PANEL = Path(__file__).parent.parent / "data" / "snp_panel.json"


def load_panel():
    with open(PANEL) as f:
        return json.load(f)


def _call(rsid, genotype):
    return extract_snp_genotypes({rsid: genotype}, load_panel())[rsid]


def _omega3(genotypes):
    panel = load_panel()
    return compute_nutrient_risk_scores(extract_snp_genotypes(genotypes, panel), panel)["omega3"]


def test_panel_entries_direction_and_citation():
    panel = {s["rsid"]: s for s in load_panel()}
    fads1, fads2 = panel["rs174546"], panel["rs1535"]
    assert (fads1["ref_allele"], fads1["risk_allele"], fads1["pmid"]) == ("C", "T", "20691134")
    assert (fads2["ref_allele"], fads2["risk_allele"], fads2["pmid"]) == ("A", "G", "21829377")


def test_plus_strand_counts():
    cases = {
        "rs174546": (("TT", 2), ("TC", 1), ("CT", 1), ("CC", 0)),
        "rs1535": (("GG", 2), ("GA", 1), ("AG", 1), ("AA", 0)),
    }
    for rsid, expected_counts in cases.items():
        for genotype, expected in expected_counts:
            call = _call(rsid, genotype)
            assert call["status"] == "found", (rsid, genotype)
            assert call["risk_count"] == expected, f"{rsid} {genotype}: {call['risk_count']} != {expected}"


def test_minus_strand_counts():
    cases = {
        "rs174546": (("AA", 2), ("AG", 1), ("GA", 1), ("GG", 0)),
        "rs1535": (("CC", 2), ("CT", 1), ("TC", 1), ("TT", 0)),
    }
    for rsid, expected_counts in cases.items():
        for genotype, expected in expected_counts:
            call = _call(rsid, genotype)
            assert call["status"] == "found", (rsid, genotype)
            assert call["risk_count"] == expected, f"{rsid} {genotype}: {call['risk_count']} != {expected}"


def test_cc_aa_scores_low_and_tt_gg_elevated():
    cc_aa = _omega3({"rs174546": "CC", "rs1535": "AA"})
    tt_gg = _omega3({"rs174546": "TT", "rs1535": "GG"})
    assert (cc_aa["score"], cc_aa["category"]) == (0.0, "Low")
    assert (tt_gg["score"], tt_gg["category"]) == (10.0, "Elevated")
