"""
test_mtr_vdr_sod2_direction.py — MTR rs1805087 A, VDR rs2228570 T and SOD2
rs4880 T are the risk alleles.

rs1805087 (MTR D919G): in the panel's citation (Harmon et al. 1999, PMID
10520212), the DD genotype (A/A, Asp919) raised homocysteine (OR 1.58 for being
in the upper half of the distribution). MTR is on the plus strand.

rs2228570 (VDR FokI): in its citation (Arai et al. 1997, PMID 9169350), the ACG
allele (C on the coding strand) gave about 1.7-fold more vitamin D-dependent
transactivation than ATG (T), and ACG homozygotes had 12% higher lumbar BMD
than ATG homozygotes. VDR is on the minus strand, so coding T is plus-strand A.

rs4880 (SOD2 Ala16Val): in its citation (Sutton et al. 2003, PMID 12618592),
the Val precursor (T on the coding strand) was partly arrested in the inner
mitochondrial membrane, and Ala (C) produced 30-40% more active MnSOD. SOD2 is
on the minus strand, so coding T is plus-strand A.

The panel scored G, C and C as the risk alleles, so a sample that is plus-strand
AA at all three came out at 0 in the folate, vitamin D and antioxidant domains.
All three SNPs are A/G on the plus strand and are not palindromic, so T/C calls
on the minus strand must resolve to the same counts.
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from extract_genotypes import extract_snp_genotypes
from score_variants import compute_nutrient_risk_scores

PANEL = Path(__file__).parent.parent / "data" / "snp_panel.json"

RSIDS = ("rs1805087", "rs2228570", "rs4880")
DOMAINS = ("folate", "vitamin_d", "antioxidant")


def load_panel():
    with open(PANEL) as f:
        return json.load(f)


def _call(rsid, genotype):
    return extract_snp_genotypes({rsid: genotype}, load_panel())[rsid]


def _scores(genotype):
    panel = load_panel()
    calls = extract_snp_genotypes({rsid: genotype for rsid in RSIDS}, panel)
    return compute_nutrient_risk_scores(calls, panel)


def test_panel_entries_direction_and_citation():
    panel = {s["rsid"]: s for s in load_panel()}
    mtr, vdr, sod2 = (panel[rsid] for rsid in RSIDS)
    assert (mtr["ref_allele"], mtr["risk_allele"], mtr["pmid"]) == ("G", "A", "10520212")
    assert (vdr["ref_allele"], vdr["risk_allele"], vdr["pmid"]) == ("C", "T", "9169350")
    assert (sod2["ref_allele"], sod2["risk_allele"], sod2["pmid"]) == ("C", "T", "12618592")


def test_plus_strand_counts():
    for rsid in RSIDS:
        for genotype, expected in (("AA", 2), ("AG", 1), ("GA", 1), ("GG", 0)):
            call = _call(rsid, genotype)
            assert call["status"] == "found", (rsid, genotype)
            assert call["risk_count"] == expected, f"{rsid} {genotype}: {call['risk_count']} != {expected}"


def test_minus_strand_counts():
    for rsid in RSIDS:
        for genotype, expected in (("TT", 2), ("TC", 1), ("CT", 1), ("CC", 0)):
            call = _call(rsid, genotype)
            assert call["status"] == "found", (rsid, genotype)
            assert call["risk_count"] == expected, f"{rsid} {genotype}: {call['risk_count']} != {expected}"


def test_plus_aa_scores_elevated_and_gg_low():
    aa = _scores("AA")
    gg = _scores("GG")
    for domain in DOMAINS:
        assert (aa[domain]["score"], aa[domain]["category"]) == (10.0, "Elevated"), domain
        assert (gg[domain]["score"], gg[domain]["category"]) == (0.0, "Low"), domain
