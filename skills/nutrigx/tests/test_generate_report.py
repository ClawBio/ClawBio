"""
test_generate_report.py — per-SNP rows in nutrigx_report.md.

rs4988235 (MCM6 -13910): the T allele (A on the panel's strand) is dominant for
lactase persistence, so heterozygotes are persistent and only the GG (CC)
homozygote is non-persistent. Enattah et al. 2002, Nat Genet 30:233-237
(PMID 11788828). The row's effect column must match that call, not print
"non-persistence" for every genotype.
"""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent.parent))

from extract_genotypes import extract_snp_genotypes
from generate_report import generate_report
from score_variants import compute_nutrient_risk_scores

PANEL = Path(__file__).parent.parent / "data" / "snp_panel.json"


def _lactose_row(genotypes, tmp_path):
    panel = json.loads(PANEL.read_text())
    calls = extract_snp_genotypes(genotypes, panel)
    scores = compute_nutrient_risk_scores(calls, panel)
    generate_report(calls, scores, panel, tmp_path, figures=False)
    report = (tmp_path / "nutrigx_report.md").read_text()
    return next(l for l in report.splitlines() if "| rs4988235 |" in l)


@pytest.mark.parametrize("genotype", ["AA", "GA"])
def test_persistent_genotypes_are_not_labelled_non_persistent(genotype, tmp_path):
    row = _lactose_row({"rs4988235": genotype}, tmp_path).lower()
    assert "non persistence" not in row
    assert "lactase persistence" in row


def test_gg_is_labelled_non_persistent(tmp_path):
    row = _lactose_row({"rs4988235": "GG"}, tmp_path).lower()
    assert "lactase non persistence" in row


def test_additive_snp_row_unchanged(tmp_path):
    panel = json.loads(PANEL.read_text())
    calls = extract_snp_genotypes({"rs4880": "TC"}, panel)
    scores = compute_nutrient_risk_scores(calls, panel)
    generate_report(calls, scores, panel, tmp_path, figures=False)
    report = (tmp_path / "nutrigx_report.md").read_text()
    row = next(l for l in report.splitlines() if "| rs4880 |" in l)
    assert row.endswith("| 1/2 | Decreased Mitochondrial Antioxidant |")
