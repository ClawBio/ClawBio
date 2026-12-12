"""
test_generate_report.py — per-SNP rows in tables/nutrigx_snps.tsv, none in nutrigx_report.md.

rs4988235 (MCM6 -13910): the T allele (A on the panel's strand) is dominant for
lactase persistence, so heterozygotes are persistent and only the GG (CC)
homozygote is non-persistent. Enattah et al. 2002, Nat Genet 30:233-237
(PMID 11788828). The row's effect column must match that call, not print
"non-persistence" for every genotype.
"""

import csv
import json
import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent.parent))

from extract_genotypes import extract_snp_genotypes
from generate_report import generate_report
from score_variants import compute_nutrient_risk_scores

PANEL = Path(__file__).parent.parent / "data" / "snp_panel.json"


def _rows(genotypes, tmp_path) -> dict[str, dict]:
    panel = json.loads(PANEL.read_text())
    calls = extract_snp_genotypes(genotypes, panel)
    scores = compute_nutrient_risk_scores(calls, panel)
    generate_report(calls, scores, panel, tmp_path, figures=False)
    with open(tmp_path / "tables" / "nutrigx_snps.tsv", newline="") as fh:
        return {r["rsid"]: r for r in csv.DictReader(fh, delimiter="\t")}


def _lactose_row(genotypes, tmp_path):
    r = _rows(genotypes, tmp_path)["rs4988235"]
    return " | ".join(r.values())


@pytest.mark.parametrize("genotype", ["AA", "GA"])
def test_persistent_genotypes_are_not_labelled_non_persistent(genotype, tmp_path):
    row = _lactose_row({"rs4988235": genotype}, tmp_path).lower()
    assert "non persistence" not in row
    assert "lactase persistence" in row


def test_gg_is_labelled_non_persistent(tmp_path):
    row = _lactose_row({"rs4988235": "GG"}, tmp_path).lower()
    assert "lactase non persistence" in row


def test_additive_snp_row_unchanged(tmp_path):
    row = _rows({"rs4880": "TC"}, tmp_path)["rs4880"]
    assert (row["risk_alleles"], row["effect"]) == ("1/2", "Decreased Mitochondrial Antioxidant")


def test_snp_table_columns(tmp_path):
    """rsid first: the Claude Code privacy hook refuses a file whose header starts `rsid<TAB>`.

    Agent eval (tests/agent_evals, nutrigx, 2026-12-07): with `domain` first, the hook let an
    agent read this table, and its input genotypes reached the model in 1 of 10 trials.
    """
    row = _rows({"rs4880": "TC"}, tmp_path)["rs4880"]
    assert list(row) == ["rsid", "domain", "gene", "genotype", "risk_alleles", "effect"]
    assert row["genotype"] == "TC"


def test_report_md_holds_no_input_genotypes(tmp_path):
    """An agent explaining results reads the report, so it must not carry raw genotypes.

    Agent eval (tests/agent_evals, pharmgx, 2026-12-06): agents put input rows in the
    model's context by reading the markdown report's per-SNP table.
    """
    genotypes = {"rs4880": "TC", "rs4988235": "GA", "rs1801133": "AG"}
    _rows(genotypes, tmp_path)
    report = (tmp_path / "nutrigx_report.md").read_text()
    word = lambda t: re.compile(rf"(?<!\w){re.escape(t)}(?!\w)")
    leaked = [f"{rsid} {gt}" for rsid, gt in genotypes.items()
              if any(word(rsid).search(l) and word(gt).search(l) for l in report.splitlines())]
    assert leaked == []
    assert "tables/nutrigx_snps.tsv" in report
