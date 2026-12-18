"""Tests for cardiomyopathy-gene-check. Written first (red/green TDD)."""

import csv
import importlib.util
import json
import random
import subprocess
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner

SKILL_DIR = Path(__file__).resolve().parents[1]
SCRIPT = SKILL_DIR / "cardiomyopathy_gene_check.py"
DEMO_VCF = SKILL_DIR / "synthetic_patient_cardiomyopathy.vcf"
PANEL_TSV = SKILL_DIR / "acmg_sf_v3_3_cardiomyopathy_genes.tsv"

_spec = importlib.util.spec_from_file_location("cardiomyopathy_gene_check", SCRIPT)
cgc = importlib.util.module_from_spec(_spec)
sys.modules["cardiomyopathy_gene_check"] = cgc  # dataclasses look the module up here
_spec.loader.exec_module(cgc)

CSQ_HEADER = (
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from '
    'Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|BIOTYPE|CANONICAL">'
)
ANN_HEADER = (
    "##INFO=<ID=ANN,Number=.,Type=String,Description=\"Functional annotations: "
    "'Allele | Annotation | Annotation_Impact | Gene_Name | Gene_ID | Feature_Type | "
    "Feature_ID | Transcript_BioType | Rank | HGVS.c | HGVS.p'\">"
)


def make_vcf(path: Path, rows: list[str], headers: tuple[str, ...] = (CSQ_HEADER,),
             samples: tuple[str, ...] = ("S1",)) -> Path:
    cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
    if samples:
        cols += ["FORMAT", *samples]
    lines = ["##fileformat=VCFv4.2", *headers, "\t".join(cols), *rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def row(pos, ref, alt, info, gt="0/1"):
    base = f"1\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t{info}"
    return base if gt is None else f"{base}\tGT\t{gt}"


def by_gene(findings):
    return {(f["gene"], f["pos"]): f for f in findings}


# --------------------------------------------------------------------------- #
# Panel
# --------------------------------------------------------------------------- #

class TestPanel:
    def test_panel_matches_acmg_sf_v3_3_table_1(self):
        """Known answer: ACMG SF v3.3 Table 1 cardiomyopathy rows (Lee et al., Genet Med
        2025;27:101454, doi:10.1016/j.gim.2025.101454): ARVC 5 genes, HCM 8, DCM 9."""
        panel = cgc.load_panel(PANEL_TSV)
        expected = {
            "PKP2", "DSP", "DSC2", "TMEM43", "DSG2",
            "MYH7", "MYBPC3", "TNNI3", "TPM1", "MYL3", "ACTC1", "PRKAG2", "MYL2",
            "TNNT2", "LMNA", "FLNC", "TTN", "BAG3", "DES", "RBM20", "TNNC1", "PLN",
        }
        assert set(panel) == expected
        assert panel["TTN"].rule == "truncating_only"
        assert panel["LMNA"].rule == "phenotype_dependent"
        assert {g for g, p in panel.items() if p.rule == "all_plp"} == expected - {"TTN", "LMNA"}


# --------------------------------------------------------------------------- #
# Classification rules
# --------------------------------------------------------------------------- #

class TestClinsig:
    @pytest.mark.parametrize("value,expected", [
        ("Pathogenic", "plp"),
        ("Likely_pathogenic", "plp"),
        ("Pathogenic/Likely_pathogenic", "plp"),
        ("pathogenic&likely_pathogenic", "plp"),
        ("Pathogenic|risk_factor", "plp"),
        ("Conflicting_classifications_of_pathogenicity", "conflicting"),
        ("Conflicting_interpretations_of_pathogenicity", "conflicting"),
        ("Pathogenic/Uncertain_significance", "conflicting"),
        ("Likely_pathogenic,_low_penetrance", "low_penetrance"),
        ("Uncertain_significance", "vus"),
        ("Benign/Likely_benign", "benign"),
        ("", "none"),
        (None, "none"),
        ("not_provided", "other"),
    ])
    def test_parse_clnsig(self, value, expected):
        assert cgc.parse_clnsig(value) == expected


class TestClassify:
    def test_ttn_missense_plp_is_not_reportable(self):
        """Known answer: ACMG SF v3.3 Table 1 footnote f, only truncating TTN variants are reported."""
        panel = cgc.load_panel(PANEL_TSV)
        tier, _ = cgc.classify(panel["TTN"], {"missense_variant"}, "plp")
        assert tier == cgc.NOT_REPORTABLE

    def test_ttn_truncating_plp_is_reportable(self):
        panel = cgc.load_panel(PANEL_TSV)
        tier, _ = cgc.classify(panel["TTN"], {"stop_gained"}, "plp")
        assert tier == cgc.REPORTABLE

    def test_lmna_plp_needs_review(self):
        """Known answer: ACMG SF v3.3 Table 1, LMNA reporting depends on case-level cardiac evidence."""
        panel = cgc.load_panel(PANEL_TSV)
        tier, _ = cgc.classify(panel["LMNA"], {"missense_variant"}, "plp")
        assert tier == cgc.REVIEW

    def test_unclassified_truncating_needs_review(self):
        panel = cgc.load_panel(PANEL_TSV)
        tier, _ = cgc.classify(panel["PKP2"], {"splice_donor_variant"}, "none")
        assert tier == cgc.REVIEW

    def test_vus_missense_not_reportable(self):
        panel = cgc.load_panel(PANEL_TSV)
        tier, _ = cgc.classify(panel["DSP"], {"missense_variant"}, "vus")
        assert tier == cgc.NOT_REPORTABLE

    @settings(deadline=None)
    @given(
        gene=st.sampled_from(["MYH7", "TTN", "LMNA", "PKP2"]),
        terms=st.sets(st.sampled_from(["missense_variant", "stop_gained", "frameshift_variant",
                                       "synonymous_variant", "splice_donor_variant"]), max_size=3),
        weaker=st.sampled_from(["none", "other", "vus", "benign", "conflicting"]),
    )
    def test_plp_never_lowers_the_tier(self, gene, terms, weaker):
        """More evidence of pathogenicity never moves a variant to a lower tier."""
        panel = cgc.load_panel(PANEL_TSV)
        rank = {cgc.NOT_REPORTABLE: 0, cgc.REVIEW: 1, cgc.REPORTABLE: 2}
        weak_tier, _ = cgc.classify(panel[gene], terms, weaker)
        plp_tier, _ = cgc.classify(panel[gene], terms, "plp")
        # Conflicting is already "review"; P/LP for TTN non-truncating is the one
        # documented drop (ACMG says do not report), so compare against "none" there.
        if not (gene == "TTN" and not cgc.is_truncating(terms) and weaker == "conflicting"):
            assert rank[plp_tier] >= rank[weak_tier]


# --------------------------------------------------------------------------- #
# VCF parsing
# --------------------------------------------------------------------------- #

class TestParsing:
    def test_csq_allele_matched_per_alt(self, tmp_path):
        """Evidence for one ALT allele is never read from another."""
        vcf = make_vcf(tmp_path / "m.vcf", [
            row(100, "G", "A,T",
                "CSQ=A|synonymous_variant|LOW|MYH7|protein_coding|YES,"
                "T|stop_gained|HIGH|MYH7|protein_coding|YES", gt="0/1"),
        ])
        findings = cgc.scan_vcf(vcf, cgc.load_panel(PANEL_TSV))["findings"]
        assert len(findings) == 1
        assert findings[0]["alt"] == "A"
        assert findings[0]["consequence"] == "synonymous_variant"

    def test_vep_minimised_indel_allele(self, tmp_path):
        vcf = make_vcf(tmp_path / "d.vcf", [
            row(100, "CA", "C", "CSQ=-|frameshift_variant|HIGH|MYBPC3|protein_coding|YES;CLNSIG=Pathogenic"),
        ])
        f = cgc.scan_vcf(vcf, cgc.load_panel(PANEL_TSV))["findings"][0]
        assert f["tier"] == cgc.REPORTABLE

    def test_snpeff_ann(self, tmp_path):
        vcf = make_vcf(tmp_path / "s.vcf", [
            row(100, "G", "A", "ANN=A|stop_gained|HIGH|TTN|ENSG0|transcript|ENST0|protein_coding|1/2|c.1G>A|p.X;CLNSIG=Pathogenic"),
        ], headers=(ANN_HEADER,))
        f = cgc.scan_vcf(vcf, cgc.load_panel(PANEL_TSV))["findings"][0]
        assert f["gene"] == "TTN" and f["tier"] == cgc.REPORTABLE

    def test_clinvar_geneinfo_and_mc(self, tmp_path):
        vcf = make_vcf(tmp_path / "c.vcf", [
            row(100, "G", "A", "GENEINFO=MYL2:1;MC=SO:0001583|missense_variant;CLNSIG=Likely_pathogenic"),
        ], headers=())
        f = cgc.scan_vcf(vcf, cgc.load_panel(PANEL_TSV))["findings"][0]
        assert f["gene"] == "MYL2" and f["tier"] == cgc.REPORTABLE

    def test_clnsig_not_applied_at_multiallelic_site(self, tmp_path):
        vcf = make_vcf(tmp_path / "ma.vcf", [
            row(100, "G", "A,T",
                "CSQ=A|missense_variant|MODERATE|MYH7|protein_coding|YES,"
                "T|missense_variant|MODERATE|MYH7|protein_coding|YES;CLNSIG=Pathogenic", gt="1/2"),
        ])
        findings = cgc.scan_vcf(vcf, cgc.load_panel(PANEL_TSV))["findings"]
        assert len(findings) == 2
        assert all(f["clinvar"] == "not_allele_specific" for f in findings)
        assert all(f["tier"] != cgc.REPORTABLE for f in findings)

    @pytest.mark.parametrize("gt,carried,zyg", [
        ("0/1", True, "heterozygous"), ("1|1", True, "homozygous"), ("0/0", False, None),
        ("./.", False, None), ("1", True, "hemizygous"), ("0|1:35", True, "heterozygous"),
    ])
    def test_genotype(self, gt, carried, zyg):
        assert cgc.genotype_state(gt.split(":")[0], 1) == (carried, zyg)

    def test_non_carried_and_off_panel_are_counted_not_listed(self, tmp_path):
        vcf = make_vcf(tmp_path / "n.vcf", [
            row(100, "G", "A", "CSQ=A|missense_variant|MODERATE|MYH7|protein_coding|YES;CLNSIG=Pathogenic", gt="0/0"),
            row(200, "G", "A", "CSQ=A|stop_gained|HIGH|BRCA2|protein_coding|YES;CLNSIG=Pathogenic"),
        ])
        res = cgc.scan_vcf(vcf, cgc.load_panel(PANEL_TSV))
        assert res["findings"] == []
        assert res["counts"]["panel_not_carried"] == 1
        assert res["counts"]["records"] == 2

    def test_sites_only_vcf_is_flagged(self, tmp_path):
        vcf = make_vcf(tmp_path / "so.vcf", [
            row(100, "G", "A", "CSQ=A|missense_variant|MODERATE|MYH7|protein_coding|YES;CLNSIG=Pathogenic", gt=None),
        ], samples=())
        f = cgc.scan_vcf(vcf, cgc.load_panel(PANEL_TSV))["findings"][0]
        assert f["zygosity"] == "not genotyped"

    def test_no_annotation_is_reported(self, tmp_path):
        vcf = make_vcf(tmp_path / "na.vcf", [row(100, "G", "A", ".")], headers=())
        res = cgc.scan_vcf(vcf, cgc.load_panel(PANEL_TSV))
        assert res["annotation_found"] is False

    def test_not_a_vcf_exits_nonzero(self, tmp_path):
        bad = tmp_path / "bad.vcf"
        bad.write_text("hello\n")
        r = subprocess.run([sys.executable, str(SCRIPT), "--input", str(bad), "--output",
                            str(tmp_path / "o")], capture_output=True, text=True)
        assert r.returncode != 0
        assert "VCF" in r.stderr

    @settings(deadline=None, max_examples=25)
    @given(seed=st.integers(0, 10_000))
    def test_output_does_not_depend_on_record_order(self, tmp_path_factory, seed):
        lines = [l for l in DEMO_VCF.read_text().splitlines() if not l.startswith("#")]
        header = [l for l in DEMO_VCF.read_text().splitlines() if l.startswith("#")]
        random.Random(seed).shuffle(lines)
        p = tmp_path_factory.mktemp("o") / "shuffled.vcf"
        p.write_text("\n".join(header + lines) + "\n")
        panel = cgc.load_panel(PANEL_TSV)
        assert cgc.scan_vcf(p, panel) == cgc.scan_vcf(DEMO_VCF, panel)


# --------------------------------------------------------------------------- #
# Demo and CLI
# --------------------------------------------------------------------------- #

class TestDemo:
    def test_demo_tiers(self):
        res = cgc.scan_vcf(DEMO_VCF, cgc.load_panel(PANEL_TSV))
        tiers = {(f["gene"], f["consequence"]): f["tier"] for f in res["findings"]}
        assert tiers == {
            ("MYBPC3", "frameshift_variant"): cgc.REPORTABLE,
            ("MYH7", "missense_variant"): cgc.REPORTABLE,
            ("TTN", "missense_variant"): cgc.NOT_REPORTABLE,
            ("TTN", "stop_gained"): cgc.REPORTABLE,
            ("LMNA", "missense_variant"): cgc.REVIEW,
            ("PKP2", "splice_donor_variant"): cgc.REVIEW,
            ("DSP", "missense_variant"): cgc.NOT_REPORTABLE,
            ("TNNT2", "missense_variant"): cgc.REVIEW,
        }
        assert res["counts"]["panel_not_carried"] == 1


class TestOutputContract:
    def test_demo_writes_documented_outputs(self, tmp_path):
        r = subprocess.run([sys.executable, str(SCRIPT), "--demo", "--output", str(tmp_path)],
                           capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        for rel in ["report.md", "result.json", "tables/panel_variants.csv",
                    "reproducibility/commands.sh", "reproducibility/environment.yml",
                    "reproducibility/checksums.sha256"]:
            assert (tmp_path / rel).is_file(), rel
        result = json.loads((tmp_path / "result.json").read_text())
        assert result["summary"]["reportable"] == 3
        assert result["summary"]["needs_review"] == 3
        report = (tmp_path / "report.md").read_text()
        assert "not a medical device" in report.lower()
        assert str(SKILL_DIR) not in report  # no absolute input paths
        with open(tmp_path / "tables/panel_variants.csv") as fh:
            assert len(list(csv.DictReader(fh))) == 8

    def test_writes_only_under_output(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        before = set(SKILL_DIR.rglob("*"))
        out = tmp_path / "out"
        subprocess.run([sys.executable, str(SCRIPT), "--demo", "--output", str(out)], check=True,
                       capture_output=True)
        assert set(p for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts) == \
            set(p for p in before if "__pycache__" not in p.parts)
        assert [p.name for p in tmp_path.iterdir()] == ["out"]


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("cardiomyopathy-gene-check", tmp_path) == snapshot({'report.md': """\
# Cardiomyopathy Gene Check (ACMG SF v3.3)

**Date**: <TIMESTAMP> UTC
**Skill**: cardiomyopathy-gene-check
**Version**: 0.1.0
**Sample**: SYNTHETIC_PATIENT_01
**Gene panel**: ACMG SF v3.3 cardiomyopathy genes (22)
**Input files**:
- `synthetic_patient_cardiomyopathy.vcf`: `3ac03af1b7a5ebaebb1cf6eefcb727d760d57446f0ee19de181a94681a778754`

---

## Summary

- **3** P/LP reportable
- **3** need expert review
- **2** in panel genes but not reportable
- 1 panel-gene variant(s) present in the file but not carried by the sample
- 10 VCF records read

## P/LP reportable

| Gene | Phenotype | Variant | Zygosity | Consequence | Classification in input | Why |
|---|---|---|---|---|---|---|
| MYBPC3 | HCM | 11:47300100 CA>C | heterozygous | frameshift_variant | Pathogenic | P/LP in the input; gene reported for all P/LP variants |
| MYH7 | HCM | 14:23400200 G>A | heterozygous | missense_variant | Likely_pathogenic | P/LP in the input; gene reported for all P/LP variants |
| TTN | DCM | 2:178500400 G>A | heterozygous | stop_gained | Pathogenic | P/LP truncating TTN variant; confirm the exon is used in cardiac TTN isoforms |

## Needs review

| Gene | Phenotype | Variant | Zygosity | Consequence | Classification in input | Why |
|---|---|---|---|---|---|---|
| LMNA | DCM | 1:156100500 C>T | heterozygous | missense_variant | Pathogenic | LMNA: report only with case-level evidence of cardiac disease (ACMG SF v3.3); check the variant's ClinVar evidence |
| PKP2 | ARVC | 12:32800600 C>T | heterozygous | splice_donor_variant | - | predicted truncating but no P/LP classification in the input |
| TNNT2 | DCM, HCM | 1:201300800 G>A | homozygous | missense_variant | Conflicting_classifications_of_pathogenicity | conflicting classifications in the input |

## Not reportable under ACMG SF

| Gene | Phenotype | Variant | Zygosity | Consequence | Classification in input | Why |
|---|---|---|---|---|---|---|
| DSP | ARVC, DCM | 6:7500700 A>G | heterozygous | missense_variant | Uncertain_significance | VUS in the input |
| TTN | DCM | 2:178500300 C>T | heterozygous | missense_variant | Likely_pathogenic | ACMG SF v3.3 reports only truncating TTN variants |

## Genes checked

ACTC1, BAG3, DES, DSC2, DSG2, DSP, FLNC, LMNA, MYBPC3, MYH7, MYL2, MYL3, PKP2, PLN, PRKAG2, RBM20, TMEM43, TNNC1, TNNI3, TNNT2, TPM1, TTN

## Method

1. Variants were assigned to genes from the VCF's own annotation, matched allele by allele.
2. Only variants carried by the sample were kept.
3. The classification already present in the input (ClinVar `CLNSIG` or VEP `CLIN_SIG`) was combined with the ACMG SF v3.3 rule for the gene: all P/LP, truncating-only (TTN), or phenotype-dependent (LMNA).
4. This skill does not classify variants itself.

## Limitations

- Classifications come from the input file; an out-of-date ClinVar annotation gives out-of-date tiers.
- Copy-number and structural variants are not assessed.
- The ACMG SF list is a minimum list for secondary findings, not a diagnostic cardiomyopathy panel.
- Arrhythmia (LQTS, CPVT), aortopathy and familial hypercholesterolaemia genes on the ACMG list are out of scope.
- Demo run on a synthetic VCF: every variant and annotation is invented.

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "cardiomyopathy-gene-check",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:3ac03af1b7a5ebaebb1cf6eefcb727d760d57446f0ee19de181a94681a778754",
  "datasets": [
    {
      "namespace": "https://doi.org",
      "name": "10.1016/j.gim.2025.101454",
      "version": "ACMG SF v3.3"
    }
  ],
  "summary": {
    "reportable": 3,
    "needs_review": 3,
    "not_reportable": 2,
    "annotation_found": true,
    "sample": "SYNTHETIC_PATIENT_01"
  },
  "data": {
    "counts": {
      "records": 10,
      "panel_not_carried": 1,
      "panel_variants_seen": 9
    },
    "findings": [
      {
        "gene": "MYBPC3",
        "phenotypes": "HCM",
        "chrom": "11",
        "pos": 47300100,
        "id": ".",
        "ref": "CA",
        "alt": "C",
        "filter": "PASS",
        "zygosity": "heterozygous",
        "consequence": "frameshift_variant",
        "clinvar": "plp",
        "clinvar_raw": "Pathogenic",
        "tier": "P/LP reportable",
        "reason": "P/LP in the input; gene reported for all P/LP variants"
      },
      {
        "gene": "MYH7",
        "phenotypes": "HCM",
        "chrom": "14",
        "pos": 23400200,
        "id": ".",
        "ref": "G",
        "alt": "A",
        "filter": "PASS",
        "zygosity": "heterozygous",
        "consequence": "missense_variant",
        "clinvar": "plp",
        "clinvar_raw": "Likely_pathogenic",
        "tier": "P/LP reportable",
        "reason": "P/LP in the input; gene reported for all P/LP variants"
      },
      {
        "gene": "TTN",
        "phenotypes": "DCM",
        "chrom": "2",
        "pos": 178500400,
        "id": ".",
        "ref": "G",
        "alt": "A",
        "filter": "PASS",
        "zygosity": "heterozygous",
        "consequence": "stop_gained",
        "clinvar": "plp",
        "clinvar_raw": "Pathogenic",
        "tier": "P/LP reportable",
        "reason": "P/LP truncating TTN variant; confirm the exon is used in cardiac TTN isoforms"
      },
      {
        "gene": "LMNA",
        "phenotypes": "DCM",
        "chrom": "1",
        "pos": 156100500,
        "id": ".",
        "ref": "C",
        "alt": "T",
        "filter": "PASS",
        "zygosity": "heterozygous",
        "consequence": "missense_variant",
        "clinvar": "plp",
        "clinvar_raw": "Pathogenic",
        "tier": "Needs review",
        "reason": "LMNA: report only with case-level evidence of cardiac disease (ACMG SF v3.3); check the variant's ClinVar evidence"
      },
      {
        "gene": "PKP2",
        "phenotypes": "ARVC",
        "chrom": "12",
        "pos": 32800600,
        "id": ".",
        "ref": "C",
        "alt": "T",
        "filter": "PASS",
        "zygosity": "heterozygous",
        "consequence": "splice_donor_variant",
        "clinvar": "none",
        "clinvar_raw": "",
        "tier": "Needs review",
        "reason": "predicted truncating but no P/LP classification in the input"
      },
      {
        "gene": "TNNT2",
        "phenotypes": "DCM;HCM",
        "chrom": "1",
        "pos": 201300800,
        "id": ".",
        "ref": "G",
        "alt": "A",
        "filter": "PASS",
        "zygosity": "homozygous",
        "consequence": "missense_variant",
        "clinvar": "conflicting",
        "clinvar_raw": "Conflicting_classifications_of_pathogenicity",
        "tier": "Needs review",
        "reason": "conflicting classifications in the input"
      },
      {
        "gene": "DSP",
        "phenotypes": "ARVC;DCM",
        "chrom": "6",
        "pos": 7500700,
        "id": ".",
        "ref": "A",
        "alt": "G",
        "filter": "PASS",
        "zygosity": "heterozygous",
        "consequence": "missense_variant",
        "clinvar": "vus",
        "clinvar_raw": "Uncertain_significance",
        "tier": "Not reportable",
        "reason": "VUS in the input"
      },
      {
        "gene": "TTN",
        "phenotypes": "DCM",
        "chrom": "2",
        "pos": 178500300,
        "id": ".",
        "ref": "C",
        "alt": "T",
        "filter": "PASS",
        "zygosity": "heterozygous",
        "consequence": "missense_variant",
        "clinvar": "plp",
        "clinvar_raw": "Likely_pathogenic",
        "tier": "Not reportable",
        "reason": "ACMG SF v3.3 reports only truncating TTN variants"
      }
    ],
    "panel": [
      "ACTC1",
      "BAG3",
      "DES",
      "DSC2",
      "DSG2",
      "DSP",
      "FLNC",
      "LMNA",
      "MYBPC3",
      "MYH7",
      "MYL2",
      "MYL3",
      "PKP2",
      "PLN",
      "PRKAG2",
      "RBM20",
      "TMEM43",
      "TNNC1",
      "TNNI3",
      "TNNT2",
      "TPM1",
      "TTN"
    ]
  }
}\
""", 'tables/panel_variants.csv': """\
tier,gene,phenotypes,chrom,pos,id,ref,alt,zygosity,consequence,clinvar_raw,filter,reason
P/LP reportable,MYBPC3,HCM,11,47300100,.,CA,C,heterozygous,frameshift_variant,Pathogenic,PASS,P/LP in the input; gene reported for all P/LP variants
P/LP reportable,MYH7,HCM,14,23400200,.,G,A,heterozygous,missense_variant,Likely_pathogenic,PASS,P/LP in the input; gene reported for all P/LP variants
P/LP reportable,TTN,DCM,2,178500400,.,G,A,heterozygous,stop_gained,Pathogenic,PASS,P/LP truncating TTN variant; confirm the exon is used in cardiac TTN isoforms
Needs review,LMNA,DCM,1,156100500,.,C,T,heterozygous,missense_variant,Pathogenic,PASS,LMNA: report only with case-level evidence of cardiac disease (ACMG SF v3.3); check the variant's ClinVar evidence
Needs review,PKP2,ARVC,12,32800600,.,C,T,heterozygous,splice_donor_variant,,PASS,predicted truncating but no P/LP classification in the input
Needs review,TNNT2,DCM;HCM,1,201300800,.,G,A,homozygous,missense_variant,Conflicting_classifications_of_pathogenicity,PASS,conflicting classifications in the input
Not reportable,DSP,ARVC;DCM,6,7500700,.,A,G,heterozygous,missense_variant,Uncertain_significance,PASS,VUS in the input
Not reportable,TTN,DCM,2,178500300,.,C,T,heterozygous,missense_variant,Likely_pathogenic,PASS,ACMG SF v3.3 reports only truncating TTN variants
"""})
