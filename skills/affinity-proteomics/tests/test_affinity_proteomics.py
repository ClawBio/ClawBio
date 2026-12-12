"""Tests for affinity-proteomics skill.

Validates Olink NPX parsing, SomaLogic ADAT parsing, differential abundance
testing, and end-to-end demo mode for both platforms.
"""

from __future__ import annotations

from clawbio.common import demo_runner

import importlib.util
import json
import sys
from pathlib import Path

import pandas as pd
import pytest
from inline_snapshot import snapshot
from hypothesis import assume, given, settings, strategies as st

SKILL_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SKILL_DIR))

from affinity_proteomics import (
    ACTION_REQUEST_SCHEMA,
    WORKFLOW_STATE_SCHEMA,
    DiffAbundanceResult,
    ProteomicsData,
    differential_abundance,
    generate_report,
    handle_action_request,
    parse_olink_npx,
    run_pipeline,
)

needs_statsmodels = pytest.mark.skipif(importlib.util.find_spec("statsmodels") is None, reason="needs statsmodels (uv sync --extra affinity-proteomics)")

HAS_SOMADATA = True
try:
    import somadata
    SOMA_EXAMPLE = Path(somadata.__file__).parent / "data" / "example_data.adat"
    if not SOMA_EXAMPLE.exists():
        HAS_SOMADATA = False
except ImportError:
    HAS_SOMADATA = False


UNIPROT_PRIMARY_GENE = {
    "P00738": "HP",
    "P01023": "A2M",
    "P01024": "C3",
    "P01137": "TGFB1",
    "P01189": "POMC",
    "P01258": "CALCA",
    "P01308": "INS",
    "P01374": "LTA",
    "P01375": "TNF",
    "P01579": "IFNG",
    "P01583": "IL1A",
    "P01584": "IL1B",
    "P02647": "APOA1",
    "P02649": "APOE",
    "P02741": "CRP",
    "P02768": "ALB",
    "P02778": "CXCL10",
    "P02787": "TF",
    "P04114": "APOB",
    "P04217": "A1BG",
    "P05112": "IL4",
    "P05155": "SERPING1",
    "P05231": "IL6",
    "P06858": "LPL",
    "P09038": "FGF2",
    "P09341": "CXCL1",
    "P10145": "CXCL8",
    "P10147": "CCL3",
    "P10909": "CLU",
    "P13236": "CCL4",
    "P13501": "CCL5",
    "P15692": "VEGFA",
    "P18510": "IL1RN",
    "P22301": "IL10",
    "P29459": "IL12A",
    "P60568": "IL2",
    "P78556": "CCL20",
    "Q01638": "IL1RL1",
    "Q07325": "CXCL9",
    "Q16552": "IL17A",
}


# ---------------------------------------------------------------------------
# Unit tests — Olink parser
# ---------------------------------------------------------------------------
class TestOlinkParser:
    @pytest.fixture
    def demo_npx(self):
        return SKILL_DIR / "example_data" / "olink_demo_npx.csv"

    @pytest.fixture
    def demo_meta(self):
        return SKILL_DIR / "example_data" / "olink_demo_meta.csv"

    def test_parse_npx_returns_proteomics_data(self, demo_npx, demo_meta):
        data = parse_olink_npx(demo_npx, demo_meta)
        assert isinstance(data, ProteomicsData)
        assert data.platform == "olink"

    def test_parse_npx_sample_count(self, demo_npx, demo_meta):
        data = parse_olink_npx(demo_npx, demo_meta)
        assert data.expression.shape[0] == 78  # 80 - 2 QC warned

    def test_parse_npx_protein_count(self, demo_npx, demo_meta):
        data = parse_olink_npx(demo_npx, demo_meta)
        assert data.expression.shape[1] == 40

    def test_qc_summary_present(self, demo_npx, demo_meta):
        data = parse_olink_npx(demo_npx, demo_meta)
        assert "total_samples" in data.qc_summary
        assert data.qc_summary["qc_warned_samples"] == 2

    def test_sample_info_has_group(self, demo_npx, demo_meta):
        data = parse_olink_npx(demo_npx, demo_meta)
        assert "Group" in data.sample_info.columns

    def test_protein_info_has_gene(self, demo_npx, demo_meta):
        data = parse_olink_npx(demo_npx, demo_meta)
        assert "gene_symbol" in data.protein_info.columns

    def test_sampleqc_column_is_read_as_qc_warning(self, demo_npx, demo_meta, tmp_path):
        """OlinkAnalyze documents the sample QC column as "QC_Warning or SampleQC"
        (OlinkAnalyze-Vignette.Rmd L160, Olink-Proteomics/OlinkRPackage@7385f47), so
        renaming it must not change which samples are flagged (#1041)."""
        npx = tmp_path / "npx_sampleqc.csv"
        lines = demo_npx.read_text().splitlines(keepends=True)
        npx.write_text(lines[0].replace("QC_Warning", "SampleQC") + "".join(lines[1:]))

        data = parse_olink_npx(npx, demo_meta)

        assert data.expression.shape[0] == 78
        assert data.qc_summary["qc_warned_samples"] == 2
        assert data.qc_summary["sample_qc_column"] == "SampleQC"

    def test_file_without_sample_qc_column_keeps_every_sample(self, demo_npx, demo_meta, tmp_path):
        npx = tmp_path / "npx_noqc.csv"
        pd.read_csv(demo_npx).drop(columns="QC_Warning").to_csv(npx, index=False)

        data = parse_olink_npx(npx, demo_meta)

        assert data.expression.shape[0] == 80
        assert data.qc_summary["qc_warned_samples"] == 0
        assert data.qc_summary["sample_qc_column"] is None

    def test_demo_uniprot_accessions_match_their_genes(self, demo_npx):
        """Each demo assay's UniProt accession is the human reviewed entry for its gene,
        and no two assays share one (#1067). Gene names are UniProt's primary names from
        https://rest.uniprot.org/uniprotkb/accessions?accessions=<these 40>&fields=accession,gene_primary
        (queried 2026-12-05; all 40 reviewed, Homo sapiens)."""
        assays = pd.read_csv(demo_npx)[["OlinkID", "UniProt", "Assay"]].drop_duplicates()

        assert assays["OlinkID"].is_unique
        assert assays["UniProt"].is_unique
        assert dict(zip(assays["UniProt"], assays["Assay"])) == UNIPROT_PRIMARY_GENE


@settings(deadline=None)
@given(flags=st.lists(st.sampled_from(["PASS", "WARN"]), min_size=1, max_size=6))
def test_sample_qc_column_name_does_not_change_flagged_samples(tmp_path_factory, flags):
    """The same flags give the same samples whether the column is QC_Warning or SampleQC."""
    assume("PASS" in flags)  # an all-WARN file leaves no samples, a separate crash
    kept = {}
    for column in ("QC_Warning", "SampleQC"):
        path = tmp_path_factory.mktemp("npx") / "npx.csv"
        pd.DataFrame({
            "SampleID": [f"S{i}" for i in range(len(flags))],
            "OlinkID": "OID1",
            "Assay": "IL6",
            column: flags,
            "NPX": 1.0,
        }).to_csv(path, index=False)
        data = parse_olink_npx(path)
        kept[column] = (list(data.expression.index), data.qc_summary["qc_warned_samples"])

    assert kept["QC_Warning"] == kept["SampleQC"]
    assert kept["QC_Warning"][1] == flags.count("WARN")


# Header and first rows of a real Olink Explore export, which separates fields
# with ";". Source: Dube et al., "Raw Olink data", figshare,
# doi:10.6084/m9.figshare.22811915.v1 (CC BY 4.0), file 20212016_Dube_NPX_2021-11-30.csv,
# downloaded 2026-12-02.
OLINK_EXPLORE_SEMICOLON = """\
SampleID;Index;OlinkID;UniProt;Assay;MissingFreq;Panel;Panel_Lot_Nr;PlateID;QC_Warning;LOD;NPX;Normalization;Assay_Warning
SSNA-001B-PR1;1;OID20838;Q9UJY5;GGA1;0.6250;Neurology;B04414;20212016_SS210415;PASS;0.2178;-0.1219;Plate control;PASS
SSNA-015-PT1;2;OID20838;Q9UJY5;GGA1;0.6250;Neurology;B04414;20212016_SS210415;PASS;0.2178;-0.0869;Plate control;PASS
"""


def test_parse_npx_reads_semicolon_separated_olink_export(tmp_path):
    npx = tmp_path / "explore.csv"
    npx.write_text(OLINK_EXPLORE_SEMICOLON)

    data = parse_olink_npx(npx)

    assert data.expression.loc["SSNA-001B-PR1", "OID20838"] == -0.1219
    assert data.expression.loc["SSNA-015-PT1", "OID20838"] == -0.0869
    assert data.protein_info.loc["OID20838", "gene_symbol"] == "GGA1"


@settings(deadline=None)
@given(
    sep=st.sampled_from([",", ";"]),
    npx=st.lists(st.floats(-5, 15, allow_nan=False).map(lambda v: round(v, 4)), min_size=1, max_size=5),
)
def test_parse_npx_values_do_not_depend_on_separator(tmp_path_factory, sep, npx):
    """Every NPX value written with either Olink separator reads back unchanged."""
    path = tmp_path_factory.mktemp("npx") / "npx.csv"
    rows = [sep.join(["SampleID", "OlinkID", "Assay", "NPX"])]
    rows += [sep.join([f"S{i}", "OID1", "IL6", str(v)]) for i, v in enumerate(npx)]
    path.write_text("\n".join(rows) + "\n")

    data = parse_olink_npx(path)

    assert data.expression["OID1"].tolist() == npx


# ---------------------------------------------------------------------------
# Unit tests — SomaLogic parser
# ---------------------------------------------------------------------------
@pytest.mark.skipif(not HAS_SOMADATA, reason="somadata not installed")
class TestSomaLogicParser:
    def test_parse_adat_returns_proteomics_data(self):
        from affinity_proteomics import parse_somascan_adat
        data = parse_somascan_adat(SOMA_EXAMPLE, group_col="Sex")
        assert isinstance(data, ProteomicsData)
        assert data.platform == "somascan"

    def test_parse_adat_filters_non_samples(self):
        from affinity_proteomics import parse_somascan_adat
        data = parse_somascan_adat(SOMA_EXAMPLE, group_col="Sex")
        assert data.expression.shape[0] < 192  # some are calibrator/QC/buffer

    def test_parse_adat_log10_transform(self):
        from affinity_proteomics import parse_somascan_adat
        import numpy as np
        data = parse_somascan_adat(SOMA_EXAMPLE, group_col="Sex")
        # log10(RFU) values should typically be in range 1-5
        median_val = np.nanmedian(data.expression.values)
        assert 1.0 < median_val < 6.0

    def test_parse_adat_qc_summary(self):
        from affinity_proteomics import parse_somascan_adat
        data = parse_somascan_adat(SOMA_EXAMPLE, group_col="Sex")
        assert "transformation" in data.qc_summary
        assert data.qc_summary["transformation"] == "log10(RFU)"


# ---------------------------------------------------------------------------
# Unit tests — differential abundance
# ---------------------------------------------------------------------------
@needs_statsmodels
class TestDifferentialAbundance:
    @pytest.fixture
    def olink_data(self):
        return parse_olink_npx(
            SKILL_DIR / "example_data" / "olink_demo_npx.csv",
            SKILL_DIR / "example_data" / "olink_demo_meta.csv",
        )

    def test_returns_results(self, olink_data):
        results = differential_abundance(olink_data, "Group", ("Case", "Control"))
        assert len(results) > 0
        assert all(isinstance(r, DiffAbundanceResult) for r in results)

    def test_sorted_by_pvalue(self, olink_data):
        results = differential_abundance(olink_data, "Group", ("Case", "Control"))
        pvals = [r.pvalue for r in results]
        assert pvals == sorted(pvals)

    def test_detects_known_de_proteins(self, olink_data):
        results = differential_abundance(olink_data, "Group", ("Case", "Control"))
        sig_ids = {r.protein_id for r in results if r.significant}
        known_de = {"OID00001", "OID00003", "OID00013", "OID00033", "OID00019"}
        recovered = sig_ids & known_de
        assert len(recovered) >= 4, f"Only recovered {recovered} of {known_de}"

    def test_de_direction_is_positive(self, olink_data):
        results = differential_abundance(olink_data, "Group", ("Case", "Control"))
        known_de = {"OID00001", "OID00003", "OID00013", "OID00033", "OID00019"}
        for r in results:
            if r.protein_id in known_de and r.significant:
                assert r.log2fc > 0, f"{r.protein_id} should be up in Case"

    def test_invalid_group_col_raises(self, olink_data):
        with pytest.raises(ValueError, match="not found"):
            differential_abundance(olink_data, "NonExistent", ("A", "B"))


# ---------------------------------------------------------------------------
# Integration tests — Olink demo
# ---------------------------------------------------------------------------
@needs_statsmodels
class TestOlinkDemo:
    def test_olink_demo_end_to_end(self, tmp_path):
        summary = run_pipeline(
            platform="olink",
            input_path=SKILL_DIR / "example_data" / "olink_demo_npx.csv",
            meta_path=SKILL_DIR / "example_data" / "olink_demo_meta.csv",
            group_col="Group", contrast=("Case", "Control"),
            output_dir=tmp_path, demo=True,
        )
        assert summary["samples"] == 78
        assert summary["proteins"] == 40
        assert summary["significant"] >= 4

        assert (tmp_path / "report.md").exists()
        assert (tmp_path / "result.json").exists()
        assert (tmp_path / "tables" / "diff_abundance.tsv").exists()
        assert (tmp_path / "figures" / "volcano.png").exists()
        assert (tmp_path / "figures" / "heatmap.png").exists()
        assert (tmp_path / "figures" / "pca.png").exists()

    def test_olink_report_content(self, tmp_path):
        run_pipeline(
            platform="olink", input_path=SKILL_DIR / "example_data" / "olink_demo_npx.csv",
            meta_path=SKILL_DIR / "example_data" / "olink_demo_meta.csv",
            group_col="Group", contrast=("Case", "Control"),
            output_dir=tmp_path, demo=True,
        )
        report = (tmp_path / "report.md").read_text()
        assert "OLINK" in report
        assert "ClawBio is a research" in report

        result = json.loads((tmp_path / "result.json").read_text())
        assert result["platform"] == "olink"
        assert result["total_proteins_tested"] == 40
        assert result["chat_summary_lines"][0].startswith("Affinity proteomics demo complete")
        assert result["workflow_state"]["state_schema"] == WORKFLOW_STATE_SCHEMA
        assert result["workflow_state"]["state_id"].startswith("sha256:")
        assert result["workflow_state"]["lifecycle"] == "ready"
        assert result["workflow_state"]["state_label"] == "differential-abundance-ready"
        assert {action["action_id"] for action in result["suggested_actions"]} == {
            "show-top-proteins",
            "show-volcano-summary",
        }
        assert all(action["request"]["schema"] == ACTION_REQUEST_SCHEMA for action in result["suggested_actions"])
        assert all(action["request"]["state_schema"] == WORKFLOW_STATE_SCHEMA for action in result["suggested_actions"])
        assert all(action["request"]["state_id"] == result["workflow_state"]["state_id"] for action in result["suggested_actions"])
        top_action = next(action for action in result["suggested_actions"] if action["action_id"] == "show-top-proteins")
        assert top_action["request"]["action"] == "top-proteins"
        assert top_action["request"]["n"] == 5
        assert top_action["estimate"] == "~5s"
        assert len(top_action["request"]["proteins"]) == 10
        assert {"path": "report.md", "label": "Markdown report"} in result["preferred_artifacts"]

    def test_action_request_renders_report_section(self, tmp_path):
        source_dir = tmp_path / "source"
        run_pipeline(
            platform="olink", input_path=SKILL_DIR / "example_data" / "olink_demo_npx.csv",
            meta_path=SKILL_DIR / "example_data" / "olink_demo_meta.csv",
            group_col="Group", contrast=("Case", "Control"),
            output_dir=source_dir, demo=True,
        )
        source_result = json.loads((source_dir / "result.json").read_text())
        action = next(
            action for action in source_result["suggested_actions"]
            if action["action_id"] == "show-top-proteins"
        )

        output_dir = tmp_path / "followup"
        result = handle_action_request(action["request"], output_dir)

        assert (output_dir / "report.md").exists()
        assert (output_dir / "result.json").exists()
        assert result["schema"] == "affinity_proteomics.action_result.v1"
        assert result["action"] == "top-proteins"
        assert result["workflow_state"]["lifecycle"] == "ready"
        assert result["workflow_state"]["state_id"] == source_result["workflow_state"]["state_id"]
        assert "## Top Proteins" in result["report_md"]
        assert any("Showing top 5 proteins" in line for line in result["chat_summary_lines"])

    def test_action_request_rejects_mismatched_state(self, tmp_path):
        source_dir = tmp_path / "source"
        run_pipeline(
            platform="olink", input_path=SKILL_DIR / "example_data" / "olink_demo_npx.csv",
            meta_path=SKILL_DIR / "example_data" / "olink_demo_meta.csv",
            group_col="Group", contrast=("Case", "Control"),
            output_dir=source_dir, demo=True,
        )
        source_result = json.loads((source_dir / "result.json").read_text())
        action = next(
            action for action in source_result["suggested_actions"]
            if action["action_id"] == "show-top-proteins"
        )
        stale_request = {**action["request"], "state_id": "sha256:stale"}

        output_dir = tmp_path / "stale"
        result = handle_action_request(stale_request, output_dir)

        assert result["schema"] == "affinity_proteomics.action_result.v1"
        assert result["action"] == "top-proteins"
        assert result["workflow_state"]["lifecycle"] == "expired"
        assert result["workflow_state"]["state_label"] == "stale-action-request"
        assert result["contract_alerts"][0]["kind"] == "skill.state_mismatch"
        assert result["contract_alerts"][0]["blocking"] is True
        assert any("stale or mismatched" in line for line in result["chat_summary_lines"])

    def test_action_request_flags_schema_version_drift(self, tmp_path):
        source_dir = tmp_path / "source"
        run_pipeline(
            platform="olink", input_path=SKILL_DIR / "example_data" / "olink_demo_npx.csv",
            meta_path=SKILL_DIR / "example_data" / "olink_demo_meta.csv",
            group_col="Group", contrast=("Case", "Control"),
            output_dir=source_dir, demo=True,
        )
        source_result = json.loads((source_dir / "result.json").read_text())
        action = next(
            action for action in source_result["suggested_actions"]
            if action["action_id"] == "show-top-proteins"
        )
        stale_request = {**action["request"], "state_schema": "affinity_proteomics.workflow_state.v0"}

        output_dir = tmp_path / "schema-drift"
        result = handle_action_request(stale_request, output_dir)

        assert result["workflow_state"]["lifecycle"] == "expired"
        assert result["contract_alerts"][0]["kind"] == "skill.version_drift"
        assert result["contract_alerts"][0]["blocking"] is True


# ---------------------------------------------------------------------------
# Integration tests — SomaLogic demo
# ---------------------------------------------------------------------------
@pytest.mark.skipif(not HAS_SOMADATA, reason="somadata not installed")
class TestSomaLogicDemo:
    def test_somascan_demo_end_to_end(self, tmp_path):
        summary = run_pipeline(
            platform="somascan",
            input_path=SOMA_EXAMPLE,
            meta_path=None,
            group_col="Sex", contrast=("F", "M"),
            output_dir=tmp_path, demo=True,
        )
        assert summary["samples"] > 100
        assert summary["proteins"] > 4000
        assert summary["significant"] > 0

        assert (tmp_path / "report.md").exists()
        assert (tmp_path / "figures" / "volcano.png").exists()

    def test_somascan_detects_sex_diff_proteins(self, tmp_path):
        summary = run_pipeline(
            platform="somascan", input_path=SOMA_EXAMPLE, meta_path=None,
            group_col="Sex", contrast=("F", "M"),
            output_dir=tmp_path, demo=True,
        )
        result = json.loads((tmp_path / "result.json").read_text())
        top_genes = [h["gene"] for h in result["top_10"]]
        assert "KLK3" in top_genes, f"Expected KLK3 (PSA) in top hits, got: {top_genes}"


# ---------------------------------------------------------------------------
# Reproducibility bundle
# ---------------------------------------------------------------------------
@needs_statsmodels
def test_demo_writes_verifiable_reproducibility_bundle(tmp_path, monkeypatch):
    import hashlib

    import affinity_proteomics

    out = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["affinity_proteomics.py", "--demo", "--output", str(out)])
    affinity_proteomics.main()

    repro = out / "reproducibility"
    for name in ("commands.sh", "environment.yml", "checksums.sha256"):
        assert (repro / name).exists(), name

    commands = (repro / "commands.sh").read_text()
    assert "python skills/affinity-proteomics/affinity_proteomics.py" in commands
    assert "--demo" in commands
    assert str(affinity_proteomics.SCRIPT_DIR) not in commands

    lines = (repro / "checksums.sha256").read_text().splitlines()
    labels = [line.split("  ", 1)[1] for line in lines]
    assert {"report.md", "result.json", "reproducibility/environment.yml"} <= set(labels)
    for line in lines:
        digest, label = line.split("  ", 1)
        target = out / label
        assert target.is_file(), label
        assert hashlib.sha256(target.read_bytes()).hexdigest() == digest, label


def test_demo_outputs_do_not_record_the_checkout_path(tmp_path):
    """Reports are shared; an absolute path leaks the user's name and folder layout."""
    outputs = demo_runner.demo_outputs("affinity-proteomics", tmp_path)
    leaks = [name for name, text in outputs.items() if str(demo_runner.PROJECT_ROOT) in text]
    assert leaks == []


@needs_statsmodels
@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("affinity-proteomics", tmp_path) == snapshot({'report.md': """\
# Affinity Proteomics Report

**Generated**: <TIMESTAMP> UTC
**Platform**: OLINK
**Input**: olink_demo_npx.csv
**Contrast**: Case vs Control (column: Group)
**Mode**: Demo

## QC Summary

- total_samples: 80
- sample_qc_column: QC_Warning
- qc_warned_samples: 2
- samples_after_qc: 78
- total_proteins: 40

## Differential Abundance Summary

- Total proteins tested: 40
- Significant (FDR <= 0.05 and |log2FC| >= 0.25): 6
- Up in Case: 6
- Up in Control: 0

## Top Significant Proteins

| Protein | Gene | log2FC | P-value | Adj P |
|---------|------|--------|---------|-------|
| OID00013 | IL1B | 2.608 | 5.75e-12 | 2.30e-10 |
| OID00019 | CXCL10 | 2.217 | 1.83e-10 | 3.67e-09 |
| OID00033 | CRP | 1.639 | 6.28e-07 | 7.72e-06 |
| OID00001 | IL6 | 1.833 | 7.72e-07 | 7.72e-06 |
| OID00003 | CXCL8 | 1.615 | 7.55e-05 | 6.04e-04 |
| OID00014 | IL1RN | 1.169 | 4.53e-04 | 3.02e-03 |

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "tool": "ClawBio Affinity Proteomics",
  "version": "0.1.0",
  "platform": "olink",
  "timestamp": "<TIMESTAMP> UTC",
  "mode": "demo",
  "contrast": [
    "Case",
    "Control"
  ],
  "qc_summary": {
    "total_samples": 80,
    "sample_qc_column": "QC_Warning",
    "qc_warned_samples": 2,
    "samples_after_qc": 78,
    "total_proteins": 40
  },
  "total_proteins_tested": 40,
  "significant_proteins": 6,
  "top_10": [
    {
      "protein_id": "OID00013",
      "gene": "IL1B",
      "log2fc": 2.6077,
      "padj": "2.30e-10"
    },
    {
      "protein_id": "OID00019",
      "gene": "CXCL10",
      "log2fc": 2.2167,
      "padj": "3.67e-09"
    },
    {
      "protein_id": "OID00033",
      "gene": "CRP",
      "log2fc": 1.6386,
      "padj": "7.72e-06"
    },
    {
      "protein_id": "OID00001",
      "gene": "IL6",
      "log2fc": 1.8331,
      "padj": "7.72e-06"
    },
    {
      "protein_id": "OID00003",
      "gene": "CXCL8",
      "log2fc": 1.6149,
      "padj": "6.04e-04"
    },
    {
      "protein_id": "OID00014",
      "gene": "IL1RN",
      "log2fc": 1.1685,
      "padj": "3.02e-03"
    },
    {
      "protein_id": "OID00007",
      "gene": "IL4",
      "log2fc": -0.6443,
      "padj": "1.66e-01"
    },
    {
      "protein_id": "OID00015",
      "gene": "CCL3",
      "log2fc": -0.598,
      "padj": "1.80e-01"
    },
    {
      "protein_id": "OID00005",
      "gene": "IFNG",
      "log2fc": 0.5677,
      "padj": "4.54e-01"
    },
    {
      "protein_id": "OID00016",
      "gene": "CCL4",
      "log2fc": 0.5623,
      "padj": "4.54e-01"
    }
  ],
  "chat_summary_lines": [
    "Affinity proteomics demo complete: 78 samples, 40 proteins, 6 significant proteins.",
    "Choose a small report card below for a read-only follow-up."
  ],
  "preferred_artifacts": [
    {
      "path": "report.md",
      "label": "Markdown report"
    },
    {
      "path": "tables/diff_abundance.tsv",
      "label": "Differential abundance table"
    },
    {
      "path": "figures/volcano.png",
      "label": "Volcano plot"
    },
    {
      "path": "figures/heatmap.png",
      "label": "Heatmap"
    },
    {
      "path": "figures/pca.png",
      "label": "PCA plot"
    }
  ],
  "workflow_state": {
    "state_schema": "affinity_proteomics.workflow_state.v1",
    "state_id": "sha256:978c486d343d94d97b8772d2d628e8953fed4917c982b3f5484d92fa7ee1a680",
    "lifecycle": "ready",
    "state_label": "differential-abundance-ready",
    "description": "OLINK differential abundance results for Case vs Control are available."
  },
  "suggested_actions": [
    {
      "action_id": "show-top-proteins",
      "label": "Top Proteins",
      "description": "Render the top-ranked proteins as a compact table.",
      "estimate": "~5s",
      "kind": "navigation",
      "request": {
        "schema": "affinity_proteomics.action_request.v1",
        "action": "top-proteins",
        "state_schema": "affinity_proteomics.workflow_state.v1",
        "state_id": "sha256:978c486d343d94d97b8772d2d628e8953fed4917c982b3f5484d92fa7ee1a680",
        "n": 5,
        "platform": "olink",
        "contrast": [
          "Case",
          "Control"
        ],
        "total_proteins_tested": 40,
        "significant_proteins": 6,
        "up_in_group1": 6,
        "up_in_group2": 0,
        "proteins": [
          {
            "protein_id": "OID00013",
            "gene": "IL1B",
            "log2fc": 2.6077,
            "padj": "2.30e-10"
          },
          {
            "protein_id": "OID00019",
            "gene": "CXCL10",
            "log2fc": 2.2167,
            "padj": "3.67e-09"
          },
          {
            "protein_id": "OID00033",
            "gene": "CRP",
            "log2fc": 1.6386,
            "padj": "7.72e-06"
          },
          {
            "protein_id": "OID00001",
            "gene": "IL6",
            "log2fc": 1.8331,
            "padj": "7.72e-06"
          },
          {
            "protein_id": "OID00003",
            "gene": "CXCL8",
            "log2fc": 1.6149,
            "padj": "6.04e-04"
          },
          {
            "protein_id": "OID00014",
            "gene": "IL1RN",
            "log2fc": 1.1685,
            "padj": "3.02e-03"
          },
          {
            "protein_id": "OID00007",
            "gene": "IL4",
            "log2fc": -0.6443,
            "padj": "1.66e-01"
          },
          {
            "protein_id": "OID00015",
            "gene": "CCL3",
            "log2fc": -0.598,
            "padj": "1.80e-01"
          },
          {
            "protein_id": "OID00005",
            "gene": "IFNG",
            "log2fc": 0.5677,
            "padj": "4.54e-01"
          },
          {
            "protein_id": "OID00016",
            "gene": "CCL4",
            "log2fc": 0.5623,
            "padj": "4.54e-01"
          }
        ]
      },
      "requires_confirmation": false,
      "expected_artifacts": [
        "report.md"
      ],
      "timeout_secs": 30
    },
    {
      "action_id": "show-volcano-summary",
      "label": "Volcano Summary",
      "description": "Summarise the differential abundance direction counts.",
      "estimate": "~5s",
      "kind": "navigation",
      "request": {
        "schema": "affinity_proteomics.action_request.v1",
        "action": "volcano-summary",
        "state_schema": "affinity_proteomics.workflow_state.v1",
        "state_id": "sha256:978c486d343d94d97b8772d2d628e8953fed4917c982b3f5484d92fa7ee1a680",
        "platform": "olink",
        "contrast": [
          "Case",
          "Control"
        ],
        "total_proteins_tested": 40,
        "significant_proteins": 6,
        "up_in_group1": 6,
        "up_in_group2": 0,
        "proteins": [
          {
            "protein_id": "OID00013",
            "gene": "IL1B",
            "log2fc": 2.6077,
            "padj": "2.30e-10"
          },
          {
            "protein_id": "OID00019",
            "gene": "CXCL10",
            "log2fc": 2.2167,
            "padj": "3.67e-09"
          },
          {
            "protein_id": "OID00033",
            "gene": "CRP",
            "log2fc": 1.6386,
            "padj": "7.72e-06"
          },
          {
            "protein_id": "OID00001",
            "gene": "IL6",
            "log2fc": 1.8331,
            "padj": "7.72e-06"
          },
          {
            "protein_id": "OID00003",
            "gene": "CXCL8",
            "log2fc": 1.6149,
            "padj": "6.04e-04"
          },
          {
            "protein_id": "OID00014",
            "gene": "IL1RN",
            "log2fc": 1.1685,
            "padj": "3.02e-03"
          },
          {
            "protein_id": "OID00007",
            "gene": "IL4",
            "log2fc": -0.6443,
            "padj": "1.66e-01"
          },
          {
            "protein_id": "OID00015",
            "gene": "CCL3",
            "log2fc": -0.598,
            "padj": "1.80e-01"
          },
          {
            "protein_id": "OID00005",
            "gene": "IFNG",
            "log2fc": 0.5677,
            "padj": "4.54e-01"
          },
          {
            "protein_id": "OID00016",
            "gene": "CCL4",
            "log2fc": 0.5623,
            "padj": "4.54e-01"
          }
        ]
      },
      "requires_confirmation": false,
      "expected_artifacts": [
        "report.md"
      ],
      "timeout_secs": 30
    }
  ],
  "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
}\
""", 'tables/diff_abundance.tsv': """\
protein_id	gene_symbol	uniprot	mean_group1	mean_group2	log2FC	pvalue	padj	significant
OID00013	IL1B	P01584	7.0827	4.4751	2.6077	5.75e-12	2.30e-10	True
OID00019	CXCL10	P02778	6.9785	4.7618	2.2167	1.83e-10	3.67e-09	True
OID00033	CRP	P02741	6.5614	4.9228	1.6386	6.28e-07	7.72e-06	True
OID00001	IL6	P05231	6.5153	4.6822	1.8331	7.72e-07	7.72e-06	True
OID00003	CXCL8	P10145	6.8667	5.2518	1.6149	7.55e-05	6.04e-04	True
OID00014	IL1RN	P18510	5.6714	4.5029	1.1685	4.53e-04	3.02e-03	True
OID00007	IL4	P05112	4.7138	5.3582	-0.6443	2.90e-02	1.66e-01	False
OID00015	CCL3	P10147	4.7762	5.3742	-0.5980	3.61e-02	1.80e-01	False
OID00005	IFNG	P01579	5.4781	4.9105	0.5677	1.13e-01	4.54e-01	False
OID00016	CCL4	P13236	5.2635	4.7012	0.5623	1.13e-01	4.54e-01	False
OID00032	SERPING1	P05155	5.2803	4.8361	0.4442	1.68e-01	6.11e-01	False
OID00011	IL17A	Q16552	4.9448	5.3858	-0.4410	2.20e-01	7.09e-01	False
OID00020	CXCL9	Q07325	4.8305	5.2592	-0.4286	2.31e-01	7.09e-01	False
OID00027	CALCA	P01258	5.1265	4.7376	0.3889	2.50e-01	7.14e-01	False
OID00009	LTA	P01374	5.1652	4.8241	0.3411	2.75e-01	7.16e-01	False
OID00025	POMC	P01189	5.3459	4.9760	0.3698	2.86e-01	7.16e-01	False
OID00029	APOB	P04114	5.1213	4.7412	0.3801	3.08e-01	7.25e-01	False
OID00010	IL12A	P29459	4.9743	4.7163	0.2580	3.84e-01	8.53e-01	False
OID00023	FGF2	P09038	5.4141	5.1547	0.2594	4.83e-01	9.30e-01	False
OID00028	LPL	P06858	5.2523	5.0332	0.2191	5.00e-01	9.30e-01	False
OID00040	C3	P01024	4.9403	5.1090	-0.1687	5.79e-01	9.30e-01	False
OID00004	IL10	P22301	5.1469	4.9806	0.1663	6.12e-01	9.30e-01	False
OID00036	ALB	P02768	4.6043	4.7522	-0.1479	6.25e-01	9.30e-01	False
OID00024	VEGFA	P15692	4.9851	5.1290	-0.1439	6.57e-01	9.30e-01	False
OID00037	A1BG	P04217	4.7807	4.9475	-0.1668	6.60e-01	9.30e-01	False
OID00017	CCL5	P13501	4.9676	5.1137	-0.1461	6.87e-01	9.30e-01	False
OID00039	CLU	P10909	5.2244	5.3681	-0.1436	6.88e-01	9.30e-01	False
OID00012	IL1A	P01583	4.9154	5.0351	-0.1196	7.00e-01	9.30e-01	False
OID00021	CXCL1	P09341	5.0188	4.8934	0.1254	7.20e-01	9.30e-01	False
OID00035	HP	P00738	4.9058	4.8039	0.1019	7.31e-01	9.30e-01	False
OID00018	CCL20	P78556	4.8874	4.7785	0.1089	7.39e-01	9.30e-01	False
OID00030	APOA1	P02647	4.9393	4.8320	0.1073	7.65e-01	9.30e-01	False
OID00026	INS	P01308	4.8283	4.9363	-0.1080	7.68e-01	9.30e-01	False
OID00006	IL1RL1	Q01638	4.8586	4.7790	0.0796	7.99e-01	9.34e-01	False
OID00022	TGFB1	P01137	4.7828	4.8614	-0.0787	8.43e-01	9.34e-01	False
OID00002	TNF	P01375	5.0204	5.0781	-0.0577	8.67e-01	9.34e-01	False
OID00031	APOE	P02649	5.0178	4.9683	0.0495	8.82e-01	9.34e-01	False
OID00008	IL2	P60568	4.9953	5.0492	-0.0539	8.91e-01	9.34e-01	False
OID00034	TF	P02787	4.8237	4.7840	0.0397	9.10e-01	9.34e-01	False
OID00038	A2M	P01023	4.8621	4.8545	0.0075	9.82e-01	9.82e-01	False
"""})
