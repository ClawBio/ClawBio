"""Tests for xena-tcga-gene-query skill (red/green TDD)."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

from inline_snapshot import snapshot
from clawbio.common import demo_runner

SKILL_DIR = Path(__file__).resolve().parent.parent
SCRIPT = SKILL_DIR / "scripts" / "query_tcga_api.py"


def run_cli(args, expect_code=0):
    """Run the CLI and return (returncode, stdout, stderr)."""
    result = subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
    )
    if expect_code is not None:
        assert result.returncode == expect_code, (
            f"Expected exit {expect_code}, got {result.returncode}\n"
            f"stdout: {result.stdout}\nstderr: {result.stderr}"
        )
    return result


# ──────────────────────────────────────────────
# Demo mode
# ──────────────────────────────────────────────

def test_demo_runs_successfully(tmp_path):
    """--demo --output DIR produces report.md, result.json, and reproducibility/."""
    out = tmp_path / "demo_out"
    run_cli(["--demo", "--output", str(out)])
    assert (out / "report.md").exists(), "report.md not generated"
    assert (out / "result.json").exists(), "result.json not generated"
    repro = out / "reproducibility"
    assert repro.is_dir(), "reproducibility/ not created"
    assert (repro / "commands.sh").exists(), "commands.sh not generated"
    assert (repro / "run.json").exists(), "run.json not generated"


def test_demo_result_json_is_valid(tmp_path):
    """Demo result.json parses and has expected top-level keys."""
    out = tmp_path / "demo_out"
    run_cli(["--demo", "--output", str(out)])
    data = json.loads((out / "result.json").read_text())
    assert "diff_expr" in data
    assert "corr" in data
    assert "survival" in data


def test_demo_diff_expr_has_required_fields(tmp_path):
    """Demo diff-expr result contains gene, cancer, tumor/normal n, log2FC, p-value."""
    out = tmp_path / "demo_out"
    run_cli(["--demo", "--output", str(out)])
    data = json.loads((out / "result.json").read_text())
    de = data["diff_expr"]
    assert de["gene"] == "TP53"
    assert de["cancer"] == "LUAD"
    assert de["tumor"]["n"] > 0
    assert de["normal"]["n"] > 0
    assert "log2_fold_change" in de
    assert "p_value" in de


def test_demo_corr_has_required_fields(tmp_path):
    """Demo corr result contains both genes, cancer, n, spearman_r, p-value."""
    out = tmp_path / "demo_out"
    run_cli(["--demo", "--output", str(out)])
    data = json.loads((out / "result.json").read_text())
    cr = data["corr"]
    assert cr["gene1"] == "TP53"
    assert cr["gene2"] == "EGFR"
    assert cr["cancer"] == "LUAD"
    assert cr["n"] > 0
    assert "spearman_r" in cr
    assert "p_value" in cr


def test_demo_survival_has_all_endpoints(tmp_path):
    """Demo survival result covers OS, DSS, DFI, PFI."""
    out = tmp_path / "demo_out"
    run_cli(["--demo", "--output", str(out)])
    data = json.loads((out / "result.json").read_text())
    sv = data["survival"]
    assert sv["gene"] == "TP53"
    assert sv["cancer"] == "LUAD"
    for ep in ["OS", "DSS", "DFI", "PFI"]:
        assert ep in sv["survival"], f"Missing survival endpoint: {ep}"


def test_report_includes_clawbio_disclaimer(tmp_path):
    """report.md must reference the ClawBio research-tool disclaimer."""
    out = tmp_path / "demo_out"
    run_cli(["--demo", "--output", str(out)])
    md = (out / "report.md").read_text(encoding="utf-8")
    assert "ClawBio" in md
    assert "research" in md.lower() and "medical device" in md.lower()


def test_report_includes_interpretation_notes(tmp_path):
    """report.md includes interpretation guidance with sample sizes and caveats."""
    out = tmp_path / "demo_out"
    run_cli(["--demo", "--output", str(out)])
    md = (out / "report.md").read_text(encoding="utf-8")
    assert "Interpretation" in md
    assert "n =" in md or "n=" in md
    # Must warn about optimal cutoff being exploratory
    assert "exploratory" in md.lower() or "Exploratory" in md


def test_demo_prints_summary_to_stdout(tmp_path):
    """Demo mode prints a summary of all three queries to stdout."""
    out = tmp_path / "demo_out"
    result = run_cli(["--demo", "--output", str(out)])
    stdout = result.stdout
    assert "TP53" in stdout
    assert "LUAD" in stdout
    assert "EGFR" in stdout


def test_demo_output_dir_created_if_missing(tmp_path):
    """--demo creates the output directory if it doesn't exist."""
    out = tmp_path / "nested" / "demo_out"
    assert not out.exists()
    run_cli(["--demo", "--output", str(out)])
    assert out.is_dir()
    assert (out / "report.md").exists()


def test_reproducibility_run_json_is_valid(tmp_path):
    """reproducibility/run.json contains skill name and mode."""
    out = tmp_path / "demo_out"
    run_cli(["--demo", "--output", str(out)])
    run_json = json.loads((out / "reproducibility" / "run.json").read_text())
    assert run_json["skill"] == "xena-tcga-gene-query"
    assert run_json["mode"] == "demo"


# ──────────────────────────────────────────────
# JSON mode (live API is not required for these)
# ──────────────────────────────────────────────

def test_demo_with_json_flag(tmp_path):
    """--demo --json prints only raw JSON (no summary) to stdout."""
    out = tmp_path / "demo_out"
    result = run_cli(["--demo", "--json", "--output", str(out)])
    # Should still produce file outputs
    assert (out / "report.md").exists()


# ──────────────────────────────────────────────
# Error paths
# ──────────────────────────────────────────────

def test_no_task_and_no_demo_is_error():
    """Running without --demo and without a task should exit non-zero."""
    result = subprocess.run(
        [sys.executable, str(SCRIPT)],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0


def test_diff_expr_without_gene_fails():
    """diff-expr without --gene should fail."""
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "diff-expr", "--cancer", "LUAD"],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0


# ──────────────────────────────────────────────
# Output structure (matches SKILL.md contract)
# ──────────────────────────────────────────────

def test_output_structure_matches_contract(tmp_path):
    """Verify the output tree declared in SKILL.md is produced."""
    out = tmp_path / "demo_out"
    run_cli(["--demo", "--output", str(out)])

    expected = [
        out / "report.md",
        out / "result.json",
        out / "reproducibility" / "commands.sh",
        out / "reproducibility" / "run.json",
    ]
    for path in expected:
        assert path.exists(), f"Missing expected output: {path}"


# ──────────────────────────────────────────────
# Mocked HTTP tests (cover live _request() path)
# ──────────────────────────────────────────────

MOCK_DIFF_EXPR_RESPONSE = {
    "gene": "TP53",
    "gene_input": None,
    "cancer": "LUAD",
    "cancer_full_name": "Lung Adenocarcinoma",
    "expression_scale": "log2(TPM + 0.001)",
    "test": "Mann-Whitney U (two-sided)",
    "tumor": {"n": 515, "mean": 5.12, "median": 5.08, "std": 0.89},
    "normal": {"n": 59, "mean": 4.87, "median": 4.91, "std": 0.76},
    "log2_fold_change": 0.25,
    "p_value": 0.0034,
}

MOCK_CANCERS_RESPONSE = {
    "count": 2,
    "cancers": [
        {"cancer": "LUAD", "cancer_full_name": "Lung Adenocarcinoma", "tumor_n": 515, "normal_n": 59, "has_normal": True},
        {"cancer": "BRCA", "cancer_full_name": "Breast invasive carcinoma", "tumor_n": 1100, "normal_n": 113, "has_normal": True},
    ],
}

MOCK_SURVIVAL_RESPONSE = {
    "gene": "TP53",
    "cancer": "LUAD",
    "cancer_full_name": "Lung Adenocarcinoma",
    "survival": {
        "OS": {
            "n_total": 504, "n_events": 189,
            "median_cutoff": {"p_value": 0.042},
            "optimal_cutoff": {"p_value": 0.0081, "cutoff": 5.31},
            "optimal_cutoff_note": "Exploratory.",
        },
        "DSS": {
            "n_total": 494, "n_events": 142,
            "median_cutoff": {"p_value": 0.11},
            "optimal_cutoff": {"p_value": 0.021},
            "optimal_cutoff_note": "Exploratory.",
        },
        "DFI": {
            "n_total": 312, "n_events": 84,
            "median_cutoff": {"p_value": 0.67},
            "optimal_cutoff": {"p_value": 0.13},
            "optimal_cutoff_note": "Exploratory.",
        },
        "PFI": {
            "n_total": 504, "n_events": 218,
            "median_cutoff": {"p_value": 0.031},
            "optimal_cutoff": {"p_value": 0.0056},
            "optimal_cutoff_note": "Exploratory.",
        },
    },
}


class MockHTTPResponse:
    """Minimal mock for urllib response."""
    def __init__(self, data: dict):
        self._data = json.dumps(data).encode("utf-8")

    def read(self):
        return self._data

    def __enter__(self):
        return self

    def __exit__(self, *args):
        pass


def _mock_urlopen(req, timeout=None):
    """Replacement for urllib.request.urlopen that returns synthetic data."""
    url = req.full_url if hasattr(req, "full_url") else str(req.get_full_url()) if hasattr(req, "get_full_url") else ""
    if "/api/v1/cancers" in url:
        return MockHTTPResponse(MOCK_CANCERS_RESPONSE)
    if "/api/v1/diff-expr" in url:
        return MockHTTPResponse(MOCK_DIFF_EXPR_RESPONSE)
    if "/api/v1/survival" in url:
        return MockHTTPResponse(MOCK_SURVIVAL_RESPONSE)
    raise RuntimeError(f"Unexpected URL in mock: {url}")


def test_request_function_parses_response():
    """_request() called with a patched urlopen returns the expected dict."""
    from unittest.mock import patch

    sys.path.insert(0, str(SCRIPT.parent.parent / "scripts"))
    import query_tcga_api

    with patch.object(query_tcga_api.urllib.request, "urlopen", _mock_urlopen):
        result = query_tcga_api._request(
            "http://biotree.top:38123/ucscxena/",
            "/api/v1/diff-expr",
            {"gene": "TP53", "cancer": "LUAD"},
            None,
            30,
        )
    assert result["gene"] == "TP53"
    assert result["cancer"] == "LUAD"
    assert result["tumor"]["n"] == 515


def test_live_cli_with_output_writes_correct_mode(tmp_path):
    """Live mode with --output writes mode=live in reproducibility/run.json."""
    from unittest.mock import patch

    sys.path.insert(0, str(SCRIPT.parent.parent / "scripts"))
    import query_tcga_api

    out = tmp_path / "live_out"
    with patch.object(query_tcga_api.urllib.request, "urlopen", _mock_urlopen):
        exit_code = query_tcga_api.main(["--output", str(out), "diff-expr", "--gene", "TP53", "--cancer", "LUAD"])
    assert exit_code == 0
    assert (out / "report.md").exists(), "report.md not generated for live mode"
    assert (out / "result.json").exists(), "result.json not generated for live mode"

    run_json = json.loads((out / "reproducibility" / "run.json").read_text())
    assert run_json["mode"] == "live", f"Expected mode=live, got {run_json.get('mode')}"

    report_md = (out / "report.md").read_text(encoding="utf-8")
    assert "**Mode**: live" in report_md


def test_live_report_contains_provenance_note(tmp_path):
    """Live mode report.md includes the provenance disclosure."""
    from unittest.mock import patch

    sys.path.insert(0, str(SCRIPT.parent.parent / "scripts"))
    import query_tcga_api

    out = tmp_path / "live_out2"
    with patch.object(query_tcga_api.urllib.request, "urlopen", _mock_urlopen):
        query_tcga_api.main(["--output", str(out), "diff-expr", "--gene", "TP53", "--cancer", "LUAD"])

    report_md = (out / "report.md").read_text(encoding="utf-8")
    assert "author-hosted" in report_md
    assert "UCSCXenaToolsPy" in report_md


def test_live_cli_survival_with_output(tmp_path):
    """Live survival query with --output writes correct report."""
    from unittest.mock import patch

    sys.path.insert(0, str(SCRIPT.parent.parent / "scripts"))
    import query_tcga_api

    out = tmp_path / "surv_out"
    with patch.object(query_tcga_api.urllib.request, "urlopen", _mock_urlopen):
        exit_code = query_tcga_api.main(["--output", str(out), "survival", "--gene", "TP53", "--cancer", "LUAD"])
    assert exit_code == 0
    result = json.loads((out / "result.json").read_text())
    assert "survival" in result
    run_json = json.loads((out / "reproducibility" / "run.json").read_text())
    assert run_json["mode"] == "live"


def test_live_cli_cancers_with_output(tmp_path):
    """Live cancers query with --output produces a report."""
    from unittest.mock import patch

    sys.path.insert(0, str(SCRIPT.parent.parent / "scripts"))
    import query_tcga_api

    out = tmp_path / "cancers_out"
    with patch.object(query_tcga_api.urllib.request, "urlopen", _mock_urlopen):
        exit_code = query_tcga_api.main(["--output", str(out), "cancers"])
    assert exit_code == 0
    report_md = (out / "report.md").read_text(encoding="utf-8")
    assert "LUAD" in report_md
    assert "BRCA" in report_md


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("xena-tcga-gene-query", tmp_path) == snapshot({'report.md': """\
# Xena TCGA Gene Query Report

**Date**: <TIMESTAMP> UTC
**API base URL**: http://biotree.top:38123/ucscxena/
**Mode**: demo (synthetic data — no live API calls)
**Queries**: diff-expr (TP53 in LUAD), corr (TP53 vs EGFR in LUAD), survival (TP53 in LUAD)

*Results are computed by an author-hosted UCSCXenaToolsPy API service that queries public TCGA/UCSC Xena-derived datasets. Numerical statistics (fold change, p-values, survival associations) are calculated server-side and depend on the hosted service implementation and dataset version.*

---

## 1. Differential Expression — TP53 in LUAD

**Gene**: TP53
**Cancer**: LUAD (Lung Adenocarcinoma)
**Tumor samples**: n = 515
**Normal samples**: n = 59

| Metric | Value |
|--------|-------|
| Tumor mean (log2) | 5.12 |
| Normal mean (log2) | 4.87 |
| log2 Fold Change | 0.25 |
| Mann-Whitney p | 0.0034 |

**Interpretation**: TP53 expression is modestly higher in LUAD tumor vs normal tissue (p = 0.0034). The difference (~0.25 log2 units) is statistically significant but biologically small.

---

## 2. Gene-Gene Correlation — TP53 vs EGFR in LUAD

**Genes**: TP53, EGFR
**Cancer**: LUAD (Lung Adenocarcinoma)
**Primary tumor samples**: n = 508

| Metric | Value |
|--------|-------|
| Spearman r | 0.18 |
| p-value | 4.20e-05 |

**Interpretation**: TP53 and EGFR show a weak positive rank correlation in LUAD primary tumors (Spearman r = 0.18, p = 4.20e-05). The correlation is statistically detectable but explains little variance.

---

## 3. Survival Association — TP53 in LUAD

**Gene**: TP53
**Cancer**: LUAD (Lung Adenocarcinoma)

| Endpoint | n (total) | Events | Median-cutoff p | Optimal-cutoff p (exploratory) |
|----------|-----------|--------|-----------------|-------------------------------|
| OS | 504 | 189 | 0.042 | 0.0081 |
| DSS | 494 | 142 | 0.11 | 0.021 |
| DFI | 312 | 84 | 0.67 | 0.13 |
| PFI | 504 | 218 | 0.031 | 0.0056 |

Optimal-cutoff results are exploratory and not adjusted for multiple cutoff testing.

**Interpretation**: Higher TP53 expression is associated with worse overall survival (OS) and progression-free interval (PFI) at the median split. Disease-specific survival (DSS) and disease-free interval (DFI) do not reach significance at the median cutoff. These are statistical associations; they do not prove TP53 is a causal driver of outcome.

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "diff_expr": {
    "gene": "TP53",
    "gene_input": null,
    "cancer": "LUAD",
    "cancer_full_name": "Lung Adenocarcinoma",
    "expression_scale": "log2(TPM + 0.001)",
    "test": "Mann-Whitney U (two-sided)",
    "tumor": {
      "n": 515,
      "mean": 5.12,
      "median": 5.08,
      "std": 0.89
    },
    "normal": {
      "n": 59,
      "mean": 4.87,
      "median": 4.91,
      "std": 0.76
    },
    "log2_fold_change": 0.25,
    "p_value": 0.0034
  },
  "corr": {
    "gene1": "TP53",
    "gene2": "EGFR",
    "gene1_input": null,
    "gene2_input": null,
    "cancer": "LUAD",
    "cancer_full_name": "Lung Adenocarcinoma",
    "expression_scale": "log2(TPM + 0.001)",
    "n": 508,
    "method": "Spearman rank correlation",
    "spearman_r": 0.18,
    "p_value": 4.2e-05
  },
  "survival": {
    "gene": "TP53",
    "cancer": "LUAD",
    "cancer_full_name": "Lung Adenocarcinoma",
    "expression_scale": "log2(TPM + 0.001)",
    "survival": {
      "OS": {
        "n_total": 504,
        "n_events": 189,
        "median_cutoff": {
          "p_value": 0.042,
          "high_n": 252,
          "low_n": 252,
          "high_events": 108,
          "low_events": 81,
          "high_mean_survival_days": 890,
          "low_mean_survival_days": 1120
        },
        "optimal_cutoff": {
          "p_value": 0.0081,
          "cutoff": 5.31,
          "high_n": 178,
          "low_n": 326,
          "high_events": 82,
          "low_events": 107,
          "high_mean_survival_days": 720,
          "low_mean_survival_days": 1250
        },
        "optimal_cutoff_note": "Exploratory. p-value is not adjusted for multiple cutoff testing."
      },
      "DSS": {
        "n_total": 494,
        "n_events": 142,
        "median_cutoff": {
          "p_value": 0.11,
          "high_n": 247,
          "low_n": 247,
          "high_events": 79,
          "low_events": 63
        },
        "optimal_cutoff": {
          "p_value": 0.021,
          "cutoff": 5.31
        },
        "optimal_cutoff_note": "Exploratory. p-value is not adjusted for multiple cutoff testing."
      },
      "DFI": {
        "n_total": 312,
        "n_events": 84,
        "median_cutoff": {
          "p_value": 0.67
        },
        "optimal_cutoff": {
          "p_value": 0.13
        },
        "optimal_cutoff_note": "Exploratory. p-value is not adjusted for multiple cutoff testing."
      },
      "PFI": {
        "n_total": 504,
        "n_events": 218,
        "median_cutoff": {
          "p_value": 0.031,
          "high_n": 252,
          "low_n": 252,
          "high_events": 122,
          "low_events": 96
        },
        "optimal_cutoff": {
          "p_value": 0.0056,
          "cutoff": 5.31
        },
        "optimal_cutoff_note": "Exploratory. p-value is not adjusted for multiple cutoff testing."
      }
    }
  }
}\
"""})
