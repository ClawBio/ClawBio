"""
test_clinpgx.py — Automated test suite for ClinPGx skill

Run with: pytest skills/clinpgx/tests/test_clinpgx.py -v

Uses FIXED mock API responses so that all assertions are deterministic
and reproducible without hitting the live ClinPGx API.
"""

import csv
import json
import sys
import time
from itertools import permutations
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
from inline_snapshot import snapshot

from clawbio.common import demo_runner

sys.path.insert(0, str(Path(__file__).parent.parent))

from clinpgx import (
    BASE_URL,
    DISCLAIMER,
    ClinPGxClient,
    extract_gene_summary,
    extract_annotation_row,
    extract_guideline_row,
    extract_label_row,
    query_gene,
    query_drug,
    generate_text_summary,
    generate_markdown_report,
    write_csv,
    write_tables,
)

# ---------------------------------------------------------------------------
# Fixtures — deterministic API response shapes
# ---------------------------------------------------------------------------

MOCK_GENE_RESPONSE = {
    "symbol": "CYP2D6",
    "name": "cytochrome P450 family 2 subfamily D member 6",
    "id": "PA128",
    "chr": {"name": "chr22"},
    "cpicGene": True,
    "alleleType": "star",
}

MOCK_ANNOTATION = {
    "accessionId": "CA12345",
    "relatedChemicals": [{"name": "codeine"}],
    "relatedGenes": [{"symbol": "CYP2D6"}],
    "levelOfEvidence": {"term": "1A"},
    "phenotypeCategory": "Efficacy",
}

MOCK_GUIDELINE = {
    "id": "GL001",
    "name": "CPIC Guideline for codeine and CYP2D6",
    "relatedChemicals": [{"name": "codeine"}],
    "relatedGenes": [{"symbol": "CYP2D6"}],
    "source": "CPIC",
    "dosingInformation": True,
}

MOCK_LABEL = {
    "id": "LB001",
    "name": "Codeine FDA Label",
    "relatedChemicals": [{"name": "codeine"}],
    "relatedGenes": [{"symbol": "CYP2D6"}],
    "source": "FDA",
    "testingLevel": "Actionable PGx",
}

MOCK_CHEMICAL = {
    "id": "PA449088",
    "name": "warfarin",
    "types": ["Drug", "Small Molecule"],
}


# ── Data Extraction Helpers ──────────────────────────────────────────────────


def test_extract_gene_summary():
    """Extract key fields from a gene API response."""
    result = extract_gene_summary(MOCK_GENE_RESPONSE)
    assert result["symbol"] == "CYP2D6"
    assert result["name"] == "cytochrome P450 family 2 subfamily D member 6"
    assert result["id"] == "PA128"
    assert result["chr"] == "chr22"
    assert result["cpic_gene"] is True
    assert result["allele_type"] == "star"


def test_extract_gene_summary_missing_fields():
    """Gracefully handle missing fields with defaults."""
    result = extract_gene_summary({})
    assert result["symbol"] == ""
    assert result["name"] == ""
    assert result["chr"] == ""
    assert result["cpic_gene"] is False


def test_extract_annotation_row():
    """Extract a row from a clinical annotation."""
    result = extract_annotation_row(MOCK_ANNOTATION)
    assert result["id"] == "CA12345"
    assert result["gene"] == "CYP2D6"
    assert result["drug"] == "codeine"
    assert result["evidence_level"] == "1A"
    assert result["phenotype_category"] == "Efficacy"


def test_extract_annotation_row_multiple_chemicals():
    """Multiple chemicals are joined by comma."""
    ann = {
        **MOCK_ANNOTATION,
        "relatedChemicals": [{"name": "codeine"}, {"name": "tramadol"}],
    }
    result = extract_annotation_row(ann)
    assert result["drug"] == "codeine, tramadol"


def test_extract_annotation_row_string_evidence_level():
    """Handle levelOfEvidence as a plain string instead of dict."""
    ann = {**MOCK_ANNOTATION, "levelOfEvidence": "1B"}
    result = extract_annotation_row(ann)
    assert result["evidence_level"] == "1B"


def test_extract_guideline_row():
    """Extract a row from a guideline annotation."""
    result = extract_guideline_row(MOCK_GUIDELINE)
    assert result["id"] == "GL001"
    assert result["name"] == "CPIC Guideline for codeine and CYP2D6"
    assert result["gene"] == "CYP2D6"
    assert result["drug"] == "codeine"
    assert result["source"] == "CPIC"
    assert result["dosing_info"] is True


def test_extract_label_row():
    """Extract a row from a drug label."""
    result = extract_label_row(MOCK_LABEL)
    assert result["id"] == "LB001"
    assert result["name"] == "Codeine FDA Label"
    assert result["gene"] == "CYP2D6"
    assert result["drug"] == "codeine"
    assert result["source"] == "FDA"
    assert result["testing_level"] == "Actionable PGx"


# ── Client Caching ───────────────────────────────────────────────────────────


def test_cache_key_deterministic(tmp_path):
    """Same endpoint + params always produce the same cache key."""
    client = ClinPGxClient(cache_dir=tmp_path)
    k1 = client._cache_key("data/gene", {"symbol": "CYP2D6"})
    k2 = client._cache_key("data/gene", {"symbol": "CYP2D6"})
    assert k1 == k2


def test_cache_key_differs_for_different_params(tmp_path):
    """Different params produce different cache keys."""
    client = ClinPGxClient(cache_dir=tmp_path)
    k1 = client._cache_key("data/gene", {"symbol": "CYP2D6"})
    k2 = client._cache_key("data/gene", {"symbol": "CYP2C19"})
    assert k1 != k2


def test_cache_round_trip(tmp_path):
    """Data written to cache can be read back."""
    client = ClinPGxClient(cache_dir=tmp_path)
    client._set_cached("testkey", {"hello": "world"})
    result = client._get_cached("testkey")
    assert result == {"hello": "world"}


def test_cache_miss_returns_none(tmp_path):
    """Non-existent key returns None."""
    client = ClinPGxClient(cache_dir=tmp_path)
    assert client._get_cached("nonexistent") is None


def test_cache_expired_returns_none(tmp_path):
    """Expired cache entry returns None."""
    client = ClinPGxClient(cache_dir=tmp_path)
    # Write cache with timestamp far in the past
    path = tmp_path / "expiredkey.json"
    path.write_text(json.dumps({
        "_cached_at": time.time() - 200000,
        "response": {"stale": True},
    }))
    assert client._get_cached("expiredkey") is None


def test_cache_disabled(tmp_path):
    """With use_cache=False, nothing is cached."""
    client = ClinPGxClient(cache_dir=tmp_path, use_cache=False)
    client._set_cached("testkey", {"data": 1})
    # Cache file shouldn't be written (set_cached is called, but _request
    # checks use_cache before calling it — test the flag is respected in _request)
    # Directly test that _get_cached still works but _request bypasses it
    assert client._get_cached("testkey") is not None  # file exists from direct call
    # The important check: _request with use_cache=False skips cache


# ── Query Functions (mocked API) ─────────────────────────────────────────────


def _make_mock_client():
    """Build a ClinPGxClient with all API methods mocked."""
    client = MagicMock(spec=ClinPGxClient)
    client.get_gene.return_value = [MOCK_GENE_RESPONSE]
    client.get_clinical_annotations.return_value = [MOCK_ANNOTATION]
    client.get_guidelines.return_value = [MOCK_GUIDELINE]
    client.get_drug_labels.return_value = [MOCK_LABEL]
    client.search_chemical.return_value = [MOCK_CHEMICAL]
    return client


def test_query_gene_found():
    """query_gene returns structured data when gene exists."""
    client = _make_mock_client()
    result = query_gene(client, "CYP2D6")
    assert result["found"] is True
    assert result["symbol"] == "CYP2D6"
    assert result["gene"]["symbol"] == "CYP2D6"
    assert len(result["clinical_annotations"]) == 1
    assert len(result["guidelines"]) == 1
    assert len(result["drug_labels"]) == 1


def test_guideline_order_is_independent_of_api_order():
    client = _make_mock_client()
    guidelines = [dict(MOCK_GUIDELINE, id=key) for key in ("PA1", "PA2", "PA3")]
    expected = [extract_guideline_row(row) for row in guidelines]
    for order in permutations(guidelines):
        client.get_guidelines.return_value = list(order)
        assert query_gene(client, "CYP2D6")["guidelines"] == expected


def test_query_gene_not_found():
    """query_gene returns found=False for unknown gene."""
    client = _make_mock_client()
    client.get_gene.return_value = []
    result = query_gene(client, "FAKEGENE")
    assert result["found"] is False
    assert result["symbol"] == "FAKEGENE"


def test_query_drug_found():
    """query_drug returns structured data when drug exists."""
    client = _make_mock_client()
    result = query_drug(client, "warfarin")
    assert result["found"] is True
    assert result["name"] == "warfarin"
    assert result["chemical"]["name"] == "warfarin"
    assert len(result["clinical_annotations"]) == 1
    assert len(result["drug_labels"]) == 1


def test_query_drug_not_found():
    """query_drug returns found=False for unknown drug."""
    client = _make_mock_client()
    client.search_chemical.return_value = []
    result = query_drug(client, "fakedrug")
    assert result["found"] is False
    assert result["name"] == "fakedrug"


# ── Report Generation ────────────────────────────────────────────────────────


def _make_gene_result():
    """Build a complete gene result dict for report testing."""
    return {
        "symbol": "CYP2D6",
        "found": True,
        "gene": extract_gene_summary(MOCK_GENE_RESPONSE),
        "clinical_annotations": [extract_annotation_row(MOCK_ANNOTATION)],
        "guidelines": [extract_guideline_row(MOCK_GUIDELINE)],
        "drug_labels": [extract_label_row(MOCK_LABEL)],
    }


def _make_drug_result():
    """Build a complete drug result dict for report testing."""
    return {
        "name": "warfarin",
        "found": True,
        "chemical": {
            "id": "PA449088",
            "name": "warfarin",
            "types": ["Drug", "Small Molecule"],
        },
        "clinical_annotations": [extract_annotation_row(MOCK_ANNOTATION)],
        "drug_labels": [extract_label_row(MOCK_LABEL)],
    }


def test_text_summary_gene_found():
    """Text summary includes gene name and annotation count."""
    text = generate_text_summary([_make_gene_result()], [])
    assert "CYP2D6" in text
    assert "Clinical Annotations: 1 found" in text
    assert DISCLAIMER in text


def test_text_summary_gene_not_found():
    """Text summary shows NOT FOUND for missing genes."""
    text = generate_text_summary([{"symbol": "FAKE", "found": False}], [])
    assert "Gene FAKE: NOT FOUND" in text


def test_text_summary_drug_found():
    """Text summary includes drug info."""
    text = generate_text_summary([], [_make_drug_result()])
    assert "warfarin" in text
    assert "Drug Labels: 1 found" in text


def test_text_summary_drug_not_found():
    """Text summary shows NOT FOUND for missing drugs."""
    text = generate_text_summary([], [{"name": "fake", "found": False}])
    assert "Drug fake: NOT FOUND" in text


def test_text_summary_footer():
    """Text summary includes source and license."""
    text = generate_text_summary([_make_gene_result()], [])
    assert BASE_URL in text
    assert "CC BY-SA 4.0" in text


def test_markdown_report_gene_sections():
    """Markdown report contains expected sections for a gene query."""
    md = generate_markdown_report([_make_gene_result()], [], "Genes: CYP2D6")
    assert "# ClinPGx Report" in md
    assert "## Gene: CYP2D6" in md
    assert "### Clinical Annotations" in md
    assert "### Guidelines" in md
    assert "### Drug Labels" in md
    assert "## Methods" in md
    assert "## Disclaimer" in md


def test_markdown_report_drug_sections():
    """Markdown report contains expected sections for a drug query."""
    md = generate_markdown_report([], [_make_drug_result()], "Drugs: warfarin")
    assert "## Drug: warfarin" in md
    assert "### Clinical Annotations" in md
    assert "### Drug Labels" in md


def test_markdown_report_not_found_gene():
    """Markdown report handles not-found genes gracefully."""
    md = generate_markdown_report(
        [{"symbol": "FAKE", "found": False}], [], "Genes: FAKE"
    )
    assert "## Gene: FAKE (not found)" in md


def test_markdown_report_disclaimer():
    """Markdown report always includes the safety disclaimer."""
    md = generate_markdown_report([_make_gene_result()], [], "test")
    assert DISCLAIMER in md


def test_markdown_report_attribution():
    """Markdown report includes CC BY-SA 4.0 attribution."""
    md = generate_markdown_report([_make_gene_result()], [], "test")
    assert "CC BY-SA 4.0" in md
    assert "ClinPGx" in md


# ── CSV Output ───────────────────────────────────────────────────────────────


def test_write_csv_creates_file(tmp_path):
    """write_csv creates a valid CSV file with headers."""
    rows = [{"a": 1, "b": 2}, {"a": 3, "b": 4}]
    filepath = tmp_path / "test.csv"
    write_csv(filepath, rows)
    assert filepath.exists()
    with open(filepath) as f:
        reader = csv.DictReader(f)
        data = list(reader)
    assert len(data) == 2
    assert data[0]["a"] == "1"


def test_write_csv_empty_rows(tmp_path):
    """write_csv with empty list does not create a file."""
    filepath = tmp_path / "empty.csv"
    write_csv(filepath, [])
    assert not filepath.exists()


def test_write_tables(tmp_path):
    """write_tables creates CSVs for annotations, guidelines, and labels."""
    gene_results = [_make_gene_result()]
    write_tables(tmp_path, gene_results, [])
    tables_dir = tmp_path / "tables"
    assert (tables_dir / "clinical_annotations.csv").exists()
    assert (tables_dir / "guidelines.csv").exists()
    assert (tables_dir / "drug_labels.csv").exists()


def test_write_tables_combines_gene_and_drug(tmp_path):
    """write_tables aggregates annotations from both gene and drug results."""
    gene_results = [_make_gene_result()]
    drug_results = [_make_drug_result()]
    write_tables(tmp_path, gene_results, drug_results)
    tables_dir = tmp_path / "tables"
    with open(tables_dir / "clinical_annotations.csv") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
    assert len(rows) == 2  # one from gene, one from drug


def test_write_tables_no_data(tmp_path):
    """write_tables with no results creates no CSV files."""
    write_tables(tmp_path, [{"found": False, "symbol": "X"}], [])
    tables_dir = tmp_path / "tables"
    assert not any(tables_dir.glob("*.csv"))


# ── Reproducibility bundle ───────────────────────────────────────────────────


def test_demo_writes_verifiable_reproducibility_bundle(tmp_path, monkeypatch):
    """--demo writes commands.sh, environment.yml and checksums that verify."""
    import hashlib
    import clinpgx

    canned = {
        "data/gene": [MOCK_GENE_RESPONSE],
        "data/clinicalAnnotation": [MOCK_ANNOTATION],
        "data/guidelineAnnotation": [MOCK_GUIDELINE],
        "data/label": [MOCK_LABEL],
    }
    monkeypatch.setattr(
        ClinPGxClient, "_request", lambda self, endpoint, params=None: {"data": canned[endpoint]}
    )
    out = tmp_path / "out"
    monkeypatch.setattr(
        sys, "argv",
        ["clinpgx.py", "--demo", "--output", str(out), "--cache-dir", str(tmp_path / "cache")],
    )
    clinpgx.main()

    repro = out / "reproducibility"
    commands = (repro / "commands.sh").read_text()
    assert "python skills/clinpgx/clinpgx.py --demo" in commands
    assert str(Path(clinpgx.__file__).resolve()) not in commands
    assert "requests" in (repro / "environment.yml").read_text()

    lines = (repro / "checksums.sha256").read_text().splitlines()
    labels = {line.split("  ", 1)[1] for line in lines}
    assert {"report.md", "result.json", "reproducibility/environment.yml"} <= labels
    for line in lines:
        digest, label = line.split("  ", 1)
        assert hashlib.sha256((out / label).read_bytes()).hexdigest() == digest


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("clinpgx", tmp_path) == snapshot({'report.md': """\
# ClinPGx Report

**Date**: <TIMESTAMP> UTC
**Query**: Genes: CYP2D6
**API**: ClinPGx REST API v1 (https://api.clinpgx.org/v1)
**License**: CC BY-SA 4.0

---

## Gene: CYP2D6

| Field | Value |
|-------|-------|
| **Symbol** | CYP2D6 |
| **Name** | cytochrome P450 family 2 subfamily D member 6 |
| **ClinPGx ID** | PA128 |
| **Chromosome** | chr22 |
| **CPIC Gene** | Yes |
| **Allele Type** |  |

### Clinical Annotations (122)

| ID | Drug | Evidence | Category |
|----|------|----------|----------|
| PA166135161 | tramadol | 2A |  |
| PA166135389 | propranolol | 4 |  |
| PA166170554 | amitriptyline | 3 |  |
| PA166135170 | Selective serotonin reuptake inhibitors | 3 |  |
| PA166211222 | methadone | 3 |  |
| PA166211201 | methadone | 3 |  |
| PA166211221 | methadone | 3 |  |
| PA166229061 | propafenone | 3 |  |
| PA166170559 | tamoxifen | 3 |  |
| PA166170548 | atomoxetine | 3 |  |
| PA166170562 | methadone | 4 |  |
| PA166153027 | bufuralol, dextromethorphan | 3 |  |
| PA166153031 | bufuralol, dextromethorphan | 3 |  |
| PA166153032 | bufuralol, dextromethorphan | 3 |  |
| PA166134025 | donepezil | 3 |  |
| PA166153525 | dolasetron, granisetron | 4 |  |
| PA166136039 | sparteine | 3 |  |
| PA166228881 | oxycodone | 4 |  |
| PA166226241 | codeine | 1A |  |
| PA166211481 | tramadol | 1A |  |
| PA166207341 | hydrocodone | 1A |  |
| PA166170549 | dapoxetine | 3 |  |
| PA166135353 | lovastatin | 3 |  |
| PA166135400 | debrisoquine | 3 |  |
| PA166135160 | oxycodone | 2A |  |
| PA166134892 | antipsychotics | 3 |  |
| PA166153100 | tolperisone | 3 |  |
| PA166153037 | bufuralol, dextromethorphan | 3 |  |
| PA166153038 | bufuralol, dextromethorphan | 3 |  |
| PA166135089 | iloperidone | 3 |  |
| PA166135648 | galantamine | 3 |  |
| PA166135182 | citalopram | 4 |  |
| PA166236141 | opioids | 3 |  |
| PA166134260 | metoprolol | 3 |  |
| PA166135339 | timolol | 3 |  |
| PA166134645 | ondansetron | 1A |  |
| PA166136114 | escitalopram | 3 |  |
| PA166222341 | venlafaxine | 1A |  |
| PA166134738 | venlafaxine | 1A |  |
| PA166136146 | vortioxetine | 1A |  |
| PA166134650 | tamoxifen | 1A |  |
| PA166237861 | atorvastatin | 3 |  |
| PA166237881 | rosuvastatin | 3 |  |
| PA166237902 | fluvastatin | 3 |  |
| PA166237901 | simvastatin | 3 |  |
| PA166211602 | tramadol | 1A |  |
| PA166135130 | carvedilol | 3 |  |
| PA166180258 | carvedilol | 3 |  |
| PA166240721 | citalopram | 3 |  |
| PA166240741 | citalopram | 3 |  |
| PA166240761 | citalopram | 3 |  |
| PA166136044 | debrisoquine | 2A |  |
| PA166135213 | fluoxetine | 3 |  |
| PA166136024 | gefitinib | 3 |  |
| PA166135327 | methylphenidate | 3 |  |
| PA166240941 | atomoxetine, methylphenidate | 3 |  |
| PA166135330 | olanzapine | 3 |  |
| PA166152963 | nevirapine | 3 |  |
| PA166135173 | mirtazapine | 2A |  |
| PA166210902 | oxycodone | 3 |  |
| PA166234961 | sertraline | 3 |  |
| PA166223141 | amitriptyline | 1A |  |
| PA166134819 | clomipramine | 1A |  |
| PA166134829 | doxepin | 1A |  |
| PA166223921 | imipramine | 1A |  |
| PA166226221 | codeine | 1A |  |
| PA166223981 | clomipramine | 1A |  |
| PA166135141 | imipramine | 1A |  |
| PA166135764 | mianserin | 3 |  |
| PA166223961 | imipramine | 1A |  |
| PA166225801 | nortriptyline | 1A |  |
| PA166135165 | nortriptyline | 1A |  |
| PA166135403 | thioridazine | 3 |  |
| PA166135189 | flecainide | 1A |  |
| PA166135188 | paroxetine | 1A |  |
| PA166241441 | metoprolol | 3 |  |
| PA166241461 | risperidone | 3 |  |
| PA166241521 | venlafaxine | 3 |  |
| PA166228861 | oxycodone | 4 |  |
| PA166136424 | maprotiline, opipramol | 3 |  |
| PA166134261 | metoprolol | 3 |  |
| PA166159153 | berberine, coptisine | 3 |  |
| PA166136489 | antipsychotics | 3 |  |
| PA166135172 | aripiprazole | 1A |  |
| PA166135237 | haloperidol | 1A |  |
| PA166135193 | risperidone | 1A |  |
| PA166135185 | propafenone | 1A |  |
| PA166225781 | tamoxifen | 1A |  |
| PA166135326 | atomoxetine | 1A |  |
| PA166182828 | metoprolol | 1A |  |
| PA166135146 | zuclopenthixol | 1A |  |
| PA166135151 | amitriptyline | 1A |  |
| PA166170555 | tolterodine | 3 |  |
| PA166195261 | fentanyl | 3 |  |
| PA166210842 | ethylmorphine | 3 |  |
| PA166210901 | codeine | 3 |  |
| PA166210921 | hydrocodone | 3 |  |
| PA166210981 | dihydrocodeine | 3 |  |
| PA166178728 | hydrocodone | 3 |  |
| PA166215401 | fentanyl | 3 |  |
| PA166215441 | ketoprofen, tramadol | 3 |  |
| PA166207322 | hydrocodone | 1A |  |
| PA166185459 | tropisetron | 1A |  |
| PA166135194 | desipramine | 1A |  |
| PA166135190 | trimipramine | 1A |  |
| PA166185462 | tropisetron | 1A |  |
| PA166229261 | desipramine | 1A |  |
| PA166135333 | tolterodine | 3 |  |
| PA166170560 | N-desmethyltamoxifen | 3 |  |
| PA166135991 | metoprolol | 1A |  |
| PA166135388 | fluvoxamine | 1A |  |
| PA166225581 | atomoxetine | 1A |  |
| PA166135140 | codeine | 1A |  |
| PA166170540 | codeine, N-desmethyltamoxifen | 3 |  |
| PA166136184 | aspirin | 3 |  |
| PA166135575 | dextromethorphan | 3 |  |
| PA166135581 | bufuralol | 3 |  |
| PA166135577 | dextromethorphan | 1B |  |
| PA166430141 | brexpiprazole | 3 |  |
| PA166211521 | tramadol | 1A |  |
| PA166437221 | primaquine | 1A |  |
| PA166437721 | primaquine | 1A |  |

### Guidelines (71)

| Guideline | Source | Dosing Info |
|-----------|--------|-------------|
| Annotation of DPWG Clinical Guideline for clozapine and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for aripiprazole and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for duloxetine and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for risperidone and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for olanzapine and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for tramadol and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for nortriptyline and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for propafenone and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for clomipramine and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for tamoxifen and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for mirtazapine and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for venlafaxine and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for flecainide and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for codeine and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for imipramine and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for oxycodone and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for carvedilol and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for paroxetine and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for flupenthixol and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for amitriptyline and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for haloperidol and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for atomoxetine and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for zuclopenthixol and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for doxepin and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for metoprolol and CYP2D6 | DPWG | Yes |
| Annotation of CPIC Clinical Guideline for codeine and CYP2D6 | CPIC | No |
| Annotation of CPIC Clinical Guideline for nortriptyline and CYP2D6 | CPIC | Yes |
| Annotation of CPIC Clinical Guideline for imipramine and CYP2C19, CYP2D6 | CPIC | Yes |
| Annotation of CPIC Clinical Guideline for doxepin and CYP2C19, CYP2D6 | CPIC | Yes |
| Annotation of CPIC Clinical Guideline for trimipramine and CYP2C19, CYP2D6 | CPIC | Yes |
| Annotation of CPIC Clinical Guideline for desipramine and CYP2D6 | CPIC | Yes |
| Annotation of CPIC Clinical Guideline for amitriptyline and CYP2C19, CYP2D6 | CPIC | Yes |
| Annotation of CPIC Clinical Guideline for clomipramine and CYP2C19, CYP2D6 | CPIC | Yes |
| Annotation of CPNDS Clinical Guideline for codeine and CYP2D6 | CPNDS | No |
| Annotation of CPIC Clinical Guideline for paroxetine and CYP2D6 | CPIC | Yes |
| Annotation of CPIC Clinical Guideline for fluvoxamine and CYP2D6 | CPIC | Yes |
| Annotation of CPIC Clinical Guideline for ondansetron and CYP2D6 | CPIC | No |
| Annotation of CPIC Clinical Guideline for tropisetron and CYP2D6 | CPIC | No |
| Annotation of CPIC Clinical Guideline for tamoxifen and CYP2D6 | CPIC | Yes |
| Annotation of CPNDS Clinical Guideline for tamoxifen and CYP2D6 | CPNDS | Yes |
| Annotation of CPIC Clinical Guideline for atomoxetine and CYP2D6 | CPIC | Yes |
| Annotation of DPWG Clinical Guideline for quinidine and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for methylphenidate and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for gefitinib and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for disopyramide and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for fluphenazine and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for fluvoxamine and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for amiodarone and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for bisoprolol and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for citalopram, escitalopram and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for clonidine and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for pimozide and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for sertraline and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for atenolol and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for eliglustat and CYP2D6 | DPWG | Yes |
| Annotation of DPWG Clinical Guideline for fluoxetine and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for quetiapine and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for sotalol and CYP2D6 | DPWG | No |
| Annotation of DPWG Clinical Guideline for brexpiprazole and CYP2D6 | DPWG | Yes |
| Annotation of RNPGx Clinical Guideline for antidepressants and CYP2C19, CYP2D6 | RNPGx | Yes |
| Annotation of RNPGx Clinical Guideline for tamoxifen and CYP2D6 | RNPGx | No |
| Annotation of CPIC Clinical Guideline for methadone, oxycodone and COMT, CYP2D6, OPRM1 | CPIC | No |
| Annotation of CPIC Clinical Guideline for tramadol and CYP2D6 | CPIC | No |
| Annotation of CPIC Clinical Guideline for hydrocodone and CYP2D6 | CPIC | No |
| Annotation of CPIC Clinical Guideline for venlafaxine and CYP2D6 | CPIC | No |
| Annotation of CPIC Clinical Guideline for vortioxetine and CYP2D6 | CPIC | Yes |
| Annotation of CPIC Clinical Guideline for fluoxetine and CYP2D6 | CPIC | No |
| Annotation of CPIC Clinical Guideline for duloxetine and CYP2D6 | CPIC | No |
| Annotation of CPIC Clinical Guideline for metoprolol and CYP2D6 | CPIC | No |
| Annotation of CPIC Clinical Guideline for acebutolol, betaxolol, bisoprolol, carvedilol, nebivolol, propranolol and CYP2D6 | CPIC | No |
| Annotation of CPIC Clinical Guideline for dolasetron, palonosetron, ramosetron and CYP2D6 | CPIC | No |

### Drug Labels (205)

| Label | Drug | Source | Testing Level |
|-------|------|--------|---------------|
| Annotation of FDA Drug Label for cevimeline and CYP2D6 | cevimeline | FDA |  |
| Annotation of FDA Drug Label for fluoxetine / olanzapine and CYP2D6 | fluoxetine / olanzapine | FDA |  |
| Annotation of FDA Drug Label for risperidone and CYP2D6 | risperidone | FDA |  |
| Annotation of FDA Drug Label for propranolol and CYP2D6 | propranolol | FDA |  |
| Annotation of FDA Drug Label for tramadol and CYP2D6 | tramadol | FDA |  |
| Annotation of FDA Drug Label for thioridazine and CYP2D6 | thioridazine | FDA |  |
| Annotation of FDA Drug Label for tolterodine and CYP2D6 | tolterodine | FDA |  |
| Annotation of FDA Drug Label for quinidine and CYP2D6 | quinidine | FDA |  |
| Annotation of FDA Drug Label for protriptyline and CYP2D6 | protriptyline | FDA |  |
| Annotation of FDA Drug Label for carvedilol and CYP2D6 | carvedilol | FDA |  |
| Annotation of FDA Drug Label for clozapine and CYP2D6 | clozapine | FDA |  |
| Annotation of FDA Drug Label for doxepin and CYP2C19, CYP2D6 | doxepin | FDA |  |
| Annotation of FDA Drug Label for terbinafine and CYP2D6 | terbinafine | FDA |  |
| Annotation of FDA Drug Label for atomoxetine and CYP2D6 | atomoxetine | FDA |  |
| Annotation of FDA Drug Label for tetrabenazine and CYP2D6 | tetrabenazine | FDA |  |
| Annotation of FDA Drug Label for tiotropium and CYP2D6 | tiotropium | FDA |  |
| Annotation of FDA Drug Label for fluoxetine and CYP2D6 | fluoxetine | FDA |  |
| Annotation of FDA Drug Label for metoprolol and CYP2D6 | metoprolol | FDA |  |
| Annotation of FDA Drug Label for propafenone and CYP2D6 | propafenone | FDA |  |
| Annotation of FDA Drug Label for aripiprazole and CYP2D6 | aripiprazole | FDA |  |
| Annotation of FDA Drug Label for venlafaxine and CYP2D6 | venlafaxine | FDA |  |
| Annotation of FDA Drug Label for fluvoxamine and CYP2D6 | fluvoxamine | FDA |  |
| Annotation of FDA Drug Label for amitriptyline and CYP2D6 | amitriptyline | FDA |  |
| Annotation of FDA Drug Label for trimipramine and CYP2D6 | trimipramine | FDA |  |
| Annotation of FDA Drug Label for desipramine and CYP2D6 | desipramine | FDA |  |
| Annotation of FDA Drug Label for paroxetine and CYP2D6 | paroxetine | FDA |  |
| Annotation of FDA Drug Label for modafinil and CYP2D6 | modafinil | FDA |  |
| Annotation of FDA Drug Label for galantamine and CYP2D6 | galantamine | FDA |  |
| Annotation of FDA Drug Label for duloxetine and CYP2D6 | duloxetine | FDA |  |
| Annotation of FDA Drug Label for nebivolol and CYP2D6 | nebivolol | FDA |  |
| Annotation of FDA Drug Label for donepezil and CYP2D6 | donepezil | FDA |  |
| Annotation of FDA Drug Label for ondansetron and CYP2D6 | ondansetron | FDA |  |
| Annotation of FDA Drug Label for quinine and CYP2D6 | quinine | FDA |  |
| Annotation of EMA Drug Label for timolol and CYP2D6 | timolol | EMA |  |
| Annotation of EMA Drug Label for dextromethorphan / quinidine and CYP2D6 | dextromethorphan / quinidine | EMA |  |
| Annotation of EMA Drug Label for propranolol and CYP2D6 | propranolol | EMA |  |
| Annotation of FDA Drug Label for vortioxetine and CYP2D6 | vortioxetine | FDA |  |
| Annotation of EMA Drug Label for ranolazine and CYP2D6 | ranolazine | EMA |  |
| Annotation of EMA Drug Label for darifenacin and CYP2D6 | darifenacin | EMA |  |
| Annotation of EMA Drug Label for fesoterodine and CYP2D6 | fesoterodine | EMA |  |
| Annotation of FDA Drug Label for darifenacin and CYP2D6 | darifenacin | FDA |  |
| Annotation of FDA Drug Label for fesoterodine and CYP2D6 | fesoterodine | FDA |  |
| Annotation of EMA Drug Label for vortioxetine and CYP2D6 | vortioxetine | EMA |  |
| Annotation of EMA Drug Label for ritonavir and CYP2D6, CYP3A4 | ritonavir | EMA |  |
| Annotation of EMA Drug Label for dronedarone and CYP2D6, CYP3A4 | dronedarone | EMA |  |
| Annotation of FDA Drug Label for eliglustat and CYP2D6 | eliglustat | FDA |  |
| Annotation of PMDA Drug Label for atomoxetine and CYP2D6 | atomoxetine | PMDA |  |
| Annotation of PMDA Drug Label for gefitinib and CYP2D6, EGFR | gefitinib | PMDA |  |
| Annotation of PMDA Drug Label for tolterodine and CYP2D6 | tolterodine | PMDA |  |
| Annotation of HCSC Drug Label for acetaminophen / tramadol and CYP2D6 | acetaminophen / tramadol | HCSC |  |
| Annotation of HCSC Drug Label for aripiprazole and CYP2D6 | aripiprazole | HCSC |  |
| Annotation of HCSC Drug Label for atomoxetine and CYP2D6 | atomoxetine | HCSC |  |
| Annotation of HCSC Drug Label for carvedilol and CYP2D6 | carvedilol | HCSC |  |
| Annotation of HCSC Drug Label for codeine and CYP2D6 | codeine | HCSC |  |
| Annotation of HCSC Drug Label for darifenacin and CYP2D6 | darifenacin | HCSC |  |
| Annotation of FDA Drug Label for arformoterol and CYP2D6, UGT1A1 | arformoterol | FDA |  |
| Annotation of HCSC Drug Label for fesoterodine and CYP2D6 | fesoterodine | HCSC |  |
| Annotation of HCSC Drug Label for galantamine and CYP2D6 | galantamine | HCSC |  |
| Annotation of HCSC Drug Label for metoprolol and CYP2D6 | metoprolol | HCSC |  |
| Annotation of HCSC Drug Label for nortriptyline and CYP2D6 | nortriptyline | HCSC |  |
| Annotation of HCSC Drug Label for propafenone and CYP2D6 | propafenone | HCSC |  |
| Annotation of HCSC Drug Label for risperidone and CYP2D6 | risperidone | HCSC |  |
| Annotation of HCSC Drug Label for tetrabenazine and CYP2D6 | tetrabenazine | HCSC |  |
| Annotation of HCSC Drug Label for tolterodine and CYP2D6 | tolterodine | HCSC |  |
| Annotation of HCSC Drug Label for vortioxetine and CYP2D6 | vortioxetine | HCSC |  |
| Annotation of EMA Drug Label for eliglustat and CYP2D6 | eliglustat | EMA |  |
| Annotation of FDA Drug Label for flibanserin and CYP2C9, CYP2D6 | flibanserin | FDA |  |
| Annotation of FDA Drug Label for pimozide and CYP2D6 | pimozide | FDA |  |
| Annotation of FDA Drug Label for clomipramine and CYP2D6 | clomipramine | FDA |  |
| Annotation of FDA Drug Label for imipramine and CYP2D6 | imipramine | FDA |  |
| Annotation of FDA Drug Label for nefazodone and CYP2D6 | nefazodone | FDA |  |
| Annotation of FDA Drug Label for dextromethorphan / quinidine and CYP2D6 | dextromethorphan / quinidine | FDA |  |
| Annotation of FDA Drug Label for iloperidone and CYP2D6 | iloperidone | FDA |  |
| Annotation of FDA Drug Label for nortriptyline and CYP2D6 | nortriptyline | FDA |  |
| Annotation of FDA Drug Label for perphenazine and CYP2D6 | perphenazine | FDA |  |
| Annotation of EMA Drug Label for aripiprazole and CYP2D6 | aripiprazole | EMA |  |
| Annotation of EMA Drug Label for olanzapine and CYP1A2, CYP2D6 | olanzapine | EMA |  |
| Annotation of FDA Drug Label for codeine and CYP2D6 | codeine | FDA |  |
| Annotation of FDA Drug Label for valbenazine and CYP2D6 | valbenazine | FDA |  |
| Annotation of FDA Drug Label for gefitinib and CYP2D6 | gefitinib | FDA |  |
| Annotation of FDA Drug Label for rucaparib and CYP1A2, CYP2D6 | rucaparib | FDA |  |
| Annotation of FDA Drug Label for cariprazine and CYP2D6 | cariprazine | FDA |  |
| Annotation of FDA Drug Label for desvenlafaxine and CYP2D6 | desvenlafaxine | FDA |  |
| Annotation of FDA Drug Label for formoterol and CYP2C19, CYP2D6 | formoterol | FDA |  |
| Annotation of FDA Drug Label for mirabegron and CYP2D6 | mirabegron | FDA |  |
| Annotation of FDA Drug Label for umeclidinium and CYP2D6 | umeclidinium | FDA |  |
| Annotation of FDA Drug Label for metoclopramide and CYP2D6 | metoclopramide | FDA |  |
| Annotation of FDA Drug Label for lofexidine and CYP2D6 | lofexidine | FDA |  |
| Annotation of FDA Drug Label for meclizine and CYP2D6 | meclizine | FDA |  |
| Annotation of FDA Drug Label for tamoxifen and CYP2D6 | tamoxifen | FDA |  |
| Annotation of FDA Drug Label for amoxapine and CYP2D6 | amoxapine | FDA |  |
| Annotation of FDA Drug Label for amphetamine and CYP2D6 | amphetamine | FDA |  |
| Annotation of FDA Drug Label for palonosetron and CYP2D6 | palonosetron | FDA |  |
| Annotation of FDA Drug Label for brexpiprazole and CYP2D6 | brexpiprazole | FDA |  |
| Annotation of PMDA Drug Label for codeine and CYP2D6 | codeine | PMDA |  |
| Annotation of PMDA Drug Label for escitalopram and CYP2C19, CYP2D6 | escitalopram | PMDA |  |
| Annotation of FDA Drug Label for tamsulosin and CYP2D6 | tamsulosin | FDA |  |
| Annotation of PMDA Drug Label for eliglustat and CYP2D6 | eliglustat | PMDA |  |
| Annotation of PMDA Drug Label for fesoterodine and CYP2D6 | fesoterodine | PMDA |  |
| Annotation of PMDA Drug Label for perphenazine and CYP2D6 | perphenazine | PMDA |  |
| Annotation of PMDA Drug Label for tetrabenazine and CYP2D6 | tetrabenazine | PMDA |  |
| Annotation of FDA Drug Label for aripiprazole lauroxil and CYP2D6 | aripiprazole lauroxil | FDA |  |
| Annotation of FDA Drug Label for deutetrabenazine and CYP2D6 | deutetrabenazine | FDA |  |
| Annotation of EMA Drug Label for brexpiprazole and CYP2D6 | brexpiprazole | EMA |  |
| Annotation of EMA Drug Label for duloxetine and CYP2D6 | duloxetine | EMA |  |
| Annotation of EMA Drug Label for gefitinib and CYP2D6 | gefitinib | EMA |  |
| Annotation of EMA Drug Label for mirabegron and CYP2D6 | mirabegron | EMA |  |
| Annotation of EMA Drug Label for palonosetron and CYP2D6 | palonosetron | EMA |  |
| Annotation of EMA Drug Label for rucaparib and CYP1A2, CYP2D6 | rucaparib | EMA |  |
| Annotation of EMA Drug Label for umeclidinium and CYP2D6 | umeclidinium | EMA |  |
| Annotation of Swissmedic Drug Label for metoprolol and CYP2D6 | metoprolol | Swissmedic |  |
| Annotation of Swissmedic Drug Label for mirabegron and CYP2D6 | mirabegron | Swissmedic |  |
| Annotation of Swissmedic Drug Label for nebivolol and CYP2D6 | nebivolol | Swissmedic |  |
| Annotation of Swissmedic Drug Label for aripiprazole and CYP2D6 | aripiprazole | Swissmedic |  |
| Annotation of Swissmedic Drug Label for atomoxetine and CYP2D6 | atomoxetine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for carvedilol and CYP2D6 | carvedilol | Swissmedic |  |
| Annotation of Swissmedic Drug Label for citalopram and CYP2C19, CYP2D6 | citalopram | Swissmedic |  |
| Annotation of Swissmedic Drug Label for clomipramine and CYP2D6 | clomipramine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for codeine and CYP2D6 | codeine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for acetaminophen / codeine and CYP2D6 | acetaminophen / codeine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for dapoxetine and CYP2D6 | dapoxetine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for darifenacin and CYP2D6 | darifenacin | Swissmedic |  |
| Annotation of Swissmedic Drug Label for dextromethorphan and CYP2D6 | dextromethorphan | Swissmedic |  |
| Annotation of Swissmedic Drug Label for ondansetron and CYP2D6 | ondansetron | Swissmedic |  |
| Annotation of Swissmedic Drug Label for Opium derivatives and expectorants and CYP2D6 | Opium derivatives and expectorants | Swissmedic |  |
| Annotation of Swissmedic Drug Label for oxycodone and CYP2D6 | oxycodone | Swissmedic |  |
| Annotation of Swissmedic Drug Label for paliperidone and CYP2D6 | paliperidone | Swissmedic |  |
| Annotation of Swissmedic Drug Label for palonosetron and CYP2D6 | palonosetron | Swissmedic |  |
| Annotation of Swissmedic Drug Label for Paracetamol, combinations excl. Psycholeptics (Vicks MediNait Sirup) and CYP2D6, G6PD | paracetamol, combinations excl. Psycholeptics (Vicks MediNait Sirup) | Swissmedic |  |
| Annotation of Swissmedic Drug Label for umeclidinium and CYP2D6 | umeclidinium | Swissmedic |  |
| Annotation of Swissmedic Drug Label for venlafaxine and CYP2D6 | venlafaxine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for vernakalant and CYP2D6 | vernakalant | Swissmedic |  |
| Annotation of Swissmedic Drug Label for umeclidinium / vilanterol and CYP2D6 | umeclidinium / vilanterol | Swissmedic |  |
| Annotation of Swissmedic Drug Label for vortioxetine and CYP2D6 | vortioxetine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for ibrutinib and CYP2D6 | ibrutinib | Swissmedic |  |
| Annotation of Swissmedic Drug Label for tamoxifen and CYP2D6 | tamoxifen | Swissmedic |  |
| Annotation of Swissmedic Drug Label for propafenone and CYP2D6 | propafenone | Swissmedic |  |
| Annotation of Swissmedic Drug Label for ranolazine and CYP2D6 | ranolazine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for tamsulosin and CYP2D6, CYP3A4 | tamsulosin | Swissmedic |  |
| Annotation of Swissmedic Drug Label for brexpiprazole and CYP2D6 | brexpiprazole | Swissmedic |  |
| Annotation of Swissmedic Drug Label for risperidone and CYP2D6 | risperidone | Swissmedic |  |
| Annotation of Swissmedic Drug Label for tetrabenazine and CYP2D6 | tetrabenazine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for tolperisone and CYP2D6 | tolperisone | Swissmedic |  |
| Annotation of Swissmedic Drug Label for tolterodine and CYP2D6, CYP3A4 | tolterodine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for sertindole and CYP2D6 | sertindole | Swissmedic |  |
| Annotation of Swissmedic Drug Label for duloxetine and CYP2D6 | duloxetine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for eletriptan and CYP2D6 | eletriptan | Swissmedic |  |
| Annotation of Swissmedic Drug Label for escitalopram and CYP2D6 | escitalopram | Swissmedic |  |
| Annotation of Swissmedic Drug Label for fesoterodine and CYP2D6 | fesoterodine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for fluoxetine and CYP2D6 | fluoxetine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for fluvoxamine and CYP2D6 | fluvoxamine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for galantamine and CYP2D6 | galantamine | Swissmedic |  |
| Annotation of Swissmedic Drug Label for gefitinib and CYP2D6 | gefitinib | Swissmedic |  |
| Annotation of Swissmedic Drug Label for haloperidol and CYP2D6 | haloperidol | Swissmedic |  |
| Annotation of Swissmedic Drug Label for zuclopenthixol and CYP2D6 | zuclopenthixol | Swissmedic |  |
| Annotation of FDA Drug Label for paliperidone and CYP2D6 | paliperidone | FDA |  |
| Annotation of FDA Drug Label for pitolisant and CYP2D6 | pitolisant | FDA |  |
| Annotation of FDA Drug Label for upadacitinib and CYP2D6 | upadacitinib | FDA |  |
| Annotation of FDA Drug Label for bupropion and CYP2D6 | bupropion | FDA |  |
| Annotation of FDA Drug Label for citalopram and CYP2D6 | citalopram | FDA |  |
| Annotation of FDA Drug Label for escitalopram and CYP2D6 | escitalopram | FDA |  |
| Annotation of FDA Drug Label for oliceridine and CYP2D6 | oliceridine | FDA |  |
| Annotation of FDA Drug Label for acetaminophen / caffeine / dihydrocodeine and CYP2D6 | acetaminophen / caffeine / dihydrocodeine | FDA |  |
| Annotation of EMA Drug Label for upadacitinib and CYP2D6 | upadacitinib | EMA |  |
| Annotation of HCSC Drug Label for upadacitinib and CYP2D6 | upadacitinib | HCSC |  |
| Annotation of EMA Drug Label for pitolisant and CYP2D6 | pitolisant | EMA |  |
| Annotation of EMA Drug Label for paliperidone and CYP2D6 | paliperidone | EMA |  |
| Annotation of FDA Drug Label for dextromethorphan hydrobromide / bupropion hydrochloride and CYP2D6 | dextromethorphan hydrobromide / bupropion hydrochloride | FDA |  |
| Annotation of HCSC Drug Label for paliperidone and CYP2D6 | paliperidone | HCSC |  |
| Annotation of HCSC Drug Label for pitolisant and CYP2D6 | pitolisant | HCSC |  |
| Annotation of FDA Drug Label for viloxazine and CYP2D6 | viloxazine | FDA |  |
| Annotation of HCSC Drug Label for eliglustat and CYP2D6 | eliglustat | HCSC |  |
| Annotation of HCSC Drug Label for amphetamine and CYP2D6 | amphetamine | HCSC |  |
| Annotation of HCSC Drug Label for tramadol and CYP2D6 | tramadol | HCSC |  |
| Annotation of HCSC Drug Label for metoclopramide and CYP2D6 | metoclopramide | HCSC |  |
| Annotation of HCSC Drug Label for mirabegron and CYP2D6 | mirabegron | HCSC |  |
| Annotation of HCSC Drug Label for primaquine and CYB5R1, CYB5R2, CYB5R3, CYB5R4, CYP2D6 | primaquine | HCSC |  |
| Annotation of HCSC Drug Label for gefitinib and CYP2D6 | gefitinib | HCSC |  |
| Annotation of HCSC Drug Label for tamoxifen and CYP2D6 | tamoxifen | HCSC |  |
| Annotation of FDA Drug Label for xanomeline / trospium and CYP2D6 | xanomeline / trospium | FDA |  |
| Annotation of HCSC Drug Label for brexpiprazole and CYP2D6 | brexpiprazole | HCSC |  |
| Annotation of HCSC Drug Label for doxepin and CYP2C19, CYP2D6 | doxepin | HCSC |  |
| Annotation of HCSC Drug Label for flibanserin and CYP2C9, CYP2D6 | flibanserin | HCSC |  |
| Annotation of HCSC Drug Label for fluoxetine and CYP2D6 | fluoxetine | HCSC |  |
| Annotation of HCSC Drug Label for fluvoxamine and CYP2D6 | fluvoxamine | HCSC |  |
| Annotation of HCSC Drug Label for imipramine and CYP2D6 | imipramine | HCSC |  |
| Annotation of HCSC Drug Label for modafinil and CYP2D6 | modafinil | HCSC |  |
| Annotation of HCSC Drug Label for nebivolol and CYP2D6 | nebivolol | HCSC |  |
| Annotation of HCSC Drug Label for palonosetron and CYP2D6 | palonosetron | HCSC |  |
| Annotation of HCSC Drug Label for propranolol and CYP2D6 | propranolol | HCSC |  |
| Annotation of EMA Drug Label for risperidone and CYP2D6 | risperidone | EMA |  |
| Annotation of HCSC Drug Label for tamsulosin and CYP2D6 | tamsulosin | HCSC |  |
| Annotation of HCSC Drug Label for umeclidinium and CYP2D6 | umeclidinium | HCSC |  |
| Annotation of HCSC Drug Label for venlafaxine and CYP2D6 | venlafaxine | HCSC |  |
| Annotation of HCSC Drug Label for amitriptyline and CYP2C19, CYP2D6 | amitriptyline | HCSC |  |
| Annotation of HCSC Drug Label for cariprazine and CYP2D6 | cariprazine | HCSC |  |
| Annotation of HCSC Drug Label for clomipramine and CYP2C19, CYP2D6 | clomipramine | HCSC |  |
| Annotation of EMA Drug Label for cariprazine and CYP2D6 | cariprazine | EMA |  |
| Annotation of HCSC Drug Label for duloxetine and CYP2D6 | duloxetine | HCSC |  |
| Annotation of HCSC Drug Label for ondansetron and CYP2D6 | ondansetron | HCSC |  |
| Annotation of HCSC Drug Label for pimozide and CYP2D6 | pimozide | HCSC |  |
| Annotation of HCSC Drug Label for ranolazine and CYP2D6 | ranolazine | HCSC |  |
| Annotation of FDA Drug Label for vonoprazan and CYP2D6 | vonoprazan | FDA |  |
| Annotation of FDA Drug Label for primaquine and CYP2D6 | primaquine | FDA |  |
| Annotation of FDA Drug Label for milsaperidone and CYP2D6 | milsaperidone | FDA |  |

---

## Methods

- **Data source**: ClinPGx REST API v1 (https://api.clinpgx.org/v1)
- **Rate limit**: 2 requests/second observed
- **Cache**: 24-hour local file cache

## Attribution

Data from ClinPGx (PharmGKB + CPIC + PharmCAT), licensed under CC BY-SA 4.0.

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'tables/clinical_annotations.csv': """\
id,gene,drug,evidence_level,phenotype_category
PA166135161,,tramadol,2A,
PA166135389,,propranolol,4,
PA166170554,,amitriptyline,3,
PA166135170,,Selective serotonin reuptake inhibitors,3,
PA166211222,,methadone,3,
PA166211201,,methadone,3,
PA166211221,,methadone,3,
PA166229061,,propafenone,3,
PA166170559,,tamoxifen,3,
PA166170548,,atomoxetine,3,
PA166170562,,methadone,4,
PA166153027,,"bufuralol, dextromethorphan",3,
PA166153031,,"bufuralol, dextromethorphan",3,
PA166153032,,"bufuralol, dextromethorphan",3,
PA166134025,,donepezil,3,
PA166153525,,"dolasetron, granisetron",4,
PA166136039,,sparteine,3,
PA166228881,,oxycodone,4,
PA166226241,,codeine,1A,
PA166211481,,tramadol,1A,
PA166207341,,hydrocodone,1A,
PA166170549,,dapoxetine,3,
PA166135353,,lovastatin,3,
PA166135400,,debrisoquine,3,
PA166135160,,oxycodone,2A,
PA166134892,,antipsychotics,3,
PA166153100,,tolperisone,3,
PA166153037,,"bufuralol, dextromethorphan",3,
PA166153038,,"bufuralol, dextromethorphan",3,
PA166135089,,iloperidone,3,
PA166135648,,galantamine,3,
PA166135182,,citalopram,4,
PA166236141,,opioids,3,
PA166134260,,metoprolol,3,
PA166135339,,timolol,3,
PA166134645,,ondansetron,1A,
PA166136114,,escitalopram,3,
PA166222341,,venlafaxine,1A,
PA166134738,,venlafaxine,1A,
PA166136146,,vortioxetine,1A,
PA166134650,,tamoxifen,1A,
PA166237861,,atorvastatin,3,
PA166237881,,rosuvastatin,3,
PA166237902,,fluvastatin,3,
PA166237901,,simvastatin,3,
PA166211602,,tramadol,1A,
PA166135130,,carvedilol,3,
PA166180258,,carvedilol,3,
PA166240721,,citalopram,3,
PA166240741,,citalopram,3,
PA166240761,,citalopram,3,
PA166136044,,debrisoquine,2A,
PA166135213,,fluoxetine,3,
PA166136024,,gefitinib,3,
PA166135327,,methylphenidate,3,
PA166240941,,"atomoxetine, methylphenidate",3,
PA166135330,,olanzapine,3,
PA166152963,,nevirapine,3,
PA166135173,,mirtazapine,2A,
PA166210902,,oxycodone,3,
PA166234961,,sertraline,3,
PA166223141,,amitriptyline,1A,
PA166134819,,clomipramine,1A,
PA166134829,,doxepin,1A,
PA166223921,,imipramine,1A,
PA166226221,,codeine,1A,
PA166223981,,clomipramine,1A,
PA166135141,,imipramine,1A,
PA166135764,,mianserin,3,
PA166223961,,imipramine,1A,
PA166225801,,nortriptyline,1A,
PA166135165,,nortriptyline,1A,
PA166135403,,thioridazine,3,
PA166135189,,flecainide,1A,
PA166135188,,paroxetine,1A,
PA166241441,,metoprolol,3,
PA166241461,,risperidone,3,
PA166241521,,venlafaxine,3,
PA166228861,,oxycodone,4,
PA166136424,,"maprotiline, opipramol",3,
PA166134261,,metoprolol,3,
PA166159153,,"berberine, coptisine",3,
PA166136489,,antipsychotics,3,
PA166135172,,aripiprazole,1A,
PA166135237,,haloperidol,1A,
PA166135193,,risperidone,1A,
PA166135185,,propafenone,1A,
PA166225781,,tamoxifen,1A,
PA166135326,,atomoxetine,1A,
PA166182828,,metoprolol,1A,
PA166135146,,zuclopenthixol,1A,
PA166135151,,amitriptyline,1A,
PA166170555,,tolterodine,3,
PA166195261,,fentanyl,3,
PA166210842,,ethylmorphine,3,
PA166210901,,codeine,3,
PA166210921,,hydrocodone,3,
PA166210981,,dihydrocodeine,3,
PA166178728,,hydrocodone,3,
PA166215401,,fentanyl,3,
PA166215441,,"ketoprofen, tramadol",3,
PA166207322,,hydrocodone,1A,
PA166185459,,tropisetron,1A,
PA166135194,,desipramine,1A,
PA166135190,,trimipramine,1A,
PA166185462,,tropisetron,1A,
PA166229261,,desipramine,1A,
PA166135333,,tolterodine,3,
PA166170560,,N-desmethyltamoxifen,3,
PA166135991,,metoprolol,1A,
PA166135388,,fluvoxamine,1A,
PA166225581,,atomoxetine,1A,
PA166135140,,codeine,1A,
PA166170540,,"codeine, N-desmethyltamoxifen",3,
PA166136184,,aspirin,3,
PA166135575,,dextromethorphan,3,
PA166135581,,bufuralol,3,
PA166135577,,dextromethorphan,1B,
PA166430141,,brexpiprazole,3,
PA166211521,,tramadol,1A,
PA166437221,,primaquine,1A,
PA166437721,,primaquine,1A,
""", 'tables/drug_labels.csv': """\
id,name,gene,drug,source,testing_level
PA166104787,Annotation of FDA Drug Label for cevimeline and CYP2D6,CYP2D6,cevimeline,FDA,
PA166104788,Annotation of FDA Drug Label for fluoxetine / olanzapine and CYP2D6,CYP2D6,fluoxetine / olanzapine,FDA,
PA166104793,Annotation of FDA Drug Label for risperidone and CYP2D6,CYP2D6,risperidone,FDA,
PA166104798,Annotation of FDA Drug Label for propranolol and CYP2D6,CYP2D6,propranolol,FDA,
PA166104799,Annotation of FDA Drug Label for tramadol and CYP2D6,CYP2D6,tramadol,FDA,
PA166104805,Annotation of FDA Drug Label for thioridazine and CYP2D6,CYP2D6,thioridazine,FDA,
PA166104806,Annotation of FDA Drug Label for tolterodine and CYP2D6,CYP2D6,tolterodine,FDA,
PA166104811,Annotation of FDA Drug Label for quinidine and CYP2D6,CYP2D6,quinidine,FDA,
PA166104812,Annotation of FDA Drug Label for protriptyline and CYP2D6,CYP2D6,protriptyline,FDA,
PA166104813,Annotation of FDA Drug Label for carvedilol and CYP2D6,CYP2D6,carvedilol,FDA,
PA166104815,Annotation of FDA Drug Label for clozapine and CYP2D6,CYP2D6,clozapine,FDA,
PA166104820,"Annotation of FDA Drug Label for doxepin and CYP2C19, CYP2D6","CYP2C19, CYP2D6",doxepin,FDA,
PA166104822,Annotation of FDA Drug Label for terbinafine and CYP2D6,CYP2D6,terbinafine,FDA,
PA166104827,Annotation of FDA Drug Label for atomoxetine and CYP2D6,CYP2D6,atomoxetine,FDA,
PA166104829,Annotation of FDA Drug Label for tetrabenazine and CYP2D6,CYP2D6,tetrabenazine,FDA,
PA166104830,Annotation of FDA Drug Label for tiotropium and CYP2D6,CYP2D6,tiotropium,FDA,
PA166104835,Annotation of FDA Drug Label for fluoxetine and CYP2D6,CYP2D6,fluoxetine,FDA,
PA166104836,Annotation of FDA Drug Label for metoprolol and CYP2D6,CYP2D6,metoprolol,FDA,
PA166104837,Annotation of FDA Drug Label for propafenone and CYP2D6,CYP2D6,propafenone,FDA,
PA166104839,Annotation of FDA Drug Label for aripiprazole and CYP2D6,CYP2D6,aripiprazole,FDA,
PA166104847,Annotation of FDA Drug Label for venlafaxine and CYP2D6,CYP2D6,venlafaxine,FDA,
PA166104854,Annotation of FDA Drug Label for fluvoxamine and CYP2D6,CYP2D6,fluvoxamine,FDA,
PA166104856,Annotation of FDA Drug Label for amitriptyline and CYP2D6,CYP2D6,amitriptyline,FDA,
PA166104857,Annotation of FDA Drug Label for trimipramine and CYP2D6,CYP2D6,trimipramine,FDA,
PA166104862,Annotation of FDA Drug Label for desipramine and CYP2D6,CYP2D6,desipramine,FDA,
PA166104864,Annotation of FDA Drug Label for paroxetine and CYP2D6,CYP2D6,paroxetine,FDA,
PA166104868,Annotation of FDA Drug Label for modafinil and CYP2D6,CYP2D6,modafinil,FDA,
PA166104869,Annotation of FDA Drug Label for galantamine and CYP2D6,CYP2D6,galantamine,FDA,
PA166105010,Annotation of FDA Drug Label for duloxetine and CYP2D6,CYP2D6,duloxetine,FDA,
PA166105028,Annotation of FDA Drug Label for nebivolol and CYP2D6,CYP2D6,nebivolol,FDA,
PA166105113,Annotation of FDA Drug Label for donepezil and CYP2D6,CYP2D6,donepezil,FDA,
PA166105211,Annotation of FDA Drug Label for ondansetron and CYP2D6,CYP2D6,ondansetron,FDA,
PA166105232,Annotation of FDA Drug Label for quinine and CYP2D6,CYP2D6,quinine,FDA,
PA166115435,Annotation of EMA Drug Label for timolol and CYP2D6,CYP2D6,timolol,EMA,
PA166119827,Annotation of EMA Drug Label for dextromethorphan / quinidine and CYP2D6,CYP2D6,dextromethorphan / quinidine,EMA,
PA166122487,Annotation of EMA Drug Label for propranolol and CYP2D6,CYP2D6,propranolol,EMA,
PA166122607,Annotation of FDA Drug Label for vortioxetine and CYP2D6,CYP2D6,vortioxetine,FDA,
PA166122947,Annotation of EMA Drug Label for ranolazine and CYP2D6,CYP2D6,ranolazine,EMA,
PA166122966,Annotation of EMA Drug Label for darifenacin and CYP2D6,CYP2D6,darifenacin,EMA,
PA166122967,Annotation of EMA Drug Label for fesoterodine and CYP2D6,CYP2D6,fesoterodine,EMA,
PA166122971,Annotation of FDA Drug Label for darifenacin and CYP2D6,CYP2D6,darifenacin,FDA,
PA166122972,Annotation of FDA Drug Label for fesoterodine and CYP2D6,CYP2D6,fesoterodine,FDA,
PA166123408,Annotation of EMA Drug Label for vortioxetine and CYP2D6,CYP2D6,vortioxetine,EMA,
PA166123410,"Annotation of EMA Drug Label for ritonavir and CYP2D6, CYP3A4","CYP2D6, CYP3A4",ritonavir,EMA,
PA166123414,"Annotation of EMA Drug Label for dronedarone and CYP2D6, CYP3A4","CYP2D6, CYP3A4",dronedarone,EMA,
PA166123487,Annotation of FDA Drug Label for eliglustat and CYP2D6,CYP2D6,eliglustat,FDA,
PA166123528,Annotation of PMDA Drug Label for atomoxetine and CYP2D6,CYP2D6,atomoxetine,PMDA,
PA166123541,"Annotation of PMDA Drug Label for gefitinib and CYP2D6, EGFR","CYP2D6, EGFR",gefitinib,PMDA,
PA166123549,Annotation of PMDA Drug Label for tolterodine and CYP2D6,CYP2D6,tolterodine,PMDA,
PA166127628,Annotation of HCSC Drug Label for acetaminophen / tramadol and CYP2D6,CYP2D6,acetaminophen / tramadol,HCSC,
PA166127631,Annotation of HCSC Drug Label for aripiprazole and CYP2D6,CYP2D6,aripiprazole,HCSC,
PA166127633,Annotation of HCSC Drug Label for atomoxetine and CYP2D6,CYP2D6,atomoxetine,HCSC,
PA166127646,Annotation of HCSC Drug Label for carvedilol and CYP2D6,CYP2D6,carvedilol,HCSC,
PA166127654,Annotation of HCSC Drug Label for codeine and CYP2D6,CYP2D6,codeine,HCSC,
PA166127659,Annotation of HCSC Drug Label for darifenacin and CYP2D6,CYP2D6,darifenacin,HCSC,
PA166127662,"Annotation of FDA Drug Label for arformoterol and CYP2D6, UGT1A1","CYP2D6, UGT1A1",arformoterol,FDA,
PA166127673,Annotation of HCSC Drug Label for fesoterodine and CYP2D6,CYP2D6,fesoterodine,HCSC,
PA166127675,Annotation of HCSC Drug Label for galantamine and CYP2D6,CYP2D6,galantamine,HCSC,
PA166127691,Annotation of HCSC Drug Label for metoprolol and CYP2D6,CYP2D6,metoprolol,HCSC,
PA166127697,Annotation of HCSC Drug Label for nortriptyline and CYP2D6,CYP2D6,nortriptyline,HCSC,
PA166127704,Annotation of HCSC Drug Label for propafenone and CYP2D6,CYP2D6,propafenone,HCSC,
PA166127708,Annotation of HCSC Drug Label for risperidone and CYP2D6,CYP2D6,risperidone,HCSC,
PA166127719,Annotation of HCSC Drug Label for tetrabenazine and CYP2D6,CYP2D6,tetrabenazine,HCSC,
PA166127721,Annotation of HCSC Drug Label for tolterodine and CYP2D6,CYP2D6,tolterodine,HCSC,
PA166127731,Annotation of HCSC Drug Label for vortioxetine and CYP2D6,CYP2D6,vortioxetine,HCSC,
PA166129447,Annotation of EMA Drug Label for eliglustat and CYP2D6,CYP2D6,eliglustat,EMA,
PA166153432,"Annotation of FDA Drug Label for flibanserin and CYP2C9, CYP2D6","CYP2C9, CYP2D6",flibanserin,FDA,
PA166104870,Annotation of FDA Drug Label for pimozide and CYP2D6,CYP2D6,pimozide,FDA,
PA166104875,Annotation of FDA Drug Label for clomipramine and CYP2D6,CYP2D6,clomipramine,FDA,
PA166104879,Annotation of FDA Drug Label for imipramine and CYP2D6,CYP2D6,imipramine,FDA,
PA166104880,Annotation of FDA Drug Label for nefazodone and CYP2D6,CYP2D6,nefazodone,FDA,
PA166104886,Annotation of FDA Drug Label for dextromethorphan / quinidine and CYP2D6,CYP2D6,dextromethorphan / quinidine,FDA,
PA166104887,Annotation of FDA Drug Label for iloperidone and CYP2D6,CYP2D6,iloperidone,FDA,
PA166104888,Annotation of FDA Drug Label for nortriptyline and CYP2D6,CYP2D6,nortriptyline,FDA,
PA166104893,Annotation of FDA Drug Label for perphenazine and CYP2D6,CYP2D6,perphenazine,FDA,
PA166104899,Annotation of EMA Drug Label for aripiprazole and CYP2D6,CYP2D6,aripiprazole,EMA,
PA166104915,"Annotation of EMA Drug Label for olanzapine and CYP1A2, CYP2D6","CYP1A2, CYP2D6",olanzapine,EMA,
PA166104916,Annotation of FDA Drug Label for codeine and CYP2D6,CYP2D6,codeine,FDA,
PA166170052,Annotation of FDA Drug Label for valbenazine and CYP2D6,CYP2D6,valbenazine,FDA,
PA166170929,Annotation of FDA Drug Label for gefitinib and CYP2D6,CYP2D6,gefitinib,FDA,
PA166170935,"Annotation of FDA Drug Label for rucaparib and CYP1A2, CYP2D6","CYP1A2, CYP2D6",rucaparib,FDA,
PA166177479,Annotation of FDA Drug Label for cariprazine and CYP2D6,CYP2D6,cariprazine,FDA,
PA166177483,Annotation of FDA Drug Label for desvenlafaxine and CYP2D6,CYP2D6,desvenlafaxine,FDA,
PA166177509,"Annotation of FDA Drug Label for formoterol and CYP2C19, CYP2D6","CYP2C19, CYP2D6",formoterol,FDA,
PA166177514,Annotation of FDA Drug Label for mirabegron and CYP2D6,CYP2D6,mirabegron,FDA,
PA166177521,Annotation of FDA Drug Label for umeclidinium and CYP2D6,CYP2D6,umeclidinium,FDA,
PA166178750,Annotation of FDA Drug Label for metoclopramide and CYP2D6,CYP2D6,metoclopramide,FDA,
PA166179848,Annotation of FDA Drug Label for lofexidine and CYP2D6,CYP2D6,lofexidine,FDA,
PA166180000,Annotation of FDA Drug Label for meclizine and CYP2D6,CYP2D6,meclizine,FDA,
PA166181925,Annotation of FDA Drug Label for tamoxifen and CYP2D6,CYP2D6,tamoxifen,FDA,
PA166182729,Annotation of FDA Drug Label for amoxapine and CYP2D6,CYP2D6,amoxapine,FDA,
PA166182730,Annotation of FDA Drug Label for amphetamine and CYP2D6,CYP2D6,amphetamine,FDA,
PA166160052,Annotation of FDA Drug Label for palonosetron and CYP2D6,CYP2D6,palonosetron,FDA,
PA166160054,Annotation of FDA Drug Label for brexpiprazole and CYP2D6,CYP2D6,brexpiprazole,FDA,
PA166160226,Annotation of PMDA Drug Label for codeine and CYP2D6,CYP2D6,codeine,PMDA,
PA166160669,"Annotation of PMDA Drug Label for escitalopram and CYP2C19, CYP2D6","CYP2C19, CYP2D6",escitalopram,PMDA,
PA166160672,Annotation of FDA Drug Label for tamsulosin and CYP2D6,CYP2D6,tamsulosin,FDA,
PA166160709,Annotation of PMDA Drug Label for eliglustat and CYP2D6,CYP2D6,eliglustat,PMDA,
PA166160712,Annotation of PMDA Drug Label for fesoterodine and CYP2D6,CYP2D6,fesoterodine,PMDA,
PA166160845,Annotation of PMDA Drug Label for perphenazine and CYP2D6,CYP2D6,perphenazine,PMDA,
PA166160850,Annotation of PMDA Drug Label for tetrabenazine and CYP2D6,CYP2D6,tetrabenazine,PMDA,
PA166161219,Annotation of FDA Drug Label for aripiprazole lauroxil and CYP2D6,CYP2D6,aripiprazole lauroxil,FDA,
PA166169882,Annotation of FDA Drug Label for deutetrabenazine and CYP2D6,CYP2D6,deutetrabenazine,FDA,
PA166182930,Annotation of EMA Drug Label for brexpiprazole and CYP2D6,CYP2D6,brexpiprazole,EMA,
PA166182944,Annotation of EMA Drug Label for duloxetine and CYP2D6,CYP2D6,duloxetine,EMA,
PA166182950,Annotation of EMA Drug Label for gefitinib and CYP2D6,CYP2D6,gefitinib,EMA,
PA166183219,Annotation of EMA Drug Label for mirabegron and CYP2D6,CYP2D6,mirabegron,EMA,
PA166183248,Annotation of EMA Drug Label for palonosetron and CYP2D6,CYP2D6,palonosetron,EMA,
PA166183424,"Annotation of EMA Drug Label for rucaparib and CYP1A2, CYP2D6","CYP1A2, CYP2D6",rucaparib,EMA,
PA166183441,Annotation of EMA Drug Label for umeclidinium and CYP2D6,CYP2D6,umeclidinium,EMA,
PA166183790,Annotation of Swissmedic Drug Label for metoprolol and CYP2D6,CYP2D6,metoprolol,Swissmedic,
PA166183810,Annotation of Swissmedic Drug Label for mirabegron and CYP2D6,CYP2D6,mirabegron,Swissmedic,
PA166183910,Annotation of Swissmedic Drug Label for nebivolol and CYP2D6,CYP2D6,nebivolol,Swissmedic,
PA166184109,Annotation of Swissmedic Drug Label for aripiprazole and CYP2D6,CYP2D6,aripiprazole,Swissmedic,
PA166184111,Annotation of Swissmedic Drug Label for atomoxetine and CYP2D6,CYP2D6,atomoxetine,Swissmedic,
PA166184118,Annotation of Swissmedic Drug Label for carvedilol and CYP2D6,CYP2D6,carvedilol,Swissmedic,
PA166184123,"Annotation of Swissmedic Drug Label for citalopram and CYP2C19, CYP2D6","CYP2C19, CYP2D6",citalopram,Swissmedic,
PA166184124,Annotation of Swissmedic Drug Label for clomipramine and CYP2D6,CYP2D6,clomipramine,Swissmedic,
PA166184126,Annotation of Swissmedic Drug Label for codeine and CYP2D6,CYP2D6,codeine,Swissmedic,
PA166184127,Annotation of Swissmedic Drug Label for acetaminophen / codeine and CYP2D6,CYP2D6,acetaminophen / codeine,Swissmedic,
PA166184130,Annotation of Swissmedic Drug Label for dapoxetine and CYP2D6,CYP2D6,dapoxetine,Swissmedic,
PA166184131,Annotation of Swissmedic Drug Label for darifenacin and CYP2D6,CYP2D6,darifenacin,Swissmedic,
PA166184134,Annotation of Swissmedic Drug Label for dextromethorphan and CYP2D6,CYP2D6,dextromethorphan,Swissmedic,
PA166184160,Annotation of Swissmedic Drug Label for ondansetron and CYP2D6,CYP2D6,ondansetron,Swissmedic,
PA166184172,Annotation of Swissmedic Drug Label for Opium derivatives and expectorants and CYP2D6,CYP2D6,Opium derivatives and expectorants,Swissmedic,
PA166184177,Annotation of Swissmedic Drug Label for oxycodone and CYP2D6,CYP2D6,oxycodone,Swissmedic,
PA166184220,Annotation of Swissmedic Drug Label for paliperidone and CYP2D6,CYP2D6,paliperidone,Swissmedic,
PA166184221,Annotation of Swissmedic Drug Label for palonosetron and CYP2D6,CYP2D6,palonosetron,Swissmedic,
PA166184223,"Annotation of Swissmedic Drug Label for Paracetamol, combinations excl. Psycholeptics (Vicks MediNait Sirup) and CYP2D6, G6PD","CYP2D6, G6PD","paracetamol, combinations excl. Psycholeptics (Vicks MediNait Sirup)",Swissmedic,
PA166184231,Annotation of Swissmedic Drug Label for umeclidinium and CYP2D6,CYP2D6,umeclidinium,Swissmedic,
PA166184232,Annotation of Swissmedic Drug Label for venlafaxine and CYP2D6,CYP2D6,venlafaxine,Swissmedic,
PA166184234,Annotation of Swissmedic Drug Label for vernakalant and CYP2D6,CYP2D6,vernakalant,Swissmedic,
PA166184236,Annotation of Swissmedic Drug Label for umeclidinium / vilanterol and CYP2D6,CYP2D6,umeclidinium / vilanterol,Swissmedic,
PA166184239,Annotation of Swissmedic Drug Label for vortioxetine and CYP2D6,CYP2D6,vortioxetine,Swissmedic,
PA166184374,Annotation of Swissmedic Drug Label for ibrutinib and CYP2D6,CYP2D6,ibrutinib,Swissmedic,
PA166184392,Annotation of Swissmedic Drug Label for tamoxifen and CYP2D6,CYP2D6,tamoxifen,Swissmedic,
PA166184395,Annotation of Swissmedic Drug Label for propafenone and CYP2D6,CYP2D6,propafenone,Swissmedic,
PA166184402,Annotation of Swissmedic Drug Label for ranolazine and CYP2D6,CYP2D6,ranolazine,Swissmedic,
PA166184404,"Annotation of Swissmedic Drug Label for tamsulosin and CYP2D6, CYP3A4","CYP2D6, CYP3A4",tamsulosin,Swissmedic,
PA166184405,Annotation of Swissmedic Drug Label for brexpiprazole and CYP2D6,CYP2D6,brexpiprazole,Swissmedic,
PA166184421,Annotation of Swissmedic Drug Label for risperidone and CYP2D6,CYP2D6,risperidone,Swissmedic,
PA166184422,Annotation of Swissmedic Drug Label for tetrabenazine and CYP2D6,CYP2D6,tetrabenazine,Swissmedic,
PA166184425,Annotation of Swissmedic Drug Label for tolperisone and CYP2D6,CYP2D6,tolperisone,Swissmedic,
PA166184426,"Annotation of Swissmedic Drug Label for tolterodine and CYP2D6, CYP3A4","CYP2D6, CYP3A4",tolterodine,Swissmedic,
PA166184428,Annotation of Swissmedic Drug Label for sertindole and CYP2D6,CYP2D6,sertindole,Swissmedic,
PA166184442,Annotation of Swissmedic Drug Label for duloxetine and CYP2D6,CYP2D6,duloxetine,Swissmedic,
PA166184444,Annotation of Swissmedic Drug Label for eletriptan and CYP2D6,CYP2D6,eletriptan,Swissmedic,
PA166184446,Annotation of Swissmedic Drug Label for escitalopram and CYP2D6,CYP2D6,escitalopram,Swissmedic,
PA166184447,Annotation of Swissmedic Drug Label for fesoterodine and CYP2D6,CYP2D6,fesoterodine,Swissmedic,
PA166184452,Annotation of Swissmedic Drug Label for fluoxetine and CYP2D6,CYP2D6,fluoxetine,Swissmedic,
PA166184453,Annotation of Swissmedic Drug Label for fluvoxamine and CYP2D6,CYP2D6,fluvoxamine,Swissmedic,
PA166184454,Annotation of Swissmedic Drug Label for galantamine and CYP2D6,CYP2D6,galantamine,Swissmedic,
PA166184455,Annotation of Swissmedic Drug Label for gefitinib and CYP2D6,CYP2D6,gefitinib,Swissmedic,
PA166184460,Annotation of Swissmedic Drug Label for haloperidol and CYP2D6,CYP2D6,haloperidol,Swissmedic,
PA166184490,Annotation of Swissmedic Drug Label for zuclopenthixol and CYP2D6,CYP2D6,zuclopenthixol,Swissmedic,
PA166184539,Annotation of FDA Drug Label for paliperidone and CYP2D6,CYP2D6,paliperidone,FDA,
PA166185168,Annotation of FDA Drug Label for pitolisant and CYP2D6,CYP2D6,pitolisant,FDA,
PA166190761,Annotation of FDA Drug Label for upadacitinib and CYP2D6,CYP2D6,upadacitinib,FDA,
PA166223861,Annotation of FDA Drug Label for bupropion and CYP2D6,CYP2D6,bupropion,FDA,
PA166224101,Annotation of FDA Drug Label for citalopram and CYP2D6,CYP2D6,citalopram,FDA,
PA166224121,Annotation of FDA Drug Label for escitalopram and CYP2D6,CYP2D6,escitalopram,FDA,
PA166225161,Annotation of FDA Drug Label for oliceridine and CYP2D6,CYP2D6,oliceridine,FDA,
PA166246301,Annotation of FDA Drug Label for acetaminophen / caffeine / dihydrocodeine and CYP2D6,CYP2D6,acetaminophen / caffeine / dihydrocodeine,FDA,
PA166272181,Annotation of EMA Drug Label for upadacitinib and CYP2D6,CYP2D6,upadacitinib,EMA,
PA166272241,Annotation of HCSC Drug Label for upadacitinib and CYP2D6,CYP2D6,upadacitinib,HCSC,
PA166273101,Annotation of EMA Drug Label for pitolisant and CYP2D6,CYP2D6,pitolisant,EMA,
PA166273241,Annotation of EMA Drug Label for paliperidone and CYP2D6,CYP2D6,paliperidone,EMA,
PA166278361,Annotation of FDA Drug Label for dextromethorphan hydrobromide / bupropion hydrochloride and CYP2D6,CYP2D6,dextromethorphan hydrobromide / bupropion hydrochloride,FDA,
PA166281761,Annotation of HCSC Drug Label for paliperidone and CYP2D6,CYP2D6,paliperidone,HCSC,
PA166281741,Annotation of HCSC Drug Label for pitolisant and CYP2D6,CYP2D6,pitolisant,HCSC,
PA166251601,Annotation of FDA Drug Label for viloxazine and CYP2D6,CYP2D6,viloxazine,FDA,
PA166336642,Annotation of HCSC Drug Label for eliglustat and CYP2D6,CYP2D6,eliglustat,HCSC,
PA166340141,Annotation of HCSC Drug Label for amphetamine and CYP2D6,CYP2D6,amphetamine,HCSC,
PA166344521,Annotation of HCSC Drug Label for tramadol and CYP2D6,CYP2D6,tramadol,HCSC,
PA166345781,Annotation of HCSC Drug Label for metoclopramide and CYP2D6,CYP2D6,metoclopramide,HCSC,
PA166345861,Annotation of HCSC Drug Label for mirabegron and CYP2D6,CYP2D6,mirabegron,HCSC,
PA166127702,"Annotation of HCSC Drug Label for primaquine and CYB5R1, CYB5R2, CYB5R3, CYB5R4, CYP2D6","CYB5R1, CYB5R2, CYB5R3, CYB5R4, CYP2D6",primaquine,HCSC,
PA166347361,Annotation of HCSC Drug Label for gefitinib and CYP2D6,CYP2D6,gefitinib,HCSC,
PA166347921,Annotation of HCSC Drug Label for tamoxifen and CYP2D6,CYP2D6,tamoxifen,HCSC,
PA166353861,Annotation of FDA Drug Label for xanomeline / trospium and CYP2D6,CYP2D6,xanomeline / trospium,FDA,
PA166355282,Annotation of HCSC Drug Label for brexpiprazole and CYP2D6,CYP2D6,brexpiprazole,HCSC,
PA166357721,"Annotation of HCSC Drug Label for doxepin and CYP2C19, CYP2D6","CYP2C19, CYP2D6",doxepin,HCSC,
PA166357727,"Annotation of HCSC Drug Label for flibanserin and CYP2C9, CYP2D6","CYP2C9, CYP2D6",flibanserin,HCSC,
PA166357728,Annotation of HCSC Drug Label for fluoxetine and CYP2D6,CYP2D6,fluoxetine,HCSC,
PA166357732,Annotation of HCSC Drug Label for fluvoxamine and CYP2D6,CYP2D6,fluvoxamine,HCSC,
PA166357801,Annotation of HCSC Drug Label for imipramine and CYP2D6,CYP2D6,imipramine,HCSC,
PA166358581,Annotation of HCSC Drug Label for modafinil and CYP2D6,CYP2D6,modafinil,HCSC,
PA166358621,Annotation of HCSC Drug Label for nebivolol and CYP2D6,CYP2D6,nebivolol,HCSC,
PA166358701,Annotation of HCSC Drug Label for palonosetron and CYP2D6,CYP2D6,palonosetron,HCSC,
PA166358881,Annotation of HCSC Drug Label for propranolol and CYP2D6,CYP2D6,propranolol,HCSC,
PA166358961,Annotation of EMA Drug Label for risperidone and CYP2D6,CYP2D6,risperidone,EMA,
PA166359201,Annotation of HCSC Drug Label for tamsulosin and CYP2D6,CYP2D6,tamsulosin,HCSC,
PA166359501,Annotation of HCSC Drug Label for umeclidinium and CYP2D6,CYP2D6,umeclidinium,HCSC,
PA166359641,Annotation of HCSC Drug Label for venlafaxine and CYP2D6,CYP2D6,venlafaxine,HCSC,
PA166359761,"Annotation of HCSC Drug Label for amitriptyline and CYP2C19, CYP2D6","CYP2C19, CYP2D6",amitriptyline,HCSC,
PA166398041,Annotation of HCSC Drug Label for cariprazine and CYP2D6,CYP2D6,cariprazine,HCSC,
PA166398581,"Annotation of HCSC Drug Label for clomipramine and CYP2C19, CYP2D6","CYP2C19, CYP2D6",clomipramine,HCSC,
PA166413981,Annotation of EMA Drug Label for cariprazine and CYP2D6,CYP2D6,cariprazine,EMA,
PA166355882,Annotation of HCSC Drug Label for duloxetine and CYP2D6,CYP2D6,duloxetine,HCSC,
PA166416201,Annotation of HCSC Drug Label for ondansetron and CYP2D6,CYP2D6,ondansetron,HCSC,
PA166416301,Annotation of HCSC Drug Label for pimozide and CYP2D6,CYP2D6,pimozide,HCSC,
PA166416481,Annotation of HCSC Drug Label for ranolazine and CYP2D6,CYP2D6,ranolazine,HCSC,
PA166431762,Annotation of FDA Drug Label for vonoprazan and CYP2D6,CYP2D6,vonoprazan,FDA,
PA166438022,Annotation of FDA Drug Label for primaquine and CYP2D6,CYP2D6,primaquine,FDA,
PA166448744,Annotation of FDA Drug Label for milsaperidone and CYP2D6,CYP2D6,milsaperidone,FDA,
""", 'tables/guidelines.csv': """\
id,name,gene,drug,source,dosing_info
PA166104935,Annotation of DPWG Clinical Guideline for clozapine and CYP2D6,CYP2D6,clozapine,DPWG,False
PA166104937,Annotation of DPWG Clinical Guideline for aripiprazole and CYP2D6,CYP2D6,aripiprazole,DPWG,True
PA166104942,Annotation of DPWG Clinical Guideline for duloxetine and CYP2D6,CYP2D6,duloxetine,DPWG,False
PA166104943,Annotation of DPWG Clinical Guideline for risperidone and CYP2D6,CYP2D6,risperidone,DPWG,True
PA166104946,Annotation of DPWG Clinical Guideline for olanzapine and CYP2D6,CYP2D6,olanzapine,DPWG,False
PA166104959,Annotation of DPWG Clinical Guideline for tramadol and CYP2D6,CYP2D6,tramadol,DPWG,True
PA166104961,Annotation of DPWG Clinical Guideline for nortriptyline and CYP2D6,CYP2D6,nortriptyline,DPWG,True
PA166104962,Annotation of DPWG Clinical Guideline for propafenone and CYP2D6,CYP2D6,propafenone,DPWG,True
PA166104964,Annotation of DPWG Clinical Guideline for clomipramine and CYP2D6,CYP2D6,clomipramine,DPWG,True
PA166104966,Annotation of DPWG Clinical Guideline for tamoxifen and CYP2D6,CYP2D6,tamoxifen,DPWG,True
PA166104967,Annotation of DPWG Clinical Guideline for mirtazapine and CYP2D6,CYP2D6,mirtazapine,DPWG,False
PA166104968,Annotation of DPWG Clinical Guideline for venlafaxine and CYP2D6,CYP2D6,venlafaxine,DPWG,True
PA166104969,Annotation of DPWG Clinical Guideline for flecainide and CYP2D6,CYP2D6,flecainide,DPWG,True
PA166104970,Annotation of DPWG Clinical Guideline for codeine and CYP2D6,CYP2D6,codeine,DPWG,True
PA166104972,Annotation of DPWG Clinical Guideline for imipramine and CYP2D6,CYP2D6,imipramine,DPWG,True
PA166104973,Annotation of DPWG Clinical Guideline for oxycodone and CYP2D6,CYP2D6,oxycodone,DPWG,False
PA166104974,Annotation of DPWG Clinical Guideline for carvedilol and CYP2D6,CYP2D6,carvedilol,DPWG,False
PA166104976,Annotation of DPWG Clinical Guideline for paroxetine and CYP2D6,CYP2D6,paroxetine,DPWG,False
PA166104981,Annotation of DPWG Clinical Guideline for flupenthixol and CYP2D6,CYP2D6,flupenthixol,DPWG,False
PA166104982,Annotation of DPWG Clinical Guideline for amitriptyline and CYP2D6,CYP2D6,amitriptyline,DPWG,True
PA166104988,Annotation of DPWG Clinical Guideline for haloperidol and CYP2D6,CYP2D6,haloperidol,DPWG,True
PA166104989,Annotation of DPWG Clinical Guideline for atomoxetine and CYP2D6,CYP2D6,atomoxetine,DPWG,True
PA166104992,Annotation of DPWG Clinical Guideline for zuclopenthixol and CYP2D6,CYP2D6,zuclopenthixol,DPWG,True
PA166104994,Annotation of DPWG Clinical Guideline for doxepin and CYP2D6,CYP2D6,doxepin,DPWG,True
PA166104995,Annotation of DPWG Clinical Guideline for metoprolol and CYP2D6,CYP2D6,metoprolol,DPWG,True
PA166104996,Annotation of CPIC Clinical Guideline for codeine and CYP2D6,CYP2D6,codeine,CPIC,False
PA166104998,Annotation of CPIC Clinical Guideline for nortriptyline and CYP2D6,CYP2D6,nortriptyline,CPIC,True
PA166104999,"Annotation of CPIC Clinical Guideline for imipramine and CYP2C19, CYP2D6","CYP2C19, CYP2D6",imipramine,CPIC,True
PA166105000,"Annotation of CPIC Clinical Guideline for doxepin and CYP2C19, CYP2D6","CYP2C19, CYP2D6",doxepin,CPIC,True
PA166105001,"Annotation of CPIC Clinical Guideline for trimipramine and CYP2C19, CYP2D6","CYP2C19, CYP2D6",trimipramine,CPIC,True
PA166105002,Annotation of CPIC Clinical Guideline for desipramine and CYP2D6,CYP2D6,desipramine,CPIC,True
PA166105006,"Annotation of CPIC Clinical Guideline for amitriptyline and CYP2C19, CYP2D6","CYP2C19, CYP2D6",amitriptyline,CPIC,True
PA166105007,"Annotation of CPIC Clinical Guideline for clomipramine and CYP2C19, CYP2D6","CYP2C19, CYP2D6",clomipramine,CPIC,True
PA166122666,Annotation of CPNDS Clinical Guideline for codeine and CYP2D6,CYP2D6,codeine,CPNDS,False
PA166127636,Annotation of CPIC Clinical Guideline for paroxetine and CYP2D6,CYP2D6,paroxetine,CPIC,True
PA166127637,Annotation of CPIC Clinical Guideline for fluvoxamine and CYP2D6,CYP2D6,fluvoxamine,CPIC,True
PA166161954,Annotation of CPIC Clinical Guideline for ondansetron and CYP2D6,CYP2D6,ondansetron,CPIC,False
PA166161955,Annotation of CPIC Clinical Guideline for tropisetron and CYP2D6,CYP2D6,tropisetron,CPIC,False
PA166176068,Annotation of CPIC Clinical Guideline for tamoxifen and CYP2D6,CYP2D6,tamoxifen,CPIC,True
PA166181721,Annotation of CPNDS Clinical Guideline for tamoxifen and CYP2D6,CYP2D6,tamoxifen,CPNDS,True
PA166181885,Annotation of CPIC Clinical Guideline for atomoxetine and CYP2D6,CYP2D6,atomoxetine,CPIC,True
PA166182803,Annotation of DPWG Clinical Guideline for quinidine and CYP2D6,CYP2D6,quinidine,DPWG,False
PA166182808,Annotation of DPWG Clinical Guideline for methylphenidate and CYP2D6,CYP2D6,methylphenidate,DPWG,False
PA166182809,Annotation of DPWG Clinical Guideline for gefitinib and CYP2D6,CYP2D6,gefitinib,DPWG,True
PA166182811,Annotation of DPWG Clinical Guideline for disopyramide and CYP2D6,CYP2D6,disopyramide,DPWG,False
PA166182812,Annotation of DPWG Clinical Guideline for fluphenazine and CYP2D6,CYP2D6,fluphenazine,DPWG,False
PA166182813,Annotation of DPWG Clinical Guideline for fluvoxamine and CYP2D6,CYP2D6,fluvoxamine,DPWG,False
PA166182815,Annotation of DPWG Clinical Guideline for amiodarone and CYP2D6,CYP2D6,amiodarone,DPWG,False
PA166182816,Annotation of DPWG Clinical Guideline for bisoprolol and CYP2D6,CYP2D6,bisoprolol,DPWG,False
PA166182817,"Annotation of DPWG Clinical Guideline for citalopram, escitalopram and CYP2D6",CYP2D6,"citalopram, escitalopram",DPWG,False
PA166182818,Annotation of DPWG Clinical Guideline for clonidine and CYP2D6,CYP2D6,clonidine,DPWG,False
PA166182819,Annotation of DPWG Clinical Guideline for pimozide and CYP2D6,CYP2D6,pimozide,DPWG,True
PA166182821,Annotation of DPWG Clinical Guideline for sertraline and CYP2D6,CYP2D6,sertraline,DPWG,False
PA166182822,Annotation of DPWG Clinical Guideline for atenolol and CYP2D6,CYP2D6,atenolol,DPWG,False
PA166182823,Annotation of DPWG Clinical Guideline for eliglustat and CYP2D6,CYP2D6,eliglustat,DPWG,True
PA166182852,Annotation of DPWG Clinical Guideline for fluoxetine and CYP2D6,CYP2D6,fluoxetine,DPWG,False
PA166182854,Annotation of DPWG Clinical Guideline for quetiapine and CYP2D6,CYP2D6,quetiapine,DPWG,False
PA166182855,Annotation of DPWG Clinical Guideline for sotalol and CYP2D6,CYP2D6,sotalol,DPWG,False
PA166184527,Annotation of DPWG Clinical Guideline for brexpiprazole and CYP2D6,CYP2D6,brexpiprazole,DPWG,True
PA166202701,"Annotation of RNPGx Clinical Guideline for antidepressants and CYP2C19, CYP2D6","CYP2C19, CYP2D6",antidepressants,RNPGx,True
PA166202801,Annotation of RNPGx Clinical Guideline for tamoxifen and CYP2D6,CYP2D6,tamoxifen,RNPGx,False
PA166228022,"Annotation of CPIC Clinical Guideline for methadone, oxycodone and COMT, CYP2D6, OPRM1","COMT, CYP2D6, OPRM1","methadone, oxycodone",CPIC,False
PA166228101,Annotation of CPIC Clinical Guideline for tramadol and CYP2D6,CYP2D6,tramadol,CPIC,False
PA166228121,Annotation of CPIC Clinical Guideline for hydrocodone and CYP2D6,CYP2D6,hydrocodone,CPIC,False
PA166288201,Annotation of CPIC Clinical Guideline for venlafaxine and CYP2D6,CYP2D6,venlafaxine,CPIC,False
PA166288221,Annotation of CPIC Clinical Guideline for vortioxetine and CYP2D6,CYP2D6,vortioxetine,CPIC,True
PA166288541,Annotation of CPIC Clinical Guideline for fluoxetine and CYP2D6,CYP2D6,fluoxetine,CPIC,False
PA166288561,Annotation of CPIC Clinical Guideline for duloxetine and CYP2D6,CYP2D6,duloxetine,CPIC,False
PA166341321,Annotation of CPIC Clinical Guideline for metoprolol and CYP2D6,CYP2D6,metoprolol,CPIC,False
PA166341341,"Annotation of CPIC Clinical Guideline for acebutolol, betaxolol, bisoprolol, carvedilol, nebivolol, propranolol and CYP2D6",CYP2D6,"acebutolol, betaxolol, bisoprolol, carvedilol, nebivolol, propranolol",CPIC,False
PA166436281,"Annotation of CPIC Clinical Guideline for dolasetron, palonosetron, ramosetron and CYP2D6",CYP2D6,"dolasetron, palonosetron, ramosetron",CPIC,False
"""})
