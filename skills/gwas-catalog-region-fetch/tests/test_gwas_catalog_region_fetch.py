"""Unit tests for the GWAS Catalog harmonised region fetcher.

Mocks HTTP discovery and pysam.TabixFile so tests are offline.
Live smoke goes in test_live_gwas_catalog_region_fetch.py.
"""

from __future__ import annotations

import importlib.util
from unittest.mock import MagicMock, patch

import pytest
import requests

from gwas_catalog_region_fetch import (
    GWASCatalogClient,
    GWASCatalogFetchError,
    RegionVariant,
    gcst_url_base,
    harmonised_file_url,
)

from inline_snapshot import snapshot
from clawbio.common import demo_runner

needs_pysam = pytest.mark.skipif(importlib.util.find_spec("pysam") is None, reason="needs pysam (uv sync --extra region-fetch)")


@pytest.fixture(autouse=True)
def forbid_live_http(monkeypatch):
    """Every unit test must fail immediately if an HTTP call escapes its mocks."""
    def fail_request(*args, **kwargs):
        raise AssertionError("unit tests must not make live HTTP requests")
    monkeypatch.setattr("requests.sessions.Session.request", fail_request)


@pytest.fixture(autouse=True)
def offline_http_session(monkeypatch, forbid_live_http):
    """Keep real URL discovery while replacing its HTTP boundary per test."""
    session = MagicMock(spec_set=["head", "get"])
    session.head.return_value.status_code = 200
    session.get.side_effect = AssertionError("unexpected HTTP GET in unit test")
    monkeypatch.setattr("gwas_catalog_region_fetch.requests.Session", lambda: session)
    return session


# ----------------------- URL construction -----------------------


def test_gcst_url_base_buckets_correctly():
    """GCST90475990 sits in bucket GCST90475001-GCST90476000."""
    base = gcst_url_base("GCST90475990")
    assert "GCST90475001-GCST90476000" in base
    assert base.endswith("/GCST90475990/harmonised")


def test_gcst_url_base_low_accession():
    """GCST000001 sits in bucket GCST000001-GCST001000."""
    base = gcst_url_base("GCST000001")
    assert "GCST000001-GCST001000" in base


@pytest.mark.parametrize("bad", [
    "../etc/passwd",
    "GCST90475990; rm -rf /",
    "GCST",
    "90475990",
    "gcst90475990",
    "GCST 90475990",
])
def test_gcst_url_base_rejects_malformed_accession(bad):
    """Reject anything that doesn't match ^GCST\\d+$ before URL formatting."""
    with pytest.raises(ValueError):
        gcst_url_base(bad)


def test_harmonised_file_url_appends_h_tsv_gz(offline_http_session):
    url = harmonised_file_url("GCST90475990")
    assert url.endswith("GCST90475990.h.tsv.gz")
    offline_http_session.head.assert_called_once_with(url, timeout=30.0, allow_redirects=True)
    offline_http_session.get.assert_not_called()


def test_harmonised_file_url_falls_back_to_prefixed_listing(offline_http_session):
    offline_http_session.head.return_value.status_code = 404
    offline_http_session.get.side_effect = None
    filename = "12345678-GCST90475990-EFO_0001.h.tsv.gz"
    offline_http_session.get.return_value = MagicMock(
        status_code=200, text=f'<a href="{filename}">harmonised file</a>',
    )
    base = gcst_url_base("GCST90475990")
    assert harmonised_file_url("GCST90475990") == f"{base}/{filename}"
    offline_http_session.get.assert_called_once_with(f"{base}/", timeout=30.0)


def test_harmonised_file_url_reports_missing_file(offline_http_session):
    offline_http_session.head.return_value.status_code = 404
    offline_http_session.get.side_effect = None
    offline_http_session.get.return_value.status_code = 404
    with pytest.raises(GWASCatalogFetchError, match="no harmonised .h.tsv.gz found"):
        harmonised_file_url("GCST90475990")


def test_harmonised_file_url_reports_directory_connection_error(offline_http_session):
    offline_http_session.head.side_effect = requests.ConnectionError("HEAD unavailable")
    offline_http_session.get.side_effect = requests.ConnectionError("listing unavailable")
    with pytest.raises(GWASCatalogFetchError, match="could not list harmonised dir"):
        harmonised_file_url("GCST90475990")


def test_gcst_url_rejects_non_numeric_accession():
    with pytest.raises(ValueError):
        gcst_url_base("not_a_gcst")


# ----------------------- TabixFile mocking -----------------------


def _mock_tabix(rows: list[str], header_cols: list[str]):
    """Build a MagicMock standing in for pysam.TabixFile."""
    tbx = MagicMock()
    tbx.header = ["\t".join(header_cols)]
    tbx.fetch.return_value = rows
    tbx.close = MagicMock()
    return tbx


HARMONISED_HEADER = [
    "hm_variant_id", "hm_rsid", "hm_chrom", "hm_pos",
    "hm_other_allele", "hm_effect_allele",
    "hm_beta", "hm_odds_ratio",
    "hm_effect_allele_frequency", "standard_error", "p_value",
]


@needs_pysam
def test_fetch_region_parses_harmonised_rows(monkeypatch):
    rows = [
        "\t".join(["2_36910110_C_T", "rs10748691", "2", "36910110", "C", "T",
                   "-0.05", "NA", "0.32", "0.008", "1.2e-9"]),
        "\t".join(["2_36932656_A_G", "rs99999",   "2", "36932656", "A", "G",
                   "-0.04", "NA", "0.31", "0.008", "5.4e-9"]),
    ]
    tbx = _mock_tabix(rows, HARMONISED_HEADER)
    monkeypatch.setattr("pysam.TabixFile", lambda url: tbx)

    client = GWASCatalogClient()
    result = client.fetch_region(
        accession="GCST90475990", chromosome="2",
        start_bp=36_410_000, end_bp=37_410_000,
    )
    assert result.accession == "GCST90475990"
    assert result.n_variants == 2
    v0 = result.variants[0]
    assert isinstance(v0, RegionVariant)
    assert v0.variant_id == "2_36910110_C_T"
    assert v0.chromosome == "2"
    assert v0.position == 36_910_110
    assert v0.ref == "C" and v0.alt == "T"
    assert v0.beta == pytest.approx(-0.05)
    assert v0.se == pytest.approx(0.008)
    assert v0.p_value == pytest.approx(1.2e-9)
    assert v0.effect_allele_frequency == pytest.approx(0.32)
    tbx.close.assert_called_once()


@needs_pysam
def test_fetch_region_skips_rows_with_missing_essentials(monkeypatch):
    rows = [
        "\t".join(["2_36910110_C_T", "rs1", "2", "36910110", "C", "T",
                   "-0.05", "NA", "0.32", "0.008", "1.2e-9"]),
        # missing chrom -> drop
        "\t".join(["2_X_C_T", "rs2", "", "36910200", "C", "T",
                   "0.01", "NA", "0.5", "0.005", "0.1"]),
    ]
    tbx = _mock_tabix(rows, HARMONISED_HEADER)
    monkeypatch.setattr("pysam.TabixFile", lambda url: tbx)

    client = GWASCatalogClient()
    result = client.fetch_region("GCST90475990", "2", 36_410_000, 37_410_000)
    assert result.n_variants == 1


@needs_pysam
def test_fetch_region_handles_chr_prefix_retry(monkeypatch):
    """Tabix indexes can have 'chr2' or '2'; client retries with the alt form."""
    rows = ["\t".join(["2_1_C_T", "rs1", "2", "1", "C", "T",
                       "-0.05", "NA", "0.32", "0.008", "1.2e-9"])]
    tbx = _mock_tabix(rows, HARMONISED_HEADER)

    call_count = {"n": 0}

    def flaky_fetch(*args, **kwargs):
        call_count["n"] += 1
        if call_count["n"] == 1:
            raise ValueError("Could not retrieve sequence: chrom not found")
        return rows
    tbx.fetch = flaky_fetch

    monkeypatch.setattr("pysam.TabixFile", lambda url: tbx)
    client = GWASCatalogClient()
    result = client.fetch_region("GCST90475990", "2", 1, 1000)
    assert call_count["n"] == 2
    assert result.n_variants == 1


@needs_pysam
def test_fetch_region_records_release(monkeypatch):
    tbx = _mock_tabix([], HARMONISED_HEADER)
    monkeypatch.setattr("pysam.TabixFile", lambda url: tbx)
    client = GWASCatalogClient()
    result = client.fetch_region("GCST90475990", "2", 1, 1000)
    assert result.release.accession == "GCST90475990"
    assert result.release.harmonised_url.endswith("GCST90475990.h.tsv.gz")
    assert result.release.fetched_at_utc.endswith("Z")


@needs_pysam
def test_fetch_region_raises_on_unopenable_index(monkeypatch):
    def boom(url):
        raise OSError("could not open tabix index")
    monkeypatch.setattr("pysam.TabixFile", boom)

    client = GWASCatalogClient()
    with pytest.raises(GWASCatalogFetchError, match="could not open tabix index"):
        # Valid GCST format but the tabix open will fail (mocked).
        client.fetch_region("GCST99999999", "2", 1, 1000)


# ----------------------- odds-ratio studies -----------------------
# A binary-trait study can publish an odds ratio and its CI with no beta. The
# fetcher passes those through as published and never synthesises a beta.


def test_normalise_row_or_only_passes_or_ci_through_beta_stays_none():
    from gwas_catalog_region_fetch import _normalise_row
    row = {
        "chromosome": "1", "base_pair_location": "12345",
        "other_allele": "C", "effect_allele": "T",
        "odds_ratio": "2.0", "ci_lower": "1.5", "ci_upper": "2.7",
        "p_value": "1e-8", "effect_allele_frequency": "0.2",
    }
    v = _normalise_row(row)
    assert isinstance(v, RegionVariant)
    assert v.beta is None and v.se is None
    assert v.odds_ratio == pytest.approx(2.0)
    assert v.ci_lower == pytest.approx(1.5)
    assert v.ci_upper == pytest.approx(2.7)
    assert v.p_value == pytest.approx(1e-8)


def test_normalise_row_native_beta_row_has_no_ci():
    from gwas_catalog_region_fetch import _normalise_row
    row = {
        "chromosome": "1", "base_pair_location": "12345",
        "other_allele": "C", "effect_allele": "T",
        "beta": "-0.05", "standard_error": "0.008", "p_value": "1e-9",
    }
    v = _normalise_row(row)
    assert v.beta == pytest.approx(-0.05)
    assert v.odds_ratio is None
    assert v.ci_lower is None and v.ci_upper is None


def test_normalise_row_reads_hm_prefixed_ci():
    from gwas_catalog_region_fetch import _normalise_row
    row = {
        "hm_chrom": "2", "hm_pos": "500", "hm_other_allele": "A", "hm_effect_allele": "G",
        "hm_odds_ratio": "1.3", "hm_ci_lower": "1.1", "hm_ci_upper": "1.5", "p_value": "1e-4",
    }
    v = _normalise_row(row)
    assert v.odds_ratio == pytest.approx(1.3)
    assert v.ci_lower == pytest.approx(1.1)
    assert v.ci_upper == pytest.approx(1.5)
    assert v.beta is None


_OR_HEADER = [
    "chromosome", "base_pair_location", "other_allele", "effect_allele",
    "odds_ratio", "ci_lower", "ci_upper", "p_value", "effect_allele_frequency",
]
_OR_ROWS = [
    "\t".join(["1", "100", "C", "T", "2.0", "1.5", "2.7", "1e-8", "0.2"]),
    "\t".join(["1", "200", "A", "G", "1.5", "1.2", "1.9", "5e-6", "0.3"]),
]


@needs_pysam
def test_fetch_region_exposes_or_ci_without_deriving_a_beta(monkeypatch):
    tbx = _mock_tabix(_OR_ROWS, _OR_HEADER)
    monkeypatch.setattr("pysam.TabixFile", lambda url: tbx)
    result = GWASCatalogClient().fetch_region("GCST90475990", "1", 1, 1_000)
    assert result.n_variants == 2
    assert all(v.beta is None for v in result.variants)
    assert [(v.ci_lower, v.ci_upper) for v in result.variants] == [(1.5, 2.7), (1.2, 1.9)]
    assert not any("log(OR)" in n for n in result.notes)


@needs_pysam
def test_cached_window_keeps_the_ci(monkeypatch, tmp_path):
    """A window served from the cache carries the same CI bounds as a fresh fetch."""
    from gwas_catalog_region_fetch import _fetch_with_cache
    tbx = _mock_tabix(_OR_ROWS, _OR_HEADER)
    monkeypatch.setattr("pysam.TabixFile", lambda url: tbx)
    cfg = {"accession": "GCST90475990", "chromosome": "1", "start_bp": 1, "end_bp": 1_000}
    fresh = _fetch_with_cache(client=GWASCatalogClient(), cfg=cfg, cache_dir=tmp_path)

    def must_not_fetch(url):
        raise AssertionError("served from cache, so no tabix open is expected")
    monkeypatch.setattr("pysam.TabixFile", must_not_fetch)
    cached = _fetch_with_cache(client=GWASCatalogClient(), cfg=cfg, cache_dir=tmp_path)
    assert [(v.ci_lower, v.ci_upper) for v in cached.variants] == \
        [(v.ci_lower, v.ci_upper) for v in fresh.variants]


@needs_pysam
def test_cache_entry_from_before_the_ci_fields_is_not_served(monkeypatch, tmp_path):
    """An entry under the previous key (written without CI bounds) is ignored."""
    from gwas_catalog_region_fetch import _fetch_with_cache
    (tmp_path / "GCST90475990__chr1_1_1000.json").write_text("not json")
    tbx = _mock_tabix(_OR_ROWS, _OR_HEADER)
    monkeypatch.setattr("pysam.TabixFile", lambda url: tbx)
    cfg = {"accession": "GCST90475990", "chromosome": "1", "start_bp": 1, "end_bp": 1_000}
    result = _fetch_with_cache(client=GWASCatalogClient(), cfg=cfg, cache_dir=tmp_path)
    assert result.variants[0].ci_lower == pytest.approx(1.5)


def test_canonical_tsv_carries_the_odds_ratio_and_ci(tmp_path):
    """The TSV written for downstream tools keeps OR + CI, so an OR-only study is not
    reduced to p-values when the file is the next tool's input. The odds ratio is written
    at full precision (ln(OR) of an OR near 1 would drift under 6 significant digits), and
    a CI is written only beside an odds ratio."""
    from gwas_catalog_region_fetch import GWASCatalogRelease, RegionResult, _write_canonical_tsv

    or_row = RegionVariant(
        variant_id="1_100_C_T", chromosome="1", position=100, ref="C", alt="T",
        beta=None, se=None, p_value=1e-6, odds_ratio=1.000123456789,
        effect_allele_frequency=0.3, ci_lower=1.03, ci_upper=1.07,
    )
    beta_row = RegionVariant(
        variant_id="1_200_A_G", chromosome="1", position=200, ref="A", alt="G",
        beta=0.02, se=0.01, p_value=1e-3, odds_ratio=None, effect_allele_frequency=0.4,
        ci_lower=0.01, ci_upper=0.03,
    )
    result = RegionResult(
        accession="GCST0001", chromosome="1", region_start_bp=1, region_end_bp=300,
        n_variants=2, variants=[or_row, beta_row],
        release=GWASCatalogRelease(
            accession="GCST0001", harmonised_url="x", fetched_at_utc="2026-01-01T00:00:00Z",
        ),
    )
    out = tmp_path / "slice.tsv"
    _write_canonical_tsv(result, out)

    rows = [ln.split("\t") for ln in out.read_text().splitlines() if not ln.startswith("#")]
    header, body = rows[0], {r[0]: dict(zip(rows[0], r)) for r in rows[1:]}
    assert {"odds_ratio", "ci_lower", "ci_upper"} <= set(header)
    assert body["1_100_C_T"]["beta"] == ""
    assert (body["1_100_C_T"]["odds_ratio"], body["1_100_C_T"]["ci_lower"],
            body["1_100_C_T"]["ci_upper"]) == ("1.000123456789", "1.03", "1.07")
    assert (body["1_200_A_G"]["odds_ratio"], body["1_200_A_G"]["ci_lower"],
            body["1_200_A_G"]["ci_upper"]) == ("", "", "")


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("gwas-catalog-region-fetch", tmp_path) == snapshot({'manifest.yaml': """\
skill: gwas-catalog-region-fetch
version: 0.2.1
accession: GCST90269602
region:
  chromosome: '1'
  start_bp: 108774968
  end_bp: 109774968
n_variants: 5117
release:
  accession: GCST90269602
  harmonised_url: https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90269001-GCST90270000/GCST90269602/harmonised/GCST90269602.h.tsv.gz
  harmoniser_version: null
  fetched_at_utc: '<TIMESTAMP>'
outputs:
  variants_tsv: variants.tsv
""", 'report.md': """\
# gwas-catalog-region-fetch report

- **Study accession:** `GCST90269602`
- **Region:** chr1:108,774,968-109,774,968
- **Variants returned:** 5117
- **Source URL:** https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90269001-GCST90270000/GCST90269602/harmonised/GCST90269602.h.tsv.gz
- **Output TSV:** variants.tsv
"""})
