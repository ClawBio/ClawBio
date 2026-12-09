"""Live smoke test for gwas-lookup: every source answers for rs3798220.

The offline suite runs on pre-fetched fixtures, so it cannot see an upstream
API changing its schema (Open Targets, HTTP 400) or retiring (eQTL Catalogue,
HTTP 410). This test can. Gated by @pytest.mark.network and RUN_LIVE_TESTS=1 so
the offline suite stays network-free.

Run locally with:
    RUN_LIVE_TESTS=1 pytest skills/gwas-lookup/tests/test_live_gwas_lookup.py
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import gwas_lookup  # noqa: E402

pytestmark = pytest.mark.network


@pytest.mark.skipif(
    os.getenv("RUN_LIVE_TESTS") != "1",
    reason="live tests gated on RUN_LIVE_TESTS=1",
)
def test_live_every_source_answers(tmp_path) -> None:
    gwas_lookup.run_lookup("rs3798220", tmp_path / "out", use_cache=False, make_figures=False)
    summary = json.loads((tmp_path / "out" / "result.json").read_text())["summary"]
    assert summary["apis_failed"] == {}, summary["apis_failed"]
    assert summary["total_phewas_finngen"] > 0


@pytest.mark.skipif(
    os.getenv("RUN_LIVE_TESTS") != "1",
    reason="live tests gated on RUN_LIVE_TESTS=1",
)
def test_live_finngen_returns_rows() -> None:
    from gwas_lookup_api import finngen

    result = finngen.get_phewas("6", 160540105, "T", "C", use_cache=False)
    assert result["status"] == "ok", result
    assert result["total_associations"] > 0
    assert result["associations"][0]["num_cases"] is not None
    assert result["associations"][0]["num_controls"] is not None
