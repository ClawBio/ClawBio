"""Real-tool integration test: runs only where kraken2, bracken and $KRAKEN2_DB exist.

Loads the whole Kraken2 database into RAM (Standard-8: about 8 GB), hence `slow`.
"""
from __future__ import annotations

import json
import os
import shutil
from pathlib import Path

import pytest

_DB = os.environ.get("KRAKEN2_DB", "")
needs_tools = pytest.mark.skipif(
    not (shutil.which("kraken2") and shutil.which("bracken") and _DB and Path(_DB).is_dir()),
    reason="needs kraken2, bracken on PATH and $KRAKEN2_DB pointing to a Kraken2 database")


@pytest.mark.slow
@needs_tools
def test_demo_with_real_tools(mrp, tmp_path):
    out = tmp_path / "demo"
    # --demo ignores $KRAKEN2_DB (machine-independent demo), so the database is passed explicitly
    assert mrp.main(["--demo", "--kraken2-db", _DB, "--output", str(out)]) == 0
    res = json.loads((out / "result.json").read_text())
    assert res["status"] == "completed"
    rows = {r["sample_id"]: r for r in res["data"]["samples"]}
    assert rows["demoD"]["reason_code"] == "truncated_gzip"
    for sid in ("demoA", "demoB", "demoC"):
        # random synthetic reads: Kraken2 must have run and reported the fragments it saw
        assert rows[sid]["total_fragments"] is not None and rows[sid]["total_fragments"] > 0
        assert rows[sid]["status"] in {"profiled", "excluded"}
        # measured 5 Dec 2026 with Standard-8: random reads are never classified (SKILL.md, Demo)
        assert rows[sid]["reason_code"] == "no_reads_classified"
        if shutil.which("fastp"):
            assert rows[sid]["read_qc"] == "fastp" and rows[sid]["fragments_after_qc"] is not None
    assert res["data"]["tools"]["kraken2"]["found"] and res["data"]["tools"]["bracken"]["found"]
