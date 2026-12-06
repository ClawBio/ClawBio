"""Offline tests for the real-data runner's option handling (no network)."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import run_real_data as r  # noqa: E402


def test_1000g_codes_case_insensitive():
    assert r.resolve_ancestry("lwk") == ("1000GENOMES:phase_3:LWK", "LWK", 99)
    assert r.resolve_ancestry("EUR") == ("1000GENOMES:phase_3:EUR", "EUR", 503)


def test_middle_east_shortcut_and_gnomad_groups():
    assert r.resolve_ancestry("MID") == ("gnomADg:mid", "GNOMAD_MID", None)
    assert r.resolve_ancestry("gnomad-afr") == ("gnomADg:afr", "GNOMAD_AFR", None)
    assert r.resolve_ancestry("gnomade-sas") == ("gnomADe:sas", "GNOMADE_SAS", None)


def test_unknown_ancestry_exits_with_help():
    with pytest.raises(SystemExit, match="list-ancestries"):
        r.resolve_ancestry("QATARI")


def test_trait_ids_are_not_looked_up():
    assert r.resolve_trait("MONDO_0005010") == "MONDO_0005010"
    assert r.resolve_trait("EFO_0004611") == "EFO_0004611"


def test_defaults_resolve():
    for c in r.DEFAULT_TARGETS.split(",") + [r.DEFAULT_REFERENCE]:
        r.resolve_ancestry(c)
