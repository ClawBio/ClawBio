"""Commands, database checks, read-length choice and output parsing (microbiome_read_profiler_tools.py).

Known-answer values come from the hand-written SYNTHETIC fixtures in tests/fixtures/ (counts
chosen by hand, see its README) and from the Bracken column layout documented in the team spec
(knowledge/microbiome-skill-spec.md, "Half 2 input"), never from the code under test.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest
from hypothesis import given
from hypothesis import strategies as st

from mrp_test_helpers import FIXTURES

BRACKEN_COLUMNS = ["name", "taxonomy_id", "taxonomy_lvl", "kraken_assigned_reads",
                   "added_reads", "new_est_reads", "fraction_total_reads"]


# ----------------------------------------------------------------- read length -> kmer_distrib

def test_available_lengths_from_database(tools, fake_db):
    assert tools.kmer_distrib_lengths(fake_db) == [100, 150]


@pytest.mark.parametrize("measured,requested,expected", [
    (151, None, 150),   # nearest
    (100, None, 100),   # exact
    (125, None, 100),   # tie 25/25 -> shorter
    (90, None, 100),
    (151, 100, 100),    # explicit request wins when its file exists
])
def test_choose_read_length(tools, measured, requested, expected):
    length, reason = tools.choose_read_length(measured, [100, 150], requested)
    assert (length, reason) == (expected, None)


def test_requested_length_without_file_is_exclusion(tools):
    assert tools.choose_read_length(151, [100, 150], 151) == (None, "no_kmer_distrib")


def test_no_kmer_distrib_files_is_exclusion(tools):
    assert tools.choose_read_length(150, [], None) == (None, "no_kmer_distrib")


def test_unknown_measured_length_is_exclusion(tools):
    assert tools.choose_read_length(None, [100], None) == (None, "read_length_unknown")


@given(st.integers(20, 400), st.lists(st.integers(25, 300), min_size=1, max_size=8, unique=True))
def test_chosen_length_is_available_and_nearest(tools, measured, available):
    length, reason = tools.choose_read_length(measured, sorted(available), None)
    assert reason is None and length in available
    assert abs(length - measured) == min(abs(a - measured) for a in available)


# ----------------------------------------------------------------- commands

def test_kraken2_command_paired_gz(tools, tmp_path):
    cmd = tools.kraken2_command(Path("/db"), 4, 0.0, [Path("a_1.fq.gz"), Path("a_2.fq.gz")],
                                paired=True, gz=True, report=tmp_path / "a.kreport")
    assert isinstance(cmd, list) and all(isinstance(x, str) for x in cmd)
    assert cmd[0] == "kraken2"
    assert cmd[cmd.index("--output") + 1] == "-"
    assert cmd[cmd.index("--confidence") + 1] == "0.0"
    assert cmd[cmd.index("--threads") + 1] == "4"
    assert "--paired" in cmd and "--gzip-compressed" in cmd
    assert cmd[-2:] == ["a_1.fq.gz", "a_2.fq.gz"]


def test_kraken2_command_single_plain(tools, tmp_path):
    cmd = tools.kraken2_command(Path("/db"), 1, 0.05, [Path("s.fastq")], paired=False, gz=False,
                                report=tmp_path / "s.kreport")
    assert "--paired" not in cmd and "--gzip-compressed" not in cmd
    assert cmd[cmd.index("--confidence") + 1] == "0.05" and cmd[-1] == "s.fastq"


def test_bracken_command(tools, tmp_path):
    cmd = tools.bracken_command(Path("/db"), tmp_path / "a.kreport", tmp_path / "a.bracken",
                                tmp_path / "a.bracken.kreport", 150, 10)
    assert cmd[0] == "bracken"
    pairs = dict(zip(cmd[1::2], cmd[2::2]))
    assert pairs["-r"] == "150" and pairs["-l"] == "S" and pairs["-t"] == "10"
    assert pairs["-o"].endswith("a.bracken") and pairs["-w"].endswith("a.bracken.kreport")


def test_no_shell_anywhere(tools):
    import inspect
    src = inspect.getsource(tools)
    assert "shell=True" not in src and "os.system" not in src


# ----------------------------------------------------------------- Kraken2 report

def test_parse_kreport_known_answer(tools):
    """fixtures/synthetic.kreport: 200 unclassified + 800 root = 1000; Homo sapiens clade 50."""
    k = tools.parse_kreport(FIXTURES / "synthetic.kreport")
    assert (k["total"], k["classified"], k["unclassified"], k["host"]) == (1000, 800, 200, 50)
    assert (k["classified_pct"], k["unclassified_pct"], k["host_pct"]) == (80.0, 20.0, 5.0)


def test_parse_kreport_minimizer_layout(tools):
    """fixtures/synthetic_minimizer.kreport (8 columns): 400 + 600 = 1000; host 300."""
    k = tools.parse_kreport(FIXTURES / "synthetic_minimizer.kreport")
    assert (k["total"], k["classified"], k["host"], k["host_pct"]) == (1000, 600, 300, 30.0)


def test_parse_kreport_without_host_row(tools, tmp_path):
    p = tmp_path / "k.kreport"
    p.write_text(" 50.00\t5\t5\tU\t0\tunclassified\n 50.00\t5\t5\tR\t1\troot\n")
    k = tools.parse_kreport(p)
    assert (k["total"], k["host"], k["host_pct"]) == (10, 0, 0.0)


def test_parse_kreport_all_zero_has_no_shares(tools, tmp_path):
    p = tmp_path / "k.kreport"
    p.write_text("  0.00\t0\t0\tU\t0\tunclassified\n")
    k = tools.parse_kreport(p)
    assert k["total"] == 0 and k["classified_pct"] is None and k["host_pct"] is None


# ----------------------------------------------------------------- Homo sapiens row

def test_host_row_removed_and_counted(tools, tmp_path):
    """fixtures/synthetic.bracken: Homo sapiens new_est_reads 50; remaining 600 + 100 = 700, so
    fractions 600/700 = 0.85714 and 100/700 = 0.14286 (5 decimals, as Bracken writes them)."""
    out = tmp_path / "clean.bracken"
    host = tools.strip_host_row(FIXTURES / "synthetic.bracken", out)
    assert host == 50
    df = pd.read_csv(out, sep="\t")
    assert list(df.columns) == BRACKEN_COLUMNS
    assert "Homo sapiens" not in set(df["name"]) and 9606 not in set(df["taxonomy_id"])
    assert dict(zip(df["name"], df["new_est_reads"])) == {"Lactobacillus crispatus": 600,
                                                          "Gardnerella vaginalis": 100}
    assert dict(zip(df["name"], df["fraction_total_reads"])) == {"Lactobacillus crispatus": 0.85714,
                                                                 "Gardnerella vaginalis": 0.14286}


def test_strip_host_output_readable_by_claw_metagenomics_parser(tools, tmp_path):
    out = tmp_path / "clean.bracken"
    tools.strip_host_row(FIXTURES / "synthetic.bracken", out)
    df = tools.parse_bracken_output(out)
    assert df["new_est_reads"].sum() == 700


def test_strip_host_without_host_row(tools, tmp_path):
    src = tmp_path / "in.bracken"
    src.write_text("\t".join(BRACKEN_COLUMNS) + "\nX\t1\tS\t5\t0\t5\t1.00000\n")
    assert tools.strip_host_row(src, tmp_path / "out.bracken") == 0


def test_strip_host_rejects_wrong_columns(tools, tmp_path):
    src = tmp_path / "bad.bracken"
    src.write_text("a\tb\n1\t2\n")
    with pytest.raises(ValueError):
        tools.strip_host_row(src, tmp_path / "out.bracken")


# ----------------------------------------------------------------- database and tools

def test_database_info(tools, fake_db):
    info = tools.database_info(fake_db)
    assert info["name"] == "k2_fake_20240101" and info["version"] == "2024-01-01"
    assert info["problems"] == [] and len(info["inspect_sha256"]) == 64
    assert info["kmer_distrib_lengths"] == [100, 150]


def test_database_without_date_is_not_stated(tools, tmp_path):
    db = tmp_path / "mydb"
    db.mkdir()
    info = tools.database_info(db)
    assert info["version"] == "not stated"
    assert {"hash.k2d", "opts.k2d", "taxo.k2d"} <= set(" ".join(info["problems"]).split())
    assert info["inspect_sha256"] is None


def test_missing_database_dir(tools, tmp_path):
    info = tools.database_info(tmp_path / "nope")
    assert info["problems"] and not info["exists"]


def test_find_tools_reports_missing(tools, monkeypatch):
    monkeypatch.setattr(tools, "which", lambda name: None)
    found = tools.find_tools()
    assert found["kraken2"]["found"] is False and found["bracken"]["found"] is False


def test_package_version_from_install_path(tools):
    assert tools.package_version_from_path("/opt/homebrew/Cellar/kraken2/2.17.2/bin/kraken2") == "2.17.2"
    assert tools.package_version_from_path("/usr/bin/kraken2") is None


@pytest.mark.parametrize("raw,expected", [
    ("Kraken version 2.17.1\nCopyright ...", "2.17.1"),
    ("Bracken v3.0.1", "3.0.1"),
    ("something else", None),
])
def test_version_parsing(tools, raw, expected):
    assert tools.parse_version(raw) == expected


# ----------------------------------------------------------------- review round 1

def test_parse_kreport_counts_species_level_taxa(tools):
    """fixtures/synthetic.kreport has 3 rows of rank S; synthetic_minimizer.kreport has 2."""
    assert tools.parse_kreport(FIXTURES / "synthetic.kreport")["species_taxa"] == 3
    assert tools.parse_kreport(FIXTURES / "synthetic_minimizer.kreport")["species_taxa"] == 2


def test_parse_kreport_garbage_number_is_value_error(tools, tmp_path):
    p = tmp_path / "k.kreport"
    p.write_text(" 50.00\tx\t5\tU\t0\tunclassified\n")
    with pytest.raises(ValueError):
        tools.parse_kreport(p)


def test_bracken_totals(tools):
    """fixtures/synthetic.bracken: 3 rows; new_est_reads 600 + 100 + 50 = 750."""
    assert tools.bracken_totals(FIXTURES / "synthetic.bracken") == (3, 750)


def test_fastp_version_parsed(tools):
    assert tools.parse_version("fastp 1.4.0") == "1.4.0"


@pytest.mark.parametrize("lengths,L,expected", [({98: 24, 150: 16}, 100, 60.0), ({150: 10}, 150, 0.0),
                                                ({}, 100, None)])
def test_reads_shorter_than(tools, lengths, L, expected):
    assert tools.reads_shorter_pct(lengths, L) == expected


@given(st.dictionaries(st.integers(1, 300), st.integers(1, 1000), max_size=10), st.integers(1, 300))
def test_reads_shorter_pct_is_a_share(tools, lengths, L):
    pct = tools.reads_shorter_pct(lengths, L)
    assert pct is None if not lengths else 0.0 <= pct <= 100.0
