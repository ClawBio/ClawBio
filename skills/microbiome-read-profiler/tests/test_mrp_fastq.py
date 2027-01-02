"""FASTQ discovery, pairing, integrity and interleaving (microbiome_read_profiler_fastq.py)."""
from __future__ import annotations

import gzip
import random

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from mrp_test_helpers import pair_records, write_fastq


# ----------------------------------------------------------------- discovery and pairing

@pytest.mark.parametrize("r1,r2,sid", [
    ("A_R1.fastq.gz", "A_R2.fastq.gz", "A"),
    ("B_1.fq", "B_2.fq", "B"),
    ("C_R1.fq.gz", "C_R2.fq.gz", "C"),
    ("D_S1_L001_R1_001.fastq.gz", "D_S1_L001_R2_001.fastq.gz", "D_S1_L001"),
    ("E_1.fastq", "E_2.fastq", "E"),
])
def test_paired_naming_patterns(fq, tmp_path, r1, r2, sid):
    a, b = pair_records(3)
    write_fastq(tmp_path / r1, a)
    write_fastq(tmp_path / r2, b)
    samples = fq.discover(fq.list_fastq(tmp_path))
    assert [(s.sample_id, s.layout, [p.name for p in s.files]) for s in samples] == [(sid, "paired", [r1, r2])]


def test_non_fastq_dotfiles_and_subdirs_ignored(fq, tmp_path):
    a, b = pair_records(2)
    write_fastq(tmp_path / "S_R1.fastq", a)
    write_fastq(tmp_path / "S_R2.fastq", b)
    (tmp_path / "notes.txt").write_text("x")
    (tmp_path / "._S_R1.fastq").write_text("mac resource fork")
    (tmp_path / "sub").mkdir()
    write_fastq(tmp_path / "sub" / "T.fastq", a)
    assert [p.name for p in fq.list_fastq(tmp_path)] == ["S_R1.fastq", "S_R2.fastq"]


def test_lone_mate_is_excluded_not_single_end(fq, tmp_path):
    a, _ = pair_records(2)
    write_fastq(tmp_path / "X_1.fastq", a)
    (s,) = fq.discover(fq.list_fastq(tmp_path))
    assert s.sample_id == "X" and s.problem == "mate_missing"


def test_single_file_without_mate_suffix_is_unpaired_candidate(fq, tmp_path):
    a, _ = pair_records(2)
    write_fastq(tmp_path / "solo.fastq.gz", a)
    (s,) = fq.discover(fq.list_fastq(tmp_path))
    assert (s.sample_id, s.layout, s.problem) == ("solo", "single_file", None)


def test_duplicate_sample_id_excluded(fq, tmp_path):
    a, _ = pair_records(2)
    write_fastq(tmp_path / "dup.fastq", a)
    write_fastq(tmp_path / "dup.fq.gz", a)
    samples = fq.discover(fq.list_fastq(tmp_path))
    assert {s.problem for s in samples} == {"duplicate_sample_id"}


@settings(deadline=None, max_examples=30)
@given(st.permutations(["A_R1.fastq", "A_R2.fastq", "B_1.fq.gz", "B_2.fq.gz", "C.fastq", "D_2.fq"]))
def test_discovery_does_not_depend_on_input_order(fq, tmp_path_factory, names):
    d = tmp_path_factory.mktemp("order")
    for n in names:
        (d / n).write_bytes(b"")
    paths = [d / n for n in names]
    expected = fq.discover(sorted(paths))
    got = fq.discover(paths)
    assert [(s.sample_id, s.layout, s.files, s.problem) for s in got] == \
           [(s.sample_id, s.layout, s.files, s.problem) for s in expected]


# ----------------------------------------------------------------- integrity

def test_gzip_detected_by_magic_bytes(fq, tmp_path):
    a, _ = pair_records(1)
    write_fastq(tmp_path / "x.fastq", a, gz=True)  # gzip content, misleading name
    write_fastq(tmp_path / "y.fastq.gz", a, gz=False)
    assert fq.is_gzip(tmp_path / "x.fastq") and not fq.is_gzip(tmp_path / "y.fastq.gz")


def test_scan_counts_records_and_lengths(fq, tmp_path):
    p = write_fastq(tmp_path / "s.fastq", [("a", "ACGT" * 25), ("b", "ACGT" * 25), ("c", "ACG")])
    res = fq.scan_file(p)
    assert res.ok and res.records == 3 and res.lengths == {100: 2, 3: 1}


def test_truncated_gzip_is_excluded_with_reason(fq, tmp_path):
    a, _ = pair_records(2000)
    full = write_fastq(tmp_path / "full.fastq.gz", a)
    cut = tmp_path / "cut.fastq.gz"
    cut.write_bytes(full.read_bytes()[: full.stat().st_size // 2])
    res = fq.scan_file(cut)
    assert not res.ok and res.reason == "truncated_gzip"
    assert 0 < res.records < 2000  # the readable part is counted, never profiled


def test_incomplete_last_record_is_truncated_fastq(fq, tmp_path):
    p = tmp_path / "t.fastq"
    p.write_text("@a\nACGT\n+\nIIII\n@b\nACGT\n")
    res = fq.scan_file(p)
    assert not res.ok and res.reason == "truncated_fastq"


def test_malformed_record_detected(fq, tmp_path):
    p = tmp_path / "m.fastq"
    p.write_text("@a\nACGT\n+\nIII\n")  # quality shorter than sequence
    assert fq.scan_file(p).reason == "malformed_fastq"


def test_empty_file_is_excluded(fq, tmp_path):
    p = tmp_path / "e.fastq"
    p.write_text("")
    assert fq.scan_file(p).reason == "empty_fastq"


def test_pair_with_different_counts_excluded(fq, tmp_path):
    a, b = pair_records(5)
    write_fastq(tmp_path / "P_R1.fastq", a)
    write_fastq(tmp_path / "P_R2.fastq", b[:4])
    res = fq.scan_pair(tmp_path / "P_R1.fastq", tmp_path / "P_R2.fastq")
    assert not res.ok and res.reason == "mate_count_mismatch"


def test_pair_with_different_ids_excluded(fq, tmp_path):
    a, b = pair_records(3)
    b[1] = ("zzz/2", b[1][1])
    write_fastq(tmp_path / "P_R1.fastq", a)
    write_fastq(tmp_path / "P_R2.fastq", b)
    assert fq.scan_pair(tmp_path / "P_R1.fastq", tmp_path / "P_R2.fastq").reason == "mate_id_mismatch"


@pytest.mark.parametrize("header,expected", [
    # made-up header in the shape of an SRA download of a NovaSeq run (no real run, instrument or flowcell)
    (b"@SRR00000001.1 A00000:1:HXXXXXXXX:1:1101:1000:1000 length=151", "SRR00000001.1"),
    (b"@read7/1", "read7"),
    (b"@read7/2", "read7"),
    (b"@M00123:1:000:1:1:1:1 1:N:0:1", "M00123:1:000:1:1:1:1"),
])
def test_read_id_normalisation(fq, header, expected):
    assert fq.normalise_read_id(header) == expected


# ----------------------------------------------------------------- interleaved

def _interleave_records(n):
    a, b = pair_records(n)
    return [x for pair in zip(a, b) for x in pair]


def test_interleaved_detected(fq, tmp_path):
    p = write_fastq(tmp_path / "il.fastq.gz", _interleave_records(10))
    assert fq.detect_interleaved(p)


def test_single_end_not_interleaved(fq, tmp_path):
    p = write_fastq(tmp_path / "se.fastq", [(f"r{i}", "ACGT") for i in range(10)])
    assert not fq.detect_interleaved(p)


def test_sra_style_interleaved_detected(fq, tmp_path):
    """fastq-dump interleaving repeats the same ID (no /1 /2) for both mates (seen 5 Dec 2026)."""
    recs = []
    for i in range(1, 6):
        recs += [(f"SRR1.{i} x length=4", "ACGT"), (f"SRR1.{i} x length=4", "TTTT")]
    assert fq.detect_interleaved(write_fastq(tmp_path / "sra.fastq", recs))


def test_interleaved_scan_rejects_odd_count(fq, tmp_path):
    recs = _interleave_records(4)[:-1]
    res = fq.scan_interleaved(write_fastq(tmp_path / "odd.fastq", recs))
    assert not res.ok and res.reason == "mate_count_mismatch"


_seq = st.text(alphabet="ACGT", min_size=1, max_size=30)


@settings(deadline=None, max_examples=40)
@given(st.lists(st.tuples(_seq, _seq), min_size=1, max_size=15), st.booleans())
def test_deinterleave_then_interleave_round_trips(fq, tmp_path_factory, pairs, gz):
    d = tmp_path_factory.mktemp("rt")
    recs = []
    for i, (s1, s2) in enumerate(pairs):
        recs += [(f"q{i}/1", s1), (f"q{i}/2", s2)]
    src = write_fastq(d / ("in.fastq.gz" if gz else "in.fastq"), recs)
    n = fq.deinterleave(src, d / "o_1.fastq", d / "o_2.fastq")
    assert n == len(pairs)
    fq.interleave(d / "o_1.fastq", d / "o_2.fastq", d / "back.fastq")
    original = gzip.decompress(src.read_bytes()) if gz else src.read_bytes()
    assert (d / "back.fastq").read_bytes() == original


# ----------------------------------------------------------------- read length

def test_modal_length_ties_go_to_longer_count_then_shorter_length(fq):
    assert fq.modal_length({150: 10, 151: 30, 100: 5}) == 151
    assert fq.modal_length({100: 5, 150: 5}) == 100
    assert fq.modal_length({}) is None


def test_modal_length_is_order_independent(fq):
    items = [(100, 3), (150, 7), (151, 7)]
    for _ in range(5):
        random.Random(1).shuffle(items)
        assert fq.modal_length(dict(items)) == 150


# ----------------------------------------------------------------- review round 1

def test_fasta_named_fastq_is_malformed_not_truncated(fq, tmp_path):
    p = tmp_path / "x.fastq"
    p.write_text(">seq1\nACGTACGT\n>seq2\nACGT\n>seq3\nAC\n")
    res = fq.scan_file(p)
    assert not res.ok and res.reason == fq.MALFORMED_FASTQ
    assert "not a FASTQ record" in res.detail


def test_vcf_named_fastq_is_malformed(fq, tmp_path):
    p = tmp_path / "x.fq"
    p.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\n")
    assert fq.scan_file(p).reason == fq.MALFORMED_FASTQ


def test_placeholder_quality_detected(fq, tmp_path):
    same = write_fastq(tmp_path / "same.fastq", [(f"r{i}", "ACGT" * 10) for i in range(30)])
    varied = write_fastq(tmp_path / "varied.fastq", [(f"r{i}", "ACGT" * 10) for i in range(30)], qual_chars="I?")
    assert fq.quality_is_placeholder([same]) is True
    assert fq.quality_is_placeholder([varied]) is False
    assert fq.quality_is_placeholder([same, varied]) is False


def test_length_counts_over_files(fq, tmp_path):
    a = write_fastq(tmp_path / "a.fastq", [("r1", "A" * 10), ("r2", "A" * 12)])
    b = write_fastq(tmp_path / "b.fastq", [("r1", "A" * 10)])
    assert fq.length_counts([a, b]) == {10: 2, 12: 1}


def test_quality_characters_distinct_sorted(fq, tmp_path):
    """Binned NovaSeq-style qualities use a few characters (here F, : and ,); sorted by ASCII code."""
    binned = write_fastq(tmp_path / "b.fastq", [(f"r{i}", "ACGT" * 10) for i in range(30)], qual_chars="F:,")
    same = write_fastq(tmp_path / "s.fastq", [(f"r{i}", "ACGT" * 10) for i in range(30)])
    assert fq.quality_characters([binned]) == ",:F"
    assert fq.quality_characters([same]) == "I"
    assert fq.quality_characters([same, binned]) == ",:FI"


def test_quality_characters_unreadable_file_is_empty(fq, tmp_path):
    p = tmp_path / "x.fq"
    p.write_text("not a fastq\n")
    assert fq.quality_characters([p]) == ""
