"""Tests for the bam-to-fastq skill.

Unit tests build tiny BAMs in tmp_path with samtools and need samtools and
bedtools on PATH; they skip when either is missing.
"""

from __future__ import annotations

import gzip
import json
import random
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from clawbio.common import demo_runner
from hypothesis import given
from inline_snapshot import snapshot
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL_DIR))

import bam_to_fastq as b

needs_tools = pytest.mark.skipif(
    not (shutil.which("samtools") and shutil.which("bedtools")),
    reason="samtools and bedtools are required",
)

HEADER = "@HD\tVN:1.6\tSO:{so}\n@SQ\tSN:c1\tLN:1000\n"


def make_bam(path: Path, records: list[str], so: str = "coordinate") -> Path:
    sam = path.with_suffix(".sam")
    sam.write_text(HEADER.format(so=so) + "\n".join(records) + "\n")
    subprocess.run(["samtools", "view", "-b", "-o", str(path), str(sam)], check=True)
    return path


def pair(name: str, p1: int, p2: int) -> list[str]:
    return [
        f"{name}\t99\tc1\t{p1}\t60\t4M\t=\t{p2}\t44\tACGT\tIIII",
        f"{name}\t147\tc1\t{p2}\t60\t4M\t=\t{p1}\t-44\tTTGA\tIIII",
    ]


def coord_sorted_pairs(n: int = 3) -> list[str]:
    recs = []
    for i in range(n):
        recs += pair(f"r{i}", 10 + i * 5, 100 + i * 5)
    return sorted(recs, key=lambda r: int(r.split("\t")[3]))


def read_names(path: Path) -> list[str]:
    with gzip.open(path, "rt") as fh:
        return [line.split()[0] for i, line in enumerate(fh) if i % 4 == 0]


COMP = str.maketrans("ACGT", "TGCA")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def tagged_pairs(n: int = 1000, seed: int = 7) -> tuple[list[str], dict]:
    """n name-sorted pairs carrying BC/RG/NM tags, plus the expected FASTQ reads.

    The R2 mate is flag 147 (reverse strand), so its FASTQ read is the reverse
    complement of the SAM sequence, with the quality string reversed.
    """
    rng = random.Random(seed)
    recs, expected = [], {}
    for i in range(n):
        name = f"p{i:04d}"
        s1 = "".join(rng.choice("ACGT") for _ in range(20))
        s2 = "".join(rng.choice("ACGT") for _ in range(20))
        q1 = "".join(rng.choice("5I#?") for _ in range(20))
        q2 = "".join(rng.choice("5I#?") for _ in range(20))
        p1, p2 = 100 + i * 10, 300 + i * 10
        bc = f"BC:Z:ACGT{i % 4}"
        recs.append(f"{name}\t99\tc1\t{p1}\t60\t20M\t=\t{p2}\t120\t{s1}\t{q1}\t{bc}\tRG:Z:g1\tNM:i:0")
        recs.append(f"{name}\t147\tc1\t{p2}\t60\t20M\t=\t{p1}\t-120\t{s2}\t{q2}\t{bc}\tRG:Z:g1\tNM:i:1")
        expected[name] = {"r1": (s1, q1), "r2": (revcomp(s2), q2[::-1]), "bc": bc}
    return recs, expected


def tagged_bam(tmp_path: Path, n: int = 1000, so: str = "queryname") -> tuple[Path, dict]:
    recs, expected = tagged_pairs(n)
    if so == "coordinate":
        recs = sorted(recs, key=lambda r: int(r.split("\t")[3]))
    return make_bam(tmp_path / "tagged.bam", recs, so=so), expected


def strip_tags(src: Path, dst: Path) -> Path:
    """Copy a BAM keeping only the 11 mandatory SAM columns (no optional tags)."""
    sam = subprocess.run(["samtools", "view", "-h", str(src)],
                         capture_output=True, text=True, check=True).stdout
    kept = [ln if ln.startswith("@") else "\t".join(ln.split("\t")[:11])
            for ln in sam.splitlines()]
    sam_path = dst.with_suffix(".sam")
    sam_path.write_text("\n".join(kept) + "\n")
    subprocess.run(["samtools", "view", "-b", "-o", str(dst), str(sam_path)], check=True)
    return dst


def fastq_records(path: Path) -> list[tuple[str, str, str]]:
    """(header line without '@', sequence, quality) for every record."""
    with gzip.open(path, "rt") as fh:
        lines = fh.read().splitlines()
    return [(lines[i][1:], lines[i + 1], lines[i + 3]) for i in range(0, len(lines), 4)]


@needs_tools
class TestPaired:
    def test_name_sort_converts_and_counts(self, tmp_path):
        bam = make_bam(tmp_path / "s.bam", coord_sorted_pairs())
        res = b.convert(bam, tmp_path / "out", paired=True, name_sort=True)
        assert res["counts"] == {"input_bam": 6, "name_sorted_bam": 6, "fastq": [3, 3]}
        r1, r2 = (tmp_path / "out" / "fastq" / f"s_R{i}.fastq.gz" for i in (1, 2))
        # fastq_names drops '@', comments and only a trailing /1 or /2, so read
        # names that end in a digit (r1, r2) stay intact
        names1, names2 = list(b.fastq_names(r1)), list(b.fastq_names(r2))
        assert names1 == names2 == ["r0", "r1", "r2"]

    def test_coordinate_sorted_without_name_sort_is_rejected(self, tmp_path):
        bam = make_bam(tmp_path / "s.bam", coord_sorted_pairs())
        with pytest.raises(b.BamToFastqError, match="not name-sorted"):
            b.convert(bam, tmp_path / "out", paired=True)
        assert not list((tmp_path / "out" / "fastq").glob("*.fastq.gz"))

    def test_name_sorted_bam_passes_sort_check(self, tmp_path):
        recs = pair("a", 10, 20) + pair("b", 12, 22)
        bam = make_bam(tmp_path / "s.bam", recs, so="queryname")
        res = b.convert(bam, tmp_path / "out", paired=True)
        assert res["sort_check"]["grouped"] is True
        assert res["counts"]["fastq"] == [2, 2]

    def test_odd_record_count_rejected(self, tmp_path):
        bam = make_bam(tmp_path / "s.bam", pair("a", 10, 20) + [pair("b", 12, 22)[0]],
                       so="queryname")
        with pytest.raises(b.BamToFastqError, match="odd primary record count"):
            b.convert(bam, tmp_path / "out", paired=True)

    def test_secondary_alignments_not_counted(self, tmp_path):
        recs = pair("a", 10, 20) + ["a\t355\tc1\t30\t0\t4M\t=\t20\t0\tACGT\tIIII"]
        bam = make_bam(tmp_path / "s.bam", recs, so="queryname")
        assert b.count_bam(bam) == 2


@needs_tools
class TestSingleEnd:
    def records(self):
        return [
            "s1\t0\tc1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII",
            "s2\t16\tc1\t20\t60\t4M\t*\t0\t0\tACGT\tIIII",
        ]

    def test_each_read_written_once(self, tmp_path):
        bam = make_bam(tmp_path / "se.bam", self.records())
        res = b.convert(bam, tmp_path / "out")
        assert res["tool"] == "samtools fastq"
        assert res["counts"]["fastq"] == [2]
        assert len(read_names(tmp_path / "out" / "fastq" / "se.fastq.gz")) == 2

    def test_paired_bam_without_paired_flag_fails_count_check(self, tmp_path):
        bam = make_bam(tmp_path / "s.bam", coord_sorted_pairs(1))
        with pytest.raises(b.BamToFastqError, match="count mismatch"):
            b.convert(bam, tmp_path / "out")
        assert not list((tmp_path / "out" / "fastq").glob("*.fastq.gz"))


@needs_tools
class TestSafety:
    def test_refuses_to_overwrite(self, tmp_path):
        bam = make_bam(tmp_path / "se.bam", TestSingleEnd().records())
        b.convert(bam, tmp_path / "out")
        with pytest.raises(b.BamToFastqError, match="refusing to overwrite"):
            b.convert(bam, tmp_path / "out")

    def test_missing_input(self, tmp_path):
        with pytest.raises(b.BamToFastqError, match="input not found"):
            b.convert(tmp_path / "nope.bam", tmp_path / "out")

    def test_no_scratch_left_behind(self, tmp_path):
        bam = make_bam(tmp_path / "se.bam", TestSingleEnd().records())
        b.convert(bam, tmp_path / "out")
        assert not list((tmp_path / "out").glob(".tmp-*"))

    def test_output_is_byte_reproducible(self, tmp_path):
        bam = make_bam(tmp_path / "s.bam", coord_sorted_pairs())
        a = b.convert(bam, tmp_path / "o1", paired=True, name_sort=True)
        c = b.convert(bam, tmp_path / "o2", paired=True, name_sort=True)
        assert [f["sha256"] for f in a["files"]] == [f["sha256"] for f in c["files"]]


@needs_tools
class TestSupplementary:
    """Supplementary and secondary records never reach the FASTQ, on any path."""

    def bam_with_supplementary(self, tmp_path, so="queryname"):
        """Per name: supplementary and secondary records sort before the primary pair.

        bedtools keeps the first record of a name as R1, so an unfiltered
        supplementary record (flag 0x800, still marked first-in-pair) would
        replace the real R1.
        """
        recs = []
        for i in range(3):
            recs += [
                f"r{i}\t2115\tc1\t{500 + i}\t60\t4M\t=\t{100 + i}\t0\tGGGG\tJJJJ\tBC:Z:AAAA",
                f"r{i}\t355\tc1\t{600 + i}\t0\t4M\t=\t{100 + i}\t0\tCCCC\tKKKK\tBC:Z:AAAA",
                f"r{i}\t99\tc1\t{10 + i}\t60\t4M\t=\t{100 + i}\t44\tACGT\tIIII\tBC:Z:AAAA",
                f"r{i}\t147\tc1\t{100 + i}\t60\t4M\t=\t{10 + i}\t-44\tTTGA\tIIII\tBC:Z:AAAA",
            ]
        return make_bam(tmp_path / "supp.bam", recs, so=so)

    def check(self, out_dir):
        r1 = fastq_records(out_dir / "fastq" / "supp_R1.fastq.gz")
        r2 = fastq_records(out_dir / "fastq" / "supp_R2.fastq.gz")
        assert len(r1) == len(r2) == 3
        assert {(s, q) for _, s, q in r1} == {("ACGT", "IIII")}
        assert {(s, q) for _, s, q in r2} == {("TCAA", "IIII")}

    @needs_tools
    def test_default_paired_path_drops_supplementary_and_secondary(self, tmp_path):
        bam = self.bam_with_supplementary(tmp_path)
        b.convert(bam, tmp_path / "out", paired=True)
        self.check(tmp_path / "out")

    @needs_tools
    def test_tags_paired_path_drops_supplementary_and_secondary(self, tmp_path):
        bam = self.bam_with_supplementary(tmp_path)
        b.convert(bam, tmp_path / "out", paired=True, tags=True)
        self.check(tmp_path / "out")


@needs_tools
class TestTags:
    """--tags keeps the SAM tags in the FASTQ headers of every output file."""

    def check_reads(self, out_dir: Path, expected: dict, prefix="tagged"):
        r1 = fastq_records(out_dir / "fastq" / f"{prefix}_R1.fastq.gz")
        r2 = fastq_records(out_dir / "fastq" / f"{prefix}_R2.fastq.gz")
        assert len(r1) == len(r2) == len(expected)
        for (h1, seq1, q1), (h2, seq2, q2) in zip(r1, r2):
            name = re.sub(r"/[12]$", "", h1.split("\t")[0])
            assert name == re.sub(r"/[12]$", "", h2.split("\t")[0])
            exp = expected[name]
            # tags present on both ends, in the header
            assert exp["bc"] in h1.split("\t")[1:] and exp["bc"] in h2.split("\t")[1:]
            assert "RG:Z:g1" in h1.split("\t") and "RG:Z:g1" in h2.split("\t")
            # R1 and R2 are the real mate reads, not tag-derived copies
            assert (seq1, q1) == exp["r1"]
            assert (seq2, q2) == exp["r2"]

    def test_paired_tags_in_both_headers_1000_pairs(self, tmp_path):
        bam, expected = tagged_bam(tmp_path)
        res = b.convert(bam, tmp_path / "out", paired=True, tags=True)
        assert res["counts"]["fastq"] == [1000, 1000]
        assert res["tool"] == "samtools fastq"
        self.check_reads(tmp_path / "out", expected)

    def test_paired_tags_with_name_sort_on_coordinate_sorted_bam(self, tmp_path):
        bam, expected = tagged_bam(tmp_path, so="coordinate")
        res = b.convert(bam, tmp_path / "out", paired=True, tags=True, name_sort=True)
        assert res["counts"] == {"input_bam": 2000, "name_sorted_bam": 2000, "fastq": [1000, 1000]}
        self.check_reads(tmp_path / "out", expected)

    def test_paired_tags_output_is_byte_reproducible(self, tmp_path):
        bam, _ = tagged_bam(tmp_path, n=50)
        a = b.convert(bam, tmp_path / "o1", paired=True, tags=True)
        c = b.convert(bam, tmp_path / "o2", paired=True, tags=True)
        assert [f["sha256"] for f in a["files"]] == [f["sha256"] for f in c["files"]]

    def test_paired_without_tags_flag_keeps_headers_clean(self, tmp_path):
        bam, _ = tagged_bam(tmp_path, n=50)
        res = b.convert(bam, tmp_path / "out", paired=True)
        assert res["tool"] == "bedtools bamtofastq"
        for i in (1, 2):
            for header, _, _ in fastq_records(tmp_path / "out" / "fastq" / f"tagged_R{i}.fastq.gz"):
                assert "\t" not in header and "BC:Z" not in header

    def test_single_end_tags_still_work(self, tmp_path):
        bam = make_bam(tmp_path / "se.bam", [
            "s1\t0\tc1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tBC:Z:AAAA",
            "s2\t0\tc1\t20\t60\t4M\t*\t0\t0\tACGT\tIIII\tBC:Z:CCCC",
        ])
        b.convert(bam, tmp_path / "out", tags=True)
        headers = [h for h, _, _ in fastq_records(tmp_path / "out" / "fastq" / "se.fastq.gz")]
        assert [h.split("\t")[1] for h in headers] == ["BC:Z:AAAA", "BC:Z:CCCC"]

    def test_paired_tags_on_bam_without_tags_fails_loudly_1000_pairs(self, tmp_path):
        tagged, _ = tagged_bam(tmp_path)
        bare = strip_tags(tagged, tmp_path / "bare.bam")
        assert b.count_bam(bare) == 2000
        with pytest.raises(b.BamToFastqError, match="no SAM tags"):
            b.convert(bare, tmp_path / "out", paired=True, tags=True)
        assert not list((tmp_path / "out" / "fastq").glob("*.fastq.gz"))
        assert not list((tmp_path / "out").glob(".tmp-*"))

    def test_single_end_tags_on_bam_without_tags_fails_loudly(self, tmp_path):
        bam = make_bam(tmp_path / "se.bam", TestSingleEnd().records())
        with pytest.raises(b.BamToFastqError, match="no SAM tags"):
            b.convert(bam, tmp_path / "out", tags=True)
        assert not list((tmp_path / "out" / "fastq").glob("*.fastq.gz"))

    def test_bam_without_tags_converts_when_tags_not_requested(self, tmp_path):
        tagged, _ = tagged_bam(tmp_path, n=50)
        bare = strip_tags(tagged, tmp_path / "bare.bam")
        res = b.convert(bare, tmp_path / "out", paired=True)
        assert res["counts"]["fastq"] == [50, 50]

    def test_cli_records_tags_flag_and_reports_error_exit_code(self, tmp_path, capsys):
        tagged, _ = tagged_bam(tmp_path, n=20)
        assert b.main(["--input", str(tagged), "--output", str(tmp_path / "ok"),
                       "--paired", "--tags"]) == 0
        assert "--tags" in (tmp_path / "ok" / "reproducibility" / "commands.sh").read_text()
        bare = strip_tags(tagged, tmp_path / "bare.bam")
        assert b.main(["--input", str(bare), "--output", str(tmp_path / "bad"),
                       "--paired", "--tags"]) == 1
        assert "no SAM tags" in capsys.readouterr().err
        assert not (tmp_path / "bad" / "result.json").exists()


@needs_tools
class TestPairedBamWithoutPairedFlag:
    """A paired BAM run single-end must fail the count check and leave nothing."""

    def test_1000_pairs_fail_count_check_and_leave_no_output(self, tmp_path):
        bam, _ = tagged_bam(tmp_path)
        with pytest.raises(b.BamToFastqError, match="A paired BAM needs --paired"):
            b.convert(bam, tmp_path / "out")
        assert not list((tmp_path / "out" / "fastq").glob("*"))
        assert not list((tmp_path / "out").glob(".tmp-*"))

    def test_with_tags_still_fails_count_check(self, tmp_path):
        bam, _ = tagged_bam(tmp_path, n=50)
        with pytest.raises(b.BamToFastqError, match="count mismatch"):
            b.convert(bam, tmp_path / "out", tags=True)

    def test_cli_exit_code_and_message(self, tmp_path, capsys):
        bam, _ = tagged_bam(tmp_path, n=20)
        assert b.main(["--input", str(bam), "--output", str(tmp_path / "out")]) == 1
        assert "--paired" in capsys.readouterr().err
        assert not (tmp_path / "out" / "result.json").exists()

    def test_stray_reads_are_not_buffered_in_memory(self, tmp_path, monkeypatch):
        """samtools fastq writes unplaceable reads to stdout; that stream goes to a file."""
        bam, _ = tagged_bam(tmp_path, n=20)
        seen = []
        real_run = subprocess.run

        def spy(cmd, *a, **kw):
            if cmd[:2] == ["samtools", "fastq"]:
                seen.append(kw)
            return real_run(cmd, *a, **kw)

        monkeypatch.setattr(b.subprocess, "run", spy)
        with pytest.raises(b.BamToFastqError):
            b.convert(bam, tmp_path / "out")
        assert seen, "samtools fastq was not invoked"
        for kw in seen:
            assert not kw.get("capture_output")
            assert kw.get("stdout") not in (None, subprocess.PIPE)


class TestHelpers:
    def test_fastq_names_normalises(self, tmp_path):
        fq = tmp_path / "x.fastq"
        fq.write_text("@r1/1 comment\nA\n+\nI\n@r2\nC\n+\nI\n")
        assert list(b.fastq_names(fq)) == ["r1", "r2"]

    def test_pair_name_mismatch_detected(self, tmp_path):
        r1, r2 = tmp_path / "1.fastq", tmp_path / "2.fastq"
        r1.write_text("@a/1\nA\n+\nI\n")
        r2.write_text("@b/2\nA\n+\nI\n")
        with pytest.raises(b.BamToFastqError, match="names differ"):
            b.check_pair_names(r1, r2)


class TestProperties:
    """Property tests for the FASTQ name parser."""

    name = st.text(
        alphabet=st.characters(min_codepoint=33, max_codepoint=126, blacklist_characters="@/"),
        min_size=1, max_size=40,
    )

    @given(name=name, mate=st.sampled_from(["", "/1", "/2"]),
           comment=st.sampled_from(["", " 1:N:0:ACGT", " BC:Z:AAA"]))
    def test_mate_suffix_and_comment_never_change_the_key(self, tmp_path_factory, name, mate, comment):
        fq = tmp_path_factory.mktemp("fq") / "x.fastq"
        fq.write_text(f"@{name}{mate}{comment}\nA\n+\nI\n")
        assert list(b.fastq_names(fq)) == [name]

    @given(n=st.integers(min_value=0, max_value=50))
    def test_record_count_matches_records_written(self, tmp_path_factory, n):
        fq = tmp_path_factory.mktemp("fq") / "x.fastq"
        fq.write_text("".join(f"@r{i}/1\nA\n+\nI\n" for i in range(n)))
        assert b.count_fastq(fq) == n

    tag_field = st.builds(
        lambda t, ty, v: f"{t}:{ty}:{v}",
        st.from_regex(r"[A-Za-z][A-Za-z0-9]", fullmatch=True),
        st.sampled_from(list("AifZHB")),
        st.text(alphabet=st.characters(min_codepoint=33, max_codepoint=126, blacklist_characters="@\t"), max_size=10),
    )

    @given(name=name, fields=st.lists(tag_field, min_size=1, max_size=4))
    def test_any_header_with_a_tag_field_is_detected(self, name, fields):
        assert b.header_has_sam_tags("\t".join([name, *fields]))

    @given(name=name, comment=st.sampled_from(["", " 1:N:0:ACGT", " BC:Z:AAA"]),
           mate=st.sampled_from(["", "/1", "/2"]))
    def test_header_without_tab_separated_fields_is_never_tagged(self, name, comment, mate):
        # a space-separated comment (Illumina style) is not a SAM tag column
        assert not b.header_has_sam_tags(f"{name}{mate}{comment}")


@needs_tools
class TestDemoContract:
    """The demo must produce every file SKILL.md's Output Structure promises."""

    def test_demo_outputs(self, tmp_path):
        rc = b.main(["--demo", "--output", str(tmp_path / "demo")])
        assert rc == 0
        out = tmp_path / "demo"
        for rel in ["report.md", "result.json", "fastq/synthetic_demo_R1.fastq.gz",
                    "fastq/synthetic_demo_R2.fastq.gz", "reproducibility/commands.sh",
                    "reproducibility/environment.yml", "reproducibility/checksums.sha256"]:
            assert (out / rel).is_file(), rel
        result = json.loads((out / "result.json").read_text())
        assert result["counts"]["fastq"] == [40, 40]
        assert "not a medical device" in (out / "report.md").read_text()


@needs_tools
def test_demo_outputs_do_not_depend_on_the_checkout_path_or_scratch_name(tmp_path):
    first = demo_runner.demo_outputs("bam-to-fastq", tmp_path / "a")
    second = demo_runner.demo_outputs("bam-to-fastq", tmp_path / "b")
    assert first == second
    assert ".tmp-" not in first["result.json"]
    assert str(SKILL_DIR) not in first["result.json"]


def normalise_versions(outputs: dict[str, str]) -> dict[str, str]:
    """Tool versions differ between machines; the snapshot pins everything else."""
    return {k: re.sub(r"(samtools|bedtools)( v?|\": \")\d+(\.\d+)+", r"\1\2<VERSION>", v)
            for k, v in outputs.items()}


# Pins the demo's outputs (AGENTS.md "Demo snapshot tests"). A change that moves a demo value
# fails here; refresh with `pytest skills/bam-to-fastq/tests -m demo_snapshot --inline-snapshot=fix`.
@needs_tools
@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    outputs = normalise_versions(demo_runner.demo_outputs("bam-to-fastq", tmp_path))
    assert outputs == snapshot({"report.md": """\
# bam-to-fastq Report

**Date**: <TIMESTAMP>
**Input**: `skills/bam-to-fastq/examples/synthetic_demo.bam`
**Tool**: bedtools bamtofastq (samtools <VERSION>, bedtools <VERSION>)
**Layout**: paired-end

## Read-count checks

| Step | Count |
|------|------:|
| Input BAM (primary records) | 80 |
| After name sort | 80 |
| FASTQ records written | 40 + 40 |

Result: **PASS** (the counts above agree).

- Sort check: name-sorted first with `samtools sort -n`
- Pair-name check: R1/R2 read names match for every record

## Output

| File | Reads |
|------|------:|
| `fastq/synthetic_demo_R1.fastq.gz` | 40 |
| `fastq/synthetic_demo_R2.fastq.gz` | 40 |

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", "result.json": """\
{
  "skill": "bam-to-fastq",
  "generated_at": "<TIMESTAMP>",
  "input": "skills/bam-to-fastq/examples/synthetic_demo.bam",
  "paired": true,
  "tool": "bedtools bamtofastq",
  "tool_versions": {
    "samtools": "<VERSION>",
    "bedtools": "<VERSION>"
  },
  "name_sorted_first": true,
  "sort_check": null,
  "counts": {
    "input_bam": 80,
    "name_sorted_bam": 80,
    "fastq": [
      40,
      40
    ]
  },
  "commands": [
    "samtools sort -n -o <scratch>/namesorted.bam skills/bam-to-fastq/examples/synthetic_demo.bam",
    "bedtools bamtofastq -i <scratch>/primary.bam -fq <scratch>/R1.fastq -fq2 <scratch>/R2.fastq"
  ],
  "files": [
    {
      "output": "fastq/synthetic_demo_R1.fastq.gz",
      "reads": 40,
      "sha256": "bd09fea1bedbb92d6f77584524803e83b048708c78e5409a4398d77a3ee62573"
    },
    {
      "output": "fastq/synthetic_demo_R2.fastq.gz",
      "reads": 40,
      "sha256": "fa588a3948e3793a7e750eaa931caa58b647f1a2fb5b115b4763ccd1595c1df1"
    }
  ],
  "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
}
"""})
