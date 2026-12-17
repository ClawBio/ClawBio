"""Tests for genome-build-check.

Known-answer source for chromosome lengths (downloaded 2026-12-06, primary
chromosomes only, committed under fixtures/):
  https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes
  https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes
"""
import gzip
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL))
import genome_build_check as gbc  # noqa: E402

SCRIPT = SKILL / "genome_build_check.py"


def published(name):
    rows = (SKILL / "tests" / "fixtures" / f"{name}.primary.chrom.sizes").read_text().split("\n")
    return {c.removeprefix("chr"): int(n) for c, n in (r.split("\t") for r in rows if r)}


PUBLISHED = {"GRCh37": published("hg19"), "GRCh38": published("hg38")}


def make_vcf(path, contigs=(), records=(), meta=()):
    lines = ["##fileformat=VCFv4.2", *meta]
    lines += [f"##contig=<ID={c},length={n}>" for c, n in contigs]
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    lines += [f"{c}\t{p}\t.\tA\tG\t.\t.\t." for c, p in records]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_lengths_match_ucsc():
    assert gbc.LENGTHS == PUBLISHED


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_full_published_header_is_called(tmp_path, build):
    r = gbc.check(make_vcf(tmp_path / "a.vcf", PUBLISHED[build].items()))
    assert r["verdict"] == build


def test_gzip_input(tmp_path):
    plain = make_vcf(tmp_path / "a.vcf", [("1", PUBLISHED["GRCh38"]["1"])])
    zipped = tmp_path / "a.vcf.gz"
    zipped.write_bytes(gzip.compress(plain.read_bytes()))
    assert gbc.check(zipped)["verdict"] == "GRCh38"


def test_lengths_from_both_builds_conflict(tmp_path):
    contigs = [("1", PUBLISHED["GRCh37"]["1"]), ("2", PUBLISHED["GRCh38"]["2"])]
    assert gbc.check(make_vcf(tmp_path / "a.vcf", contigs))["verdict"] == "conflicting"


def test_one_matching_and_one_unknown_length_conflict(tmp_path):
    contigs = [("1", PUBLISHED["GRCh37"]["1"]), ("2", 12345)]
    assert gbc.check(make_vcf(tmp_path / "a.vcf", contigs))["verdict"] == "conflicting"


def test_unknown_lengths_are_indeterminate(tmp_path):
    assert gbc.check(make_vcf(tmp_path / "a.vcf", [("1", 12345)]))["verdict"] == "indeterminate"


def test_header_text_alone_is_indeterminate(tmp_path):
    vcf = make_vcf(tmp_path / "a.vcf", meta=["##reference=GRCh37.fa"])
    assert gbc.check(vcf)["verdict"] == "indeterminate"


def test_header_text_against_lengths_conflicts(tmp_path):
    vcf = make_vcf(tmp_path / "a.vcf", [("1", PUBLISHED["GRCh38"]["1"])], meta=["##reference=hg19.fa"])
    assert gbc.check(vcf)["verdict"] == "conflicting"


def test_position_past_end_rules_out_but_never_calls(tmp_path):
    pos = PUBLISHED["GRCh38"]["1"] + 2  # past GRCh38 chr1, inside GRCh37 chr1
    r = gbc.check(make_vcf(tmp_path / "a.vcf", records=[("1", pos)]))
    assert r["verdict"] == "indeterminate"
    assert r["ruled_out"] == ["GRCh38"]


def test_telomere_position_is_not_ruled_out(tmp_path):
    # VCF allows POS = length + 1 for a telomeric breakend (VCF 4.2 spec, POS).
    r = gbc.check(make_vcf(tmp_path / "a.vcf", records=[("1", PUBLISHED["GRCh38"]["1"] + 1)]))
    assert r["ruled_out"] == []


def test_mitochondrion_and_scaffolds_are_ignored(tmp_path):
    contigs = [("MT", 16569), ("GL000191.1", 106433), ("1", PUBLISHED["GRCh37"]["1"])]
    assert gbc.check(make_vcf(tmp_path / "a.vcf", contigs))["verdict"] == "GRCh37"


@pytest.mark.parametrize("text", ["hello\n", "##fileformat=VCFv4.2\n#CHROM\tPOS\n1\tabc\n"])
def test_bad_input_is_rejected(tmp_path, text):
    bad = tmp_path / "bad.vcf"
    bad.write_text(text)
    with pytest.raises(ValueError):
        gbc.check(bad)


chroms = st.sampled_from(sorted(PUBLISHED["GRCh37"]))


@settings(deadline=None, max_examples=50)
@given(
    build=st.sampled_from(["GRCh37", "GRCh38"]),
    picked=st.lists(chroms, min_size=1, max_size=5, unique=True),
    data=st.data(),
)
def test_verdict_ignores_chr_prefix_and_line_order(build, picked, data):
    records = [(c, data.draw(st.integers(1, PUBLISHED[build][c]))) for c in picked]
    with tempfile.TemporaryDirectory() as d:
        plain = make_vcf(Path(d) / "a.vcf", [(c, PUBLISHED[build][c]) for c in picked], records)
        other = make_vcf(
            Path(d) / "b.vcf",
            [(f"chr{c}", PUBLISHED[build][c]) for c in reversed(picked)],
            [(f"chr{c}", p) for c, p in reversed(records)],
        )
        assert gbc.check(plain)["verdict"] == gbc.check(other)["verdict"] == build


def run_demo(out):
    subprocess.run([sys.executable, str(SCRIPT), "--demo", "--output", str(out)], check=True)
    return out


def test_demo_snapshot(tmp_path):
    out = run_demo(tmp_path / "out")
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert {f["file"]: f["verdict"] for f in result["data"]["files"]} == {
        "synthetic_conflicting.vcf": "conflicting",
        "synthetic_grch37.vcf": "GRCh37",
        "synthetic_grch38.vcf": "GRCh38",
        "synthetic_no_contigs.vcf": "indeterminate",
    }
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "not a medical device" in report
    assert str(tmp_path) not in report
    for name in ("commands.sh", "environment.yml", "checksums.sha256"):
        assert (out / "reproducibility" / name).is_file()


def test_rerun_is_byte_identical_and_checksums_verify(tmp_path):
    a, b = run_demo(tmp_path / "a"), run_demo(tmp_path / "b")
    for rel in ("report.md", "tables/evidence.tsv", "reproducibility/checksums.sha256"):
        assert (a / rel).read_bytes() == (b / rel).read_bytes()
    for line in (a / "reproducibility" / "checksums.sha256").read_text().splitlines():
        digest, rel = line.split("  ")
        assert hashlib.sha256((a / rel).read_bytes()).hexdigest() == digest


@pytest.mark.parametrize("value", ["", ","])
def test_empty_assembly_value_does_not_crash(tmp_path, value):
    # Reported in review of ClawBio#1083: an empty assembly= made re.search() return None,
    # and .group(1) raised AttributeError, which main() does not catch.
    line = f"##contig=<ID=1,length={PUBLISHED['GRCh37']['1']},assembly={value}>"
    vcf = tmp_path / "a.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n" + line + "\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", encoding="utf-8")
    assert gbc.check(vcf)["verdict"] == "GRCh37"
    assert gbc.main(["--input", str(vcf), "--output", str(tmp_path / "out")]) == 0
