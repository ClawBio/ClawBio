"""fastp read-QC step (microbiome_read_profiler_fastp.py and its use in the main script).

Known answers come from the hand-written SYNTHETIC fixture `fixtures/synthetic_fastp.json` and
from the real fastp 1.4.0 JSON over the synthetic demo pair (`fixtures/fastp_1.4.0_demoA_real.json`,
see fixtures/README.md). Defaults are fastp's own (`fastp --help`, 1.4.0; science-critic ruling 6 in
.claude/handover/reviews/science_microbiome-read-profiler_r1.json).
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

from mrp_test_helpers import DEMO, FIXTURES, FakeRunner, pair_records, write_fastq

needs_fastp = pytest.mark.skipif(shutil.which("fastp") is None, reason="needs fastp on PATH")


def _run(mrp, *args) -> int:
    return mrp.main([str(a) for a in args])


def _result(out: Path) -> dict:
    return json.loads((out / "result.json").read_text())


@pytest.fixture
def reads150(tmp_path) -> Path:
    """20 pairs of 150 bp reads with varied quality characters (not placeholders)."""
    d = tmp_path / "reads150"
    d.mkdir()
    r1, r2 = pair_records(20, length=152)
    r1 = [(rid, seq[:150]) for rid, seq in r1]
    r2 = [(rid, seq[:150]) for rid, seq in r2]
    write_fastq(d / "S1_R1.fastq.gz", r1, qual_chars="I?5+")
    write_fastq(d / "S1_R2.fastq.gz", r2, qual_chars="I?5+")
    return d


# ----------------------------------------------------------------- command

def test_paired_command_uses_fastp_defaults_only(mrp, tmp_path):
    f = mrp.fastp
    i1, i2, o1, o2 = (tmp_path / n for n in ("a_1.fq", "a_2.fq", "o_1.fq", "o_2.fq"))
    cmd = f.fastp_command([i1, i2], [o1, o2], tmp_path / "a.json", tmp_path / "a.html", threads=2)
    assert cmd == ["fastp", "-i", str(i1), "-I", str(i2), "-o", str(o1), "-O", str(o2),
                   "-j", str(tmp_path / "a.json"), "-h", str(tmp_path / "a.html"), "-w", "2"]
    for flag in ("-g", "--trim_poly_g", "-2", "--detect_adapter_for_pe", "-D", "--dedup", "-5", "--cut_front",
                 "-3", "--cut_tail", "-y", "--low_complexity_filter", "-l", "--length_required", "-A", "-Q"):
        assert flag not in cmd


def test_single_end_command(mrp, tmp_path):
    cmd = mrp.fastp.fastp_command([tmp_path / "s.fq"], [tmp_path / "o.fq"], tmp_path / "j", tmp_path / "h", 1)
    assert "-I" not in cmd and "-O" not in cmd and cmd[1:5] == ["-i", str(tmp_path / "s.fq"), "-o",
                                                               str(tmp_path / "o.fq")]


# ----------------------------------------------------------------- JSON

def test_parse_synthetic_json_known_answer(mrp):
    """fixtures/synthetic_fastp.json: 2000 -> 1800 reads = 1000 -> 900 pairs (90.00%);
    mean length (150+148)/2 = 149 before, (140+138)/2 = 139 after."""
    r = mrp.fastp.parse_fastp_json(FIXTURES / "synthetic_fastp.json", paired=True)
    assert (r["fragments_before"], r["fragments_after"], r["passing_pct"]) == (1000, 900, 90.0)
    assert (r["mean_length_before"], r["mean_length_after"]) == (149.0, 139.0)
    assert r["fastp_version"] == "1.4.0"
    assert (r["low_quality_reads"], r["too_many_N_reads"], r["too_short_reads"]) == (150, 10, 40)


def test_parse_real_fastp_json_layout(mrp):
    """Real fastp 1.4.0 over demoA (200 synthetic pairs of 100 bp, nothing filtered)."""
    r = mrp.fastp.parse_fastp_json(FIXTURES / "fastp_1.4.0_demoA_real.json", paired=True)
    assert (r["fragments_before"], r["fragments_after"], r["passing_pct"]) == (200, 200, 100.0)
    assert (r["mean_length_before"], r["mean_length_after"]) == (100.0, 100.0)


def test_parse_json_missing_summary_is_value_error(mrp, tmp_path):
    p = tmp_path / "bad.json"
    p.write_text("{\"x\": 1}")
    with pytest.raises(ValueError):
        mrp.fastp.parse_fastp_json(p, paired=True)


def test_kept_json_has_no_absolute_paths(mrp, tmp_path):
    dst = tmp_path / "S1.json"
    mrp.fastp.write_scrubbed_json(FIXTURES / "synthetic_fastp.json", dst)
    text = dst.read_text()
    assert "/home/someone" not in text and "/tmp/x" not in text
    assert "S1_R1.fastq.gz" in json.loads(text)["command"]


def test_settings_record_labels(mrp):
    rows = {r["setting"]: r for r in mrp.fastp.settings_record(threads=4)}
    assert all(r["label"] in {"fastp default", "set by this skill"} for r in rows.values())
    assert rows["deduplication"]["value"] == "off" and rows["deduplication"]["label"] == "fastp default"
    assert rows["length_required"]["value"] == "15" and "proposed default" in rows["length_required"]["note"]
    assert rows["detect_adapter_for_pe"]["value"] == "off" and "proposed default" in rows["detect_adapter_for_pe"]["note"]
    assert rows["trim_poly_g"]["label"] == "fastp default" and "proposed default" in rows["trim_poly_g"]["note"]
    assert rows["qualified_quality_phred"]["value"] == "15"
    assert rows["unqualified_percent_limit"]["value"] == "40"
    assert rows["n_base_limit"]["value"] == "5"
    assert rows["threads"]["value"] == "4" and rows["threads"]["label"] == "set by this skill"
    for off in ("cut_front", "cut_tail", "low_complexity_filter"):
        assert rows[off]["value"] == "off" and rows[off]["label"] == "fastp default"


# ----------------------------------------------------------------- in the run (faked tools)

def test_fastp_runs_before_kraken2_on_trimmed_reads(mrp, fake_tools_fastp, fake_db, reads150, tmp_path):
    fake_tools_fastp.fastp_trim = (12, 98)  # 12 of 20 records per mate cut to 98 bp
    out = tmp_path / "o"
    assert _run(mrp, "--input", reads150, "--kraken2-db", fake_db, "--output", out, "--threads", 2) == 0
    order = [c["cmd"][0] for c in fake_tools_fastp.calls]
    assert order == ["fastp", "kraken2", "bracken"]
    fp = fake_tools_fastp.calls[0]["cmd"]
    k = fake_tools_fastp.calls[1]["cmd"]
    reads = k[k.index("--output") + 2:]
    assert reads == [fp[fp.index("-o") + 1], fp[fp.index("-O") + 1]]
    assert "--paired" in k and "--gzip-compressed" not in k
    (row,) = _result(out)["data"]["samples"]
    assert row["read_qc"] == "fastp"
    # synthetic_fastp.json known answers
    assert (row["fragments_before_qc"], row["fragments_after_qc"], row["fragments_passing_qc_pct"]) == (1000, 900, 90.0)
    assert (row["mean_length_before_qc"], row["mean_length_after_qc"]) == (149.0, 139.0)
    # trimmed reads: 24 of 40 reads are 98 bp -> most common 98 -> nearest kmer_distrib 100 (not 150);
    # 24 of 40 reads are shorter than 100 = 60.00%
    assert row["read_length_after_qc"] == 98 and row["read_length_bracken"] == 100
    assert row["kmer_distrib"] == "database100mers.kmer_distrib"
    assert row["reads_shorter_than_kmer_distrib_pct"] == 60.0
    b = fake_tools_fastp.calls[2]["cmd"]
    assert b[b.index("-r") + 1] == "100"
    assert row["deduplicated"] is False and row["quality_placeholder"] is False
    # read names "r0/1": not a fastp instrument prefix (src/evaluator.cpp), so polyG trimming was not enabled
    assert row["polyg_trimming"].startswith("not enabled: first read name starts with @r0/")


def test_fastp_json_kept_checksummed_html_and_temp_removed(mrp, fake_tools_fastp, fake_db, reads150, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", reads150, "--kraken2-db", fake_db, "--output", out)
    assert (out / "fastp" / "S1.json").is_file()
    assert "/home/someone" not in (out / "fastp" / "S1.json").read_text()
    labels = (out / "reproducibility" / "checksums.sha256").read_text()
    assert "fastp/S1.json" in labels
    assert not list(out.rglob("*.html")) or [p.name for p in out.rglob("*.html")] == ["report.html"]
    assert not [p for p in out.iterdir() if p.name.startswith(".tmp")]
    assert not list(out.rglob("*.fastq"))


def test_report_states_fastp_and_not_deduplicated(mrp, fake_tools_fastp, fake_db, reads150, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", reads150, "--kraken2-db", fake_db, "--output", out)
    md = (out / "report.md").read_text()
    assert "Not deduplicated" in md
    assert "fastp default" in md and "set by this skill" in md
    assert "Hostile host-read removal not run" in md
    res = _result(out)
    assert res["data"]["read_qc"]["status"] == "run"
    assert {r["label"] for r in res["data"]["read_qc"]["settings"]} == {"fastp default", "set by this skill"}
    assert res["data"]["tools"]["fastp"]["found"] and res["data"]["tools"]["fastp"]["version"] == "1.4.0"


def test_fastp_missing_profiles_raw_reads(mrp, fake_tools, fake_db, reads150, tmp_path):
    out = tmp_path / "o"
    assert _run(mrp, "--input", reads150, "--kraken2-db", fake_db, "--output", out) == 0
    assert [c["cmd"][0] for c in fake_tools.calls] == ["kraken2", "bracken"]
    k = fake_tools.calls[0]["cmd"]
    assert "--gzip-compressed" in k
    (row,) = _result(out)["data"]["samples"]
    assert row["read_qc"] == "not run: fastp not found" and row["fragments_after_qc"] is None
    assert "read QC (fastp) not run: fastp not found" in (out / "report.md").read_text()


def test_skip_fastp_flag(mrp, fake_tools_fastp, fake_db, reads150, tmp_path):
    out = tmp_path / "o"
    assert _run(mrp, "--input", reads150, "--kraken2-db", fake_db, "--output", out, "--skip-fastp") == 0
    assert "fastp" not in [c["cmd"][0] for c in fake_tools_fastp.calls]
    (row,) = _result(out)["data"]["samples"]
    assert row["read_qc"] == "not run: --skip-fastp"
    assert "read QC (fastp) not run: --skip-fastp" in (out / "report.md").read_text()


def test_fastp_failure_excludes_sample_and_cleans_temp(mrp, tools, fake_tools_fastp, fake_db, reads150, tmp_path,
                                                       monkeypatch):
    runner = FakeRunner(fastp_fails=True)
    monkeypatch.setattr(tools, "run_command", runner)
    out = tmp_path / "o"
    assert _run(mrp, "--input", reads150, "--kraken2-db", fake_db, "--output", out) == 1
    (row,) = _result(out)["data"]["samples"]
    assert row["status"] == "excluded" and row["reason_code"] == "fastp_failed"
    assert [c["cmd"][0] for c in runner.calls] == ["fastp"]
    assert not [p for p in out.iterdir() if p.name.startswith(".tmp")]
    assert _result(out)["summary"]["excluded_fastp_failed"] == 1


def test_placeholder_qualities_flagged(mrp, fake_tools_fastp, fake_db, paired_dir, tmp_path):
    """paired_dir reads have quality 'I' at every base: a placeholder string, as in SRA Lite files."""
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    (row,) = _result(out)["data"]["samples"]
    assert row["quality_placeholder"] is True
    assert _result(out)["summary"]["quality_placeholder_samples"] == 1
    assert ("S1: quality scores are placeholders: quality filtering is not meaningful for this sample"
            in _result(out)["data"]["warnings"])
    md = (out / "report.md").read_text()  # no warning block: the Limitations bullet and the QC table say it
    assert "Where quality scores are placeholders, fastp's quality filter is not meaningful." in md
    assert "| placeholder |" in md


def test_check_prints_planned_fastp_command(mrp, fake_tools_fastp, fake_db, reads150, tmp_path, capsys):
    assert _run(mrp, "--input", reads150, "--kraken2-db", fake_db, "--output", tmp_path / "o", "--check") == 0
    printed = capsys.readouterr().out
    assert "fastp -i" in printed and "kraken2 --db" in printed
    assert not fake_tools_fastp.calls


def test_interleaved_input_fed_to_fastp_as_pairs(mrp, fake_tools_fastp, fake_db, tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    a, b = pair_records(10)
    write_fastq(reads / "IL.fastq.gz", [x for p in zip(a, b) for x in p], qual_chars="I?")
    out = tmp_path / "o"
    assert _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", out) == 0
    fp = fake_tools_fastp.calls[0]["cmd"]
    assert fp[0] == "fastp" and "-I" in fp and "--interleaved_in" not in fp
    assert not [p for p in out.iterdir() if p.name.startswith(".tmp")]


def test_single_end_through_fastp(mrp, fake_tools_fastp, fake_db, tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    write_fastq(reads / "SE.fastq", [(f"r{i}", "ACGT" * 25) for i in range(10)], qual_chars="I?")
    out = tmp_path / "o"
    _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", out)
    fp = fake_tools_fastp.calls[0]["cmd"]
    assert "-I" not in fp
    k = fake_tools_fastp.calls[1]["cmd"]
    assert "--paired" not in k


def test_read_qc_gates_name_their_counts(mrp, fake_tools_fastp, fake_db, reads150, tmp_path):
    """synthetic.bracken keeps 600 + 100 = 700 non-host reads: under the 50,000 warn-only gate."""
    out = tmp_path / "o"
    assert _run(mrp, "--input", reads150, "--kraken2-db", fake_db, "--output", out) == 0  # warn-only
    res = _result(out)
    (row,) = res["data"]["samples"]
    assert row["bracken_reads_after_host_removal"] == 700 and row["low_reads_warning"] is True
    assert row["status"] == "profiled"
    gates = {g["gate"]: g for g in res["data"]["qc_gates"]}
    assert gates["too few reads"]["threshold"] == 50000
    assert "Bracken reads after host removal" in gates["too few reads"]["count_used"]
    assert gates["mostly human"]["threshold"] == 90.0
    assert "Kraken2 estimate" in gates["mostly human"]["count_used"]
    assert all("warn-only" in g["action"] and "proposed default" in g["status"] for g in gates.values())
    assert res["summary"]["low_reads_warning_samples"] == 1


# ----------------------------------------------------------------- real tool

@needs_fastp
def test_real_fastp_on_demo_pair(mrp, tmp_path):
    """Runs the installed fastp on the SYNTHETIC demo pair (200 pairs, 100 bp): nothing is filtered."""
    f = mrp.fastp
    o1, o2 = tmp_path / "o_1.fastq", tmp_path / "o_2.fastq"
    cmd = f.fastp_command([DEMO / "demoA_R1.fastq.gz", DEMO / "demoA_R2.fastq.gz"], [o1, o2],
                          tmp_path / "a.json", tmp_path / "a.html", threads=1)
    mrp.tools.run_command(cmd, "fastp demoA", critical=True)
    r = f.parse_fastp_json(tmp_path / "a.json", paired=True)
    assert (r["fragments_before"], r["fragments_after"]) == (200, 200)
    assert mrp.fq.scan_pair(o1, o2).records == 200


# ----------------------------------------------------------------- polyG auto-detection (round-2 science review)

@pytest.mark.parametrize("first_name,enabled,prefix", [
    # fastp src/evaluator.cpp, Evaluator::isTwoColorSystem (master, read 5 Dec 2026): polyG trimming is
    # switched on only when the first read name of R1 starts with one of these instrument prefixes.
    (b"@SRR00000001.1 A00000:1:HXXXXXXXX:1:1101:1000:1000 length=151", False, "@SRR"),
    (b"@A00000:1:HXXXXXXXX:1:1101:1000:1000 1:N:0:1", True, "@A"),
    (b"@NB500000:1:HXXXXXXXX:1:11101:1000:1000 1:N:0:1", True, "@NB"),
    (b"@NDX550000:1:HXXXXXXXX:1:11101:1000:1000", True, "@NDX"),
    (b"@LH00000:1:XXXXXXXXX:1:1101:1000:1000", True, "@LH"),
    (b"@VH00000:1:XXXXXXXXX:1:1101:1000:1000", True, "@VH"),
    (b"@FS10000000:1:XXXXX:1:1101:1000:1000", True, "@FS"),
    (b"@M00000:1:000000000-XXXXX:1:1101:1000:1000", False, "@M00"),
    (b"@a00000:1:x", False, "@a00"),     # case-sensitive, as starts_with
    (b"@r0/1", False, "@r0/"),
])
def test_polyg_status_from_first_read_name(mrp, first_name, enabled, prefix):
    status = mrp.fastp.polyg_status(first_name)
    if enabled:
        assert status == f"enabled by fastp auto-detection (read name starts with {prefix})"
    else:
        assert status.startswith(f"not enabled: first read name starts with {prefix},")
        assert "-g not passed" in status and "proposed default" in status


def test_polyg_prefix_list_matches_fastp_evaluator(mrp):
    assert set(mrp.fastp.TWO_COLOR_PREFIXES) == {"@FS", "@MN", "@SH", "@NS", "@NB", "@NDX", "@VL", "@VH", "@A",
                                                 "@NA", "@LH"}


def test_polyg_recorded_per_sample_in_run(mrp, fake_tools_fastp, fake_db, tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    r1, r2 = pair_records(10, prefix="A00000:1:HXXXXXXXX:1:1101:1000:")
    write_fastq(reads / "NV_R1.fastq", r1, qual_chars="F:,")
    write_fastq(reads / "NV_R2.fastq", r2, qual_chars="F:,")
    s1, s2 = pair_records(10, prefix="SRR00000001.")
    write_fastq(reads / "SR_R1.fastq", s1, qual_chars="F:,")
    write_fastq(reads / "SR_R2.fastq", s2, qual_chars="F:,")
    out = tmp_path / "o"
    assert _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", out) == 0
    rows = {r["sample_id"]: r for r in _result(out)["data"]["samples"]}
    assert rows["NV"]["polyg_trimming"] == "enabled by fastp auto-detection (read name starts with @A)"
    assert rows["SR"]["polyg_trimming"].startswith("not enabled: first read name starts with @SRR")
    md = (out / "report.md").read_text()
    assert "evaluator.cpp" in md and "not reported by fastp" not in md
    assert "enabled in 1 sample(s), not enabled in 1" in md
    settings = {r["setting"]: r for r in _result(out)["data"]["read_qc"]["settings"]}
    assert "first read name" in settings["trim_poly_g"]["value"]


def test_quality_column_binned_and_limitation(mrp, fake_tools_fastp, fake_db, tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    r1, r2 = pair_records(10)
    write_fastq(reads / "B_R1.fastq", r1, qual_chars="F:,")
    write_fastq(reads / "B_R2.fastq", r2, qual_chars="F:,")
    out = tmp_path / "o"
    assert _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", out) == 0
    (row,) = _result(out)["data"]["samples"]
    assert row["quality_scores"] == "binned (3 characters: , : F)"
    assert row["quality_placeholder"] is False
    md = (out / "report.md").read_text()
    assert "binned (3 characters: , : F)" in md
    assert "coarse" in md and "bin-to-Q mapping" in md and "proposed default" in md


def test_quality_label(mrp):
    lab = mrp.report.quality_label
    assert lab(None) == "-" and lab("") == "-"
    assert lab("I") == "placeholder"
    assert lab(",:F") == "binned (3 characters: , : F)"
    assert lab("#+5?I") == "varied"


def test_host_estimate_limitation_after_fastp(mrp, fake_tools_fastp, fake_db, reads150, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", reads150, "--kraken2-db", fake_db, "--output", out)
    md = (out / "report.md").read_text()
    assert "The Homo sapiens estimate is computed after fastp and depends on read QC" in md


def test_fastp_exit_zero_without_trimmed_reads_is_fastp_failed(mrp, tools, fake_tools_fastp, fake_db, reads150,
                                                               tmp_path, monkeypatch):
    runner = FakeRunner(fastp_writes_reads=False)   # JSON says 900 pairs passed, but no FASTQ written
    monkeypatch.setattr(tools, "run_command", runner)
    out = tmp_path / "o"
    assert _run(mrp, "--input", reads150, "--kraken2-db", fake_db, "--output", out) == 1
    (row,) = _result(out)["data"]["samples"]
    assert row["reason_code"] == "fastp_failed" and row["detail"] == "no trimmed reads written"
    assert row["fragments_after_qc"] == 900


def test_kept_json_scrub_survives_spaces(mrp, tmp_path):
    src = tmp_path / "in.json"
    data = json.loads((FIXTURES / "synthetic_fastp.json").read_text())
    r1, r2 = Path("/x/My Data/S1_R1.fastq.gz"), Path("/x/My Data/S1_R2.fastq.gz")
    tmp = Path("/y/out dir/.tmp_mrp_ab c")
    data["command"] = (f"fastp -i {r1} -I {r2} -o {tmp}/S1_qc_1.fastq -O {tmp}/S1_qc_2.fastq "
                       f"-j {tmp}/S1.fastp.json -h {tmp}/S1.fastp.html -w 2")
    src.write_text(json.dumps(data))
    dst = tmp_path / "S1.json"
    mrp.fastp.write_scrubbed_json(src, dst, paths=[r1, r2, tmp])
    cmd = json.loads(dst.read_text())["command"]
    assert cmd == ("fastp -i S1_R1.fastq.gz -I S1_R2.fastq.gz -o S1_qc_1.fastq -O S1_qc_2.fastq "
                   "-j S1.fastp.json -h S1.fastp.html -w 2")
