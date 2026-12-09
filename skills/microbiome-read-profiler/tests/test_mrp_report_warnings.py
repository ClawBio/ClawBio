"""No DATA QUALITY WARNING block in report.md / report.html (team decision, 6 Dec 2026).

result.json `data.warnings` keeps every warning string (the pipeline reads them there). In the report, each
scientific warning stays readable: as a run-triggered bullet in Limitations / Not assessed, or, for per-sample
flags, in the Read QC / Classification tables and their Status column. Housekeeping notices (files removed
from an earlier run, leftover temporary folders) go to the terminal and result.json only. SYNTHETIC data only.
"""
from __future__ import annotations

import html
import json
import re
from pathlib import Path

from mrp_test_helpers import pair_records, write_fastq


def _run(mrp, *args) -> int:
    return mrp.main([str(a) for a in args])


def _md(out: Path) -> str:
    return (out / "report.md").read_text()


def _section(text: str, title: str) -> str:
    if f"\n## {title}\n" not in text:
        return ""
    return text.split(f"\n## {title}\n", 1)[1].split("\n## ", 1)[0]


def _warnings(out: Path) -> list[str]:
    return json.loads((out / "result.json").read_text())["data"]["warnings"]


def _class_status(text: str, sid: str) -> str:
    table = _section(text, "Classification (Kraken2 + Bracken)")
    row = next(ln for ln in table.splitlines() if ln.startswith(f"| {sid} |"))
    return row.rstrip(" |").rsplit("|", 1)[1].strip()


HOUSEKEEPING = ("Leftover temporary folder", "file(s) from an earlier run of this skill")


def _first_sentence(w: str) -> str:
    return w.split(". ", 1)[0] + "."


def assert_no_block(out: Path) -> None:
    for name in ("report.md", "report.html"):
        text = html.unescape((out / name).read_text())
        assert "DATA QUALITY WARNING" not in text.upper(), name


def assert_every_warning_readable(out: Path) -> None:
    t = _md(out)
    lim, na = _section(t, "Limitations"), _section(t, "Not assessed")
    for w in _warnings(out):
        if any(h in w for h in HOUSEKEEPING):
            assert w not in t and w not in html.unescape((out / "report.html").read_text()), w
        elif w.startswith(("Check only:", "Not run:")):
            assert f"- {_first_sentence(w)}" in na, w
        elif "reads were profiled untrimmed" in w:
            assert "Adapters and low-quality bases were not trimmed" in lim or "## Classification" in t, w
        elif re.match(r"^\S+ excluded: ", w):
            assert _class_status(t, w.split()[0]).startswith("excluded"), w
        elif "quality scores are placeholders" in w:
            qc = _section(t, "Read QC (fastp)")
            assert re.search(rf"^\| {re.escape(w.split(':')[0])} \|.*\| placeholder \|", qc, re.M), w
        elif ": mostly human: " in w:
            assert "mostly human (warn)" in _class_status(t, w.split(":")[0]), w
        elif ": too few reads. " in w:
            assert "too few reads (warn)" in _class_status(t, w.split(":")[0]), w
        elif w.startswith(("Samples with reads but not in the sample sheet", "Kraken2 confidence")):
            assert f"- {w}" in lim, w
        elif w.startswith(("Sample-sheet rows with no reads found", "No sample was profiled")):
            assert f"- {w}" in na, w
        else:
            raise AssertionError(f"warning type with no rule in this test: {w}")


# ----------------------------------------------------------------- runs

def test_full_run_has_no_block_and_keeps_warnings_in_result_json(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 0
    assert_no_block(out)
    ws = _warnings(out)
    assert any(w.startswith("S1: too few reads.") for w in ws)
    assert any("reads were profiled untrimmed" in w for w in ws)
    assert_every_warning_readable(out)


def test_too_few_reads_flag_is_in_the_status_column(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    assert _class_status(_md(out), "S1") == "profiled; too few reads (warn)"
    assert "profiled; too few reads (warn)" in html.unescape((out / "report.html").read_text())


def test_mostly_human_flag_is_in_the_status_column(mrp):
    rec = {"sample_id": "S1", "status": "profiled", "reason_code": None, "species_taxa_kraken2": 3,
           "species_taxa_bracken": 2, "total_fragments": 10, "classified_pct": 99.0, "unclassified_pct": 1.0,
           "host_reads_measured": 9, "host_pct": 95.0, "bracken_reads_after_host_removal": 60_000,
           "host_warning": True, "low_reads_warning": False}
    (row,) = mrp.report.class_rows({"records": [rec]})
    assert row[-1] == "profiled; mostly human (warn)"
    rec.update(low_reads_warning=True)
    (row,) = mrp.report.class_rows({"records": [rec]})
    assert row[-1] == "profiled; mostly human (warn); too few reads (warn)"


def test_sheet_mismatch_warnings_are_limitations_and_not_assessed_bullets(mrp, fake_tools, fake_db, paired_dir,
                                                                          tmp_path):
    sheet = tmp_path / "sheet.csv"
    sheet.write_text("sample_id,group,sample_type\nS9,A,sample\n")
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out, "--metadata", sheet)
    t = _md(out)
    assert "- Samples with reads but not in the sample sheet: S1" in _section(t, "Limitations")
    assert "- Sample-sheet rows with no reads found: S9" in _section(t, "Not assessed")
    assert_no_block(out)
    assert_every_warning_readable(out)


def test_confidence_warning_is_a_limitations_bullet(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out, "--confidence", 0.05)
    want = ("Kraken2 confidence 0.05 differs from Kraken2's default 0; on a capped database this can discard most "
            "reads. Check the classified share column.")
    assert want in _warnings(out)
    assert f"- {want}" in _section(_md(out), "Limitations")
    assert_every_warning_readable(out)


def test_check_mode_says_so_in_not_assessed(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out, "--check") == 0
    assert "Check only: no tool was run. Planned commands are listed below." in _warnings(out)
    assert "- Check only: no tool was run." in _section(_md(out), "Not assessed")
    assert_no_block(out)
    assert_every_warning_readable(out)


def test_not_run_without_tools_says_so_in_not_assessed(mrp, tools, paired_dir, tmp_path, monkeypatch):
    monkeypatch.setattr(tools, "which", lambda name: None)
    monkeypatch.delenv("KRAKEN2_DB", raising=False)
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--output", out)
    (w,) = [x for x in _warnings(out) if x.startswith("Not run:")]
    assert f"- {_first_sentence(w)}" in _section(_md(out), "Not assessed")
    assert_no_block(out)
    assert_every_warning_readable(out)


def test_nothing_profiled_says_so_in_not_assessed(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    fake_tools.bracken = None
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 1
    t = _md(out)
    assert "- No sample was profiled: no Bracken table was written for the next skill." in _section(t, "Not assessed")
    assert _class_status(t, "S1").startswith("excluded")
    assert_no_block(out)
    assert_every_warning_readable(out)


def test_truncated_input_exclusion_stays_in_the_table(mrp, fake_tools, fake_db, tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    a, _ = pair_records(2000)
    full = write_fastq(tmp_path / "full.fastq.gz", a)
    (reads / "T1.fastq.gz").write_bytes(full.read_bytes()[: full.stat().st_size // 2])
    out = tmp_path / "o"
    _run(mrp, "--input", reads, "--kraken2-db", fake_db, "--output", out)
    assert any(w.startswith("T1 excluded: ") for w in _warnings(out))
    assert _class_status(_md(out), "T1") == "excluded: truncated_gzip"
    assert_no_block(out)
    assert_every_warning_readable(out)


# ----------------------------------------------------------------- housekeeping: terminal + result.json only

def test_removed_files_notice_is_terminal_and_result_json_only(mrp, fake_tools, fake_db, paired_dir, tmp_path,
                                                               capsys):
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 0
    capsys.readouterr()
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 0
    printed = capsys.readouterr().out
    (w,) = [x for x in _warnings(out) if "file(s) from an earlier run of this skill" in x]
    assert w in printed
    assert "earlier run" not in _md(out) and "earlier run" not in (out / "report.html").read_text()


def test_leftover_temp_notice_is_terminal_and_result_json_only(mrp, fake_tools, fake_db, paired_dir, tmp_path,
                                                               capsys):
    out = tmp_path / "o"
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 0
    (out / ".tmp_mrp_abc123").mkdir()
    capsys.readouterr()
    assert _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out) == 0
    printed = capsys.readouterr().out
    (w,) = [x for x in _warnings(out) if x.startswith("Leftover temporary folder")]
    assert w in printed and ".tmp_mrp_abc123" in w
    assert ".tmp_mrp_abc123" not in _md(out)


# ----------------------------------------------------------------- report.html: long records collapsed

def _details(page: str) -> list[tuple[str, str]]:
    return re.findall(r"(<details[^>]*>)(.*?)</details>", page, re.S)


def test_html_commands_are_collapsed_and_complete(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    page = (out / "report.html").read_text()
    res = json.loads((out / "result.json").read_text())
    cmds = [c for cs in res["data"]["planned_commands"].values() for c in cs]
    blocks = [(t, i) for t, i in _details(page) if f"Commands run ({len(cmds)} commands) - show" in i]
    assert len(blocks) == 1 and " open" not in blocks[0][0]
    inner = html.unescape(blocks[0][1])
    for c in cmds:
        assert c in inner, c
    assert "$KRAKEN2_DB = the database directory above" in re.sub(r"<[^>]+>", "", inner)
    assert "@media print" in page and "beforeprint" in page


def test_html_check_mode_commands_are_collapsed(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out, "--check")
    page = (out / "report.html").read_text()
    assert any("Commands planned, not run (" in i and " open" not in t for t, i in _details(page))


def test_html_read_qc_settings_collapsed_results_not(mrp, fake_tools_fastp, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    page = (out / "report.html").read_text()
    blocks = _details(page)
    assert any(re.search(r"Read QC settings \(\d+ settings?\) - show", i) for _, i in blocks)
    joined = " ".join(i for _, i in blocks)
    for kept in ("Classified %", "Limitations", "Not assessed", "Disclaimer"):
        assert kept not in joined, kept


def test_report_md_commands_not_collapsed(mrp, fake_tools, fake_db, paired_dir, tmp_path):
    out = tmp_path / "o"
    _run(mrp, "--input", paired_dir, "--kraken2-db", fake_db, "--output", out)
    md = _md(out)
    assert "<details" not in md and "## Commands run" in md and "kraken2 --db $KRAKEN2_DB" in md
