"""Tests for microbiome_pipeline_report.py: one merged report (report.md, report.html) built from the stages'
report.md sections and result.json, plus result.json and reproducibility/. Stages are the fakes from
conftest.py, whose report.md files are shaped like the real ones."""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

DISCLAIMER = ("ClawBio is a research and educational tool. It is not a medical device and does not provide "
              "clinical diagnoses. Consult a healthcare professional before making any medical decisions.")
NO_AI_START = "No AI model is used at run time."


def _argv(inputs, out, *extra):
    return ["--input", str(inputs["reads"]), "--metadata", str(inputs["sheet"]),
            "--kraken2-db", str(inputs["db"]), "--cohort-note", "synthetic test", "--output", str(out), *extra]


@pytest.fixture
def run_out(mp, fake_runner, real_inputs, tmp_path):
    out = tmp_path / "out"
    assert mp.main(_argv(real_inputs, out), runner=fake_runner) == 0
    return out


def _sections(md_text: str) -> dict[str, list[str]]:
    """`## ` sections of a stage report (outside code fences): title -> body lines."""
    found, title, fence = {}, None, False
    for line in md_text.splitlines():
        if line.startswith("```"):
            fence = not fence
        if not fence and line.startswith("## "):
            title = line[3:].strip()
            found[title] = []
        elif title is not None:
            found[title].append(line)
    return found


def _bullets(lines):
    return [ln for ln in lines if ln.startswith("- ")]


# ----------------------------------------------------------------- one document, in order

def test_report_is_one_document_in_the_agreed_order(run_out):
    md = (run_out / "report.md").read_text()
    assert "DATA QUALITY WARNING" not in md
    order = ["# Microbiome Pipeline Report", "## Summary",
             "## Part 1: Reads to species tables", "## Part 2: Group comparison", "## Methods",
             "## Defaults awaiting sign-off", "## Limitations", "## Not assessed", "## Reproducibility",
             "## Disclaimer"]
    positions = [md.index(x) for x in order]
    assert positions == sorted(positions)


def test_each_stage_section_heading_appears_once(run_out):
    md = (run_out / "report.md").read_text()
    for key in ("reads", "stats"):
        stage_md = (run_out / key / "report.md").read_text()
        for title in _sections(stage_md):
            if title in ("Methods", "Methods and settings", "Defaults awaiting sign-off", "Limitations",
                         "Not assessed", "Disclaimer", "Next step"):
                continue
            assert len(re.findall(rf"^#+ {re.escape(title)}$", md, re.M)) == 1, title


def test_part_sections_are_copied_verbatim(run_out):
    md = (run_out / "report.md").read_text()
    stage = _sections((run_out / "stats" / "report.md").read_text())
    body = "\n".join(stage["Sample QC"]).strip()
    assert body in md
    reads = _sections((run_out / "reads" / "report.md").read_text())
    assert "\n".join(reads["Commands run"]).strip() in md  # code fence kept, its '#' lines untouched


def test_every_limitation_bullet_is_kept_and_none_duplicated(run_out):
    md = (run_out / "report.md").read_text()
    merged = _sections(md)["Limitations"]
    for key in ("reads", "stats"):
        for bullet in _bullets(_sections((run_out / key / "report.md").read_text())["Limitations"]):
            assert bullet in merged, bullet
    bullets = _bullets(merged)
    assert len(bullets) == len(set(bullets))
    assert merged.index("- Reads limitation A.") < merged.index("- Stats limitation C.")


@pytest.mark.parametrize("section", ["Methods", "Defaults awaiting sign-off", "Not assessed"])
def test_merged_sections_keep_every_line_once(run_out, section):
    md = (run_out / "report.md").read_text()
    merged = _sections(md)[section]
    names = {"Methods": ("Methods", "Methods and settings")}.get(section, (section,))
    for key in ("reads", "stats"):
        stage = _sections((run_out / key / "report.md").read_text())
        for title in names:
            for line in stage.get(title, []):
                if (line.strip() and line.strip() != "---"  # the rule before the stage's Disclaimer
                        and not line.startswith(NO_AI_START) and not line.startswith("- No AI")):
                    assert line.lstrip("#").strip() in "\n".join(merged), line
    text_lines = [ln for ln in merged if ln.strip() and not ln.startswith("#")]
    assert len(text_lines) == len(set(text_lines))


def test_no_ai_line_once_and_disclaimer_once(run_out):
    md = (run_out / "report.md").read_text()
    assert md.count(NO_AI_START) == 1
    assert md.count("## Disclaimer") == 1
    assert DISCLAIMER in md
    html = (run_out / "report.html").read_text()
    assert html.count(NO_AI_START) == 1
    assert DISCLAIMER in html


def test_next_step_of_stage_1_is_not_copied(run_out):
    md = (run_out / "report.md").read_text()
    assert "Next step" not in md and "out/next" not in md


def test_missing_expected_section_is_stated_not_substituted(mp, make_runner, real_inputs, tmp_path):
    out = tmp_path / "out"
    runner = make_runner(stats={"drop_sections": ("Beta diversity",)})
    assert mp.main(_argv(real_inputs, out), runner=runner) == 0
    md = (out / "report.md").read_text()
    part2 = md[md.index("## Part 2"):md.index("## Methods")]
    assert "Beta diversity" in part2 and "section not present in stage report" in part2


# ----------------------------------------------------------------- header, warnings, summary

def test_header_names_inputs_database_tools_and_stage_status(run_out):
    md = (run_out / "report.md").read_text()
    head = md[:md.index("## Summary")]
    assert "reads/" in head and "sheet.csv" in head and "k2_fake_20250402 (version 2025-04-02)" in head
    assert "kraken2 9.9" in head
    assert "Stage 1" in head and "Stage 2" in head and "completed (exit 0)" in head
    assert "ab" * 32 in head
    assert re.search(r"^\*\*Date\*\*: \d{4}-\d{2}-\d{2}\s*$", head, re.M)
    assert "hold the same content split by stage" in head


def test_no_merged_warning_block_stage_warnings_stay_in_result_json(run_out):
    md = (run_out / "report.md").read_text()
    page = (run_out / "report.html").read_text()
    assert "DATA QUALITY WARNING" not in md and "DATA QUALITY WARNING" not in page
    assert "Stage 1: reads warning one" not in md and "Stage 2: stats warning one" not in md
    res = json.loads((run_out / "result.json").read_text())
    by_key = {s["key"]: s for s in res["data"]["stages"]}
    assert by_key["reads"]["warnings"] == ["reads warning one"]
    assert by_key["stats"]["warnings"] == ["stats warning one"]
    assert {s["warnings_source"] for s in by_key.values()} == {"result.json data.warnings"}


def _summary_rows(md):
    rows = {}
    for line in _sections(md)["Summary"]:
        cells = [c.strip() for c in line.strip("|").split("|")]
        if line.startswith("|") and len(cells) >= 2 and not set(cells[0]) <= {"-"}:
            rows[cells[0]] = cells[1]
    return rows


def test_summary_values_follow_the_stage_result_json(mp, make_runner, real_inputs, tmp_path):
    out = tmp_path / "out"
    runner = make_runner(reads={"summary": {"samples_found": 31, "samples_excluded": 5}, "samples_profiled": 26},
                         stats={"summary": {"samples_passed": 21, "groups_tested": 2, "species_tested": 195,
                                            "species_called_clr_shift": 8, "species_called_presence_absence": 19,
                                            "species_insufficient_evidence_zero_guard": 24}})
    assert mp.main(_argv(real_inputs, out), runner=runner) == 0
    rows = _summary_rows((out / "report.md").read_text())
    expected = {"Samples found": "31", "Samples profiled": "26", "Samples excluded": "5",
                "Samples passing the depth gate": "21", "Groups tested": "2", "Species tested": "195",
                "Species called as abundance shift (CLR)": "8", "Species called as presence/absence": "19",
                "Species held back: insufficient evidence": "24"}
    for label, value in expected.items():
        assert rows[label] == value, label


def test_skipped_stage_2_is_one_line_and_absent_from_summary(mp, fake_runner, real_inputs, tmp_path):
    out = tmp_path / "out"
    argv = ["--input", str(real_inputs["reads"]), "--kraken2-db", str(real_inputs["db"]), "--output", str(out)]
    assert mp.main(argv, runner=fake_runner) == 0
    md = (out / "report.md").read_text()
    part2 = [ln for ln in md[md.index("## Part 2"):md.index("## Methods")].splitlines()[1:] if ln.strip()]
    assert part2 == ["stage 2 not run: no sample sheet given (--metadata); stage 2 needs one"]
    rows = _summary_rows(md)
    assert "Samples found" in rows and "Species tested" not in rows and "Groups tested" not in rows
    assert "Stats limitation C." not in md


# ----------------------------------------------------------------- links, paths, html

def test_no_links_to_stage_reports_only_to_tables_and_reproducibility(run_out):
    md = (run_out / "report.md").read_text()
    html = (run_out / "report.html").read_text()
    md_links = re.findall(r"(?<!!)\[[^\]]*\]\(([^)]+)\)", md)  # links, not images
    html_links = re.findall(r'href="([^"]+)"', html)
    for link in md_links + html_links:
        assert "report.md" not in link and "report.html" not in link, link
        assert (link.startswith("#") or re.match(r"^(reads|stats)/(tables|reproducibility)/", link)
                or link.startswith("reproducibility/")), link
    assert "stats/tables/differential_abundance.csv" in md_links


def test_html_is_one_page_with_side_nav_and_embedded_figures(run_out):
    """The section list sits at the side on a wide window (it overflowed as a top bar, 6 Dec 2026) and
    wraps as a sticky top bar on a narrow one. It is not printed."""
    html = (run_out / "report.html").read_text()
    assert "position: sticky" in html and "flex-wrap: wrap" in html
    assert "@media (min-width: 1200px)" in html and "position: fixed" in html
    assert '<nav class="toc"><span class="toc-title">On this page</span>' in html
    assert "@media print { nav.toc { display: none; } }" in html
    assert 'href="#part-2"' in html
    assert "data:image/png;base64," in html
    assert "<table" in html and "Sample QC" in html


def test_figures_are_shown_in_markdown(run_out):
    md = (run_out / "report.md").read_text()
    assert "![" in md and "(stats/figures/pcoa.png)" in md


def test_no_absolute_paths_in_shared_outputs(run_out, tmp_path):
    for name in ("report.md", "report.html", "result.json"):
        text = (run_out / name).read_text()
        assert str(tmp_path) not in text, name
        assert str(Path.home()) not in text, name
        assert "/Users/" not in text and "/home/" not in text, name


# ----------------------------------------------------------------- result.json, reproducibility

def test_result_json_holds_the_raw_stage_summaries(run_out, result_of):
    res = result_of(run_out)
    assert res["skill"] == "microbiome-pipeline"
    assert set(res["summary"]) >= {"stages_planned", "stages_run", "stages_skipped", "stages_failed"}
    stats = next(s for s in res["data"]["stages"] if s["key"] == "stats")
    assert stats["summary"]["species_q_below_threshold"] == 4
    assert {"namespace": "file://localhost", "name": "fake-db", "version": "2025-04-02"} in res["datasets"]
    md = (run_out / "report.md").read_text()
    assert "species_q_below_threshold" not in md  # the raw key table lives in result.json only


def test_checksums_cover_every_file_and_verify(run_out):
    lines = (run_out / "reproducibility" / "checksums.sha256").read_text().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines}
    on_disk = {p.relative_to(run_out).as_posix() for p in run_out.rglob("*") if p.is_file()}
    on_disk.discard("reproducibility/checksums.sha256")
    assert set(listed) == on_disk
    assert "reads/result.json" in listed and "stats/report.md" in listed and "reads/bracken/S1.bracken" in listed
    for label, digest in listed.items():
        assert hashlib.sha256((run_out / label).read_bytes()).hexdigest() == digest


@pytest.mark.skipif(shutil.which("bash") is None, reason="needs bash")
def test_commands_sh_is_valid_bash_without_checkout_path(run_out):
    sh = run_out / "reproducibility" / "commands.sh"
    assert subprocess.run(["bash", "-n", str(sh)]).returncode == 0
    text = sh.read_text()
    assert "skills/microbiome-pipeline/microbiome_pipeline.py" in text
    assert '"$OUTPUT_DIR"' in text
    assert (run_out / "reproducibility" / "environment.yml").exists()


def test_a_new_stage_section_and_figure_appear_in_stage_order(mp, fake_runner, real_inputs, tmp_path):
    """A section the pipeline has no list entry for (e.g. cohort-stats' Taxonomic composition, added
    5 Dec 2026) is carried into its Part in the stage's order, and every figure the stage wrote is shown."""
    out = tmp_path / "out"

    def runner(stage, argv):
        r = fake_runner(stage, argv)
        if stage.key == "stats":
            rep = out / "stats" / "report.md"
            rep.write_text(rep.read_text().replace(
                "## Alpha diversity", "## Taxonomic composition\n\n| Species | Mean |\n|---|---|\n| X | 0.5 |\n\n"
                "## Alpha diversity", 1))
            (out / "stats" / "figures" / "brand_new_plot.png").write_bytes(
                (out / "stats" / "figures" / "pcoa.png").read_bytes())
        return r

    assert mp.main(_argv(real_inputs, out), runner=runner) == 0
    md = (out / "report.md").read_text()
    part2 = md[md.index("## Part 2"):md.index("## Methods")]
    assert part2.index("### Sample QC") < part2.index("### Taxonomic composition") < part2.index("### Alpha")
    assert "| X | 0.5 |" in part2
    assert "(stats/figures/brand_new_plot.png)" in part2
    assert (out / "report.html").read_text().count("data:image/png;base64,") == 2


def test_a_figure_the_stage_report_embeds_is_rebased_and_shown_once(mp, fake_runner, real_inputs, tmp_path):
    """cohort-stats embeds its composition figures as `](figures/x.png)`. From the merged report that
    path must point into the stage folder, and the figure must not be repeated under "Figures"."""
    out = tmp_path / "out"

    def runner(stage, argv):
        r = fake_runner(stage, argv)
        if stage.key == "stats":
            rep = out / "stats" / "report.md"
            rep.write_text(rep.read_text().replace(
                "## Alpha diversity", "## Taxonomic composition\n\n![caption](figures/comp.png)\n\n"
                "## Alpha diversity", 1))
            (out / "stats" / "figures" / "comp.png").write_bytes(
                (out / "stats" / "figures" / "pcoa.png").read_bytes())
        return r

    assert mp.main(_argv(real_inputs, out), runner=runner) == 0
    md = (out / "report.md").read_text()
    assert "![caption](stats/figures/comp.png)" in md
    assert "](figures/comp.png)" not in md
    assert md.count("comp.png)") == 1
    assert (out / "report.html").read_text().count("data:image/png;base64,") == 2


def test_limitations_heading_omitted_when_no_stage_prints_one(mp, make_runner, real_inputs, tmp_path):
    """Stage skills omit `## Limitations` when no run-triggered limitation applies (team change, 5 Dec 2026)."""
    out = tmp_path / "out"
    runner = make_runner(reads={"drop_sections": ("Limitations",)}, stats={"drop_sections": ("Limitations",)})
    assert mp.main(_argv(real_inputs, out), runner=runner) == 0
    md = (out / "report.md").read_text()
    assert "## Limitations" not in md
    assert "section not present in stage report" not in md


def test_limitations_from_one_stage_only(mp, make_runner, real_inputs, tmp_path):
    out = tmp_path / "out"
    runner = make_runner(reads={"drop_sections": ("Limitations",)})
    assert mp.main(_argv(real_inputs, out), runner=runner) == 0
    merged = _sections((out / "report.md").read_text())["Limitations"]
    assert "### Stage 1: Read profiling" not in merged and "- Stats limitation C." in merged
    assert NOT_PRESENT_TEXT not in "\n".join(merged)


def test_methods_skill_md_pointer_printed_once(mp, make_runner, real_inputs, tmp_path):
    pointer = "Limits and exclusions that apply to every run of this method are listed in the skill's SKILL.md."
    out = tmp_path / "out"

    def runner(stage, argv):
        r = make_runner()(stage, argv)
        rep = out / stage.key / "report.md"
        title = "## Methods and settings" if stage.key == "stats" else "## Methods"
        text = rep.read_text()
        i = text.index(title)
        j = text.index("\n## ", i + 1)
        rep.write_text(text[:j] + f"\n{pointer}\n" + text[j:])
        return r

    assert mp.main(_argv(real_inputs, out), runner=runner) == 0
    md = (out / "report.md").read_text()
    assert md.count(pointer) == 1
    assert pointer in "\n".join(_sections(md)["Methods"])


NOT_PRESENT_TEXT = "section not present in stage report"


def test_not_assessed_heading_omitted_when_no_stage_prints_one(mp, make_runner, real_inputs, tmp_path):
    """Stage skills omit `## Not assessed` when this run left nothing out (team change, 6 Dec 2026)."""
    out = tmp_path / "out"
    runner = make_runner(reads={"drop_sections": ("Not assessed",)}, stats={"drop_sections": ("Not assessed",)})
    assert mp.main(_argv(real_inputs, out), runner=runner) == 0
    md = (out / "report.md").read_text()
    assert "## Not assessed" not in md
    assert NOT_PRESENT_TEXT not in md and "No stage report was written" not in md
    page = (out / "report.html").read_text()
    assert 'id="not-assessed"' not in page and 'href="#not-assessed"' not in page


def test_not_assessed_from_one_stage_only(mp, make_runner, real_inputs, tmp_path):
    out = tmp_path / "out"
    runner = make_runner(reads={"drop_sections": ("Not assessed",)})
    assert mp.main(_argv(real_inputs, out), runner=runner) == 0
    merged = _sections((out / "report.md").read_text())["Not assessed"]
    assert "### Stage 1: Read profiling" not in merged
    assert "- Covariates and batch effects: not modelled" in merged
    assert NOT_PRESENT_TEXT not in "\n".join(merged)


# ----------------------------------------------------------------- stage's own status (review round 1)

def _header_line(md: str, start: str) -> str:
    return next(ln for ln in md.splitlines() if ln.startswith(start))


def test_stage_own_status_is_shown_when_it_did_not_run(mp, make_runner, tmp_path, result_of):
    """Stage 1's demo exits 0 but its result.json status says 'not run: Kraken2 database not found'."""
    own = "not run: Kraken2 database not found"
    out = tmp_path / "out"
    runner = make_runner(reads={"summary": {"status": own}})
    assert mp.main(["--demo", "--output", str(out)], runner=runner) == 0
    md = (out / "report.md").read_text()
    stage1 = _header_line(md, "**Stage 1:")
    assert "exit 0" in stage1 and own in stage1
    assert stage1.rstrip().endswith(own)
    assert "completed" not in _header_line(md, "**Stage 2:").split("exit 0")[1]  # no own status: nothing added
    status = _header_line(md, "**Pipeline status**")
    assert "2 of 2 stages exited 0" in status and f"stage 1 reports: {own}" in status
    assert "stages completed" not in status
    assert result_of(out)["summary"]["pipeline_status"] in status
    assert own in (out / "report.html").read_text()


def test_stage_own_status_completed_adds_nothing(run_out):
    md = (run_out / "report.md").read_text()
    assert _header_line(md, "**Stage 1:").rstrip() == ("**Stage 1: Read profiling (microbiome-read-profiler)**: "
                                                     "completed (exit 0)")
    assert _header_line(md, "**Pipeline status**").rstrip() == "**Pipeline status**: completed (2 of 2 stages exited 0)"


# ----------------------------------------------------------------- absolute paths in copied text (review round 1)

def test_absolute_path_in_a_stage_section_does_not_reach_shared_outputs(mp, fake_runner, real_inputs, tmp_path):
    out = tmp_path / "out"
    leak = f"Read from {tmp_path}/private/S1.bracken and {Path.home()}/x/y.csv."

    def runner(stage, argv):
        r = fake_runner(stage, argv)
        if stage.key == "stats":
            rep = out / "stats" / "report.md"
            rep.write_text(rep.read_text().replace("| S1 | passed |", f"| S1 | passed |\n\n{leak}", 1))
        return r

    assert mp.main(_argv(real_inputs, out), runner=runner) == 0
    for name in ("report.md", "report.html", "result.json"):
        text = (out / name).read_text()
        assert str(tmp_path) not in text, name
        assert str(Path.home()) not in text, name
    md = (out / "report.md").read_text()
    assert "| S1 | passed |" in md and "S1.bracken" in md and "y.csv." in md  # the rest of the text is kept


# ----------------------------------------------------------------- report.html: long records collapsed

def _details_blocks(page: str) -> list[tuple[str, str]]:
    """(opening tag, inner html) of every <details> element."""
    return re.findall(r"(<details[^>]*>)(.*?)</details>", page, re.S)


def test_html_collapses_the_command_record_closed_by_default(run_out):
    page = (run_out / "report.html").read_text()
    blocks = _details_blocks(page)
    cmd = [(tag, inner) for tag, inner in blocks if "Commands run (1 command) - show" in inner]
    assert len(cmd) == 1
    tag, inner = cmd[0]
    assert " open" not in tag
    assert "kraken2 --db $KRAKEN2_DB" in inner
    # the heading stays visible, outside the collapsed block
    assert page.index('id="commands-run"') < page.index("Commands run (1 command) - show")


def test_html_collapses_read_qc_settings_but_not_results(run_out):
    page = (run_out / "report.html").read_text()
    blocks = _details_blocks(page)
    assert any("Read QC settings (1 setting) - show" in inner for _, inner in blocks)
    joined = " ".join(inner for _, inner in blocks)
    for kept in ("Classified %", "Sample QC", "Limitations", "Not assessed", "Disclaimer", "Global | 0.5"):
        assert kept not in joined, kept


def test_html_collapsed_blocks_print_expanded(run_out):
    page = (run_out / "report.html").read_text()
    assert "@media print" in page and "details.record-details" in page
    assert "beforeprint" in page


def test_report_md_keeps_the_command_record_uncollapsed(run_out):
    md = (run_out / "report.md").read_text()
    assert "<details" not in md
    assert "### Commands run" in md and "kraken2 --db $KRAKEN2_DB" in md
