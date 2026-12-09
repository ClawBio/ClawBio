"""Outputs of microbiome-pipeline: ONE merged report (report.md, report.html), result.json, reproducibility/.

The merged report has no wording of its own beyond headings, stage prefixes, Summary labels and fixed
stage-status sentences. Every section body is copied verbatim from a stage's report.md (split on its
`## ` headings, code fences respected); every Summary value is read from a stage's result.json.
report.html is rendered from the merged markdown with clawbio.common's HtmlReportBuilder; figures are
embedded from the stage folders.
"""
from __future__ import annotations

import base64
import html
import json
import os
import re
import shlex
import sys
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version as _pkg_version
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from clawbio.common.html_report import HtmlReportBuilder, write_html_report  # noqa: E402
from clawbio.common.report import DISCLAIMER, Dataset, skill_version, write_result_json  # noqa: E402
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

MODE_LABEL = {"demo": "demo (each stage's bundled SYNTHETIC data)", "check": "check only (no tool run)",
              "run": "real run"}
# Stage sections merged across stages, in report order: (merged heading, stage headings that feed it,
# optional). An optional section is one a stage omits when it has nothing to say (the stages print
# Limitations and Not assessed only when the run triggered one): no "not present" line, and no heading if no
# stage has it and the pipeline adds no bullet of its own.
MERGED_SECTIONS = (("Methods", ("Methods", "Methods and settings"), False),
                   ("Defaults awaiting sign-off", ("Defaults awaiting sign-off",), False),
                   ("Limitations", ("Limitations",), True),
                   ("Not assessed", ("Not assessed",), True))
DROPPED_SECTIONS = ("Disclaimer",)  # printed once, by the pipeline
NO_AI_PREFIX = "No AI model is used at run time."
NOT_PRESENT = "section not present in stage report"
SPLIT_NOTE = ("The folders reads/ and stats/ hold the same content split by stage, with each stage's data, "
              "tables, result.json and reproducibility files.")
NAV_CSS = """
nav.toc { position: sticky; top: 0; z-index: 20; background: #fff; padding: 8px 0; display: flex;
          flex-wrap: wrap; gap: 4px 14px; border-bottom: 1px solid #ddd; margin-bottom: 16px; }
nav.toc a { white-space: nowrap; }
nav.toc .toc-title { display: none; }
@media (min-width: 1200px) {
  body { margin-left: max(232px, calc(50% - 480px)); margin-right: auto; }
  nav.toc { position: fixed; top: 24px; left: 16px; width: 196px; flex-direction: column; flex-wrap: nowrap;
            gap: 2px; padding: 0 0 0 12px; margin: 0; background: transparent; border-bottom: 0;
            border-left: 2px solid #cfe3cf; max-height: calc(100vh - 48px); overflow-y: auto; }
  nav.toc .toc-title { display: block; margin: 0 0 6px; font-size: 11px; font-weight: 700;
                       letter-spacing: .08em; text-transform: uppercase; color: #667; }
  nav.toc a { white-space: normal; padding: 4px 0; font-size: 14px; line-height: 1.3; text-decoration: none; }
  nav.toc a:hover { text-decoration: underline; }
}
@media print { nav.toc { display: none; } }
figure.stage-figure img { max-width: 100%; height: auto; }
"""


# ----------------------------------------------------------------- reading a stage report.md

def parse_stage_report(text: str) -> dict:
    """Split a stage report.md into header lines (`**Key**: value`) and its `## ` sections in order
    (title -> body lines). `#` lines inside code fences are not headings."""
    header, sections = [], {}
    title, fence = None, False
    for line in text.splitlines():
        if line.startswith("```"):
            fence = not fence
        if not fence and line.startswith("## "):
            title = line[3:].strip()
            sections[title] = []
            continue
        if title is not None:
            sections[title].append(line)
        elif line.startswith("**"):
            header.append(line.rstrip())
    return {"header": header,
            "sections": {t: _trim(b) for t, b in sections.items()}}


def _trim(lines: list[str]) -> list[str]:
    while lines and not lines[0].strip():
        lines = lines[1:]
    while lines and lines[-1].strip() in ("", "---"):
        lines = lines[:-1]
    return lines


def demote(lines: list[str], levels: int = 1) -> list[str]:
    """Push headings down `levels` (outside code fences), so stage sections nest under a Part heading."""
    out, fence = [], False
    for line in lines:
        if line.startswith("```"):
            fence = not fence
        out.append("#" * levels + line if not fence and re.match(r"#{1,5} ", line) else line)
    return out


def header_value(header: list[str], key: str) -> str | None:
    for line in header:
        m = re.match(r"\*\*(.+?)\*\*:\s*(.*?)\s*$", line)
        if m and m.group(1) == key:
            return m.group(2)
    return None


def find_section(sections: dict, prefix: str) -> str | None:
    return next((t for t in sections if t == prefix or t.startswith(prefix + " ") or t.startswith(prefix + "(")),
                None)


# ----------------------------------------------------------------- per-run view of the stages

def mode_of(ctx) -> str:
    return "demo" if ctx.args.demo else "check" if ctx.args.check else "run"


def fmt_value(value) -> str:
    return value if isinstance(value, str) else json.dumps(value)


def md_cell(text) -> str:
    return str(text).replace("|", "\\|").replace("\n", " ")


def input_names(ctx) -> dict:
    a = ctx.args
    if a.demo:
        return {"input": "demo (stage skills' bundled synthetic data)", "metadata": None, "kraken2_db": None}
    name = lambda v: Path(v).expanduser().name if v else None  # noqa: E731
    reads = Path(a.input).expanduser()
    return {"input": reads.name + ("/" if reads.is_dir() else ""), "metadata": name(a.metadata),
            "kraken2_db": name(a.kraken2_db)}


def own_status(r: dict) -> str | None:
    """The stage's own result.json status, verbatim, when it says something other than plain "completed"
    (e.g. stage 1's demo exits 0 with "not run: Kraken2 database not found")."""
    s = r.get("stage_status")
    return s if isinstance(s, str) and s.strip() and s != "completed" else None


def pipeline_status(records: list[dict], exit_code: int) -> str:
    done = sum(r["status"] == "completed" for r in records)
    if exit_code == 0:
        reports = [f"stage {r['number']} reports: {own_status(r)}" for r in records
                   if r["status"] == "completed" and own_status(r)]
        return f"completed ({'; '.join([f'{done} of {len(records)} stages exited 0', *reports])})"
    first = next((r for r in records if r["status"] == "failed"
                  or (r["status"] == "skipped" and r["counts_as_failure"])), None)
    why = f"stage {first['number']} {first['status']}: {first['reason']}" if first else "see stage status"
    return f"did not complete: {why}"


def stage_status_sentence(r: dict) -> str:
    if r["status"] == "skipped":
        return f"not run: {r['reason']}"
    own = f"; stage reports: {own_status(r)}" if own_status(r) else ""
    if r["status"] == "failed":
        return f"failed: {r['reason']}{own}"
    return f"completed (exit {r['exit_code']}){own}"


def load_reports(ctx, records: list[dict], clean_text=lambda text: text) -> dict:
    """key -> parsed report.md of each stage that wrote one in this run (None otherwise). `clean_text` removes
    absolute paths (the pipeline's `sanitize`); it leaves every other byte as the stage wrote it."""
    found = {}
    for r in records:
        path = ctx.out / r["key"] / "report.md"
        ok = (r["status"] != "skipped" and not r["stale_output"] and path.is_file()
              and path.stat().st_mtime >= ctx.started - 1)
        found[r["key"]] = parse_stage_report(clean_text(path.read_text(encoding="utf-8"))) if ok else None
    return found


def no_ai_line(reports: dict, fallback: str) -> str:
    """The stages' own 'No AI model ...' Methods bullet, verbatim (they are identical); else the fallback."""
    for rep in reports.values():
        if rep is None:
            continue
        for title, body in rep["sections"].items():
            for line in body:
                text = line[2:] if line.startswith("- ") else line
                if text.startswith(NO_AI_PREFIX):
                    return text.strip()
    return fallback


# ----------------------------------------------------------------- report.md

def _header(ctx, stages, records, reports, exit_code, counts, version) -> list[str]:
    names = input_names(ctx)
    reads_rep = reports.get("reads")
    lines = ["# Microbiome Pipeline Report", "",
             f"**Date**: {datetime.now(timezone.utc).strftime('%Y-%m-%d')}  ",
             f"**Skill**: microbiome-pipeline {version}  ",
             f"**Mode**: {MODE_LABEL[mode_of(ctx)]}  ",
             f"**Pipeline status**: {pipeline_status(records, exit_code)}  ",
             f"**Input**: {names['input']}  "]
    if names["metadata"]:
        lines.append(f"**Sample sheet**: {names['metadata']}  ")
    for stage in stages:
        rep = reports.get(stage.key)
        for key in stage.header_keys_shown_above:
            value = header_value(rep["header"], key) if rep else None
            lines.append(f"**{key}**: {value if value is not None else 'not reported (stage ' + str(stage.number) + ' report not available)'}  ")
    for r in records:
        lines.append(f"**Stage {r['number']}: {r['title']} ({r['skill']})**: {stage_status_sentence(r)}  ")
    sha = " · ".join(f"stage {r['number']}: {r['input_checksum'] or 'not reported'}" for r in records)
    lines += [f"**Input SHA-256 (as each stage reports it)**: {sha}  ",
              f"**Stages**: {counts['stages_planned']} planned · {counts['stages_run']} completed · "
              f"{counts['stages_skipped']} skipped · {counts['stages_failed']} failed  ", "", SPLIT_NOTE, ""]
    return lines


def stale_output_notes(records) -> list[str]:
    """Pipeline-level Not assessed bullets: a stage folder holding an earlier run's files. (No warning block:
    a failed or skipped stage is stated in the header; each stage's own warnings are in result.json and in
    its Limitations / Not assessed, merged below.)"""
    return [f"Stage {r['number']}: {r['key']}/ holds files from an earlier run, not from this run; "
            "they are not reported or checksummed" for r in records if r["stale_output"]]


def _summary(stages, records) -> list[str]:
    rows = []
    for stage, r in zip(stages, records):
        if r["summary"] is None:
            continue  # the stage did not run (or wrote no result.json): no row is shown
        for label, key in stage.summary_rows:
            value = fmt_value(r["summary"][key]) if key in r["summary"] else "not in stage result.json"
            rows.append(f"| {label} | {md_cell(value)} | stage {r['number']} |")
    out = ["## Summary", ""]
    if not rows:
        return out + ["No stage produced a result.json in this run.", ""]
    return out + ["| Measure | Value | From |", "|---|---|---|", *rows, ""]


_OWN_FIG = re.compile(r"\]\(figures/([^)/]+\.png)\)")


def _links(ctx, key: str, sub: str) -> list[str]:
    folder = ctx.out / key / sub
    if not folder.is_dir():
        return []
    return [f"- [{key}/{sub}/{p.name}]({key}/{sub}/{p.name})" for p in sorted(folder.iterdir())
            if p.is_file() and not p.is_symlink()]


def _part(ctx, stage, r, rep) -> list[str]:
    out = [f"## Part {stage.number}: {stage.part_title}", ""]
    if r["status"] == "skipped":
        return out + [f"stage {stage.number} not run: {r['reason']}", ""]
    if r["status"] == "failed":
        out += [f"Stage {stage.number} failed: {r['reason']}", ""]
        if r["stderr_tail"]:
            out += ["```", r["stderr_tail"], "```", ""]
    if rep is None:
        return out + [f"Stage {stage.number} wrote no report.md in this run.", ""]
    header = [ln for ln in rep["header"]
              if header_value([ln], "Date") is None
              and not any(header_value([ln], k) is not None for k in stage.header_keys_shown_above)]
    out += [f"{ln}  " for ln in header] + [""] if header else []  # markdown line breaks only
    merged = {t for _, titles, _ in MERGED_SECTIONS for t in titles}
    placed_figs = set()
    for prefix in stage.expected_sections:
        if find_section(rep["sections"], prefix) is None:
            out += [f"### {prefix}", "", NOT_PRESENT, ""]
    for title, body in rep["sections"].items():
        if title in merged or title in DROPPED_SECTIONS or title in stage.omit_sections:
            continue
        # A stage report may embed its own figure ("](figures/x.png)"). The link is re-based onto the
        # stage folder so it resolves from the merged report, and that figure is not placed twice.
        lines = []
        for ln in demote(body):
            for name in _OWN_FIG.findall(ln):
                placed_figs.add(f"figures/{name}")
            lines.append(_OWN_FIG.sub(lambda m: f"]({stage.key}/figures/{m.group(1)})", ln))
        out += [f"### {title}", "", *lines, ""]
        for fig_prefix, fig in stage.figures:
            if fig in placed_figs:
                continue
            if (title == fig_prefix or title.startswith(fig_prefix)) and (ctx.out / stage.key / fig).is_file():
                out += [f"![Stage {stage.number} figure: {Path(fig).name}]({stage.key}/{fig})", ""]
                placed_figs.add(fig)
    # Any other figure the stage wrote (e.g. one added to the stage later) is shown too, never dropped.
    fig_dir = ctx.out / stage.key / "figures"
    on_disk = sorted(f"figures/{p.name}" for p in fig_dir.iterdir()
                     if p.is_file() and not p.is_symlink() and p.suffix.lower() == ".png") if fig_dir.is_dir() else []
    rest = [fig for fig in on_disk if fig not in placed_figs]
    if rest:
        out += ["### Figures", ""] + [f"![Stage {stage.number} figure: {Path(f).name}]({stage.key}/{f})"
                                      for f in rest] + [""]
    tables = _links(ctx, stage.key, "tables")
    if tables:
        out += ["### Tables", "", *tables, ""]
    return out


def _merged(stages, records, reports, heading, titles, seen: set, optional: bool = False,
            lead: list[str] | None = None) -> list[str]:
    out = [f"## {heading}", ""]
    if lead:
        out += [f"- {md_cell(x)}" for x in lead] + [""]
    base = len(out)
    for stage, r in zip(stages, records):
        rep = reports.get(stage.key)
        if rep is None:
            continue
        found = [t for t in titles if t in rep["sections"]]
        if not found:
            if not optional:
                out += [f"### Stage {stage.number}: {stage.title}", "", NOT_PRESENT, ""]
            continue
        chunk, fence = [], False
        for title in found:
            for line in demote(rep["sections"][title]):
                if line.startswith("```"):
                    fence = not fence
                key = line.strip()
                plain = key[2:] if key.startswith("- ") else key
                dedupe = (not fence and key and not key.startswith(("|", "#", "```")))
                if dedupe and (key in seen or plain in seen):
                    continue  # exact duplicate of a line printed earlier (or the header's No-AI line)
                if dedupe:
                    seen.add(key)
                chunk.append(line)
            chunk.append("")
        if any(ln.strip() for ln in chunk):  # every line already printed above: nothing left to show
            out += [f"### Stage {stage.number}: {stage.title}", "", *_trim(chunk), ""]
    if len(out) == base:
        if optional:
            return out if lead else []  # no stage printed this section in this run
        out += ["No stage report was written in this run.", ""]
    return out


def render_markdown(*, ctx, stages, records, exit_code, counts, version, demo_note, no_ai_fallback,
                    clean_text=lambda text: text) -> str:
    reports = load_reports(ctx, records, clean_text)
    no_ai = no_ai_line(reports, no_ai_fallback)
    out = _header(ctx, stages, records, reports, exit_code, counts, version)
    out += [no_ai, ""]
    if ctx.args.demo:
        out += [f"> {demo_note}", ""]
    out += _summary(stages, records)
    for stage, r in zip(stages, records):
        out += _part(ctx, stage, r, reports.get(stage.key))
    seen = {no_ai}
    for heading, titles, optional in MERGED_SECTIONS:
        lead = stale_output_notes(records) if heading == "Not assessed" else None
        out += _merged(stages, records, reports, heading, titles, seen, optional, lead)
    out += ["## Reproducibility", "",
            "- [reproducibility/commands.sh](reproducibility/commands.sh)",
            "- [reproducibility/environment.yml](reproducibility/environment.yml)",
            "- [reproducibility/checksums.sha256](reproducibility/checksums.sha256)"]
    for r in records:
        if not r["stale_output"]:
            out += _links(ctx, r["key"], "reproducibility")
    out += ["", "---", "", "## Disclaimer", "", f"*{DISCLAIMER}*", ""]
    return "\n".join(out)


# ----------------------------------------------------------------- report.html (from the merged markdown)

def _inline(text: str) -> str:
    t = html.escape(text, quote=False)
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    t = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", t)
    t = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", r"<em>\1</em>", t)
    t = re.sub(r"\[([^\]]+)\]\(([^)\s]+)\)", lambda m: f'<a href="{html.escape(m.group(2))}">{m.group(1)}</a>', t)
    return t


def _anchor(heading: str) -> str:
    m = re.match(r"Part (\d+)\b", heading)
    if m:
        return f"part-{m.group(1)}"
    return re.sub(r"[^a-z0-9]+", "-", heading.lower()).strip("-")


def _table(rows: list[str]) -> str:
    cells = [[c.strip().replace("\\|", "|") for c in re.split(r"(?<!\\)\|", r.strip().strip("|"))] for r in rows]
    body = [c for c in cells if not all(set(x) <= set("-: ") and x for x in c)]
    head, rest = body[0], body[1:]
    return ('<div class="table-wrap"><table><thead><tr>' + "".join(f"<th>{_inline(h)}</th>" for h in head)
            + "</tr></thead><tbody>" + "".join("<tr>" + "".join(f"<td>{_inline(c)}</td>" for c in row) + "</tr>"
                                                for row in rest) + "</tbody></table></div>")


def _figure(ctx, alt: str, rel: str) -> str:
    path = ctx.out / rel
    if not path.is_file():
        return ""
    data = base64.b64encode(path.read_bytes()).decode("ascii")
    return (f'<figure class="stage-figure"><img alt="{html.escape(alt)}" src="data:image/png;base64,{data}">'
            f"<figcaption>{html.escape(alt)}</figcaption></figure>")


# report.html only: long reference records under these headings (any level below `## `) are collapsed in a
# native <details> block, closed on screen, expanded for printing. The heading stays visible; report.md keeps
# everything in full. heading -> (summary label, what is counted).
COLLAPSED = {"Commands run": ("Commands run", "command"),
             "Commands planned (not run)": ("Commands planned, not run", "command"),
             "Read QC settings": ("Read QC settings", "setting")}
DETAILS_CSS = """
details.record-details { margin: 8px 0 16px; border: 1px solid #d0d7de; border-radius: 8px; padding: 6px 12px; }
details.record-details > summary { cursor: pointer; font-weight: 600; }
@media print {
  details.record-details > *, details.record-details::details-content { display: block; content-visibility: visible; }
}
"""
# Opens every collapsed record before printing and restores it after (CSS alone cannot open <details> in
# every browser). Presentation only; no content is added or removed.
PRINT_OPEN_JS = ("<script>(function(){var o=[];addEventListener('beforeprint',function(){"
                 "document.querySelectorAll('details.record-details:not([open])').forEach(function(d){"
                 "d.open=true;o.push(d);});});addEventListener('afterprint',function(){"
                 "o.forEach(function(d){d.open=false;});o=[];});})();</script>")


def _plural(n: int, word: str) -> str:
    return f"{n} {word}" + ("" if n == 1 else "s")


def collapsible_ranges(lines: list[str]) -> list[tuple[int, int, str]]:
    """(first body line, end line, summary text) for each COLLAPSED heading of level 3 or deeper. The body
    runs to the next heading of the same or a higher level (outside code fences)."""
    heads, fence = [], False
    for i, line in enumerate(lines):
        if line.startswith("```"):
            fence = not fence
        elif not fence and (m := re.match(r"(#{1,6}) (.*)", line)):
            heads.append((i, len(m.group(1)), m.group(2).strip()))
    found = []
    for k, (i, level, text) in enumerate(heads):
        if level < 3 or text not in COLLAPSED:
            continue
        end = next((j for j, lv, _ in heads[k + 1:] if lv <= level), len(lines))
        body = lines[i + 1:end]
        label, unit = COLLAPSED[text]
        if unit == "command":
            n, in_code = 0, False
            for ln in body:
                if ln.startswith("```"):
                    in_code = not in_code
                elif in_code and ln.strip() and not ln.startswith("#"):
                    n += 1
        else:
            n = max(0, sum(1 for ln in body if ln.startswith("|")) - 2)
        found.append((i + 1, end, f"{label} ({_plural(n, unit)}) - show"))
    return found


def markdown_to_html_blocks(md: str, ctx) -> tuple[list[str], list[tuple[str, str]]]:
    """Blocks of HTML and the (anchor, heading) list of `## ` headings, for the sticky nav. Long reference
    records (COLLAPSED) are wrapped in a closed <details> block."""
    lines = md.splitlines()
    blocks, nav, pos = [], [], 0
    for start, end, summary in collapsible_ranges(lines):
        b, n = _markdown_blocks("\n".join(lines[pos:start]), ctx)
        inner, n2 = _markdown_blocks("\n".join(lines[start:end]), ctx)
        blocks += b + [f'<details class="record-details"><summary>{html.escape(summary)}</summary>'
                       + "".join(inner) + "</details>"]
        nav += n + n2
        pos = end
    b, n = _markdown_blocks("\n".join(lines[pos:]), ctx)
    return blocks + b, nav + n


def _markdown_blocks(md: str, ctx) -> tuple[list[str], list[tuple[str, str]]]:
    lines = md.splitlines()
    blocks, nav, i = [], [], 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("```"):
            j = i + 1
            while j < len(lines) and not lines[j].startswith("```"):
                j += 1
            blocks.append("<pre><code>" + html.escape("\n".join(lines[i + 1:j]), quote=False) + "</code></pre>")
            i = j + 1
            continue
        if m := re.match(r"(#{1,6}) (.*)", line):
            level, text = len(m.group(1)), m.group(2)
            if level == 1:
                i += 1
                continue  # the page header carries the title
            anchor = _anchor(text)
            if level == 2:
                nav.append((anchor, text))
            blocks.append(f'<h{level} id="{anchor}">{_inline(text)}</h{level}>')
            i += 1
            continue
        if m := re.match(r"!\[([^\]]*)\]\(([^)]+)\)", line):
            blocks.append(_figure(ctx, m.group(1), m.group(2)))
            i += 1
            continue
        group_end = i
        while group_end < len(lines) and lines[group_end].strip() and not lines[group_end].startswith(("```", "#")):
            group_end += 1
        group = lines[i:group_end] or [line]
        i = max(group_end, i + 1)
        if not line.strip():
            continue
        if line.strip() == "---":
            blocks.append("<hr>")
        elif line.startswith("|"):
            blocks.append(_table(group))
        elif line.startswith(">"):
            inner = [g.lstrip(">").strip() for g in group]
            blocks.append('<div class="alert-box alert-box-info"><p>' + _inline(" ".join(inner)) + "</p></div>")
        elif line.startswith("- "):
            items, cur = [], None
            for g in group:
                if g.startswith("- "):
                    cur = g[2:]
                    items.append(cur)
                elif items:
                    items[-1] += " " + g.strip()
            blocks.append("<ul>" + "".join(f"<li>{_inline(x)}</li>" for x in items) + "</ul>")
        else:
            blocks.append("<p>" + "<br>".join(_inline(g.rstrip()) for g in group) + "</p>")
    return blocks, nav


def render_html(md: str, ctx, version: str) -> str:
    blocks, nav = markdown_to_html_blocks(md, ctx)
    b = HtmlReportBuilder("Microbiome Pipeline Report", "microbiome-pipeline", extra_css=NAV_CSS + DETAILS_CSS)
    b.add_header_block("Microbiome Pipeline Report", f"microbiome-pipeline {version}: reads → species tables → "
                                                     "group comparison")
    b.add_raw_html('<nav class="toc"><span class="toc-title">On this page</span>' + "".join(f'<a href="#{a}">{html.escape(t)}</a>' for a, t in nav)
                   + "</nav>")
    for block in blocks:
        b.add_raw_html(block)
    b.add_raw_html(PRINT_OPEN_JS)
    return b.render()


# ----------------------------------------------------------------- result.json

def stage_datasets(records: list[dict]) -> list[Dataset]:
    found = []
    for r in records:
        for d in r["datasets"]:
            try:
                found.append(Dataset(str(d.get("namespace", "")), str(d.get("name", "")), str(d.get("version", ""))))
            except ValueError:
                continue  # an incomplete or absolute entry is not copied
    return found


def clean_record(r: dict) -> dict:
    keep = ("number", "key", "title", "skill", "status", "exit_code", "reason", "counts_as_failure",
            "stage_status", "input_checksum", "summary", "warnings", "warnings_source", "stderr_tail",
            "stale_output")
    rec = {k: r.get(k) for k in keep}
    rec["output_folder"] = None if r["stale_output"] else f"{r['key']}/"
    return rec


# ----------------------------------------------------------------- reproducibility

def _repro_args(ctx) -> list:
    a = ctx.args
    cli: list = ["--demo"] if a.demo else ["--input", ReproPath(Path(a.input).expanduser().resolve())]
    for flag, dest in (("--metadata", "metadata"), ("--kraken2-db", "kraken2_db")):
        if getattr(a, dest):
            cli += [flag, ReproPath(Path(getattr(a, dest)).expanduser().resolve())]
    for flag, dest in (("--compare", "compare"), ("--cohort-note", "cohort_note"), ("--threads", "threads"),
                       ("--confidence", "confidence"), ("--read-length", "read_length"),
                       ("--bracken-threshold", "bracken_threshold"), ("--subsample-note", "subsample_note")):
        if getattr(a, dest) is not None:
            cli += [flag, shlex.quote(str(getattr(a, dest)))]  # the helper writes plain strings verbatim
    for flag, dest in (("--skip-fastp", "skip_fastp"), ("--check", "check")):
        if getattr(a, dest):
            cli.append(flag)
    return cli + ["--output", ReproPath(ctx.out, anchor="output_dir")]


def files_to_checksum(ctx, records: list[dict], own: list[Path]) -> list[Path]:
    """Every file this run wrote: its own files plus every file in the stage folders written by this run."""
    files = [p for p in own if p.is_file()]
    for r in records:
        folder = ctx.out / r["key"]
        if r["stale_output"] or not folder.is_dir() or folder.is_symlink():
            continue
        for root, dirs, names in os.walk(folder, followlinks=False):
            dirs.sort()
            for n in sorted(names):
                p = Path(root) / n
                if p.is_file() and not p.is_symlink():
                    files.append(p)
    return files


def write_repro(ctx, records: list[dict], own: list[Path], script_path: Path, repo_root: Path) -> list[Path]:
    stage_lines = [f"# Stage {r['number']}: {r['skill']} -> {r['key']}/ ({r['status']})" for r in records]
    commands = write_portable_commands_sh(ctx.out, ReproCommand(
        script_path=script_path.relative_to(repo_root), args=_repro_args(ctx), preflight=stage_lines,
        comment="Reproduce this ClawBio microbiome-pipeline run (each stage folder has its own commands.sh)"),
        repo_root=repo_root)
    try:
        pandas_pin = [f"pandas=={_pkg_version('pandas')}"]
    except PackageNotFoundError:
        pandas_pin = ["pandas"]
    env = write_environment_yml(ctx.out, "clawbio-microbiome-pipeline", pip_deps=pandas_pin,
                                conda_deps=["kraken2", "bracken", "fastp"], channels=["conda-forge", "bioconda"])
    checks = write_checksums(files_to_checksum(ctx, records, [*own, commands, env]), ctx.out, anchor=ctx.out)
    return [commands, env, checks]


# ----------------------------------------------------------------- entry points

def write_outputs(*, ctx, stages, records, exit_code, summary_counts, repo_root, script_path, skill_name,
                  demo_note, no_ai_line, copied_counts=None, clean_text=lambda text: text) -> list[Path]:
    version = skill_version(script_path)
    md_text = render_markdown(ctx=ctx, stages=stages, records=records, exit_code=exit_code, counts=summary_counts,
                              version=version, demo_note=demo_note, no_ai_fallback=no_ai_line,
                              clean_text=clean_text)
    md = ctx.out / "report.md"
    md.write_text(md_text, encoding="utf-8")
    page = write_html_report(ctx.out, "report.html", render_html(md_text, ctx, version))
    status = pipeline_status(records, exit_code)
    # Stage counts are copied from each stage's result.json summary (see copied_stage_counts), never recomputed.
    summary = {"pipeline_status": status, "mode": mode_of(ctx), "exit_code": exit_code, **summary_counts,
               **(copied_counts or {})}
    data = {"mode": mode_of(ctx), "inputs": input_names(ctx),
            "demo_note": demo_note if ctx.args.demo else None,
            "stage_order": [s.key for s in stages], "stages": [clean_record(r) for r in records]}
    first_sha = next((r["input_checksum"] for r in records if r["input_checksum"]), "") or ""
    result = write_result_json(ctx.out, skill_name, version, summary, data, input_checksum=first_sha,
                               datasets=stage_datasets(records), status=status, ok=exit_code == 0)
    own = [md, page, result]
    return own + write_repro(ctx, records, own, script_path, repo_root)


def print_summary(*, ctx, records, written, exit_code) -> None:
    print()
    print(f"Pipeline: {pipeline_status(records, exit_code)}")
    for r in records:
        print(f"  Stage {r['number']} {r['title']} ({r['skill']}): {stage_status_sentence(r)}")
    print("\nFiles written:")
    for p in written:
        print(f"  {p.relative_to(ctx.out).as_posix()}")
    for r in records:
        if (ctx.out / r["key"]).is_dir() and not r["stale_output"]:
            print(f"  {r['key']}/ (stage {r['number']} output folder)")
    print(f"\nOutput directory: {ctx.out}")
    print(f"\n{DISCLAIMER}")
