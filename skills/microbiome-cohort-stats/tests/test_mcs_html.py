"""report.html contract: offline, content parity with report.md / result.json, status badges,
client-side pagination markup that degrades to "all rows visible", deterministic output.

Expected values come from the run's own report.md, result.json and tables/*.csv (the documented
sources the HTML must mirror), never from the HTML renderer.
"""
from __future__ import annotations

import json
import re
from html.parser import HTMLParser
from pathlib import Path

import pandas as pd
import pytest

from clawbio.common.report import DISCLAIMER

SECTIONS = ["overview", "sample-qc", "alpha", "beta", "differential-abundance", "methods", "defaults",
            "limitations", "not-assessed", "reproducibility"]
STAMP = re.compile(r"\d{4}-\d{2}-\d{2} \d{2}:\d{2} UTC")


class _Text(HTMLParser):
    """Visible text of a page (script/style skipped), whitespace collapsed."""

    def __init__(self):
        super().__init__()
        self.parts: list[str] = []
        self._skip = 0

    def handle_starttag(self, tag, attrs):
        if tag in ("script", "style"):
            self._skip += 1

    def handle_endtag(self, tag):
        if tag in ("script", "style"):
            self._skip -= 1

    def handle_data(self, data):
        if not self._skip:
            self.parts.append(data)


def norm(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def page(out: Path) -> str:
    return (out / "report.html").read_text()


def text_of(h: str) -> str:
    p = _Text()
    p.feed(h)
    return norm("".join(p.parts))  # inline tags (badges) must not split the sentence


def summary(out: Path) -> dict:
    return json.loads((out / "result.json").read_text())["summary"]


def md_section_bullets(md: str, heading: str) -> list[str]:
    block = md.split(f"## {heading}\n", 1)[1].split("\n## ", 1)[0]
    return [ln[2:] for ln in block.splitlines() if ln.startswith("- ")]


def md_warnings(md: str) -> list[str]:
    return [ln[4:] for ln in md.splitlines() if ln.startswith("> - ")]


def table_html(h: str, tid: str) -> str:
    m = re.search(rf'<table id="{tid}">(.*?)</table>', h, re.S)
    assert m, f"table {tid} missing"
    return m.group(1)


def body_rows(table: str) -> list[str]:
    return re.findall(r"<tr[^>]*>.*?</tr>", table.split("<tbody>", 1)[1], re.S)


# --------------------------------------------------------------------------- offline and self-contained

def test_html_requests_no_external_resource(demo_out):
    h = page(demo_out())
    assert not re.search(r"""\s(?:src|href|srcset|action|poster)\s*=\s*["']?\s*(?:https?:)?//""", h, re.I)
    assert not re.search(r"""url\(\s*["']?\s*(?:https?:)?//""", h, re.I)
    assert "@import" not in h and "@font-face" not in h
    assert all(tag == "<script>" for tag in re.findall(r"<script[^>]*>", h)), "no script src"
    assert re.findall(r"<link[^>]*>", h) == []


def test_html_figures_are_embedded(demo_out):
    h = page(demo_out())
    srcs = re.findall(r'<img[^>]*\ssrc="([^"]*)"', h)
    assert srcs and all(s.startswith("data:image/png;base64,") for s in srcs)
    assert h.count("<figcaption") == len(srcs)


# --------------------------------------------------------------------------- structure and parity

def test_html_has_disclaimer_warning_block_and_every_section(demo_out):
    h = page(demo_out())
    t = text_of(h)
    assert DISCLAIMER in t
    assert "DATA QUALITY WARNING" in t
    for sid in SECTIONS:
        assert f'id="{sid}"' in h, sid
        assert f'href="#{sid}"' in h, f"nav link {sid}"
    assert 'class="mcs-nav"' in h
    # the warning block sits before the first result section
    assert h.index("DATA QUALITY WARNING") < h.index('id="sample-qc"')


def test_html_keeps_every_warning_limitation_and_not_assessed_item_of_report_md(demo_out):
    out = demo_out()
    md = (out / "report.md").read_text()
    t = text_of(page(out))
    items = md_warnings(md) + md_section_bullets(md, "Limitations") + md_section_bullets(md, "Not assessed")
    assert len(items) >= 10
    for it in items:
        assert norm(it) in t, it


def test_html_keeps_every_warning_on_the_unequal_spread_run(spread_out):
    out = spread_out()
    md = (out / "report.md").read_text()
    t = text_of(page(out))
    for it in md_warnings(md) + md_section_bullets(md, "Limitations") + md_section_bullets(md, "Not assessed"):
        assert norm(it) in t, it


def test_summary_card_values_equal_result_json_summary(demo_out):
    out = demo_out()
    s = summary(out)
    h = page(out)
    cards = re.findall(r'data-key="(\w+)">([^<]*)<', h)
    keys = {k for k, _ in cards}
    for k in ("samples_passed", "samples_excluded", "negative_controls_flagged", "controls_total", "groups_tested",
              "comparisons_tested", "species_tested", "species_significant", "insufficient_evidence_group_size",
              "insufficient_evidence_dispersion", "insufficient_evidence_paired_design"):
        assert k in keys, k
    for k, v in cards:
        assert v == str(int(s[k])), (k, v, s[k])


def test_da_table_lists_every_tested_species_significant_first(demo_out):
    out = demo_out()
    s = summary(out)
    csv = pd.read_csv(out / "tables" / "differential_abundance.csv")
    rows = body_rows(table_html(page(out), "t-da"))
    assert len(rows) == len(csv) == s["species_tested"]
    joined = "".join(rows)
    for sp in csv["species"]:
        assert f">{sp}<" in joined, sp
    sig = [i for i, r in enumerate(rows) if 'class="is-sig"' in r]
    assert len(sig) == s["species_significant"] == int(csv["significant"].sum())
    assert sig == list(range(len(sig))), "significant rows come first"
    first_cell = [re.search(r"<td[^>]*>(.*?)</td>", rows[i], re.S).group(1) for i in sig]
    assert {re.sub(r"<[^>]+>", "", c).strip() for c in first_cell} == set(csv.loc[csv["significant"], "species"])


# --------------------------------------------------------------------------- pagination

def test_long_tables_carry_pagination_filter_and_page_size_controls(demo_out):
    h = page(demo_out())
    box = h[h.index('<table id="t-da">') - 3000:h.index('<table id="t-da">')]
    assert 'data-paged="1"' in box
    for cls in ("mcs-filter", "mcs-size", "mcs-sig"):
        assert f'class="{cls}"' in box, cls
    for val, label in (("10", "10"), ("25", "25"), ("50", "50"), ("0", "all")):
        assert re.search(rf'<option value="{val}"[^>]*>{label}</option>', box), label
    after = h[h.index('<table id="t-da">'):]
    after = after[:after.index("</table>") + 600]
    for cls in ("mcs-prev", "mcs-next", "mcs-range"):
        assert cls in after, cls
    # sample QC (19 rows) is paged too; the 3-row alpha median table is not
    assert re.search(r'data-paged="1">(?:(?!<table).)*<table id="t-qc">', h, re.S)
    assert re.search(r'data-paged="0">(?:(?!<table).)*<table id="t-alpha">', h, re.S)


def test_all_rows_are_visible_without_js_and_when_printing(demo_out):
    h = page(demo_out())
    assert not re.search(r"<tr[^>]*\shidden", h), "no row hidden server-side"
    assert re.search(r'class="mcs-(?:tools|pager)" hidden', h), "controls hidden until JS runs"
    css = h[h.index("@media print", h.index("mcs-")):]
    assert re.search(r"tr\[hidden\]\s*\{\s*display:\s*table-row\s*!important", css)


# --------------------------------------------------------------------------- badges, sign-off marks, colour schemes

def test_status_words_are_badges_with_the_word_kept(demo_out):
    h = page(demo_out())
    qc = table_html(h, "t-qc")
    assert re.search(r'<span class="mb mb-bad">excluded</span>', qc)
    assert re.search(r'<span class="mb mb-ok">passed</span>', qc)
    assert '<span class="mb mb-na">insufficient evidence</span>' in table_html(h, "t-alpha")
    assert '<span class="mb mb-sig">significant</span>' in table_html(h, "t-da")
    assert '<span class="mb mb-warn">flagged</span>' in h
    # green is only ever "passed"; insufficient evidence / not assessed are never green
    assert set(re.findall(r'class="mb mb-ok">([^<]*)<', h)) == {"passed"}
    for word in ("insufficient evidence", "not assessed"):
        for tone in re.findall(rf'class="mb mb-(\w+)">{word}<', h, re.I):
            assert tone == "na", (word, tone)


def test_unequal_spread_verdict_is_a_neutral_insufficient_evidence_badge(spread_out):
    beta = table_html(page(spread_out()), "t-beta")
    assert '<span class="mb mb-na">insufficient evidence</span>' in beta


def test_unsigned_values_are_visibly_marked_as_proposed_defaults(demo_out):
    h = page(demo_out())
    assert h.count('<span class="mb mb-pd"') >= 3
    assert "TODO" not in h
    assert "Defaults awaiting sign-off" in text_of(h)


def test_light_and_dark_colour_schemes_and_print_styles(demo_out):
    h = page(demo_out())
    assert "prefers-color-scheme: dark" in h
    assert "@media print" in h


# --------------------------------------------------------------------------- determinism

@pytest.mark.slow
def test_two_demo_runs_give_byte_identical_html_apart_from_the_timestamp(cli, tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    assert cli("--demo", "--output", a) == 0 and cli("--demo", "--output", b) == 0
    ha, hb = STAMP.sub("<ts>", page(a)), STAMP.sub("<ts>", page(b))
    assert ha == hb
