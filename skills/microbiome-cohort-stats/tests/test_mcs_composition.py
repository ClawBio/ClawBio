"""Taxonomic composition (stacked bars of species-level relative abundance), descriptive only.

Module under test: microbiome_cohort_stats_composition.py (loaded by path). Every cohort here is
SYNTHETIC, built in this file; no real person's data.
"""
from __future__ import annotations

import html
import importlib.util
import json
import math
import struct
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
MODULE = SKILL_DIR / "microbiome_cohort_stats_composition.py"
BRACKEN_HEADER = ("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads"
                  "\tfraction_total_reads")

CAVEAT_DESCRIPTIVE = "Descriptive only. No statistical test is applied to this figure."
CAVEAT_DENOMINATOR = ("Percentages are shares of reads classified to species, after removal of the Homo sapiens "
                      "row. Unclassified reads are not shown.")
CAVEAT_RELATIVE = "A species' share can rise because another falls. Shares are relative, not absolute amounts."
CAVEAT_COVERAGE = ("Classified share differs between groups, so the bars cover different fractions of each "
                   "group's reads. See Classified share in the header.")


@pytest.fixture(scope="module")
def comp():
    name = "microbiome_cohort_stats_composition_under_test"
    if name not in sys.modules:
        if not MODULE.exists():
            pytest.fail(f"{MODULE.name} does not exist yet (red phase)")
        spec = importlib.util.spec_from_file_location(name, MODULE)
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        spec.loader.exec_module(mod)
    return sys.modules[name]


def write_cohort(root: Path, table: pd.DataFrame, groups: dict[str, str]) -> tuple[Path, Path]:
    bdir = root / "bracken"
    bdir.mkdir(parents=True)
    for sid, r in table.iterrows():
        tot = float(r.sum())
        lines = [BRACKEN_HEADER] + [f"{sp}\t{900100 + j}\tS\t{int(v)}\t0\t{int(v)}\t{v / tot:.5f}"
                                    for j, (sp, v) in enumerate(r.items()) if v > 0]
        (bdir / f"{sid}.bracken").write_text("\n".join(lines) + "\n")
    sheet = root / "sample_sheet.csv"
    sheet.write_text("# SYNTHETIC test data, not from any person\nsample_id,group,sample_type\n"
                     + "\n".join(f"{s},{g},sample" for s, g in groups.items()) + "\n")
    return bdir, sheet


def png_size(path: Path) -> tuple[int, int]:
    return struct.unpack(">II", path.read_bytes()[16:24])


# --------------------------------------------------------------------------- known answer

# Counts (Bracken new_est_reads) for species X, Y, Z. Group A totals differ between samples on purpose.
KA_COUNTS = {
    "A01": (240_000, 120_000, 40_000),   # 60 / 30 / 10 %
    "A02": (50_000, 30_000, 20_000),     # 50 / 30 / 20 %
    "A03": (40_000, 40_000, 20_000),     # 40 / 40 / 20 %
    "A04": (50_000, 25_000, 25_000),     # 50 / 25 / 25 %
    "A05": (50_000, 25_000, 25_000),     # 50 / 25 / 25 %
    "B01": (20_000, 60_000, 120_000),    # 10 / 30 / 60 %
    "B02": (40_000, 40_000, 120_000),    # 20 / 20 / 60 %
    "B03": (20_000, 80_000, 100_000),    # 10 / 40 / 50 %
    "B04": (40_000, 60_000, 100_000),    # 20 / 30 / 50 %
    "B05": (30_000, 60_000, 110_000),    # 15 / 30 / 55 %
}


def ka_table() -> pd.DataFrame:
    return pd.DataFrame({s: dict(zip(("Synthetic X", "Synthetic Y", "Synthetic Z"), v))
                         for s, v in KA_COUNTS.items()}).T


def test_known_answer_percentages_and_group_means(comp):
    """Worked by hand from KA_COUNTS (percent per sample in the comments above).

    Group A means: X (60+50+40+50+50)/5 = 50; Y (30+30+40+25+25)/5 = 30; Z (10+20+20+25+25)/5 = 20.
    Group B means: X (10+20+10+20+15)/5 = 15; Y (30+20+40+30+30)/5 = 30; Z (60+60+50+50+55)/5 = 55.
    All 10 samples: X 32.5, Y 30, Z 37.5, so the order is Z, X, Y.
    Pooled reads would give A's X as 430,000 / 800,000 = 53.75%, not 50: the mean is of proportions.
    With 2 species shown, Y goes to Other: Other = 30 in A and 30 in B.
    """
    t = ka_table()
    groups = {s: s[0] for s in t.index}
    c = comp.compute_composition(t, groups, ["A", "B"], below_min=set(), n_top=2)
    assert c["species_shown"] == ["Synthetic Z", "Synthetic X"]
    assert c["other_included"] is True
    assert c["per_sample"].loc["A01", "Synthetic X"] == pytest.approx(60.0, abs=1e-9)
    assert c["per_sample"].loc["B05", "Synthetic Z"] == pytest.approx(55.0, abs=1e-9)
    gm = c["group_means"]
    assert gm["A"]["percent"]["Synthetic X"] == pytest.approx(50.0, abs=1e-9)
    assert gm["A"]["percent"]["Synthetic Z"] == pytest.approx(20.0, abs=1e-9)
    assert gm["A"]["percent"][comp.OTHER] == pytest.approx(30.0, abs=1e-9)
    assert gm["B"]["percent"]["Synthetic X"] == pytest.approx(15.0, abs=1e-9)
    assert gm["B"]["percent"]["Synthetic Z"] == pytest.approx(55.0, abs=1e-9)
    assert gm["B"]["percent"][comp.OTHER] == pytest.approx(30.0, abs=1e-9)
    assert gm["A"]["n"] == 5 and gm["B"]["n"] == 5
    assert c["mean_all"]["Synthetic Z"] == pytest.approx(37.5, abs=1e-9)


def test_known_answer_end_to_end_tables(analyse, tmp_path):
    """Same cohort through main(): 3 species < 10, so every species is shown and there is no Other."""
    t = ka_table()
    rc, out = analyse(*write_cohort(tmp_path / "ka", t, {s: s[0] for s in t.index}))
    assert rc == 0
    gm = pd.read_csv(out / "tables" / "composition_group_mean.csv")
    assert list(gm.columns) == ["group", "n", "species", "mean_relative_abundance_percent"]
    assert "Other species" not in set(gm["species"])
    got = {(r.group, r.species): r.mean_relative_abundance_percent for r in gm.itertuples()}
    assert got[("A", "Synthetic X")] == pytest.approx(50.0, abs=1e-9)
    assert got[("B", "Synthetic Z")] == pytest.approx(55.0, abs=1e-9)
    assert list(gm.loc[gm["group"] == "A", "species"]) == ["Synthetic Z", "Synthetic X", "Synthetic Y"]
    long = pd.read_csv(out / "tables" / "composition_relative_abundance.csv")
    assert list(long.columns) == ["sample_id", "group", "species", "relative_abundance_percent",
                                  "shown_in_figure"]
    assert long.loc[(long.sample_id == "B03") & (long.species == "Synthetic Y"),
                    "relative_abundance_percent"].item() == pytest.approx(40.0, abs=1e-9)
    res = json.loads((out / "result.json").read_text())
    assert res["summary"]["composition_species_shown"] == 3
    d = res["data"]["composition"]
    assert d["species_shown"] == ["Synthetic Z", "Synthetic X", "Synthetic Y"]
    assert d["top_n"] == 10
    assert d["group_mean_percent"]["A"]["Synthetic X"] == pytest.approx(50.0, abs=1e-6)
    assert "unrarefied" in d["denominator"]


# --------------------------------------------------------------------------- top N, ties, Other

def test_top_n_tie_break_by_name_and_other_is_100_minus_shown(comp):
    # 12 species; "Synthetic b" and "Synthetic a" have identical counts everywhere (a tie).
    rows = {}
    for i, s in enumerate(["S1", "S2", "S3"]):
        r = {f"Synthetic sp{j:02d}": (13 - j) * 1000 + 7 * i for j in range(10)}
        r["Synthetic b"] = 20_000
        r["Synthetic a"] = 20_000
        rows[s] = r
    t = pd.DataFrame(rows).T
    c = comp.compute_composition(t, {s: "G" for s in t.index}, ["G"], below_min=set(), n_top=10)
    assert c["species_shown"][:2] == ["Synthetic a", "Synthetic b"]  # tie broken by name
    assert len(c["species_shown"]) == 10
    hidden = sorted(set(t.columns) - set(c["species_shown"]))
    assert hidden == ["Synthetic sp08", "Synthetic sp09"]
    shown = c["shown_matrix"]
    assert list(shown.columns) == c["species_shown"] + [comp.OTHER]
    for s in t.index:
        assert shown.loc[s, comp.OTHER] == pytest.approx(100 - shown.loc[s, c["species_shown"]].sum(), abs=1e-9)


def test_fewer_than_n_species_has_no_other(comp):
    t = pd.DataFrame({"S1": {"Synthetic a": 5, "Synthetic b": 5}}).T
    c = comp.compute_composition(t, {"S1": "G"}, ["G"], below_min=set(), n_top=10)
    assert c["other_included"] is False
    assert comp.OTHER not in c["shown_matrix"].columns


def test_homo_sapiens_row_is_left_out_of_the_denominator(comp):
    t = pd.DataFrame({"S1": {"Synthetic a": 50, "Synthetic b": 50, "Homo sapiens": 900}}).T
    c = comp.compute_composition(t, {"S1": "G"}, ["G"], below_min=set())
    assert "Homo sapiens" not in c["per_sample"].columns
    assert c["per_sample"].loc["S1", "Synthetic a"] == pytest.approx(50.0)
    assert c["host_rows_removed"] == 1


# --------------------------------------------------------------------------- properties

@st.composite
def cohorts(draw):
    n_sp = draw(st.integers(1, 14))
    n = draw(st.integers(1, 8))
    rows = draw(st.lists(st.lists(st.integers(0, 1000), min_size=n_sp, max_size=n_sp), min_size=n, max_size=n))
    arr = np.array(rows, dtype=float)
    zero_rows = draw(st.lists(st.booleans(), min_size=n, max_size=n))
    for i, z in enumerate(zero_rows):
        if z:
            arr[i] = 0.0
    arr[0, 0] = max(arr[0, 0], 1.0)  # at least one sample with reads
    ids = [f"S{i:02d}" for i in range(n)]
    groups = {s: draw(st.sampled_from(["g1", "g2", "g3"])) for s in ids}
    return pd.DataFrame(arr, index=ids, columns=[f"Synthetic sp{j:02d}" for j in range(n_sp)]), groups


def _gorder(groups):
    return sorted(set(groups.values()))


@settings(deadline=None, max_examples=60)
@given(cohorts())
def test_percentages_sum_to_100_bounded_and_finite(comp, data):
    t, groups = data
    c = comp.compute_composition(t, groups, _gorder(groups), below_min=set())
    pct = c["per_sample"]
    assert np.isfinite(pct.to_numpy()).all()
    assert ((pct.to_numpy() >= 0) & (pct.to_numpy() <= 100 + 1e-9)).all()
    assert np.allclose(pct.sum(axis=1), 100.0, atol=1e-9)
    assert np.allclose(c["shown_matrix"].sum(axis=1), 100.0, atol=1e-9)
    long, gm = comp.composition_tables(c)
    for df in (long, gm):
        num = df.select_dtypes("number").to_numpy(dtype=float)
        assert np.isfinite(num).all()
    for s, sub in long.groupby("sample_id"):
        assert sub["relative_abundance_percent"].sum() == pytest.approx(100.0, abs=1e-9)
    # zero-depth samples are dropped, never drawn as NaN bars
    zero = [s for s in t.index if t.loc[s].sum() == 0]
    assert not set(zero) & set(pct.index)


@settings(deadline=None, max_examples=60)
@given(cohorts(), st.randoms(use_true_random=False))
def test_output_does_not_depend_on_input_order(comp, data, rnd):
    t, groups = data
    rows, cols = list(t.index), list(t.columns)
    rnd.shuffle(rows)
    rnd.shuffle(cols)
    a = comp.compute_composition(t, groups, _gorder(groups), below_min=set())
    b = comp.compute_composition(t.loc[rows, cols], dict(reversed(list(groups.items()))), _gorder(groups),
                                 below_min=set())
    assert a["species_shown"] == b["species_shown"]
    for x, y in zip(comp.composition_tables(a), comp.composition_tables(b)):
        pd.testing.assert_frame_equal(x, y)


@settings(deadline=None, max_examples=60)
@given(cohorts())
def test_group_mean_lies_between_sample_min_and_max(comp, data):
    t, groups = data
    c = comp.compute_composition(t, groups, _gorder(groups), below_min=set())
    sm = c["shown_matrix"]
    for g, v in c["group_means"].items():
        ids = [s for s in sm.index if groups[s] == g]
        for sp, m in v["percent"].items():
            assert sm.loc[ids, sp].min() - 1e-9 <= m <= sm.loc[ids, sp].max() + 1e-9


# --------------------------------------------------------------------------- report

def test_demo_report_has_the_section_figures_and_caveats(demo_out):
    out = demo_out()
    md = (out / "report.md").read_text()
    assert "\n## Taxonomic composition\n" in md
    i = md.index("\n## Taxonomic composition\n")
    assert md.index("\n## Sample QC\n") < i < md.index("\n## Alpha diversity")
    block = md[i:].split("\n## ", 2)[1]
    for c in (CAVEAT_DESCRIPTIVE, CAVEAT_DENOMINATOR, CAVEAT_RELATIVE):
        assert c in block
    assert CAVEAT_COVERAGE not in md
    assert "figures/composition_by_sample.png" in block and "figures/composition_by_group.png" in block
    assert "display choice" in block
    assert "—" not in block
    for f in ("composition_by_sample.png", "composition_by_group.png"):
        assert (out / "figures" / f).is_file()
    h = html.unescape((out / "report.html").read_text())
    assert 'id="composition"' in h and 'href="#composition"' in h
    assert h.index('id="sample-qc"') < h.index('id="composition"') < h.index('id="alpha"')
    assert "figures/composition_by_sample.png" in h and "figures/composition_by_group.png" in h
    for c in (CAVEAT_DESCRIPTIVE, CAVEAT_RELATIVE):
        assert c in h
    # the group below the minimum size (C, n=2) is drawn hatched and named in the report
    assert "C (n=2, below minimum group size)" in block
    sums = (out / "reproducibility" / "checksums.sha256").read_text()
    for f in ("figures/composition_by_sample.png", "figures/composition_by_group.png",
              "tables/composition_relative_abundance.csv", "tables/composition_group_mean.csv"):
        assert f in sums


def _record(path: Path, shares: dict[str, float]) -> Path:
    path.write_text(json.dumps({
        "skill": "microbiome-read-profiler", "version": "0.1.0", "datasets": [],
        "data": {"parameters": {"confidence": 0.1}, "tools": {},
                 "samples": [{"sample_id": s, "classified_pct": v} for s, v in shares.items()]}}))
    return path


@pytest.mark.parametrize("b_share,expected", [(85.0, True), (61.0, False)])
def test_coverage_caveat_only_when_classified_share_differs(analyse, tmp_path, b_share, expected):
    t = ka_table()
    bdir, sheet = write_cohort(tmp_path / "c", t, {s: s[0] for s in t.index})
    rec = _record(tmp_path / "rec.json", {s: (60.0 if s.startswith("A") else b_share) for s in t.index})
    rc, out = analyse(bdir, sheet, "--profiler-record", rec)
    assert rc == 0
    block = (out / "report.md").read_text().split("\n## Taxonomic composition\n", 1)[1].split("\n## ", 1)[0]
    assert (CAVEAT_COVERAGE in block) is expected


# --------------------------------------------------------------------------- edge cases end to end

def _many(n_samples: int, n_species: int, groups_of) -> tuple[pd.DataFrame, dict[str, str]]:
    ids = [f"S{i:03d}" for i in range(n_samples)]
    rows = {s: {f"Synthetic sp{j:02d}": 1000 * ((i * 7 + j * 3) % 11 + 1) + 50_000 * (j == 0)
                for j in range(n_species)} for i, s in enumerate(ids)}
    return pd.DataFrame(rows).T, {s: groups_of(i) for i, s in enumerate(ids)}


@pytest.mark.parametrize("case", ["one_sample", "one_group", "dollar_underscore", "sixty"])
def test_edge_cohorts_run_and_figures_stay_a_sane_size(analyse, tmp_path, case):
    if case == "one_sample":
        t, g = _many(1, 4, lambda i: "solo")
    elif case == "one_group":
        t, g = _many(6, 12, lambda i: "only")
    elif case == "dollar_underscore":
        t, g = _many(10, 12, lambda i: "A $x$" if i < 5 else "B_y")
        t.columns = [f"Synthetic $sp_{j}$ {c[-2:]}" if j % 2 else f"_Synthetic_{c}" for j, c in enumerate(t.columns)]
    else:
        t, g = _many(60, 30, lambda i: ["mother", "infant", "other"][i % 3])
    rc, out = analyse(*write_cohort(tmp_path / case, t, g))
    assert rc == 0
    for f in ("composition_by_sample.png", "composition_by_group.png"):
        w, h = png_size(out / "figures" / f)
        assert 200 <= w <= 3000 and 200 <= h <= 1400, (f, w, h)
    long = pd.read_csv(out / "tables" / "composition_relative_abundance.csv")
    assert np.isfinite(long["relative_abundance_percent"]).all()
    assert math.isclose(long.groupby("sample_id")["relative_abundance_percent"].sum().min(), 100, abs_tol=1e-9)
