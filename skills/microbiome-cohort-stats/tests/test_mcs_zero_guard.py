"""Changes from the first real-data run (science review ferretti-slice r1, 5 Dec 2026).

1. DA zero guard: a species with q < alpha is CALLED only if it is observed (count > 0) in at least
   k = max(MIN_GROUP_SIZE, ceil(n_higher / 2)) samples of the group called higher; otherwise
   "insufficient evidence: difference rests on zeros". Team rule; k is TODO(science-lead).
2. Presence/absence label for called species observed in 0/n of the other group.
3. --profiler-record: classified share per sample, per-group range, coverage warning; "not provided" line.
4. Pairing wording: p-values "probably too small".
5. --cohort-note and the scope lines for real (unlabelled) input.

All count tables here are SYNTHETIC, built by hand in this file.
"""
from __future__ import annotations

import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
FX = SKILL_DIR / "tests" / "fixtures"
SPREAD = SKILL_DIR / "examples" / "unequal_spread"
PAIRED = FX / "paired_groups"


def result(out: Path) -> dict:
    return json.loads((out / "result.json").read_text())


def report(out: Path) -> str:
    return (out / "report.md").read_text()


def section(text: str, title: str) -> str:
    parts = text.split(f"## {title}", 1)
    assert len(parts) == 2, f"no '## {title}' section"
    return parts[1].split("\n## ", 1)[0]


def module(mcs):
    mcs.MIN_GROUP_SIZE  # load
    return sys.modules["microbiome_cohort_stats_under_test"]


# --------------------------------------------------------------------------- hand-built count table

M = [f"M{i}" for i in range(1, 7)]   # "mother"-like group: rich profiles, few zeros
I = [f"I{i}" for i in range(1, 7)]   # "infant"-like group: many zeros (6 adult-only species absent)


def zero_heavy_table() -> pd.DataFrame:
    """SYNTHETIC 6 vs 6 table copying the pattern of the real run.

    - Core1..Core4: in every sample.
    - Adult1..Adult6: in every M sample, absent from every I sample (I rows get many zeros, so a zero
      cell in I has a HIGHER CLR than a zero cell in M: lower geometric mean).
    - Sparse: observed in 2/6 I (I1, I2), 0/6 M. Its I zeros still out-rank every M zero, so the
      Wilcoxon test sees complete separation (exact p = 2 / C(12, 6) = 2/924), q < 0.05, yet the
      difference rests on zeros: must abstain.
    - Full: observed in 6/6 I, 0/6 M: must be called, labelled presence/absence.
    - Shared: observed in every sample, much higher in I: called, CLR wording.
    Counts vary per sample so no CLR values tie (exact method)."""
    rows = {}
    for j, s in enumerate(M):
        r = {f"Core{c}": 1000 + 37 * j + 11 * c for c in range(1, 5)}
        r |= {f"Adult{c}": 300 + 41 * j + 13 * c for c in range(1, 7)}
        r |= {"Sparse": 0, "Full": 0, "Shared": 10 + j}
        rows[s] = r
    for j, s in enumerate(I):
        r = {f"Core{c}": 1100 + 29 * j + 7 * c for c in range(1, 5)}
        r |= {f"Adult{c}": 0 for c in range(1, 7)}
        r |= {"Sparse": 50 + j if j < 2 else 0, "Full": 120 + 17 * j, "Shared": 500 + 23 * j}
        rows[s] = r
    return pd.DataFrame(rows).T.astype(float).sort_index(axis=1)


def run_da(mcs, table: pd.DataFrame, ids_a=M, ids_b=I, a="M", b="I") -> dict:
    return mcs.run_differential_abundance(table, list(ids_a), list(ids_b), a, b)


def row(da: dict, species: str) -> dict:
    return next(r for r in da["results"] if r["species"] == species)


def test_exact_p_for_complete_separation_is_2_over_924(mcs):
    """Known answer: two-sided exact Mann-Whitney with 6 vs 6 and complete separation has
    p = 2 / C(12, 6) = 2/924 = 0.00216 (the review's 'exact p 0.002')."""
    da = run_da(mcs, zero_heavy_table())
    r = row(da, "Sparse")
    assert r["method"] == "exact"
    assert r["p_value"] == pytest.approx(2 / math.comb(12, 6))
    assert r["higher_in"] == "I"


def test_species_seen_in_2_of_6_of_the_higher_group_abstains_despite_q_below_alpha(mcs):
    da = run_da(mcs, zero_heavy_table())
    r = row(da, "Sparse")
    assert r["q_value"] < 0.05, "precondition: the zero-floor artefact reaches q < 0.05"
    assert r["n_observed_I"] == 2 and r["n_observed_M"] == 0
    assert r["status"] == "insufficient_evidence_zeros"
    assert r["significant"] is False
    assert r["result"] == "insufficient evidence: difference rests on zeros (observed in 2/6 I)"
    assert "Sparse" not in {d["species"] for d in da["significant"]}
    assert "Sparse" in {d["species"] for d in da["abstained_zero_guard"]}


def test_species_seen_in_6_of_6_vs_0_of_6_is_called_and_labelled_presence_absence(mcs):
    da = run_da(mcs, zero_heavy_table())
    r = row(da, "Full")
    assert r["q_value"] < 0.05 and r["significant"] is True
    assert r["status"] == "called_presence_absence"
    assert r["result"].startswith("detected in 6/6 I vs 0/6 M: presence/absence difference")
    assert "zero-floor value" in r["result"] and "not interpretable" in r["result"]
    assert "higher CLR" not in r["result"]


def test_species_seen_in_both_groups_keeps_the_clr_wording(mcs):
    da = run_da(mcs, zero_heavy_table())
    r = row(da, "Shared")
    assert r["significant"] is True and r["status"] == "called_clr_shift"
    assert r["result"].startswith("higher CLR in I") and "not an absolute abundance change" in r["result"]


def test_bh_stays_over_all_tested_species(mcs):
    """The guard runs after BH: q values are those of BH over every tested species (Benjamini &
    Hochberg 1995), not over the called subset."""
    da = run_da(mcs, zero_heavy_table())
    p = [r["p_value"] for r in da["results"]]
    q = mcs.bh_adjust(p)
    assert [r["q_value"] for r in da["results"]] == pytest.approx(list(q))
    assert da["species_tested"] == 13


def test_counts_by_kind_are_separate(mcs):
    da = run_da(mcs, zero_heavy_table())
    n_q = sum(r["q_value"] < 0.05 for r in da["results"])
    called = [r for r in da["results"] if r["significant"]]
    assert len(da["significant"]) == len(called)
    assert len(called) + len(da["abstained_zero_guard"]) == n_q
    assert da["n_called_presence_absence"] == sum(r["status"] == "called_presence_absence" for r in called)
    assert da["n_called_clr_shift"] == sum(r["status"] == "called_clr_shift" for r in called)
    assert da["n_called_presence_absence"] >= 1 and da["n_called_clr_shift"] >= 1


@pytest.mark.parametrize("n_higher, mgs, k", [(6, 5, 5), (6, 2, 3), (6, 7, 7), (10, 5, 5), (11, 5, 6), (20, 5, 10)])
def test_zero_guard_k_is_max_of_min_group_size_and_half_the_higher_group(mcs, monkeypatch, n_higher, mgs, k):
    monkeypatch.setattr(module(mcs), "MIN_GROUP_SIZE", mgs)
    assert mcs.zero_guard_k(n_higher) == k


def test_zero_guard_follows_min_group_size_at_call_time(mcs, monkeypatch):
    monkeypatch.setattr(module(mcs), "MIN_GROUP_SIZE", 7)  # k = 7 > 6: even 6/6 abstains
    da = run_da(mcs, zero_heavy_table())
    assert row(da, "Full")["status"] == "insufficient_evidence_zeros"
    assert da["zero_guard_k"] == {"M": 7, "I": 7}


@settings(deadline=None, max_examples=200)
@given(q=st.floats(0, 1), n_higher=st.integers(1, 30), data=st.data())
def test_fewer_observations_in_the_higher_group_never_turn_an_abstention_into_a_call(mcs, q, n_higher, data):
    obs = data.draw(st.integers(0, n_higher))
    fewer = data.draw(st.integers(0, obs))
    n_lower = data.draw(st.integers(1, 30))
    obs_lower = data.draw(st.integers(0, n_lower))
    before = mcs.da_call(q, obs, n_higher, obs_lower)
    after = mcs.da_call(q, fewer, n_higher, obs_lower)
    if before == "insufficient_evidence_zeros":
        assert after == "insufficient_evidence_zeros"
    assert after != "not_significant" or before == "not_significant"


@st.composite
def sparse_tables(draw):
    n_a, n_b = draw(st.integers(5, 7)), draw(st.integers(5, 7))
    s = draw(st.integers(3, 8))
    cells = st.integers(0, 400) | st.just(0)
    data = np.array(draw(st.lists(st.lists(cells, min_size=s, max_size=s), min_size=n_a + n_b,
                                  max_size=n_a + n_b)), dtype=float)
    data[:, 0] = np.maximum(data[:, 0], 1)
    ids_a = [f"a{i}" for i in range(n_a)]
    ids_b = [f"b{i}" for i in range(n_b)]
    return pd.DataFrame(data, index=ids_a + ids_b, columns=[f"sp{j}" for j in range(s)]), ids_a, ids_b


@settings(deadline=None, max_examples=60)
@given(sparse_tables())
def test_zeroing_the_higher_group_never_turns_an_abstention_into_a_call_in_that_direction(mcs, case):
    """End to end: for every abstained species, set its observed cells in the group called higher to 0
    and re-run. It is never then called higher in that group. (Zeroing can flip which group is higher,
    with q and direction recomputed; a call in the OTHER direction is then a different finding.)"""
    table, ids_a, ids_b = case
    da = mcs.run_differential_abundance(table, ids_a, ids_b, "a", "b")
    for r in da.get("results", []):
        if r["status"] != "insufficient_evidence_zeros":
            continue
        t2 = table.copy()
        hi = ids_a if r["higher_in"] == "a" else ids_b
        t2.loc[hi, r["species"]] = 0.0
        if t2.sum(axis=1).min() <= 0:
            continue
        da2 = mcs.run_differential_abundance(t2, ids_a, ids_b, "a", "b")
        r2 = next((x for x in da2.get("results", []) if x["species"] == r["species"]), None)
        assert r2 is None or not (r2["significant"] and r2["higher_in"] == r["higher_in"])


# --------------------------------------------------------------------------- end-to-end on a Bracken cohort

BRACKEN_HEADER = ("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads"
                  "\tfraction_total_reads")


def write_cohort(tmp_path: Path, table: pd.DataFrame, label: bool = True, scale: int = 60) -> tuple[Path, Path]:
    """Bracken dir + sample sheet from a count table (counts multiplied by `scale` to pass the 50k gate)."""
    bdir = tmp_path / "zh" / "bracken"
    bdir.mkdir(parents=True)
    for sid, r in table.iterrows():
        lines = [BRACKEN_HEADER]
        tot = float(r.sum() * scale)
        for j, (sp, v) in enumerate(r.items()):
            if v > 0:
                n = int(v * scale)
                lines.append(f"Synthetic {sp.lower()}\t{900100 + j}\tS\t{n}\t0\t{n}\t{n / tot:.5f}")
        (bdir / f"{sid}.bracken").write_text("\n".join(lines) + "\n")
    sheet = tmp_path / "zh" / "sample_sheet.csv"
    head = "# SYNTHETIC test data, not from any person\n" if label else ""
    rows = [f"{s},{'M' if s.startswith('M') else 'I'},sample" for s in table.index]
    sheet.write_text(head + "sample_id,group,sample_type\n" + "\n".join(rows) + "\n")
    return bdir, sheet


def test_csv_has_observed_columns_and_status_and_summary_counts_abstentions(analyse, tmp_path):
    rc, out = analyse(*write_cohort(tmp_path, zero_heavy_table()), "--compare", "M,I")
    assert rc == 0
    tab = pd.read_csv(out / "tables" / "differential_abundance.csv")
    for col in ("n_observed_M", "n_observed_I", "status", "result"):
        assert col in tab.columns, col
    sparse = tab.loc[tab["species"] == "Synthetic sparse"].iloc[0]
    assert sparse["status"] == "insufficient_evidence_zeros" and sparse["n_observed_I"] == 2
    s = result(out)["summary"]
    assert s["species_insufficient_evidence_zero_guard"] == int((tab["status"] == "insufficient_evidence_zeros").sum())
    assert s["species_significant"] == int(tab["status"].str.startswith("called").sum())
    assert s["species_called_presence_absence"] == int((tab["status"] == "called_presence_absence").sum())
    assert s["species_called_clr_shift"] == int((tab["status"] == "called_clr_shift").sum())
    assert s["species_q_below_threshold"] == int((tab["q_value"] < 0.05).sum())


def test_report_marks_presence_absence_medians_and_lists_abstentions(analyse, tmp_path):
    rc, out = analyse(*write_cohort(tmp_path, zero_heavy_table()), "--compare", "M,I")
    da = section(report(out), "Differential abundance")
    assert "insufficient evidence: difference rests on zeros (observed in 2/6 I)" in da
    full = next(ln for ln in da.splitlines() if ln.startswith("| Synthetic full "))
    assert "presence/absence difference" in full and "†" in full
    assert "zero-floor" in da and "not an effect size" in da
    assert "; proposed default" in da and "TODO" not in da  # k is a proposed default (listed in the sign-off section)


# --------------------------------------------------------------------------- profiler record

def record_for(ids_shares: dict[str, float], layout: str = "profiler") -> dict:
    """SYNTHETIC record in the microbiome-read-profiler result.json layout (classified_pct in %), or in
    the minimal layout documented in SKILL.md (classified_share as a fraction)."""
    samples = []
    for sid, sh in ids_shares.items():
        if layout == "profiler":
            samples.append({"sample_id": sid, "total_fragments": 200_000, "classified_pct": round(100 * sh, 2),
                            "unclassified_pct": round(100 * (1 - sh), 2), "host_pct": 0.1, "status": "profiled"})
        else:
            samples.append({"sample_id": sid, "reads_in": 200_000, "classified_share": sh,
                            "unclassified_share": 1 - sh, "host_share": 0.001})
    return {"skill": "microbiome-read-profiler", "version": "0.1.0",
            "datasets": [{"namespace": "file://localhost", "name": "k2_standard_08gb", "version": "20250402"}],
            "data": {"samples": samples,
                     "parameters": {"confidence": 0.0, "bracken_threshold": 10, "bracken_level": "S"},
                     "tools": {"kraken2": {"version": "2.17.1"}, "bracken": {"version": "3.0.1"}}}}


@pytest.mark.parametrize("layout", ["profiler", "minimal"])
def test_profiler_record_loader_reads_both_layouts_and_reports_missing_keys(mcs, tmp_path, layout):
    p = tmp_path / "result.json"
    p.write_text(json.dumps(record_for({"S1": 0.5, "S2": 0.8}, layout)))
    rec = mcs.load_profiler_record(p)
    assert rec["file"] == "result.json"
    assert rec["samples"]["S1"]["classified_share"] == pytest.approx(0.5)
    assert rec["samples"]["S2"]["classified_share"] == pytest.approx(0.8)
    assert rec["datasets"][0]["name"] == "k2_standard_08gb"
    bare = tmp_path / "bare.json"
    bare.write_text(json.dumps({"data": {"samples": [{"sample_id": "S1"}]}}))
    rec2 = mcs.load_profiler_record(bare)
    assert rec2["samples"]["S1"]["classified_share"] is None
    assert any("classified" in m for m in rec2["missing"]) and any("datasets" in m for m in rec2["missing"])


def test_profiler_record_that_is_not_json_is_a_clear_error(analyse, demo_copy, capsys):
    bad = demo_copy / "record.json"
    bad.write_text("not json")
    rc, _ = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv", "--profiler-record", bad)
    assert rc != 0 and "record.json" in capsys.readouterr().err


def test_profiler_record_adds_classified_share_ranges_datasets_and_coverage_warning(analyse, demo_copy, tmp_path):
    ids = [f"A0{i}" for i in range(1, 9)] + [f"B0{i}" for i in range(1, 9)]
    shares = {s: (0.42 + 0.04 * i if s.startswith("A") else 0.72 + 0.02 * i) for i, s in enumerate(ids)}
    p = tmp_path / "rec" / "result.json"
    p.parent.mkdir()
    p.write_text(json.dumps(record_for(shares)))
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv", "--profiler-record", p)
    assert rc == 0
    text = report(out)
    header, limits = text.split("## ", 1)[0], section(text, "Limitations")
    assert "DATA QUALITY WARNING" not in text
    (warning,) = [w for w in result(out)["data"]["warnings"] if "database coverage differs between groups" in w]
    assert "Classified share" in header and "directions only" in warning
    assert f"- {warning}" in limits  # the warning's own sentence, run-triggered
    qc = section(text, "Sample QC")
    assert "Classified share" in qc and "42.0%" in qc
    r = result(out)
    assert {"k2_standard_08gb"} <= {d["name"] for d in r["datasets"]}
    pr = r["data"]["profiling_record"]
    assert pr["file"] == "result.json" and pr["parameters"]["confidence"] == 0.0
    assert str(tmp_path) not in (out / "result.json").read_text() and str(tmp_path) not in text
    assert r["summary"]["profiling_record_provided"] is True
    assert "classified share not provided" not in text


def test_equal_classified_share_gives_no_coverage_warning(analyse, demo_copy, tmp_path):
    ids = [f"A0{i}" for i in range(1, 9)] + [f"B0{i}" for i in range(1, 9)]
    p = tmp_path / "result.json"
    p.write_text(json.dumps(record_for({s: 0.80 for s in ids})))
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv", "--profiler-record", p)
    assert rc == 0 and "database coverage differs between groups" not in report(out)


def test_without_profiler_record_the_report_says_coverage_not_assessed(demo_out):
    text = report(demo_out())
    assert "classified share not provided; unequal database coverage not assessed" in section(text, "Not assessed")
    assert result(demo_out())["summary"]["profiling_record_provided"] is False


def test_without_profiler_record_the_coverage_check_is_null_not_false(demo_out):
    """Science review ferretti-slice r2 #1: an unassessed check must not read as 'no difference'."""
    assert result(demo_out())["summary"]["classified_share_differs_between_groups"] is None


def test_with_a_record_and_a_small_gap_the_ranges_are_still_printed_and_the_flag_is_false(analyse, demo_copy,
                                                                                          tmp_path):
    """Science review r2 ruling c: ranges are always printed when a record is given; the 10-point rule only
    decides whether the 'directions only' warning appears. Each range carries n/N passing samples covered."""
    ids = [f"A0{i}" for i in range(1, 9)] + [f"B0{i}" for i in range(1, 8)]  # B08 not in the record
    p = tmp_path / "result.json"
    p.write_text(json.dumps(record_for({s: 0.80 for s in ids})))
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv", "--profiler-record", p)
    assert rc == 0
    text = report(out)
    header = text.split("## ", 1)[0]
    line = next(ln for ln in header.splitlines() if ln.startswith("**Classified share**"))
    assert "80.0%–80.0%" in line and "7/8 passing samples in the record" in line and "7/7" in line
    assert "directions only" not in header
    assert "classified reads only" in section(text, "Limitations")
    assert result(out)["summary"]["classified_share_differs_between_groups"] is False


def foreign_record() -> dict:
    return {"skill": "pharmgx-reporter", "version": "0.5.0",
            "datasets": [{"namespace": "https://cpicpgx.org", "name": "CPIC guidelines", "version": "2025-01"}],
            "summary": {}, "data": {"genes": []}}


def test_record_from_another_skill_warns_and_its_datasets_are_not_the_profiler_database(analyse, demo_copy,
                                                                                         tmp_path):
    """Code review r2 #3: a pharmgx-reporter result.json must not become the profiler database."""
    p = tmp_path / "pgx.json"
    p.write_text(json.dumps(foreign_record()))
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv", "--profiler-record", p)
    assert rc == 0
    text = report(out)
    header = text.split("## ", 1)[0]
    warn = [w for w in result(out)["data"]["warnings"] if "pharmgx-reporter" in w]
    assert len(warn) == 1 and "not microbiome-read-profiler" in warn[0]
    assert f"- {warn[0]}" in section(text, "Limitations")
    db = next(ln for ln in header.splitlines() if ln.startswith("**Profiler database**"))
    assert "CPIC" not in db
    assert "CPIC guidelines" not in {d["name"] for d in result(out)["datasets"]}


def test_record_derived_database_is_labelled_from_the_profiling_record(analyse, demo_copy, tmp_path):
    p = tmp_path / "result.json"
    p.write_text(json.dumps(record_for({"A01": 0.8})))
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv", "--profiler-record", p)
    db = next(ln for ln in report(out).splitlines() if ln.startswith("**Profiler database**"))
    assert "(from the profiling record)" in db and "as stated by the user" not in db


def test_null_record_fields_print_not_stated(analyse, demo_copy, tmp_path):
    rec = record_for({"A01": 0.8})
    rec["version"] = None
    rec["data"]["tools"]["bracken"] = {"version": None}
    rec["data"]["parameters"]["confidence"] = None
    p = tmp_path / "result.json"
    p.write_text(json.dumps(rec))
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv", "--profiler-record", p)
    line = next(ln for ln in report(out).splitlines() if ln.startswith("**Profiling record**"))
    assert "version not stated" in line and "bracken not stated" in line and "confidence not stated" in line
    assert "v?" not in line and "None" not in line


def test_abstained_rows_have_no_direction_in_the_csv(analyse, tmp_path):
    """Science review r2 nice-to-have a: an abstained row cannot be quoted as a finding."""
    rc, out = analyse(*write_cohort(tmp_path, zero_heavy_table()), "--compare", "M,I")
    tab = pd.read_csv(out / "tables" / "differential_abundance.csv")
    ab = tab.loc[tab["status"] == "insufficient_evidence_zeros"]
    assert len(ab) and set(ab["direction"]) == {"none (abstained)"}
    called = tab.loc[tab["status"].str.startswith("called")]
    assert called["direction"].str.startswith("higher CLR in").all()


def zero_floor_shift_table() -> pd.DataFrame:
    """zero_heavy_table plus 'Floor': observed in every I sample and in only 1/6 M (low). Called as a CLR
    shift (observed in both groups); the M median sits at the zero floor."""
    t = zero_heavy_table()
    t["Floor"] = [7.0 if s == "M1" else 0.0 for s in M] + [400.0 + 13 * j for j in range(6)]
    return t.sort_index(axis=1)


def test_called_clr_shift_marks_a_median_at_the_zero_floor(analyse, tmp_path):
    """Science review r2 nice-to-have b: a median from a group observed in <= n/2 samples is marked."""
    rc, out = analyse(*write_cohort(tmp_path, zero_floor_shift_table()), "--compare", "M,I")
    tab = pd.read_csv(out / "tables" / "differential_abundance.csv")
    assert tab.loc[tab["species"] == "Synthetic floor", "status"].iloc[0] == "called_clr_shift"
    da = section(report(out), "Differential abundance")
    row = next(ln for ln in da.splitlines() if ln.startswith("| Synthetic floor "))
    cells = [c.strip() for c in row.strip("|").split("|")]
    assert cells[4].endswith("†") and not cells[5].endswith("†")  # Median CLR M marked, Median CLR I not
    shared = next(ln for ln in da.splitlines() if ln.startswith("| Synthetic shared "))
    assert "†" not in shared
    assert "zero-floor value" in da


def test_standing_classified_reads_and_unrarefied_da_limits_live_in_skill_md_not_the_demo_report(demo_out):
    """Team decision 5 Dec 2026: limits that hold on every run are documented in SKILL.md, not printed
    in each report. The demo has no profiling record, so neither is triggered."""
    md, h = report(demo_out()), (demo_out() / "report.html").read_text()
    skill = (Path(__file__).resolve().parents[1] / "SKILL.md").read_text()
    for s in ("Results describe classified reads only. A group with a lower classified share has less complete "
              "profiles.",
              "Differential abundance uses unrarefied counts, so deeper samples detect more low-count species."):
        assert s not in md and s not in h
        assert s in skill


# --------------------------------------------------------------------------- pairing, cohort note, scope

def test_pairing_warning_says_p_values_are_probably_too_small(analyse):
    rc, out = analyse(PAIRED / "bracken", PAIRED / "sample_sheet.csv")
    text = report(out)
    want = "Samples within a pair are not independent, so unpaired p-values are approximate and probably too small"
    warns = " ".join(result(out)["data"]["warnings"])
    for part in (warns, section(text, "Limitations")):
        assert "Pairing ignored" in part and want in part


def test_cohort_note_is_printed_verbatim_and_recorded(analyse, demo_copy):
    note = "Public research data, validation only; first 200,000 read pairs"
    rc, out = analyse(demo_copy / "bracken", demo_copy / "sample_sheet.csv", "--cohort-note", note)
    assert rc == 0
    assert f"**Cohort note (stated by the user)**: {note}" in report(out).split("## ", 1)[0]
    assert result(out)["data"]["cohort_note"] == note


SCOPE = ("Results apply to this cohort only and do not transfer to other populations.",
         "No health claim about any participant follows from any species or diversity difference.")


def test_standing_scope_lines_live_in_skill_md_and_transmission_needs_pairing(analyse, tmp_path):
    """Team decision 5 Dec 2026: the scope lines hold on every real run, so they are in SKILL.md, not in the
    report. The transmission line stays in the report only when pair_id links compared samples."""
    rc, out = analyse(*write_cohort(tmp_path, zero_heavy_table(), label=False), "--compare", "M,I")
    text = report(out)
    skill = (Path(__file__).resolve().parents[1] / "SKILL.md").read_text()
    for s in SCOPE:
        assert s not in text and s in skill
    assert "strain sharing" not in text.split("## Not assessed", 1)[0]
    rc, out = analyse(PAIRED / "bracken", PAIRED / "sample_sheet.csv", name="paired")
    assert "strain sharing" in section(report(out), "Limitations")


def test_synthetic_input_does_not_get_the_real_data_scope_lines(demo_out):
    lim = section(report(demo_out()), "Limitations")
    assert "strain sharing" not in lim


def test_demo_limitations_state_the_synthetic_sentence_once(demo_out):
    lim = section(report(demo_out()), "Limitations")
    assert lim.lower().count("no finding applies to real people") == 1


def test_labelled_synthetic_cohort_header_says_database_not_applicable(spread_out):
    header = report(spread_out()).split("## ", 1)[0]
    assert "**Profiler database**: not applicable (synthetic counts" in header
