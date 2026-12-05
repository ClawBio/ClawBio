"""Demo, planted-truth, output-contract, reproducibility and order-independence tests.

API and result.json keys: see test_mcs_known_answers.py.
"""
from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from hypothesis import HealthCheck, given, settings
from hypothesis import strategies as st

from clawbio.common.report import DISCLAIMER

SKILL_DIR = Path(__file__).resolve().parents[1]
DEMO = SKILL_DIR / "demo"
ENVELOPE_KEYS = {"skill", "version", "completed_at", "input_checksum", "datasets", "summary", "data"}
SUMMARY_KEYS = {
    "samples_in_sheet", "samples_passed", "samples_excluded", "excluded_reads_below_gate", "controls_total",
    "negative_controls_flagged", "negative_controls_provided", "samples_in_one_input_only", "comparisons_tested",
    "insufficient_evidence_group_size", "insufficient_evidence_dispersion", "insufficient_evidence_paired_design",
    "analyses_not_assessed", "species_tested", "species_significant", "permdisp_negative_radicand",
    "comparisons_with_ignored_pairing",
}


def result(out: Path) -> dict:
    return json.loads((out / "result.json").read_text())


def report(out: Path) -> str:
    return (out / "report.md").read_text()


def files_under(root: Path) -> set[str]:
    return {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file() and "__pycache__" not in p.parts}


def demo_table() -> pd.DataFrame:
    """Independent read of the demo files (pandas only): rows = samples, columns = species, values = new_est_reads."""
    cols = {}
    for f in sorted((DEMO / "bracken").glob("*.bracken")):
        cols[f.stem] = pd.read_csv(f, sep="\t").set_index("name")["new_est_reads"]
    return pd.DataFrame(cols).fillna(0).T


# --------------------------------------------------------------------------- demo end to end

def test_demo_writes_every_documented_output_file(demo_out):
    out = demo_out()
    for rel in ("report.md", "report.html", "result.json", "reproducibility/checksums.sha256",
                "reproducibility/commands.sh", "reproducibility/environment.yml"):
        assert (out / rel).is_file(), rel
    assert any((out / "figures").glob("*.png")) and any((out / "tables").glob("*.csv"))
    assert (out / "figures" / "pcoa.png").is_file() and (out / "tables" / "sample_qc.csv").is_file()


def test_result_json_has_the_envelope_and_the_flat_summary_counts(demo_out):
    r = result(demo_out())
    assert ENVELOPE_KEYS <= set(r)
    assert r["skill"] == "microbiome-cohort-stats" and r["input_checksum"].startswith("sha256:")
    assert SUMMARY_KEYS <= set(r["summary"])
    assert all(isinstance(r["summary"][k], (int, bool)) for k in SUMMARY_KEYS)


def test_demo_summary_counts_match_the_known_demo_answer(demo_out):
    """Known demo answer from the generator design: 19 sheet rows (A 8, B 8, C 2, NC1); A07 has 30,000 reads;
    NC1 is dirty; group C has 2 samples. Counts are re-derived here from the files with pandas."""
    tbl = demo_table()
    sums = tbl.sum(axis=1)
    bio = sums.drop("NC1")
    assert (bio < 50_000).sum() == 1 and bio["A07"] < 50_000
    s = result(demo_out())["summary"]
    assert s["samples_in_sheet"] == 19
    assert s["samples_excluded"] == 1 and s["excluded_reads_below_gate"] == 1
    assert s["samples_passed"] == 17
    assert s["controls_total"] == 1 and s["negative_controls_flagged"] == 1
    assert s["insufficient_evidence_group_size"] == 1
    assert s["insufficient_evidence_dispersion"] == 0 and s["insufficient_evidence_paired_design"] == 0
    assert s["samples_in_one_input_only"] == 0
    assert s["species_tested"] > 0 and s["comparisons_tested"] >= 1


def test_demo_finds_the_three_planted_species_as_higher_clr_in_the_right_group(demo_out, gen):
    """Planted truth (generator): B. breve and V. parvula up in B, E. coli down in B (x4 / 4)."""
    sig = {d["species"]: d for d in result(demo_out())["data"]["differential_abundance"]["significant"]}
    for sp in gen.PLANTED_UP_IN_B:
        assert sp in sig and sig[sp]["direction"].startswith("higher CLR in B"), sp
    for sp in gen.PLANTED_DOWN_IN_B:
        assert sp in sig and sig[sp]["direction"].startswith("higher CLR in A"), sp
    assert all("abundance" not in d["direction"] for d in sig.values())
    assert len(sig) < 12  # a handful of chance hits at most, not a flood


def test_demo_composition_differs_and_dispersion_is_equal_by_design(demo_out):
    g = result(demo_out())["data"]["beta"]["global"]
    assert g["permanova_p"] < 0.05 and g["permdisp_p"] >= 0.05
    assert not g["verdict"].lower().startswith("insufficient evidence")


def test_demo_rarefaction_depth_is_the_smallest_passing_depth_and_at_least_the_gate(demo_out):
    sums = demo_table().sum(axis=1)
    passing = sums.drop(["A07", "NC1"])
    assert result(demo_out())["data"]["alpha"]["rarefaction_depth"] == int(passing.min()) >= 50_000


def test_alpha_table_values_respect_the_diversity_bounds(demo_out):
    df = pd.read_csv(demo_out() / "tables" / "alpha_diversity.csv")
    assert set(df["sample_id"]).isdisjoint({"A07", "NC1"})
    assert (df["shannon"] <= np.log(df["observed_species"]) + 1e-9).all()
    assert (df["gini_simpson"] <= 1 - 1 / df["observed_species"] + 1e-9).all()
    tbl = demo_table()
    for _, r in df.iterrows():  # rarefying cannot add species
        assert r["observed_species"] <= (tbl.loc[r["sample_id"]] > 0).sum()


# --------------------------------------------------------------------------- report contract

def test_report_md_has_header_warning_limitations_not_assessed_and_the_disclaimer(demo_out):
    text = report(demo_out())
    assert text.lstrip().startswith("# ") and "Microbiome" in text.splitlines()[0]
    for needle in ("DATA QUALITY WARNING", "## Limitations", "## Not assessed", DISCLAIMER):
        assert needle in text, needle
    lower = text.lower()
    for needle in ("negative control", "seed", "999 perm", "spatial median", "illustrative"):
        assert needle in lower, needle


def test_report_html_exists_and_carries_the_disclaimer(demo_out):
    html = (demo_out() / "report.html").read_text()
    assert "<html" in html.lower() and DISCLAIMER.split(".")[0] in html


def test_checksums_cover_every_output_file_and_match(demo_out):
    out = demo_out()
    entries = dict(reversed(ln.split("  ", 1))
                   for ln in (out / "reproducibility" / "checksums.sha256").read_text().strip().splitlines())
    expected = files_under(out) - {"reproducibility/checksums.sha256"}
    assert set(entries) == expected
    for label, digest in entries.items():
        assert not Path(label).is_absolute()
        assert digest == hashlib.sha256((out / label).read_bytes()).hexdigest(), label


def test_outputs_contain_no_absolute_input_path(analyse, tmp_path):
    private = tmp_path / "my_private_folder"
    shutil.copytree(DEMO, private)
    rc, out = analyse(private / "bracken", private / "sample_sheet.csv")
    assert rc == 0
    for rel in ("report.md", "report.html", "result.json"):
        text = (out / rel).read_text()
        assert str(private) not in text and str(tmp_path) not in text, rel
        assert str(Path.home()) not in text, rel
    for csv in (out / "tables").glob("*.csv"):
        assert str(tmp_path) not in csv.read_text()


def test_demo_outputs_do_not_embed_repository_paths(demo_out):
    root = str(SKILL_DIR.parents[1])
    for rel in ("report.md", "report.html", "result.json"):
        assert root not in (demo_out() / rel).read_text(), rel


def test_run_writes_only_under_output(cli, tmp_path, monkeypatch):
    cwd = tmp_path / "cwd"
    cwd.mkdir()
    monkeypatch.chdir(cwd)
    before = files_under(SKILL_DIR)
    assert cli("--demo", "--output", tmp_path / "out") == 0
    assert files_under(SKILL_DIR) == before and list(cwd.iterdir()) == []


# --------------------------------------------------------------------------- reproducibility and order

def _masked(out: Path) -> dict:
    r = result(out)
    r.pop("completed_at")
    return r


@pytest.mark.slow
def test_two_demo_runs_give_identical_result_json_apart_from_timestamps(cli, tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    assert cli("--demo", "--output", a) == 0 and cli("--demo", "--output", b) == 0
    assert _masked(a) == _masked(b)
    assert (a / "tables" / "alpha_diversity.csv").read_text() == (b / "tables" / "alpha_diversity.csv").read_text()


def _stable_view(out: Path) -> dict:
    r = result(out)
    return {"summary": r["summary"], "beta": r["data"]["beta"], "alpha": r["data"]["alpha"],
            "groups": r["data"]["groups"],
            "da": sorted((d["species"], d["direction"]) for d in r["data"]["differential_abundance"]["significant"])}


@pytest.mark.slow
@settings(deadline=None, max_examples=3, suppress_health_check=[HealthCheck.function_scoped_fixture])
@given(st.randoms(use_true_random=False))
def test_results_do_not_depend_on_sample_sheet_order_or_species_row_order(cli, tmp_path_factory, rnd):
    base = tmp_path_factory.mktemp("order")
    ref_out = base / "ref"
    assert cli("--demo", "--output", ref_out) == 0
    work = base / "shuffled"
    shutil.copytree(DEMO, work)
    for f in (work / "bracken").glob("*.bracken"):  # shuffle species rows inside every Bracken file
        head, *rows = f.read_text().splitlines()
        rnd.shuffle(rows)
        f.write_text("\n".join([head, *rows]) + "\n")
    comment, header, *rows = (work / "sample_sheet.csv").read_text().splitlines()
    rnd.shuffle(rows)  # shuffle sample order
    (work / "sample_sheet.csv").write_text("\n".join([comment, header, *rows]) + "\n")
    out = base / "out"
    assert cli("--input", work / "bracken", "--metadata", work / "sample_sheet.csv", "--output", out) == 0
    ref_view, view = _stable_view(ref_out), _stable_view(out)
    assert view["summary"] == ref_view["summary"] and view["da"] == ref_view["da"]
    assert view["alpha"] == ref_view["alpha"] and view["groups"] == ref_view["groups"]
    assert view["beta"]["global"]["permanova_p"] == pytest.approx(ref_view["beta"]["global"]["permanova_p"], abs=0.1)


# --------------------------------------------------------------------------- demo snapshot

@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    """Pins every demo number (PERMDISP p >= 0.05 for the demo is part of the pinned result.json)."""
    from inline_snapshot import snapshot

    from clawbio.common import demo_runner

    assert demo_runner.demo_outputs("microbiome-cohort-stats", tmp_path) == snapshot({'report.md': """\
# Microbiome Cohort Stats Report

**Date**: <TIMESTAMP> UTC
**Skill**: microbiome-cohort-stats v0.1.0
**Input**: bracken/ (Bracken, 19 files) + sample_sheet.csv
**Input SHA-256**: 44743a86e8094e0a6e4c40ff6d2e3a266700b6b74c85d7b27424f08b168eef51
**Profiler database**: not applicable (synthetic counts; database not stated)
**Samples**: 19 in sheet · 17 passed · 1 excluded · 1 controls
**Read-depth gate**: summed new_est_reads >= 50,000 (adapted from Ferretti 2018, post-QC reads)
**Groups tested**: A (n=7), B (n=8); insufficient evidence: C (n=2)
**Classified share**: classified share not provided; unequal database coverage not assessed
**Data label**: SYNTHETIC test data, not from any person (first line of sample_sheet.csv)
**Demo cohort**: SYNTHETIC, illustrative communities, not from any person. Planted here: 3 differing species, centroid shift with equal spread, 1 low-depth sample (A07, 30,000 reads), 1 dirty negative control, 1 group of 2. Unequal spread (PERMDISP abstention): see examples/unequal_spread/

> **DATA QUALITY WARNING**
> - 1 sample(s) excluded: A07: reads < 50,000 (summed new_est_reads = 30,000)
> - Negative control NC1 flagged (4,000 classified reads vs median passing-sample depth 122,959 (3.3%); failure limit not yet set; placeholder rule (proposed default): any classified reads in the control; the placeholder rule will flag almost every real control, because some classified reads in a negative control are normal; the flag is a prompt to look, not a pass/fail judgement); top species: Cutibacterium acnes (69.3%); Enterobacter cloacae (1.6%); Streptococcus salivarius (1.5%). Batch-level warning: no samples were excluded because of it
> - Group "C" has 2 passing samples (< 5): insufficient evidence, left out of all tests

## Sample QC

| Sample | Group | Type | Status | Gated depth | Reason |
|---|---|---|---|---|---|
| A01 | A | sample | passed | 159,138 | - |
| A02 | A | sample | passed | 105,556 | - |
| A03 | A | sample | passed | 148,807 | - |
| A04 | A | sample | passed | 152,310 | - |
| A05 | A | sample | passed | 80,643 | - |
| A06 | A | sample | passed | 123,442 | - |
| A07 | A | sample | excluded | 30,000 | reads < 50,000 (summed new_est_reads = 30,000) |
| A08 | A | sample | passed | 122,959 | - |
| B01 | B | sample | passed | 119,044 | - |
| B02 | B | sample | passed | 90,002 | - |
| B03 | B | sample | passed | 127,079 | - |
| B04 | B | sample | passed | 90,639 | - |
| B05 | B | sample | passed | 153,085 | - |
| B06 | B | sample | passed | 139,590 | - |
| B07 | B | sample | passed | 102,950 | - |
| B08 | B | sample | passed | 136,828 | - |
| C01 | C | sample | passed | 120,294 | - |
| C02 | C | sample | passed | 121,951 | - |
| NC1 | control | negative_control | control | 4,000 | negative_control: kept out of all statistics |

## Negative controls

Failure limit: not yet set. Placeholder rule (proposed default) used until it is set: a negative control with any classified reads is flagged; the placeholder rule will flag almost every real control, because some classified reads in a negative control are normal; the flag is a prompt to look, not a pass/fail judgement. A flagged negative control gives a batch-level warning only; it never excludes biological samples. Controls are kept out of all statistics.

| Control | Flagged | Reads | Top species |
|---|---|---|---|
| NC1 | yes | 4,000 classified reads vs median passing-sample depth 122,959 (3.3%) | Cutibacterium acnes (69.3%); Enterobacter cloacae (1.6%); Streptococcus salivarius (1.5%) |

## Alpha diversity (rarefied to 80,643 reads, one draw, seed 42; Gini-Simpson = 1 − Σp²)

Rarefaction depth = the smallest depth over all 17 passing samples, including groups left out of the tests.

| Group | n | Shannon (median) | Gini-Simpson (median) | Observed (median) |
|---|---|---|---|---|
| A | 7 | 2.812 | 0.929 | 24.0 |
| B | 8 | 2.497 | 0.880 | 24.0 |
| C | 2 | insufficient evidence | insufficient evidence | insufficient evidence |

Wilcoxon rank-sum, groups A, B, BH over 3 metrics: shannon p 0.002 (exact), q 0.007 · gini-simpson p 0.006 (exact), q 0.009 · observed-species p 0.423 (normal approx., continuity-corrected), q 0.423

Observed species: the median of A, B equals the 24 species in the table (richness at the table's ceiling), so this metric is uninformative here; ties forced the normal approximation.

## Beta diversity (Bray-Curtis; PCoA axes 1-2: 41.3% / 15.1% of positive eigenvalues; 3 negative eigenvalues)

| Test | Groups | PERMANOVA pseudo-F | p (999 perm.) | BH q | PERMDISP F | PERMDISP p (spatial median) | Verdict |
|---|---|---|---|---|---|---|---|
| Global | A, B | 7.720 | 0.002 | - | 0.373 | 0.681 | evidence that group centroids differ (Bray-Curtis); associational |

PERMDISP: distance to the spatial median, negative-eigenvalue axes subtracted, no sqrt or additive constant, no small-sample bias adjustment (vegan betadisper defaults; bias adjustment off: proposed default); 0 distance(s) set to 0 (negative radicand). 999 permutations each, seed 42.

## Differential abundance (A vs B; simplified CLR + Wilcoxon + BH, q < 0.05)

24 species tested (prevalence > 10% of the 15 compared samples; CLR over the 24 species seen in them, pseudocount 0.5, unrarefied counts). 3 with q < 0.05 (BH over all tested species): 3 called (3 observed in both groups, 0 presence/absence), 0 insufficient evidence (difference rests on zeros). Zero guard: called only if observed (count > 0) in at least k = max(minimum group size 5, half the group called higher, rounded up) samples of the group called higher: k = 5 for A, k = 5 for B; proposed default. Share of zero cells in the CLR input (before the pseudocount): A 0.0%, B 0.5% (tables/clr_zero_share.csv).

| Species | Prevalence | Observed A | Observed B | Median CLR A | Median CLR B | Test | p | q | Result |
|---|---|---|---|---|---|---|---|---|---|
| Bifidobacterium breve | 100% | 7/7 | 8/8 | 0.923 | 2.704 | Wilcoxon (exact) | 3.1e-04 | 0.007 | higher CLR in B (relative to the sample geometric mean); not an absolute abundance change |
| Veillonella parvula | 100% | 7/7 | 8/8 | 0.903 | 2.370 | Wilcoxon (exact) | 0.001 | 0.015 | higher CLR in B (relative to the sample geometric mean); not an absolute abundance change |
| Escherichia coli | 100% | 7/7 | 8/8 | 0.940 | -1.167 | Wilcoxon (exact) | 0.002 | 0.017 | higher CLR in A (relative to the sample geometric mean); not an absolute abundance change |

All tested species with observed counts, p, q and status: tables/differential_abundance.csv.

## Methods and settings

- Read-depth gate: 50,000 (adapted from Ferretti et al. 2018); minimum group size 5: proposed default
- Rarefaction: one draw without replacement, seed 42 (Weiss et al. 2017), to the smallest depth over all passing samples
- Beta diversity: Bray-Curtis; PCoA by eigendecomposition of the Gower-centred matrix, negative eigenvalues reported, no Lingoes/Cailliez correction
- PERMANOVA (Anderson 2001) and PERMDISP (Anderson 2006; vegan betadisper defaults, spatial median): 999 permutations each, seed 42; PERMDISP p < 0.05 gives "insufficient evidence" (conservative team rule, basis Anderson & Walsh 2013)
- Differential abundance: simplified CLR over the species seen in at least one compared sample (Gloor et al. 2017 rationale; related to ALDEx2, Fernandes et al. 2014, but not ALDEx2), Wilcoxon rank-sum via scipy mannwhitneyu (method recorded per test), Benjamini & Hochberg 1995; prevalence filter > 10% (MaAsLin2 default, strict >)
- Differential abundance zero guard (team rule from the first real run, 5 Dec 2026): called only if observed (count > 0) in at least k = max(minimum group size 5, half the group called higher, rounded up) samples of the group called higher: k = 5 for A, k = 5 for B; proposed default; a called species with no observation in the other group is labelled presence/absence
- Classified-share coverage warning: median classified share differs by >= 10 percentage points between compared groups (proposed default); needs --profiler-record
- Negative-control failure limit: not yet set; placeholder rule (proposed default): any classified reads (a prompt to look, not a pass/fail judgement)

## Defaults awaiting sign-off

These are working defaults chosen by the team, not published thresholds, pending review by a domain expert.

- **Minimum group size**: 5 passing samples per group
- **Negative-control flag rule (placeholder)**: any classified reads in the control
- **Positive-control handling**: listed, kept out of all statistics, not evaluated
- **Differential-abundance zero guard k**: k = max(5, ceil(n_higher / 2)) samples with count > 0 in the group called higher; this run: k = 5 for A, k = 5 for B
- **Classified-share gap for the coverage warning**: 10 percentage points between group medians
- **PERMDISP small-sample bias adjustment**: off

### Defaults with a stated basis

- **Read-depth gate**: 50,000 summed Bracken new_est_reads; basis: adapted from Ferretti et al. 2018 (their cut was on post-QC reads, a different quantity)
- **PERMDISP abstention**: PERMDISP p < 0.05 blocks the PERMANOVA verdict; basis: Anderson & Walsh 2013 (a conservative team rule, not a published rule)
- **Prevalence filter**: > 10% of compared samples; basis: MaAsLin2 default min_prevalence = 0.1

## Limitations

- Database coverage: profiles are only as complete as the reference database. Kraken2 indexes capped in size (e.g. the Standard-8 build) trade some sensitivity and accuracy for size; taxa absent from the reference are invisible; reference genomes under-represent infant, maternal/vaginal and non-Western (including Middle Eastern) microbiomes.
- Independence was checked only through subject_id; samples with distinct subject_ids are assumed independent.
- No covariate or batch adjustment; associations only.
- Alpha diversity uses a single rarefaction draw (seed 42), which adds sampling noise (rarefying: Weiss et al. 2017; caveats: McMurdie & Holmes 2014).
- The 50,000 gate is adapted from Ferretti et al. 2018 (post-QC reads) and applied here to summed Bracken new_est_reads, a different quantity.
- PERMDISP abstention (p < 0.05) is a conservative team rule (basis: Anderson & Walsh 2013), not a published rule; a non-significant PERMDISP does not show equal spread when groups are small. It blocks only the PERMANOVA verdict: alpha-diversity and CLR results can still differ because of a spread difference alone.
- Differential abundance is a simplified CLR test (one CLR, pseudocount 0.5; not ALDEx2); CLR values are relative to each sample's geometric mean, not absolute abundances.
- All results describe classified reads only: reads the reference database could not classify are in no profile, so a group with a lower classified share has less complete profiles.
- Differential abundance uses unrarefied counts, so deeper samples detect more low-count species; low-count calls in the group with deeper samples or a higher classified share are the most exposed.
- A sparse table puts the absent group at a zero-floor CLR value whose rank depends on that group's other zeros, so the zero guard abstains on species observed in few samples, and a presence/absence call reports detection, not a size of difference. Zero guard: called only if observed (count > 0) in at least k = max(minimum group size 5, half the group called higher, rounded up) samples of the group called higher: k = 5 for A, k = 5 for B; proposed default.
- Minimum group size 5: proposed default. Negative-control failure limit: not yet set; a placeholder rule (proposed default) flags any control with classified reads (the placeholder rule will flag almost every real control, because some classified reads in a negative control are normal; the flag is a prompt to look, not a pass/fail judgement).
- Sample sheet label: SYNTHETIC test data, not from any person. Communities are illustrative; no finding applies to real people.
- No health claim follows from any species or diversity difference.

## Not assessed

- Contaminants (decontam out of scope); negative controls only flag the batch
- Paired/repeated designs: a repeated subject_id abstains; paired tests not offered in v0.1 (related people linked by pair_id, e.g. mother-infant, are tested unpaired with a warning); covariates and batch effects not modelled
- Functional profiles, strains, AMR genes
- Classified share: classified share not provided; unequal database coverage not assessed (give --profiler-record)
- Transmission and strain sharing between related people (species-level profiles cannot show them)
- Positive controls: listed, not evaluated (proposed default)

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "microbiome-cohort-stats",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:44743a86e8094e0a6e4c40ff6d2e3a266700b6b74c85d7b27424f08b168eef51",
  "datasets": [
    {
      "namespace": "user-input",
      "name": "profiler database",
      "version": "database not stated"
    }
  ],
  "summary": {
    "samples_in_sheet": 19,
    "samples_passed": 17,
    "samples_excluded": 1,
    "excluded_reads_below_gate": 1,
    "excluded_no_profile": 0,
    "controls_total": 1,
    "negative_controls_flagged": 1,
    "negative_controls_provided": true,
    "positive_controls_listed": 0,
    "samples_in_one_input_only": 0,
    "groups_tested": 2,
    "insufficient_evidence_group_size": 1,
    "species_tested": 24,
    "species_significant": 3,
    "species_q_below_threshold": 3,
    "species_called_clr_shift": 3,
    "species_called_presence_absence": 0,
    "species_insufficient_evidence_zero_guard": 0,
    "profiling_record_provided": false,
    "classified_share_differs_between_groups": null,
    "comparisons_tested": 3,
    "insufficient_evidence_dispersion": 0,
    "insufficient_evidence_no_within_group_variation": 0,
    "insufficient_evidence_paired_design": 0,
    "analyses_not_assessed": 0,
    "comparisons_with_ignored_pairing": 0,
    "permdisp_negative_radicand": 0,
    "defaults_awaiting_signoff": 9
  },
  "data": {
    "input_type": "bracken",
    "samples": [
      {
        "sample_id": "A01",
        "group": "A",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 159138,
        "classified_share": null
      },
      {
        "sample_id": "A02",
        "group": "A",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 105556,
        "classified_share": null
      },
      {
        "sample_id": "A03",
        "group": "A",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 148807,
        "classified_share": null
      },
      {
        "sample_id": "A04",
        "group": "A",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 152310,
        "classified_share": null
      },
      {
        "sample_id": "A05",
        "group": "A",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 80643,
        "classified_share": null
      },
      {
        "sample_id": "A06",
        "group": "A",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 123442,
        "classified_share": null
      },
      {
        "sample_id": "A07",
        "group": "A",
        "sample_type": "sample",
        "status": "excluded",
        "reason": "reads < 50,000 (summed new_est_reads = 30,000)",
        "reason_code": "below_read_depth_gate",
        "gated_depth": 30000,
        "classified_share": null
      },
      {
        "sample_id": "A08",
        "group": "A",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 122959,
        "classified_share": null
      },
      {
        "sample_id": "B01",
        "group": "B",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 119044,
        "classified_share": null
      },
      {
        "sample_id": "B02",
        "group": "B",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 90002,
        "classified_share": null
      },
      {
        "sample_id": "B03",
        "group": "B",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 127079,
        "classified_share": null
      },
      {
        "sample_id": "B04",
        "group": "B",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 90639,
        "classified_share": null
      },
      {
        "sample_id": "B05",
        "group": "B",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 153085,
        "classified_share": null
      },
      {
        "sample_id": "B06",
        "group": "B",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 139590,
        "classified_share": null
      },
      {
        "sample_id": "B07",
        "group": "B",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 102950,
        "classified_share": null
      },
      {
        "sample_id": "B08",
        "group": "B",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 136828,
        "classified_share": null
      },
      {
        "sample_id": "C01",
        "group": "C",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 120294,
        "classified_share": null
      },
      {
        "sample_id": "C02",
        "group": "C",
        "sample_type": "sample",
        "status": "passed",
        "reason": "",
        "reason_code": "",
        "gated_depth": 121951,
        "classified_share": null
      },
      {
        "sample_id": "NC1",
        "group": "control",
        "sample_type": "negative_control",
        "status": "control",
        "reason": "negative_control: kept out of all statistics",
        "reason_code": "control",
        "gated_depth": 4000,
        "classified_share": null
      }
    ],
    "groups": {
      "A": {
        "n_passing": 7,
        "status": "tested"
      },
      "B": {
        "n_passing": 8,
        "status": "tested"
      },
      "C": {
        "n_passing": 2,
        "status": "insufficient evidence: 2 passing samples (< 5; minimum is a proposed default, not yet signed off), left out of all tests"
      }
    },
    "profile_only_samples": [],
    "sheet_only_samples": [],
    "read_depth_gate_not_applied": [],
    "negative_controls": [
      {
        "sample_id": "NC1",
        "passed": false,
        "top_species": "Cutibacterium acnes (69.3%); Enterobacter cloacae (1.6%); Streptococcus salivarius (1.5%)",
        "total": 4000.0,
        "rule": "any classified reads in the control (placeholder until TODO(science-lead) sets a limit)"
      }
    ],
    "sample_sheet_label": "SYNTHETIC test data, not from any person",
    "design": {
      "subject_id_column": true,
      "repeated_subject_ids": [],
      "pair_id_column": false,
      "ignored_pairing": {}
    },
    "alpha": {
      "rarefaction_depth": 80643,
      "seed": 42,
      "draws": 1,
      "tests": [
        {
          "metric": "shannon",
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "p_value": 0.0021756021756021756,
          "continuity_correction": false,
          "q_value": 0.006526806526806527
        },
        {
          "metric": "gini_simpson",
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "p_value": 0.005905205905205905,
          "continuity_correction": false,
          "q_value": 0.008857808857808857
        },
        {
          "metric": "observed_species",
          "test": "Wilcoxon rank-sum",
          "method": "asymptotic",
          "p_value": 0.4226780741706355,
          "continuity_correction": true,
          "q_value": 0.4226780741706355
        }
      ],
      "group_medians": {
        "A": {
          "shannon": 2.811833,
          "gini_simpson": 0.928631,
          "observed_species": 24.0,
          "n": 7
        },
        "B": {
          "shannon": 2.496653,
          "gini_simpson": 0.880455,
          "observed_species": 24.0,
          "n": 8
        },
        "C": {
          "shannon": 2.872645,
          "gini_simpson": 0.932301,
          "observed_species": 24.0,
          "n": 2
        }
      },
      "groups_tested": [
        "A",
        "B"
      ],
      "status": "tested",
      "dispersion_differs": false,
      "permdisp_p": 0.681,
      "per_sample": [
        {
          "sample_id": "A01",
          "group": "A",
          "shannon": 2.9039635899,
          "gini_simpson": 0.9382374072,
          "observed_species": 24
        },
        {
          "sample_id": "A02",
          "group": "A",
          "shannon": 2.7906253627,
          "gini_simpson": 0.9290609639,
          "observed_species": 24
        },
        {
          "sample_id": "A03",
          "group": "A",
          "shannon": 2.8118328341,
          "gini_simpson": 0.9207955232,
          "observed_species": 24
        },
        {
          "sample_id": "A04",
          "group": "A",
          "shannon": 2.7031468898,
          "gini_simpson": 0.9017137274,
          "observed_species": 24
        },
        {
          "sample_id": "A05",
          "group": "A",
          "shannon": 2.6116217475,
          "gini_simpson": 0.9036013005,
          "observed_species": 24
        },
        {
          "sample_id": "A06",
          "group": "A",
          "shannon": 2.882877687,
          "gini_simpson": 0.9363386948,
          "observed_species": 24
        },
        {
          "sample_id": "A08",
          "group": "A",
          "shannon": 2.8587357016,
          "gini_simpson": 0.9286308938,
          "observed_species": 24
        },
        {
          "sample_id": "B01",
          "group": "B",
          "shannon": 2.4717721919,
          "gini_simpson": 0.8723203233,
          "observed_species": 24
        },
        {
          "sample_id": "B02",
          "group": "B",
          "shannon": 2.4696541871,
          "gini_simpson": 0.881987793,
          "observed_species": 24
        },
        {
          "sample_id": "B03",
          "group": "B",
          "shannon": 2.7755027529,
          "gini_simpson": 0.9229578839,
          "observed_species": 24
        },
        {
          "sample_id": "B04",
          "group": "B",
          "shannon": 2.4973312825,
          "gini_simpson": 0.8742904558,
          "observed_species": 24
        },
        {
          "sample_id": "B05",
          "group": "B",
          "shannon": 2.3849013601,
          "gini_simpson": 0.8564786679,
          "observed_species": 24
        },
        {
          "sample_id": "B06",
          "group": "B",
          "shannon": 2.644872615,
          "gini_simpson": 0.9050295596,
          "observed_species": 24
        },
        {
          "sample_id": "B07",
          "group": "B",
          "shannon": 2.5936915887,
          "gini_simpson": 0.8985535255,
          "observed_species": 23
        },
        {
          "sample_id": "B08",
          "group": "B",
          "shannon": 2.4959746502,
          "gini_simpson": 0.8789212901,
          "observed_species": 24
        },
        {
          "sample_id": "C01",
          "group": "C",
          "shannon": 2.9472046237,
          "gini_simpson": 0.9413116028,
          "observed_species": 24
        },
        {
          "sample_id": "C02",
          "group": "C",
          "shannon": 2.7980852609,
          "gini_simpson": 0.9232899532,
          "observed_species": 24
        }
      ]
    },
    "beta": {
      "status": "tested",
      "global": {
        "permanova_f": 7.71982402744564,
        "permanova_p": 0.002,
        "permdisp_f": 0.3730024014095243,
        "permdisp_p": 0.681,
        "permdisp_negative_radicand": 0,
        "verdict": "evidence that group centroids differ (Bray-Curtis); associational",
        "abstain_reason": null,
        "groups": [
          "A",
          "B"
        ],
        "n_samples": 15
      },
      "pairwise": [],
      "pcoa": {
        "percent_explained_axes_1_2": [
          41.30243760354918,
          15.094488463002756
        ],
        "n_negative_eigenvalues": 3,
        "n_positive_eigenvalues": 11
      }
    },
    "differential_abundance": {
      "status": "tested",
      "groups": [
        "A",
        "B"
      ],
      "n_samples": {
        "A": 7,
        "B": 8
      },
      "species_in_compared_samples": 24,
      "species_tested": 24,
      "results": [
        {
          "species": "Bifidobacterium breve",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.9226395395410609,
          "median_clr_B": 2.7042571602371486,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.0003108003108003108,
          "higher_in": "B",
          "q_value": 0.007459207459207459,
          "status": "called_clr_shift",
          "significant": true,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "higher CLR in B (relative to the sample geometric mean); not an absolute abundance change"
        },
        {
          "species": "Veillonella parvula",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.9030402363303729,
          "median_clr_B": 2.3696979634578303,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.0012432012432012432,
          "higher_in": "B",
          "q_value": 0.014918414918414918,
          "status": "called_clr_shift",
          "significant": true,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "higher CLR in B (relative to the sample geometric mean); not an absolute abundance change"
        },
        {
          "species": "Escherichia coli",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.9402734518591469,
          "median_clr_B": -1.166778784134611,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.0021756021756021756,
          "higher_in": "A",
          "q_value": 0.017404817404817405,
          "status": "called_clr_shift",
          "significant": true,
          "direction": "higher CLR in A (relative to the sample geometric mean)",
          "result": "higher CLR in A (relative to the sample geometric mean); not an absolute abundance change"
        },
        {
          "species": "Faecalibacterium prausnitzii",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": -2.0500427728876884,
          "median_clr_B": -0.1966945953816852,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.054079254079254076,
          "higher_in": "B",
          "q_value": 0.25958041958041955,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Klebsiella pneumoniae",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.8570065432285636,
          "median_clr_B": 1.4908825003078667,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.054079254079254076,
          "higher_in": "B",
          "q_value": 0.25958041958041955,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Parabacteroides distasonis",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.08387285248073084,
          "median_clr_B": -0.9802116013982936,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.0721056721056721,
          "higher_in": "A",
          "q_value": 0.2884226884226884,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in A (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Citrobacter freundii",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.1493897041106358,
          "median_clr_B": 0.7192062560095929,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.1205905205905206,
          "higher_in": "B",
          "q_value": 0.41345321345321345,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Collinsella aerofaciens",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.00365774854436296,
          "median_clr_B": -0.8102798330723839,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.151981351981352,
          "higher_in": "A",
          "q_value": 0.45594405594405596,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in A (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Bacteroides fragilis",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": -0.908289305645547,
          "median_clr_B": -0.475085838051827,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.39689199689199695,
          "higher_in": "B",
          "q_value": 0.7937839937839938,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Enterococcus faecalis",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.21332924145292687,
          "median_clr_B": 0.018948003831838367,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.39689199689199695,
          "higher_in": "A",
          "q_value": 0.7937839937839938,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in A (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Lacticaseibacillus rhamnosus",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 1.5627947392389077,
          "median_clr_B": 1.3734447737405073,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.33566433566433573,
          "higher_in": "A",
          "q_value": 0.7937839937839938,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in A (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Streptococcus salivarius",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.44267439082375937,
          "median_clr_B": 0.5230732456921396,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.39689199689199695,
          "higher_in": "B",
          "q_value": 0.7937839937839938,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Bifidobacterium longum",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.5605839135363793,
          "median_clr_B": 0.3529485269629369,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.46340326340326343,
          "higher_in": "A",
          "q_value": 0.8555137170521786,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in A (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Phocaeicola vulgatus",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": -0.1370697329064603,
          "median_clr_B": -0.29839581037205143,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.5358197358197359,
          "higher_in": "A",
          "q_value": 0.9185481185481186,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in A (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Akkermansia muciniphila",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": -0.048627515013221156,
          "median_clr_B": 0.24122880416906245,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.6125874125874127,
          "higher_in": "B",
          "q_value": 0.9550893550893552,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Bacteroides thetaiotaomicron",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.8104678606034428,
          "median_clr_B": 1.136684655174109,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.8665112665112666,
          "higher_in": "B",
          "q_value": 0.9550893550893552,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Bifidobacterium bifidum",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.4756464808973835,
          "median_clr_B": 0.6228289491669465,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.9550893550893552,
          "higher_in": "B",
          "q_value": 0.9550893550893552,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Blautia obeum",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.8486182656380574,
          "median_clr_B": 0.7956881627950678,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.778865578865579,
          "higher_in": "A",
          "q_value": 0.9550893550893552,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in A (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Clostridium perfringens",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.30595821699407644,
          "median_clr_B": 0.5091878042087634,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.6943278943278944,
          "higher_in": "B",
          "q_value": 0.9550893550893552,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Cutibacterium acnes",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 1.1010667230243687,
          "median_clr_B": 1.2086297535678185,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.778865578865579,
          "higher_in": "B",
          "q_value": 0.9550893550893552,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Eggerthella lenta",
          "prevalence": 0.9333333333333333,
          "n_observed_A": 7,
          "n_observed_B": 7,
          "median_clr_A": -1.056833425791159,
          "median_clr_B": -1.431860578031099,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.8665112665112666,
          "higher_in": "A",
          "q_value": 0.9550893550893552,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in A (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Enterobacter cloacae",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": -1.2550426368974126,
          "median_clr_B": -1.1150631718442456,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.8665112665112666,
          "higher_in": "B",
          "q_value": 0.9550893550893552,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Mediterraneibacter gnavus",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": 0.4945107795913719,
          "median_clr_B": -0.1727685962857315,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.9550893550893552,
          "higher_in": "A",
          "q_value": 0.9550893550893552,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in A (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        },
        {
          "species": "Staphylococcus epidermidis",
          "prevalence": 1.0,
          "n_observed_A": 7,
          "n_observed_B": 8,
          "median_clr_A": -1.8538413557869546,
          "median_clr_B": -2.4248104548150105,
          "test": "Wilcoxon rank-sum",
          "method": "exact",
          "continuity_correction": false,
          "p_value": 0.9550893550893552,
          "higher_in": "A",
          "q_value": 0.9550893550893552,
          "status": "not_significant",
          "significant": false,
          "direction": "higher CLR in A (relative to the sample geometric mean)",
          "result": "no evidence at q < 0.05"
        }
      ],
      "significant": [
        {
          "species": "Bifidobacterium breve",
          "q_value": 0.007459207459207459,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "status": "called_clr_shift",
          "result": "higher CLR in B (relative to the sample geometric mean); not an absolute abundance change"
        },
        {
          "species": "Veillonella parvula",
          "q_value": 0.014918414918414918,
          "direction": "higher CLR in B (relative to the sample geometric mean)",
          "status": "called_clr_shift",
          "result": "higher CLR in B (relative to the sample geometric mean); not an absolute abundance change"
        },
        {
          "species": "Escherichia coli",
          "q_value": 0.017404817404817405,
          "direction": "higher CLR in A (relative to the sample geometric mean)",
          "status": "called_clr_shift",
          "result": "higher CLR in A (relative to the sample geometric mean); not an absolute abundance change"
        }
      ],
      "abstained_zero_guard": [],
      "species_q_below_threshold": 3,
      "n_called_presence_absence": 0,
      "n_called_clr_shift": 3,
      "zero_guard_k": {
        "A": 5,
        "B": 5
      },
      "zero_share_by_group": {
        "A": 0.0,
        "B": 0.005208333333333333
      },
      "zero_cells_by_group": {
        "A": 0,
        "B": 1
      },
      "all_significant_same_direction": false,
      "dispersion_differs": false,
      "permdisp_p": 0.681
    },
    "parameters": {
      "min_reads": 50000,
      "min_group_size": 5,
      "seed": 42,
      "permutations": 999,
      "alpha_level": 0.05,
      "permdisp_abstain_p": 0.05,
      "clr_pseudocount": 0.5,
      "min_prevalence_strict": 0.1,
      "q_threshold": 0.05,
      "zero_guard_rule": "k = max(min_group_size, ceil(n_higher / 2)) samples with count > 0 in the group called higher (TODO(science-lead))",
      "coverage_gap_pp": 10.0
    },
    "cohort_note": null,
    "defaults_awaiting_signoff": [
      {
        "name": "Minimum group size",
        "value": "5 passing samples per group",
        "basis": null
      },
      {
        "name": "Negative-control flag rule (placeholder)",
        "value": "any classified reads in the control",
        "basis": null
      },
      {
        "name": "Positive-control handling",
        "value": "listed, kept out of all statistics, not evaluated",
        "basis": null
      },
      {
        "name": "Differential-abundance zero guard k",
        "value": "k = max(5, ceil(n_higher / 2)) samples with count > 0 in the group called higher; this run: k = 5 for A, k = 5 for B",
        "basis": null
      },
      {
        "name": "Classified-share gap for the coverage warning",
        "value": "10 percentage points between group medians",
        "basis": null
      },
      {
        "name": "PERMDISP small-sample bias adjustment",
        "value": "off",
        "basis": null
      },
      {
        "name": "Read-depth gate",
        "value": "50,000 summed Bracken new_est_reads",
        "basis": "adapted from Ferretti et al. 2018 (their cut was on post-QC reads, a different quantity)"
      },
      {
        "name": "PERMDISP abstention",
        "value": "PERMDISP p < 0.05 blocks the PERMANOVA verdict",
        "basis": "Anderson & Walsh 2013 (a conservative team rule, not a published rule)"
      },
      {
        "name": "Prevalence filter",
        "value": "> 10% of compared samples",
        "basis": "MaAsLin2 default min_prevalence = 0.1"
      }
    ],
    "profiling_record": null
  }
}\
""", 'tables/alpha_diversity.csv': """\
sample_id,group,shannon,gini_simpson,observed_species
A01,A,2.90396359,0.9382374072,24
A02,A,2.790625363,0.9290609639,24
A03,A,2.811832834,0.9207955232,24
A04,A,2.70314689,0.9017137274,24
A05,A,2.611621748,0.9036013005,24
A06,A,2.882877687,0.9363386948,24
A08,A,2.858735702,0.9286308938,24
B01,B,2.471772192,0.8723203233,24
B02,B,2.469654187,0.881987793,24
B03,B,2.775502753,0.9229578839,24
B04,B,2.497331282,0.8742904558,24
B05,B,2.38490136,0.8564786679,24
B06,B,2.644872615,0.9050295596,24
B07,B,2.593691589,0.8985535255,23
B08,B,2.49597465,0.8789212901,24
C01,C,2.947204624,0.9413116028,24
C02,C,2.798085261,0.9232899532,24
""", 'tables/beta_tests.csv': """\
test,groups,permanova_q,permanova_f,permanova_p,permdisp_f,permdisp_p,permdisp_negative_radicand,verdict
global,A;B,,7.719824027,0.002,0.3730024014,0.681,0,evidence that group centroids differ (Bray-Curtis); associational
""", 'tables/clr_zero_share.csv': """\
group,n_samples,n_species,zero_cells,zero_share
A,7,24,0,0
B,8,24,1,0.005208333333
""", 'tables/differential_abundance.csv': """\
species,prevalence,n_observed_A,n_observed_B,median_clr_A,median_clr_B,test,method,continuity_correction,p_value,q_value,status,significant,direction,result
Bifidobacterium breve,1,7,8,0.9226395395,2.70425716,Wilcoxon rank-sum,exact,False,0.0003108003108,0.007459207459,called_clr_shift,True,higher CLR in B (relative to the sample geometric mean),higher CLR in B (relative to the sample geometric mean); not an absolute abundance change
Veillonella parvula,1,7,8,0.9030402363,2.369697963,Wilcoxon rank-sum,exact,False,0.001243201243,0.01491841492,called_clr_shift,True,higher CLR in B (relative to the sample geometric mean),higher CLR in B (relative to the sample geometric mean); not an absolute abundance change
Escherichia coli,1,7,8,0.9402734519,-1.166778784,Wilcoxon rank-sum,exact,False,0.002175602176,0.0174048174,called_clr_shift,True,higher CLR in A (relative to the sample geometric mean),higher CLR in A (relative to the sample geometric mean); not an absolute abundance change
Faecalibacterium prausnitzii,1,7,8,-2.050042773,-0.1966945954,Wilcoxon rank-sum,exact,False,0.05407925408,0.2595804196,not_significant,False,higher CLR in B (relative to the sample geometric mean),no evidence at q < 0.05
Klebsiella pneumoniae,1,7,8,0.8570065432,1.4908825,Wilcoxon rank-sum,exact,False,0.05407925408,0.2595804196,not_significant,False,higher CLR in B (relative to the sample geometric mean),no evidence at q < 0.05
Parabacteroides distasonis,1,7,8,0.08387285248,-0.9802116014,Wilcoxon rank-sum,exact,False,0.07210567211,0.2884226884,not_significant,False,higher CLR in A (relative to the sample geometric mean),no evidence at q < 0.05
Citrobacter freundii,1,7,8,0.1493897041,0.719206256,Wilcoxon rank-sum,exact,False,0.1205905206,0.4134532135,not_significant,False,higher CLR in B (relative to the sample geometric mean),no evidence at q < 0.05
Collinsella aerofaciens,1,7,8,0.003657748544,-0.8102798331,Wilcoxon rank-sum,exact,False,0.151981352,0.4559440559,not_significant,False,higher CLR in A (relative to the sample geometric mean),no evidence at q < 0.05
Bacteroides fragilis,1,7,8,-0.9082893056,-0.4750858381,Wilcoxon rank-sum,exact,False,0.3968919969,0.7937839938,not_significant,False,higher CLR in B (relative to the sample geometric mean),no evidence at q < 0.05
Enterococcus faecalis,1,7,8,0.2133292415,0.01894800383,Wilcoxon rank-sum,exact,False,0.3968919969,0.7937839938,not_significant,False,higher CLR in A (relative to the sample geometric mean),no evidence at q < 0.05
Lacticaseibacillus rhamnosus,1,7,8,1.562794739,1.373444774,Wilcoxon rank-sum,exact,False,0.3356643357,0.7937839938,not_significant,False,higher CLR in A (relative to the sample geometric mean),no evidence at q < 0.05
Streptococcus salivarius,1,7,8,0.4426743908,0.5230732457,Wilcoxon rank-sum,exact,False,0.3968919969,0.7937839938,not_significant,False,higher CLR in B (relative to the sample geometric mean),no evidence at q < 0.05
Bifidobacterium longum,1,7,8,0.5605839135,0.352948527,Wilcoxon rank-sum,exact,False,0.4634032634,0.8555137171,not_significant,False,higher CLR in A (relative to the sample geometric mean),no evidence at q < 0.05
Phocaeicola vulgatus,1,7,8,-0.1370697329,-0.2983958104,Wilcoxon rank-sum,exact,False,0.5358197358,0.9185481185,not_significant,False,higher CLR in A (relative to the sample geometric mean),no evidence at q < 0.05
Akkermansia muciniphila,1,7,8,-0.04862751501,0.2412288042,Wilcoxon rank-sum,exact,False,0.6125874126,0.9550893551,not_significant,False,higher CLR in B (relative to the sample geometric mean),no evidence at q < 0.05
Bacteroides thetaiotaomicron,1,7,8,0.8104678606,1.136684655,Wilcoxon rank-sum,exact,False,0.8665112665,0.9550893551,not_significant,False,higher CLR in B (relative to the sample geometric mean),no evidence at q < 0.05
Bifidobacterium bifidum,1,7,8,0.4756464809,0.6228289492,Wilcoxon rank-sum,exact,False,0.9550893551,0.9550893551,not_significant,False,higher CLR in B (relative to the sample geometric mean),no evidence at q < 0.05
Blautia obeum,1,7,8,0.8486182656,0.7956881628,Wilcoxon rank-sum,exact,False,0.7788655789,0.9550893551,not_significant,False,higher CLR in A (relative to the sample geometric mean),no evidence at q < 0.05
Clostridium perfringens,1,7,8,0.305958217,0.5091878042,Wilcoxon rank-sum,exact,False,0.6943278943,0.9550893551,not_significant,False,higher CLR in B (relative to the sample geometric mean),no evidence at q < 0.05
Cutibacterium acnes,1,7,8,1.101066723,1.208629754,Wilcoxon rank-sum,exact,False,0.7788655789,0.9550893551,not_significant,False,higher CLR in B (relative to the sample geometric mean),no evidence at q < 0.05
Eggerthella lenta,0.9333333333,7,7,-1.056833426,-1.431860578,Wilcoxon rank-sum,exact,False,0.8665112665,0.9550893551,not_significant,False,higher CLR in A (relative to the sample geometric mean),no evidence at q < 0.05
Enterobacter cloacae,1,7,8,-1.255042637,-1.115063172,Wilcoxon rank-sum,exact,False,0.8665112665,0.9550893551,not_significant,False,higher CLR in B (relative to the sample geometric mean),no evidence at q < 0.05
Mediterraneibacter gnavus,1,7,8,0.4945107796,-0.1727685963,Wilcoxon rank-sum,exact,False,0.9550893551,0.9550893551,not_significant,False,higher CLR in A (relative to the sample geometric mean),no evidence at q < 0.05
Staphylococcus epidermidis,1,7,8,-1.853841356,-2.424810455,Wilcoxon rank-sum,exact,False,0.9550893551,0.9550893551,not_significant,False,higher CLR in A (relative to the sample geometric mean),no evidence at q < 0.05
""", 'tables/pcoa_coordinates.csv': """\
sample_id,group,PCo1,PCo2
A01,A,-0.1330612402,-0.1197947586
A02,A,-0.1775030306,-0.1978910097
A03,A,-0.1937861181,0.08022289414
A04,A,-0.2360689089,0.05272333366
A05,A,-0.1560860397,0.1026206544
A06,A,-0.1003842344,-0.1032253362
A08,A,-0.1882557748,0.01616250388
B01,B,0.1369971039,0.01181744732
B02,B,0.2065684896,-0.01113659615
B03,B,-0.01317208302,0.1980029648
B04,B,0.2149833511,0.02760661386
B05,B,0.252630762,0.01471186518
B06,B,0.07270193476,0.1310477067
B07,B,0.09958798663,-0.1155705996
B08,B,0.2148478017,-0.08729768368
""", 'tables/sample_qc.csv': """\
sample_id,group,sample_type,status,reason,gated_depth,read_count,classified_share
A01,A,sample,passed,,159138,198922.0,
A02,A,sample,passed,,105556,131945.0,
A03,A,sample,passed,,148807,186009.0,
A04,A,sample,passed,,152310,190388.0,
A05,A,sample,passed,,80643,100804.0,
A06,A,sample,passed,,123442,154302.0,
A07,A,sample,excluded,"reads < 50,000 (summed new_est_reads = 30,000)",30000,37500.0,
A08,A,sample,passed,,122959,153699.0,
B01,B,sample,passed,,119044,148805.0,
B02,B,sample,passed,,90002,112502.0,
B03,B,sample,passed,,127079,158849.0,
B04,B,sample,passed,,90639,113299.0,
B05,B,sample,passed,,153085,191356.0,
B06,B,sample,passed,,139590,174488.0,
B07,B,sample,passed,,102950,128688.0,
B08,B,sample,passed,,136828,171035.0,
C01,C,sample,passed,,120294,150368.0,
C02,C,sample,passed,,121951,152439.0,
NC1,control,negative_control,control,negative_control: kept out of all statistics,4000,5000.0,
"""})
