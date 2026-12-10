"""Tests for gwas-gene-prioritizer. All data here is SYNTHETIC."""

from __future__ import annotations

import importlib.util
import json
import math
import sys
from pathlib import Path

import pandas as pd
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner

SKILL = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("gwas_gene_prioritizer", SKILL / "gwas_gene_prioritizer.py")
gp = importlib.util.module_from_spec(spec)
sys.modules["gwas_gene_prioritizer"] = gp
spec.loader.exec_module(gp)
P = gp.DEFAULT_PARAMS


def _tissue(h4=0.0, h3=0.0, relevant=True, flags=(), underpowered=False, status="tested"):
    rest = max(0.0, 1 - h4 - h3)
    return {"status": status, "PP.H0": rest / 2, "PP.H1": rest / 2, "PP.H2": 0.0, "PP.H3": h3, "PP.H4": h4,
            "relevant": relevant, "flags": list(flags), "underpowered": underpowered}


def _ev(tissues, de="not_tested"):
    e = gp.GeneEvidence("G", "G", 0, 0.0, tissues=tissues, de_class=de)
    gp.assign_tier(e, P)
    return e


# --- Tier rules (SKILL.md, Algorithm / Methodology) --------------------------------
def test_tier1_clean_coloc_and_concordant():
    assert _ev({"islet": _tissue(0.9)}, "concordant").tier == 1


def test_tier2_clean_coloc_de_other():
    for de in ("not_tested", "not_significant", "discordant"):
        e = _ev({"islet": _tissue(0.9)}, de)
        assert e.tier == 2
    assert "DE_DISCORDANT" in _ev({"islet": _tissue(0.9)}, "discordant").flags


def test_tier3_ld_discordant_or_nonrelevant_only():
    e = _ev({"islet": _tissue(0.9, flags=["LD_DISCORDANT"])}, "concordant")
    assert e.tier == 3 and "LD_DISCORDANT" in e.flags
    assert _ev({"other": _tissue(0.9, relevant=False)}, "concordant").tier == 3


def test_tier4_de_only():
    assert _ev({"islet": _tissue(0.3)}, "concordant").tier == 4


def test_tier4_blocked_by_distinct_signals():
    e = _ev({"islet": _tissue(0.0, h3=0.95)}, "concordant")
    assert e.tier == 5 and "DISTINCT_SIGNALS" in e.flags


def test_tier5_positional_and_underpowered_flag():
    e = _ev({"islet": _tissue(0.05, underpowered=True)})
    assert e.tier == 5 and "UNDERPOWERED" in e.flags


def test_not_tested_tissue_never_counts_as_zero_evidence():
    e = _ev({"islet": {"status": "not_tested", "relevant": True, "flags": []}})
    assert e.tier == 5 and math.isnan(e.best_pp_h4) and "UNDERPOWERED" not in e.flags


TISSUE = st.builds(_tissue, h4=st.floats(0, 1), h3=st.floats(0, 1), relevant=st.booleans(),
                   flags=st.sampled_from([(), ("LD_DISCORDANT",)]), underpowered=st.booleans())


@settings(max_examples=300, deadline=None)
@given(ts=st.dictionaries(st.sampled_from(["a", "b", "c"]), TISSUE, max_size=3),
       de=st.sampled_from(["concordant", "discordant", "not_significant", "not_tested"]))
def test_exactly_one_tier_and_de_promotion_never_hurts(ts, de):
    e = _ev({k: dict(v) for k, v in ts.items()}, de)
    assert e.tier in (1, 2, 3, 4, 5)
    better = _ev({k: dict(v) for k, v in ts.items()}, "concordant")
    worse = _ev({k: dict(v) for k, v in ts.items()}, "not_tested")
    assert better.tier <= worse.tier


@settings(max_examples=200, deadline=None)
@given(ts=st.dictionaries(st.sampled_from(["a", "b"]), TISSUE, max_size=2))
def test_de_cannot_lift_above_genetic_support(ts):
    e = _ev({k: dict(v) for k, v in ts.items()}, "concordant")
    has_coloc = any(v["PP.H4"] >= P["pp_h4"] for v in ts.values())
    if not has_coloc:
        assert e.tier >= 4


# --- DE classification --------------------------------------------------------
def test_classify_de():
    de = pd.DataFrame({"gene_id": ["A", "B", "C"], "log2fc": [1.0, -1.0, 2.0], "padj": [0.01, 0.01, 0.2]})
    assert gp.classify_de("A", 1, de, 0.05)[0] == "concordant"
    assert gp.classify_de("B", 1, de, 0.05)[0] == "discordant"
    assert gp.classify_de("C", 1, de, 0.05)[0] == "not_significant"
    assert gp.classify_de("D", 1, de, 0.05)[0] == "not_tested"
    assert gp.classify_de("A", 0, de, 0.05)[0] == "not_tested"


# --- Reporting categories (SKILL.md, Variant-of-interest lookups) -------------------------------
def test_lookup_categories_distinguish_absence():
    # rs143508949-like: tight CI excludes the published |0.65|
    c = gp.categorise_lookup(-0.0014, 0.0384, 0.97, 0.65)
    assert c.startswith("evidence against an effect as large as") and "no effect" not in c
    assert "underpowered" in gp.categorise_lookup(-0.06, 0.18, 0.73, None, n_carriers=7)
    assert "not evidence of absence" in gp.categorise_lookup(0.1, 0.2, 0.6, None, n_carriers=500)
    assert gp.categorise_lookup(float("nan"), 0.1, 0.5, None) == "not tested"


# --- Synthetic helpers --------------------------------------------------------
syn = gp._load_sibling("prioritizer_synthetic", "gwas-gene-prioritizer/prioritizer_synthetic.py")
GENE = pd.DataFrame([{"gene_id": "SYNG0001", "symbol": "SYNG0001", "chrom": "syn1", "tss": 1_100_000, "strand": 1}])


def _region(tmp_path, gwas_causal, gwas_ncp, eqtl_causal, eqtl_ncp, seed):
    """GWAS and one gene's eQTL, written in the region skills' formats and read back."""
    import numpy as np
    rng = np.random.default_rng(seed)
    r = syn.ld_matrix()
    chol = np.linalg.cholesky(r + 1e-9 * np.eye(syn.N_SNPS))
    base = syn._base(rng, syn.N_SNPS)
    maf = base["maf"].to_numpy()
    g = syn._finish(base, syn._draw_z(rng, chol, r, gwas_causal, gwas_ncp), syn._se_cc(maf))
    g["eaf"] = g["maf"]
    for c in ("odds_ratio", "ci_lower", "ci_upper"):
        g[c] = float("nan")
    g["study_id"] = "SYN"
    e = syn._finish(base, syn._draw_z(rng, chol, r, eqtl_causal, eqtl_ncp), syn._se_quant(maf))
    e["molecular_trait_id"], e["study_id"] = "SYNG0001", "SYN"
    gp_ = syn._write_tsv(tmp_path / "gwas.tsv", ["# synthetic"], syn.GWAS_COLUMNS, g)
    ep = syn._write_tsv(tmp_path / "eqtl.tsv", ["# synthetic"], syn.EQTL_COLUMNS, e)
    eq = [{"tissue": "t", "dataset_id": "x", "relevant": True, "n": syn.EQTL_N, "by_gene": gp.read_eqtl_by_gene(ep)}]
    return gp.cr.load_regional_sumstats(gp_), eq, g, r


# --- End-to-end on the synthetic locus ---------------------------------------
@pytest.mark.demo_snapshot
def test_demo_recovers_planted_tiers(tmp_path):
    cmd = gp.ReproCommand(script_path=Path("skills/gwas-gene-prioritizer/gwas_gene_prioritizer.py"), args=["--demo"])
    res = gp.run_demo(tmp_path, cmd)
    got = {e.symbol: e.tier for e in res["genes"]}
    assert got == res["expected_tiers"]
    loc = res["locus"]
    assert loc["top_gene"] == "SYNG0002" and loc["nearest_gene"] == "SYNG0001" and not loc["nearest_is_top"]
    report = (tmp_path / "report.md").read_text(encoding="utf-8")
    assert "SYNTHETIC DATA" in report and "not a medical device" in report and "PR #769" in report
    r = json.loads((tmp_path / "result.json").read_text(encoding="utf-8"))
    assert r["summary"]["data_class"] == "synthetic"
    assert (tmp_path / "figures" / "locus_evidence.png").exists()


def test_no_locus_produces_no_ranking(tmp_path):
    gwas, eq, _, _ = _region(tmp_path, [], 0.0, [], 0.0, 4)
    res = gp.prioritise(gwas, GENE, eq, None, gp.LDProvider(), {})
    assert not res["locus"]["is_locus"] and all(x.tier == 0 for x in res["genes"])


def test_multi_signal_flag(tmp_path):
    gwas, eq, g, r = _region(tmp_path, [200, 60], 8.0, [200], 8.0, 2)
    lead = int(g["p"].idxmin())
    ld = tmp_path / "ld_pairs.tsv"
    pairs = pd.DataFrame({"lead_variant_id": g["variant_id"].iloc[lead], "partner_variant_id": g["variant_id"],
                          "r2": r[lead] ** 2, "dprime": "", "panel_id": "syn", "super_pop": "SYN"})
    syn._write_tsv(ld, ["# synthetic"], syn.LD_COLUMNS, pairs)
    res = gp.prioritise(gwas, GENE, eq, None, gp.PairsLD(ld), {})
    assert res["locus"]["POSSIBLE_MULTI_SIGNAL"] is True


def test_posteriors_are_coloc_abf_region_run_posteriors(tmp_path):
    """The prioritiser computes no colocalisation of its own: its PP.H0-H4 for a
    gene x tissue are exactly what coloc-abf-region-run's run_pair returns for the
    same two files (which PR #769 checks against R coloc 5.2.3)."""
    gwas, eq, _, _ = _region(tmp_path, [200], 8.0, [200], 8.0, 1)
    ours = gp.coloc_one(gwas, eq[0]["by_gene"]["SYNG0001"], "cc", eq[0], gp.DEFAULT_PARAMS, gp._lead(gwas))
    theirs = gp.cr.run_pair(gwas, eq[0]["by_gene"]["SYNG0001"], trait1_type="cc", trait2_type="quant",
                            label1="GWAS", label2="x", n2=syn.EQTL_N)["result"].pp
    assert ours["status"] == "tested"
    for k, v in theirs.items():
        assert ours[k] == v
    assert ours["PP.H4"] > 0.9


def test_demo_posteriors_unchanged_from_v1():
    """Known answer: the v1 engine (Wakefield ABF + Giambartolomei combine, written
    independently from the papers) gave these PP.H4 on the committed demo locus
    (backup/coloc-abf-prioritizer-v1, tables/coloc_results.tsv). coloc-abf-region-run
    must reproduce them."""
    cfg = json.loads((gp.DEMO_DIR / "config.json").read_text(encoding="utf-8"))
    gwas = gp.cr.load_regional_sumstats(gp.DEMO_DIR / "gwas" / "variants.tsv")
    genes = pd.read_csv(gp.DEMO_DIR / "genes.tsv", sep="\t")
    eqtl = [{**e, "by_gene": gp.read_eqtl_by_gene(gp.DEMO_DIR / "eqtl" / e["dataset_id"] / "variants.tsv")}
            for e in cfg["eqtl"]]
    res = gp.prioritise(gwas, genes, eqtl, None, gp.LDProvider(), {}, "cc")
    v1 = {("SYNG0002", "syn_islet"): 0.999992, ("SYNG0005", "syn_islet"): 0.89658,
          ("SYNG0004", "syn_other"): 0.999995, ("SYNG0003", "syn_islet"): 1.88043e-10,
          ("SYNG0001", "syn_other"): 0.225839}
    got = {(e.symbol, t): d["PP.H4"] for e in res["genes"] for t, d in e.tissues.items()}
    for k, v in v1.items():
        assert got[k] == pytest.approx(v, rel=1e-5)


def test_prior_sensitive_is_flagged_not_retiered(tmp_path):
    res = gp.run_demo(tmp_path, gp.ReproCommand(script_path=Path("x.py"), args=["--demo"]))
    g5 = next(e for e in res["genes"] if e.symbol == "SYNG0005")
    assert g5.tier == 1 and "PRIOR_SENSITIVE" in g5.flags
    assert g5.tissues["syn_islet"]["p12_sweep"] == "prior-driven"


ALLELES = st.sampled_from("ACGT")


@settings(max_examples=200, deadline=None)
@given(a=ALLELES, b=ALLELES, beta=st.floats(-5, 5, allow_nan=False).filter(lambda x: x != 0))
def test_effect_direction_survives_allele_order(a, b, beta):
    """The same association written with the alleles in either order gives one direction."""
    if a == b:
        return
    row = lambda ref, alt, bt: gp.cr.SumstatRow("v", "1", 100, ref, alt, bt, 0.1, 0.01, 0.3, None)  # noqa: E731
    gwas = row(a, b, 0.2)
    assert gp.aligned_beta2(gwas, row(a, b, beta)) == beta
    assert gp.aligned_beta2(gwas, row(b, a, -beta)) == beta


def test_pairs_ld_absent_partner_is_not_tested(tmp_path):
    p = tmp_path / "ld_pairs.tsv"
    p.write_text("# c\nlead_variant_id\tpartner_variant_id\tr2\tdprime\tpanel_id\tsuper_pop\n"
                 "1_100_A_G\t1_200_C_T\t0.42\t\tp\tEUR\n", encoding="utf-8")
    ld = gp.PairsLD(p)
    row = lambda pos, ref, alt: gp.cr.SumstatRow("v", "1", pos, ref, alt, 0.1, 0.1, 0.5, 0.3, None)  # noqa: E731
    lead, part, other = row(100, "G", "A"), row(200, "T", "C"), row(300, "A", "C")  # allele order flipped
    assert ld.r2(lead, part) == 0.42 and ld.r2(part, lead) == 0.42
    assert ld.r2(lead, lead) == 1.0
    assert ld.r2(lead, other) is None  # not in the file: not tested, never r2 = 0
    assert ld.r2(part, other) is None  # neither is the lead


def test_reads_region_skill_formats():
    by = gp.read_eqtl_by_gene(gp.DEMO_DIR / "eqtl" / "syn_islet" / "variants.tsv")
    assert sorted(by) == [f"SYNG000{i}" for i in range(1, 7)] and all(len(v) == syn.N_SNPS for v in by.values())
    gw = gp.cr.load_regional_sumstats(gp.DEMO_DIR / "gwas" / "variants.tsv")
    assert len(gw) == syn.N_SNPS and gw[0].variant_id.startswith("syn1_")


def test_old_layout_data_dir_stops_with_a_clear_message(tmp_path, capsys):
    # A v0.1.0 folder (gwas.tsv, eqtl_<id>.tsv) instead of the region-skill layout.
    old = tmp_path / "case"
    old.mkdir()
    for name in ("gwas.tsv", "eqtl_QTD000574.tsv", "genes.tsv"):
        (old / name).write_text("x\n", encoding="utf-8")
    cfg_path = tmp_path / "case.json"
    cfg_path.write_text(json.dumps({"gwas": {"trait_type": "cc"}, "eqtl": []}), encoding="utf-8")
    with pytest.raises(gp.DataLayoutError) as err:
        gp.check_data_layout(json.loads(cfg_path.read_text(encoding="utf-8")), old)
    msg = str(err.value)
    assert str((old / "gwas" / "variants.tsv").resolve()) in msg  # the exact missing path, for debugging
    assert "genes.tsv" in msg and "pre-0.2.0 layout" in msg
    assert gp.main(["--input", str(cfg_path), "--data-dir", str(old), "--output", str(tmp_path / "out")]) == 2
    assert "input error" in capsys.readouterr().err
    assert not (tmp_path / "out" / "report.md").exists()
    gp.check_data_layout(json.loads((gp.DEMO_DIR / "config.json").read_text(encoding="utf-8")), gp.DEMO_DIR)


def test_variant_lookup_by_position():
    cfg = json.loads((gp.DEMO_DIR / "config.json").read_text(encoding="utf-8"))
    gwas = gp.cr.load_regional_sumstats(gp.DEMO_DIR / "gwas" / "variants.tsv")
    genes = pd.read_csv(gp.DEMO_DIR / "genes.tsv", sep="\t")
    eqtl = [{**e, "by_gene": gp.read_eqtl_by_gene(gp.DEMO_DIR / "eqtl" / e["dataset_id"] / "variants.tsv")}
            for e in cfg["eqtl"]]
    lk = gp.variant_lookups({"chrom": "syn1", "pos": 1_100_000}, gwas, eqtl, genes, None)
    assert lk[0]["dataset"] == "GWAS" and lk[0]["category"] == "significant"
    assert sum(1 for x in lk if "carriers" in x) == 12  # 6 genes x 2 tissues, Bonferroni over 12
    missing = gp.variant_lookups({"chrom": "syn1", "pos": 7}, gwas, eqtl, genes, None)
    assert all(x["category"] == "not tested (variant absent)" for x in missing)


def test_nominal_hits_are_not_findings_when_underpowered_or_uncorrected():
    c = gp.categorise_lookup(-0.58, 0.27, 0.033, None, n_carriers=8, n_tests=70)
    assert c.startswith("nominal P < 0.05 only") and "fewer than 20" in c and "70 tests" in c
    assert gp.categorise_lookup(0.5, 0.05, 1e-20, None, n_carriers=200, n_tests=70).startswith("significant")


def test_committed_demo_files_match_generator(tmp_path):
    """examples/synthetic_locus must be exactly what prioritizer_synthetic.py writes."""
    for p in syn.write_demo_files(tmp_path):
        rel = p.relative_to(tmp_path)
        committed = syn.DEMO_DIR / rel
        # line endings normalised: Windows checkouts may convert LF to CRLF
        same = committed.read_bytes().replace(b"\r\n", b"\n") == p.read_bytes().replace(b"\r\n", b"\n")
        assert same, f"{rel} is stale: run prioritizer_synthetic.py"


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("gwas-gene-prioritizer", tmp_path, float_digits=6) == snapshot({'report.md': """\
# Gene prioritisation: Synthetic demo locus (planted truth)

**SYNTHETIC DATA: software test output. These numbers describe the simulated locus, not any real gene or disease.**

- Data class: `synthetic`
- Lead variant: `syn1_1100000_C_T`, P = 6.76e-17
- Status: **locus defined**
- Candidate genes (TSS within ±1000 kb): 6
- Nearest gene (baseline): **SYNG0001**
- Top-ranked gene: **SYNG0002** (Tier 1); nearest gene is different
- POSSIBLE_MULTI_SIGNAL: False (1 variants checked, 0 without LD)
- LD source: ld_pairs.tsv (lead syn1_1100000_C_T; synthetic_block_ar1_rho0.9 SYN)
- Colocalisation: coloc.abf computed by coloc-abf-region-run (ClawBio PR #769, MIT, Aviv Madar)

## Ranked genes

| Rank | Gene | Tier | Best PP.H4 (relevant) | DE | Dist (kb) | Flags | Reason |
|---|---|---|---|---|---|---|---|
| 1 | SYNG0002 | 1 | 1.000 | concordant | 15.0 | - | colocalises in syn_islet; DE direction concordant |
| 2 | SYNG0005 | 1 | 0.897 | concordant | 40.0 | PRIOR_SENSITIVE | colocalises in syn_islet; DE direction concordant |
| 3 | SYNG0006 | 2 | 1.000 | discordant | 50.0 | DE_DISCORDANT | colocalises in syn_islet; DE discordant |
| 4 | SYNG0004 | 3 | 0.081 | not_tested | 30.0 | - | colocalises only with a caveat (syn_other) |
| 5 | SYNG0001 | 5 | 0.050 | not_tested | 1.0 | UNDERPOWERED | positional candidate only |
| 6 | SYNG0003 | 5 | 0.000 | not_tested | 20.0 | DISTINCT_SIGNALS | positional candidate only; distinct causal variants (PP.H3) |

Gene × tissue tests: 12 tested, 0 not tested (no eQTL data or too few shared variants).
Low PP.H4 with H0/H1/H2 dominating means **not detected; not evidence of absence**.

## Data

- synthetic GWAS (cc) (400 variants)
- synthetic eQTL (relevant tissue) - relevant tissue; 2400 rows, 6 molecular traits
- synthetic eQTL (non-relevant tissue) - not relevant tissue; 2400 rows, 6 molecular traits
- LD: ld_pairs.tsv (lead syn1_1100000_C_T; synthetic_block_ar1_rho0.9 SYN)
- DE: synthetic DE table

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "gwas-gene-prioritizer",
  "version": "0.2.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "",
  "datasets": [],
  "summary": {
    "data_class": "synthetic",
    "status": "locus defined",
    "top_gene": "SYNG0002",
    "top_tier": 1,
    "nearest_gene": "SYNG0001"
  },
  "data": {
    "data_class": "synthetic",
    "case": "Synthetic demo locus (planted truth)",
    "locus": {
      "lead_variant": "syn1_1100000_C_T",
      "lead_pos": 1100000,
      "lead_p": 6.76392e-17,
      "chrom": "syn1",
      "is_locus": true,
      "n_candidate_genes": 6,
      "nearest_gene": "SYNG0001",
      "status": "locus defined",
      "POSSIBLE_MULTI_SIGNAL": false,
      "multi_signal_checked": 1,
      "multi_signal_ld_missing": 0,
      "top_gene": "SYNG0002",
      "top_tier": 1,
      "nearest_is_top": false
    },
    "params": {
      "gwas_p": 5e-08,
      "cis_window": 1000000,
      "pp_h4": 0.8,
      "pp_h3": 0.8,
      "p1": 0.0001,
      "p2": 0.0001,
      "p12": 1e-05,
      "min_snps": 50,
      "ld_discordant_r2": 0.5,
      "multi_signal_r2": 0.1,
      "de_fdr": 0.05,
      "de_lead_eqtl_p": 0.05,
      "multi_signal_max_checks": 20
    },
    "colocalisation_engine": "coloc-abf-region-run (ClawBio PR #769, MIT, Aviv Madar)",
    "sources": [
      "synthetic GWAS (cc) (400 variants)",
      "synthetic eQTL (relevant tissue) - relevant tissue; 2400 rows, 6 molecular traits",
      "synthetic eQTL (non-relevant tissue) - not relevant tissue; 2400 rows, 6 molecular traits",
      "LD: ld_pairs.tsv (lead syn1_1100000_C_T; synthetic_block_ar1_rho0.9 SYN)",
      "DE: synthetic DE table"
    ],
    "lookups": [],
    "ld_source": "ld_pairs.tsv (lead syn1_1100000_C_T; synthetic_block_ar1_rho0.9 SYN)",
    "ranking": [
      {
        "rank": 1,
        "gene_id": "SYNG0002",
        "symbol": "SYNG0002",
        "tier": 1,
        "best_pp_h4": 0.999992,
        "n_coloc_tissues": 1,
        "de_class": "concordant",
        "dist_kb": 15.0,
        "is_nearest": false,
        "flags": "",
        "reason": "colocalises in syn_islet; DE direction concordant"
      },
      {
        "rank": 2,
        "gene_id": "SYNG0005",
        "symbol": "SYNG0005",
        "tier": 1,
        "best_pp_h4": 0.89658,
        "n_coloc_tissues": 1,
        "de_class": "concordant",
        "dist_kb": 40.0,
        "is_nearest": false,
        "flags": "PRIOR_SENSITIVE",
        "reason": "colocalises in syn_islet; DE direction concordant"
      },
      {
        "rank": 3,
        "gene_id": "SYNG0006",
        "symbol": "SYNG0006",
        "tier": 2,
        "best_pp_h4": 0.999994,
        "n_coloc_tissues": 1,
        "de_class": "discordant",
        "dist_kb": 50.0,
        "is_nearest": false,
        "flags": "DE_DISCORDANT",
        "reason": "colocalises in syn_islet; DE discordant"
      },
      {
        "rank": 4,
        "gene_id": "SYNG0004",
        "symbol": "SYNG0004",
        "tier": 3,
        "best_pp_h4": 0.081021,
        "n_coloc_tissues": 1,
        "de_class": "not_tested",
        "dist_kb": 30.0,
        "is_nearest": false,
        "flags": "",
        "reason": "colocalises only with a caveat (syn_other)"
      },
      {
        "rank": 5,
        "gene_id": "SYNG0001",
        "symbol": "SYNG0001",
        "tier": 5,
        "best_pp_h4": 0.0496156,
        "n_coloc_tissues": 0,
        "de_class": "not_tested",
        "dist_kb": 1.0,
        "is_nearest": true,
        "flags": "UNDERPOWERED",
        "reason": "positional candidate only"
      },
      {
        "rank": 6,
        "gene_id": "SYNG0003",
        "symbol": "SYNG0003",
        "tier": 5,
        "best_pp_h4": 1.88043e-10,
        "n_coloc_tissues": 0,
        "de_class": "not_tested",
        "dist_kb": 20.0,
        "is_nearest": false,
        "flags": "DISTINCT_SIGNALS",
        "reason": "positional candidate only; distinct causal variants (PP.H3)"
      }
    ]
  }
}\
""", 'tables/coloc_results.tsv': """\
gene_id	symbol	tissue	relevant	status	reason	nsnps	PP.H0	PP.H1	PP.H2	PP.H3	PP.H4	p12_sweep	priors_adjusted	conflicting_rows_dropped	shared_variant	top_eqtl	r2_leads	flags
SYNG0002	SYNG0002	syn_islet	True	tested		400	3.09577e-21	2.55352e-11	1.22201e-13	7.97265e-06	0.999992	robust		0	syn1_1100000_C_T	syn1_1100000_C_T	1.0	
SYNG0002	SYNG0002	syn_other	False	tested		400	1.12044e-10	0.92418	3.62511e-12	0.0298554	0.0459644	no shared signal		0	syn1_1100000_C_T	syn1_1062500_T_G		
SYNG0005	SYNG0005	syn_islet	True	tested		400	1.19767e-11	0.0987889	6.70151e-13	0.00463109	0.89658	prior-driven		0	syn1_1100000_C_T	syn1_1100000_C_T	1.0	PRIOR_SENSITIVE
SYNG0005	SYNG0005	syn_other	False	tested		400	1.10326e-10	0.910012	4.67695e-12	0.0385259	0.0514619	no shared signal		0	syn1_1100000_C_T	syn1_1004000_T_C		
SYNG0006	SYNG0006	syn_islet	True	tested		400	1.06273e-21	8.76579e-12	1.21946e-13	5.86904e-06	0.999994	robust		0	syn1_1100000_C_T	syn1_1100000_C_T	1.0	
SYNG0006	SYNG0006	syn_other	False	tested		400	1.0922e-10	0.900889	6.43332e-12	0.0530185	0.0460922	no shared signal		0	syn1_1100000_C_T	syn1_1153000_A_G		
SYNG0004	SYNG0004	syn_islet	True	tested		400	1.07532e-10	0.886965	3.89101e-12	0.0320136	0.081021	no shared signal		0	syn1_1100000_C_T	syn1_1163500_G_A		
SYNG0004	SYNG0004	syn_other	False	tested		400	2.49299e-22	2.05632e-12	1.21861e-13	5.16711e-06	0.999995	robust		0	syn1_1100000_C_T	syn1_1100000_C_T	1.0	
SYNG0001	SYNG0001	syn_islet	True	tested		400	1.10919e-10	0.914904	4.30751e-12	0.0354804	0.0496156	no shared signal		0	syn1_1100000_C_T	syn1_1018000_C_A		
SYNG0001	SYNG0001	syn_other	False	tested		400	9.0413e-11	0.745763	3.47021e-12	0.0283979	0.225839	no shared signal		0	syn1_1100000_C_T	syn1_1063000_G_A		
SYNG0003	SYNG0003	syn_islet	True	tested		400	2.98515e-19	2.46227e-09	1.21236e-10	1	1.88043e-10	no shared signal		0	syn1_1100000_C_T	syn1_1160000_C_T		
SYNG0003	SYNG0003	syn_other	False	tested		400	1.11074e-10	0.916186	4.6846e-12	0.0385952	0.0452188	no shared signal		0	syn1_1100000_C_T	syn1_1114500_A_G		
""", 'tables/de_support.tsv': """\
gene_id	symbol	predicted_direction	de_class	detail
SYNG0002	SYNG0002	1	concordant	log2FC=1.00, padj=0.001
SYNG0005	SYNG0005	1	concordant	log2FC=1.00, padj=0.001
SYNG0006	SYNG0006	1	discordant	log2FC=-1.00, padj=0.001
SYNG0004	SYNG0004	0	not_tested	no predicted direction
SYNG0001	SYNG0001	0	not_tested	no predicted direction
SYNG0003	SYNG0003	0	not_tested	no predicted direction
""", 'tables/gene_ranking.tsv': """\
rank	gene_id	symbol	tier	best_pp_h4	n_coloc_tissues	de_class	dist_kb	is_nearest	flags	reason
1	SYNG0002	SYNG0002	1	0.999992	1	concordant	15.0	False		colocalises in syn_islet; DE direction concordant
2	SYNG0005	SYNG0005	1	0.89658	1	concordant	40.0	False	PRIOR_SENSITIVE	colocalises in syn_islet; DE direction concordant
3	SYNG0006	SYNG0006	2	0.999994	1	discordant	50.0	False	DE_DISCORDANT	colocalises in syn_islet; DE discordant
4	SYNG0004	SYNG0004	3	0.081021	1	not_tested	30.0	False		colocalises only with a caveat (syn_other)
5	SYNG0001	SYNG0001	5	0.0496156	0	not_tested	1.0	True	UNDERPOWERED	positional candidate only
6	SYNG0003	SYNG0003	5	1.88043e-10	0	not_tested	20.0	False	DISTINCT_SIGNALS	positional candidate only; distinct causal variants (PP.H3)
""", 'tables/loci.tsv': """\
lead_variant	lead_pos	lead_p	chrom	is_locus	n_candidate_genes	nearest_gene	status	POSSIBLE_MULTI_SIGNAL	multi_signal_ld_missing	top_gene	top_tier	nearest_is_top
syn1_1100000_C_T	1100000	6.76392e-17	syn1	True	6	SYNG0001	locus defined	False	0	SYNG0002	1	False
"""})
