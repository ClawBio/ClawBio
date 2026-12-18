"""Tests for phenotype-variant-ranker.

Expected values in the known-answer tests come from the three pinned public files
(see demo/demo_data_provenance.json): HPO hp.obo and genes_to_phenotype.txt release
v2026-09-01, and MSTExplorer phenomix_results.tsv.gz v0.1.10. They were computed on
2026-12-05 with a separate script, not with this skill's code.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner
from clawbio.common.checksums import sha256_file

SKILL_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = SKILL_DIR.parents[1]
SCRIPT = SKILL_DIR / "phenotype_variant_ranker.py"

_spec = importlib.util.spec_from_file_location("phenotype_variant_ranker", SCRIPT)
pvr = importlib.util.module_from_spec(_spec)
sys.modules["phenotype_variant_ranker"] = pvr
_spec.loader.exec_module(pvr)

SEIZURE, GDD, MICRO, HYPOTONIA = "HP:0001250", "HP:0001263", "HP:0000252", "HP:0001252"
DEMO_TERMS = [SEIZURE, GDD, MICRO, HYPOTONIA]


@pytest.fixture(scope="module")
def demo_refs():
    return pvr.load_reference_data(demo=True, terms=DEMO_TERMS)


@pytest.fixture(scope="module")
def demo_result(demo_refs):
    terms = pvr.load_hpo_terms(pvr.DEMO_HPO)
    candidates = pvr.load_candidates(pvr.DEMO_CANDIDATES)
    return pvr.analyse(terms, candidates, demo_refs)


def _ranked(result):
    return {r["gene"]: r for r in result["ranked"]}


# --------------------------------------------------------------------------- #
# Known answers from the pinned files
# --------------------------------------------------------------------------- #

def test_known_answer_seizure_top_cell_type(demo_result):
    """Seizure (HP:0001250): 23 enriched cell types (q < 0.05, estimate > 0; 4 more significant rows are
    depleted); top Excitatory_neurons, DescartesHuman, estimate 0.150,
    q = 3.354114e-23. Source: phenomix_results.tsv.gz, MSTExplorer v0.1.10; Schilder BM, Murphy KB,
    Dash H, et al., Genome Med 2026, doi:10.1186/s13073-026-01692-0 (significance at FDR < 0.05)."""
    seizure = demo_result["cell_types"][SEIZURE]
    assert seizure["status"] == "significant"
    assert len(seizure["cell_types"]) == 23
    assert seizure["significant_depleted_rows"] == 4
    top = seizure["cell_types"][0]
    assert (top["atlas"], top["cell_type"]) == ("DescartesHuman", "Excitatory_neurons")
    assert top["q"] == pytest.approx(3.354114e-23, rel=1e-5)


def test_known_answer_significant_counts_per_term(demo_result):
    """q < 0.05 rows per term in phenomix_results v0.1.10, enriched (estimate > 0) / depleted (estimate < 0):
    Seizure 23/4, Hypotonia 22/5, GDD 22/4, Microcephaly 12/1 (27, 27, 26 and 13 significant in total)."""
    counts = {t: len(v["cell_types"]) for t, v in demo_result["cell_types"].items()}
    depleted = {t: v["significant_depleted_rows"] for t, v in demo_result["cell_types"].items()}
    assert counts == {SEIZURE: 23, HYPOTONIA: 22, GDD: 22, MICRO: 12}
    assert depleted == {SEIZURE: 4, HYPOTONIA: 5, GDD: 4, MICRO: 1}


def test_known_answer_information_content(demo_result):
    """Genes annotated to each term or a descendant (zero-frequency rows excluded), out of 5,277 genes
    with at least one counted annotation, from hp.obo + genes_to_phenotype.txt v2026-09-01:
    Seizure 2,092; GDD 2,063; Microcephaly 1,431; Hypotonia 1,959. IC = -ln(n / 5277)."""
    ic = demo_result["term_stats"]
    assert ic["total_genes"] == 5277
    expected = {SEIZURE: 2092, GDD: 2063, MICRO: 1431, HYPOTONIA: 1959}
    for term, n in expected.items():
        assert ic["terms"][term]["genes"] == n
        assert ic["terms"][term]["ic"] == pytest.approx(-math.log(n / 5277), abs=1e-9)


def test_known_answer_genes_matching_all_terms(demo_result):
    """793 of 5,277 annotated genes match all four demo terms (propagated, zero-frequency excluded)."""
    assert demo_result["term_stats"]["genes_matching_all_terms"] == 793


def test_known_answer_ranking(demo_result):
    """From the pinned HPO files: STXBP1 and KCNT1 match all four terms; ASPM matches Seizure, GDD,
    Microcephaly; PCDH19 matches Seizure (only via descendant seizure terms), GDD and Hypotonia;
    TSC2 matches Seizure."""
    ranked = _ranked(demo_result)
    assert set(ranked) == {"STXBP1", "KCNT1", "ASPM", "PCDH19", "TSC2"}
    assert sorted(ranked["STXBP1"]["matched_terms"]) == sorted(DEMO_TERMS)
    assert sorted(ranked["KCNT1"]["matched_terms"]) == sorted(DEMO_TERMS)
    assert sorted(ranked["ASPM"]["matched_terms"]) == sorted([SEIZURE, GDD, MICRO])
    assert sorted(ranked["PCDH19"]["matched_terms"]) == sorted([SEIZURE, GDD, HYPOTONIA])
    assert ranked["TSC2"]["matched_terms"] == [SEIZURE]
    assert {g: r["rank"] for g, r in ranked.items()} == {
        "STXBP1": 1, "KCNT1": 1, "ASPM": 3, "PCDH19": 4, "TSC2": 5}
    assert demo_result["top_is_tied"] is True
    assert ranked["STXBP1"]["score"] == pytest.approx(4.160342, abs=1e-6)
    assert ranked["PCDH19"]["score"] == pytest.approx(2.855357, abs=1e-6)


def test_known_answer_descendant_match_pcdh19(demo_result):
    """PCDH19 has no direct HP:0001250 row in genes_to_phenotype v2026-09-01; its Seizure link comes
    from descendant terms, e.g. line 274365, HP:0007270 Atypical absence seizure."""
    pcdh19 = _ranked(demo_result)["PCDH19"]
    seizure_ev = [e for e in pcdh19["evidence"] if e["proband_term"] == SEIZURE]
    assert seizure_ev and all(e["relation"] == "descendant" for e in seizure_ev)
    assert any(e["source_line"] == 274365 and e["annotated_term"] == "HP:0007270" for e in seizure_ev)


def test_known_answer_best_single_disease(demo_result):
    """KCNT1: OMIM:614959 alone covers all four terms. STXBP1: no single disease covers all four;
    the best, ORPHA:495818, covers Seizure, Microcephaly and Hypotonia."""
    ranked = _ranked(demo_result)
    assert ranked["KCNT1"]["best_disease"]["disease_id"] == "OMIM:614959"
    assert len(ranked["KCNT1"]["best_disease"]["matched_terms"]) == 4
    assert ranked["STXBP1"]["best_disease"]["disease_id"] == "ORPHA:495818"
    assert sorted(ranked["STXBP1"]["best_disease"]["matched_terms"]) == sorted([SEIZURE, MICRO, HYPOTONIA])


def test_known_answer_cannot_decide(demo_result):
    """CFTR: annotated, no match. FOXL2: its only link is line 13987, Microcephaly with frequency 0/4
    (observed in no patient). OR4F5: no rows in genes_to_phenotype v2026-09-01."""
    reasons = {r["gene"]: r["reason_code"] for r in demo_result["cannot_decide"]}
    assert reasons == {
        "CFTR": "no_matching_terms",
        "FOXL2": "only_zero_frequency_annotations",
        "OR4F5": "gene_not_in_annotations",
    }
    foxl2 = next(r for r in demo_result["cannot_decide"] if r["gene"] == "FOXL2")
    assert [(e["source_line"], e["frequency"]) for e in foxl2["excluded_evidence"]] == [(13987, "0/4")]


def test_every_rank_points_to_evidence_lines(demo_result):
    for row in demo_result["ranked"]:
        terms_with_evidence = {e["proband_term"] for e in row["evidence"]}
        assert terms_with_evidence == set(row["matched_terms"]), row["gene"]
        for ev in row["evidence"]:
            assert ev["source_line"] > 1 and ev["disease_id"]
            assert not pvr.is_zero_frequency(ev["frequency"])


# --------------------------------------------------------------------------- #
# Unit behaviour
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("value,expected", [
    ("0/4", True), ("0/27", True), ("0%", True), ("0.0%", True), ("HP:0040285", True),
    ("1/21", False), ("12/15", False), ("50%", False), ("HP:0040282", False), ("-", False), ("", False),
])
def test_zero_frequency_detection(value, expected):
    assert pvr.is_zero_frequency(value) is expected


def test_unknown_or_obsolete_term_is_reported_not_used():
    onto = pvr.Ontology(names={"HP:0000001": "Root", "HP:0000002": "A", "HP:0000005": "Old"},
                        parents={"HP:0000002": {"HP:0000001"}}, obsolete={"HP:0000005"}, release="v-test")
    refs = pvr.ReferenceData(phenomix_rows=[], g2p_rows=[], ontology=onto, term_stats=None, datasets=[])
    result = pvr.analyse(["HP:0000002", "HP:9999999", "HP:0000005"], [], refs)
    assert result["hpo_terms"] == ["HP:0000002"]
    assert result["terms_not_used"] == [
        {"hpo_id": "HP:0000005", "reason": "obsolete in HPO v-test"},
        {"hpo_id": "HP:9999999", "reason": "not in HPO v-test"},
    ]


def test_parse_obo_reads_alt_id_and_replaced_by(tmp_path):
    obo = tmp_path / "hp.obo"
    obo.write_text(
        "format-version: 1.2\ndata-version: hp/releases/2026-01-01\n\n"
        "[Term]\nid: HP:0000001\nname: Root\n\n"
        "[Term]\nid: HP:0000002\nname: A\nalt_id: HP:0000009\nis_a: HP:0000001 ! Root\n\n"
        "[Term]\nid: HP:0000005\nname: Old\nis_obsolete: true\nreplaced_by: HP:0000002\n",
        encoding="utf-8")
    onto = pvr.parse_obo(obo)
    assert onto.alt_ids == {"HP:0000009": "HP:0000002"}
    assert onto.replaced_by == {"HP:0000005": "HP:0000002"}
    assert onto.resolve("HP:0000009") == ("HP:0000002", "alt_id")
    assert onto.resolve("HP:0000005") == ("HP:0000002", "replaced_by")
    assert onto.resolve("HP:9999999") is None


def test_merged_or_replaced_term_is_mapped_and_kept_in_the_score():
    onto = pvr.Ontology(names={"HP:0000001": "Root", "HP:0000002": "A", "HP:0000005": "Old", "HP:0000006": "Gone"},
                        parents={"HP:0000002": {"HP:0000001"}}, obsolete={"HP:0000005", "HP:0000006"},
                        release="v-test", alt_ids={"HP:0000009": "HP:0000002"},
                        replaced_by={"HP:0000005": "HP:0000002"})
    g2p = [{"source_line": 2, "gene_symbol": "G1", "hpo_id": "HP:0000002", "hpo_name": "A",
            "frequency": "1/2", "disease_id": "D1"}]
    cands = [{"gene": "G1", "variant": "SYN-G1", "consequence": "missense_variant"}]
    refs = pvr.ReferenceData(phenomix_rows=[], g2p_rows=g2p, ontology=onto, term_stats=None, datasets=[])
    result = pvr.analyse(["HP:0000009", "HP:0000005", "HP:0000006"], cands, refs)
    assert result["hpo_terms"] == ["HP:0000002"]
    assert result["terms_mapped"] == [
        {"hpo_id": "HP:0000005", "used_as": "HP:0000002", "via": "replaced_by"},
        {"hpo_id": "HP:0000009", "used_as": "HP:0000002", "via": "alt_id"},
    ]
    assert result["terms_not_used"] == [{"hpo_id": "HP:0000006", "reason": "obsolete in HPO v-test"}]
    assert [r["gene"] for r in result["ranked"]] == ["G1"]
    assert "Mapped: HP:0000009 is used as HP:0000002 (alt_id in HPO)." in pvr._report(result, "# t")


@pytest.mark.parametrize("bad_q", ["NA", "nan", "inf", "-0.1", "1.5", ""])
def test_invalid_q_names_column_and_line(tmp_path, bad_q):
    p = tmp_path / "phenomix_subset.tsv"
    p.write_text("ctd\tmodel_id\thpo_id\tCellType\testimate\tp\tq\n"
                 "A\tm\tHP:0000002\tT\t1\t0.1\t0.01\n"
                 f"A\tm\tHP:0000002\tU\t1\t0.1\t{bad_q}\n", encoding="utf-8")
    with pytest.raises(ValueError, match="column q is not a number between 0 and 1 on line 3"):
        pvr._read_phenomix(p, {"HP:0000002"})


def test_term_without_published_cell_types_says_so(demo_refs):
    refs = pvr.ReferenceData(phenomix_rows=[], g2p_rows=demo_refs.g2p_rows, ontology=demo_refs.ontology,
                             term_stats=demo_refs.term_stats, datasets=[])
    result = pvr.analyse([SEIZURE], [], refs)
    assert result["cell_types"][SEIZURE]["status"] == "not_in_published_results"


# --------------------------------------------------------------------------- #
# Properties on a synthetic ontology
# --------------------------------------------------------------------------- #

# Root HP:0000001 > A HP:0000002 > A1 HP:0000004 ; Root > B HP:0000003
SYN_ONTOLOGY = pvr.Ontology(
    names={"HP:0000001": "Root", "HP:0000002": "A", "HP:0000003": "B", "HP:0000004": "A1"},
    parents={"HP:0000002": {"HP:0000001"}, "HP:0000003": {"HP:0000001"}, "HP:0000004": {"HP:0000002"}},
    obsolete=set(),
    release="synthetic",
)
SYN_TERMS = ["HP:0000002", "HP:0000003", "HP:0000004"]
GENES = ["G1", "G2", "G3", "G4", "G5"]


@st.composite
def synthetic_case(draw):
    links = draw(st.lists(st.tuples(st.sampled_from(GENES), st.sampled_from(SYN_TERMS),
                                    st.sampled_from(["1/2", "-", "0/3"]), st.sampled_from(["D1", "D2"])),
                          max_size=14))
    g2p = [{"source_line": i + 2, "gene_symbol": g, "hpo_id": t, "hpo_name": t, "frequency": f,
            "disease_id": d} for i, (g, t, f, d) in enumerate(links)]
    genes = draw(st.lists(st.sampled_from([*GENES, "G6"]), min_size=1, max_size=6, unique=True))
    candidates = [{"gene": g, "variant": f"SYN-{g}", "consequence": "missense_variant"} for g in genes]
    terms = draw(st.lists(st.sampled_from(["HP:0000002", "HP:0000003"]), min_size=1, max_size=2, unique=True))
    return terms, candidates, g2p


def _refs(g2p):
    return pvr.ReferenceData(phenomix_rows=[], g2p_rows=g2p, ontology=SYN_ONTOLOGY, term_stats=None, datasets=[])


def _key(result):
    return json.dumps({k: result[k] for k in ("ranked", "cannot_decide", "cell_types", "term_stats")},
                      sort_keys=True)


@settings(deadline=None, max_examples=150)
@given(synthetic_case(), st.randoms())
def test_input_order_does_not_change_result(case, rnd):
    terms, candidates, g2p = case
    a = pvr.analyse(terms, candidates, _refs(g2p))
    t2, c2, g2 = list(terms), list(candidates), list(g2p)
    rnd.shuffle(t2), rnd.shuffle(c2), rnd.shuffle(g2)
    assert _key(a) == _key(pvr.analyse(t2, c2, _refs(g2)))


@settings(deadline=None, max_examples=150)
@given(synthetic_case())
def test_score_rank_and_cannot_decide_invariants(case):
    terms, candidates, g2p = case
    result = pvr.analyse(terms, candidates, _refs(g2p))
    ranked = {r["gene"] for r in result["ranked"]}
    undecided = {r["gene"] for r in result["cannot_decide"]}
    assert ranked.isdisjoint(undecided)
    assert ranked | undecided == {c["gene"] for c in candidates}
    ic = {t: v["ic"] for t, v in result["term_stats"]["terms"].items()}
    for row in result["ranked"]:
        assert row["matched_terms"] and set(row["matched_terms"]) <= set(terms)
        assert row["score"] == pytest.approx(sum(ic[t] for t in row["matched_terms"]))
        assert all(not pvr.is_zero_frequency(e["frequency"]) for e in row["evidence"])
    for a in result["ranked"]:
        for b in result["ranked"]:
            if a["score"] > b["score"] + 1e-9:
                assert a["rank"] < b["rank"]
            if abs(a["score"] - b["score"]) <= 1e-9:
                assert a["rank"] == b["rank"]


@settings(deadline=None, max_examples=100)
@given(synthetic_case())
def test_annotation_to_child_counts_for_parent_never_the_reverse(case):
    _, candidates, g2p = case
    result = pvr.analyse(["HP:0000002"], candidates, _refs(g2p))
    for row in result["ranked"]:
        for ev in row["evidence"]:
            assert ev["annotated_term"] in {"HP:0000002", "HP:0000004"}
    child_only = pvr.analyse(["HP:0000004"], candidates, _refs(g2p))
    for row in child_only["ranked"]:
        assert all(ev["annotated_term"] == "HP:0000004" for ev in row["evidence"])


@settings(deadline=None, max_examples=100)
@given(synthetic_case())
def test_adding_a_zero_frequency_row_never_changes_the_result(case):
    terms, candidates, g2p = case
    extra = [*g2p, {"source_line": 9999, "gene_symbol": candidates[0]["gene"], "hpo_id": terms[0],
                    "hpo_name": terms[0], "frequency": "0/5", "disease_id": "D9"}]
    a, b = pvr.analyse(terms, candidates, _refs(g2p)), pvr.analyse(terms, candidates, _refs(extra))
    strip = lambda r: [{k: v for k, v in x.items() if k != "excluded_evidence"} for x in r]
    assert strip(a["ranked"]) == strip(b["ranked"])
    assert {r["gene"] for r in a["cannot_decide"]} == {r["gene"] for r in b["cannot_decide"]}


# --------------------------------------------------------------------------- #
# Input validation
# --------------------------------------------------------------------------- #

def test_bad_hpo_id_is_rejected(tmp_path):
    p = tmp_path / "terms.txt"
    p.write_text("HP:12\n")
    with pytest.raises(ValueError, match="HPO"):
        pvr.load_hpo_terms(p)


def test_input_files_saved_with_a_byte_order_mark_are_read(tmp_path):
    hpo = tmp_path / "hpo.txt"
    hpo.write_text("HP:0001250\n", encoding="utf-8-sig")
    cands = tmp_path / "cands.tsv"
    cands.write_text("gene\tvariant\tconsequence\nKCNT1\tSYN-1\tmissense_variant\n", encoding="utf-8-sig")
    assert pvr.load_hpo_terms(hpo) == ["HP:0001250"]
    assert pvr.load_candidates(cands)[0]["gene"] == "KCNT1"


def test_duplicate_candidate_is_rejected(tmp_path):
    p = tmp_path / "cands.tsv"
    p.write_text("gene\tvariant\tconsequence\nKCNT1\tSYN-1\tmissense_variant\nKCNT1\tSYN-1\tmissense_variant\n",
                 encoding="utf-8")
    with pytest.raises(ValueError, match="more than once"):
        pvr.load_candidates(p)


def test_gene_in_wrong_letter_case_gets_a_hint():
    g2p = [{"source_line": 2, "gene_symbol": "KCNT1", "hpo_id": "HP:0000002", "hpo_name": "A",
            "frequency": "1/2", "disease_id": "D1"}]
    cands = [{"gene": "kcnt1", "variant": "SYN-1", "consequence": "missense_variant"}]
    result = pvr.analyse(["HP:0000002"], cands, _refs(g2p))
    row = result["cannot_decide"][0]
    assert row["reason_code"] == "gene_not_in_annotations"
    assert "KCNT1 (different letter case)" in row["reason"]


def _parent_child_refs():
    onto = pvr.Ontology(names={"HP:0000001": "Root", "HP:0000002": "A", "HP:0000003": "A child"},
                        parents={"HP:0000002": {"HP:0000001"}, "HP:0000003": {"HP:0000002"}},
                        obsolete=set(), release="v-test")
    g2p = [{"source_line": 2, "gene_symbol": "PARENT_ONLY", "hpo_id": "HP:0000002", "hpo_name": "A",
            "frequency": "1/2", "disease_id": "D1"},
           {"source_line": 3, "gene_symbol": "CHILD", "hpo_id": "HP:0000003", "hpo_name": "A child",
            "frequency": "1/2", "disease_id": "D2"},
           {"source_line": 4, "gene_symbol": "OTHER", "hpo_id": "HP:0000001", "hpo_name": "Root",
            "frequency": "1/2", "disease_id": "D3"}]
    return pvr.ReferenceData(phenomix_rows=[], g2p_rows=g2p, ontology=onto, term_stats=None, datasets=[])


def test_parent_and_child_terms_both_match_and_each_symptom_scores_once():
    refs = _parent_child_refs()
    cands = [{"gene": "PARENT_ONLY", "variant": "SYN-1", "consequence": "x"},
             {"gene": "CHILD", "variant": "SYN-2", "consequence": "x"}]
    result = pvr.analyse(["HP:0000002", "HP:0000003"], cands, refs)
    assert result["hpo_terms"] == ["HP:0000002", "HP:0000003"]
    assert result["terms_not_used"] == []
    rows = {r["gene"]: r for r in result["ranked"]}
    ic = {t: result["term_stats"]["terms"][t]["ic"] for t in ("HP:0000002", "HP:0000003")}
    # a gene annotated only to the broader term still matches and is ranked
    assert rows["PARENT_ONLY"]["matched_terms"] == ["HP:0000002"]
    assert rows["PARENT_ONLY"]["score"] == round(ic["HP:0000002"], pvr.SCORE_DIGITS)
    # a gene annotated to the child explains both terms, but the symptom scores once (the child only)
    assert rows["CHILD"]["matched_terms"] == ["HP:0000002", "HP:0000003"]
    assert rows["CHILD"]["scored_terms"] == ["HP:0000003"]
    assert rows["CHILD"]["score"] == round(ic["HP:0000003"], pvr.SCORE_DIGITS)
    assert rows["CHILD"]["best_disease"]["score"] == rows["CHILD"]["score"]
    # the reader can see which matched term was left out of the score, in the report and the table
    report = pvr._report(result, "# t")
    assert "(not scored, implied by a more specific match: HP:0000002)" in report


def test_significant_depleted_cell_type_is_not_listed_behind_the_phenotype(demo_refs):
    cells = pvr.cell_types_for_terms(["HP:0001250"], demo_refs.phenomix_rows, 0.05)["HP:0001250"]
    listed = {(c["atlas"], c["cell_type"]) for c in cells["cell_types"]}
    assert ("DescartesHuman", "Ciliated_epithelial_cells") not in listed
    assert cells["significant_depleted_rows"] == 4
    rows = [r for r in demo_refs.phenomix_rows if r["hpo_id"] == "HP:0001250"]
    assert all(float(r["estimate"]) > 0 for r in rows
               if (r["ctd"], r["CellType"]) in listed and float(r["q"]) < 0.05)


@pytest.mark.parametrize("bad_estimate", ["NA", "nan", "inf", ""])
def test_invalid_estimate_names_column_and_line(tmp_path, bad_estimate):
    p = tmp_path / "phenomix_subset.tsv"
    p.write_text("ctd\tmodel_id\thpo_id\tCellType\testimate\tp\tq\n"
                 f"A\tm\tHP:0000002\tU\t{bad_estimate}\t0.1\t0.01\n", encoding="utf-8")
    with pytest.raises(ValueError, match="column estimate is not a finite number on line 2"):
        pvr._read_phenomix(p, {"HP:0000002"})


def test_candidate_file_with_only_a_header_is_rejected(tmp_path):
    p = tmp_path / "cands.tsv"
    p.write_text("gene\tvariant\tconsequence\n", encoding="utf-8")
    with pytest.raises(ValueError, match="only a header"):
        pvr.load_candidates(p)


def test_best_disease_ties_are_named():
    stats = {"terms": {"HP:0000002": {"ic": 1.0}}}
    ev = [{"disease_id": d, "proband_term": "HP:0000002"} for d in ("ORPHA:9", "OMIM:2", "OMIM:1")]
    bd = pvr._best_disease(ev, stats)
    assert bd["disease_id"] == "OMIM:1"
    assert bd["tied_with"] == ["OMIM:2", "ORPHA:9"]


def test_candidates_missing_gene_column_is_rejected(tmp_path):
    p = tmp_path / "c.tsv"
    p.write_text("symbol\tvariant\tconsequence\nA\tB\tC\n")
    with pytest.raises(ValueError, match="gene"):
        pvr.load_candidates(p)


def test_reference_with_wrong_delimiter_gives_clear_error(tmp_path):
    import gzip
    p = tmp_path / "phenomix_results.tsv.gz"
    with gzip.open(p, "wt", encoding="utf-8") as f:  # tab-separated, but .gz files are read as comma
        f.write("ctd\tmodel_id\thpo_id\tCellType\testimate\tp\tq\n")
    with pytest.raises(ValueError, match="missing column"):
        pvr._read_phenomix(p, None)
    g = tmp_path / "genes_to_phenotype.txt"
    g.write_text("gene_symbol,hpo_id,hpo_name,frequency,disease_id\n")
    with pytest.raises(ValueError, match="missing column"):
        pvr._read_g2p(g)


# --------------------------------------------------------------------------- #
# End to end
# --------------------------------------------------------------------------- #

EXPECTED_OUTPUTS = [
    "report.md", "result.json", "tables/ranked_variants.tsv", "tables/evidence.tsv",
    "tables/celltypes_per_term.tsv", "tables/cannot_decide.tsv",
    "reproducibility/commands.sh", "reproducibility/environment.yml", "reproducibility/checksums.sha256",
]


def _run_demo(out: Path) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), "--demo", "--output", str(out)],
                          cwd=REPO_ROOT, capture_output=True, text=True, timeout=120, check=False)


def test_demo_writes_every_output_and_rerun_matches(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    for out in (a, b):
        proc = _run_demo(out)
        assert proc.returncode == 0, proc.stderr
        for rel in EXPECTED_OUTPUTS:
            assert (out / rel).is_file(), rel
    for rel in ("tables/ranked_variants.tsv", "tables/evidence.tsv", "tables/celltypes_per_term.tsv",
                "tables/cannot_decide.tsv"):
        assert (a / rel).read_bytes() == (b / rel).read_bytes(), rel
    ra, rb = (json.loads((d / "result.json").read_text()) for d in (a, b))
    assert ra["data"] == rb["data"] and ra["summary"] == rb["summary"]
    report = (a / "report.md").read_text()
    assert str(SKILL_DIR) not in report and str(tmp_path) not in report
    assert "not a medical device" in report


def test_demo_checksums_verify(tmp_path):
    out = tmp_path / "demo"
    assert _run_demo(out).returncode == 0
    for line in (out / "reproducibility" / "checksums.sha256").read_text().splitlines():
        digest, label = line.split("  ", 1)
        assert sha256_file(out / label) == digest, label


def test_ranked_table_columns(tmp_path):
    out = tmp_path / "demo"
    assert _run_demo(out).returncode == 0
    with open(out / "tables" / "ranked_variants.tsv", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert list(rows[0]) == ["rank", "gene", "variant", "consequence", "score", "matched_terms",
                             "scored_terms", "best_disease", "best_disease_terms", "best_disease_tied_with",
                             "tied_with"]
    assert {rows[0]["gene"], rows[1]["gene"]} == {"STXBP1", "KCNT1"}
    tsc2 = next(r for r in rows if r["gene"] == "TSC2")
    assert tsc2["best_disease"] == "OMIM:607341"
    assert tsc2["best_disease_tied_with"] == "OMIM:613254,ORPHA:538,ORPHA:805"


# --------------------------------------------------------------------------- #
# Bundled demo data matches the pinned full files (needs the full files locally)
# --------------------------------------------------------------------------- #

_FULL_DIR = os.environ.get("CLAWBIO_PVR_FULL_DATA_DIR")


@pytest.mark.slow
@pytest.mark.skipif(not _FULL_DIR, reason="set CLAWBIO_PVR_FULL_DATA_DIR to the folder holding the three full files")
def test_demo_bundle_matches_full_files(demo_refs, demo_result):
    full = Path(_FULL_DIR)
    refs_full = pvr.load_reference_data(
        phenomix_path=full / "phenomix_results.tsv.gz", g2p_path=full / "genes_to_phenotype.txt",
        obo_path=full / "hp.obo", terms=DEMO_TERMS,
    )
    genes = {r["gene_symbol"] for r in demo_refs.g2p_rows}
    by_line = lambda rows: sorted(rows, key=lambda r: r["source_line"])
    assert by_line([r for r in refs_full.g2p_rows if r["gene_symbol"] in genes]) == by_line(demo_refs.g2p_rows)
    by_id = lambda rows: sorted(rows, key=lambda r: r["model_id"])
    assert by_id(refs_full.phenomix_rows) == by_id(demo_refs.phenomix_rows)
    terms = pvr.load_hpo_terms(pvr.DEMO_HPO)
    candidates = pvr.load_candidates(pvr.DEMO_CANDIDATES)
    full_result = pvr.analyse(terms, candidates, refs_full)
    assert _key(full_result) == _key(demo_result)


# --------------------------------------------------------------------------- #
# Demo snapshot (see AGENTS.md "Demo snapshot tests")
# --------------------------------------------------------------------------- #

@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("phenotype-variant-ranker", tmp_path) == snapshot({'report.md': """\
# Phenotype Variant Ranker Report

**Date**: <TIMESTAMP> UTC
**Skill**: phenotype-variant-ranker
**Version**: 0.1.0
**Data**: HPO v2026-09-01 (hp.obo, genes_to_phenotype); phenomix_results v0.1.10 (Schilder et al. 2026) - bundled demo slices
**Input files**:
- `synthetic_proband_hpo.txt`: `521ccae2cfba4c42068bae4b679984ea3b8dd916a2eafc70957f605c4146722a`
- `synthetic_candidates.tsv`: `0008bb11a46e7d9e63729f5fac86430c75c74b52699943fc73dd1e22f983d7a4`

---

## Proband HPO terms

Information content (IC) = -ln(genes annotated to the term or below / 5,277 annotated genes). Rarer phenotypes weigh more.

| Term | Genes annotated | IC |
|---|---|---|
| HP:0000252 Microcephaly | 1,431 | 1.305 |
| HP:0001250 Seizure | 2,092 | 0.925 |
| HP:0001252 Hypotonia | 1,959 | 0.991 |
| HP:0001263 Global developmental delay | 2,063 | 0.939 |

## How specific is this phenotype?

793 of 5,277 annotated genes match all 4 terms. Phenotype alone cannot single out one gene among them; variant evidence is needed.

## Ranked candidates

Score = sum of IC over the proband's terms the gene is annotated to (or below). Annotations observed in zero patients are not counted.

| Rank | Gene | Variant | Consequence | Score | Terms matched | Best single disease |
|---|---|---|---|---|---|---|
| 1 | KCNT1 | SYN-0004 | missense_variant | 4.160 | 4 of 4 | OMIM:614959 (4 of 4) |
| 1 | STXBP1 | SYN-0002 | frameshift_variant | 4.160 | 4 of 4 | ORPHA:495818 (3 of 4) |
| 3 | ASPM | SYN-0006 | stop_gained | 3.169 | 3 of 4 | ORPHA:2512 (2 of 4) |
| 4 | PCDH19 | SYN-0003 | missense_variant | 2.855 | 3 of 4 | ORPHA:33069 (2 of 4) |
| 5 | TSC2 | SYN-0008 | splice_donor_variant | 0.925 | 1 of 4 | OMIM:607341 (1 of 4); tied with OMIM:613254, ORPHA:538, ORPHA:805 |

**Cannot separate the top candidates (KCNT1, STXBP1):** they share the highest score on phenotype evidence. The best single disease column shows which one disease explains the most terms.

### Evidence

Every line number refers to genes_to_phenotype.txt (all rows in tables/evidence.tsv).

- **KCNT1**: HP:0000252 (line 275577, ORPHA:293181; +1 more); HP:0001250 via HP:0007359 Focal-onset seizure (line 275517, OMIM:615005; +20 more); HP:0001252 via HP:0001290 Generalized hypotonia (line 275507, OMIM:614959; +3 more); HP:0001263 via HP:0012736 Profound global developmental delay (line 275564, OMIM:614959)
- **STXBP1**: HP:0000252 (line 154544, ORPHA:495818); HP:0001250 (line 154464, ORPHA:599373; +13 more); HP:0001252 (line 154466, OMIM:612164; +2 more); HP:0001263 (line 154471, ORPHA:599373; +1 more)
- **ASPM**: HP:0000252 (line 324403, OMIM:608716; +1 more); HP:0001250 (line 324373, OMIM:608716); HP:0001263 (line 324375, ORPHA:2512)
- **PCDH19**: HP:0001250 via HP:0025190 Bilateral tonic-clonic seizure with generalized onset (line 274364, OMIM:300088; +34 more); HP:0001252 via HP:0008947 Floppy infant (line 274382, ORPHA:33069); HP:0001263 (line 274373, ORPHA:714652; +1 more)
- **TSC2**: HP:0001250 (line 164668, ORPHA:805; +9 more)

## Cannot decide

| Gene | Variant | Reason |
|---|---|---|
| CFTR | SYN-0001 | Gene has HPO annotations, but none to these terms or below them. |
| FOXL2 | SYN-0007 | Gene's only links to these terms were observed in zero patients. (line 13987: HP:0000252 Microcephaly, 0/4) |
| OR4F5 | SYN-0005 | Gene has no rows in the HPO gene annotations. |

## Cell types behind each phenotype (q < 0.05, enriched)

From the published phenotype-cell type associations (Schilder et al. 2026). Only enriched cell types (positive estimate) are listed; significantly depleted ones are counted, not listed. Top five per term; all listed rows are in tables/celltypes_per_term.tsv.

- **HP:0000252 Microcephaly**: 12 enriched (1 significantly depleted, not listed). Adult_Neutrophil_(RPS_high) (HumanCellLandscape, q=4e-09), Excitatory_neurons (DescartesHuman, q=2e-07), Granule_neurons (DescartesHuman, q=1.2e-05), Amacrine_cells (DescartesHuman, q=2.3e-05), ENS_glia (DescartesHuman, q=5.8e-05)
- **HP:0001250 Seizure**: 23 enriched (4 significantly depleted, not listed). Excitatory_neurons (DescartesHuman, q=3.4e-23), Limbic_system_neurons (DescartesHuman, q=9.9e-18), SATB2_LRRC7_positive_cells (DescartesHuman, q=5.5e-15), Amacrine_cells (DescartesHuman, q=1.1e-13), SLC24A4_PEX5L_positive_cells (DescartesHuman, q=1.1e-08)
- **HP:0001252 Hypotonia**: 22 enriched (5 significantly depleted, not listed). Excitatory_neurons (DescartesHuman, q=6.7e-14), SATB2_LRRC7_positive_cells (DescartesHuman, q=1.3e-10), Granule_neurons (DescartesHuman, q=1.8e-08), Limbic_system_neurons (DescartesHuman, q=3.4e-07), Amacrine_cells (DescartesHuman, q=4.6e-07)
- **HP:0001263 Global developmental delay**: 22 enriched (4 significantly depleted, not listed). Excitatory_neurons (DescartesHuman, q=2.6e-13), Amacrine_cells (DescartesHuman, q=2.6e-11), SATB2_LRRC7_positive_cells (DescartesHuman, q=2.9e-11), Granule_neurons (DescartesHuman, q=7e-11), Limbic_system_neurons (DescartesHuman, q=1.4e-08)

## Method and limits

- Gene-term links follow the HPO hierarchy: an annotation to a more specific term counts for the broader proband term, never the reverse.
- The score weighs terms, not genes: genes matching the same terms tie. Cell types describe the phenotype and do not change the score.
- Variant evidence (ClinVar, population frequency, predicted effect) is not assessed here.

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'tables/cannot_decide.tsv': """\
gene	variant	consequence	reason_code	reason
CFTR	SYN-0001	missense_variant	no_matching_terms	Gene has HPO annotations, but none to these terms or below them.
FOXL2	SYN-0007	missense_variant	only_zero_frequency_annotations	Gene's only links to these terms were observed in zero patients.
OR4F5	SYN-0005	synonymous_variant	gene_not_in_annotations	Gene has no rows in the HPO gene annotations.
""", 'tables/celltypes_per_term.tsv': """\
hpo_id	status	atlas	cell_type	q	model_id
HP:0000252	significant	HumanCellLandscape	Adult_Neutrophil_(RPS_high)	3.985e-09	model209_36f861372738a3
HP:0000252	significant	DescartesHuman	Excitatory_neurons	1.978e-07	model209_2c36ba28c87679
HP:0000252	significant	DescartesHuman	Granule_neurons	1.208e-05	model209_2c36bab8aeae4
HP:0000252	significant	DescartesHuman	Amacrine_cells	2.267e-05	model209_2c36bad53104
HP:0000252	significant	DescartesHuman	ENS_glia	5.803e-05	model209_2c36ba78f1fd26
HP:0000252	significant	DescartesHuman	SATB2_LRRC7_positive_cells	7.615e-05	model209_2c36ba7e260cc2
HP:0000252	significant	HumanCellLandscape	HESC_Proliferating_T_cell	0.001913	model209_36f86156cdcc70
HP:0000252	significant	DescartesHuman	Unipolar_brush_cells	0.004113	model209_2c36ba7ff55dfe
HP:0000252	significant	DescartesHuman	Limbic_system_neurons	0.004181	model209_2c36ba7c714c65
HP:0000252	significant	HumanCellLandscape	Fetus_AT2_cell	0.02846	model209_36f861ec29ffd
HP:0000252	significant	HumanCellLandscape	Fetus_Erythroid_progenitor_cell_(RP_high)	0.0289	model209_36f86157bed52f
HP:0000252	significant	HumanCellLandscape	Fetus_Neutrophil_(RPS_high)	0.02997	model209_36f86177c65dde
HP:0001250	significant	DescartesHuman	Excitatory_neurons	3.354e-23	model939_2cedb84b8aee96
HP:0001250	significant	DescartesHuman	Limbic_system_neurons	9.888e-18	model939_2cedb848ae4428
HP:0001250	significant	DescartesHuman	SATB2_LRRC7_positive_cells	5.514e-15	model939_2cedb86dee9058
HP:0001250	significant	DescartesHuman	Amacrine_cells	1.059e-13	model939_2cedb84c6d1508
HP:0001250	significant	DescartesHuman	SLC24A4_PEX5L_positive_cells	1.132e-08	model939_2cedb82633e4a2
HP:0001250	significant	DescartesHuman	Inhibitory_neurons	1.752e-08	model939_2cedb819dc33e5
HP:0001250	significant	DescartesHuman	Granule_neurons	2.368e-08	model939_2cedb857a054d0
HP:0001250	significant	DescartesHuman	Purkinje_neurons	2.194e-07	model939_2cedb83cc5f9fd
HP:0001250	significant	DescartesHuman	Ganglion_cells	4.566e-07	model939_2cedb84b00c866
HP:0001250	significant	HumanCellLandscape	Adult_Oligodendrocyte	4.891e-07	model939_37aee164139135
HP:0001250	significant	DescartesHuman	SKOR2_NPSR1_positive_cells	7.283e-07	model939_2cedb8a68c463
HP:0001250	significant	HumanCellLandscape	Adult_Astrocyte	7.763e-06	model939_37aee1583a5369
HP:0001250	significant	DescartesHuman	Inhibitory_interneurons	1.811e-05	model939_2cedb837676a8a
HP:0001250	significant	DescartesHuman	Unipolar_brush_cells	0.0006172	model939_2cedb823798109
HP:0001250	significant	DescartesHuman	Astrocytes	0.001559	model939_2cedb874964aca
HP:0001250	significant	DescartesHuman	Visceral_neurons	0.003673	model939_2cedb879881b59
HP:0001250	significant	DescartesHuman	Oligodendrocytes	0.004882	model939_2cedb8126727f5
HP:0001250	significant	HumanCellLandscape	Adult_Fetal_fibroblast	0.006082	model939_37aee13c714d4b
HP:0001250	significant	DescartesHuman	ENS_neurons	0.007229	model939_2cedb82368a03f
HP:0001250	significant	DescartesHuman	ENS_glia	0.0106	model939_2cedb82a3fa9f7
HP:0001250	significant	DescartesHuman	Bipolar_cells	0.02523	model939_2cedb825fcd8d9
HP:0001250	significant	DescartesHuman	Schwann_cells	0.02911	model939_2cedb86f4638a
HP:0001250	significant	HumanCellLandscape	Fetus_AT2_cell	0.04577	model939_37aee15be37399
HP:0001252	significant	DescartesHuman	Excitatory_neurons	6.724e-14	model941_2cedf94b8aee96
HP:0001252	significant	DescartesHuman	SATB2_LRRC7_positive_cells	1.27e-10	model941_2cedf96dee9058
HP:0001252	significant	DescartesHuman	Granule_neurons	1.83e-08	model941_2cedf957a054d0
HP:0001252	significant	DescartesHuman	Limbic_system_neurons	3.431e-07	model941_2cedf948ae4428
HP:0001252	significant	DescartesHuman	Amacrine_cells	4.566e-07	model941_2cedf94c6d1508
HP:0001252	significant	DescartesHuman	SLC24A4_PEX5L_positive_cells	1.673e-06	model941_2cedf92633e4a2
HP:0001252	significant	DescartesHuman	Ganglion_cells	2.371e-05	model941_2cedf94b00c866
HP:0001252	significant	DescartesHuman	Inhibitory_neurons	0.0001165	model941_2cedf919dc33e5
HP:0001252	significant	DescartesHuman	Visceral_neurons	0.0002261	model941_2cedf979881b59
HP:0001252	significant	DescartesHuman	Unipolar_brush_cells	0.0003301	model941_2cedf923798109
HP:0001252	significant	DescartesHuman	Purkinje_neurons	0.0003821	model941_2cedf93cc5f9fd
HP:0001252	significant	DescartesHuman	SKOR2_NPSR1_positive_cells	0.0007333	model941_2cedf9a68c463
HP:0001252	significant	DescartesHuman	Oligodendrocytes	0.0009099	model941_2cedf9126727f5
HP:0001252	significant	HumanCellLandscape	HESC_Proliferating_T_cell	0.004183	model941_37af61124b668
HP:0001252	significant	DescartesHuman	ENS_neurons	0.005305	model941_2cedf92368a03f
HP:0001252	significant	DescartesHuman	Schwann_cells	0.008535	model941_2cedf96f4638a
HP:0001252	significant	DescartesHuman	PDE11A_FAM19A2_positive_cells	0.009807	model941_2cedf9713b0b67
HP:0001252	significant	HumanCellLandscape	Adult_Astrocyte	0.02038	model941_37af61583a5369
HP:0001252	significant	DescartesHuman	ENS_glia	0.02186	model941_2cedf92a3fa9f7
HP:0001252	significant	DescartesHuman	Chromaffin_cells	0.02496	model941_2cedf94ea6169e
HP:0001252	significant	DescartesHuman	Inhibitory_interneurons	0.03644	model941_2cedf937676a8a
HP:0001252	significant	DescartesHuman	Sympathoblasts	0.03927	model941_2cedf9349a3b89
HP:0001263	significant	DescartesHuman	Excitatory_neurons	2.623e-13	model949_2cf0384b8aee96
HP:0001263	significant	DescartesHuman	Amacrine_cells	2.623e-11	model949_2cf0384c6d1508
HP:0001263	significant	DescartesHuman	SATB2_LRRC7_positive_cells	2.946e-11	model949_2cf0386dee9058
HP:0001263	significant	DescartesHuman	Granule_neurons	6.991e-11	model949_2cf03857a054d0
HP:0001263	significant	DescartesHuman	Limbic_system_neurons	1.426e-08	model949_2cf03848ae4428
HP:0001263	significant	DescartesHuman	Ganglion_cells	9.983e-07	model949_2cf0384b00c866
HP:0001263	significant	DescartesHuman	Unipolar_brush_cells	9.872e-06	model949_2cf03823798109
HP:0001263	significant	DescartesHuman	Inhibitory_neurons	1.128e-05	model949_2cf03819dc33e5
HP:0001263	significant	DescartesHuman	SLC24A4_PEX5L_positive_cells	9.87e-05	model949_2cf0382633e4a2
HP:0001263	significant	DescartesHuman	Oligodendrocytes	0.0006516	model949_2cf038126727f5
HP:0001263	significant	DescartesHuman	Inhibitory_interneurons	0.0008451	model949_2cf03837676a8a
HP:0001263	significant	DescartesHuman	Purkinje_neurons	0.003364	model949_2cf0383cc5f9fd
HP:0001263	significant	DescartesHuman	SKOR2_NPSR1_positive_cells	0.005718	model949_2cf038a68c463
HP:0001263	significant	DescartesHuman	Astrocytes	0.02552	model949_2cf03874964aca
HP:0001263	significant	DescartesHuman	Chromaffin_cells	0.02999	model949_2cf0384ea6169e
HP:0001263	significant	HumanCellLandscape	Adult_Astrocyte	0.03146	model949_37b1a059d43e6f
HP:0001263	significant	HumanCellLandscape	Fetus_Fetal_acinar_cell	0.03481	model949_37b1a094ec8a6
HP:0001263	significant	DescartesHuman	ENS_glia	0.03732	model949_2cf0382a3fa9f7
HP:0001263	significant	HumanCellLandscape	Adult_Neutrophil_(RPS_high)	0.04015	model949_37b1a044a6687c
HP:0001263	significant	DescartesHuman	Retinal_progenitors_and_Muller_glia	0.04054	model949_2cf03823c66dd9
HP:0001263	significant	HumanCellLandscape	HESC_Fetal_epithelial_progenitor	0.04533	model949_37b1a0516a86ad
HP:0001263	significant	HumanCellLandscape	Adult_Fetal_fibroblast	0.04921	model949_37b1a07820af3f
""", 'tables/evidence.tsv': """\
gene	proband_term	relation	annotated_term	annotated_name	disease_id	frequency	source_line	status
KCNT1	HP:0000252	direct	HP:0000252	Microcephaly	ORPHA:293181	HP:0040282	275577	counted
KCNT1	HP:0000252	direct	HP:0000252	Microcephaly	OMIM:614959	4/8	275578	counted
KCNT1	HP:0001250	descendant	HP:0007359	Focal-onset seizure	OMIM:615005	-	275517	counted
KCNT1	HP:0001250	descendant	HP:0007334	Bilateral tonic-clonic seizure with focal onset	ORPHA:293181	HP:0040282	275518	counted
KCNT1	HP:0001250	descendant	HP:0002069	Bilateral tonic-clonic seizure	ORPHA:98784	HP:0040284	275534	counted
KCNT1	HP:0001250	descendant	HP:0002069	Bilateral tonic-clonic seizure	ORPHA:293181	HP:0040282	275535	counted
KCNT1	HP:0001250	descendant	HP:0002133	Status epilepticus	OMIM:615005	HP:0040283	275539	counted
KCNT1	HP:0001250	descendant	HP:0002133	Status epilepticus	OMIM:614959	-	275540	counted
KCNT1	HP:0001250	descendant	HP:0002266	Focal clonic seizure	OMIM:614959	1/5	275545	counted
KCNT1	HP:0001250	descendant	HP:0002384	Focal impaired awareness seizure	ORPHA:293181	HP:0040282	275549	counted
KCNT1	HP:0001250	descendant	HP:0010821	Focal emotional seizure with laughing	ORPHA:293181	HP:0040282	275554	counted
KCNT1	HP:0001250	descendant	HP:0010818	Generalized tonic seizure	OMIM:614959	3/8	275555	counted
KCNT1	HP:0001250	descendant	HP:0006813	Focal hemiclonic seizure	ORPHA:293181	HP:0040282	275559	counted
KCNT1	HP:0001250	descendant	HP:0031951	Nocturnal seizures	ORPHA:98784	HP:0040281	275560	counted
KCNT1	HP:0001250	descendant	HP:0032677	Generalized-onset motor seizure	OMIM:614959	1/1	275580	counted
KCNT1	HP:0001250	descendant	HP:0011097	Epileptic spasm	ORPHA:293181	HP:0040283	275582	counted
KCNT1	HP:0001250	descendant	HP:0032773	Focal autonomic seizure with palpitations/tachycardia/bradycardia/asystole	OMIM:614959	2/8	275584	counted
KCNT1	HP:0001250	descendant	HP:0032794	Myoclonic seizure	ORPHA:293181	HP:0040282	275585	counted
KCNT1	HP:0001250	descendant	HP:0011169	Generalized clonic seizure	OMIM:614959	1/8	275589	counted
KCNT1	HP:0001250	descendant	HP:0011174	Focal hyperkinetic seizure	ORPHA:98784	HP:0040283	275590	counted
KCNT1	HP:0001250	descendant	HP:0011167	Focal tonic seizure	OMIM:614959	3/5	275591	counted
KCNT1	HP:0001250	descendant	HP:0011154	Focal autonomic seizure	OMIM:614959	5/12	275592	counted
KCNT1	HP:0001250	descendant	HP:0011153	Focal motor seizure	OMIM:614959	4/4	275593	counted
KCNT1	HP:0001252	descendant	HP:0001290	Generalized hypotonia	OMIM:614959	4/8	275507	counted
KCNT1	HP:0001252	direct	HP:0001252	Hypotonia	ORPHA:293181	HP:0040282	275513	counted
KCNT1	HP:0001252	direct	HP:0001252	Hypotonia	OMIM:614959	12/12	275514	counted
KCNT1	HP:0001252	descendant	HP:0008936	Axial hypotonia	OMIM:614959	4/8	275531	counted
KCNT1	HP:0001263	descendant	HP:0012736	Profound global developmental delay	OMIM:614959	6/8	275564	counted
STXBP1	HP:0000252	direct	HP:0000252	Microcephaly	ORPHA:495818	HP:0040282	154544	counted
STXBP1	HP:0001250	direct	HP:0001250	Seizure	ORPHA:599373	HP:0040282	154464	counted
STXBP1	HP:0001250	direct	HP:0001250	Seizure	ORPHA:495818	HP:0040281	154465	counted
STXBP1	HP:0001250	descendant	HP:0007334	Bilateral tonic-clonic seizure with focal onset	ORPHA:599373	HP:0040284	154474	counted
STXBP1	HP:0001250	descendant	HP:0002069	Bilateral tonic-clonic seizure	OMIM:612164	2/5	154500	counted
STXBP1	HP:0001250	descendant	HP:0002123	Generalized myoclonic seizure	OMIM:612164	-	154503	counted
STXBP1	HP:0001250	descendant	HP:0002123	Generalized myoclonic seizure	ORPHA:599373	HP:0040283	154504	counted
STXBP1	HP:0001250	descendant	HP:0002133	Status epilepticus	OMIM:612164	-	154505	counted
STXBP1	HP:0001250	descendant	HP:0002384	Focal impaired awareness seizure	ORPHA:599373	HP:0040283	154517	counted
STXBP1	HP:0001250	descendant	HP:0010819	Atonic seizure	ORPHA:599373	HP:0040283	154523	counted
STXBP1	HP:0001250	descendant	HP:0010818	Generalized tonic seizure	OMIM:612164	-	154524	counted
STXBP1	HP:0001250	descendant	HP:0011097	Epileptic spasm	OMIM:612164	4/5	154547	counted
STXBP1	HP:0001250	descendant	HP:0011097	Epileptic spasm	ORPHA:599373	HP:0040283	154548	counted
STXBP1	HP:0001250	descendant	HP:0011153	Focal motor seizure	ORPHA:599373	HP:0040283	154555	counted
STXBP1	HP:0001250	descendant	HP:0012469	Infantile spasms	ORPHA:599373	HP:0040283	154558	counted
STXBP1	HP:0001252	direct	HP:0001252	Hypotonia	OMIM:612164	12/15	154466	counted
STXBP1	HP:0001252	direct	HP:0001252	Hypotonia	ORPHA:599373	HP:0040283	154467	counted
STXBP1	HP:0001252	descendant	HP:0008936	Axial hypotonia	ORPHA:495818	HP:0040281	154495	counted
STXBP1	HP:0001263	direct	HP:0001263	Global developmental delay	ORPHA:599373	HP:0040282	154471	counted
STXBP1	HP:0001263	descendant	HP:0011344	Severe global developmental delay	OMIM:612164	-	154531	counted
ASPM	HP:0000252	direct	HP:0000252	Microcephaly	OMIM:608716	28/28	324403	counted
ASPM	HP:0000252	direct	HP:0000252	Microcephaly	ORPHA:2512	HP:0040281	324404	counted
ASPM	HP:0001250	direct	HP:0001250	Seizure	OMIM:608716	1/21	324373	counted
ASPM	HP:0001263	direct	HP:0001263	Global developmental delay	ORPHA:2512	HP:0040281	324375	counted
PCDH19	HP:0001250	descendant	HP:0025190	Bilateral tonic-clonic seizure with generalized onset	OMIM:300088	2/3	274364	counted
PCDH19	HP:0001250	descendant	HP:0007270	Atypical absence seizure	ORPHA:714652	HP:0040283	274365	counted
PCDH19	HP:0001250	descendant	HP:0007270	Atypical absence seizure	ORPHA:33069	HP:0040282	274366	counted
PCDH19	HP:0001250	descendant	HP:0007359	Focal-onset seizure	ORPHA:714652	HP:0040283	274376	counted
PCDH19	HP:0001250	descendant	HP:0007359	Focal-onset seizure	OMIM:300088	-	274377	counted
PCDH19	HP:0001250	descendant	HP:0007359	Focal-onset seizure	ORPHA:33069	HP:0040281	274378	counted
PCDH19	HP:0001250	descendant	HP:0001327	Photosensitive myoclonic seizure	ORPHA:33069	HP:0040282	274379	counted
PCDH19	HP:0001250	descendant	HP:0002069	Bilateral tonic-clonic seizure	ORPHA:714652	HP:0040282	274385	counted
PCDH19	HP:0001250	descendant	HP:0002069	Bilateral tonic-clonic seizure	OMIM:300088	-	274386	counted
PCDH19	HP:0001250	descendant	HP:0002123	Generalized myoclonic seizure	OMIM:300088	-	274389	counted
PCDH19	HP:0001250	descendant	HP:0002123	Generalized myoclonic seizure	ORPHA:714652	HP:0040283	274390	counted
PCDH19	HP:0001250	descendant	HP:0002123	Generalized myoclonic seizure	ORPHA:33069	HP:0040282	274391	counted
PCDH19	HP:0001250	descendant	HP:0002121	Generalized non-motor (absence) seizure	OMIM:300088	-	274392	counted
PCDH19	HP:0001250	descendant	HP:0002121	Generalized non-motor (absence) seizure	ORPHA:714652	HP:0040283	274393	counted
PCDH19	HP:0001250	descendant	HP:0002133	Status epilepticus	OMIM:300088	-	274395	counted
PCDH19	HP:0001250	descendant	HP:0002133	Status epilepticus	ORPHA:714652	HP:0040282	274396	counted
PCDH19	HP:0001250	descendant	HP:0002384	Focal impaired awareness seizure	ORPHA:33069	HP:0040282	274405	counted
PCDH19	HP:0001250	descendant	HP:0002373	Febrile seizure (within the age range of 3 months to 6 years)	ORPHA:714652	HP:0040281	274409	counted
PCDH19	HP:0001250	descendant	HP:0002373	Febrile seizure (within the age range of 3 months to 6 years)	ORPHA:33069	HP:0040282	274410	counted
PCDH19	HP:0001250	descendant	HP:0002349	Focal aware seizure	ORPHA:33069	HP:0040282	274414	counted
PCDH19	HP:0001250	descendant	HP:0007207	Photosensitive tonic-clonic seizure	ORPHA:33069	HP:0040282	274416	counted
PCDH19	HP:0001250	descendant	HP:0010819	Atonic seizure	OMIM:300088	1/3	274417	counted
PCDH19	HP:0001250	descendant	HP:0010819	Atonic seizure	ORPHA:714652	HP:0040283	274418	counted
PCDH19	HP:0001250	descendant	HP:0010818	Generalized tonic seizure	ORPHA:33069	HP:0040284	274419	counted
PCDH19	HP:0001250	descendant	HP:0010818	Generalized tonic seizure	ORPHA:714652	HP:0040282	274420	counted
PCDH19	HP:0001250	descendant	HP:0006813	Focal hemiclonic seizure	OMIM:300088	2/3	274425	counted
PCDH19	HP:0001250	descendant	HP:0006813	Focal hemiclonic seizure	ORPHA:33069	HP:0040282	274426	counted
PCDH19	HP:0001250	descendant	HP:0012847	Epilepsia partialis continua	ORPHA:33069	HP:0040282	274444	counted
PCDH19	HP:0001250	descendant	HP:0032660	Convulsive status epilepticus	OMIM:300088	1/3	274447	counted
PCDH19	HP:0001250	descendant	HP:0032810	Focal sensory seizure with cephalic sensation	OMIM:300088	1/3	274448	counted
PCDH19	HP:0001250	descendant	HP:0031475	Status epilepticus without prominent motor symptoms	ORPHA:33069	HP:0040283	274449	counted
PCDH19	HP:0001250	descendant	HP:0011169	Generalized clonic seizure	ORPHA:714652	HP:0040282	274453	counted
PCDH19	HP:0001250	descendant	HP:0011169	Generalized clonic seizure	ORPHA:33069	HP:0040282	274454	counted
PCDH19	HP:0001250	descendant	HP:0011172	Complex febrile seizure	ORPHA:33069	HP:0040282	274455	counted
PCDH19	HP:0001250	descendant	HP:0011172	Complex febrile seizure	ORPHA:714652	HP:0040283	274456	counted
PCDH19	HP:0001252	descendant	HP:0008947	Floppy infant	ORPHA:33069	HP:0040283	274382	counted
PCDH19	HP:0001263	direct	HP:0001263	Global developmental delay	ORPHA:714652	HP:0040283	274373	counted
PCDH19	HP:0001263	direct	HP:0001263	Global developmental delay	OMIM:300088	HP:0040282	274374	counted
TSC2	HP:0001250	direct	HP:0001250	Seizure	ORPHA:805	HP:0040281	164668	counted
TSC2	HP:0001250	direct	HP:0001250	Seizure	ORPHA:538	HP:0040283	164669	counted
TSC2	HP:0001250	direct	HP:0001250	Seizure	OMIM:613254	129/130	164670	counted
TSC2	HP:0001250	descendant	HP:0007359	Focal-onset seizure	ORPHA:805	HP:0040282	164676	counted
TSC2	HP:0001250	descendant	HP:0002133	Status epilepticus	ORPHA:805	HP:0040282	164705	counted
TSC2	HP:0001250	descendant	HP:0002384	Focal impaired awareness seizure	OMIM:607341	-	164752	counted
TSC2	HP:0001250	descendant	HP:0011097	Epileptic spasm	OMIM:613254	-	164800	counted
TSC2	HP:0001250	descendant	HP:0011097	Epileptic spasm	ORPHA:805	HP:0040282	164801	counted
TSC2	HP:0001250	descendant	HP:0012469	Infantile spasms	OMIM:613254	43/76	164807	counted
TSC2	HP:0001250	descendant	HP:0012469	Infantile spasms	ORPHA:805	HP:0040282	164808	counted
FOXL2	HP:0000252	direct	HP:0000252	Microcephaly	OMIM:110100	0/4	13987	excluded_zero_frequency
""", 'tables/ranked_variants.tsv': """\
rank	gene	variant	consequence	score	matched_terms	scored_terms	best_disease	best_disease_terms	best_disease_tied_with	tied_with
1	KCNT1	SYN-0004	missense_variant	4.160342	HP:0000252,HP:0001250,HP:0001252,HP:0001263	HP:0000252,HP:0001250,HP:0001252,HP:0001263	OMIM:614959	HP:0000252,HP:0001250,HP:0001252,HP:0001263	-	STXBP1:SYN-0002
1	STXBP1	SYN-0002	frameshift_variant	4.160342	HP:0000252,HP:0001250,HP:0001252,HP:0001263	HP:0000252,HP:0001250,HP:0001252,HP:0001263	ORPHA:495818	HP:0000252,HP:0001250,HP:0001252	-	KCNT1:SYN-0004
3	ASPM	SYN-0006	stop_gained	3.169418	HP:0000252,HP:0001250,HP:0001263	HP:0000252,HP:0001250,HP:0001263	ORPHA:2512	HP:0000252,HP:0001263	-	-
4	PCDH19	SYN-0003	missense_variant	2.855357	HP:0001250,HP:0001252,HP:0001263	HP:0001250,HP:0001252,HP:0001263	ORPHA:33069	HP:0001250,HP:0001252	-	-
5	TSC2	SYN-0008	splice_donor_variant	0.925237	HP:0001250	HP:0001250	OMIM:607341	HP:0001250	OMIM:613254,ORPHA:538,ORPHA:805	-
"""})
