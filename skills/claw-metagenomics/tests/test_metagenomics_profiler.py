"""Tests for metagenomics_profiler.py."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from hypothesis import given, settings, strategies as st
from inline_snapshot import snapshot

SKILL_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL_DIR))

import metagenomics_profiler as mp  # noqa: E402

from clawbio.common import demo_runner  # noqa: E402
from clawbio.common.checksums import sha256_file  # noqa: E402

# ── Demo output snapshot ──────────────────────────────────────────────────────
# Fails when a code change alters any demo number. If the change is intended,
# run `uv run pytest skills/claw-metagenomics/tests --inline-snapshot=fix`; it
# rewrites the snapshot() values below, and the PR diff shows which numbers moved.


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("claw-metagenomics", tmp_path) == snapshot({'report.md': """\
# Metagenomics Profiling Report

**Date**: <TIMESTAMP> UTC
**Tool**: ClawBio Metagenomics Profiler v0.1.0
**Mode**: Demo (pre-computed Peru sewage data)

---

## Taxonomic Composition

![taxonomy](figures/taxonomy_barplot.png)

### Top Species

  - *Escherichia coli*
  - *Klebsiella pneumoniae*
  - *Pseudomonas aeruginosa*
  - *Acinetobacter baumannii*
  - *Enterococcus faecium*

## Antimicrobial Resistance Profile

![resistome](figures/resistome_heatmap.png)

Total ARG detections: **24**
- WHO-Critical priority: **7**
- WHO-High priority: **7**

### WHO-Critical ARG Summary

![who_critical](figures/who_critical_args.png)

## Functional Pathways (HUMAnN3)

Total pathways detected: **10**

Top pathway: PWY-7219: adenosine ribonucleotides de novo biosynthesis

---

## Methods

- **Taxonomic classification**: Kraken2 (confidence threshold 0.2) with Bracken species-level re-estimation (minimum 10 reads)
- **Resistome profiling**: RGI against the CARD database (Perfect + Strict criteria only)
- **Functional profiling**: HUMAnN3 with MetaCyc pathway stratification
- **WHO Priority mapping**: ARGs classified against the 2024 WHO Bacterial Priority Pathogens List
- **Figures**: 300 dpi, publication-quality

## Input Checksums

  - `demo_peru_sewage.fastq.gz`: demo data (no file)

## Disclaimer

> ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions. Antimicrobial resistance findings must be confirmed by culture-based susceptibility testing.

## Citations

- Wood, D.E., Lu, J. & Langmead, B. (2019). Improved metagenomic analysis with Kraken 2. *Genome Biology*, 20, 257.
- Lu, J. et al. (2017). Bracken: estimating species abundance in metagenomics data. *PeerJ Computer Science*, 3, e104.
- Alcock, B.P. et al. (2023). CARD 2023: expanded curation, support for machine learning, and resistome prediction at the Comprehensive Antibiotic Resistance Database. *Nucleic Acids Research*, 51(D1), D419-D430.
- Beghini, F. et al. (2021). Integrating taxonomic, functional, and strain-level profiling of diverse microbial communities with bioBakery 3. *eLife*, 10, e65088.
- Corpas, M. (2026). ClawBio. https://github.com/ClawBio/ClawBio
""", 'tables/pathway_abundance.tsv': """\
pathway	mean_abundance
PWY-7219: adenosine ribonucleotides de novo biosynthesis	0.0182
PWY-7221: guanosine ribonucleotides de novo biosynthesis	0.0165
PWY-6123: inosine-5'-phosphate biosynthesis I	0.0148
GLYCOLYSIS: glycolysis I (from glucose 6-phosphate)	0.0137
PWY-5100: pyruvate fermentation to acetate and lactate II	0.0121
TCA: TCA cycle I (prokaryotic)	0.0118
PWY-6163: chorismate biosynthesis from 3-dehydroquinate	0.0095
PWY-6122: 5-aminoimidazole ribonucleotide biosynthesis II	0.0089
PANTOSYN-PWY: pantothenate and coenzyme A biosynthesis I	0.0082
PWY-7234: inosine-5'-phosphate biosynthesis III	0.0076
""", 'tables/resistome_profile.tsv': """\
gene	drug_class	criteria	Lima	Cusco	Iquitos
NDM-1	carbapenem	Perfect	18	4	25
OXA-48	carbapenem	Strict	12	2	18
KPC-3	carbapenem	Strict	8	1	14
CTX-M-15	cephalosporin	Perfect	45	18	58
CTX-M-27	cephalosporin	Strict	22	8	31
mecA	methicillin	Strict	5	2	8
VanA	vancomycin	Perfect	3	1	5
VanB	vancomycin	Strict	1	0	3
QnrB	fluoroquinolone	Strict	15	6	22
QnrS	fluoroquinolone	Strict	9	3	14
TEM-1	penicillin	Perfect	52	31	67
SHV-12	cephalosporin	Strict	28	12	35
GyrA_S83L	fluoroquinolone	Strict	11	4	18
ParC_S80I	fluoroquinolone	Strict	7	2	12
aac(6')-Ib	aminoglycoside	Strict	19	8	27
aph(3'')-Ib	aminoglycoside	Strict	14	6	21
sul1	sulfonamide	Perfect	38	22	51
sul2	sulfonamide	Perfect	29	15	38
dfrA12	trimethoprim	Strict	16	9	23
tet(A)	tetracycline	Perfect	33	19	45
erm(B)	macrolide	Strict	12	7	18
mph(A)	macrolide	Strict	8	3	12
catA1	phenicol	Perfect	6	2	9
floR	phenicol	Strict	4	1	7
""", 'tables/taxonomy_species.tsv': """\
species	Lima	Cusco	Iquitos
Escherichia coli	12.3	8.1	15.6
Klebsiella pneumoniae	8.7	5.2	11.3
Pseudomonas aeruginosa	5.1	3.8	7.2
Acinetobacter baumannii	3.9	2.1	5.8
Enterococcus faecium	2.8	1.5	3.9
Bacteroides fragilis	4.5	6.2	3.1
Salmonella enterica	1.9	0.8	3.2
Staphylococcus aureus	1.2	0.5	2.1
Clostridioides difficile	0.8	1.2	0.5
Campylobacter jejuni	0.6	0.9	1.4
Prevotella copri	3.2	5.8	2.1
Faecalibacterium prausnitzii	5.1	7.3	3.8
Bifidobacterium longum	2.1	3.4	1.5
Lactobacillus rhamnosus	1.0	2.1	0.8
Helicobacter pylori	0.4	0.7	1.1
Vibrio cholerae	0.3	0.1	1.8
Shigella flexneri	1.1	0.4	2.3
Proteus mirabilis	0.9	1.3	1.1
Serratia marcescens	0.7	0.6	1.2
Citrobacter freundii	0.5	0.8	0.9
""", 'tables/who_priority_args.tsv': """\
gene	drug_class	who_priority
NDM-1	carbapenem	Critical
OXA-48	carbapenem	Critical
KPC-3	carbapenem	Critical
CTX-M-15	cephalosporin	Critical
CTX-M-27	cephalosporin	Critical
mecA	methicillin	High
VanA	vancomycin	High
VanB	vancomycin	High
QnrB	fluoroquinolone	High
QnrS	fluoroquinolone	High
TEM-1	penicillin	Critical
SHV-12	cephalosporin	Critical
GyrA_S83L	fluoroquinolone	High
ParC_S80I	fluoroquinolone	High
aac(6')-Ib	aminoglycoside	Not classified
aph(3'')-Ib	aminoglycoside	Not classified
sul1	sulfonamide	Not classified
sul2	sulfonamide	Not classified
dfrA12	trimethoprim	Not classified
tet(A)	tetracycline	Not classified
erm(B)	macrolide	Not classified
mph(A)	macrolide	Not classified
catA1	phenicol	Not classified
floR	phenicol	Not classified
"""})


def test_who_priority_pathogens_match_2024_list():
    """The tiers hold the 2024 WHO Bacterial Priority Pathogens List the report cites."""
    pathogens = {tier: info["pathogens"] for tier, info in mp.WHO_PRIORITY_ARGS.items()}
    assert pathogens == {
        "Critical": [
            "Acinetobacter baumannii",
            "Enterobacterales",
            "Mycobacterium tuberculosis",
        ],
        "High": [
            "Salmonella Typhi",
            "Shigella",
            "Enterococcus faecium",
            "Pseudomonas aeruginosa",
            "Non-typhoidal Salmonella",
            "Neisseria gonorrhoeae",
            "Staphylococcus aureus",
        ],
        "Medium": [
            "Group A streptococci",
            "Streptococcus pneumoniae",
            "Haemophilus influenzae",
            "Group B streptococci",
        ],
    }


# ── Bracken taxonomy parsing & abundance maths ────────────────────────────────


def test_parse_bracken_output_known_answer(tmp_path: Path) -> None:
    """Known-answer test using the 7-column Bracken species TSV schema (Lu et al. 2017, PeerJ CS 3:e104)."""
    tsv = tmp_path / "bracken_s.tsv"
    tsv.write_text(
        "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
        "Klebsiella pneumoniae\t573\tS\t140\t10\t150\t0.15\n"
        "Escherichia coli\t562\tS\t600\t50\t650\t0.65\n"
        "Pseudomonas aeruginosa\t287\tS\t190\t10\t200\t0.20\n",
        encoding="utf-8",
    )

    df = mp.parse_bracken_output(tsv)

    assert df["name"].tolist() == [
        "Escherichia coli",
        "Pseudomonas aeruginosa",
        "Klebsiella pneumoniae",
    ]
    assert df["relative_abundance"].tolist() == pytest.approx([65.0, 20.0, 15.0])


def test_parse_bracken_output_new_est_reads_fallback_and_zero_total(tmp_path: Path) -> None:
    """Falls back to new_est_reads when fraction_total_reads is absent and handles zero reads safely."""
    counts_tsv = tmp_path / "counts.tsv"
    counts_tsv.write_text(
        "name\tnew_est_reads\n"
        "Species B\t100\n"
        "Species A\t300\n",
        encoding="utf-8",
    )
    df = mp.parse_bracken_output(counts_tsv)
    assert df["name"].tolist() == ["Species A", "Species B"]
    assert df["relative_abundance"].tolist() == pytest.approx([75.0, 25.0])

    zero_tsv = tmp_path / "zero.tsv"
    zero_tsv.write_text(
        "name\tnew_est_reads\n"
        "Species A\t0\n"
        "Species B\t0\n",
        encoding="utf-8",
    )
    zero_df = mp.parse_bracken_output(zero_tsv)
    assert zero_df["relative_abundance"].tolist() == [0, 0]

    empty_tsv = tmp_path / "empty.tsv"
    empty_tsv.write_text("name\tnew_est_reads\n", encoding="utf-8")
    empty_df = mp.parse_bracken_output(empty_tsv)
    assert empty_df.empty
    assert "relative_abundance" in empty_df.columns

    nan_tsv = tmp_path / "nan.tsv"
    nan_tsv.write_text("name\tnew_est_reads\nSpecies A\tNaN\n", encoding="utf-8")
    nan_df = mp.parse_bracken_output(nan_tsv)
    assert nan_df["relative_abundance"].tolist() == [0]


@settings(deadline=None)
@given(counts=st.lists(st.integers(min_value=0, max_value=10_000_000), min_size=1, max_size=20))
def test_parse_bracken_new_est_reads_abundance_properties(tmp_path_factory, counts: list[int]) -> None:
    """Relative abundances from read counts are bounded, sorted, conserved, and row-order invariant."""
    work = tmp_path_factory.mktemp("bracken_reads")
    rows = [(f"Species_{i}", c) for i, c in enumerate(counts)]

    forward_tsv = work / "forward.tsv"
    forward_tsv.write_text(
        "name\tnew_est_reads\n" + "".join(f"{name}\t{c}\n" for name, c in rows),
        encoding="utf-8",
    )
    reversed_tsv = work / "reversed.tsv"
    reversed_tsv.write_text(
        "name\tnew_est_reads\n" + "".join(f"{name}\t{c}\n" for name, c in reversed(rows)),
        encoding="utf-8",
    )

    df = mp.parse_bracken_output(forward_tsv)
    df_rev = mp.parse_bracken_output(reversed_tsv)

    abundances = df["relative_abundance"].tolist()
    assert all(0.0 <= val <= 100.0 for val in abundances)
    assert df["relative_abundance"].is_monotonic_decreasing

    if sum(counts) > 0:
        assert sum(abundances) == pytest.approx(100.0, rel=1e-9)
    else:
        assert all(val == 0 for val in abundances)

    expected_map = dict(zip(df["name"], df["relative_abundance"]))
    reversed_map = dict(zip(df_rev["name"], df_rev["relative_abundance"]))
    assert set(expected_map) == set(reversed_map)
    for sp in expected_map:
        assert expected_map[sp] == pytest.approx(reversed_map[sp])


@settings(deadline=None)
@given(
    fractions=st.lists(
        st.floats(min_value=0.0, max_value=1.0, allow_nan=False, allow_infinity=False),
        min_size=1,
        max_size=20,
    )
)
def test_parse_bracken_fraction_total_reads_scales_and_sorts(tmp_path_factory, fractions: list[float]) -> None:
    """fraction_total_reads scales by 100 and outputs are sorted descending."""
    tsv = tmp_path_factory.mktemp("bracken_frac") / "frac.tsv"
    tsv.write_text(
        "name\tfraction_total_reads\n"
        + "".join(f"Species_{i}\t{f}\n" for i, f in enumerate(fractions)),
        encoding="utf-8",
    )
    df = mp.parse_bracken_output(tsv)
    assert df["fraction_total_reads"].is_monotonic_decreasing
    assert df["relative_abundance"].tolist() == pytest.approx(
        [f * 100.0 for f in df["fraction_total_reads"]]
    )


# ── RGI resistome parsing & WHO priority classification ───────────────────────


def test_parse_rgi_output_filters_loose_and_handles_missing_vs_empty(tmp_path: Path) -> None:
    """Keeps only Perfect/Strict hits; distinguishes missing file (FAILED) from 0-hit file."""
    missing = mp.parse_rgi_output(tmp_path / "nonexistent.txt")
    assert missing.empty
    assert "_analysis_status" in missing.columns
    assert missing.attrs["_analysis_status"] == "FAILED"

    zero_hits = tmp_path / "empty_hits.txt"
    zero_hits.write_text("Best_Hit_ARO\tCut_Off\tDrug Class\n", encoding="utf-8")
    empty_df = mp.parse_rgi_output(zero_hits)
    assert empty_df.empty
    assert empty_df.attrs.get("_analysis_status") != "FAILED"

    rgi_tsv = tmp_path / "rgi.txt"
    rgi_tsv.write_text(
        "Best_Hit_ARO\tCut_Off\tDrug Class\tRPKM\n"
        "NDM-1\tPerfect\tcarbapenem\t12.5\n"
        "mecA\tStrict\tmethicillin\t8.0\n"
        "adeF\tLoose\tfluoroquinolone\t42.0\n",
        encoding="utf-8",
    )
    parsed = mp.parse_rgi_output(rgi_tsv)
    assert parsed["Best_Hit_ARO"].tolist() == ["NDM-1", "mecA"]

    no_cutoff = tmp_path / "gene_mapping.txt"
    no_cutoff.write_text("Best_Hit_ARO\tDrug Class\nsul1\tsulfonamide\n", encoding="utf-8")
    assert len(mp.parse_rgi_output(no_cutoff)) == 1


def test_classify_who_priority_known_answers_and_column_schemas() -> None:
    """Known-answer test against WHO BPPL 2024 tiers mapped in WHO_PRIORITY_ARGS."""
    assert mp.classify_who_priority(pd.DataFrame()).empty

    rgi_df = pd.DataFrame({
        "Best_Hit_ARO": ["blaNDM-1", "vanA", "unknown_gene", "blaZ", "tet(A)"],
        "Drug Class": ["carbapenem antibiotic", "glycopeptide", "carbapenem", "penicillin", "tetracycline"],
    })
    assert mp.classify_who_priority(rgi_df).to_dict("records") == [
        {"gene": "blaNDM-1", "drug_class": "carbapenem antibiotic", "who_priority": "Critical"},
        {"gene": "vanA", "drug_class": "glycopeptide", "who_priority": "High"},
        {"gene": "unknown_gene", "drug_class": "carbapenem", "who_priority": "Critical"},
        {"gene": "blaZ", "drug_class": "penicillin", "who_priority": "Medium"},
        {"gene": "tet(A)", "drug_class": "tetracycline", "who_priority": "Not classified"},
    ]

    demo_schema_df = pd.DataFrame({
        "gene": ["mecA", "aadA1"],
        "drug_class": ["aminoglycoside", "vancomycin"],
    })
    assert mp.classify_who_priority(demo_schema_df).to_dict("records") == [
        {"gene": "mecA", "drug_class": "aminoglycoside", "who_priority": "High"},
        {"gene": "aadA1", "drug_class": "vancomycin", "who_priority": "High"},
    ]


@settings(deadline=None)
@given(
    entries=st.lists(
        st.tuples(
            st.sampled_from(["NDM-1", "ctx-m-15", "VanA", "mEcA", "pbp1a", "tet(A)", "sul1"]),
            st.sampled_from(["carbapenem", "vancomycin", "penicillin", "tetracycline", "other"]),
        ),
        min_size=0,
        max_size=15,
    )
)
def test_classify_who_priority_case_and_order_invariant(entries: list[tuple[str, str]]) -> None:
    """WHO priority tiers are always valid, case-insensitive, and invariant to row permutation."""
    df_orig = pd.DataFrame(entries, columns=["gene", "drug_class"])
    df_upper = pd.DataFrame([(g.upper(), d.upper()) for g, d in entries], columns=["gene", "drug_class"])
    df_rev = pd.DataFrame(list(reversed(entries)), columns=["gene", "drug_class"])

    res_orig = mp.classify_who_priority(df_orig)
    res_upper = mp.classify_who_priority(df_upper)
    res_rev = mp.classify_who_priority(df_rev)

    valid_tiers = {"Critical", "High", "Medium", "Not classified"}
    assert set(res_orig["who_priority"]) <= valid_tiers
    assert res_orig["who_priority"].tolist() == res_upper["who_priority"].tolist()
    assert list(reversed(res_orig["who_priority"].tolist())) == res_rev["who_priority"].tolist()


# ── Pathway reporting & mocked pipeline integration ───────────────────────────


def test_generate_report_pathway_and_failure_states(tmp_path: Path) -> None:
    """Covers HUMAnN3 pathway summary (# Pathway / pathway) and RGI/HUMAnN failure states."""
    tax_df = pd.DataFrame({"name": ["Escherichia coli"], "relative_abundance": [88.5]})
    res_df = pd.DataFrame({"Best_Hit_ARO": ["NDM-1"], "Drug Class": ["carbapenem"]})
    who_df = mp.classify_who_priority(res_df)
    pw_df = pd.DataFrame({"# Pathway": ["PWY-7219: adenosine biosynthesis"], "Abundance": [0.025]})

    secret_input = tmp_path / "private_patient_dir" / "sample_R1.fastq.gz"
    secret_input.parent.mkdir()
    secret_input.write_bytes(b"@r1\nACGT\n+\nIIII\n")

    out_ok = tmp_path / "out_ok"
    out_ok.mkdir()
    report_ok = mp.generate_report(
        output_dir=out_ok,
        taxonomy_df=tax_df,
        resistome_df=res_df,
        who_df=who_df,
        pathways_df=pw_df,
        figures={},
        input_files=[secret_input],
        is_demo=False,
    )
    text_ok = report_ok.read_text(encoding="utf-8")
    assert "Escherichia coli* (88.5%)" in text_ok
    assert "Total pathways detected: **1**" in text_ok
    assert "Top pathway: PWY-7219: adenosine biosynthesis" in text_ok
    assert "private_patient_dir" not in text_ok
    assert "sample_R1.fastq.gz" in text_ok

    out_fail = tmp_path / "out_fail"
    out_fail.mkdir()
    report_fail = mp.generate_report(
        output_dir=out_fail,
        taxonomy_df=pd.DataFrame(),
        resistome_df=pd.DataFrame(),
        who_df=pd.DataFrame(columns=["gene", "drug_class", "who_priority"]),
        pathways_df=None,
        figures={},
        input_files=[secret_input],
        is_demo=False,
        rgi_failed=True,
        humann_failed=True,
    )
    text_fail = report_fail.read_text(encoding="utf-8")
    assert "ANALYSIS FAILED" in text_fail
    assert "FUNCTIONAL PROFILING FAILED" in text_fail

    out_skipped = tmp_path / "out_skipped"
    out_skipped.mkdir()
    report_skipped = mp.generate_report(
        output_dir=out_skipped,
        taxonomy_df=tax_df,
        resistome_df=res_df,
        who_df=who_df,
        pathways_df=None,
        figures={},
        input_files=[secret_input],
        is_demo=False,
        humann_skipped=True,
    )
    text_skipped = report_skipped.read_text(encoding="utf-8")
    assert "Functional profiling was skipped" in text_skipped
    assert "FUNCTIONAL PROFILING FAILED" not in text_skipped


@pytest.mark.slow
def test_run_pipeline_with_mocked_tools(tmp_path: Path, monkeypatch) -> None:
    """Runs run_pipeline end-to-end with mocked external binaries and checks outputs + inputs.json."""
    r1 = tmp_path / "sample_R1.fq.gz"
    r2 = tmp_path / "sample_R2.fq.gz"
    r1.write_bytes(b"fake-r1")
    r2.write_bytes(b"fake-r2")
    k2_db = tmp_path / "kraken2_db"
    k2_db.mkdir()
    humann_db = tmp_path / "humann_db"
    humann_db.mkdir()
    out_dir = tmp_path / "pipeline_out"

    monkeypatch.setattr(mp, "check_tool", lambda _name: True)

    def fake_run_command(cmd, description, cwd=None, env=None, critical=True):
        tool = cmd[0]
        if tool == "kraken2":
            Path(cmd[cmd.index("--report") + 1]).write_text("100.0\t10\t0\tR\t1\troot\n", encoding="utf-8")
        elif tool == "bracken":
            Path(cmd[cmd.index("-o") + 1]).write_text(
                "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
                "Escherichia coli\t562\tS\t80\t20\t100\t0.80\n"
                "Klebsiella pneumoniae\t573\tS\t20\t5\t25\t0.20\n",
                encoding="utf-8",
            )
        elif tool == "rgi":
            prefix = cmd[cmd.index("--output_file") + 1]
            Path(f"{prefix}.allele_mapping_data.txt").write_text(
                "Best_Hit_ARO\tCut_Off\tDrug Class\tRPKM\n"
                "NDM-1\tPerfect\tcarbapenem\t15.0\n"
                "adeF\tLoose\tfluoroquinolone\t50.0\n",
                encoding="utf-8",
            )
        elif tool == "humann":
            humann_out = Path(cmd[cmd.index("--output") + 1])
            (humann_out / "sample_pathabundance.tsv").write_text(
                "# Pathway\tsample_Abundance-RPKs\n"
                "PWY-7219: adenosine ribonucleotides de novo biosynthesis\t0.042\n",
                encoding="utf-8",
            )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(mp, "run_command", fake_run_command)

    args = argparse.Namespace(
        r1=str(r1),
        r2=str(r2),
        input=None,
        output=str(out_dir),
        skip_functional=False,
        kraken2_db=str(k2_db),
        humann_db=str(humann_db),
        read_length=150,
    )
    mp.run_pipeline(args)

    tax_table = pd.read_csv(out_dir / "tables" / "taxonomy_species.tsv", sep="\t")
    res_table = pd.read_csv(out_dir / "tables" / "resistome_profile.tsv", sep="\t")
    who_table = pd.read_csv(out_dir / "tables" / "who_priority_args.tsv", sep="\t")
    pw_table = pd.read_csv(out_dir / "tables" / "pathway_abundance.tsv", sep="\t")

    assert tax_table["name"].tolist() == ["Escherichia coli", "Klebsiella pneumoniae"]
    assert res_table["Best_Hit_ARO"].tolist() == ["NDM-1"]
    assert who_table["who_priority"].tolist() == ["Critical"]
    assert pw_table["# Pathway"].tolist() == ["PWY-7219: adenosine ribonucleotides de novo biosynthesis"]
    report_text = (out_dir / "report.md").read_text(encoding="utf-8")
    assert mp.SAFETY_DISCLAIMER in report_text
    assert "Escherichia coli" in report_text
    assert "Total pathways detected: **1**" in report_text
    assert "Top pathway: PWY-7219: adenosine ribonucleotides de novo biosynthesis" in report_text
    assert (out_dir / "figures" / "taxonomy_barplot.png").is_file()
    assert (out_dir / "figures" / "resistome_heatmap.png").is_file()
    assert (out_dir / "figures" / "who_critical_args.png").is_file()
    inputs_meta = json.loads((out_dir / "reproducibility" / "inputs.json").read_text(encoding="utf-8"))
    assert inputs_meta == {
        "r1": {"file": r1.name, "sha256": sha256_file(r1)},
        "r2": {"file": r2.name, "sha256": sha256_file(r2)},
    }
    checksum_lines = (out_dir / "reproducibility" / "checksums.sha256").read_text(encoding="utf-8").splitlines()
    checksums = {label: digest for digest, label in (line.split("  ", 1) for line in checksum_lines)}
    assert checksums["report.md"] == sha256_file(out_dir / "report.md")
