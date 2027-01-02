"""Tests for bio-orchestrator — skill routing hub."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from orchestrator import (
    EXTENSION_MAP,
    KEYWORD_MAP,
    SKILLS_DIR,
    detect_skill_from_file,
    detect_skill_from_tabular_header,
    detect_skill_from_query,
    detect_skill_with_hint_from_query,
    detect_multiple_skills,
    list_available_skills,
    generate_report_header,
    append_audit_log,
)


# ---------------------------------------------------------------------------
# detect_skill_from_file — extension-based routing
# ---------------------------------------------------------------------------

class TestDetectSkillFromFile:
    def test_vcf(self, tmp_path):
        f = tmp_path / "input.vcf"
        f.write_text("##fileformat=VCFv4.2\n")
        assert detect_skill_from_file(f) == "equity-scorer"

    def test_vcf_gz(self, tmp_path):
        f = tmp_path / "input.vcf.gz"
        f.write_bytes(b"")
        assert detect_skill_from_file(f) == "equity-scorer"

    def test_h5ad(self, tmp_path):
        f = tmp_path / "data.h5ad"
        f.write_bytes(b"")
        assert detect_skill_from_file(f) == "scrna-orchestrator"

    def test_fastq(self, tmp_path):
        f = tmp_path / "reads.fastq"
        f.write_text("@read1\nACGT\n+\nIIII\n")
        assert detect_skill_from_file(f) == "seq-wrangler"

    def test_pdb(self, tmp_path):
        f = tmp_path / "structure.pdb"
        f.write_text("ATOM\n")
        assert detect_skill_from_file(f) == "struct-predictor"

    def test_pkl(self, tmp_path):
        f = tmp_path / "data.pkl"
        f.write_bytes(b"")
        assert detect_skill_from_file(f) == "methylation-clock"

    def test_png(self, tmp_path):
        f = tmp_path / "chart.png"
        f.write_bytes(b"")
        assert detect_skill_from_file(f) == "data-extractor"

    def test_unknown_extension(self, tmp_path):
        f = tmp_path / "data.xyz"
        f.write_text("something")
        assert detect_skill_from_file(f) is None

    def test_directory_returns_none(self, tmp_path):
        d = tmp_path / "somedir"
        d.mkdir()
        assert detect_skill_from_file(d) is None


# ---------------------------------------------------------------------------
# detect_skill_from_tabular_header
# ---------------------------------------------------------------------------

class TestDetectSkillFromTabularHeader:
    def test_de_results_csv(self, tmp_path):
        f = tmp_path / "results.csv"
        f.write_text("gene,log2FoldChange,padj\nTP53,-1.5,0.001\n")
        assert detect_skill_from_tabular_header(f) == "diff-visualizer"

    def test_equity_csv(self, tmp_path):
        f = tmp_path / "pops.csv"
        f.write_text("sample,population,region\nS1,EUR,Europe\n")
        assert detect_skill_from_tabular_header(f) == "equity-scorer"

    def test_rnaseq_metadata(self, tmp_path):
        f = tmp_path / "meta.csv"
        f.write_text("sample_id,condition,batch\nS1,treated,1\n")
        assert detect_skill_from_tabular_header(f) == "rnaseq-de"

    def test_count_matrix(self, tmp_path):
        f = tmp_path / "counts.csv"
        f.write_text("gene,S1,S2,S3,S4\nTP53,100,200,150,300\n")
        assert detect_skill_from_tabular_header(f) == "rnaseq-de"

    def test_empty_file(self, tmp_path):
        f = tmp_path / "empty.csv"
        f.write_text("")
        assert detect_skill_from_tabular_header(f) is None

    def test_methylation_csv(self, tmp_path):
        f = tmp_path / "methyl.csv"
        cg_cols = ",".join([f"cg{i:08d}" for i in range(15)])
        f.write_text(f"sample_id,sex,{cg_cols}\nS1,female,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.1,0.2,0.3,0.4,0.5,0.6\n")
        assert detect_skill_from_tabular_header(f) == "methylation-clock"


# ---------------------------------------------------------------------------
# detect_skill_from_query — keyword-based routing
# ---------------------------------------------------------------------------

class TestDetectSkillFromQuery:
    @pytest.mark.parametrize("query,expected", [
        ("What is the equity score?", "equity-scorer"),
        ("Run polygenic risk score", "gwas-prs"),
        ("Look up rs12345", "gwas-lookup"),
        ("Run scanvi on my h5ad", "scrna-embedding"),
        ("Show me differential expression", "rnaseq-de"),
        ("Predict protein structure", "struct-predictor"),
        ("Search pubmed for papers", "lit-synthesizer"),
        ("methylation clock analysis", "methylation-clock"),
        ("clinpgx gene drug lookup", "clinpgx"),
    ])
    def test_keyword_hits(self, query, expected):
        assert detect_skill_from_query(query) == expected

    def test_no_match(self):
        assert detect_skill_from_query("hello world") is None

    def test_vcf_prs_routes_to_just_prs_mcp(self):
        assert (
            detect_skill_from_query("Compute a polygenic risk score from my WGS VCF")
            == "just-prs-mcp"
        )

    def test_absolute_risk_from_vcf_routes_to_just_prs_mcp(self):
        assert (
            detect_skill_from_query("Estimate absolute risk for diabetes from this VCF")
            == "just-prs-mcp"
        )

    def test_dtc_prs_remains_gwas_prs(self):
        assert (
            detect_skill_from_query("Compute a PRS from my 23andMe genotype file")
            == "gwas-prs"
        )


# ---------------------------------------------------------------------------
# detect_skill_with_hint_from_query — chain-aware scRNA routing
# ---------------------------------------------------------------------------

class TestDetectSkillWithHint:
    def test_latent_artifact_plus_downstream(self):
        skill, hint = detect_skill_with_hint_from_query(
            "Run clustering on integrated.h5ad after scvi markers"
        )
        assert skill == "scrna-orchestrator"
        assert "downstream" in hint.lower() or "latent" in hint.lower()

    def test_embedding_plus_downstream(self):
        skill, hint = detect_skill_with_hint_from_query(
            "Run scvi batch correction and then cluster annotation"
        )
        assert skill == "scrna-embedding"
        assert "two-step" in hint.lower() or "scrna-embedding" in hint.lower()

    def test_embedding_without_downstream_prefers_scrna_embedding(self):
        skill, hint = detect_skill_with_hint_from_query(
            "Build a latent embedding for this single-cell dataset"
        )
        assert skill == "scrna-embedding"
        assert "embedding-focused" in hint.lower()
        assert "latent space" in hint.lower()

    def test_embedding_with_latent_artifact_prefers_scrna_embedding(self):
        skill, hint = detect_skill_with_hint_from_query(
            "Run embedding on my integrated.h5ad file"
        )
        assert skill == "scrna-embedding"
        assert "embedding-focused" in hint.lower()
        assert "latent artifact" in hint.lower()

    def test_generic_single_cell_query_still_prefers_orchestrator(self):
        skill, hint = detect_skill_with_hint_from_query("single-cell dataset")
        assert skill == "scrna-orchestrator"
        assert hint == ""

    def test_downstream_only_query_still_prefers_orchestrator(self):
        skill, hint = detect_skill_with_hint_from_query("Cluster my single-cell data")
        assert skill == "scrna-orchestrator"
        assert hint == ""


# ---------------------------------------------------------------------------
# detect_multiple_skills
# ---------------------------------------------------------------------------

class TestDetectMultipleSkills:
    def test_single_match(self):
        skills = detect_multiple_skills("run polygenic risk score")
        assert "gwas-prs" in skills

    def test_multiple_matches(self):
        skills = detect_multiple_skills("run equity score and differential expression deseq2")
        assert "equity-scorer" in skills
        assert "rnaseq-de" in skills

    def test_no_matches(self):
        skills = detect_multiple_skills("hello world")
        assert skills == []


# ---------------------------------------------------------------------------
# list_available_skills
# ---------------------------------------------------------------------------

class TestListAvailableSkills:
    def test_returns_non_empty(self):
        skills = list_available_skills()
        assert len(skills) > 0

    def test_all_have_skill_md(self):
        for skill in list_available_skills():
            assert (SKILLS_DIR / skill / "SKILL.md").exists()


# ---------------------------------------------------------------------------
# Multi-skill dispatch
# ---------------------------------------------------------------------------

def test_dispatch_preserves_supplied_names(monkeypatch, tmp_path):
    from clawbio import cli
    from orchestrator import route_to_clawbio

    calls = []

    def capture(skill_name, output_dir, **kwargs):
        calls.append((skill_name, Path(output_dir).name))
        return {"success": True, "exit_code": 0, "output_dir": output_dir, "files": []}

    monkeypatch.setattr(cli, "run_skill", capture)
    results = route_to_clawbio(
        ["just-prs-mcp", "nfcore-sarek-wrapper", "bioconductor-bridge"], output_dir=str(tmp_path)
    )
    assert calls == [
        ("just-prs-mcp", "just-prs-mcp"),
        ("nfcore-sarek-wrapper", "nfcore-sarek-wrapper"),
        ("bioconductor-bridge", "bioconductor-bridge"),
    ]
    assert list(results) == [output for _, output in calls]


# ---------------------------------------------------------------------------
# generate_report_header
# ---------------------------------------------------------------------------

class TestGenerateReportHeader:
    def test_contains_title(self, tmp_path):
        f = tmp_path / "input.txt"
        f.write_text("data")
        header = generate_report_header("Test Analysis", ["pharmgx"], [f])
        assert "Test Analysis" in header
        assert "pharmgx" in header

    def test_contains_checksums(self, tmp_path):
        f = tmp_path / "input.txt"
        f.write_text("data")
        header = generate_report_header("T", ["s"], [f])
        assert "input.txt" in header


# ---------------------------------------------------------------------------
# append_audit_log
# ---------------------------------------------------------------------------

class TestAppendAuditLog:
    def test_creates_log(self, tmp_path):
        append_audit_log(tmp_path, "Routed to pharmgx", "input=test.txt")
        log = tmp_path / "analysis_log.md"
        assert log.exists()
        text = log.read_text()
        assert "Routed to pharmgx" in text

    def test_appends_entries(self, tmp_path):
        append_audit_log(tmp_path, "action1")
        append_audit_log(tmp_path, "action2")
        text = (tmp_path / "analysis_log.md").read_text()
        assert "action1" in text
        assert "action2" in text


# ── Stub detection and keyword disambiguation ─────────────────────────────────

class TestStubDetection:
    def test_stub_skill_detected(self):
        """Stub skills (SKILL.md only, no .py) should be flagged."""
        from orchestrator import skill_has_executable
        # repro-enforcer is a SKILL.md-only methodology.
        assert not skill_has_executable("repro-enforcer")

    def test_executable_skill_detected(self):
        """Skills with Python files should not be flagged as stubs."""
        from orchestrator import skill_has_executable
        assert skill_has_executable("equity-scorer")
        assert skill_has_executable("pharmgx-reporter")


class TestKeywordDisambiguation:
    def test_variant_routes_to_vcf_annotator(self):
        """kw_14: 'variant' alone should route to vcf-annotator."""
        from orchestrator import detect_skill_from_query
        assert detect_skill_from_query("annotate my variants") == "vcf-annotator"

    def test_variant_annotation_routes_to_vcf_annotator(self):
        """Longer phrase 'variant annotation' should beat single keyword matches."""
        from orchestrator import detect_skill_from_query
        assert detect_skill_from_query("variant annotation for diversity panel") == "vcf-annotator"

    def test_diversity_alone_routes_to_equity(self):
        """'diversity' without 'variant' should still route to equity-scorer."""
        from orchestrator import detect_skill_from_query
        assert detect_skill_from_query("compute diversity metrics") == "equity-scorer"


# ---------------------------------------------------------------------------
# PRS routing must not pre-empt annotation or pipeline skills
#
# The VCF/WGS PRS detector sits near the top of the routing chain, so a query
# that mentions a risk score AND a competing primary intent (variant
# annotation, ACMG classification, a named nf-core pipeline) was claimed by
# just-prs-mcp, hijacking clinical and pipeline skills.
# ---------------------------------------------------------------------------

def test_pure_prs_vcf_query_still_routes_to_just_prs():
    skill, _ = detect_skill_with_hint_from_query(
        "compute a polygenic risk score from my VCF"
    )
    assert skill == "just-prs-mcp"

    skill, _ = detect_skill_with_hint_from_query("run just-prs on this genome")
    assert skill == "just-prs-mcp"


def test_dtc_prs_query_still_routes_to_gwas_prs():
    skill, _ = detect_skill_with_hint_from_query(
        "polygenic risk score from my 23andMe file"
    )
    assert skill == "gwas-prs"


def test_annotation_intent_is_not_hijacked_by_prs():
    skill, _ = detect_skill_with_hint_from_query(
        "annotate my VCF and give me a clinical risk score"
    )
    assert skill != "just-prs-mcp", (
        "variant annotation must win over an incidental risk-score mention"
    )


def test_named_pipeline_intent_is_not_hijacked_by_prs():
    skill, _ = detect_skill_with_hint_from_query(
        "run sarek on my WGS then give me a risk score"
    )
    assert skill != "just-prs-mcp", (
        "a named nf-core pipeline must win over an incidental risk-score mention"
    )


def test_acmg_classification_is_not_hijacked_by_prs():
    skill, _ = detect_skill_with_hint_from_query(
        "classify the variants in my VCF with ACMG and report absolute risk"
    )
    assert skill != "just-prs-mcp"


# ---------------------------------------------------------------------------
# Population-genetics statistics route to dnasp before generic keywords
# ---------------------------------------------------------------------------

class TestDnaspRouting:
    @pytest.mark.parametrize("query", [
        "Compute Tajima's D on this alignment",
        "nucleotide diversity per population",
        "haplotype diversity of my aligned sequences",
        "run a McDonald-Kreitman test with an outgroup",
        "Ka/Ks for my coding alignment",
        "unfolded site frequency spectrum with an outgroup",
        "Fu and Li neutrality tests on variant sites",
        "compare nucleotide diversity between populations",
        "mismatch distribution to test population expansion",
        "effective number of codons and codon usage bias",
        "InDel polymorphism in my alignment",
        "run DnaSP on this file",
    ])
    def test_population_genetics_queries_route_to_dnasp(self, query):
        skill, hint = detect_skill_with_hint_from_query(query)
        assert skill == "dnasp"
        assert "--analysis" in hint

    def test_generic_keywords_keep_their_routes(self):
        assert detect_skill_from_query("compute diversity metrics") == "equity-scorer"
        assert detect_skill_from_query("run read alignment and qc") == "seq-wrangler"
        assert detect_skill_from_query("compute fst for my cohort") == "equity-scorer"

    @pytest.mark.parametrize("name", ["COII_Apes.nex", "locus.NEXUS", "locus.nxs"])
    def test_alignment_nexus_files_route_to_dnasp(self, tmp_path, name):
        f = tmp_path / name
        f.write_text("#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=4;\nMATRIX\na ACGT\nb ACGA\n;\nEND;\n")
        assert detect_skill_from_file(f) == "dnasp"

    def test_tree_only_nexus_is_not_routed(self, tmp_path):
        f = tmp_path / "trees.nex"
        f.write_text("#NEXUS\nBEGIN TREES;\nTREE t1 = (a,b);\nEND;\n")
        assert detect_skill_from_file(f) is None

    def test_explicit_other_intent_is_not_hijacked(self):
        assert detect_skill_from_query("find papers about Tajima's D") == "lit-synthesizer"
        assert detect_skill_from_query("annotate variants then compute Tajima's D") == "vcf-annotator"

    def test_population_genetics_phrases_do_not_trigger_other_skills(self):
        assert detect_skill_from_query("nucleotide diversity and population structure") == "dnasp"
        assert detect_skill_from_query("haplotype diversity and gene flow") == "dnasp"

    def test_multiple_skills_keep_independent_intents(self):
        assert detect_multiple_skills("Tajima's D on this alignment") == ["dnasp"]
        assert detect_multiple_skills("compare nucleotide diversity between populations") == ["dnasp"]
        both = detect_multiple_skills("annotate variants then compute Tajima's D")
        assert both == ["vcf-annotator", "dnasp"]
        fold = detect_multiple_skills("predict this protein fold and compute Tajima's D")
        assert "struct-predictor" in fold and "dnasp" in fold



@pytest.mark.parametrize("query", [
    "PheWAS for rs12740374 across UK Biobank and FinnGen",
    "Does rs12740374 replicate in FinnGen?",
    "snp phewas rs12740374",
    "Pan-UKBB phenome scan for 1_109274968_G_T",
    "PheWAS for rs7903146 in the Million Veteran Program",
    "MVP PheWAS for rs12740374",
    "Does rs12740374 replicate in MVP?",
    "PheWAS for rs7903146 in MVP",
    "The same PheWAS for rs7903146 in African ancestry",
])
def test_biobank_variant_phewas_routes_to_snp_phewas(query):
    skill, _hint = detect_skill_with_hint_from_query(query)
    assert skill == "snp-phewas", (query, skill)
    assert "snp-phewas" in detect_multiple_skills(query), query


@pytest.mark.parametrize("query, expected", [
    ("Phenome-wide PRS association for LDL polygenic score in UK Biobank", "gwas-prs"),
    ("Run a phenome-wide scan of LDL polygenic risk score across ancestry groups", "gwas-prs"),
    ("phenome-wide association of PCSK9 loss-of-function burden in UK Biobank", None),
    ("ancestry PCA then phenome-wide scan", None),
    ("Compare LDL GWAS heritability across biobanks", None),
    ("Meta-analyse T2D GWAS across biobanks", "gwas-lookup"),
])
def test_a_biobank_scan_that_names_no_variant_is_not_snp_phewas(query, expected):
    skill, _hint = detect_skill_with_hint_from_query(query)
    assert skill != "snp-phewas", (query, skill)
    if expected is not None:
        assert skill == expected, (query, skill)
    assert "snp-phewas" not in detect_multiple_skills(query), query


def test_a_biobank_gwas_question_without_phewas_is_not_snp_phewas():
    skill, _hint = detect_skill_with_hint_from_query(
        "Million Veteran Program GWAS summary statistics for type 2 diabetes")
    assert skill != "snp-phewas"


@pytest.mark.parametrize("query", [
    "FinnGen GWAS summary statistics for type 2 diabetes",
    "Which FinnGen endpoints exist for asthma?",
    "Pan-UKBB LDL summary statistics download",
])
def test_a_bare_biobank_name_without_a_phewas_is_not_snp_phewas(query):
    skill, _hint = detect_skill_with_hint_from_query(query)
    assert skill != "snp-phewas", (query, skill)
    if "gwas" in query.lower():
        assert skill == "gwas-lookup", (query, skill)
    assert "snp-phewas" not in detect_multiple_skills(query), query


def test_plain_phewas_still_routes_to_gwas_lookup():
    skill, _hint = detect_skill_with_hint_from_query("phewas for rs12740374")
    assert skill == "gwas-lookup"


class TestCliContractAndContainment:
    """Regression tests for issue #1145 (no-match exit code, default --output, path containment)."""

    def test_no_match_exits_one_and_writes_structured_result(self, tmp_path):
        import json as _json
        import subprocess as _sp
        import sys as _sys

        unknown = tmp_path / "unknown_file.xyz"
        unknown.write_text("", encoding="utf-8")
        out_dir = tmp_path / "out"
        orch = Path(__file__).resolve().parents[1] / "orchestrator.py"

        proc = _sp.run(
            [_sys.executable, str(orch), "--input", str(unknown), "--output", str(out_dir)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 1, proc.stderr
        assert "Traceback" not in proc.stderr
        assert "Could not determine skill" in proc.stdout
        result_path = out_dir / "result.json"
        assert result_path.exists()
        payload = _json.loads(result_path.read_text(encoding="utf-8"))
        assert payload["summary"]["detected_skill"] is None
        assert payload["data"]["detected_skill"] is None

    def test_omitting_output_does_not_write_into_cwd(self, tmp_path):
        import subprocess as _sp
        import sys as _sys

        unknown = tmp_path / "unknown_file.xyz"
        unknown.write_text("", encoding="utf-8")
        workdir = tmp_path / "clean_cwd"
        workdir.mkdir()
        orch = Path(__file__).resolve().parents[1] / "orchestrator.py"

        proc = _sp.run(
            [_sys.executable, str(orch), "--input", str(unknown)],
            cwd=str(workdir),
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 1, proc.stderr
        assert list(workdir.iterdir()) == []

    def test_skill_dir_containment_rejects_sibling_prefix(self, tmp_path):
        skills_root = (tmp_path / "skills").resolve()
        sibling = (tmp_path / "skills_evil" / "bad").resolve()
        assert str(sibling).startswith(str(skills_root))
        assert not sibling.is_relative_to(skills_root)
