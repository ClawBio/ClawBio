import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parent.parent))

import rnaseq_de
from rnaseq_de import (
    _require_gene_column,
    _resolve_shrinkage_coeff,
    _try_de_pydeseq2,
    align_and_validate,
    compute_qc,
    de_simple,
    filter_low_counts,
    load_counts,
    load_metadata,
    parse_contrast,
    parse_formula_terms,
    run_analysis,
)


HERE = Path(__file__).resolve().parent.parent
DEMO_COUNTS = HERE / "examples" / "demo_counts.csv"
DEMO_META = HERE / "examples" / "demo_metadata.csv"
PSEUDO_COUNTS = HERE / "tests" / "fixtures" / "pseudobulk_counts.csv"
PSEUDO_META = HERE / "tests" / "fixtures" / "pseudobulk_metadata.csv"


def test_formula_parsing():
    terms = parse_formula_terms("~ batch + condition")
    assert terms == ["batch", "condition"]


def test_contrast_parsing():
    factor, numerator, denominator = parse_contrast("condition,treated,control")
    assert factor == "condition"
    assert numerator == "treated"
    assert denominator == "control"


def test_loaders_and_alignment():
    counts = load_counts(DEMO_COUNTS)
    metadata = load_metadata(DEMO_META)
    counts, metadata = align_and_validate(
        counts,
        metadata,
        formula_terms=["batch", "condition"],
        factor="condition",
        numerator="treated",
        denominator="control",
    )
    assert counts.shape == (10, 6)
    assert metadata.shape[0] == 6


def test_qc_and_filtering():
    counts = load_counts(DEMO_COUNTS)
    qc = compute_qc(counts)
    assert {"sample_id", "library_size", "detected_genes"}.issubset(set(qc.columns))
    filtered = filter_low_counts(counts, min_count=10, min_samples=2)
    assert filtered.shape[0] <= counts.shape[0]
    assert filtered.shape[0] >= 2


def test_de_simple_detects_direction():
    counts = load_counts(DEMO_COUNTS)
    metadata = load_metadata(DEMO_META)
    results = de_simple(
        counts,
        metadata,
        factor="condition",
        numerator="treated",
        denominator="control",
    )
    by_gene = results.set_index("gene")
    assert by_gene.loc["GeneA", "log2FoldChange"] > 1.0
    assert by_gene.loc["GeneB", "log2FoldChange"] < -1.0


def test_run_analysis_writes_outputs(tmp_path):
    out_dir = tmp_path / "rnaseq_demo"
    result = run_analysis(
        counts_path=DEMO_COUNTS,
        metadata_path=DEMO_META,
        formula="~ batch + condition",
        contrast="condition,treated,control",
        output_dir=out_dir,
        backend="simple",
    )
    assert result["samples"] == 6
    assert (out_dir / "report.md").exists()
    assert (out_dir / "tables" / "de_results.csv").exists()
    assert (out_dir / "figures" / "pca.png").exists()
    assert (out_dir / "figures" / "volcano.png").exists()
    assert (out_dir / "reproducibility" / "checksums.sha256").exists()
    assert (out_dir / "result.json").exists()


def test_run_analysis_pseudobulk_fixture(tmp_path):
    out_dir = tmp_path / "rnaseq_pseudobulk"
    result = run_analysis(
        counts_path=PSEUDO_COUNTS,
        metadata_path=PSEUDO_META,
        formula="~ cell_type + condition",
        contrast="condition,treated,control",
        output_dir=out_dir,
        backend="simple",
    )
    de_df = pd.read_csv(out_dir / "tables" / "de_results.csv")
    assert result["samples"] == 8
    assert result["genes_post"] >= 2
    assert (out_dir / "figures" / "pca.png").exists()
    assert (out_dir / "tables" / "de_results.csv").exists()
    assert {"gene", "log2FoldChange", "padj"}.issubset(set(de_df.columns))
    assert de_df.shape[0] >= 2


def test_result_json_contains_summary(tmp_path):
    out_dir = tmp_path / "rnaseq_result_json"
    run_analysis(
        counts_path=DEMO_COUNTS,
        metadata_path=DEMO_META,
        formula="~ batch + condition",
        contrast="condition,treated,control",
        output_dir=out_dir,
        backend="simple",
    )
    result_data = json.loads((out_dir / "result.json").read_text(encoding="utf-8"))
    assert result_data["skill"] == "rnaseq"
    assert result_data["summary"]["samples"] == 6
    assert result_data["summary"]["contrast"] == "condition,treated,control"


def test_pydeseq2_reports_lfc_shrinkage(tmp_path):
    pytest.importorskip("pydeseq2")
    out_dir = tmp_path / "rnaseq_pydeseq2"
    run_analysis(
        counts_path=DEMO_COUNTS,
        metadata_path=DEMO_META,
        formula="~ batch + condition",
        contrast="condition,treated,control",
        output_dir=out_dir,
        backend="pydeseq2",
    )
    result_data = json.loads((out_dir / "result.json").read_text(encoding="utf-8"))
    assert result_data["summary"]["backend_used"] == "pydeseq2"
    assert result_data["summary"]["lfc_shrinkage_applied"] is True
    assert result_data["summary"]["lfc_shrinkage_coeff"].startswith("condition[")


def test_load_counts_accepts_nfcore_gene_name_column(tmp_path):
    path = tmp_path / "salmon.merged.gene_counts.tsv"
    path.write_text(
        "gene_id\tgene_name\tctrl_1\tctrl_2\ttrt_1\ttrt_2\n"
        "ENSG0001\tGeneA\t48\t52\t310\t295\n"
        "ENSG0002\tGeneB\t250\t240\t42\t38\n",
        encoding="utf-8",
    )
    counts = load_counts(path)
    assert list(counts.index) == ["ENSG0001", "ENSG0002"]
    assert list(counts.columns) == ["ctrl_1", "ctrl_2", "trt_1", "trt_2"]
    assert counts.loc["ENSG0001", "trt_1"] == 310


def test_require_gene_column_keeps_named_index():
    results = pd.DataFrame(
        {"log2FoldChange": [1.2]},
        index=pd.Index(["ENSG0001"], name="gene_id"),
    )
    out = _require_gene_column(results.reset_index())
    assert list(out["gene"]) == ["ENSG0001"]


def test_require_gene_column_fails_when_identifier_missing():
    results = pd.DataFrame({"log2FoldChange": [1.2], "padj": [0.01]})
    with pytest.raises(ValueError, match="missing gene identifiers"):
        _require_gene_column(results)


def test_run_analysis_nfcore_counts_keep_gene_ids(tmp_path):
    counts_path = tmp_path / "counts.tsv"
    meta_path = tmp_path / "metadata.csv"
    counts_path.write_text(
        "gene_id\tgene_name\tctrl_1\tctrl_2\ttrt_1\ttrt_2\n"
        "ENSG0001\tGeneA\t48\t52\t310\t295\n"
        "ENSG0002\tGeneB\t250\t240\t42\t38\n"
        "ENSG0003\tGeneC\t90\t86\t92\t88\n",
        encoding="utf-8",
    )
    meta_path.write_text(
        "sample_id,condition\nctrl_1,control\nctrl_2,control\ntrt_1,treated\ntrt_2,treated\n",
        encoding="utf-8",
    )
    out_dir = tmp_path / "nfcore_handoff"
    run_analysis(
        counts_path=counts_path,
        metadata_path=meta_path,
        formula="~ condition",
        contrast="condition,treated,control",
        output_dir=out_dir,
        backend="simple",
    )
    de_df = pd.read_csv(out_dir / "tables" / "de_results.csv")
    assert set(de_df["gene"]) == {"ENSG0001", "ENSG0002", "ENSG0003"}
    assert de_df["gene"].notna().all()


# ---------------------------------------------------------------------------
# Issue #365, defect 4: the published log2FoldChange must reflect the
# requested contrast. DeseqStats.lfc_shrink(coeff) replaces the published
# LFC with a single coefficient's column, so shrinkage is only safe when
# that coefficient *is* the requested contrast.
# ---------------------------------------------------------------------------


def _make_nb_dataset(
    n_genes: int = 240,
    per_group: int = 4,
    de_fraction: float = 0.25,
    seed: int = 41,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Negative-binomial counts with a known effect direction per gene."""
    rng = np.random.default_rng(seed)
    genes = [f"ENSG{i:06d}" for i in range(n_genes)]
    base = rng.gamma(2.0, 60.0, size=n_genes)
    # even genes up in treatment, odd genes down, the rest near-null via fraction
    de = rng.random(n_genes) < de_fraction
    up = de & (np.arange(n_genes) % 2 == 0)
    down = de & (np.arange(n_genes) % 2 == 1)
    lfc = np.zeros(n_genes)
    lfc[up] = 2.5
    lfc[down] = -2.5
    samples = [f"ctrl_{i}" for i in range(per_group)] + [f"trt_{i}" for i in range(per_group)]
    conds = ["control"] * per_group + ["treated"] * per_group
    counts = np.zeros((n_genes, 2 * per_group))
    for j, cond in enumerate(conds):
        mu = base * (2 ** lfc if cond == "treated" else 1.0)
        counts[:, j] = rng.negative_binomial(10, 10 / (10 + mu))
    cts = pd.DataFrame(counts.astype(int), index=pd.Index(genes, name="gene_id"), columns=samples)
    meta = pd.DataFrame({"condition": conds}, index=pd.Index(samples, name="sample_id"))
    return cts, meta


def test_pydeseq2_lfc_reflects_requested_contrast(tmp_path):
    """End-to-end acceptance test from #365: nf-core native counts in, gene
    column populated out, and published log2FoldChange tracking ratios of the
    normalized group means (correlation near 1, not ~0.33)."""
    pytest.importorskip("pydeseq2")
    cts, meta = _make_nb_dataset()
    counts_path = tmp_path / "salmon.merged.gene_counts.tsv"
    nfcore = cts.reset_index()  # gene_id becomes the first column
    nfcore.insert(1, "gene_name", [f"SYM{i}" for i in range(len(cts))])
    nfcore.to_csv(counts_path, sep="\t", index=False)
    meta_path = tmp_path / "design.csv"
    meta.to_csv(meta_path)

    out_dir = tmp_path / "out"
    result = run_analysis(
        counts_path=counts_path,
        metadata_path=meta_path,
        formula="~ condition",
        contrast="condition,treated,control",
        output_dir=out_dir,
        backend="pydeseq2",
    )
    assert result["backend_used"] == "pydeseq2"

    de_df = pd.read_csv(out_dir / "tables" / "de_results.csv")
    norm = pd.read_csv(out_dir / "tables" / "normalized_counts.csv", index_col=0)
    # defect 1+2 regression: identifiers survive the handoff
    assert de_df["gene"].notna().all()
    assert set(de_df["gene"]) <= set(cts.index)
    assert len(de_df) > 100
    # defect 4: published LFC tracks the normalized group-mean ratios
    meta_groups = meta["condition"].reindex(norm.columns)
    naive = (
        np.log2(norm.loc[:, meta_groups == "treated"].mean(axis=1) + 1)
        - np.log2(norm.loc[:, meta_groups == "control"].mean(axis=1) + 1)
    )
    published = de_df.set_index("gene")["log2FoldChange"].reindex(naive.index)
    assert published.corr(naive) > 0.9
    top5 = de_df.head(5)
    assert (top5["log2FoldChange"].abs() > 0.5).all(), (
        f"top genes by padj carry near-zero effect sizes: {list(top5['log2FoldChange'])}"
    )


def test_pydeseq2_refuses_shrinkage_on_mismatched_coefficient(monkeypatch):
    """A resolved coefficient that is not the requested contrast must never
    replace the published LFC, even if a (buggy or future) resolver hands one
    back that exists in the fitted model."""
    pytest.importorskip("pydeseq2")
    rng = np.random.default_rng(17)
    n_genes = 120
    genes = [f"ENSG{i:06d}" for i in range(n_genes)]
    base = rng.gamma(2.0, 60.0, size=n_genes)
    lfc = np.where(np.arange(n_genes) % 2 == 0, 2.0, -2.0)  # trtA effect only
    samples = (
        [f"ctl_{i}" for i in range(4)]
        + [f"trtA_{i}" for i in range(4)]
        + [f"trtB_{i}" for i in range(4)]
    )
    conds = ["control"] * 4 + ["trtA"] * 4 + ["trtB"] * 4
    counts = np.zeros((n_genes, 12))
    for j, c in enumerate(conds):
        mu = base * (2 ** lfc if c == "trtA" else 1.0)
        counts[:, j] = rng.negative_binomial(10, 10 / (10 + mu))
    cts = pd.DataFrame(counts.astype(int), index=pd.Index(genes, name="gene_id"), columns=samples)
    meta = pd.DataFrame({"condition": conds}, index=pd.Index(samples, name="sample_id"))

    # simulate a resolver that hands back the WRONG level's coefficient
    monkeypatch.setattr(rnaseq_de, "_resolve_shrinkage_coeff", lambda dds, f, n: "condition[T.trtB]")
    with pytest.warns(UserWarning, match="does not reproduce the requested contrast"):
        res, shrinkage = _try_de_pydeseq2(cts, meta, ["condition"], "condition", "trtA", "control")

    assert shrinkage["lfc_shrinkage_applied"] is False
    assert "unshrunk Wald MLE" in shrinkage["lfc_shrinkage_note"]
    # the published LFC is still the requested contrast (trtA vs control):
    # even genes were designed up in trtA, odd genes down
    by_gene = res.set_index("gene")["log2FoldChange"]
    up_genes = [g for i, g in enumerate(genes) if i % 2 == 0]
    down_genes = [g for i, g in enumerate(genes) if i % 2 == 1]
    assert (by_gene.reindex(up_genes) > 0).mean() > 0.9
    assert (by_gene.reindex(down_genes) < 0).mean() > 0.9


def test_resolve_shrinkage_coeff_exact_match_only():
    """The resolver must return '' rather than a substring-matching column
    for a different level (the sign-flip trap from #365)."""
    pytest.importorskip("pydeseq2")

    class FakeLFC:
        pass

    fake_dds = FakeLFC()
    fake_dds.varm = {
        "LFC": pd.DataFrame(
            columns=["Intercept", "condition[T.AB]"],
            index=["g1", "g2"],
        )
    }
    # numerator 'A' is the reference level here (no condition[T.A] column);
    # 'A' is a substring of 'condition[T.AB]' and the old resolver fell for it
    assert _resolve_shrinkage_coeff(fake_dds, "condition", "A") == ""
    assert _resolve_shrinkage_coeff(fake_dds, "condition", "AB") == "condition[T.AB]"
    assert _resolve_shrinkage_coeff(fake_dds, "condition", "missing") == ""


def test_pydeseq2_internal_failure_is_reported_clearly(monkeypatch, tmp_path):
    """A crash inside pydeseq2 must surface as a clear RuntimeError naming the
    backend and the simple-backend escape hatch, not a bare IndexError."""
    pytest.importorskip("pydeseq2")
    from pydeseq2.dds import DeseqDataSet

    def _boom(self):
        raise IndexError("too many indices for array")

    monkeypatch.setattr(DeseqDataSet, "deseq2", _boom)
    cts, meta = _make_nb_dataset(n_genes=60)
    counts_path = tmp_path / "counts.csv"
    meta_path = tmp_path / "meta.csv"
    cts.to_csv(counts_path)
    meta.to_csv(meta_path)
    with pytest.raises(RuntimeError, match="pydeseq2 backend failed.*--backend simple"):
        run_analysis(
            counts_path=counts_path,
            metadata_path=meta_path,
            formula="~ condition",
            contrast="condition,treated,control",
            output_dir=tmp_path / "out",
            backend="pydeseq2",
        )


def _repro_run(tmp_path):
    out_dir = tmp_path / "rnaseq_repro"
    run_analysis(
        counts_path=DEMO_COUNTS,
        metadata_path=DEMO_META,
        formula="~ batch + condition",
        contrast="condition,treated,control",
        output_dir=out_dir,
        backend="simple",
    )
    return out_dir / "reproducibility"


def test_commands_sh_records_the_invocation(tmp_path):
    """write_commands_sh gives commands.sh a shebang and the real CLI call."""
    commands = _repro_run(tmp_path) / "commands.sh"
    assert commands.exists()
    text = commands.read_text()
    assert text.startswith("#!/usr/bin/env bash\n")
    assert "rnaseq_de.py" in text


def test_environment_yml_declares_every_imported_dependency(tmp_path):
    """scipy is imported at module scope; a hand-written env file omitted it."""
    env = (_repro_run(tmp_path) / "environment.yml").read_text()
    for package in ("pandas", "numpy", "matplotlib", "scikit-learn", "scipy"):
        assert package in env, f"{package} missing from environment.yml"
    assert "name: clawbio-rnaseq-de" in env


def test_checksums_label_outputs_relative_to_output_dir(tmp_path):
    """Output files stay anchored to the report dir; inputs outside it are not listed."""
    checksums = (_repro_run(tmp_path) / "checksums.sha256").read_text()
    assert "tables/de_results.csv" in checksums
    assert "figures/volcano.png" in checksums
    assert "demo_counts.csv" not in checksums
    for line in checksums.strip().splitlines():
        digest, _, label = line.partition("  ")
        assert len(digest) == 64, line
        assert label


def test_demo_bundle_checksums_verify_from_output_dir(tmp_path):
    """`cd <out> && sha256sum -c reproducibility/checksums.sha256` must pass."""
    import hashlib
    import subprocess

    out_dir = tmp_path / "demo"
    subprocess.run(
        [sys.executable, str(HERE / "rnaseq_de.py"), "--demo", "--output", str(out_dir)],
        check=True,
        capture_output=True,
    )
    repro = out_dir / "reproducibility"
    for name in ("commands.sh", "environment.yml", "checksums.sha256"):
        assert (repro / name).is_file(), name

    labels = []
    for line in (repro / "checksums.sha256").read_text().strip().splitlines():
        digest, _, label = line.partition("  ")
        target = out_dir / label
        assert target.is_file(), f"{label} does not resolve inside output_dir"
        assert hashlib.sha256(target.read_bytes()).hexdigest() == digest, label
        labels.append(label)
    for expected in (
        "report.md",
        "result.json",
        "reproducibility/environment.yml",
        "tables/de_results.csv",
        "figures/volcano.png",
    ):
        assert expected in labels, f"{expected} missing from checksums"


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    pytest.importorskip("pydeseq2")
    from inline_snapshot import snapshot

    from clawbio.common import demo_runner

    assert demo_runner.demo_outputs("rnaseq-de", tmp_path, float_digits=6) == snapshot({'report.md': """\
# ClawBio RNA-seq Differential Expression Report

**Date**: <TIMESTAMP> UTC
**Samples**: 6
**Genes (pre-filter)**: 10
**Genes (post-filter)**: 10
**Formula**: `~ batch + condition`
**Contrast**: `condition,treated,control`
**Backend used**: `pydeseq2`
**LFC shrinkage**: `applied`
**LFC shrinkage coefficient**: `condition[T.treated]`


## Pre-DE QC + PCA

- QC summary: `tables/qc_summary.csv`
- PCA figure: `figures/pca.png`

## Differential Expression

- Full results: `tables/de_results.csv`
- Volcano plot: `figures/volcano.png`
- MA plot: `figures/ma_plot.png`

### Top Genes (by adjusted p-value)

| Gene | log2FoldChange | padj |
|---|---:|---:|
| GeneA | 3.289 | 3.325e-82 |
| GeneB | -2.485 | 4.272e-78 |
| GeneE | 2.561 | 1.083e-17 |
| GeneJ | 2.286 | 1.464e-15 |
| GeneF | -0.059 | 9.931e-02 |
| GeneH | -0.050 | 3.827e-01 |
| GeneC | 1.474 | 6.823e-01 |
| GeneI | 1.506 | 9.502e-01 |
| GeneG | 0.144 | 9.635e-01 |
| GeneD | -0.077 | 9.635e-01 |

## Reproducibility

- Commands: `reproducibility/commands.sh`
- Environment: `reproducibility/environment.yml`
- Checksums: `reproducibility/checksums.sha256`

## Disclaimer

ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.
""", 'result.json': """\
{
  "skill": "rnaseq",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "",
  "datasets": [],
  "summary": {
    "samples": 6,
    "genes_pre": 10,
    "genes_post": 10,
    "formula": "~ batch + condition",
    "contrast": "condition,treated,control",
    "backend_used": "pydeseq2",
    "lfc_shrinkage_applied": true,
    "lfc_shrinkage_coeff": "condition[T.treated]",
    "lfc_shrinkage_note": ""
  },
  "data": {
    "input": {
      "counts": "demo_counts.csv",
      "metadata": "demo_metadata.csv"
    },
    "tables": [
      "qc_summary.csv",
      "normalized_counts.csv",
      "de_results.csv"
    ],
    "figures": [
      "pca.png",
      "volcano.png",
      "ma_plot.png"
    ],
    "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
  }
}\
""", 'tables/de_results.csv': """\
gene,baseMean,log2FoldChange,pvalue,padj
GeneA,175.846,3.28898,3.32452e-83,3.32452e-82
GeneB,149.18,-2.48537,8.54478e-79,4.27239e-78
GeneE,64.2243,2.56054,3.24962e-18,1.08321e-17
GeneJ,45.5838,2.28551,5.85492e-16,1.46373e-15
GeneF,207.807,-0.0591543,0.0496563,0.0993126
GeneH,304.217,-0.0498888,0.229615,0.382691
GeneC,91.3028,1.47358,0.477632,0.682332
GeneI,40.1845,1.50567,0.760127,0.950159
GeneG,12.3718,0.14427,0.96354,0.96354
GeneD,134.69,-0.0767775,0.911639,0.96354
""", 'tables/normalized_counts.csv': """\
gene,ctrl_1,ctrl_2,ctrl_3,trt_1,trt_2,trt_3
GeneA,10.6559,10.7262,10.7011,12.3743,12.3331,12.3969
GeneB,12.3061,12.2556,12.3304,10.3754,10.2838,10.4353
GeneC,11.2845,11.2293,11.3324,11.1595,11.1235,11.1825
GeneD,11.6522,11.7166,11.5766,11.565,11.5514,11.5844
GeneE,10.1859,9.9939,10.3445,11.1916,11.2513,11.2826
GeneF,12.1318,12.1686,12.1121,11.926,11.974,11.9269
GeneG,9.49278,9.25998,9.09178,9.27688,9.04417,9.11363
GeneH,12.4884,12.5116,12.4761,12.358,12.3987,12.2985
GeneI,10.4736,10.3304,10.5268,10.3513,10.3098,10.3898
GeneJ,9.67509,9.86607,9.78487,10.9552,10.9228,10.8771
""", 'tables/qc_summary.csv': """\
sample_id,library_size,detected_genes
ctrl_1,1131,10
ctrl_2,1142,10
ctrl_3,1126,10
trt_1,1310,10
trt_2,1299,10
trt_3,1322,10
"""})
