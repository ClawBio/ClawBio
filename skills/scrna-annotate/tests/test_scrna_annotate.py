"""Tests for the scRNA Annotate skill (per-cell labels, cluster majority, curated label map)."""

from __future__ import annotations

import importlib.util
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parent.parent
SCRIPT_PATH = SKILL_DIR / "scrna_annotate.py"
ORCH_SCRIPT = SKILL_DIR.parent / "scrna-orchestrator" / "scrna_orchestrator.py"
REPO_ROOT = SKILL_DIR.parent.parent

pytest.importorskip("scanpy")
pytest.importorskip("anndata")
pytest.importorskip("leidenalg")


def _load_module():
    spec = importlib.util.spec_from_file_location("scrna_annotate_module_test", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _run_cli(args: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT_PATH), *args],
        capture_output=True,
        text=True,
        cwd=str(REPO_ROOT),
    )


def _synthetic_integrated(path: Path, n_per: int = 60, n_genes: int = 300):
    """Three well-separated lineages with a fake latent space, counts in layers['counts']."""
    import anndata as ad

    rng = np.random.default_rng(0)
    genes = [f"Gene{i:03d}" for i in range(n_genes)]
    blocks, truth, latent = [], [], []
    for k in range(3):
        base = np.full(n_genes, 3.0)
        base[10 + 20 * k : 25 + 20 * k] = 20.0
        blocks.append(rng.poisson(base, size=(n_per, n_genes)))
        truth += [f"author_{k}"] * n_per
        centre = np.zeros(6)
        centre[k] = 8.0
        latent.append(centre + rng.normal(0, 0.3, size=(n_per, 6)))
    x = np.vstack(blocks).astype(np.float32)
    obs = pd.DataFrame(
        {"author_label": truth}, index=[f"cell_{i:04d}" for i in range(x.shape[0])]
    )
    adata = ad.AnnData(X=x.copy(), obs=obs, var=pd.DataFrame(index=genes))
    adata.layers["counts"] = x.copy()
    adata.obsm["X_scvi"] = np.vstack(latent).astype(np.float32)
    adata.write_h5ad(path)
    return adata


def _stub_predict(truth_to_label: dict[str, str]):
    """Stand-in for the CellTypist call: label each cell from its author label."""

    def predict(adata_norm, model_name):
        labels = adata_norm.obs["author_label"].map(truth_to_label).astype(str)
        frame = pd.DataFrame(
            {"label": labels.to_numpy(), "confidence": 0.9}, index=adata_norm.obs_names
        )
        return frame, {"backend": "celltypist", "model": f"{model_name}.pkl", "overlap_genes": 300}

    return predict


def _args(mod, input_path, output, **overrides):
    argv = ["--input", str(input_path), "--output", str(output), "--n-top-hvg", "100", "--leiden-resolution", "0.1"]
    for key, value in overrides.items():
        argv += [f"--{key.replace('_', '-')}", str(value)]
    old = sys.argv
    sys.argv = ["scrna_annotate.py", *argv]
    try:
        return mod.parse_args()
    finally:
        sys.argv = old


@pytest.fixture()
def mod(monkeypatch):
    module = _load_module()
    monkeypatch.setattr(module, "_resolve_model", lambda name: Path(f"{name}.pkl"))
    monkeypatch.setattr(
        module,
        "_predict_celltypist",
        _stub_predict({"author_0": "T cells", "author_1": "B cells", "author_2": "Monocytes"}),
    )
    return module


@pytest.fixture()
def integrated(tmp_path):
    path = tmp_path / "integrated.h5ad"
    _synthetic_integrated(path)
    return path


def _parse_output_contract(skill_md: Path) -> list[str]:
    text = skill_md.read_text(encoding="utf-8")
    m = re.search(r"##\s*Output Structure\s*\n+```[^\n]*\n(.*?)\n```", text, re.S)
    if not m:
        return []
    files, parents = [], {}
    for raw in m.group(1).splitlines():
        if not raw.strip():
            continue
        parts = re.split(r"\s+#", raw, maxsplit=1)
        entry, comment = parts[0], (parts[1] if len(parts) > 1 else "")
        mm = re.match(r"^([\s│├└─]*)(.*)$", entry)
        prefix, name = mm.group(1), mm.group(2).strip()
        depth = len(prefix) // 4
        if not name or depth == 0:
            continue
        if name.endswith("/"):
            parents[depth] = name.rstrip("/")
            for d in [k for k in parents if k > depth]:
                del parents[d]
            continue
        if "optional" in comment.lower():
            continue
        rel = "/".join(parents[d] for d in sorted(parents) if d < depth)
        files.append(f"{rel}/{name}" if rel else name)
    return files


class TestDemo:
    @pytest.mark.slow
    def test_demo_runs_offline_and_says_it_is_synthetic(self, tmp_path):
        result = _run_cli(["--demo", "--output", str(tmp_path)])
        assert result.returncode == 0, result.stderr
        report = (tmp_path / "report.md").read_text(encoding="utf-8")
        assert "synthetic" in report.lower()
        payload = json.loads((tmp_path / "result.json").read_text(encoding="utf-8"))
        assert payload["data"]["annotation"]["backend"] == "synthetic-demo"
        assert payload["data"]["n_clusters"] == 3

    @pytest.mark.slow
    def test_documented_outputs_are_produced(self, tmp_path):
        promised = _parse_output_contract(SKILL_DIR / "SKILL.md")
        assert promised, "SKILL.md must carry a parseable Output Structure"
        result = _run_cli(["--demo", "--output", str(tmp_path)])
        assert result.returncode == 0, result.stderr
        missing = [p for p in promised if not (tmp_path / p).exists()]
        assert not missing, f"documented but not produced: {missing}"

    @pytest.mark.slow
    def test_demo_report_holds_no_absolute_output_path(self, tmp_path):
        _run_cli(["--demo", "--output", str(tmp_path)])
        for name in ("report.md", "result.json"):
            text = (tmp_path / name).read_text(encoding="utf-8")
            assert str(tmp_path) not in text
            assert str(tmp_path).replace("\\", "/") not in text

    @pytest.mark.slow
    def test_repro_bundle_checksums_verify(self, tmp_path):
        _run_cli(["--demo", "--output", str(tmp_path)])
        lines = (tmp_path / "reproducibility" / "checksums.sha256").read_text().splitlines()
        assert lines
        from clawbio.common.checksums import sha256_file

        for line in lines:
            digest, label = line.split("  ", 1)
            assert sha256_file(tmp_path / label) == digest
        assert "annotated.h5ad" in "\n".join(lines)


class TestAnnotatedOutput:
    @pytest.mark.slow
    def test_latent_input_gives_per_cell_labels(self, mod, integrated, tmp_path):
        import anndata as ad

        out = tmp_path / "out"
        mod.run_pipeline(_args(mod, integrated, out, annotation_model="Immune_All_Low"))
        annotated = ad.read_h5ad(out / "annotated.h5ad")
        for col in ("leiden", "celltypist_label", "celltypist_confidence", "celltypist_cluster_label", "cell_type"):
            assert col in annotated.obs.columns
        assert annotated.obs["leiden"].nunique() == 3
        assert "counts" in annotated.layers
        assert "X_scvi" in annotated.obsm and "X_umap" in annotated.obsm
        counts = annotated.layers["counts"]
        counts = np.asarray(counts.todense() if hasattr(counts, "todense") else counts)
        np.testing.assert_array_equal(counts, np.round(counts))
        # Without a label map, cell_type is the cluster majority from CellTypist.
        assert (annotated.obs["cell_type"] == annotated.obs["celltypist_cluster_label"]).all()
        assert set(annotated.obs["cell_type"]) == {"T cells", "B cells", "Monocytes"}

    def test_template_is_prefilled_with_majority_label(self, mod, integrated, tmp_path):
        out = tmp_path / "out"
        mod.run_pipeline(_args(mod, integrated, out))
        template = pd.read_csv(out / "tables" / "cluster_label_map_template.csv")
        annotations = pd.read_csv(out / "tables" / "cluster_annotations.csv")
        assert list(template.columns) == ["cluster", "label"]
        merged = template.merge(annotations, on="cluster")
        assert (merged["label"] == merged["predicted_cell_type"]).all()
        assert {"support_fraction", "mean_confidence", "n_cells"} <= set(annotations.columns)

    def test_label_map_overrides_cell_type_but_keeps_raw_majority(self, mod, integrated, tmp_path):
        import anndata as ad

        first = tmp_path / "first"
        mod.run_pipeline(_args(mod, integrated, first))
        template = pd.read_csv(first / "tables" / "cluster_label_map_template.csv")
        template["label"] = template["label"].map(
            {"T cells": "Lymphoid", "B cells": "Lymphoid", "Monocytes": "Myeloid"}
        )
        label_map = tmp_path / "labels.csv"
        template.to_csv(label_map, index=False)

        second = tmp_path / "second"
        mod.run_pipeline(_args(mod, integrated, second, label_map=label_map))
        annotated = ad.read_h5ad(second / "annotated.h5ad")
        assert set(annotated.obs["cell_type"]) == {"Lymphoid", "Myeloid"}
        assert set(annotated.obs["celltypist_cluster_label"]) == {"T cells", "B cells", "Monocytes"}
        assert set(annotated.obs["celltypist_label"]) == {"T cells", "B cells", "Monocytes"}

    def test_label_map_missing_a_cluster_is_rejected(self, mod, integrated, tmp_path):
        label_map = tmp_path / "labels.csv"
        pd.DataFrame({"cluster": ["0"], "label": ["Only zero"]}).to_csv(label_map, index=False)
        with pytest.raises(ValueError, match="missing"):
            mod.run_pipeline(_args(mod, integrated, tmp_path / "out", label_map=label_map))

    def test_author_labels_purity_table(self, mod, integrated, tmp_path):
        out = tmp_path / "out"
        mod.run_pipeline(_args(mod, integrated, out, author_labels_key="author_label"))
        purity = pd.read_csv(out / "tables" / "cluster_author_purity.csv")
        assert {"cluster", "n_cells", "top_author_label", "purity"} <= set(purity.columns)
        assert (purity["purity"] > 0.99).all()
        assert purity["n_cells"].sum() == 180

    def test_unknown_author_labels_key_is_rejected(self, mod, integrated, tmp_path):
        with pytest.raises(ValueError, match="not found"):
            mod.run_pipeline(_args(mod, integrated, tmp_path / "out", author_labels_key="nope"))

    def test_report_and_result_hold_no_input_absolute_path(self, mod, integrated, tmp_path):
        out = tmp_path / "out"
        mod.run_pipeline(_args(mod, integrated, out))
        for name in ("report.md", "result.json"):
            text = (out / name).read_text(encoding="utf-8")
            assert str(tmp_path) not in text
            assert str(tmp_path).replace("\\", "/") not in text

    def test_processed_input_is_rejected(self, mod, tmp_path):
        import anndata as ad

        rng = np.random.default_rng(1)
        x = rng.normal(0, 1, size=(40, 30)).astype(np.float32)
        adata = ad.AnnData(X=x, obs=pd.DataFrame(index=[f"c{i}" for i in range(40)]),
                           var=pd.DataFrame(index=[f"g{i}" for i in range(30)]))
        path = tmp_path / "processed.h5ad"
        adata.write_h5ad(path)
        with pytest.raises(ValueError):
            mod.run_pipeline(_args(mod, path, tmp_path / "out"))


class TestWritesOnlyUnderOutput:
    @pytest.mark.slow
    def test_nothing_written_to_cwd_or_skill_dir(self, tmp_path):
        before = {p for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts}
        _run_cli(["--demo", "--output", str(tmp_path / "o")])
        after = {p for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts}
        assert before == after


class TestModelGuard:
    @pytest.mark.slow
    def test_missing_celltypist_model_fails_without_downloading(self, integrated, tmp_path):
        pytest.importorskip("celltypist")
        result = _run_cli(
            ["--input", str(integrated), "--output", str(tmp_path / "o"),
             "--annotation-model", "definitely_not_installed_model"]
        )
        assert result.returncode != 0
        assert "not found locally" in result.stderr
        assert "Runtime downloads are disabled" in result.stderr


@pytest.mark.slow
class TestMatchesOrchestrator:
    @pytest.mark.slow
    def test_cluster_sizes_match_scrna_orchestrator(self, integrated, tmp_path):
        """Same graph settings as `scrna --use-rep X_scvi` must give identical clusters."""
        ours = tmp_path / "ours"
        stub_env = _run_cli(["--input", str(integrated), "--output", str(ours),
                             "--n-top-hvg", "100", "--backend", "none"])
        assert stub_env.returncode == 0, stub_env.stderr
        theirs = tmp_path / "theirs"
        res = subprocess.run(
            [sys.executable, str(ORCH_SCRIPT), "--input", str(integrated), "--output", str(theirs),
             "--use-rep", "X_scvi", "--n-top-hvg", "100"],
            capture_output=True, text=True, cwd=str(REPO_ROOT),
        )
        assert res.returncode == 0, res.stderr
        orch_sizes = sorted(pd.read_csv(theirs / "tables" / "cluster_summary.csv")["n_cells"].tolist())
        our_sizes = sorted(pd.read_csv(ours / "tables" / "cluster_annotations.csv")["n_cells"].tolist())
        assert our_sizes == orch_sizes


class TestProperties:
    @settings(deadline=None, max_examples=60)
    @given(
        data=st.lists(
            st.tuples(st.sampled_from(["0", "1", "2", "3"]), st.sampled_from(["T", "B", "M", "NK"])),
            min_size=1,
            max_size=80,
        ),
        seed=st.integers(0, 1000),
    )
    def test_majority_labels_do_not_depend_on_cell_order(self, data, seed):
        mod = _load_module()
        clusters = pd.Series([c for c, _ in data], index=[f"c{i}" for i in range(len(data))])
        labels = pd.Series([l for _, l in data], index=clusters.index)
        conf = pd.Series(0.5, index=clusters.index)
        base = mod.summarise_clusters(clusters, labels, conf, "m")
        order = np.random.default_rng(seed).permutation(len(data))
        shuffled = mod.summarise_clusters(clusters.iloc[order], labels.iloc[order], conf.iloc[order], "m")
        pd.testing.assert_frame_equal(base.reset_index(drop=True), shuffled.reset_index(drop=True))
        assert (base["support_fraction"] > 0).all() and (base["support_fraction"] <= 1).all()
        assert base["n_cells"].sum() == len(data)

    @settings(deadline=None, max_examples=60)
    @given(
        clusters=st.lists(st.sampled_from(["0", "1", "2"]), min_size=1, max_size=50),
        labels=st.fixed_dictionaries({"0": st.text("abc", min_size=1, max_size=3),
                                      "1": st.text("abc", min_size=1, max_size=3),
                                      "2": st.text("abc", min_size=1, max_size=3)}),
    )
    def test_label_map_assigns_every_cell_a_mapped_label(self, clusters, labels):
        mod = _load_module()
        series = pd.Series(clusters, index=[f"c{i}" for i in range(len(clusters))])
        mapping = pd.DataFrame({"cluster": list(labels), "label": list(labels.values())})
        out = mod.apply_label_map(series, mapping)
        assert len(out) == len(series)
        assert not out.isna().any()
        assert set(out) <= set(labels.values())
        for cluster, label in zip(series, out):
            assert label == labels[cluster]

    def test_ties_break_alphabetically_known_answer(self):
        """Orchestrator contract: a tied majority resolves to the alphabetically first label."""
        mod = _load_module()
        clusters = pd.Series(["0"] * 4, index=list("abcd"))
        labels = pd.Series(["T", "B", "T", "B"], index=list("abcd"))
        out = mod.summarise_clusters(clusters, labels, pd.Series(0.8, index=list("abcd")), "m")
        assert out.loc[0, "predicted_cell_type"] == "B"
        assert out.loc[0, "support_fraction"] == 0.5


# Pins the demo's outputs. If a change moves a number on purpose, run
# `uv run pytest skills/scrna-annotate/tests --inline-snapshot=fix`; the PR diff then shows what moved.

@pytest.mark.demo_snapshot
@pytest.mark.slow
def test_demo_output_matches_snapshot(tmp_path):
    from clawbio.common import demo_runner
    from inline_snapshot import snapshot

    assert demo_runner.demo_outputs("scrna-annotate", tmp_path) == snapshot({'report.md': """\
# scRNA Annotate Report

**Date**: <TIMESTAMP> UTC
**Skill**: scrna-annotate
**Version**: 0.1.0
**Mode**: demo (synthetic)

---

## Summary

- Cells (after QC): **240**
- Leiden clusters: **3**
- Graph basis: **pca**
- Annotation backend: **synthetic-demo**
- Annotation model: **none (synthetic ground-truth labels)**

## Cluster annotations

| Cluster | Cells | Majority label | Support | Mean confidence | Final cell_type |
|---|---|---|---|---|---|
| 0 | 80 | Synthetic type B | 1.0 | 1.0 | Synthetic group X |
| 1 | 80 | Synthetic type C | 1.0 | 1.0 | Synthetic group X |
| 2 | 80 | Synthetic type A | 1.0 | 1.0 | Synthetic group Y |

Label map: curated map `demo_label_map.csv` applied to `obs['cell_type']`.

## Agreement with author labels

| Cluster | Cells | Top author label | Purity |
|---|---|---|---|
| 0 | 80 | cluster_1 | 1.0 |
| 1 | 80 | cluster_2 | 1.0 |
| 2 | 80 | cluster_0 | 1.0 |

## Notes

- Demo mode: synthetic counts and synthetic labels. These are NOT CellTypist predictions.

## Outputs

- `annotated.h5ad` (counts in `layers['counts']`, labels in `obs`)
- `tables/cluster_annotations.csv`
- `tables/cluster_label_map_template.csv` (edit, then re-run with `--label-map`)
- `figures/umap_leiden.png`, `figures/umap_cell_type.png`
- `reproducibility/commands.sh`, `environment.yml`, `checksums.sha256`

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "scrna-annotate",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "",
  "datasets": {},
  "summary": {
    "Cells (after QC)": 240,
    "Leiden clusters": 3,
    "Graph basis": "pca",
    "Annotation backend": "synthetic-demo",
    "Annotation model": "none (synthetic ground-truth labels)"
  },
  "data": {
    "n_cells": 240,
    "n_clusters": 3,
    "graph_basis": "pca",
    "counts_layer": "",
    "qc": {
      "n_cells_before": 240,
      "n_genes_before": 480,
      "n_cells_after": 240,
      "n_genes_after": 480
    },
    "n_hvg": 480,
    "params": {
      "n_neighbors": 15,
      "leiden_resolution": 1.0,
      "random_state": 0,
      "n_pcs": 50
    },
    "annotation": {
      "backend": "synthetic-demo",
      "model": "none (synthetic ground-truth labels)",
      "overlap_genes": 0,
      "putative": true,
      "label_map_applied": true
    },
    "clusters": [
      {
        "cluster": "0",
        "n_cells": 80,
        "predicted_cell_type": "Synthetic type B",
        "support_fraction": 1.0,
        "mean_confidence": 1.0,
        "annotation_model": "none (synthetic ground-truth labels)",
        "cell_type": "Synthetic group X"
      },
      {
        "cluster": "1",
        "n_cells": 80,
        "predicted_cell_type": "Synthetic type C",
        "support_fraction": 1.0,
        "mean_confidence": 1.0,
        "annotation_model": "none (synthetic ground-truth labels)",
        "cell_type": "Synthetic group X"
      },
      {
        "cluster": "2",
        "n_cells": 80,
        "predicted_cell_type": "Synthetic type A",
        "support_fraction": 1.0,
        "mean_confidence": 1.0,
        "annotation_model": "none (synthetic ground-truth labels)",
        "cell_type": "Synthetic group Y"
      }
    ],
    "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
  }
}\
""", 'tables/cluster_annotations.csv': """\
cluster,n_cells,predicted_cell_type,support_fraction,mean_confidence,annotation_model,cell_type
0,80,Synthetic type B,1.0,1.0,none (synthetic ground-truth labels),Synthetic group X
1,80,Synthetic type C,1.0,1.0,none (synthetic ground-truth labels),Synthetic group X
2,80,Synthetic type A,1.0,1.0,none (synthetic ground-truth labels),Synthetic group Y
""", 'tables/cluster_author_crosstab.csv': """\
leiden,cluster_0,cluster_1,cluster_2
0,0,80,0
1,0,0,80
2,80,0,0
""", 'tables/cluster_author_purity.csv': """\
cluster,n_cells,top_author_label,purity
0,80,cluster_1,1.0
1,80,cluster_2,1.0
2,80,cluster_0,1.0
""", 'tables/cluster_label_map_template.csv': """\
cluster,label
0,Synthetic type B
1,Synthetic type C
2,Synthetic type A
"""})
