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

LABELS = {"author_0": "T cells", "author_1": "B cells", "author_2": "Monocytes"}


def _load_module():
    spec = importlib.util.spec_from_file_location("scrna_annotate_module_test", SCRIPT_PATH)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _run(script: Path, args: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(script), *args], capture_output=True, text=True, cwd=str(REPO_ROOT))


def _run_cli(args: list[str]) -> subprocess.CompletedProcess:
    return _run(SCRIPT_PATH, args)


def _write_h5ad(path: Path, x, obs, latent=None, counts_layer=True):
    import anndata as ad

    adata = ad.AnnData(X=x.copy(), obs=obs, var=pd.DataFrame(index=[f"Gene{i:03d}" for i in range(x.shape[1])]))
    if counts_layer:
        adata.layers["counts"] = x.copy()
    if latent is not None:
        adata.obsm["X_scvi"] = latent.astype(np.float32)
    adata.write_h5ad(path)


def _synthetic_integrated(path: Path, n_per: int = 60, n_genes: int = 300):
    """Three well-separated lineages with a fake latent space, counts in layers['counts']."""
    rng = np.random.default_rng(0)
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
    obs = pd.DataFrame({"author_label": truth}, index=[f"cell_{i:04d}" for i in range(x.shape[0])])
    _write_h5ad(path, x, obs, np.vstack(latent))


def _stub_predict(adata_norm, model_name):
    """Stand-in for the CellTypist call: label each cell from its author label."""
    labels = adata_norm.obs["author_label"].map(LABELS).astype(str)
    frame = pd.DataFrame({"label": labels.to_numpy(), "confidence": 0.9}, index=adata_norm.obs_names)
    return frame, {"backend": "celltypist", "model": f"{model_name}.pkl", "overlap_genes": 300}


def _args(mod, input_path, output, **overrides):
    argv = ["--input", str(input_path), "--output", str(output), "--n-top-hvg", "100", "--leiden-resolution", "0.1"]
    for key, value in overrides.items():
        argv += [f"--{key.replace('_', '-')}", str(value)]
    old, sys.argv = sys.argv, ["scrna_annotate.py", *argv]
    try:
        return mod.parse_args()
    finally:
        sys.argv = old


@pytest.fixture()
def mod(monkeypatch):
    module = _load_module()
    monkeypatch.setattr(module, "_resolve_model", lambda name: Path(f"{name}.pkl"))
    monkeypatch.setattr(module, "_predict_celltypist", _stub_predict)
    return module


@pytest.fixture()
def integrated(tmp_path):
    path = tmp_path / "integrated.h5ad"
    _synthetic_integrated(path)
    return path


def _parse_output_contract(skill_md: Path) -> list[str]:
    """Files promised in the SKILL.md Output Structure tree (optional entries skipped)."""
    text = skill_md.read_text(encoding="utf-8")
    m = re.search(r"##\s*Output Structure\s*\n+```[^\n]*\n(.*?)\n```", text, re.S)
    files, parents = [], {}
    for raw in (m.group(1).splitlines() if m else []):
        entry, _, comment = raw.partition(" #")
        prefix, name = re.match(r"^([\s│├└─]*)(.*)$", entry).groups()
        depth, name = len(prefix) // 4, name.strip()
        if not name or depth == 0:
            continue
        parents = {d: p for d, p in parents.items() if d < depth}
        if name.endswith("/"):
            parents[depth] = name.rstrip("/")
        elif "optional" not in comment.lower():
            files.append("/".join([*(parents[d] for d in sorted(parents)), name]))
    return files


@pytest.fixture(scope="module")
def demo_out(tmp_path_factory):
    out = tmp_path_factory.mktemp("demo")
    result = _run_cli(["--demo", "--output", str(out)])
    assert result.returncode == 0, result.stderr
    return out


@pytest.mark.slow
class TestDemo:
    def test_offline_and_says_it_is_synthetic(self, demo_out):
        assert "synthetic" in (demo_out / "report.md").read_text(encoding="utf-8").lower()
        data = json.loads((demo_out / "result.json").read_text(encoding="utf-8"))["data"]
        assert data["annotation"]["backend"] == "synthetic-demo" and data["n_clusters"] == 3

    def test_documented_outputs_are_produced(self, demo_out):
        promised = _parse_output_contract(SKILL_DIR / "SKILL.md")
        assert promised, "SKILL.md must carry a parseable Output Structure"
        missing = [p for p in promised if not (demo_out / p).exists()]
        assert not missing, f"documented but not produced: {missing}"

    def test_no_absolute_output_path_and_checksums_verify(self, demo_out):
        from clawbio.common.checksums import sha256_file

        for name in ("report.md", "result.json"):
            text = (demo_out / name).read_text(encoding="utf-8")
            assert str(demo_out) not in text and str(demo_out).replace("\\", "/") not in text
        lines = (demo_out / "reproducibility" / "checksums.sha256").read_text().splitlines()
        assert any("annotated.h5ad" in line for line in lines)
        for line in lines:
            digest, label = line.split("  ", 1)
            assert sha256_file(demo_out / label) == digest


class TestAnnotatedOutput:
    @pytest.mark.slow
    def test_latent_input_gives_per_cell_labels_and_template(self, mod, integrated, tmp_path):
        import anndata as ad

        out = tmp_path / "out"
        mod.run_pipeline(_args(mod, integrated, out, annotation_model="Immune_All_Low", author_labels_key="author_label"))
        annotated = ad.read_h5ad(out / "annotated.h5ad")
        for col in ("leiden", "celltypist_label", "celltypist_confidence", "celltypist_cluster_label", "cell_type"):
            assert col in annotated.obs.columns
        assert annotated.obs["leiden"].nunique() == 3
        assert {"X_scvi", "X_umap"} <= set(annotated.obsm) and "counts" in annotated.layers
        counts = annotated.layers["counts"]
        counts = np.asarray(counts.todense() if hasattr(counts, "todense") else counts)
        np.testing.assert_array_equal(counts, np.round(counts))
        # Without a label map, cell_type is the CellTypist cluster majority.
        assert (annotated.obs["cell_type"] == annotated.obs["celltypist_cluster_label"]).all()
        assert set(annotated.obs["cell_type"]) == set(LABELS.values())
        # The template is prefilled with those majority labels.
        template = pd.read_csv(out / "tables" / "cluster_label_map_template.csv")
        merged = template.merge(pd.read_csv(out / "tables" / "cluster_annotations.csv"), on="cluster")
        assert list(template.columns) == ["cluster", "label"]
        assert (merged["label"] == merged["predicted_cell_type"]).all()
        purity = pd.read_csv(out / "tables" / "cluster_author_purity.csv")
        assert (purity["purity"] > 0.99).all() and purity["n_cells"].sum() == 180

    def test_label_map_overrides_cell_type_but_keeps_raw_majority(self, mod, integrated, tmp_path):
        import anndata as ad

        mod.run_pipeline(_args(mod, integrated, tmp_path / "first"))
        template = pd.read_csv(tmp_path / "first" / "tables" / "cluster_label_map_template.csv")
        template["label"] = template["label"].map({"T cells": "Lymphoid", "B cells": "Lymphoid", "Monocytes": "Myeloid"})
        label_map = tmp_path / "labels.csv"
        template.to_csv(label_map, index=False)
        mod.run_pipeline(_args(mod, integrated, tmp_path / "second", label_map=label_map))
        annotated = ad.read_h5ad(tmp_path / "second" / "annotated.h5ad")
        assert set(annotated.obs["cell_type"]) == {"Lymphoid", "Myeloid"}
        assert set(annotated.obs["celltypist_cluster_label"]) == set(LABELS.values())

    def test_label_map_missing_a_cluster_is_rejected(self, mod, integrated, tmp_path):
        label_map = tmp_path / "labels.csv"
        pd.DataFrame({"cluster": ["0"], "label": ["Only zero"]}).to_csv(label_map, index=False)
        with pytest.raises(ValueError, match="missing"):
            mod.run_pipeline(_args(mod, integrated, tmp_path / "out", label_map=label_map))

    def test_processed_input_is_rejected(self, mod, tmp_path):
        x = np.random.default_rng(1).normal(0, 1, size=(40, 30)).astype(np.float32)
        path = tmp_path / "processed.h5ad"
        _write_h5ad(path, x, pd.DataFrame(index=[f"c{i}" for i in range(40)]), counts_layer=False)
        with pytest.raises(ValueError):
            mod.run_pipeline(_args(mod, path, tmp_path / "out"))


@pytest.mark.slow
def test_missing_celltypist_model_fails_without_downloading(integrated, tmp_path):
    pytest.importorskip("celltypist")
    result = _run_cli(["--input", str(integrated), "--output", str(tmp_path / "o"),
                       "--annotation-model", "definitely_not_installed_model"])
    assert result.returncode != 0
    assert "not found locally" in result.stderr and "Runtime downloads are disabled" in result.stderr


@pytest.mark.slow
@pytest.mark.slow
def test_low_support_clusters_are_flagged_in_report_notes(mod, integrated, tmp_path, monkeypatch):
    def split_labels(adata_norm, model_name):
        frame, meta = _stub_predict(adata_norm, model_name)
        is_t = (adata_norm.obs["author_label"] == "author_0").to_numpy()
        frame.loc[is_t & (np.arange(len(frame)) % 2 == 0), "label"] = "NK cells"  # 50% support
        return frame, meta

    monkeypatch.setattr(mod, "_predict_celltypist", split_labels)
    out = tmp_path / "out"
    mod.run_pipeline(_args(mod, integrated, out, annotation_model="Immune_All_Low"))
    notes = (out / "report.md").read_text().split("## Notes")[1]
    assert "low support" in notes.lower()


@pytest.mark.slow
def test_backend_none_leaves_mean_confidence_blank(mod, integrated, tmp_path):
    out = tmp_path / "out"
    mod.run_pipeline(_args(mod, integrated, out, backend="none"))
    assert "nan" not in (out / "report.md").read_text().lower().split("## cluster annotations")[1].split("label map")[0]
    assert pd.read_csv(out / "tables" / "cluster_annotations.csv")["mean_confidence"].isna().all()
    assert json.loads((out / "result.json").read_text())["data"]["clusters"][0]["mean_confidence"] is None


def test_cluster_sizes_match_scrna_orchestrator(integrated, tmp_path):
    """Same graph settings as `scrna --use-rep X_scvi` must give identical clusters."""
    ours, theirs = tmp_path / "ours", tmp_path / "theirs"
    first = _run_cli(["--input", str(integrated), "--output", str(ours), "--n-top-hvg", "100", "--backend", "none"])
    assert first.returncode == 0, first.stderr
    second = _run(ORCH_SCRIPT, ["--input", str(integrated), "--output", str(theirs),
                                "--use-rep", "X_scvi", "--n-top-hvg", "100"])
    assert second.returncode == 0, second.stderr
    orch_sizes = sorted(pd.read_csv(theirs / "tables" / "cluster_summary.csv")["n_cells"])
    assert sorted(pd.read_csv(ours / "tables" / "cluster_annotations.csv")["n_cells"]) == orch_sizes


class TestProperties:
    @settings(deadline=None, max_examples=60)
    @given(
        data=st.lists(st.tuples(st.sampled_from("0123"), st.sampled_from(["T", "B", "M", "NK"])), min_size=1, max_size=80),
        seed=st.integers(0, 1000),
    )
    def test_majority_labels_do_not_depend_on_cell_order(self, data, seed):
        mod = _load_module()
        clusters = pd.Series([c for c, _ in data], index=[f"c{i}" for i in range(len(data))])
        labels = pd.Series([lab for _, lab in data], index=clusters.index)
        conf = pd.Series(0.5, index=clusters.index)
        base = mod.summarise_clusters(clusters, labels, conf, "m")
        order = np.random.default_rng(seed).permutation(len(data))
        shuffled = mod.summarise_clusters(clusters.iloc[order], labels.iloc[order], conf.iloc[order], "m")
        pd.testing.assert_frame_equal(base.reset_index(drop=True), shuffled.reset_index(drop=True))
        assert (base["support_fraction"] > 0).all() and (base["support_fraction"] <= 1).all()
        assert base["n_cells"].sum() == len(data)

    @settings(deadline=None, max_examples=60)
    @given(
        clusters=st.lists(st.sampled_from("012"), min_size=1, max_size=50),
        labels=st.fixed_dictionaries({c: st.text("abc", min_size=1, max_size=3) for c in "012"}),
    )
    def test_label_map_assigns_every_cell_its_clusters_label(self, clusters, labels):
        mod = _load_module()
        series = pd.Series(clusters, index=[f"c{i}" for i in range(len(clusters))])
        out = mod.apply_label_map(series, pd.DataFrame({"cluster": list(labels), "label": list(labels.values())}))
        assert not out.isna().any()
        assert all(label == labels[cluster] for cluster, label in zip(series, out))


@pytest.mark.demo_snapshot
@pytest.mark.slow
def test_demo_output_matches_snapshot(tmp_path):
    from clawbio.common import demo_runner
    from inline_snapshot import snapshot

    outputs = demo_runner.demo_outputs("scrna-annotate", tmp_path)
    pinned = ("tables/cluster_annotations.csv", "tables/cluster_author_purity.csv")
    assert {k: outputs[k] for k in pinned} == snapshot({'tables/cluster_annotations.csv': """\
cluster,n_cells,predicted_cell_type,support_fraction,mean_confidence,annotation_model,cell_type
0,80,Synthetic type B,1.0,1.0,none (synthetic ground-truth labels),Synthetic group X
1,80,Synthetic type C,1.0,1.0,none (synthetic ground-truth labels),Synthetic group X
2,80,Synthetic type A,1.0,1.0,none (synthetic ground-truth labels),Synthetic group Y
""", 'tables/cluster_author_purity.csv': """\
cluster,n_cells,top_author_label,purity
0,80,cluster_1,1.0
1,80,cluster_2,1.0
2,80,cluster_0,1.0
"""})
