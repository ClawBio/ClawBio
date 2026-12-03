"""Tests for the scRNA Doublets skill (per-sample Scrublet)."""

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

pytest.importorskip("scanpy")
pytest.importorskip("anndata")
pytest.importorskip("skimage")

import anndata as ad  # noqa: E402
import scipy.sparse as sp  # noqa: E402

SKILL_DIR = Path(__file__).resolve().parent.parent
SCRIPT_PATH = SKILL_DIR / "scrna_doublets.py"
REPO_ROOT = SKILL_DIR.parent.parent


def _load_module():
    spec = importlib.util.spec_from_file_location("scrna_doublets_module", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["scrna_doublets_module"] = module
    spec.loader.exec_module(module)
    return module


def _run_cli(args: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT_PATH)] + args,
        capture_output=True,
        text=True,
        cwd=str(REPO_ROOT),
    )


def _make_counts_adata(
    samples: dict[str, int], n_genes: int = 400, n_doublets_per_sample: int = 12, seed: int = 0
) -> ad.AnnData:
    """Synthetic raw counts: 3 populations per sample plus planted heterotypic doublets."""
    rng = np.random.default_rng(seed)
    profiles = rng.gamma(0.3, 1.0, size=(3, n_genes))
    profiles[0, :40] += 4.0
    profiles[1, 40:80] += 4.0
    profiles[2, 80:120] += 4.0
    blocks, labels = [], []
    for name, n_cells in samples.items():
        pop = rng.integers(0, 3, size=n_cells)
        x = rng.poisson(profiles[pop] * 3.0)
        for i in range(min(n_doublets_per_sample, n_cells)):
            a, b = i % 3, (i + 1) % 3
            x[i] = rng.poisson(profiles[a] * 3.0) + rng.poisson(profiles[b] * 3.0)
        blocks.append(x)
        labels += [name] * n_cells
    x = np.vstack(blocks).astype(np.float32)
    adata = ad.AnnData(sp.csr_matrix(x))
    adata.obs_names = [f"cell{i}" for i in range(adata.n_obs)]
    adata.var_names = [f"g{i}" for i in range(n_genes)]
    adata.obs["sample"] = pd.Categorical(labels)
    return adata


@pytest.fixture(scope="module")
def counts_h5ad(tmp_path_factory) -> Path:
    path = tmp_path_factory.mktemp("in") / "toy_counts.h5ad"
    _make_counts_adata({"s1": 300, "s2": 300}).write_h5ad(path)
    return path


# ── Demo and output contract ──────────────────────────────────────────────────


def _parse_output_contract(skill_md: Path) -> list[str]:
    text = skill_md.read_text(encoding="utf-8")
    match = re.search(r"## Output Structure\s*```[a-z]*\n(.*?)```", text, re.S)
    if not match:
        return []
    files: list[str] = []
    stack: list[str] = []
    for line in match.group(1).splitlines()[1:]:
        m = re.match(r"^((?:│   |    )*)(?:├── |└── )(\S+?)(/?)(\s+#.*)?$", line)
        if not m:
            continue
        depth = len(m.group(1)) // 4
        stack = stack[:depth]
        if m.group(3):
            stack.append(m.group(2))
        elif "(optional)" not in (m.group(4) or ""):
            files.append("/".join(stack + [m.group(2)]))
    return files


class TestDemo:
    @pytest.mark.slow
    def test_demo_runs_and_writes_outputs(self, tmp_path):
        r = _run_cli(["--demo", "--output", str(tmp_path)])
        assert r.returncode == 0, r.stderr
        for rel in [
            "report.md",
            "result.json",
            "tables/doublets_per_sample.csv",
            "figures/doublet_score_hist.png",
            "filtered.h5ad",
            "reproducibility/commands.sh",
            "reproducibility/environment.yml",
            "reproducibility/checksums.sha256",
        ]:
            assert (tmp_path / rel).exists(), rel

    @pytest.mark.slow
    def test_documented_outputs_are_produced(self, tmp_path):
        promised = _parse_output_contract(SKILL_DIR / "SKILL.md")
        assert promised, "SKILL.md must contain a parseable '## Output Structure' tree"
        r = _run_cli(["--demo", "--output", str(tmp_path)])
        assert r.returncode == 0, r.stderr
        missing = [p for p in promised if not (tmp_path / p).exists()]
        assert not missing, missing

    @pytest.mark.slow
    def test_report_has_disclaimer(self, tmp_path):
        _run_cli(["--demo", "--output", str(tmp_path)])
        assert "not a medical device" in (tmp_path / "report.md").read_text()

    @pytest.mark.slow
    def test_checksums_are_relative_and_valid(self, tmp_path):
        import hashlib

        _run_cli(["--demo", "--output", str(tmp_path)])
        lines = (tmp_path / "reproducibility" / "checksums.sha256").read_text().splitlines()
        assert lines
        for line in lines:
            digest, label = line.split("  ", 1)
            assert not Path(label).is_absolute()
            assert hashlib.sha256((tmp_path / label).read_bytes()).hexdigest() == digest


# ── Behaviour on real-shaped input ────────────────────────────────────────────


class TestFiltering:
    @pytest.mark.slow
    def test_filtered_h5ad_contract(self, counts_h5ad, tmp_path):
        r = _run_cli(["--input", str(counts_h5ad), "--output", str(tmp_path)])
        assert r.returncode == 0, r.stderr
        before = ad.read_h5ad(counts_h5ad)
        after = ad.read_h5ad(tmp_path / "filtered.h5ad")
        res = json.loads((tmp_path / "result.json").read_text())
        n_dbl = res["summary"]["n_predicted_doublets"]
        assert after.n_obs == before.n_obs - n_dbl
        assert not after.obs["predicted_doublet"].any()
        assert "doublet_score" in after.obs
        assert "counts" in after.layers
        x = after.X.data if sp.issparse(after.X) else np.asarray(after.X)
        assert np.allclose(x, np.rint(x))
        diff = after.layers["counts"] - after.X
        assert (diff.nnz if sp.issparse(diff) else np.count_nonzero(diff)) == 0

    @pytest.mark.slow
    def test_planted_doublets_are_enriched_among_calls(self, counts_h5ad, tmp_path):
        """First 12 cells of each sample are planted heterotypic doublets (synthetic)."""
        _run_cli(["--input", str(counts_h5ad), "--output", str(tmp_path)])
        kept = set(ad.read_h5ad(tmp_path / "filtered.h5ad").obs_names)
        before = ad.read_h5ad(counts_h5ad)
        planted = {n for i, n in enumerate(before.obs_names) if (i % 300) < 12}
        others = [n for n in before.obs_names if n not in planted]
        planted_rate = sum(n not in kept for n in planted) / len(planted)
        other_rate = sum(n not in kept for n in others) / len(others)
        assert planted_rate > other_rate

    @pytest.mark.slow
    def test_per_sample_table_matches_result(self, counts_h5ad, tmp_path):
        _run_cli(["--input", str(counts_h5ad), "--output", str(tmp_path)])
        tbl = pd.read_csv(tmp_path / "tables" / "doublets_per_sample.csv")
        res = json.loads((tmp_path / "result.json").read_text())
        assert set(tbl["sample"]) == {"s1", "s2"}
        assert tbl["n_cells"].sum() == res["summary"]["n_cells_scored"]
        assert tbl["n_doublets"].sum() == res["summary"]["n_predicted_doublets"]

    @pytest.mark.slow
    def test_min_genes_prefilter_reduces_cells(self, counts_h5ad, tmp_path):
        r = _run_cli(["--input", str(counts_h5ad), "--output", str(tmp_path), "--min-genes", "160"])
        assert r.returncode == 0, r.stderr
        res = json.loads((tmp_path / "result.json").read_text())
        assert res["summary"]["n_cells_scored"] < res["summary"]["n_cells_input"]

    @pytest.mark.slow
    def test_no_absolute_input_path_in_outputs(self, counts_h5ad, tmp_path):
        _run_cli(["--input", str(counts_h5ad), "--output", str(tmp_path)])
        needle = str(counts_h5ad.parent)
        assert needle not in (tmp_path / "report.md").read_text()
        assert needle not in (tmp_path / "result.json").read_text()

    @pytest.mark.slow
    def test_writes_only_under_output(self, counts_h5ad, tmp_path):
        before = {p for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts}
        _run_cli(["--input", str(counts_h5ad), "--output", str(tmp_path)])
        after = {p for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts}
        assert after == before


# ── Guards and clean errors ───────────────────────────────────────────────────


class TestGuards:
    @pytest.mark.slow
    def test_rejects_processed_input(self, tmp_path):
        import scanpy as sc

        adata = _make_counts_adata({"s1": 100})
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        path = tmp_path / "processed.h5ad"
        adata.write_h5ad(path)
        r = _run_cli(["--input", str(path), "--output", str(tmp_path / "out")])
        assert r.returncode != 0
        assert "Traceback" not in r.stderr
        assert "raw" in r.stderr.lower()

    @pytest.mark.slow
    def test_missing_batch_key_is_clean_error(self, counts_h5ad, tmp_path):
        r = _run_cli(["--input", str(counts_h5ad), "--output", str(tmp_path), "--batch-key", "nope"])
        assert r.returncode != 0
        assert "Traceback" not in r.stderr
        assert "nope" in r.stderr

    @pytest.mark.slow
    def test_tiny_sample_is_refused_by_name(self, tmp_path):
        adata = _make_counts_adata({"big": 200, "tiny": 10})
        path = tmp_path / "tiny.h5ad"
        adata.write_h5ad(path)
        r = _run_cli(["--input", str(path), "--output", str(tmp_path / "out")])
        assert r.returncode != 0
        assert "Traceback" not in r.stderr
        assert "tiny" in r.stderr

    def test_requires_input_or_demo(self, tmp_path):
        r = _run_cli(["--output", str(tmp_path)])
        assert r.returncode != 0
        assert "Traceback" not in r.stderr


# ── Pure helpers and properties ───────────────────────────────────────────────


class TestSummarise:
    def test_known_table(self):
        mod = _load_module()
        obs = pd.DataFrame(
            {"sample": ["a", "a", "a", "b", "b"], "predicted_doublet": [True, False, False, False, False]}
        )
        tbl = mod.summarise_per_sample(obs, "sample").set_index("sample")
        assert tbl.loc["a", "n_cells"] == 3 and tbl.loc["a", "n_doublets"] == 1
        assert tbl.loc["a", "doublet_rate"] == pytest.approx(1 / 3)
        assert tbl.loc["b", "n_doublets"] == 0 and tbl.loc["b", "doublet_rate"] == 0.0

    def test_empty_input_gives_empty_table(self):
        mod = _load_module()
        obs = pd.DataFrame({"sample": [], "predicted_doublet": []})
        assert len(mod.summarise_per_sample(obs, "sample")) == 0

    @settings(deadline=None, max_examples=60)
    @given(
        st.lists(
            st.tuples(st.sampled_from(["s1", "s2", "s3", "s4"]), st.booleans()),
            min_size=0,
            max_size=200,
        )
    )
    def test_property_counts_conserved_and_order_independent(self, rows):
        mod = _load_module()
        obs = pd.DataFrame(rows, columns=["sample", "predicted_doublet"])
        tbl = mod.summarise_per_sample(obs, "sample")
        assert tbl["n_cells"].sum() == len(rows)
        assert tbl["n_doublets"].sum() == sum(flag for _, flag in rows)
        assert ((tbl["doublet_rate"] >= 0) & (tbl["doublet_rate"] <= 1)).all()
        shuffled = obs.sample(frac=1.0, random_state=0)
        tbl2 = mod.summarise_per_sample(shuffled, "sample")
        pd.testing.assert_frame_equal(
            tbl.sort_values("sample").reset_index(drop=True),
            tbl2.sort_values("sample").reset_index(drop=True),
        )


# Pins the demo's outputs. If a change moves a number on purpose, run
# `uv run pytest skills/scrna-doublets/tests --inline-snapshot=fix`; the PR diff then shows what moved.

@pytest.mark.demo_snapshot
@pytest.mark.slow
def test_demo_output_matches_snapshot(tmp_path):
    from clawbio.common import demo_runner
    from inline_snapshot import snapshot

    assert demo_runner.demo_outputs("scrna-doublets", tmp_path) == snapshot({'report.md': """\
# scRNA Doublets Report

**Date**: <TIMESTAMP> UTC
**Skill**: scrna-doublets
**Version**: 0.1.0
**Mode**: demo (synthetic data)

---

## Summary

- Cells in input: **500**
- Cells scored (after pre-filter): **500**
- Predicted doublets: **25** (5.00%)
- Cells retained in `filtered.h5ad`: **475**
- Samples scored independently: **2** (`--batch-key sample`)

## Per-sample doublets

| sample | n_cells | n_doublets | doublet_rate |
|---|---|---|---|
| synthetic_sample_1 | 250 | 13 | 0.052 |
| synthetic_sample_2 | 250 | 12 | 0.048 |

![Doublet score histograms](figures/doublet_score_hist.png)

## Parameters

- Method: `scanpy.pp.scrublet` run per sample (`batch_key=sample`)
- Expected doublet rate: `scanpy default (0.05)`
- QC pre-filter: min genes per cell `0`, min cells per gene `0`
- Random state: `0`

## Outputs

- `filtered.h5ad`: doublets removed; raw counts in `X` and `layers['counts']`; `doublet_score` and `predicted_doublet` kept in `obs`
- `tables/doublets_per_sample.csv`

Scrublet scores are statistical predictions, not ground truth. Low rates on data that were already doublet-filtered upstream (for example by genotype demultiplexing) are expected.

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "scrna-doublets",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "",
  "datasets": {},
  "summary": {
    "n_cells_input": 500,
    "n_cells_scored": 500,
    "n_predicted_doublets": 25,
    "doublet_rate": 0.05,
    "n_cells_retained": 475,
    "n_samples": 2
  },
  "data": {
    "parameters": {
      "batch_key": "sample",
      "expected_doublet_rate": null,
      "min_genes": 0,
      "min_cells": 0,
      "random_state": 0
    },
    "per_sample": [
      {
        "sample": "synthetic_sample_1",
        "n_cells": 250,
        "n_doublets": 13,
        "doublet_rate": 0.052
      },
      {
        "sample": "synthetic_sample_2",
        "n_cells": 250,
        "n_doublets": 12,
        "doublet_rate": 0.048
      }
    ],
    "input_name": "demo",
    "outputs": [
      "filtered.h5ad",
      "tables/doublets_per_sample.csv",
      "figures/doublet_score_hist.png"
    ]
  }
}\
""", 'tables/doublets_per_sample.csv': """\
sample,n_cells,n_doublets,doublet_rate
synthetic_sample_1,250,13,0.052
synthetic_sample_2,250,12,0.048
"""})
