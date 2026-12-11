"""Tests for the scRNA pseudobulk skill."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

anndata = pytest.importorskip("anndata")
from hypothesis import HealthCheck, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

SKILL_DIR = Path(__file__).resolve().parent.parent
SCRIPT_PATH = SKILL_DIR / "scrna_pseudobulk.py"
REPO_ROOT = SKILL_DIR.parent.parent
BASE_ARGS = ["--sample-key", "sample", "--group-key", "cell_type", "--covariates", "donor,condition"]


def _load_module():
    spec = importlib.util.spec_from_file_location("scrna_pseudobulk_module", SCRIPT_PATH)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _run(args: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT_PATH)] + args, capture_output=True, text=True, cwd=str(REPO_ROOT))


def _make_adata(cells_per_cell=20, donors=("d1", "d2", "d3"), conditions=("ctrl", "stim"),
                cell_types=("CD14+ Monocytes", "CD4 T"), n_genes=12, counts_in_layer=True):
    rng = np.random.default_rng(0)
    rows = [{"donor": d, "condition": c, "sample": f"{d}_{c}", "cell_type": ct}
            for d in donors for c in conditions for ct in cell_types for _ in range(cells_per_cell)]
    obs = pd.DataFrame(rows)
    obs.index = [f"cell{i}" for i in range(len(obs))]
    counts = rng.poisson(3.0, size=(len(obs), n_genes)).astype(np.float32)
    var = pd.DataFrame(index=[f"G{i}" for i in range(n_genes)])
    if counts_in_layer:
        adata = anndata.AnnData(X=np.log1p(counts), obs=obs, var=var)
        adata.layers["counts"] = counts
        return adata
    return anndata.AnnData(X=counts, obs=obs, var=var)


def _agg(adata, covariates=("donor", "condition"), **kw):
    kw = {"min_cells": 1, "min_samples_per_level": 1, **kw}
    return _load_module().aggregate_pseudobulk(
        adata, sample_key=kw.pop("sample_key", "sample"), group_key="cell_type", covariates=list(covariates), **kw)


def _write(adata, tmp_path, name="in.h5ad") -> Path:
    path = tmp_path / name
    adata.write_h5ad(path)
    return path


def _without(adata, mask):
    return adata[~mask.values].copy()


class TestAggregate:
    def test_counts_are_summed_per_sample_and_group(self):
        adata = _make_adata()
        counts, meta = _agg(adata)["groups"]["CD4 T"]
        mask = (adata.obs["sample"] == "d1_ctrl") & (adata.obs["cell_type"] == "CD4 T")
        expected = np.asarray(adata.layers["counts"][mask.values].sum(0)).ravel()
        assert counts["d1_ctrl"].tolist() == expected.astype(int).tolist()
        assert counts.index.name == "gene"
        assert list(counts.columns) == meta["sample_id"].tolist()
        assert set(meta.columns) >= {"sample_id", "donor", "condition", "n_cells"}
        assert meta.set_index("sample_id").loc["d1_ctrl", "n_cells"] == 20

    @pytest.mark.parametrize("in_layer", [True, False])
    def test_layer_counts_preferred_and_X_fallback(self, in_layer):
        adata = _make_adata(counts_in_layer=in_layer)
        total = sum(c.values.sum() for c, _ in _agg(adata)["groups"].values())
        raw = adata.layers["counts"] if in_layer else adata.X
        assert total == int(np.asarray(raw).sum())

    def test_non_integer_counts_rejected(self):
        adata = _make_adata(counts_in_layer=False)
        adata.X = adata.X + 0.5
        with pytest.raises(ValueError, match="raw integer counts"):
            _agg(adata, covariates=[])

    def test_covariate_not_constant_within_sample_errors(self):
        adata = _make_adata()
        adata.obs.loc[adata.obs.index[0], "condition"] = "other"
        with pytest.raises(ValueError, match="not constant within sample"):
            _agg(adata)

    def test_missing_covariate_value_errors_naming_sample(self):
        adata = _make_adata()
        adata.obs["condition"] = adata.obs["condition"].astype(object)
        adata.obs.loc[adata.obs["sample"] == "d2_stim", "condition"] = np.nan
        with pytest.raises(ValueError, match="condition.*missing.*d2_stim"):
            _agg(adata)

    def test_min_cells_drops_and_reports(self):
        adata = _make_adata()
        few = ((adata.obs["sample"] == "d1_ctrl") & (adata.obs["cell_type"] == "CD4 T")
               & (adata.obs.groupby(["sample", "cell_type"], observed=True).cumcount() >= 5))
        result = _agg(_without(adata, few), min_cells=10)
        assert "d1_ctrl" not in result["groups"]["CD4 T"][0].columns
        assert {"group": "CD4 T", "sample": "d1_ctrl", "n_cells": 5} in result["dropped_samples"]

    def test_duplicate_gene_names_are_rejected(self):
        adata = _make_adata()
        adata.var_names = ["G0", "G0"] + list(adata.var_names[2:])
        with pytest.raises(ValueError, match="unique.*G0"):
            _agg(adata)

    def test_group_skipped_when_level_lacks_replicates(self):
        result = _agg(_make_adata(donors=("d1",)), covariates=["condition"], min_samples_per_level=2)
        assert result["groups"] == {}
        assert {s["group"] for s in result["skipped_groups"]} == {"CD14+ Monocytes", "CD4 T"}
        assert "condition=ctrl" in result["skipped_groups"][0]["reason"]

    def test_group_skipped_when_a_dataset_level_is_absent_from_the_group(self):
        adata = _make_adata()
        rare = (adata.obs["cell_type"] == "CD4 T") & (adata.obs["condition"] == "ctrl")
        result = _agg(_without(adata, rare), min_samples_per_level=2, replicate_covariates=["condition"])
        assert "CD4 T" not in result["groups"] and "CD14+ Monocytes" in result["groups"]
        assert "condition=ctrl has 0 sample(s)" in {s["group"]: s["reason"] for s in result["skipped_groups"]}["CD4 T"]

    def test_replicate_covariates_restricts_the_check(self):
        result = _agg(_make_adata(donors=("d1", "d2")), min_samples_per_level=2, replicate_covariates=["condition"])
        assert set(result["groups"]) == {"CD14+ Monocytes", "CD4 T"}

    def test_groups_selection(self):
        assert list(_agg(_make_adata(), groups=["CD4 T"])["groups"]) == ["CD4 T"]

    @pytest.mark.parametrize(
        "kw,match",
        [({"groups": ["Nope"]}, "Unknown group"), ({"sample_key": "nope"}, "not found in obs")],
    )
    def test_bad_selection_errors(self, kw, match):
        with pytest.raises(ValueError, match=match):
            _agg(_make_adata(), covariates=[], **kw)

    @pytest.mark.parametrize(
        "name,expected",
        [("CD14+ Monocytes", "CD14pos_Monocytes"), ("CD4 T", "CD4_T"), ("B", "B"),
         ("Megakaryocytes/platelets (low confidence)", "Megakaryocytes_platelets_low_confidence")],
    )
    def test_safe_names(self, name, expected):
        assert _load_module().safe_name(name) == expected

    def test_safe_name_collisions_are_made_unique(self):
        assert len(set(_load_module().unique_safe_names(["A+", "Apos", "A pos"]).values())) == 3


class TestProperties:
    @settings(max_examples=40, deadline=None, suppress_health_check=[HealthCheck.too_slow])
    @given(
        n_cells=st.integers(8, 60),
        n_genes=st.integers(1, 8),
        n_samples=st.integers(1, 4),
        n_groups=st.integers(1, 3),
        seed=st.integers(0, 10_000),
    )
    def test_totals_conserved_and_order_independent(self, n_cells, n_genes, n_samples, n_groups, seed):
        mod = _load_module()
        rng = np.random.default_rng(seed)
        counts = rng.poisson(2.0, size=(n_cells, n_genes)).astype(np.float32)
        obs = pd.DataFrame(
            {
                "sample": rng.integers(0, n_samples, n_cells).astype(str),
                "cell_type": rng.integers(0, n_groups, n_cells).astype(str),
            },
            index=[f"c{i}" for i in range(n_cells)],
        )
        adata = anndata.AnnData(X=counts.copy(), obs=obs, var=pd.DataFrame(index=[f"G{i}" for i in range(n_genes)]))
        kwargs = dict(sample_key="sample", group_key="cell_type", covariates=[], min_cells=1, min_samples_per_level=1)
        result = mod.aggregate_pseudobulk(adata, **kwargs)

        total_out = sum(int(c.values.sum()) for c, _ in result["groups"].values())
        assert total_out == int(counts.sum())
        for (grp, smp), idx in obs.groupby(["cell_type", "sample"]).indices.items():
            assert result["groups"][grp][0][smp].tolist() == counts[idx].sum(0).astype(int).tolist()
        assert all((c.values >= 0).all() for c, _ in result["groups"].values())

        perm = rng.permutation(n_cells)
        shuffled = mod.aggregate_pseudobulk(adata[perm].copy(), **kwargs)
        assert set(shuffled["groups"]) == set(result["groups"])
        for grp in result["groups"]:
            pd.testing.assert_frame_equal(result["groups"][grp][0], shuffled["groups"][grp][0])
            pd.testing.assert_frame_equal(result["groups"][grp][1], shuffled["groups"][grp][1])


@pytest.fixture(scope="module")
def demo_out(tmp_path_factory):
    out = tmp_path_factory.mktemp("demo") / "o"
    before = {p for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts}
    proc = _run(["--demo", "--output", str(out)])
    assert proc.returncode == 0, proc.stderr
    after = {p for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts}
    assert before == after, "demo run wrote outside --output"
    return out


def _parse_output_contract(skill_md: Path) -> list[str]:
    text = skill_md.read_text(encoding="utf-8")
    m = re.search(r"##\s*Output Structure\s*\n+```[^\n]*\n(.*?)\n```", text, re.S)
    if not m:
        return []
    files, parents = [], {}
    for raw in m.group(1).splitlines():
        entry, _, comment = raw.partition(" #")
        prefix, name = re.match(r"^([\s│├└─]*)(.*)$", entry).groups()
        name, depth = name.strip(), len(prefix) // 4
        if not name or depth == 0:
            continue
        if name.endswith("/"):
            parents = {d: p for d, p in parents.items() if d < depth} | {depth: name.rstrip("/")}
            continue
        if "optional" in comment.lower() or "<" in name:
            continue
        files.append("/".join([parents[d] for d in sorted(parents) if d < depth] + [name]))
    return files


@pytest.mark.slow
class TestCli:
    def test_demo_writes_documented_outputs(self, demo_out):
        promised = _parse_output_contract(SKILL_DIR / "SKILL.md")
        assert promised, "SKILL.md Output Structure must be parseable"
        assert not [p for p in promised if not (demo_out / p).exists()]
        assert list((demo_out / "pseudobulk").glob("*_counts.csv"))

    def test_output_matches_rnaseq_contract(self, demo_out):
        counts_path = sorted((demo_out / "pseudobulk").glob("*_counts.csv"))[0]
        counts = pd.read_csv(counts_path)
        meta = pd.read_csv(counts_path.with_name(counts_path.name.replace("_counts", "_metadata")))
        assert counts.columns[0] == "gene"
        assert list(counts.columns[1:]) == meta["sample_id"].tolist()
        assert (counts.iloc[:, 1:].dtypes == np.int64).all()

    def test_report_lists_rnaseq_command_with_formula_and_contrast(self, demo_out):
        report = (demo_out / "report.md").read_text(encoding="utf-8")
        assert "clawbio.py run rnaseq" in report
        assert '--formula "~ donor + condition"' in report
        assert '--contrast "condition,stim,ctrl"' in report

    def test_checksums_relative_to_output_dir(self, demo_out):
        lines = (demo_out / "reproducibility" / "checksums.sha256").read_text().strip().splitlines()
        assert lines
        assert all((demo_out / line.split("  ", 1)[1]).exists() for line in lines)

    def test_real_run_summary_and_no_absolute_paths(self, tmp_path):
        path = _write(_make_adata(), tmp_path)
        out = tmp_path / "out"
        proc = _run(["--input", str(path), "--output", str(out)] + BASE_ARGS + ["--min-cells", "10"])
        assert proc.returncode == 0, proc.stderr
        assert "not applied" not in proc.stderr  # covariates given, so no replicate-check warning
        summary = pd.read_csv(out / "tables" / "pseudobulk_summary.csv")
        assert set(summary["cell_type"]) == {"CD14+ Monocytes", "CD4 T"}
        assert (out / "pseudobulk" / "CD14pos_Monocytes_counts.csv").exists()
        assert json.loads((out / "result.json").read_text(encoding="utf-8"))["skill"] == "scrna-pseudobulk"
        for rel in ("report.md", "result.json"):
            text = (out / rel).read_text(encoding="utf-8").replace("\\\\", "/").replace("\\", "/")
            assert str(tmp_path).replace("\\", "/") not in text

    def test_contrast_factor_sets_default_replicate_check(self, tmp_path):
        adata = _make_adata()
        path = _write(_without(adata, (adata.obs["sample"] == "d3_ctrl") & (adata.obs["cell_type"] == "CD4 T")), tmp_path)
        base = ["--input", str(path)] + BASE_ARGS + ["--min-cells", "10"]

        no_contrast = tmp_path / "no_contrast"
        assert _run(base + ["--output", str(no_contrast)]).returncode == 0
        assert not (no_contrast / "pseudobulk" / "CD4_T_counts.csv").exists()
        skipped = json.loads((no_contrast / "result.json").read_text(encoding="utf-8"))["data"]["skipped_groups"]
        assert any(s["group"] == "CD4 T" and "donor=d3" in s["reason"] for s in skipped)

        with_contrast = tmp_path / "with_contrast"
        assert _run(base + ["--output", str(with_contrast), "--contrast", "condition,stim,ctrl"]).returncode == 0
        assert (with_contrast / "pseudobulk" / "CD4_T_counts.csv").exists()

    def test_default_check_that_skips_cell_types_warns_and_names_contrast(self, tmp_path):
        adata = _make_adata()
        path = _write(_without(adata, (adata.obs["sample"] == "d3_ctrl") & (adata.obs["cell_type"] == "CD4 T")), tmp_path)
        out = tmp_path / "out"
        proc = _run(["--input", str(path), "--output", str(out)] + BASE_ARGS + ["--min-cells", "10"])
        assert proc.returncode == 0 and "--contrast" in proc.stderr
        assert "--contrast" in (out / "report.md").read_text(encoding="utf-8").split("## Skipped cell types")[1].split("## Dropped")[0]

    def test_no_covariates_warns_that_min_samples_per_level_is_not_applied(self, tmp_path):
        path = _write(_make_adata(donors=("d1",), conditions=("ctrl",)), tmp_path)  # one sample per cell type
        out = tmp_path / "out"
        proc = _run(["--input", str(path), "--output", str(out), "--sample-key", "sample", "--group-key", "cell_type",
                     "--min-cells", "10"])
        assert proc.returncode == 0, proc.stderr
        assert (out / "pseudobulk" / "CD4_T_counts.csv").exists()  # nothing to check replicates against
        assert "min-samples-per-level" in proc.stderr
        assert "min-samples-per-level" in (out / "report.md").read_text(encoding="utf-8").split("## Skipped cell types")[1].split("## Dropped")[0]

    def test_non_constant_covariate_exits_nonzero(self, tmp_path):
        adata = _make_adata()
        adata.obs.loc[adata.obs.index[0], "donor"] = "zzz"
        proc = _run(["--input", str(_write(adata, tmp_path)), "--output", str(tmp_path / "o")] + BASE_ARGS)
        assert proc.returncode != 0
        assert "not constant within sample" in (proc.stderr + proc.stdout)

    def test_refuses_non_empty_output_dir(self, tmp_path):
        out = tmp_path / "o"
        out.mkdir()
        (out / "keep.txt").write_text("x")
        assert _run(["--demo", "--output", str(out)]).returncode != 0
        assert (out / "keep.txt").exists()

    def test_requires_input_or_demo(self, tmp_path):
        assert _run(["--output", str(tmp_path / "o")]).returncode != 0


# Pins the demo's outputs. If a change moves a number on purpose, run
# `uv run pytest skills/scrna-pseudobulk/tests --inline-snapshot=fix`; the PR diff then shows what moved.
# Per-cell-type CSVs and the report body (which embeds the input path and timestamp-free text) are pinned by
# sha256; the contract tests above check their shape and content.

def test_cli_entry_has_long_timeout_and_catalog_lists_rnaseq_handoff():
    from clawbio import cli

    assert cli.SKILLS["scrna-pseudobulk"]["default_timeout_seconds"] >= 1800  # 300 s default is too short for big h5ad
    catalog = json.loads((REPO_ROOT / "skills" / "catalog.json").read_text(encoding="utf-8"))
    entry = next(s for s in catalog["skills"] if s["name"] == "scrna-pseudobulk")
    assert "rnaseq-de" in entry["chaining_partners"]


@pytest.mark.demo_snapshot
@pytest.mark.slow
def test_demo_output_matches_snapshot(tmp_path):
    from clawbio.common import demo_runner
    from inline_snapshot import snapshot

    outputs = demo_runner.demo_outputs("scrna-pseudobulk", tmp_path)
    sha = lambda text: hashlib.sha256(text.encode()).hexdigest()  # noqa: E731
    pinned = {k: sha(v) if k.startswith("pseudobulk/") else v for k, v in outputs.items()}
    pinned["report.md"] = sha(outputs["report.md"].split("---", 2)[1])
    pinned["result.json"] = {k: json.loads(outputs["result.json"])[k] for k in ("summary", "input_checksum")}
    assert pinned == snapshot({'pseudobulk/synthetic_Monocytes_counts.csv': 'ac04cebe34eca08ebf101ccc0086bbf6c4ddc9badab8aa4d8a6d20d553d3e0dc', 'pseudobulk/synthetic_Monocytes_metadata.csv': '4fc517968b0d8ea383d8771a9e10092ea2f31b761b43affdd0393d124d258078', 'pseudobulk/synthetic_T_cells_counts.csv': '6ede813912685d40f4f09e92dc2cd44789c695a7bb65cbc1a17efea3ce6d145a', 'pseudobulk/synthetic_T_cells_metadata.csv': 'c194df2bd140f56cc0337f1d98f95e7053938b4d9bf9e4edea644266d2470f7e', 'report.md': '6afa04364989dfc75ade3b1a638aa900a448beb027c04f8355fa3a4ffb7a0519', 'result.json': {'summary': {'n_cell_types_written': 2, 'n_cell_types_skipped': 1, 'n_dropped_samples': 8}, 'input_checksum': 'sha256:dcf736b9ea023ded35d1ee75e9df9a60283a3606b65340f68557f0634f2cd6a3'}, 'tables/pseudobulk_summary.csv': """\
cell_type,safe_name,n_samples,n_genes,total_cells,n_cells_per_sample
synthetic Monocytes,synthetic_Monocytes,8,43,360,d1_ctrl=45;d1_stim=45;d2_ctrl=45;d2_stim=45;d3_ctrl=45;d3_stim=45;d4_ctrl=45;d4_stim=45
synthetic T cells,synthetic_T_cells,8,43,400,d1_ctrl=50;d1_stim=50;d2_ctrl=50;d2_stim=50;d3_ctrl=50;d3_stim=50;d4_ctrl=50;d4_stim=50
"""})
