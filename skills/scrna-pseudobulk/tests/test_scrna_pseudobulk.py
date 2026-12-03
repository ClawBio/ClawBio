"""Tests for the scRNA pseudobulk skill."""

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

anndata = pytest.importorskip("anndata")
from hypothesis import HealthCheck, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

SKILL_DIR = Path(__file__).resolve().parent.parent
SCRIPT_PATH = SKILL_DIR / "scrna_pseudobulk.py"
REPO_ROOT = SKILL_DIR.parent.parent


def _load_module():
    spec = importlib.util.spec_from_file_location("scrna_pseudobulk_module", SCRIPT_PATH)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _run(args: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT_PATH)] + args,
        capture_output=True,
        text=True,
        cwd=str(REPO_ROOT),
    )


def _make_adata(
    cells_per_cell=20,
    donors=("d1", "d2", "d3"),
    conditions=("ctrl", "stim"),
    cell_types=("CD14+ Monocytes", "CD4 T"),
    n_genes=12,
    seed=0,
    counts_in_layer=True,
):
    rng = np.random.default_rng(seed)
    rows = []
    for d in donors:
        for c in conditions:
            for ct in cell_types:
                for _ in range(cells_per_cell):
                    rows.append({"donor": d, "condition": c, "sample": f"{d}_{c}", "cell_type": ct})
    obs = pd.DataFrame(rows)
    obs.index = [f"cell{i}" for i in range(len(obs))]
    counts = rng.poisson(3.0, size=(len(obs), n_genes)).astype(np.float32)
    var = pd.DataFrame(index=[f"G{i}" for i in range(n_genes)])
    if counts_in_layer:
        adata = anndata.AnnData(X=np.log1p(counts), obs=obs, var=var)
        adata.layers["counts"] = counts
    else:
        adata = anndata.AnnData(X=counts, obs=obs, var=var)
    return adata


def _write(adata, tmp_path, name="in.h5ad") -> Path:
    path = tmp_path / name
    adata.write_h5ad(path)
    return path


BASE_ARGS = ["--sample-key", "sample", "--group-key", "cell_type", "--covariates", "donor,condition"]


class TestAggregate:
    def test_counts_are_summed_per_sample_and_group(self):
        mod = _load_module()
        adata = _make_adata()
        result = mod.aggregate_pseudobulk(
            adata, sample_key="sample", group_key="cell_type", covariates=["donor", "condition"],
            min_cells=1, min_samples_per_level=1,
        )
        counts, meta = result["groups"]["CD4 T"]
        mask = (adata.obs["sample"] == "d1_ctrl") & (adata.obs["cell_type"] == "CD4 T")
        expected = np.asarray(adata.layers["counts"][mask.values].sum(0)).ravel()
        assert counts["d1_ctrl"].tolist() == expected.astype(int).tolist()
        assert counts.index.name == "gene"
        assert list(counts.columns) == meta["sample_id"].tolist()
        assert set(meta.columns) >= {"sample_id", "donor", "condition", "n_cells"}
        assert meta.set_index("sample_id").loc["d1_ctrl", "n_cells"] == 20

    def test_layer_counts_preferred_over_X(self):
        mod = _load_module()
        adata = _make_adata(counts_in_layer=True)
        result = mod.aggregate_pseudobulk(
            adata, sample_key="sample", group_key="cell_type", covariates=["donor", "condition"],
            min_cells=1, min_samples_per_level=1,
        )
        total = sum(c.values.sum() for c, _ in result["groups"].values())
        assert total == int(np.asarray(adata.layers["counts"]).sum())

    def test_falls_back_to_X_when_no_counts_layer(self):
        mod = _load_module()
        adata = _make_adata(counts_in_layer=False)
        result = mod.aggregate_pseudobulk(
            adata, sample_key="sample", group_key="cell_type", covariates=["donor", "condition"],
            min_cells=1, min_samples_per_level=1,
        )
        total = sum(c.values.sum() for c, _ in result["groups"].values())
        assert total == int(np.asarray(adata.X).sum())

    def test_non_integer_counts_rejected(self):
        mod = _load_module()
        adata = _make_adata(counts_in_layer=False)
        adata.X = adata.X + 0.5
        with pytest.raises(ValueError, match="raw integer counts"):
            mod.aggregate_pseudobulk(
                adata, sample_key="sample", group_key="cell_type", covariates=[],
                min_cells=1, min_samples_per_level=1,
            )

    def test_covariate_not_constant_within_sample_errors(self):
        mod = _load_module()
        adata = _make_adata()
        adata.obs.loc[adata.obs.index[0], "condition"] = "other"
        with pytest.raises(ValueError, match="not constant within sample"):
            mod.aggregate_pseudobulk(
                adata, sample_key="sample", group_key="cell_type", covariates=["donor", "condition"],
                min_cells=1, min_samples_per_level=1,
            )

    def test_min_cells_drops_and_reports(self):
        mod = _load_module()
        adata = _make_adata(cells_per_cell=20)
        keep = ~((adata.obs["sample"] == "d1_ctrl") & (adata.obs["cell_type"] == "CD4 T")
                 & (adata.obs.groupby(["sample", "cell_type"], observed=True).cumcount() >= 5))
        adata = adata[keep.values].copy()
        result = mod.aggregate_pseudobulk(
            adata, sample_key="sample", group_key="cell_type", covariates=["donor", "condition"],
            min_cells=10, min_samples_per_level=1,
        )
        counts, _ = result["groups"]["CD4 T"]
        assert "d1_ctrl" not in counts.columns
        assert {"group": "CD4 T", "sample": "d1_ctrl", "n_cells": 5} in result["dropped_samples"]

    def test_group_skipped_when_level_lacks_replicates(self):
        mod = _load_module()
        adata = _make_adata(donors=("d1",), cells_per_cell=20)
        result = mod.aggregate_pseudobulk(
            adata, sample_key="sample", group_key="cell_type", covariates=["condition"],
            min_cells=1, min_samples_per_level=2,
        )
        assert result["groups"] == {}
        assert {s["group"] for s in result["skipped_groups"]} == {"CD14+ Monocytes", "CD4 T"}
        assert "condition=ctrl" in result["skipped_groups"][0]["reason"]

    def test_group_skipped_when_a_dataset_level_is_absent_from_the_group(self):
        mod = _load_module()
        adata = _make_adata(cells_per_cell=20)
        rare = (adata.obs["cell_type"] == "CD4 T") & (adata.obs["condition"] == "ctrl")
        adata = adata[~rare.values].copy()
        result = mod.aggregate_pseudobulk(
            adata, sample_key="sample", group_key="cell_type", covariates=["donor", "condition"],
            min_cells=1, min_samples_per_level=2, replicate_covariates=["condition"],
        )
        assert "CD4 T" not in result["groups"]
        reasons = {s["group"]: s["reason"] for s in result["skipped_groups"]}
        assert "condition=ctrl has 0 sample(s)" in reasons["CD4 T"]
        assert "CD14+ Monocytes" in result["groups"]

    def test_replicate_covariates_restricts_the_check(self):
        mod = _load_module()
        adata = _make_adata(donors=("d1", "d2"), cells_per_cell=20)
        result = mod.aggregate_pseudobulk(
            adata, sample_key="sample", group_key="cell_type", covariates=["donor", "condition"],
            min_cells=1, min_samples_per_level=2, replicate_covariates=["condition"],
        )
        assert set(result["groups"]) == {"CD14+ Monocytes", "CD4 T"}

    def test_groups_selection_and_unknown_group(self):
        mod = _load_module()
        adata = _make_adata()
        result = mod.aggregate_pseudobulk(
            adata, sample_key="sample", group_key="cell_type", covariates=["donor", "condition"],
            min_cells=1, min_samples_per_level=1, groups=["CD4 T"],
        )
        assert list(result["groups"]) == ["CD4 T"]
        with pytest.raises(ValueError, match="Unknown group"):
            mod.aggregate_pseudobulk(
                adata, sample_key="sample", group_key="cell_type", covariates=[],
                min_cells=1, min_samples_per_level=1, groups=["Nope"],
            )

    def test_missing_column_errors(self):
        mod = _load_module()
        adata = _make_adata()
        with pytest.raises(ValueError, match="not found in obs"):
            mod.aggregate_pseudobulk(
                adata, sample_key="nope", group_key="cell_type", covariates=[],
                min_cells=1, min_samples_per_level=1,
            )

    @pytest.mark.parametrize(
        "name,expected",
        [("CD14+ Monocytes", "CD14pos_Monocytes"), ("CD4 T", "CD4_T"), ("B", "B"),
         ("Megakaryocytes/platelets (low confidence)", "Megakaryocytes_platelets_low_confidence")],
    )
    def test_safe_names(self, name, expected):
        assert _load_module().safe_name(name) == expected

    def test_safe_name_collisions_are_made_unique(self):
        mod = _load_module()
        names = mod.unique_safe_names(["A+", "Apos", "A pos"])
        assert len(set(names.values())) == 3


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


class TestCli:
    @pytest.mark.slow
    def test_demo_runs_and_writes_documented_outputs(self, tmp_path):
        out = tmp_path / "demo"
        proc = _run(["--demo", "--output", str(out)])
        assert proc.returncode == 0, proc.stderr
        for rel in ("report.md", "result.json", "tables/pseudobulk_summary.csv",
                    "reproducibility/commands.sh", "reproducibility/environment.yml",
                    "reproducibility/checksums.sha256"):
            assert (out / rel).exists(), rel
        assert list((out / "pseudobulk").glob("*_counts.csv"))
        assert list((out / "pseudobulk").glob("*_metadata.csv"))

    @pytest.mark.slow
    def test_output_matches_rnaseq_contract(self, tmp_path):
        out = tmp_path / "demo"
        assert _run(["--demo", "--output", str(out)]).returncode == 0
        counts_path = sorted((out / "pseudobulk").glob("*_counts.csv"))[0]
        meta_path = counts_path.with_name(counts_path.name.replace("_counts", "_metadata"))
        counts = pd.read_csv(counts_path)
        meta = pd.read_csv(meta_path)
        assert counts.columns[0] == "gene"
        assert list(counts.columns[1:]) == meta["sample_id"].tolist()
        assert (counts.iloc[:, 1:].dtypes == np.int64).all()

    @pytest.mark.slow
    def test_report_lists_rnaseq_command_with_formula_and_contrast(self, tmp_path):
        out = tmp_path / "demo"
        proc = _run(["--demo", "--output", str(out), "--design-formula", "~ donor + condition",
                     "--contrast", "condition,stim,ctrl"])
        assert proc.returncode == 0, proc.stderr
        report = (out / "report.md").read_text(encoding="utf-8")
        assert "clawbio.py run rnaseq" in report
        assert '--formula "~ donor + condition"' in report
        assert '--contrast "condition,stim,ctrl"' in report

    @pytest.mark.slow
    def test_real_run_summary_and_drops(self, tmp_path):
        adata = _make_adata(cells_per_cell=20)
        path = _write(adata, tmp_path)
        out = tmp_path / "out"
        proc = _run(["--input", str(path), "--output", str(out)] + BASE_ARGS + ["--min-cells", "10"])
        assert proc.returncode == 0, proc.stderr
        summary = pd.read_csv(out / "tables" / "pseudobulk_summary.csv")
        assert set(summary.columns) >= {"cell_type", "n_samples", "n_cells_per_sample"}
        assert set(summary["cell_type"]) == {"CD14+ Monocytes", "CD4 T"}
        assert (out / "pseudobulk" / "CD14pos_Monocytes_counts.csv").exists()
        result = json.loads((out / "result.json").read_text(encoding="utf-8"))
        assert result["skill"] == "scrna-pseudobulk"

    @pytest.mark.slow
    def test_contrast_factor_sets_default_replicate_check(self, tmp_path):
        adata = _make_adata(cells_per_cell=20)
        drop = (adata.obs["sample"] == "d3_ctrl") & (adata.obs["cell_type"] == "CD4 T")
        path = _write(adata[~drop.values].copy(), tmp_path)

        no_contrast = tmp_path / "no_contrast"
        proc = _run(["--input", str(path), "--output", str(no_contrast)] + BASE_ARGS + ["--min-cells", "10"])
        assert proc.returncode == 0, proc.stderr
        assert not (no_contrast / "pseudobulk" / "CD4_T_counts.csv").exists()
        skipped = json.loads((no_contrast / "result.json").read_text(encoding="utf-8"))["data"]["skipped_groups"]
        assert any(s["group"] == "CD4 T" and "donor=d3" in s["reason"] for s in skipped)

        with_contrast = tmp_path / "with_contrast"
        proc = _run(["--input", str(path), "--output", str(with_contrast)] + BASE_ARGS
                    + ["--min-cells", "10", "--contrast", "condition,stim,ctrl"])
        assert proc.returncode == 0, proc.stderr
        assert (with_contrast / "pseudobulk" / "CD4_T_counts.csv").exists()
        assert "condition" in (with_contrast / "report.md").read_text(encoding="utf-8")

    @pytest.mark.slow
    def test_no_absolute_input_path_in_report_or_result(self, tmp_path):
        adata = _make_adata()
        path = _write(adata, tmp_path)
        out = tmp_path / "out"
        assert _run(["--input", str(path), "--output", str(out)] + BASE_ARGS).returncode == 0
        for rel in ("report.md", "result.json"):
            text = (out / rel).read_text(encoding="utf-8")
            assert str(tmp_path) not in text
            assert str(tmp_path).replace("\\", "/") not in text.replace("\\\\", "/")

    @pytest.mark.slow
    def test_non_constant_covariate_exits_nonzero(self, tmp_path):
        adata = _make_adata()
        adata.obs.loc[adata.obs.index[0], "donor"] = "zzz"
        path = _write(adata, tmp_path)
        proc = _run(["--input", str(path), "--output", str(tmp_path / "o")] + BASE_ARGS)
        assert proc.returncode != 0
        assert "not constant within sample" in (proc.stderr + proc.stdout)

    @pytest.mark.slow
    def test_refuses_non_empty_output_dir(self, tmp_path):
        out = tmp_path / "o"
        out.mkdir()
        (out / "keep.txt").write_text("x")
        proc = _run(["--demo", "--output", str(out)])
        assert proc.returncode != 0
        assert (out / "keep.txt").exists()

    @pytest.mark.slow
    def test_requires_input_or_demo(self, tmp_path):
        proc = _run(["--output", str(tmp_path / "o")])
        assert proc.returncode != 0

    @pytest.mark.slow
    def test_writes_only_under_output(self, tmp_path):
        before = {p for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts}
        assert _run(["--demo", "--output", str(tmp_path / "o")]).returncode == 0
        after = {p for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts}
        assert before == after

    @pytest.mark.slow
    def test_checksums_relative_to_output_dir(self, tmp_path):
        out = tmp_path / "o"
        assert _run(["--demo", "--output", str(out)]).returncode == 0
        lines = (out / "reproducibility" / "checksums.sha256").read_text().strip().splitlines()
        assert lines
        for line in lines:
            label = line.split("  ", 1)[1]
            assert (out / label).exists(), label


def _parse_output_contract(skill_md: Path) -> list[str]:
    text = skill_md.read_text(encoding="utf-8")
    m = re.search(r"##\s*Output Structure\s*\n+```[^\n]*\n(.*?)\n```", text, re.S)
    if not m:
        return []
    files, parents = [], {}
    for raw in m.group(1).splitlines():
        if not raw.strip():
            continue
        entry, _, comment = raw.partition(" #")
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
        if "optional" in comment.lower() or "<" in name:
            continue
        files.append("/".join([parents[d] for d in sorted(parents) if d < depth] + [name]))
    return files


class TestOutputContract:
    @pytest.mark.slow
    def test_documented_outputs_are_produced(self, tmp_path):
        promised = _parse_output_contract(SKILL_DIR / "SKILL.md")
        assert promised, "SKILL.md Output Structure must be parseable"
        assert _run(["--demo", "--output", str(tmp_path / "o")]).returncode == 0
        missing = [p for p in promised if not (tmp_path / "o" / p).exists()]
        assert not missing, missing


# Pins the demo's outputs. If a change moves a number on purpose, run
# `uv run pytest skills/scrna-pseudobulk/tests --inline-snapshot=fix`; the PR diff then shows what moved.

@pytest.mark.demo_snapshot
@pytest.mark.slow
def test_demo_output_matches_snapshot(tmp_path):
    from clawbio.common import demo_runner
    from inline_snapshot import snapshot

    assert demo_runner.demo_outputs("scrna-pseudobulk", tmp_path) == snapshot({'pseudobulk/synthetic_Monocytes_counts.csv': """\
gene,d1_ctrl,d1_stim,d2_ctrl,d2_stim,d3_ctrl,d3_stim,d4_ctrl,d4_stim
GENE00,174,155,137,161,121,150,160,150
GENE01,116,130,106,118,103,110,123,136
GENE02,92,97,112,95,105,71,114,102
GENE03,162,167,149,153,155,125,158,158
GENE04,102,115,87,101,93,105,98,91
GENE05,211,268,193,221,185,213,201,199
GENE06,162,176,158,144,164,154,168,179
GENE07,154,148,147,143,135,136,131,152
GENE08,54,42,40,34,38,49,27,57
GENE09,21,25,26,22,15,16,24,20
GENE10,35,47,39,38,48,46,46,40
GENE11,175,159,168,167,158,128,185,169
GENE12,149,160,139,132,159,114,135,139
GENE13,32,40,28,19,35,36,32,31
GENE14,177,165,156,157,167,125,145,189
GENE15,79,88,81,77,67,80,49,68
GENE16,70,78,81,81,73,75,75,77
GENE17,272,243,298,275,247,268,270,273
GENE18,143,144,144,143,107,135,161,146
GENE19,167,163,167,141,165,151,129,171
GENE20,161,146,146,145,127,140,158,139
GENE21,26,32,37,30,25,35,32,21
GENE22,136,157,147,176,153,183,184,172
GENE23,539,518,527,505,510,470,493,550
GENE24,51,45,52,55,47,39,44,48
GENE25,244,228,198,215,204,246,184,238
GENE26,251,232,254,258,215,209,248,233
GENE27,256,243,277,241,242,237,227,230
GENE28,66,94,85,94,60,99,71,60
GENE29,95,139,98,98,99,86,108,95
GENE30,42,62,49,47,50,46,53,56
GENE31,134,132,137,126,116,121,120,141
GENE32,365,354,322,306,282,322,336,317
GENE33,77,87,76,93,68,70,68,71
GENE34,6,28,17,16,27,19,14,16
GENE35,143,159,145,144,118,119,146,129
GENE36,243,261,233,261,217,225,253,231
GENE37,122,107,109,121,97,98,112,115
GENE38,439,410,418,399,386,353,393,370
GENE39,137,116,116,104,108,107,123,96
ISG15,115,1653,133,1657,124,1456,136,1608
IFIT1,47,555,40,567,43,474,50,531
MX1,36,566,42,541,37,514,44,496
""", 'pseudobulk/synthetic_Monocytes_metadata.csv': """\
sample_id,donor,condition,n_cells
d1_ctrl,d1,ctrl,45
d1_stim,d1,stim,45
d2_ctrl,d2,ctrl,45
d2_stim,d2,stim,45
d3_ctrl,d3,ctrl,45
d3_stim,d3,stim,45
d4_ctrl,d4,ctrl,45
d4_stim,d4,stim,45
""", 'pseudobulk/synthetic_T_cells_counts.csv': """\
gene,d1_ctrl,d1_stim,d2_ctrl,d2_stim,d3_ctrl,d3_stim,d4_ctrl,d4_stim
GENE00,170,147,142,168,116,123,167,148
GENE01,59,57,58,59,61,58,59,53
GENE02,132,114,145,118,95,103,115,95
GENE03,272,268,282,253,227,228,252,247
GENE04,257,264,278,283,268,224,286,283
GENE05,374,335,390,331,314,339,319,332
GENE06,252,229,242,256,224,235,247,266
GENE07,218,228,206,218,195,180,218,217
GENE08,22,22,15,21,16,9,14,15
GENE09,84,80,80,78,77,74,76,72
GENE10,719,654,624,710,584,561,676,617
GENE11,122,108,102,112,91,86,117,78
GENE12,233,235,253,243,218,199,255,217
GENE13,149,141,133,130,137,121,144,144
GENE14,267,237,241,235,246,214,249,241
GENE15,163,169,147,187,129,144,148,154
GENE16,65,72,77,68,53,53,55,49
GENE17,76,67,66,88,74,69,83,64
GENE18,179,183,191,215,196,198,180,200
GENE19,120,103,105,113,97,97,90,114
GENE20,23,27,25,20,11,12,17,25
GENE21,209,212,240,228,228,197,221,245
GENE22,325,326,290,311,243,253,304,305
GENE23,273,299,294,268,264,250,283,276
GENE24,299,308,288,287,252,290,275,277
GENE25,32,37,51,27,23,46,37,27
GENE26,432,463,459,461,364,424,433,447
GENE27,138,119,146,127,126,118,140,121
GENE28,69,65,64,69,63,64,77,70
GENE29,107,107,127,116,88,83,115,87
GENE30,88,89,84,98,59,78,65,63
GENE31,57,61,46,44,34,43,47,53
GENE32,146,142,163,155,130,143,146,124
GENE33,180,176,177,178,163,143,167,167
GENE34,117,121,137,114,96,116,130,148
GENE35,165,177,163,177,155,176,160,166
GENE36,136,127,139,114,124,127,122,130
GENE37,85,85,98,89,74,55,67,78
GENE38,109,100,97,79,77,92,91,105
GENE39,217,219,209,254,183,208,203,217
ISG15,95,1262,90,1148,94,1050,92,1118
IFIT1,45,571,45,596,36,535,44,559
MX1,60,610,50,617,50,493,48,602
""", 'pseudobulk/synthetic_T_cells_metadata.csv': """\
sample_id,donor,condition,n_cells
d1_ctrl,d1,ctrl,50
d1_stim,d1,stim,50
d2_ctrl,d2,ctrl,50
d2_stim,d2,stim,50
d3_ctrl,d3,ctrl,50
d3_stim,d3,stim,50
d4_ctrl,d4,ctrl,50
d4_stim,d4,stim,50
""", 'report.md': """\
# scRNA Pseudobulk Report

**Date**: <TIMESTAMP> UTC
**Skill**: scrna-pseudobulk
**Version**: 0.1.0
**Mode**: demo
**Input**: demo_synthetic_cells.h5ad
**Input files**:
- `demo_synthetic_cells.h5ad`: `dcf736b9ea023ded35d1ee75e9df9a60283a3606b65340f68557f0634f2cd6a3`

---
## Summary

- Cells in input: **824**
- Sample key: `sample`; group key: `cell_type`; covariates: `donor,condition`
- `--min-cells` 30; `--min-samples-per-level` 2
- Cell types written: **2**; skipped: **1**; sample x cell type combinations dropped: **8**

## Pseudobulk matrices

| Cell type | Samples | Cells | Files |
|---|---|---|---|
| synthetic Monocytes | 8 | 360 | `pseudobulk/synthetic_Monocytes_counts.csv`, `pseudobulk/synthetic_Monocytes_metadata.csv` |
| synthetic T cells | 8 | 400 | `pseudobulk/synthetic_T_cells_counts.csv`, `pseudobulk/synthetic_T_cells_metadata.csv` |

## Skipped cell types

- **synthetic Rare DC**: no sample reached --min-cells 30

## Dropped sample x cell type combinations (below --min-cells)

- synthetic Rare DC / d1_ctrl: 8 cells
- synthetic Rare DC / d1_stim: 8 cells
- synthetic Rare DC / d2_ctrl: 8 cells
- synthetic Rare DC / d2_stim: 8 cells
- synthetic Rare DC / d3_ctrl: 8 cells
- synthetic Rare DC / d3_stim: 8 cells
- synthetic Rare DC / d4_ctrl: 8 cells
- synthetic Rare DC / d4_stim: 8 cells

## Next step: differential expression with the `rnaseq` skill

Set `OUT` to this output directory (absolute path) and `DE_OUT` to a new folder, then run from the ClawBio repo root:

```bash
uv run python clawbio.py run rnaseq --input "$OUT/pseudobulk/synthetic_Monocytes_counts.csv,$OUT/pseudobulk/synthetic_Monocytes_metadata.csv" --output "$DE_OUT/synthetic_Monocytes" --formula "~ donor + condition" --contrast "condition,stim,ctrl" --timeout 3600
uv run python clawbio.py run rnaseq --input "$OUT/pseudobulk/synthetic_T_cells_counts.csv,$OUT/pseudobulk/synthetic_T_cells_metadata.csv" --output "$DE_OUT/synthetic_T_cells" --formula "~ donor + condition" --contrast "condition,stim,ctrl" --timeout 3600
```

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "scrna-pseudobulk",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:dcf736b9ea023ded35d1ee75e9df9a60283a3606b65340f68557f0634f2cd6a3",
  "datasets": {},
  "summary": {
    "n_cell_types_written": 2,
    "n_cell_types_skipped": 1,
    "n_dropped_samples": 8
  },
  "data": {
    "input": "demo_synthetic_cells.h5ad",
    "sample_key": "sample",
    "group_key": "cell_type",
    "covariates": [
      "donor",
      "condition"
    ],
    "min_cells": 30,
    "min_samples_per_level": 2,
    "cell_types": [
      {
        "cell_type": "synthetic Monocytes",
        "safe_name": "synthetic_Monocytes",
        "n_samples": 8,
        "n_genes": 43,
        "total_cells": 360,
        "n_cells_per_sample": "d1_ctrl=45;d1_stim=45;d2_ctrl=45;d2_stim=45;d3_ctrl=45;d3_stim=45;d4_ctrl=45;d4_stim=45"
      },
      {
        "cell_type": "synthetic T cells",
        "safe_name": "synthetic_T_cells",
        "n_samples": 8,
        "n_genes": 43,
        "total_cells": 400,
        "n_cells_per_sample": "d1_ctrl=50;d1_stim=50;d2_ctrl=50;d2_stim=50;d3_ctrl=50;d3_stim=50;d4_ctrl=50;d4_stim=50"
      }
    ],
    "skipped_groups": [
      {
        "group": "synthetic Rare DC",
        "reason": "no sample reached --min-cells 30"
      }
    ],
    "dropped_samples": [
      {
        "group": "synthetic Rare DC",
        "sample": "d1_ctrl",
        "n_cells": 8
      },
      {
        "group": "synthetic Rare DC",
        "sample": "d1_stim",
        "n_cells": 8
      },
      {
        "group": "synthetic Rare DC",
        "sample": "d2_ctrl",
        "n_cells": 8
      },
      {
        "group": "synthetic Rare DC",
        "sample": "d2_stim",
        "n_cells": 8
      },
      {
        "group": "synthetic Rare DC",
        "sample": "d3_ctrl",
        "n_cells": 8
      },
      {
        "group": "synthetic Rare DC",
        "sample": "d3_stim",
        "n_cells": 8
      },
      {
        "group": "synthetic Rare DC",
        "sample": "d4_ctrl",
        "n_cells": 8
      },
      {
        "group": "synthetic Rare DC",
        "sample": "d4_stim",
        "n_cells": 8
      }
    ],
    "rnaseq_commands": {
      "synthetic Monocytes": "uv run python clawbio.py run rnaseq --input \\"$OUT/pseudobulk/synthetic_Monocytes_counts.csv,$OUT/pseudobulk/synthetic_Monocytes_metadata.csv\\" --output \\"$DE_OUT/synthetic_Monocytes\\" --formula \\"~ donor + condition\\" --contrast \\"condition,stim,ctrl\\" --timeout 3600",
      "synthetic T cells": "uv run python clawbio.py run rnaseq --input \\"$OUT/pseudobulk/synthetic_T_cells_counts.csv,$OUT/pseudobulk/synthetic_T_cells_metadata.csv\\" --output \\"$DE_OUT/synthetic_T_cells\\" --formula \\"~ donor + condition\\" --contrast \\"condition,stim,ctrl\\" --timeout 3600"
    },
    "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
  }
}\
""", 'tables/pseudobulk_summary.csv': """\
cell_type,safe_name,n_samples,n_genes,total_cells,n_cells_per_sample
synthetic Monocytes,synthetic_Monocytes,8,43,360,d1_ctrl=45;d1_stim=45;d2_ctrl=45;d2_stim=45;d3_ctrl=45;d3_stim=45;d4_ctrl=45;d4_stim=45
synthetic T cells,synthetic_T_cells,8,43,400,d1_ctrl=50;d1_stim=50;d2_ctrl=50;d2_stim=50;d3_ctrl=50;d3_stim=50;d4_ctrl=50;d4_stim=50
"""})
