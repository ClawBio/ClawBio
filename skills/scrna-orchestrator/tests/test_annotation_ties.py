"""Tests for tied cell type labels in scRNA Orchestrator cluster annotation."""

from __future__ import annotations

import importlib.util
from collections import defaultdict
from pathlib import Path

import pandas as pd
import pytest
from hypothesis import example, given
from hypothesis import strategies as st

SCRIPT_PATH = Path(__file__).resolve().parent.parent / "scrna_orchestrator.py"

# Reverses alphabetical order, so a rule that depends on spelling picks another winner.
RENAMED = {"B cell": "Z cell", "NK cell": "M cell", "T cell": "A cell"}


@pytest.fixture(scope="module")
def scrna():
    spec = importlib.util.spec_from_file_location("scrna_ties_module", SCRIPT_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _annotate(scrna, labels: list[str], clusters: list[str] | None = None) -> pd.DataFrame:
    return scrna.aggregate_cluster_annotations(
        clusters=pd.Series(clusters or ["0"] * len(labels)),
        predicted_labels=pd.Series(labels),
        conf_scores=pd.Series([0.9] * len(labels)),
        model_name="demo.pkl",
    )


def _top_labels(annotations: pd.DataFrame) -> set[str]:
    row = annotations.iloc[0]
    return {row["predicted_cell_type"], *filter(None, row["tied_with"].split("; "))}


@pytest.mark.parametrize(
    ("labels", "winner", "tied_with"),
    [
        (["T cell"] * 2 + ["B cell"] * 2, "B cell", "T cell"),
        (["T cell"] * 2 + ["NK cell"] * 2 + ["B cell"] * 2, "B cell", "NK cell; T cell"),
        (["T cell"] * 5 + ["B cell"] * 3 + ["NK cell"] * 2, "T cell", ""),
        (["T cell"] * 2 + ["B cell", "NK cell"], "T cell", ""),
    ],
    ids=["two-way tie", "three-way tie", "half without a tie", "tie below the top"],
)
def test_tied_with_lists_labels_sharing_the_top_count(scrna, labels, winner, tied_with):
    """SKILL.md step 6 reports a majority label, so an equal count must be visible."""
    row = _annotate(scrna, labels).iloc[0]

    assert row["predicted_cell_type"] == winner
    assert row["tied_with"] == tied_with


@given(labels=st.lists(st.sampled_from(sorted(RENAMED)), min_size=1, max_size=12))
@example(labels=["B cell", "T cell"])
def test_renaming_labels_does_not_change_which_labels_lead(scrna, labels):
    leaders = _top_labels(_annotate(scrna, labels))
    renamed_leaders = _top_labels(_annotate(scrna, [RENAMED[label] for label in labels]))

    assert renamed_leaders == {RENAMED[label] for label in leaders}


def test_report_flags_only_tied_clusters(scrna, tmp_path):
    annotations = _annotate(
        scrna,
        labels=["T cell", "B cell", "T cell", "T cell"],
        clusters=["0", "0", "1", "1"],
    )
    disabled = {"enabled": False}

    report = scrna.render_report(
        output_dir=tmp_path,
        input_path=None,
        input_source=None,
        is_demo=True,
        demo_source="synthetic",
        qc_stats=defaultdict(int),
        n_hvg=4,
        n_clusters=2,
        n_pcs_eff=2,
        params=defaultdict(int, graph_basis="pca"),
        table_paths={},
        figure_paths=[],
        n_cells_analyzed=4,
        contrast_summaries={"dataset": disabled, "within_cluster": disabled},
        annotation_table=annotations,
        annotation_info={"model": "demo.pkl", "overlap_genes": 4, "n_clusters_annotated": 2},
    ).read_text()

    cluster_lines = [line for line in report.splitlines() if line.startswith("- Cluster `")]
    assert cluster_lines == [
        "- Cluster `0` -> **B cell** (support=0.50, mean_confidence=0.90, tied with T cell)",
        "- Cluster `1` -> **T cell** (support=1.00, mean_confidence=0.90)",
    ]
