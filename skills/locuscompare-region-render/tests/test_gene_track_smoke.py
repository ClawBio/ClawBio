"""Offline smoke test: render a synthetic SORT1 gene track to a PNG.

Runs in the normal suite; no external services or reference downloads are used.
"""
from __future__ import annotations

import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SKILL_DIR))

from regional_plot import GeneTrackEntry, render_gene_track  # noqa: E402


def test_render_gene_track_sort1_smoke(tmp_path: Path) -> None:
    """One-gene gene-track at the SORT1 locus renders to a non-zero PNG."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sort1 = GeneTrackEntry(
        gene_symbol="SORT1",
        start=109_817_590,
        end=109_900_000,
        strand="+",
        exons=[(109_817_590, 109_817_838), (109_850_000, 109_851_000)],
        biotype="protein_coding",
    )
    fig, ax = plt.subplots(figsize=(8, 1.5))
    render_gene_track(
        ax,
        genes=[sort1],
        xlim_bp=(109_700_000, 109_900_000),
        lead_position=109_817_590,
        track_label="Genes (GENCODE v39, synthetic test)",
    )
    out = tmp_path / "sort1_gene_track.png"
    fig.savefig(out)
    plt.close(fig)
    assert out.is_file()
    assert out.stat().st_size > 0
