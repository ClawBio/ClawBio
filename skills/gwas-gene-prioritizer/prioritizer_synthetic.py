"""Synthetic multi-gene T2D-like locus with planted truth (SYNTHETIC DATA ONLY).

Block AR(1) LD, planted causal variants, z-scores drawn around the planted
signals. Gene IDs are SYNG000x on chromosome ``syn1`` so the output can never
be mistaken for a real gene.

The files are written in the formats of the skills a real run chains from, so
the demo exercises the same reading code as a live run:

* ``gwas/variants.tsv``          as gwas-catalog-region-fetch writes it
* ``eqtl/<dataset>/variants.tsv`` as eqtl-catalogue-region-fetch writes it
* ``ld/ld_pairs.tsv``            as ld-1000g-region-compute writes it

``python skills/gwas-gene-prioritizer/prioritizer_synthetic.py`` rewrites the
committed demo files in ``examples/synthetic_locus/``.
"""

from __future__ import annotations

import json
from math import erfc, sqrt
from pathlib import Path

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
DEMO_DIR = _HERE / "examples" / "synthetic_locus"

N_SNPS = 400
BLOCK = 50
RHO = 0.9
POS0 = 1_000_000
STEP = 500
CHROM = "syn1"
ALLELE_PAIRS = [("A", "G"), ("C", "T"), ("A", "C"), ("G", "T"), ("G", "A"), ("T", "C")]

LOCUS_GENES = [
    # gene_id, tss index offset from lead, islet eqtl (causal list, ncp), other-tissue eqtl, DE spec
    ("SYNG0001", 2, ([], 0.0), ([], 0.0), None),            # nearest gene, no eQTL -> Tier 5
    ("SYNG0002", 30, ([200], 9.0), ([], 0.0), "concordant"),  # planted causal gene -> Tier 1
    ("SYNG0003", -40, ([320], 9.0), ([], 0.0), None),       # distinct eQTL (H3) -> Tier 5 + DISTINCT_SIGNALS
    ("SYNG0004", 60, ([], 0.0), ([200], 9.0), None),        # coloc only in non-relevant tissue -> Tier 3
    # Weak eQTL (z ~ 3) at the shared causal variant. coloc.abf calls this H4 when the
    # GWAS signal is strong, so the planted truth is Tier 1, not Tier 4. Tier 4 is
    # exercised directly in the unit tests of assign_tier.
    ("SYNG0005", -80, ([200], 3.0), ([], 0.0), "concordant"),
    ("SYNG0006", 100, ([200], 9.0), ([], 0.0), "discordant"),  # coloc, DE discordant -> Tier 2
]
LOCUS_LEAD_INDEX = 200
EXPECTED_TIERS = {"SYNG0001": 5, "SYNG0002": 1, "SYNG0003": 5, "SYNG0004": 3,
                  "SYNG0005": 1, "SYNG0006": 2}
TISSUES = {"syn_islet": True, "syn_other": False}  # dataset_id -> relevant
EQTL_N = 300
GWAS_N = 50_000

GWAS_COLUMNS = ["variant_id", "chromosome", "position_bp", "allele_a", "allele_b", "beta", "se", "p",
                "eaf", "odds_ratio", "ci_lower", "ci_upper", "study_id"]
EQTL_COLUMNS = ["variant_id", "chromosome", "position_bp", "allele_a", "allele_b", "beta", "se", "p",
                "maf", "molecular_trait_id", "study_id"]
LD_COLUMNS = ["lead_variant_id", "partner_variant_id", "r2", "dprime", "panel_id", "super_pop"]
BANNER = "# SYNTHETIC DATA written by prioritizer_synthetic.py; not a real study"


# ---------------------------------------------------------------------------
# Simulation
# ---------------------------------------------------------------------------
def ld_matrix(n: int = N_SNPS, block: int = BLOCK, rho: float = RHO) -> np.ndarray:
    r = np.zeros((n, n))
    idx = np.arange(block)
    blk = rho ** np.abs(idx[:, None] - idx[None, :])
    for s in range(0, n, block):
        e = min(s + block, n)
        r[s:e, s:e] = blk[: e - s, : e - s]
    return r


def _base(rng: np.random.Generator, n: int) -> pd.DataFrame:
    maf = rng.uniform(0.05, 0.5, n)
    pairs = [ALLELE_PAIRS[i] for i in rng.integers(0, len(ALLELE_PAIRS), n)]
    pos = POS0 + np.arange(n) * STEP
    return pd.DataFrame({
        "chromosome": CHROM, "position_bp": pos,
        "allele_b": [p[0] for p in pairs], "allele_a": [p[1] for p in pairs],  # b = effect (ALT)
        "maf": maf,
    })


def _draw_z(rng, chol, r, causal, ncp):
    mu = np.zeros(r.shape[0])
    for c in causal:
        mu += r[:, c] * ncp
    return mu + chol @ rng.standard_normal(r.shape[0])


def _finish(base: pd.DataFrame, z: np.ndarray, se: np.ndarray) -> pd.DataFrame:
    d = base.copy()
    d["beta"] = z * se
    d["se"] = se
    d["p"] = [max(1e-300, erfc(abs(x) / sqrt(2))) for x in z]
    d["variant_id"] = (d["chromosome"] + "_" + d["position_bp"].astype(str) + "_" + d["allele_a"]
                       + "_" + d["allele_b"])
    return d


def _se_cc(maf, n=GWAS_N, s=0.3):
    return 1 / np.sqrt(n * s * (1 - s) * 2 * maf * (1 - maf))


def _se_quant(maf, n=EQTL_N):
    return 1 / np.sqrt(2 * n * maf * (1 - maf))


def make_locus(seed: int = 7, n_snps: int = N_SNPS) -> dict:
    """GWAS slice, per-gene eQTL slices in two tissues, genes, DE spec and the LD matrix."""
    rng = np.random.default_rng(seed)
    r = ld_matrix(n_snps)
    chol = np.linalg.cholesky(r + 1e-9 * np.eye(n_snps))
    base = _base(rng, n_snps)
    maf = base["maf"].to_numpy()
    gwas = _finish(base, _draw_z(rng, chol, r, [LOCUS_LEAD_INDEX], 9.0), _se_cc(maf))
    gwas["eaf"] = gwas["maf"]
    eq_rows: dict[str, list[pd.DataFrame]] = {t: [] for t in TISSUES}
    genes = []
    for gid, off, islet, other, _de in LOCUS_GENES:
        genes.append({"gene_id": gid, "symbol": gid, "chrom": CHROM,
                      "tss": POS0 + (LOCUS_LEAD_INDEX + off) * STEP, "strand": 1})
        for tissue, (causal, ncp) in (("syn_islet", islet), ("syn_other", other)):
            e = _finish(base, _draw_z(rng, chol, r, causal, ncp), _se_quant(maf))
            e["molecular_trait_id"] = gid
            eq_rows[tissue].append(e)
    eqtl = {t: pd.concat(v, ignore_index=True) for t, v in eq_rows.items()}
    return {"gwas": gwas, "eqtl": eqtl, "genes": pd.DataFrame(genes), "ld": r,
            "variant_ids": gwas["variant_id"].tolist(), "de_spec": {g[0]: g[4] for g in LOCUS_GENES}}


def demo_de(loc: dict) -> pd.DataFrame:
    """DE table from the planted truth: log2FC sign concordant/discordant with the
    direction predicted from the islet eQTL beta at the causal variant."""
    lead_i = LOCUS_LEAD_INDEX
    risk = 1 if float(loc["gwas"]["beta"].iloc[lead_i]) >= 0 else -1
    isl = loc["eqtl"]["syn_islet"]
    rows = []
    for gid, spec in loc["de_spec"].items():
        if spec is None:
            continue
        b = float(isl[isl["molecular_trait_id"] == gid]["beta"].iloc[lead_i])
        pred = risk * (1 if b >= 0 else -1)
        rows.append({"gene_id": gid, "log2fc": (1.0 if spec == "concordant" else -1.0) * pred, "padj": 1e-3})
    return pd.DataFrame(rows)


def demo_config() -> dict:
    return {
        "name": "Synthetic demo locus (planted truth)",
        "data_class": "synthetic",
        "gwas": {"path": "gwas/variants.tsv", "trait_type": "cc", "source": "synthetic GWAS (cc)"},
        "eqtl": [{"dataset_id": t, "tissue": t, "relevant": rel, "n": EQTL_N,
                  "source": f"synthetic eQTL ({'relevant' if rel else 'non-relevant'} tissue)"}
                 for t, rel in TISSUES.items()],
        "ld_path": "ld/ld_pairs.tsv",
        "genes_path": "genes.tsv",
        "de_path": "de.tsv",
        "de_source": "synthetic DE table",
    }


# ---------------------------------------------------------------------------
# Writers (formats of the region-fetch skills)
# ---------------------------------------------------------------------------
def _fmt(x) -> str:
    if isinstance(x, (float, np.floating)):
        return f"{x:.10g}"
    return str(x)


def _write_tsv(path: Path, comments: list[str], cols: list[str], df: pd.DataFrame) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for c in comments:
            fh.write(c + "\n")
        fh.write("\t".join(cols) + "\n")
        for row in df[cols].itertuples(index=False):
            fh.write("\t".join("" if (isinstance(v, float) and np.isnan(v)) else _fmt(v) for v in row) + "\n")
    return path


def write_demo_files(out_dir: Path = DEMO_DIR) -> list[Path]:
    """Write the committed demo locus."""
    out_dir = Path(out_dir)
    loc = make_locus()
    g = loc["gwas"].copy()
    for c in ("odds_ratio", "ci_lower", "ci_upper"):
        g[c] = np.nan
    g["study_id"] = "SYNTHETIC"
    paths = [_write_tsv(out_dir / "gwas" / "variants.tsv",
                        ["# locuscompare-schema-version: 1.0", "# source: gwas_catalog", "# accession: SYNTHETIC",
                         BANNER], GWAS_COLUMNS, g)]
    for t in TISSUES:
        e = loc["eqtl"][t].copy()
        e["study_id"] = "SYNTHETIC"
        paths.append(_write_tsv(out_dir / "eqtl" / t / "variants.tsv",
                                ["# locuscompare-schema-version: 1.0", "# source: eqtl_catalogue",
                                 f"# dataset_id: {t}", BANNER], EQTL_COLUMNS, e))
    lead = loc["variant_ids"][LOCUS_LEAD_INDEX]
    ld = pd.DataFrame({"lead_variant_id": lead, "partner_variant_id": loc["variant_ids"],
                       "r2": loc["ld"][LOCUS_LEAD_INDEX] ** 2, "dprime": np.nan,
                       "panel_id": "synthetic_block_ar1_rho0.9", "super_pop": "SYN"})
    ld = ld[ld["partner_variant_id"] != lead]
    ld["r2"] = ld["r2"].map(lambda x: f"{x:.6f}")
    paths.append(_write_tsv(out_dir / "ld" / "ld_pairs.tsv",
                            ["# ld-1000g-region-compute format", "# panel: synthetic block AR(1) rho=0.9",
                             "# super_pop: SYN", BANNER], LD_COLUMNS, ld))
    kw = {"sep": "\t", "index": False, "float_format": "%.10g", "lineterminator": "\n"}
    loc["genes"].to_csv(out_dir / "genes.tsv", **kw)
    demo_de(loc).to_csv(out_dir / "de.tsv", **kw)
    (out_dir / "config.json").write_text(json.dumps(demo_config(), indent=2) + "\n", encoding="utf-8",
                                         newline="\n")
    paths += [out_dir / "genes.tsv", out_dir / "de.tsv", out_dir / "config.json"]
    return paths


if __name__ == "__main__":
    for p in write_demo_files():
        print(p.relative_to(_HERE))
