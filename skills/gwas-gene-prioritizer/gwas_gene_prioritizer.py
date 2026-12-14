#!/usr/bin/env python3
"""gwas-gene-prioritizer: rank candidate genes at a GWAS locus with transparent tiers.

Evidence per gene: colocalisation of the GWAS signal with each tissue's eQTL
signal, an LD sanity check, and a differential-expression (DE) direction check.
Tiers (fixed in advance; see SKILL.md, Algorithm / Methodology):

  0  no GWAS variant with P < 5e-8 -> no locus, no ranking
  1  clean coloc (PP.H4 >= 0.8, relevant tissue, no LD_DISCORDANT) and DE concordant
  2  clean coloc, DE any other class
  3  coloc only with LD_DISCORDANT, or only in non-relevant tissues
  4  no coloc anywhere, DE concordant, no DISTINCT_SIGNALS in a relevant tissue
  5  everything else (positional candidate)

This skill computes no colocalisation itself. Pairing the two traits' variants
and the coloc.abf posteriors (with R coloc's large-region prior adjustment and
the p12 sweep) come from the coloc-abf-region-run skill (ClawBio PR #769). The
inputs are the files the region skills write: gwas-catalog-region-fetch,
eqtl-catalogue-region-fetch and ld-1000g-region-compute.

There is deliberately no "gene of interest" input.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import sys
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
_PROJECT_ROOT = SCRIPT_DIR.parents[1]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.report import DISCLAIMER, Dataset, write_result_json  # noqa: E402
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

COLOC_SKILL = "coloc-abf-region-run"
COLOC_SOURCE = "coloc-abf-region-run (ClawBio PR #769, MIT, Aviv Madar)"


def _load_sibling(name: str, rel: str):
    if name in sys.modules:
        return sys.modules[name]
    path = SCRIPT_DIR.parent / rel
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)  # type: ignore[union-attr]
    return mod


def _load_coloc():
    """coloc-abf-region-run's file reader, variant pairing and coloc.abf engine."""
    if not (SCRIPT_DIR.parent / COLOC_SKILL / "coloc_abf_region_run.py").exists():
        raise ImportError(
            f"gwas-gene-prioritizer needs the {COLOC_SKILL} skill (ClawBio PR #769) in skills/. "
            "Until that PR is merged, use the feat/gwas-gene-prioritizer branch, which carries it.")
    runner = _load_sibling("coloc_abf_region_run", f"{COLOC_SKILL}/coloc_abf_region_run.py")
    return runner, sys.modules["coloc_abf_math"]


cr, cm = _load_coloc()

VERSION = "0.3.0"
DEFAULT_PARAMS = {
    "gwas_p": 5e-8, "cis_window": 1_000_000, "pp_h4": 0.8, "pp_h3": 0.8,
    "p1": 1e-4, "p2": 1e-4, "p12": 1e-5, "min_snps": 50,
    "ld_discordant_r2": 0.5, "multi_signal_r2": 0.1, "de_fdr": 0.05, "de_lead_eqtl_p": 0.05,
    "multi_signal_max_checks": 20,
}
SYNTHETIC_BANNER = ("**SYNTHETIC DATA: software test output. These numbers describe the "
                    "simulated locus, not any real gene or disease.**")


def identity(chrom: str, pos: int, a1: str, a2: str) -> str:
    """One key per variant whatever the allele order (coloc-abf-region-run's SumstatRow.identity)."""
    a, b = sorted((a1.upper(), a2.upper()))
    return f"{str(chrom).lower().removeprefix('chr').upper()}_{int(pos)}_{a}_{b}"


def norm_chrom(chrom) -> str:
    """One spelling per chromosome: no `chr` prefix, upper case, M as MT (chr1 = 1, chrX = x = X)."""
    c = str(chrom).strip().lower().removeprefix("chr").upper()
    return "MT" if c == "M" else c


def identity_from_id(variant_id: str) -> str | None:
    """`chr_pos_ref_alt` (the region skills' variant_id) to an identity key."""
    parts = str(variant_id).split("_")
    if len(parts) < 4:
        return None
    try:
        return identity("_".join(parts[:-3]), int(parts[-3]), parts[-2], parts[-1])
    except ValueError:
        return None


# ---------------------------------------------------------------------------
# LD providers
# ---------------------------------------------------------------------------
class LDProvider:
    source = "none"

    def r2(self, a, b) -> float | None:  # a, b: SumstatRow
        return None


class PairsLD(LDProvider):
    """r² of one lead against partners, as ld-1000g-region-compute's ld_pairs.tsv holds it.

    A partner absent from the file is not tested (None), never r² = 0.
    """

    def __init__(self, path: Path, label: str | None = None):
        rows = _read_table(path)
        if not rows:  # e.g. no locus, so the fetch needed no pair: every LD check is "not tested"
            self.lead_id, self.lead, self.pairs = None, None, {}
            self.source = label or f"{path.name} (no pairs)"
            return
        leads = {r["lead_variant_id"] for r in rows}
        if len(leads) != 1:
            raise ValueError(f"{path.name}: expected one lead_variant_id, found {len(leads)}")
        self.lead_id = leads.pop()
        self.lead = identity_from_id(self.lead_id)
        self.pairs = {identity_from_id(r["partner_variant_id"]): float(r["r2"]) for r in rows
                      if r.get("r2") not in ("", None)}
        panel = rows[0].get("panel_id", "")
        pop = rows[0].get("super_pop", "")
        self.source = label or f"{path.name} (lead {self.lead_id}; {panel} {pop})".strip()

    def r2(self, a, b):
        ka, kb = a.identity, b.identity
        if ka == kb:
            return 1.0
        if ka == self.lead:
            return self.pairs.get(kb)
        if kb == self.lead:
            return self.pairs.get(ka)
        return None


# ---------------------------------------------------------------------------
# Reading the region skills' files
# ---------------------------------------------------------------------------
def _table_lines(path: Path) -> list[str]:
    """Lines after the leading `#` comment lines that carry no delimiter (region-skill headers)."""
    with open(path, newline="", encoding="utf-8") as fh:
        lines = fh.readlines()
    i = 0
    while i < len(lines) and lines[i].startswith("#") and "\t" not in lines[i] and "," not in lines[i]:
        i += 1
    return lines[i:]


def _read_table(path: Path) -> list[dict[str, str]]:
    return list(csv.DictReader(_table_lines(path), delimiter="\t"))


def read_eqtl_by_gene(path: Path) -> dict[str, list]:
    """eqtl-catalogue-region-fetch variants.tsv, split by molecular_trait_id.

    Rows are parsed by coloc-abf-region-run's reader; the trait column is read
    from the same lines in the same order.
    """
    rows = cr.load_regional_sumstats(path)
    traits = [r.get("molecular_trait_id", "") for r in _read_table(path)]
    if len(traits) != len(rows):
        raise ValueError(f"{path}: {len(rows)} rows parsed but {len(traits)} trait ids read")
    by: dict[str, list] = {}
    for t, r in zip(traits, rows, strict=True):
        by.setdefault(t, []).append(r)
    return by


# ---------------------------------------------------------------------------
# Core
# ---------------------------------------------------------------------------
@dataclass
class GeneEvidence:
    gene_id: str
    symbol: str
    tss: int
    dist_kb: float
    tissues: dict = field(default_factory=dict)  # tissue -> dict
    de_class: str = "not_tested"
    de_detail: str = ""
    predicted_direction: int = 0
    flags: list = field(default_factory=list)
    tier: int = 5
    reason: str = ""
    best_pp_h4: float = float("nan")
    n_coloc_tissues: int = 0


def resolve_direction(directions: Sequence[int]) -> tuple[int, bool]:
    """Combine per-dataset predicted expression directions into (direction, conflict).

    One sign when every nonzero direction agrees; 0 when there is none. When relevant datasets
    disagree the direction is unresolved (0, conflict=True): never a majority vote or a tie-break,
    so DE evidence cannot move the gene's tier and input order cannot change the answer.
    """
    signs = {1 if d > 0 else -1 for d in directions if d}
    if len(signs) == 1:
        return signs.pop(), False
    return 0, len(signs) > 1


def _risk_sign(beta_gwas: float) -> int:
    return 1 if beta_gwas >= 0 else -1


def aligned_beta2(row1, row2) -> float:
    """row2's beta for row1's effect allele (both rows forward-strand, same variant)."""
    if row2.alt.upper() == row1.alt.upper() and row2.ref.upper() == row1.ref.upper():
        return float(row2.beta)
    if row2.alt.upper() == row1.ref.upper() and row2.ref.upper() == row1.alt.upper():
        return -float(row2.beta)
    raise ValueError(f"alleles differ: {row1.ref}/{row1.alt} vs {row2.ref}/{row2.alt}")


def classify_de(gene: str, direction: int, de: pd.DataFrame | None, fdr: float) -> tuple[str, str]:
    if de is None or direction == 0:
        return "not_tested", "no predicted direction" if de is not None else "no DE table"
    row = de[de["gene_id"] == gene]
    if row.empty:
        return "not_tested", "gene absent from DE table"
    lfc, padj = float(row["log2fc"].iloc[0]), float(row["padj"].iloc[0])
    if not (math.isfinite(lfc) and math.isfinite(padj)):
        return "not_tested", "missing log2FC/padj"
    if padj >= fdr:
        return "not_significant", f"log2FC={lfc:.2f}, padj={padj:.2g}"
    obs = 1 if lfc > 0 else -1
    return ("concordant" if obs == direction else "discordant"), f"log2FC={lfc:.2f}, padj={padj:.2g}"


def assign_tier(ev: GeneEvidence, params: dict) -> None:
    """Final tier rules (SKILL.md, Algorithm / Methodology); first match wins."""
    relevant_clean, caveat = [], []
    distinct = False
    for t, d in ev.tissues.items():
        if d.get("status") != "tested":
            continue
        if d["PP.H3"] >= params["pp_h3"] and d["relevant"]:
            distinct = True
        if d["PP.H4"] >= params["pp_h4"]:
            if d["relevant"] and "LD_DISCORDANT" not in d["flags"]:
                relevant_clean.append(t)
            else:
                caveat.append(t)
    rel_pp = [d["PP.H4"] for d in ev.tissues.values() if d.get("status") == "tested" and d["relevant"]]
    all_pp = [d["PP.H4"] for d in ev.tissues.values() if d.get("status") == "tested"]
    ev.best_pp_h4 = max(rel_pp) if rel_pp else (max(all_pp) if all_pp else float("nan"))
    ev.n_coloc_tissues = len(relevant_clean) + len(caveat)
    if distinct:
        ev.flags.append("DISTINCT_SIGNALS")
    tested = [d for d in ev.tissues.values() if d.get("status") == "tested"]
    if tested and all(d["underpowered"] for d in tested) and not (relevant_clean or caveat):
        ev.flags.append("UNDERPOWERED")
    if ev.de_class == "discordant":
        ev.flags.append("DE_DISCORDANT")
    for t in relevant_clean + caveat:  # surface per-tissue caveats of the coloc calls at gene level
        for f in ev.tissues[t].get("flags", []):
            if f not in ev.flags:
                ev.flags.append(f)

    def names(keys):
        return ", ".join(ev.tissues[k].get("label", k) for k in keys)

    if relevant_clean and ev.de_class == "concordant":
        ev.tier, ev.reason = 1, f"colocalises in {names(relevant_clean)}; DE direction concordant"
    elif relevant_clean:
        ev.tier, ev.reason = 2, f"colocalises in {names(relevant_clean)}; DE {ev.de_class}"
    elif caveat:
        ev.tier, ev.reason = 3, f"colocalises only with a caveat ({names(caveat)})"
    elif ev.de_class == "concordant" and not distinct:
        ev.tier, ev.reason = 4, "no colocalisation; DE direction concordant (weakest support)"
    else:
        ev.tier = 5
        ev.reason = "positional candidate only" + ("; distinct causal variants (PP.H3)" if distinct else "")


def _lead(gwas: Sequence) -> Any:
    ok = [r for r in gwas if r.p_value is not None and math.isfinite(r.p_value)]
    return min(ok, key=lambda r: r.p_value)


def _multi_signal_candidates(gwas: Sequence, lead, p: float, k: int) -> list:
    sig = sorted((r for r in gwas if r.p_value is not None and r.p_value < p and r.identity != lead.identity),
                 key=lambda r: r.p_value)
    best: dict[int, Any] = {}
    for r in sig:
        best.setdefault(r.position // 50_000, r)
    return sorted(best.values(), key=lambda r: r.p_value)[:k]


def drop_conflicting(rows: Sequence) -> tuple[list, int]:
    """Drop every row of a variant written twice with different statistics.

    Indel pairs such as C>CA and CA>C at one position share coloc-abf-region-run's
    variant identity (chromosome, position, sorted alleles), and the eQTL Catalogue
    lists both with different statistics. coloc-abf-region-run refuses the whole
    region when it meets one, as R coloc refuses a duplicated id; across thousands
    of variants per gene that would leave the gene untested over one indel, so the
    prioritiser drops the conflicting rows (all copies, not a chosen one) and
    counts them. Exact copies are left for coloc-abf-region-run to collapse.
    """
    stats: dict[str, set] = {}
    for r in rows:
        stats.setdefault(r.identity, set()).add((r.beta, r.se))
    bad = {k for k, v in stats.items() if len(v) > 1}
    kept = [r for r in rows if r.identity not in bad]
    return kept, len(rows) - len(kept)


def coloc_one(gwas: Sequence, eqtl: Sequence, gwas_type: str, ds: dict, params: dict, lead) -> dict:
    """One gene x tissue: coloc-abf-region-run pairs and colocalises; this adds the prioritiser's gates."""
    label2 = f"{ds['dataset_id']}"
    gwas, n_bad1 = drop_conflicting(gwas)
    eqtl, n_bad2 = drop_conflicting(eqtl)
    try:
        paired = cr.pair_region(gwas, eqtl, label1="GWAS", label2=label2)
    except cm.ColocError as exc:
        return {"status": "not_tested", "reason": f"pairing refused: {exc}", "nsnps": 0}
    n = len(paired.keys)
    if n < params["min_snps"]:
        return {"status": "not_tested", "reason": f"only {n} shared variants (minimum {params['min_snps']})",
                "nsnps": n, "conflicting_rows_dropped": n_bad1 + n_bad2}
    try:
        d1 = cr.dataset_from_rows(paired.keys, paired.rows1, gwas_type, label="GWAS", sdY=None, n=None)
        d2 = cr.dataset_from_rows(paired.keys, paired.rows2, "quant", label=label2,
                                  sdY=ds.get("sdY"), n=ds.get("n"))
        aligned = cm.aligned_log_abf(d1, d2, n_full=(paired.n_counted1, paired.n_counted2))
        res = cm.run_coloc_abf(d1, d2, p1=params["p1"], p2=params["p2"], p12=params["p12"], aligned=aligned)
        sens = cm.coloc_sensitivity(d1, d2, p1=params["p1"], p2=params["p2"], p12_default=params["p12"],
                                    rule_h4_min=params["pp_h4"], aligned=aligned)
    except cm.ColocError as exc:
        return {"status": "not_tested", "reason": str(exc), "nsnps": n}
    pp = res.pp
    i_shared = paired.keys.index(res.best_snp)
    i_top2 = int(np.argmax(aligned.l2))
    out = {
        "status": "tested", "reason": "", "nsnps": n, **pp, "conflicting_rows_dropped": n_bad1 + n_bad2,
        "underpowered": (pp["PP.H0"] + pp["PP.H1"] > 0.5) or (pp["PP.H0"] + pp["PP.H2"] > 0.5),
        "p12_sweep": sens.verdict.split(" (")[0], "prior_driven": bool(sens.prior_driven),
        "priors_adjusted": ",".join(res.priors_adjusted),
        "shared_variant": paired.display_ids[i_shared], "shared_variant_pp": res.best_snp_pp_h4,
        "top_eqtl": paired.display_ids[i_top2],
        "_shared": (paired.rows1[i_shared], paired.rows2[i_shared]),
        "_top_eqtl_row": paired.rows1[i_top2],
        "_lead_pair": None,
    }
    if lead.identity in paired.keys:
        j = paired.keys.index(lead.identity)
        out["_lead_pair"] = (paired.rows1[j], paired.rows2[j])
    return out


def prioritise(gwas: Sequence, genes: pd.DataFrame, eqtl: list[dict], de: pd.DataFrame | None,
               ld: LDProvider, params: dict, gwas_type: str = "cc") -> dict:
    params = {**DEFAULT_PARAMS, **(params or {})}
    ids = [ds["dataset_id"] for ds in eqtl]
    repeated = sorted({i for i in ids if ids.count(i) > 1})
    if repeated:
        raise ValueError(f"each eQTL dataset_id must be unique; repeated: {', '.join(repeated)}")
    if "chrom" not in genes.columns:
        raise ValueError("candidate gene table needs a chrom column (gene_id, symbol, chrom, tss, strand)")
    labels = [ds["tissue"] for ds in eqtl]
    label = {ds["dataset_id"]: ds["tissue"] if labels.count(ds["tissue"]) == 1
             else f"{ds['tissue']} ({ds['dataset_id']})" for ds in eqtl}
    lead = _lead(gwas)
    locus = {"lead_variant": lead.variant_id, "lead_pos": int(lead.position), "lead_p": float(lead.p_value),
             "chrom": lead.chromosome, "is_locus": bool(lead.p_value < params["gwas_p"])}
    same_chrom = genes["chrom"].map(norm_chrom) == norm_chrom(lead.chromosome)
    locus["n_genes_other_chromosome"] = int((~same_chrom).sum())
    genes = genes[same_chrom].copy()
    genes["dist"] = (genes["tss"].astype(int) - locus["lead_pos"]).abs()
    genes = genes[genes["dist"] <= params["cis_window"]].sort_values("dist").reset_index(drop=True)
    nearest_set = sorted(genes.loc[genes["dist"] == genes["dist"].min(), "symbol"]) if len(genes) else []
    nearest = "/".join(nearest_set)
    locus["n_candidate_genes"] = len(genes)
    locus["nearest_gene"] = nearest
    if not locus["is_locus"]:
        locus["status"] = (f"no locus: smallest GWAS P = {lead.p_value:.2g} is not < {params['gwas_p']:g}; "
                           "colocalisation not tested; no ranking produced")
        evid = [GeneEvidence(r.gene_id, r.symbol, int(r.tss), r.dist / 1000) for r in genes.itertuples()]
        for e in evid:
            e.tier, e.reason = 0, "not tested (no locus)"
        return {"locus": locus, "genes": evid, "params": params, "multi_signal": None}

    locus["status"] = "locus defined"
    ms_checked, ms_flag = [], False
    for r in _multi_signal_candidates(gwas, lead, params["gwas_p"], params["multi_signal_max_checks"]):
        r2 = ld.r2(lead, r)
        ms_checked.append({"variant_id": r.variant_id, "p": r.p_value, "r2_with_lead": r2})
        if r2 is not None and r2 < params["multi_signal_r2"]:
            ms_flag = True
    locus["POSSIBLE_MULTI_SIGNAL"] = ms_flag
    locus["multi_signal_checked"] = len(ms_checked)
    locus["multi_signal_ld_missing"] = sum(1 for x in ms_checked if x["r2_with_lead"] is None)

    evid: list[GeneEvidence] = []
    for g in genes.itertuples():
        ev = GeneEvidence(g.gene_id, g.symbol, int(g.tss), g.dist / 1000)
        directions = []
        for ds in eqtl:
            t = ds["dataset_id"]
            ident = {"dataset_id": t, "tissue": ds["tissue"], "label": label[t], "relevant": ds["relevant"],
                     "flags": [], "direction": 0}
            rows = ds["by_gene"].get(g.gene_id)
            if not rows:
                ev.tissues[t] = {"status": "not_tested", "reason": "no eQTL data for gene", **ident,
                                 "underpowered": False}
                continue
            d = coloc_one(gwas, rows, gwas_type, ds, params, lead)
            d.update(ident)
            if d["status"] != "tested":
                d["underpowered"] = False
                ev.tissues[t] = d
                continue
            if d["PP.H4"] >= params["pp_h4"]:
                r2 = ld.r2(lead, d["_top_eqtl_row"])
                d["r2_gwas_lead_vs_eqtl_lead"] = r2
                if r2 is None:
                    d["flags"].append("LD_NOT_TESTED")
                elif r2 < params["ld_discordant_r2"]:
                    d["flags"].append("LD_DISCORDANT")
                if d["prior_driven"]:
                    d["flags"].append("PRIOR_SENSITIVE")
                if d["relevant"]:
                    r1, r2row = d["_shared"]
                    d["direction"] = _risk_sign(float(r1.beta)) * int(np.sign(aligned_beta2(r1, r2row)))
            elif d["relevant"] and d["_lead_pair"] is not None:
                r1, r2row = d["_lead_pair"]
                if r2row.p_value is not None and r2row.p_value < params["de_lead_eqtl_p"]:
                    d["direction"] = _risk_sign(float(r1.beta)) * int(np.sign(aligned_beta2(r1, r2row)))
            if d["direction"]:
                directions.append(d["direction"])
            ev.tissues[t] = {k: v for k, v in d.items() if not k.startswith("_")}
        ev.predicted_direction, conflict = resolve_direction(directions)
        ev.de_class, ev.de_detail = classify_de(g.gene_id, ev.predicted_direction, de, params["de_fdr"])
        if conflict:
            votes = "; ".join(f"{d['label']} {'+' if d['direction'] > 0 else '-'}"
                              for d in ev.tissues.values() if d.get("direction"))
            ev.flags.append("DIRECTION_CONFLICT")
            ev.de_class = "not_tested"
            ev.de_detail = f"conflicting eQTL directions across relevant datasets ({votes}); DE not used"
        assign_tier(ev, params)
        evid.append(ev)
    evid.sort(key=lambda e: (e.tier, -(e.best_pp_h4 if math.isfinite(e.best_pp_h4) else -1),
                             -e.n_coloc_tissues, e.dist_kb))
    locus["top_gene"] = evid[0].symbol if evid else ""
    locus["top_tier"] = evid[0].tier if evid else None
    locus["nearest_is_top"] = bool(evid and evid[0].symbol in nearest.split("/"))
    return {"locus": locus, "genes": evid, "params": params, "multi_signal": ms_checked}


# ---------------------------------------------------------------------------
# Variant-of-interest lookups
# ---------------------------------------------------------------------------
def categorise_lookup(beta: float, se: float, p: float, effect_of_interest: float | None,
                      n_carriers: float | None = None, alpha: float = 0.05, n_tests: int = 1) -> str:
    """Reporting categories. Non-significant is never reported as absence."""
    if not all(map(math.isfinite, (beta, se, p))):
        return "not tested"
    lo, hi = beta - 1.96 * se, beta + 1.96 * se
    few = n_carriers is not None and n_carriers < 20
    threshold = alpha / max(1, n_tests)
    if p < threshold and not few:
        return "significant" + (f" (Bonferroni, {n_tests} tests)" if n_tests > 1 else "")
    if p < alpha:
        why = []
        if n_tests > 1:
            why.append(f"not significant after correction for {n_tests} tests (threshold {threshold:.1e})")
        if few:
            why.append("fewer than 20 minor-allele carriers")
        return "nominal P < 0.05 only; " + "; ".join(why) + "; likely chance, not a finding"
    if few:
        return "inconclusive (underpowered: fewer than 20 minor-allele carriers); not evidence of absence"
    if effect_of_interest is not None and (abs(effect_of_interest) > max(abs(lo), abs(hi))):
        return (f"evidence against an effect as large as |{effect_of_interest:g}| "
                f"(95% CI {lo:.3f} to {hi:.3f}); inconclusive for smaller effects")
    return f"inconclusive (95% CI {lo:.3f} to {hi:.3f}); not evidence of absence"


def _records_at(rows: Sequence, chrom: str, pos: int, ref: str, alt: str) -> tuple[list, list]:
    """Rows at chrom:pos, and those for the ref/alt pair (if given) with the sign turning beta to `alt`."""
    at = [r for r in rows if norm_chrom(r.chromosome) == chrom and r.position == pos]
    if not (ref and alt):
        return at, [(r, 1) for r in at]
    hits = []
    for r in at:
        pair = (r.ref.upper(), r.alt.upper())
        if pair == (ref, alt):
            hits.append((r, 1))
        elif pair == (alt, ref):
            hits.append((r, -1))
    return at, hits


def _one_record(at: list, hits: list, where: str) -> tuple[tuple | None, str]:
    """The single matching record, or None and the category saying why there is none."""
    if not hits:
        other = f": {len(at)} record(s) here with other alleles ({_alleles(at)})" if at else ""
        return None, f"not tested (variant absent{other})"
    stats = {(None if r.beta is None else s * r.beta, r.se, r.p_value) for r, s in hits}
    if len(stats) > 1:  # exact copies are one record; different statistics are never resolved by row order
        return None, (f"ambiguous: {len(hits)} records at {where} ({_alleles([r for r, _ in hits])}); "
                      "give ref and alt in variant_of_interest")
    return hits[0], ""


def _alleles(rows: Sequence) -> str:
    return ", ".join(sorted({f"{r.ref}>{r.alt}" for r in rows}))


def variant_lookups(voi: dict, gwas: Sequence, eqtl: list[dict], genes: pd.DataFrame,
                    effect_of_interest: float | None) -> list[dict]:
    """Every dataset's statistics at one variant: chromosome, position and, when given, ref/alt.

    beta is reported for `alt`. Several records that differ (e.g. two ALT alleles at one position)
    are reported as ambiguous, never resolved by which row comes first.
    """
    chrom, pos = norm_chrom(voi["chrom"]), int(voi["pos"])
    ref, alt = str(voi.get("ref") or "").upper(), str(voi.get("alt") or "").upper()
    if bool(ref) != bool(alt):
        raise ValueError("variant_of_interest needs both ref and alt, or neither")
    where = f"{voi['chrom']}:{pos}"
    label = voi.get("rsid") or where

    out = []
    hit, why = _one_record(*_records_at(gwas, chrom, pos, ref, alt), where)
    if hit:
        h, sign = hit
        beta = sign * h.beta
        out.append({"variant": label, "dataset": "GWAS", "record": h.variant_id, "beta": beta, "se": h.se,
                    "p": h.p_value, "category": categorise_lookup(beta, h.se, h.p_value, effect_of_interest)})
    else:
        out.append({"variant": label, "dataset": "GWAS", "category": why})
    sym = dict(zip(genes["gene_id"], genes["symbol"], strict=True))
    for e in eqtl:
        found = False
        for gid, rows in e["by_gene"].items():
            at, hits = _records_at(rows, chrom, pos, ref, alt)
            if not at or gid not in sym:
                continue
            found = True
            hit, why = _one_record(at, hits, where)
            if not hit:
                out.append({"variant": label, "dataset": e["dataset_id"], "gene": sym[gid], "category": why})
                continue
            h, sign = hit
            n, maf = e.get("n"), h.eaf
            carriers = round(n * (1 - (1 - min(maf, 1 - maf)) ** 2)) if (n and maf is not None) else None
            out.append({"variant": label, "dataset": e["dataset_id"], "gene": sym[gid], "record": h.variant_id,
                        "beta": sign * h.beta, "se": h.se, "p": h.p_value, "carriers": carriers})
        if not found:
            out.append({"variant": label, "dataset": e["dataset_id"], "category": "not tested (variant absent)"})
    n_eqtl = sum(1 for lk in out if "carriers" in lk)
    for lk in out:
        if "carriers" in lk:
            lk["category"] = categorise_lookup(lk["beta"], lk["se"], lk["p"], None, lk["carriers"], n_tests=n_eqtl)
    return out


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------
def _fmt(x, nd=3):
    if x is None:
        return "NA"
    if isinstance(x, float):
        return "NA" if not math.isfinite(x) else f"{x:.{nd}f}"
    return str(x)


def json_safe(x):
    """Copy of x with NaN and infinity as None (JSON null): unavailable is not a number."""
    if isinstance(x, np.generic):
        x = x.item()
    if isinstance(x, float):
        return x if math.isfinite(x) else None
    if isinstance(x, dict):
        return {k: json_safe(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [json_safe(v) for v in x]
    return x


def write_outputs(res: dict, cfg: dict, out: Path, command: ReproCommand, extra: dict) -> None:
    out.mkdir(parents=True, exist_ok=True)
    tables = out / "tables"
    tables.mkdir(exist_ok=True)
    locus = res["locus"]
    synthetic = cfg.get("data_class") == "synthetic"
    pd.DataFrame([locus]).drop(columns=["multi_signal_checked"], errors="ignore").to_csv(
        tables / "loci.tsv", sep="\t", index=False)
    crow, rank, derows = [], [], []
    for e in res["genes"]:
        for t, d in e.tissues.items():
            crow.append({"gene_id": e.gene_id, "symbol": e.symbol, "dataset_id": t, "tissue": d.get("tissue", t),
                         "relevant": d.get("relevant"), "direction": d.get("direction"),
                         "status": d.get("status"), "reason": d.get("reason", ""), "nsnps": d.get("nsnps"),
                         **{f"PP.H{i}": d.get(f"PP.H{i}") for i in range(5)},
                         "p12_sweep": d.get("p12_sweep"), "priors_adjusted": d.get("priors_adjusted"),
                         "conflicting_rows_dropped": d.get("conflicting_rows_dropped"),
                         "shared_variant": d.get("shared_variant"), "top_eqtl": d.get("top_eqtl"),
                         "r2_leads": d.get("r2_gwas_lead_vs_eqtl_lead"), "flags": ";".join(d.get("flags", []))})
        derows.append({"gene_id": e.gene_id, "symbol": e.symbol, "predicted_direction": e.predicted_direction,
                       "de_class": e.de_class, "detail": e.de_detail})
        rank.append({"rank": len(rank) + 1, "gene_id": e.gene_id, "symbol": e.symbol, "tier": e.tier,
                     "best_pp_h4": e.best_pp_h4, "n_coloc_tissues": e.n_coloc_tissues, "de_class": e.de_class,
                     "dist_kb": round(e.dist_kb, 1),
                     "is_nearest": e.symbol in str(locus.get("nearest_gene", "")).split("/"),
                     "flags": ";".join(e.flags), "reason": e.reason})
    pd.DataFrame(crow).to_csv(tables / "coloc_results.tsv", sep="\t", index=False)
    pd.DataFrame(derows).to_csv(tables / "de_support.tsv", sep="\t", index=False)
    pd.DataFrame(rank).to_csv(tables / "gene_ranking.tsv", sep="\t", index=False)
    _heatmap(res, out / "figures" / "locus_evidence.png", synthetic)

    data = {"data_class": cfg.get("data_class"), "case": cfg.get("name", ""), "locus": locus,
            "params": res["params"], "colocalisation_engine": COLOC_SOURCE,
            "sources": extra.get("datasets", []), "lookups": extra.get("lookups", []),
            "ld_source": extra.get("ld_source"), "ranking": rank}

    L = [f"# Gene prioritisation: {cfg.get('name', 'locus')}", ""]
    if synthetic:
        L += [SYNTHETIC_BANNER, ""]
    L += [f"- Data class: `{cfg.get('data_class')}`",
          f"- Lead variant: `{locus['lead_variant']}`, P = {locus['lead_p']:.3g}",
          f"- Status: **{locus['status']}**",
          f"- Candidate genes (TSS within ±{res['params']['cis_window'] // 1000} kb): {locus['n_candidate_genes']}",
          f"- Nearest gene (baseline): **{locus.get('nearest_gene', '')}**"
          + (" (tied: identical annotated TSS distance)" if "/" in str(locus.get('nearest_gene', '')) else "")]
    if locus["is_locus"]:
        L += [f"- Top-ranked gene: **{locus['top_gene']}** (Tier {locus['top_tier']}); "
              f"nearest gene is {'the same' if locus['nearest_is_top'] else 'different'}",
              f"- POSSIBLE_MULTI_SIGNAL: {locus.get('POSSIBLE_MULTI_SIGNAL')} "
              f"({locus.get('multi_signal_checked', 0)} variants checked, "
              f"{locus.get('multi_signal_ld_missing', 0)} without LD)",
              f"- LD source: {extra.get('ld_source')}",
              f"- Colocalisation: coloc.abf computed by {COLOC_SOURCE}", ""]
        L += ["## Ranked genes", "", "| Rank | Gene | Tier | Best PP.H4 (relevant) | DE | Dist (kb) | Flags | Reason |",
              "|---|---|---|---|---|---|---|---|"]
        for r in rank:
            if r["tier"] <= 4 or r["rank"] <= 10:
                L.append(f"| {r['rank']} | {r['symbol']} | {r['tier']} | {_fmt(r['best_pp_h4'])} | {r['de_class']} | "
                         f"{r['dist_kb']} | {r['flags'] or '-'} | {r['reason']} |")
        n5 = sum(1 for r in rank if r["tier"] == 5 and r["rank"] > 10)
        if n5:
            L += ["", f"{n5} further Tier 5 genes are listed in `tables/gene_ranking.tsv`."]
        tested = sum(1 for e in res["genes"] for d in e.tissues.values() if d.get("status") == "tested")
        nt = sum(1 for e in res["genes"] for d in e.tissues.values() if d.get("status") != "tested")
        L += ["", f"Gene × tissue tests: {tested} tested, {nt} not tested (no eQTL data or too few shared variants).",
              "Low PP.H4 with H0/H1/H2 dominating means **not detected; not evidence of absence**.", ""]
    else:
        L += ["", ("No GWAS variant in this window reaches genome-wide significance, so there is no locus "
                   "to prioritise. Colocalisation was **not tested**; this is not evidence that any gene is "
                   "uninvolved."), ""]
    if extra.get("lookups"):
        L += ["## Variant-of-interest lookups", "", "| Variant | Dataset | Gene | β | SE | P | Carriers | Category |",
              "|---|---|---|---|---|---|---|---|"]
        for lk in extra["lookups"]:
            L.append(f"| {lk['variant']} | {lk['dataset']} | {lk.get('gene', '-')} | {_fmt(lk.get('beta'), 4)} | "
                     f"{_fmt(lk.get('se'), 4)} | {_fmt(lk.get('p'), 3)} | {lk.get('carriers', '-')} | "
                     f"{lk['category']} |")
        L.append("")
    if extra.get("datasets"):
        L += ["## Data", ""] + [f"- {d}" for d in extra["datasets"]] + [""]
    L += ["---", "", f"*{DISCLAIMER}*", ""]
    (out / "report.md").write_text("\n".join(L), encoding="utf-8")
    write_result_json(out, "gwas-gene-prioritizer", VERSION,
                      summary={"data_class": cfg.get("data_class"), "status": locus["status"],
                               "top_gene": locus.get("top_gene"), "top_tier": locus.get("top_tier"),
                               "nearest_gene": locus.get("nearest_gene")},
                      data=json.loads(json.dumps(json_safe(data), default=str, allow_nan=False)),
                      datasets=extra.get("lineage") or None)
    write_portable_commands_sh(out, command, repo_root=_PROJECT_ROOT)
    write_environment_yml(out, "clawbio-gwas-gene-prioritizer", ["numpy", "pandas", "matplotlib", "pyyaml"])
    write_checksums([p for p in out.rglob("*") if p.is_file() and "reproducibility" not in p.parts],
                    out, anchor=out)


def _heatmap(res: dict, path: Path, synthetic: bool) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    genes = [e for e in res["genes"] if any(d.get("status") == "tested" for d in e.tissues.values())][:25]
    if not genes:
        return
    tissues = sorted({t for e in genes for t in e.tissues})
    names = {t: d.get("label", t) for e in genes for t, d in e.tissues.items()}
    m = np.full((len(genes), len(tissues)), np.nan)
    for i, e in enumerate(genes):
        for j, t in enumerate(tissues):
            d = e.tissues.get(t, {})
            if d.get("status") == "tested":
                m[i, j] = d["PP.H4"]
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(1.6 + 1.4 * len(tissues), 0.9 + 0.32 * len(genes)))
    im = ax.imshow(m, vmin=0, vmax=1, cmap="viridis", aspect="auto")
    ax.set_xticks(range(len(tissues)), [names[t] for t in tissues], rotation=30, ha="right", fontsize=8)
    ax.set_yticks(range(len(genes)), [f"{e.symbol} (T{e.tier})" for e in genes], fontsize=8)
    for i in range(len(genes)):
        for j in range(len(tissues)):
            ax.text(j, i, "n/t" if np.isnan(m[i, j]) else f"{m[i, j]:.2f}", ha="center", va="center",
                    fontsize=7, color="white" if (np.isnan(m[i, j]) or m[i, j] < 0.6) else "black")
    fig.colorbar(im, ax=ax, label="PP.H4")
    ax.set_title(("SYNTHETIC DATA - " if synthetic else "") + "PP.H4 by gene and tissue", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Runs
# ---------------------------------------------------------------------------
DEMO_DIR = SCRIPT_DIR / "examples" / "synthetic_locus"


class DataLayoutError(FileNotFoundError):
    """--data-dir lacks a file the analysis cannot run without (layout in SKILL.md, Input Formats)."""


def check_data_layout(cfg: dict, data_dir: Path) -> None:
    """Raise DataLayoutError, naming every missing required file and what the folder holds.

    Only the inputs the analysis cannot run without are required. A missing eQTL or LD file is not an
    error: it is reported in the outputs as "not tested" / LD_NOT_TESTED, as part of the method.
    """
    data_dir = Path(data_dir)
    required = [("GWAS slice (gwas-catalog-region-fetch format)", cfg["gwas"].get("path", "gwas/variants.tsv")),
                ("candidate gene list", cfg.get("genes_path", "genes.tsv"))]
    if cfg.get("de_path"):
        required.append(("DE table named in the config", cfg["de_path"]))
    missing = [(label, (data_dir / rel).resolve()) for label, rel in required if not (data_dir / rel).is_file()]
    if not missing:
        return
    lines = [f"--data-dir {data_dir.resolve()} is missing {len(missing)} required file(s):"]
    lines += [f"  - {label}: {path}" for label, path in missing]
    if data_dir.is_dir():
        found = sorted(p.name + ("/" if p.is_dir() else "") for p in data_dir.iterdir())
        lines.append(f"  folder contains: {', '.join(found[:20]) or '(nothing)'}"
                     + (f" (+{len(found) - 20} more)" if len(found) > 20 else ""))
        if (data_dir / "gwas.tsv").is_file() or any(data_dir.glob("eqtl_*.tsv")):
            lines.append("  This looks like the pre-0.2.0 layout (gwas.tsv, eqtl_<id>.tsv). Fetch the locus again "
                         "with prioritizer_fetch.py into a new folder.")
    else:
        lines.append("  the folder does not exist; fetch the locus with prioritizer_fetch.py first")
    lines.append("  Expected layout: SKILL.md, Input Formats.")
    raise DataLayoutError("\n".join(lines))


def run(cfg: dict, data_dir: Path, out: Path, command: ReproCommand) -> dict:
    """Read the region skills' files under data_dir (layout in SKILL.md), rank, write outputs."""
    check_data_layout(cfg, data_dir)
    manifest = json.loads((data_dir / "manifest.json").read_text(encoding="utf-8")) \
        if (data_dir / "manifest.json").exists() else {}
    g = cfg["gwas"]
    gwas = cr.load_regional_sumstats(data_dir / g.get("path", "gwas/variants.tsv"))
    genes = pd.read_csv(data_dir / cfg.get("genes_path", "genes.tsv"), sep="\t")
    eqtl, datasets = [], [f"{g.get('source', 'GWAS')} ({len(gwas)} variants)"
                          + (f" [{g['terms']}]" if g.get("terms") else "")]
    for e in cfg["eqtl"]:
        p = data_dir / e.get("path", f"eqtl/{e['dataset_id']}/variants.tsv")
        entry = {**e, "by_gene": {}}
        if p.exists():
            entry["by_gene"] = read_eqtl_by_gene(p)
            n_rows = sum(len(v) for v in entry["by_gene"].values())
            note = f"{n_rows} rows, {len(entry['by_gene'])} molecular traits"
        else:
            note = "ERROR: file missing; every gene not_tested in this tissue"
        eqtl.append(entry)
        datasets.append(f"{e.get('source', e['dataset_id'])} - {'relevant' if e['relevant'] else 'not relevant'} "
                        f"tissue; {note}" + (f" [{e['terms']}]" if e.get("terms") else ""))
    ld_path = data_dir / cfg.get("ld_path", "ld/ld_pairs.tsv")
    ld: LDProvider = PairsLD(ld_path) if ld_path.exists() else LDProvider()
    if not ld_path.exists():
        ld.source = "none (no ld_pairs.tsv): LD checks report LD_NOT_TESTED"
    de = pd.read_csv(data_dir / cfg["de_path"], sep="\t") if cfg.get("de_path") else None
    res = prioritise(gwas, genes, eqtl, de, ld, cfg.get("params", {}), g.get("trait_type", "cc"))
    if manifest.get("genes_source"):
        datasets.append(manifest["genes_source"])
    datasets.append(f"LD: {ld.source}")
    de_note = cfg.get("de_source", "") if de is not None else "not used in this run (all genes DE not_tested)"
    datasets.append("DE: " + de_note)
    lookups = variant_lookups(cfg["variant_of_interest"], gwas, eqtl, genes, cfg.get("effect_of_interest")) \
        if cfg.get("variant_of_interest") else []
    write_outputs(res, cfg, out, command, {"ld_source": ld.source, "datasets": datasets, "lookups": lookups,
                                           "lineage": _lineage(cfg, manifest)})
    return res


def run_demo(out: Path, command: ReproCommand) -> dict:
    """The committed SYNTHETIC locus in examples/synthetic_locus/ (planted truth)."""
    syn = _load_sibling("prioritizer_synthetic", "gwas-gene-prioritizer/prioritizer_synthetic.py")
    cfg = json.loads((DEMO_DIR / "config.json").read_text(encoding="utf-8"))
    res = run(cfg, DEMO_DIR, out, command)
    res["expected_tiers"] = syn.EXPECTED_TIERS
    return res


def _lineage(cfg: dict, manifest: dict) -> list[Dataset]:
    """Public sources a live run read, as OpenLineage datasets (namespace = scheme://host)."""
    if cfg.get("data_class") == "synthetic":
        return []
    when = manifest.get("retrieved") or "unknown-date"
    out = []
    for url in [cfg["gwas"].get("url"), *[e.get("url") for e in cfg["eqtl"]]]:
        if not url:
            continue
        scheme, _, rest = url.partition("://")
        host, _, path = rest.partition("/")
        out.append(Dataset(f"{scheme}://{host}", path, when))
    for src in manifest.get("services", []):
        out.append(Dataset(src["namespace"], src["name"], src["version"]))
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="gwas-gene-prioritizer: tiered gene ranking at a GWAS locus")
    ap.add_argument("--demo", action="store_true", help="run on a synthetic locus with planted truth")
    ap.add_argument("--input", help="case config JSON (see case_studies/)")
    ap.add_argument("--data-dir", help="directory holding the region skills' outputs (layout in SKILL.md)")
    ap.add_argument("--output", required=True)
    a = ap.parse_args(argv)
    out = Path(a.output)
    args = ["--demo"] if a.demo else ["--input", ReproPath(Path(a.input or ".").resolve()),
                                      "--data-dir", ReproPath(Path(a.data_dir or ".").resolve())]
    cmd = ReproCommand(script_path=Path("skills/gwas-gene-prioritizer/gwas_gene_prioritizer.py"),
                       args=[*args, "--output", ReproPath(out, "output_dir")],
                       comment="Reproduce this gwas-gene-prioritizer run",
                       preflight=[] if a.demo else ["# --data-dir must hold the region skills' outputs"])
    if a.demo:
        res = run_demo(out, cmd)
    elif a.input and a.data_dir:
        cfg = json.loads(Path(a.input).read_text(encoding="utf-8"))
        try:
            res = run(cfg, Path(a.data_dir), out, cmd)
        except DataLayoutError as exc:  # only this one; every other error keeps its traceback
            print(f"gwas-gene-prioritizer: input error (config {Path(a.input).resolve()})\n{exc}", file=sys.stderr)
            return 2
    else:
        ap.error("use --demo, or --input with --data-dir")
        return 2  # not reached: ap.error exits; makes `res` visibly bound on every path
    loc = res["locus"]
    print(json.dumps({"status": loc["status"], "top_gene": loc.get("top_gene"), "nearest_gene": loc.get("nearest_gene"),
                      "ranking": [(e.symbol, e.tier) for e in res["genes"][:8]]}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
