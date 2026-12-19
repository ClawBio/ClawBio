#!/usr/bin/env python3
"""carml-fit-check: screen and rank published polygenic scores for a target population
before any genotype is scored.

For each scoring file and each target population it reports:
  * af_coverage     share of |weight| on variants with a frequency in both populations
  * dead_weight     share of covered |weight| on variants rare (MAF < --rare-maf) in the target
  * variance_ratio  sum w^2 p_t(1-p_t) / sum w^2 p_r(1-p_r): the score's expected genetic
                    variance in the target relative to the reference (training-like)
                    population, from allele frequencies alone (same effects and LD assumed)
  * optional .bim harmonisation (matched, strand flips, palindromic, missing, weight kept)
  * optional training-ancestry metadata from the PGS Catalog
and a GREEN / AMBER / RED / INSUFFICIENT verdict, a ranking, and a composite scoring file.

Standard library only for the core; matplotlib for the optional figure.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import sys
import urllib.request
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

try:  # inside a ClawBio checkout
    from clawbio.common.report import DISCLAIMER, Dataset, skill_version, write_result_json
    from clawbio.common.reproducibility import (ReproCommand, ReproPath, write_checksums,
                                                write_environment_yml, write_portable_commands_sh)
    HAS_CLAWBIO = True
except Exception:  # standalone use (e.g. a locked-down secure environment)
    HAS_CLAWBIO = False
    DISCLAIMER = ("ClawBio is a research and educational tool. It is not a medical device and does not "
                  "provide clinical diagnoses. Consult a healthcare professional before making any "
                  "medical decisions.")

SKILL_NAME = "carml-fit-check"
EXAMPLES = SKILL_DIR / "examples"
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
PALINDROMIC = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
BUILD_NAMES = {"hg19": "GRCh37", "grch37": "GRCh37", "hg38": "GRCh38", "grch38": "GRCh38",
               "hg18": "NCBI36", "ncbi36": "NCBI36"}
_POS_ID = re.compile(r"^(?:chr)?([0-9]{1,2}|X|Y|MT|M)[:_](\d+)(?:[:_].*)?$", re.I)
POS_FALLBACK = 0.5  # rsIDs locating fewer than this share of a score's variants: also try matching by position
VERDICT_ORDER = {"GREEN": 0, "AMBER": 1, "RED": 2, "INSUFFICIENT": 3}
ICON = {"GREEN": "🟢", "AMBER": "🟠", "RED": "🔴", "INSUFFICIENT": "⚪"}
THRESHOLDS = {  # policy choices, exposed as flags; see SKILL.md "Key thresholds"
    "green": {"cov": 0.80, "dead": 0.05, "ratio": 0.80, "bim": 0.90},
    "amber": {"cov": 0.50, "dead": 0.15, "ratio": 0.60, "bim": 0.75},
}


# ============================================================== parsing =========
def norm_build(b: str | None) -> str | None:
    """'hg19' -> 'GRCh37' etc.; None for missing or 'NR' (not reported)."""
    if not b or b.strip().upper() in ("NR", "NA", ""):
        return None
    return BUILD_NAMES.get(b.strip().lower(), b.strip())


def norm_chr(c) -> str:
    c = str(c).strip()
    c = c[3:] if c.lower().startswith("chr") else c
    c = c.upper()
    return {"23": "X", "24": "Y", "25": "X", "26": "MT", "M": "MT"}.get(c, c)


def pos_key(chrom, pos) -> str | None:
    """Build-free positional key 'CHR:POS' (the build is tracked separately)."""
    try:
        p = int(float(pos))
    except (TypeError, ValueError):
        return None
    return f"{norm_chr(chrom)}:{p}" if chrom and p > 0 else None


def pos_alias(variant_id: str) -> str | None:
    """'chr1:12345', '1_12345_A_G', '1:12345:A:G' -> '1:12345'; None for rsIDs and other IDs."""
    m = _POS_ID.match(variant_id.strip())
    return f"{norm_chr(m.group(1))}:{int(m.group(2))}" if m else None


def match_ids(variants: list[dict], keys) -> tuple[list[dict], str, float]:
    """Choose how a score's variants are found in a table (frequency table or cohort .bim): by rsID, or, when
    rsIDs locate fewer than POS_FALLBACK of them, by position in whichever genome build the scoring file gives
    (original or PGS Catalog harmonised) that locates the most. This is how a GRCh37 cohort or frequency table
    is matched to a GRCh38-harmonised score, and how scores published without rsIDs are matched at all.
    Returns (variants with 'rsid' set to the key that matched, scheme, fraction located)."""
    n = len(variants) or 1
    best_scheme, best_n = "rsID", sum(v["rsid"] in keys for v in variants)
    if best_n / n < POS_FALLBACK:
        for b in sorted({b for v in variants for b in v.get("positions", {})}):
            k = sum(v.get("positions", {}).get(b) in keys for v in variants)
            if k > best_n:
                best_scheme, best_n = b, k
    if best_scheme == "rsID":
        hits = [v for v in variants if v["rsid"] in keys]
        if hits and not any(v["rsid"].lower().startswith("rs") for v in hits):
            # a score published without rsIDs is identified by position: say which build matched
            for b in sorted({b for v in hits for b in v.get("positions", {})}):
                if all(v.get("positions", {}).get(b) == pos_alias(v["rsid"]) for v in hits):
                    return variants, f"{b} position", best_n / n
            return variants, "variant ID", best_n / n
        return variants, "rsID", best_n / n
    out = [dict(v, rsid=v["positions"][best_scheme], source_id=v["rsid"])
           if v.get("positions", {}).get(best_scheme) in keys else v for v in variants]
    return out, f"{best_scheme} position", best_n / n


def _open(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, newline="")


def read_scoring_file(path: Path) -> tuple[dict, list[dict]]:
    """PGS Catalog scoring file (harmonised or not). Returns (header metadata, variants)."""
    meta, rows, header = {"file": path.name}, [], None
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                if "=" in line:
                    k, v = line.lstrip("#").strip().split("=", 1)
                    meta[k.strip()] = v.strip()
                continue
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = [h.strip() for h in parts]
                continue
            rec = dict(zip(header, parts))
            rsid = rec.get("hm_rsID") or rec.get("rsID") or rec.get("variant_id") or ""
            chrom = rec.get("hm_chr") or rec.get("chr_name") or ""
            pos = rec.get("hm_pos") or rec.get("chr_position") or ""
            ea = (rec.get("effect_allele") or "").upper()
            oa = (rec.get("other_allele") or rec.get("hm_inferOtherAllele") or "").upper()
            try:
                w = float(rec.get("effect_weight", "nan"))
            except ValueError:
                continue
            if not math.isfinite(w) or not ea:
                continue
            if not rsid and chrom and pos:
                rsid = pos_key(chrom, pos) or f"{chrom}:{pos}"
            # positions in each build the file gives: PGS Catalog harmonised (HmPOS_build) and as published (genome_build)
            positions = {}
            hk, ok = pos_key(rec.get("hm_chr"), rec.get("hm_pos")), pos_key(rec.get("chr_name"), rec.get("chr_position"))
            if hk:
                positions[norm_build(meta.get("HmPOS_build")) or "harmonised build"] = hk
            if ok:
                positions.setdefault(norm_build(meta.get("genome_build")) or "published build", ok)
            rows.append({"rsid": rsid, "chr": chrom, "pos": pos, "effect_allele": ea,
                         "other_allele": oa, "weight": w, "positions": positions})
    if header is None:
        raise ValueError(f"{path.name}: no column header found")
    meta.setdefault("pgs_id", meta.get("pgs_name", path.name.split(".")[0]))
    return meta, rows


def read_population_af(path: Path) -> tuple[dict, dict, bool]:
    """prs-abstain format: rsid, population, frequency[, allele][, n].

    Returns ({pop: {rsid: (af, allele|None)}}, {pop: n|None}, orientation_unverified)."""
    table: dict[str, dict[str, tuple[float, str | None]]] = {}
    sizes: dict[str, int | None] = {}
    allele_col = n_col = None
    any_allele = False
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = [x.strip() for x in line.rstrip("\n").split("\t")]
            if parts[0].lower() == "rsid":
                for i, h in enumerate(parts):
                    if h.lower() in ("allele", "effect_allele"):
                        allele_col = i
                    if h.lower() in ("n", "n_individuals", "sample_size"):
                        n_col = i
                continue
            if len(parts) < 3:
                continue
            try:
                af = float(parts[2])
            except ValueError:
                continue
            if not (math.isfinite(af) and 0.0 <= af <= 1.0):
                continue
            pop = parts[1].upper()
            al = parts[allele_col].upper() if allele_col is not None and allele_col < len(parts) and parts[allele_col] else None
            any_allele |= al is not None
            table.setdefault(pop, {})[parts[0]] = (af, al)
            pa = pos_alias(parts[0])
            if pa:
                table[pop].setdefault(pa, (af, al))
            if n_col is not None and n_col < len(parts) and parts[n_col]:
                try:
                    sizes[pop] = int(float(parts[n_col]))
                except ValueError:
                    pass
            sizes.setdefault(pop, None)
    return table, sizes, not any_allele


def read_bim(path: Path) -> dict[str, tuple[str, ...]]:
    """ID -> (a1, a2, ID). Also keyed by position ('CHR:POS', the .bim's own build) for build-aware matching."""
    out = {}
    with _open(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) >= 6:
                alleles = (p[4].upper(), p[5].upper(), p[1])
                out.setdefault(p[1], alleles)
                for k in (pos_alias(p[1]), pos_key(p[0], p[3])):  # so position matching works whatever the IDs are
                    if k:
                        out.setdefault(k, alleles)
    return out


# ============================================================== core maths ======
def af_for_effect_allele(af: float, table_allele: str | None, ea: str, oa: str) -> float | None:
    """Frequency of the score's effect allele, or None if the table row cannot be oriented."""
    if table_allele is None:
        return af  # caller records orientation_unverified
    ta, ea, oa = table_allele.upper(), ea.upper(), (oa or "").upper()
    if ta == ea:
        return af
    if oa and ta == oa:
        return 1.0 - af
    if (ea, oa) in PALINDROMIC or not oa:
        return None  # a complement-only match cannot tell the strands apart
    if COMP.get(ta) == ea:
        return af
    if COMP.get(ta) == oa:
        return 1.0 - af
    return None


def fit_metrics(variants: list[dict], ref: dict[str, float], tgt: dict[str, float], rare_maf: float) -> dict:
    """ref / tgt map rsid -> effect-allele frequency (already oriented)."""
    w_total = sum(abs(v["weight"]) for v in variants)
    w_cov = w_dead = var_r = var_t = 0.0
    n_cov = 0
    for v in variants:
        pr, pt = ref.get(v["rsid"]), tgt.get(v["rsid"])
        if pr is None or pt is None:
            continue
        n_cov += 1
        aw = abs(v["weight"])
        w_cov += aw
        if min(pt, 1 - pt) < rare_maf:
            w_dead += aw
        w2 = v["weight"] ** 2
        var_r += w2 * pr * (1 - pr)
        var_t += w2 * pt * (1 - pt)
    return {
        "n_variants": len(variants), "n_with_af": n_cov,
        "af_coverage": (w_cov / w_total) if w_total else 0.0,
        "dead_weight": (w_dead / w_cov) if w_cov else 0.0,
        "variance_ratio": (var_t / var_r) if var_r > 0 else float("nan"),
    }


def verdict(cov: float, dead: float, ratio: float, bim_weight: float | None, th: dict = THRESHOLDS) -> str:
    if cov < th["amber"]["cov"] or not math.isfinite(ratio):
        return "INSUFFICIENT"
    def ok(t):
        return (cov >= t["cov"] and dead <= t["dead"] and ratio >= t["ratio"]
                and (bim_weight is None or bim_weight >= t["bim"]))
    if ok(th["green"]):
        return "GREEN"
    if ok(th["amber"]):
        return "AMBER"
    return "RED"


def harmonise_to_bim(variants: list[dict], bim: dict[str, tuple[str, str]]) -> dict:
    """Cohort-level harmonisation; output mirrors the `harmonisation` block of
    prs-applicability-gate.input.v2."""
    counts = {"matched": 0, "strand_flip": 0, "palindromic_excluded": 0, "missing": 0, "allele_mismatch": 0}
    loss = {k: 0.0 for k in counts}
    w_total = sum(abs(v["weight"]) for v in variants) or 1.0
    harmonised = []
    for v in variants:
        ea, oa, aw = v["effect_allele"], v["other_allele"], abs(v["weight"])
        if v["rsid"] not in bim:
            counts["missing"] += 1; loss["missing"] += aw; continue
        a1, a2 = bim[v["rsid"]][:2]
        tid = bim[v["rsid"]][2] if len(bim[v["rsid"]]) > 2 else v["rsid"]
        if (a1, a2) in PALINDROMIC or (ea, oa) in PALINDROMIC:
            counts["palindromic_excluded"] += 1; loss["palindromic_excluded"] += aw; continue
        if {ea, oa or (a2 if ea == a1 else a1)} == {a1, a2}:
            counts["matched"] += 1; harmonised.append(dict(v, target_effect_allele=ea, target_id=tid)); continue
        cea, coa = COMP.get(ea), COMP.get(oa) if oa else None
        if cea and {cea, coa or (a2 if cea == a1 else a1)} == {a1, a2}:
            counts["strand_flip"] += 1; harmonised.append(dict(v, target_effect_allele=cea, target_id=tid)); continue
        counts["allele_mismatch"] += 1; loss["allele_mismatch"] += aw
    located = len(variants) - counts["missing"]
    kept = counts["matched"] + counts["strand_flip"]
    return {
        "n_variants": len(variants), "n_matched": kept, "n_located": located,
        "status_counts": {k: v for k, v in counts.items() if v or k in ("matched", "missing")},
        "allele_mismatch_fraction": (counts["allele_mismatch"] / located) if located else None,
        "weight_loss_by_status": {k: round(v / w_total, 4) for k, v in loss.items() if v},
        "fraction_matched": kept / len(variants) if variants else 0.0,
        "fraction_abs_weight_matched": sum(abs(h["weight"]) for h in harmonised) / w_total,
        "_harmonised": harmonised,
    }


def fetch_catalog_ancestry(pgs_id: str, timeout: int = 20) -> dict | None:
    """Development-sample ancestry from the PGS Catalog REST API (optional, needs network)."""
    try:
        with urllib.request.urlopen(f"https://www.pgscatalog.org/rest/score/{pgs_id}", timeout=timeout) as r:
            d = json.load(r)
        dist = (d.get("ancestry_distribution") or {})
        out = {}
        for stage in ("gwas", "dev"):
            s = dist.get(stage) or {}
            out[stage] = {"dist": s.get("dist", {}), "count": s.get("count")}
        return out
    except Exception:
        return None


# ============================================================== reporting =======
def eur_share(anc: dict | None) -> str:
    if not anc:
        return "unknown"
    parts = []
    for stage in ("gwas", "dev"):
        d = (anc.get(stage) or {}).get("dist") or {}
        if d:
            parts.append(f"{stage}: {d.get('EUR', 0):.0f}% European")
    return "; ".join(parts) or "unknown"


def make_figure(rows: list[dict], path: Path) -> bool:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.colors import ListedColormap
    except Exception:
        return False
    scores = sorted({r["score"] for r in rows})
    pops = list(dict.fromkeys(r["population"] for r in rows))
    code = {"GREEN": 0, "AMBER": 1, "RED": 2, "INSUFFICIENT": 3}
    grid = [[code[next(r["verdict"] for r in rows if r["score"] == s and r["population"] == p)] for p in pops] for s in scores]
    fig, ax = plt.subplots(figsize=(1.6 + 1.5 * len(pops), 1.0 + 0.6 * len(scores)), dpi=150)
    ax.imshow(grid, cmap=ListedColormap(["#2E9E5B", "#E0A93B", "#C8473B", "#B9B9B9"]), vmin=0, vmax=3, aspect="auto")
    for i, s in enumerate(scores):
        for j, p in enumerate(pops):
            r = next(r for r in rows if r["score"] == s and r["population"] == p)
            ax.text(j, i, f"{r['variance_ratio']:.2f}\n{r['dead_weight']:.0%} dead", ha="center", va="center", fontsize=7, color="white")
    ax.set_xticks(range(len(pops)), [p.replace("_", " ") for p in pops], fontsize=8)
    ax.set_yticks(range(len(scores)), scores, fontsize=8)
    ax.set_title("Score fit by population (variance ratio, dead weight)", fontsize=9)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    return True


def write_tsv(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 16), b""):
            h.update(b)
    return h.hexdigest()


# ============================================================== main ============
def parse_args(argv):
    ap = argparse.ArgumentParser(description="Screen and rank polygenic scores for a target population.")
    ap.add_argument("--input", help="Scoring file(s): comma-separated paths or a directory (PGS Catalog format, .txt/.gz)")
    ap.add_argument("--population-af", help="Allele-frequency table (rsid, population, frequency, allele[, n])")
    ap.add_argument("--reference-pop", help="Population closest to the scores' training data, e.g. EUR")
    ap.add_argument("--target-pop", help="Comma-separated target populations (default: all others in the table)")
    ap.add_argument("--bim", help="Optional PLINK .bim of the target cohort for harmonisation checks")
    ap.add_argument("--multipliers", help="Optional comma-separated weights for the composite (one per score)")
    ap.add_argument("--rare-maf", type=float, default=0.01)
    ap.add_argument("--min-pop-n", type=int, default=50, help="Warn when a population's AF comes from fewer people")
    ap.add_argument("--fetch-metadata", action="store_true", help="Look up training ancestry in the PGS Catalog (network)")
    ap.add_argument("--output", required=True)
    ap.add_argument("--demo", action="store_true")
    return ap.parse_args(argv)


def main(argv=None) -> int:
    a = parse_args(argv)
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    if a.demo:
        a.input = str(EXAMPLES / "scores")
        a.population_af = str(EXAMPLES / "synthetic_population_af.tsv")
        a.reference_pop = "EUR_REF"
        a.bim = str(EXAMPLES / "synthetic_target_cohort.bim")
        a.multipliers = a.multipliers or None
    if not (a.input and a.population_af and a.reference_pop):
        print("Need --input, --population-af and --reference-pop (or --demo).", file=sys.stderr)
        return 2

    inp = Path(a.input)
    score_paths = sorted(p for p in inp.iterdir() if p.suffix in (".txt", ".gz", ".tsv")) if inp.is_dir() \
        else [Path(x) for x in a.input.split(",")]
    scores = [read_scoring_file(p) for p in score_paths]
    af, sizes, unverified = read_population_af(Path(a.population_af))
    ref_pop = a.reference_pop.upper()
    if ref_pop not in af:
        print(f"Reference population {ref_pop} not in the AF table ({', '.join(af)})", file=sys.stderr)
        return 2
    targets = [t.upper() for t in a.target_pop.split(",")] if a.target_pop else [p for p in af if p != ref_pop]
    bim = read_bim(Path(a.bim)) if a.bim else None
    mult = [float(x) for x in a.multipliers.split(",")] if a.multipliers else [1.0] * len(scores)
    notes = []
    if unverified:
        notes.append("The AF table names no allele column: frequencies were assumed to count each score's "
                     "effect allele. Check this, or a flipped table reverses dead-weight calls for common variants.")

    def oriented(pop, variants):
        d = {}
        for v in variants:
            row = af[pop].get(v["rsid"])
            if row is None:
                continue
            p = af_for_effect_allele(row[0], row[1], v["effect_allele"], v["other_allele"])
            if p is not None:
                d[v["rsid"]] = p
        return d

    fit_rows, flag_rows, harm, anc, id_matching = [], [], {}, {}, {}
    for meta, all_variants in scores:
        sid = meta["pgs_id"]
        if a.fetch_metadata and sid.upper().startswith("PGS"):
            anc[sid] = fetch_catalog_ancestry(sid)
        builds = sorted({b for v in all_variants for b in v.get("positions", {})})
        variants, af_scheme, af_loc = match_ids(all_variants, af[ref_pop])
        id_matching[sid] = {"frequencies": af_scheme, "frequencies_located": round(af_loc, 4), "builds_in_file": builds}
        if af_scheme not in ("rsID", "variant ID") and af_loc > 0:
            notes.append(f"{sid}: few variants matched the frequency table by rsID, so they were matched by "
                         f"{af_scheme} ({af_loc:.0%} located).")
        h = None
        if bim is not None:
            v_bim, bim_scheme, bim_loc = match_ids(all_variants, bim)
            h = harmonise_to_bim(v_bim, bim)
            id_matching[sid].update({"cohort": bim_scheme, "cohort_located": round(bim_loc, 4)})
            if bim_scheme not in ("rsID", "variant ID") and bim_loc >= POS_FALLBACK:
                notes.append(f"{sid}: few variants matched the cohort .bim by rsID, so they were matched by {bim_scheme} "
                             f"({bim_loc:.0%} located); the cohort appears to be on "
                             f"{bim_scheme.replace(' position', '')}.")
            elif bim_loc < POS_FALLBACK:
                notes.append(f"{sid}: only {bim_loc:.0%} of variants matched the cohort .bim, by rsID or by position in "
                             f"{', '.join(builds) or 'any build (the file gives no positions)'}. Check the cohort's "
                             "variant IDs and genome build.")
        if h:
            harm[sid] = h
        ref = oriented(ref_pop, variants)
        for pop in targets:
            if pop not in af:
                notes.append(f"Target population {pop} not in the AF table; skipped.")
                continue
            tgt = oriented(pop, variants)
            m = fit_metrics(variants, ref, tgt, a.rare_maf)
            bw = h["fraction_abs_weight_matched"] if h else None
            v = verdict(m["af_coverage"], m["dead_weight"], m["variance_ratio"], bw)
            fit_rows.append({"score": sid, "trait": meta.get("trait_reported", ""), "population": pop,
                             "population_n": sizes.get(pop), **m, "cohort_weight_kept": bw, "verdict": v,
                             "training_ancestry": eur_share(anc.get(sid)),
                             "fit_index": (min(m["variance_ratio"], 1.0) * (1 - m["dead_weight"]) * m["af_coverage"])
                             if math.isfinite(m["variance_ratio"]) else 0.0})
            for x in variants:
                pr, pt = ref.get(x["rsid"]), tgt.get(x["rsid"])
                flag = "no_frequency" if pr is None or pt is None else ("rare_in_target" if min(pt, 1 - pt) < a.rare_maf else "")
                if flag:
                    flag_rows.append({"score": sid, "population": pop, "rsid": x["rsid"], "weight": x["weight"],
                                      "af_reference": pr, "af_target": pt, "flag": flag})
        if sizes.get(ref_pop) is not None and sizes[ref_pop] < a.min_pop_n:
            notes.append(f"Reference population {ref_pop} has only {sizes[ref_pop]} people.")
    for pop in targets:
        if sizes.get(pop) is not None and sizes[pop] < a.min_pop_n:
            notes.append(f"{pop}: frequencies come from only {sizes[pop]} people, so rare-variant (dead-weight) "
                         f"calls are noisy. Treat its verdicts as provisional.")
    fit_rows.sort(key=lambda r: (r["population"], VERDICT_ORDER[r["verdict"]], -r["fit_index"]))
    for pop in targets:
        for k, r in enumerate([r for r in fit_rows if r["population"] == pop], 1):
            r["rank"] = k

    # composite scoring file (sum of multiplier * weight, harmonised to the cohort when a .bim is given)
    comp: dict[tuple, dict] = {}
    for (meta, variants), mu in zip(scores, mult):
        src = harm[meta["pgs_id"]]["_harmonised"] if bim is not None else variants
        for v in src:
            ea = v.get("target_effect_allele", v["effect_allele"])
            vid = v.get("target_id", v["rsid"])  # the cohort's own ID when harmonised to a .bim
            key = (vid, ea)
            c = comp.setdefault(key, {"rsid": vid, "effect_allele": ea, "weight": 0.0, "n_scores": 0})
            c["weight"] += mu * v["weight"]
            c["n_scores"] += 1
    comp_rows = sorted(comp.values(), key=lambda r: r["rsid"])

    # ---------------- outputs
    (out / "tables").mkdir(exist_ok=True)
    cols = ["rank", "population", "score", "verdict", "fit_index", "variance_ratio", "dead_weight", "af_coverage",
            "cohort_weight_kept", "n_variants", "n_with_af", "population_n", "training_ancestry", "trait"]
    write_tsv(out / "tables/fit_summary.tsv", fit_rows, cols)
    write_tsv(out / "tables/variant_flags.tsv", flag_rows, ["score", "population", "rsid", "weight", "af_reference", "af_target", "flag"])
    write_tsv(out / "tables/composite_score.tsv", comp_rows, ["rsid", "effect_allele", "weight", "n_scores"])
    if harm:
        (out / "gate_evidence").mkdir(exist_ok=True)
        for sid, h in harm.items():
            (out / "gate_evidence" / f"{sid}.harmonisation.json").write_text(json.dumps(
                {"schema_fragment": "prs-applicability-gate.input.v2#/harmonisation",
                 "harmonisation": {k: v for k, v in h.items() if not k.startswith("_")}}, indent=2))
    fig_ok = make_figure(fit_rows, out / "figures/fit_heatmap.png")

    demo_note = ("> **SYNTHETIC DEMO DATA.** Scores, populations and frequencies are simulated. "
                 "Population names are illustrative labels, not real cohorts.\n\n") if a.demo else ""
    L = [f"# CARML Fit-Check report", "", demo_note.rstrip(), "",
         f"**Scores:** {', '.join(m['pgs_id'] for m, _ in scores)}  ",
         f"**Allele frequencies:** {Path(a.population_af).name} · reference population **{ref_pop}** · "
         f"rare-variant threshold MAF < {a.rare_maf}  ",
         f"**Cohort check:** {Path(a.bim).name if a.bim else 'not run (no .bim given)'}", "",
         "## Which score fits each population?", ""]
    for pop in targets:
        rows = [r for r in fit_rows if r["population"] == pop]
        if not rows:
            continue
        n = sizes.get(pop)
        L += [f"### {pop.replace('_', ' ')}" + (f" (frequencies from {n} people)" if n else ""), "",
              "| Rank | Score | Verdict | Signal kept (variance ratio) | Dead weight | AF coverage | Cohort weight kept |",
              "|---|---|---|---|---|---|---|"]
        for r in rows:
            ck = "–" if r["cohort_weight_kept"] is None else f"{r['cohort_weight_kept']:.0%}"
            L.append(f"| {r['rank']} | {r['score']} | {ICON[r['verdict']]} {r['verdict']} | {r['variance_ratio']:.2f} | "
                     f"{r['dead_weight']:.0%} | {r['af_coverage']:.0%} | {ck} |")
        best = rows[0]
        L += ["", f"**Best candidate for {pop.replace('_', ' ')}:** {best['score']} ({best['verdict']}).", ""]
    if fig_ok:
        L += ["![Fit heatmap](figures/fit_heatmap.png)", ""]
    if harm:
        L += ["## Cohort harmonisation", "", "| Score | Matched | Strand flips | Palindromic dropped | Missing | Weight kept |", "|---|---|---|---|---|---|"]
        for sid, h in harm.items():
            sc = h["status_counts"]
            L.append(f"| {sid} | {h['n_matched']}/{h['n_variants']} | {sc.get('strand_flip', 0)} | "
                     f"{sc.get('palindromic_excluded', 0)} | {sc.get('missing', 0)} | {h['fraction_abs_weight_matched']:.0%} |")
        L += ["", "Evidence files for `prs-applicability-gate` are in `gate_evidence/`.", ""]
    L += ["## How to read this", "",
          "- **Signal kept (variance ratio)**: the score's expected genetic variance in this population relative to the reference, "
          "from allele frequencies alone. 0.60 means about 60% of the signal survives frequency differences.",
          "- **Dead weight**: share of the score's weight on variants that are rare (or absent) in this population, so they add almost nothing there.",
          "- **Verdict**: GREEN = likely fit for further testing; AMBER = usable with caution; RED = poor fit; "
          "INSUFFICIENT = too few frequencies to judge. Thresholds are policy choices (see SKILL.md).", "",
          "## Limits", "",
          "- This is a **screen, not an accuracy estimate**. It captures allele-frequency differences only, not LD, "
          "different effect sizes, environment or causal variants missing from the score.",
          "- Validate the shortlisted score on real outcomes before any use.", ""]
    if notes:
        L += ["## Notes", ""] + [f"- {n}" for n in dict.fromkeys(notes)] + [""]
    L += ["---", "", f"*{DISCLAIMER}*", ""]
    (out / "report.md").write_text("\n".join(l for l in L if l is not None))

    summary = {"n_scores": len(scores), "reference_population": ref_pop, "target_populations": targets,
               "best_by_population": {p: next((r["score"] for r in fit_rows if r["population"] == p), None) for p in targets},
               "verdict_counts": {k: sum(r["verdict"] == k for r in fit_rows) for k in VERDICT_ORDER}}
    data = {"fit": fit_rows, "notes": list(dict.fromkeys(notes)), "synthetic_demo": a.demo, "id_matching": id_matching,
            "harmonisation": {k: {kk: vv for kk, vv in v.items() if not kk.startswith("_")} for k, v in harm.items()}}
    in_sum = sha256(Path(a.population_af))
    if HAS_CLAWBIO:
        ds = [Dataset("clawbio", f"skills/{SKILL_NAME}/examples/synthetic_population_af.tsv", "synthetic")] if a.demo else []
        if a.fetch_metadata:
            ds.append(Dataset("https://www.pgscatalog.org", "rest/score", "live"))
        write_result_json(out, SKILL_NAME, skill_version(__file__), summary, data, input_checksum=in_sum, datasets=ds)
        args = ["--demo"] if a.demo else [
            "--input", *(ReproPath(p) for p in [Path(a.input)]), "--population-af", ReproPath(Path(a.population_af)),
            "--reference-pop", ref_pop] + (["--bim", ReproPath(Path(a.bim))] if a.bim else [])
        write_portable_commands_sh(out, ReproCommand(script_path=Path("skills/carml-fit-check/carml_fit_check.py"), args=["--output", ReproPath(out, "output_dir"), *args], comment="Reproduce this carml-fit-check run"),
                                   repo_root=REPO_ROOT)
        write_environment_yml(out, "clawbio-carml-fit-check", pip_deps=["matplotlib"])
        write_checksums([p for p in out.rglob("*") if p.is_file() and "reproducibility" not in p.parts], out, anchor=out)
    else:
        (out / "result.json").write_text(json.dumps({"skill": SKILL_NAME, "summary": summary, "data": data}, indent=2, default=str))
        rp = out / "reproducibility"
        rp.mkdir(exist_ok=True)
        (rp / "commands.sh").write_text("python " + " ".join([Path(__file__).name] + (argv or sys.argv[1:])) + "\n")
        (rp / "checksums.sha256").write_text("".join(f"{sha256(p)}  {p.relative_to(out)}\n"
                                                     for p in sorted(out.rglob("*")) if p.is_file() and "reproducibility" not in p.parts))
    print(f"Report: {out / 'report.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
