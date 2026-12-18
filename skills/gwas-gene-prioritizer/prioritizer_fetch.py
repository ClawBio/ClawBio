#!/usr/bin/env python3
"""Fetch the public inputs for a gwas-gene-prioritizer case study, in the region skills' formats.

The analysis reads only files laid out as the region skills write them:

    <data_dir>/gwas/variants.tsv             gwas-catalog-region-fetch
    <data_dir>/eqtl/<dataset_id>/variants.tsv eqtl-catalogue-region-fetch (all molecular traits)
    <data_dir>/ld/ld_pairs.tsv               ld-1000g-region-compute
    <data_dir>/genes.tsv, manifest.json

Where pysam and plink are available, run those skills and point --data-dir at
their outputs. This script is the pysam-free transport for machines that
cannot install pysam (native Windows): it range-reads the same tabix-indexed
FTP files over HTTP, then hands every row to the region skills' own code
(`_normalise_row`, `collapse_duplicate_rsid_rows`, `_write_canonical_tsv`), so
the files it writes are the files those skills would write.

LD differs from ld-1000g-region-compute (plink on 1000 Genomes VCFs): r² comes
from Ensembl REST on the same 1000 Genomes phase 3 panel, for every lead-partner
pair the analysis needs, and is written in ld_pairs.tsv format.

Only public data are touched; nothing about the user is sent anywhere.

Usage:
    python prioritizer_fetch.py --case case_studies/case_b_stard10.json --output data/case_b_stard10
    python prioritizer_fetch.py --case ... --output ... --raw-dir <dir of earlier raw slices>
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import gzip
import importlib.util
import json
import os
import struct
import sys
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
SKILLS = HERE.parent
USER_AGENT = "ClawBio-gwas-gene-prioritizer/0.3"
ENSEMBL = "https://rest.ensembl.org"


def _load(name: str, rel: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILLS / rel)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)  # type: ignore[union-attr]
    return mod


def gwas_fetch():
    return _load("gwas_catalog_region_fetch", "gwas-catalog-region-fetch/gwas_catalog_region_fetch.py")


def eqtl_fetch():
    return _load("eqtl_catalogue_region_fetch", "eqtl-catalogue-region-fetch/eqtl_catalogue_region_fetch.py")


# ---------------------------------------------------------------------------
# HTTP helpers
# ---------------------------------------------------------------------------
def _get(url: str, start: int | None = None, end: int | None = None,
         accept: str | None = None, retries: int = 4) -> bytes:
    last: Exception | None = None
    for attempt in range(retries):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        if start is not None:
            req.add_header("Range", f"bytes={start}-{end}")
        if accept:
            req.add_header("Accept", accept)
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                return r.read()
        except urllib.error.HTTPError as exc:
            if exc.code == 429:
                time.sleep(float(exc.headers.get("Retry-After", 2)))
            last = exc
            if exc.code in (400, 404):
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
            last = exc
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"GET failed after {retries} attempts: {url}: {last}")


# ---------------------------------------------------------------------------
# Tabix over HTTP (no pysam)
# ---------------------------------------------------------------------------
@contextlib.contextmanager
def _atomic_open(path: Path):
    """Write to a sibling `<name>.part`; move it to `path` only if the block finishes.

    A download or write that fails part-way leaves nothing at `path`, so `fetch_case`'s
    "file exists" cache check can only ever find a complete file.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    try:
        with open(part, "w", encoding="utf-8", newline="\n") as fh:
            yield fh
        os.replace(part, path)
    except BaseException:
        part.unlink(missing_ok=True)
        raise


def _reg2bins(beg: int, end: int) -> list[int]:
    end -= 1
    bins = [0]
    for shift, off in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)):
        bins.extend(range(off + (beg >> shift), off + (end >> shift) + 1))
    return bins


def _parse_tbi(raw: bytes):
    d = gzip.decompress(raw)
    if d[:4] != b"TBI\x01":
        raise ValueError("not a tabix index")
    n_ref, _fmt, col_seq, col_beg, _col_end, _meta, _skip, l_nm = struct.unpack("<8i", d[4:36])
    names = [n.decode() for n in d[36:36 + l_nm].split(b"\x00")[:n_ref]]
    p = 36 + l_nm
    refs = []
    for _ in range(n_ref):
        (n_bin,) = struct.unpack("<i", d[p:p + 4])
        p += 4
        bins: dict[int, list[tuple[int, int]]] = {}
        for _ in range(n_bin):
            b, n_chunk = struct.unpack("<Ii", d[p:p + 8])
            p += 8
            bins[b] = [struct.unpack("<QQ", d[p + 16 * i:p + 16 * i + 16]) for i in range(n_chunk)]
            p += 16 * n_chunk
        (n_intv,) = struct.unpack("<i", d[p:p + 4])
        p += 4
        ioff = struct.unpack(f"<{n_intv}Q", d[p:p + 8 * n_intv])
        p += 8 * n_intv
        refs.append((bins, ioff))
    return names, refs, col_seq, col_beg


def _inflate_bgzf(data: bytes) -> bytes:
    out, p = [], 0
    while p + 18 <= len(data):
        bsize = struct.unpack("<H", data[p + 16:p + 18])[0] + 1
        if p + bsize > len(data):
            break
        out.append(zlib.decompress(data[p + 18:p + bsize - 8], -15))
        p += bsize
    return b"".join(out)


def tabix_region(url: str, chrom: str, beg: int, end: int, out_path: Path,
                 tbi_url: str | None = None, step: int = 200_000) -> int:
    """Write header + rows overlapping chrom:beg-end (1-based, inclusive) to out_path; return the row count."""
    names, refs, col_seq, col_beg = _parse_tbi(_get(tbi_url or url + ".tbi"))
    if chrom not in names:
        raise KeyError(f"{chrom} not in index ({names[:5]}...)")
    bins, ioff = refs[names.index(chrom)]
    header = _inflate_bgzf(_get(url, 0, 300_000)).decode().split("\n", 1)[0]
    n = 0
    seen_last = 0
    with _atomic_open(out_path) as fh:
        fh.write(header + "\n")
        for s in range(beg, end + 1, step):
            e = min(s + step - 1, end)
            minoff = ioff[min((s - 1) >> 14, len(ioff) - 1)] if ioff else 0
            chunks = [c for b in _reg2bins(s - 1, e) for c in bins.get(b, []) if c[1] > minoff]
            if not chunks:
                continue
            c0 = min(c[0] for c in chunks) >> 16
            c1 = max(c[1] for c in chunks) >> 16
            text = _inflate_bgzf(_get(url, c0, c1 + 65_536 + 64)).decode()
            for line in text.split("\n"):
                f = line.split("\t")
                if len(f) < max(col_seq, col_beg) or f[col_seq - 1] != chrom:
                    continue
                try:
                    pos = int(f[col_beg - 1])
                except ValueError:
                    continue
                if s <= pos <= e and pos >= seen_last:
                    fh.write(line + "\n")
                    n += 1
            seen_last = e + 1
    return n


def _raw_rows(path: Path) -> list[dict[str, str]]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------------------
# Conversion through the region skills' own code
# ---------------------------------------------------------------------------
def write_gwas_variants(raw: Path, accession: str, out: Path) -> tuple[int, dict[str, str]]:
    """Raw GWAS Catalog harmonised rows -> gwas-catalog-region-fetch variants.tsv.

    Returns the row count and an identity -> rsID map (for Ensembl LD, which is keyed by rsID).
    """
    gf = gwas_fetch()
    variants, rsids = [], {}
    for row in _raw_rows(raw):
        v = gf._normalise_row(row)
        if v is None:
            continue
        variants.append(v)
        rs = (row.get("rsid") or row.get("hm_rsid") or "").strip()
        if rs.startswith("rs"):
            a, b = sorted((v.ref, v.alt))
            rsids[f"{v.chromosome}_{v.position}_{a}_{b}"] = rs
    out.parent.mkdir(parents=True, exist_ok=True)
    gf._write_canonical_tsv(SimpleNamespace(accession=accession, variants=variants), out)
    return len(variants), rsids


def write_eqtl_variants(raw: Path, dataset_id: str, out: Path) -> dict:
    """Raw eQTL Catalogue rows -> eqtl-catalogue-region-fetch variants.tsv (duplicate rsID rows collapsed)."""
    ef = eqtl_fetch()
    variants = [ef._normalise_row(r) for r in _raw_rows(raw)]
    res = ef.collapse_duplicate_rsid_rows(variants, dataset_id=dataset_id)
    out.parent.mkdir(parents=True, exist_ok=True)
    ef._write_canonical_tsv(SimpleNamespace(dataset_id=dataset_id, variants=res.kept), out)
    return {"rows": len(res.kept), "collapsed_duplicate_rsid_rows": len(res.collapsed)}


# ---------------------------------------------------------------------------
# Ensembl REST: candidate genes and LD
# ---------------------------------------------------------------------------
def ensembl_json(path: str):
    return json.loads(_get(ENSEMBL + path, accept="application/json"))


def candidate_genes(chrom: str, lead_pos: int, window: int, out_path: Path) -> int:
    """Protein-coding genes whose TSS is within ±window of the lead."""
    lo, hi = max(1, lead_pos - window - 3_000_000), lead_pos + window + 3_000_000
    genes = []
    for s in range(lo, hi, 4_000_000):  # Ensembl caps overlap queries at 5 Mb
        e = min(s + 4_000_000 - 1, hi)
        genes += ensembl_json(f"/overlap/region/human/{chrom}:{s}-{e}?feature=gene;biotype=protein_coding")
    seen, rows = set(), []
    for g in genes:
        if g["id"] in seen:
            continue
        seen.add(g["id"])
        tss = g["start"] if g["strand"] == 1 else g["end"]
        if abs(tss - lead_pos) <= window:
            rows.append((g["id"], g.get("external_name") or g["id"], chrom, tss, g["strand"]))
    rows.sort(key=lambda r: r[3])
    with _atomic_open(out_path) as fh:
        fh.write("gene_id\tsymbol\tchrom\ttss\tstrand\n")
        fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    return len(rows)


def ld_pair(rs1: str, rs2: str, population: str) -> float | None:
    if rs1 == rs2:
        return 1.0
    try:
        res = ensembl_json(f"/ld/human/pairwise/{rs1}/{rs2}?population_name={population}")
    except Exception:  # noqa: BLE001 - absent pair: recorded as not tested
        return None
    return float(res[0]["r2"]) if res else None


def ensembl_release() -> str:
    try:
        return ",".join(str(x) for x in ensembl_json("/info/data")["releases"])
    except Exception:  # noqa: BLE001
        return "unknown"


class RecordingEnsemblLD:
    """LD provider for one pass of the analysis: asks Ensembl for each pair it needs and records it."""

    def __init__(self, rsids: dict[str, str], population: str):
        self.rsids, self.population = rsids, population
        self.pairs: dict[tuple[str, str], float | None] = {}
        self.source = f"Ensembl REST ld/pairwise, {population}"

    def r2(self, a, b):
        ra, rb = self.rsids.get(a.identity), self.rsids.get(b.identity)
        if not (ra and rb):
            return None
        key = (a.variant_id, b.variant_id)
        if key not in self.pairs:
            self.pairs[key] = ld_pair(ra, rb, self.population)
            time.sleep(0.07)  # stay under Ensembl's 15 requests/s
        return self.pairs[key]


def write_ld_pairs(data_dir: Path, cfg: dict, rsids: dict[str, str]) -> dict:
    """Run the analysis once against Ensembl and write every pair it needed as ld_pairs.tsv."""
    gp = _load("gwas_gene_prioritizer", "gwas-gene-prioritizer/gwas_gene_prioritizer.py")
    pop = cfg.get("ld_population", "1000GENOMES:phase_3:EUR")
    gwas = gp.cr.load_regional_sumstats(data_dir / "gwas" / "variants.tsv")
    genes = __import__("pandas").read_csv(data_dir / "genes.tsv", sep="\t")
    eqtl = []
    for e in cfg["eqtl"]:
        p = data_dir / "eqtl" / e["dataset_id"] / "variants.tsv"
        eqtl.append({**e, "by_gene": gp.read_eqtl_by_gene(p) if p.exists() else {}})
    rec = RecordingEnsemblLD(rsids, pop)
    res = gp.prioritise(gwas, genes, eqtl, None, rec, cfg.get("params", {}), cfg["gwas"].get("trait_type", "cc"))
    lead = res["locus"]["lead_variant"]
    out = data_dir / "ld" / "ld_pairs.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with _atomic_open(out) as fh:
        fh.write("# ld_pairs.tsv in ld-1000g-region-compute format\n")
        fh.write(f"# panel: Ensembl REST ld/human/pairwise {pop}\n")
        fh.write("\t".join(["lead_variant_id", "partner_variant_id", "r2", "dprime", "panel_id", "super_pop"]) + "\n")
        for (a, b), r2 in sorted(rec.pairs.items()):
            if r2 is None or lead not in (a, b) or a == b:
                continue
            partner = b if a == lead else a
            fh.write(f"{lead}\t{partner}\t{r2:.6f}\t\tensembl_rest_{pop}\t{pop.rsplit(':', 1)[-1]}\n")
            n += 1
    return {"pairs_requested": len(rec.pairs), "pairs_written": n,
            "pairs_not_available": sum(1 for v in rec.pairs.values() if v is None)}


# ---------------------------------------------------------------------------
# Case-study fetch
# ---------------------------------------------------------------------------
def _accession(url: str) -> str:
    return url.rstrip("/").split("/")[-1].split(".")[0]


def fetch_case(case: dict, out_dir: Path, raw_dir: Path | None = None) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_dir = raw_dir or (out_dir / "raw")
    raw_dir.mkdir(parents=True, exist_ok=True)
    chrom, pos, win = str(case["chrom"]), int(case["lead_pos"]), int(case.get("window", 1_000_000))
    beg, end = max(1, pos - win), pos + win
    rel = ensembl_release()
    manifest: dict = {"case": case["name"], "region": f"{chrom}:{beg}-{end}", "files": {},
                      "retrieved": time.strftime("%Y-%m-%d"), "ensembl_release": rel,
                      "transport": "prioritizer_fetch.py (HTTP range reads; rows written by the region skills' code)"}

    g = case["gwas"]
    raw = raw_dir / "gwas.tsv"
    if not raw.exists():
        tabix_region(g["url"], chrom, beg, end, raw)
    n, rsids = write_gwas_variants(raw, _accession(g["url"]), out_dir / "gwas" / "variants.tsv")
    manifest["files"]["gwas/variants.tsv"] = {"source": g["source"], "url": g["url"], "rows": n,
                                              "written_by": "gwas-catalog-region-fetch _write_canonical_tsv"}
    print(f"gwas: {n} rows", file=sys.stderr)

    n = candidate_genes(chrom, pos, win, out_dir / "genes.tsv")
    manifest["files"]["genes.tsv"] = {"source": "Ensembl REST overlap/region (protein_coding)", "rows": n}
    manifest["genes_source"] = f"Ensembl REST (release {rel}): candidate genes (GENCODE protein-coding)"

    for e in case["eqtl"]:
        raw = raw_dir / f"eqtl_{e['dataset_id']}.tsv"
        name = f"eqtl/{e['dataset_id']}/variants.tsv"
        try:
            if not raw.exists():
                tabix_region(e["url"], chrom, beg, end, raw)
            info = write_eqtl_variants(raw, e["dataset_id"], out_dir / name)
            manifest["files"][name] = {"source": e["source"], "url": e["url"], **info,
                                       "written_by": "eqtl-catalogue-region-fetch _write_canonical_tsv"}
        except Exception as exc:  # noqa: BLE001 - recorded; the analysis reports the tissue as not tested
            manifest["files"][name] = {"source": e["source"], "error": str(exc)}
        print(f"{name}: {manifest['files'][name]}", file=sys.stderr)

    manifest["files"]["ld/ld_pairs.tsv"] = write_ld_pairs(out_dir, case, rsids)
    pop = case.get("ld_population", "1000GENOMES:phase_3:EUR")
    manifest["services"] = [
        {"namespace": ENSEMBL, "name": "overlap/region", "version": f"release-{rel}"},
        {"namespace": ENSEMBL, "name": f"ld/human/pairwise/{pop}", "version": f"release-{rel}"},
    ]
    with _atomic_open(out_dir / "manifest.json") as fh:  # written last: present only if the fetch completed
        fh.write(json.dumps(manifest, indent=2))
    return manifest


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--case", required=True, help="case-study JSON")
    ap.add_argument("--output", required=True, help="data directory to write")
    ap.add_argument("--raw-dir", help="reuse raw slices already fetched (gwas.tsv, eqtl_<id>.tsv)")
    a = ap.parse_args()
    case = json.loads(Path(a.case).read_text(encoding="utf-8"))
    fetch_case(case, Path(a.output), Path(a.raw_dir) if a.raw_dir else None)
    return 0


if __name__ == "__main__":
    sys.exit(main())
