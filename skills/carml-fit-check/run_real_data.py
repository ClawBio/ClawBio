#!/usr/bin/env python3
"""Run CARML Fit-Check on REAL public data (needs internet; standard library only).

1. Finds published scores for a trait in the PGS Catalog (by name or ID, or the score IDs you
   give), skipping very large ones, and downloads their GRCh38 harmonised scoring files.
2. Looks up real allele frequencies for every score variant in Ensembl, for the target
   ancestries you choose (1000 Genomes populations or groups, gnomAD groups incl. Middle Eastern).
3. Runs carml_fit_check.py and writes the report.

Usage (from the ClawBio folder):
    python skills/carml-fit-check/run_real_data.py                                  # CAD, default ancestries
    python skills/carml-fit-check/run_real_data.py --trait "type 2 diabetes" --target-ancestry MID,AFR,SAS
    python skills/carml-fit-check/run_real_data.py --trait EFO_0004611 --target-ancestry LWK,YRI --reference-ancestry GBR
    python skills/carml-fit-check/run_real_data.py --list-ancestries

No genotypes are used. Only rsIDs are sent to Ensembl; only trait names and score IDs to the PGS Catalog.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

PGS_REST = "https://www.pgscatalog.org/rest"
ENSEMBL = "https://rest.ensembl.org/variation/homo_sapiens?pops=1"
# position -> rsID for scores published without rsIDs (Ensembl VEP, one server per genome build)
VEP = {"GRCh38": "https://rest.ensembl.org/vep/homo_sapiens/region?pick=1",
       "GRCh37": "https://grch37.rest.ensembl.org/vep/homo_sapiens/region?pick=1"}
BUILDS = {"hg19": "GRCh37", "grch37": "GRCh37", "hg38": "GRCh38", "grch38": "GRCh38"}
UA = "clawbio-carml-fit-check/0.1"
DEFAULT_TRAIT = "MONDO_0005010"  # coronary artery disease (was EFO_0001645 until the PGS Catalog moved it)

# 1000 Genomes phase 3: code -> (description, people)
KG = {
    "ACB": ("African Caribbean, Barbados", 96), "ASW": ("African American, SW USA", 61),
    "BEB": ("Bengali, Bangladesh", 86), "CDX": ("Dai, China", 93), "CEU": ("Utah, N/W European ancestry", 99),
    "CHB": ("Han Chinese, Beijing", 103), "CHS": ("Han Chinese, South", 105), "CLM": ("Colombian, Medellin", 94),
    "ESN": ("Esan, Nigeria", 99), "FIN": ("Finnish", 99), "GBR": ("British", 91), "GIH": ("Gujarati, India", 103),
    "GWD": ("Gambian", 113), "IBS": ("Iberian, Spain", 107), "ITU": ("Telugu, India", 102),
    "JPT": ("Japanese", 104), "KHV": ("Kinh, Vietnam", 99), "LWK": ("Luhya, Kenya", 99),
    "MSL": ("Mende, Sierra Leone", 85), "MXL": ("Mexican ancestry, LA", 64), "PEL": ("Peruvian, Lima", 85),
    "PJL": ("Punjabi, Pakistan", 96), "PUR": ("Puerto Rican", 104), "STU": ("Sri Lankan Tamil", 102),
    "TSI": ("Tuscan, Italy", 107), "YRI": ("Yoruba, Nigeria", 108),
    "AFR": ("1000G African (all)", 661), "AMR": ("1000G admixed American (all)", 347),
    "EAS": ("1000G East Asian (all)", 504), "EUR": ("1000G European (all)", 503), "SAS": ("1000G South Asian (all)", 489),
}
# gnomAD genome groups (Ensembl gives frequencies, not counts)
GNOMAD = {"mid": "Middle Eastern", "afr": "African/African American", "amr": "Admixed American", "asj": "Ashkenazi Jewish",
          "eas": "East Asian", "fin": "Finnish", "nfe": "Non-Finnish European", "sas": "South Asian", "ami": "Amish"}
DEFAULT_TARGETS = "GBR,LWK,YRI,PJL,GIH,MID"
DEFAULT_REFERENCE = "CEU"


def resolve_ancestry(code):
    """User code -> (Ensembl population, report label, n). Accepts 1000G codes (LWK, EUR), MID (gnomAD Middle
    Eastern genomes, since 1000 Genomes has none) and gnomAD groups as gnomad-<group> or gnomade-<group> (exomes)."""
    c = code.strip()
    if c.upper() in KG:
        u = c.upper()
        return f"1000GENOMES:phase_3:{u}", u, KG[u][1]
    if c.upper() == "MID":
        c = "gnomad-mid"
    m = re.fullmatch(r"gnomad(e?)-(\w+)", c.lower())
    if m and m.group(2) in GNOMAD:
        src = "gnomADe" if m.group(1) else "gnomADg"
        return f"{src}:{m.group(2)}", f"{'GNOMADE' if m.group(1) else 'GNOMAD'}_{m.group(2).upper()}", None
    sys.exit(f"Unknown ancestry '{code}'. Run with --list-ancestries to see the options.")


def list_ancestries():
    print("1000 Genomes populations (people):")
    for k, (d, n) in KG.items():
        print(f"  {k:5s} {d} ({n})")
    print("gnomAD groups (genomes; use gnomade-<group> for exomes):")
    print("  MID   shortcut for gnomad-mid, Middle Eastern")
    for k, d in GNOMAD.items():
        print(f"  gnomad-{k:4s} {d}")


def get_json(url, data=None, tries=4, timeout=60):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=json.dumps(data).encode() if data else None,
                                         headers={"Content-Type": "application/json", "Accept": "application/json",
                                                  "User-Agent": UA})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.load(r)
        except Exception as e:  # rate limits and timeouts: back off and retry
            if k == tries - 1:
                raise
            print(f"  retry after error: {e}")
            time.sleep(5 * (k + 1))


def resolve_trait(trait):
    """A PGS Catalog trait ID (EFO_/MONDO_/HP_...) is used as is; a name is looked up in the Catalog."""
    if re.fullmatch(r"[A-Za-z]+_\d+", trait.strip()):
        return trait.strip()
    res = get_json(f"{PGS_REST}/trait/search?term={urllib.parse.quote(trait)}").get("results", [])
    nsc = lambda r: len(r.get("associated_pgs_ids", [])) + len(r.get("child_associated_pgs_ids", []))
    res = [r for r in res if nsc(r) > 0]
    if not res:
        sys.exit(f"No PGS Catalog trait matches '{trait}'. Try another name, or browse https://www.pgscatalog.org/browse/traits/")
    exact = [r for r in res if r["label"].lower() == trait.strip().lower()]
    best = exact[0] if exact else max(res, key=nsc)
    print(f"  trait '{trait}' -> {best['id']} ({best['label']}, {nsc(best)} scores)")
    others = [r for r in res if r is not best][:5]
    if others:
        print("  other matches (pass the ID with --trait to use one): "
              + "; ".join(f"{r['id']} {r['label']} ({nsc(r)})" for r in others))
    return best["id"]


def eur_dev_share(s):
    d = ((s.get("ancestry_distribution") or {}).get("dev") or {}).get("dist") or {}
    return d.get("EUR", 0) if d else None


def pick_scores(trait, ids, max_variants, n_each):
    if ids:
        return [get_json(f"{PGS_REST}/score/{i}") for i in ids]
    url, found = f"{PGS_REST}/score/search?trait_id={trait}&include_children=1", []
    while url:
        page = get_json(url)
        found += page.get("results", [])
        url = page.get("next")
    if not found:
        sys.exit(f"No PGS Catalog scores for trait {trait}. The Catalog renames trait IDs from time to time; "
                 f"pass the trait name instead (--trait \"coronary artery disease\").")
    small = [s for s in found if 20 <= (s.get("variants_number") or 0) <= max_variants]
    if not small:
        sys.exit(f"All {len(found)} scores for {trait} have more than {max_variants} variants; raise --max-variants "
                 "(each variant takes about a second to look up in Ensembl).")
    euro = [s for s in small if (eur_dev_share(s) or 0) >= 90]
    diverse = [s for s in small if eur_dev_share(s) is not None and eur_dev_share(s) < 80]
    key = lambda s: -(s.get("variants_number") or 0)
    chosen = sorted(euro, key=key)[:n_each] + sorted(diverse, key=key)[:n_each]
    return chosen or sorted(small, key=key)[: 2 * n_each]


def download_score(s, outdir):
    hm = ((s.get("ftp_harmonized_scoring_files") or {}).get("GRCh38") or {}).get("positions")
    url = (hm or s["ftp_scoring_file"]).replace("http://", "https://").replace("ftp://", "https://")
    dest = outdir / f"{s['id']}.txt.gz"
    if not dest.exists():
        urllib.request.urlretrieve(url, dest)
    rsids, no_rsid, meta = set(), [], {}
    with gzip.open(dest, "rt") as fh:
        header = None
        for line in fh:
            if line.startswith("#"):
                if "=" in line:
                    k, v = line.lstrip("#").strip().split("=", 1)
                    meta[k.strip()] = v.strip()
                continue
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if header is None:
                header = p
                continue
            r = dict(zip(header, p))
            rs = r.get("hm_rsID") or r.get("rsID") or ""
            if rs.startswith("rs"):
                rsids.add(rs)
                continue
            # no rsID: keep the position (harmonised GRCh38 first, else as published) to look the rsID up
            ea, oa = (r.get("effect_allele") or "").upper(), (r.get("other_allele") or r.get("hm_inferOtherAllele") or "").upper()
            for c, pos, build in ((r.get("hm_chr"), r.get("hm_pos"), meta.get("HmPOS_build")),
                                  (r.get("chr_name"), r.get("chr_position"), meta.get("genome_build"))):
                b = BUILDS.get((build or "").lower())
                if c and pos and b and len(ea) == 1 and len(oa) == 1:
                    no_rsid.append((b, c.replace("chr", ""), pos, ea, oa))
                    break
    return dest, rsids, no_rsid


def rsids_from_positions(variants, cache_dir=None, batch_size=100, workers=4):
    """(build, chr, pos, effect, other) -> {(build, 'chr:pos'): rsID}, from Ensembl VEP on that build's server.
    The scoring file does not say which allele is the reference, and VEP reports the known variant only when the
    reference comes first, so each variant is sent in both orders; an rsID is kept when its alleles include both."""
    jobs = []
    for b in VEP:
        lines = sorted({f"{c} {pos} . {x} {y} . . ." for bb, c, pos, ea, oa in variants if bb == b
                        for x, y in ((ea, oa), (oa, ea))})
        jobs += [(b, lines[i:i + 2 * batch_size]) for i in range(0, len(lines), 2 * batch_size)]
    if cache_dir:
        cache_dir.mkdir(parents=True, exist_ok=True)

    def one(job):
        b, chunk = job
        f = cache_dir / ("vep_" + hashlib.sha1((b + "|".join(chunk)).encode()).hexdigest()[:16] + ".json") if cache_dir else None
        if f and f.exists():
            return b, json.loads(f.read_text())
        res = get_json(VEP[b], {"variants": chunk}, tries=6, timeout=300) or []
        if f:
            f.write_text(json.dumps(res))
        return b, res

    found, done_n = {}, 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for fu in as_completed([ex.submit(one, j) for j in jobs]):
            b, res = fu.result()
            for r in res:
                parts = r.get("input", "").split()
                if len(parts) < 5:
                    continue
                want = {parts[3], parts[4]}
                for cv in r.get("colocated_variants", []):
                    vid = cv.get("id", "")
                    if vid.startswith("rs") and want <= set((cv.get("allele_string") or "").split("/")):
                        found[(b, f"{parts[0]}:{parts[1]}")] = vid
                        break
            done_n += 1
            print(f"  rsID lookup: {done_n}/{len(jobs)} batches", flush=True)
    return found


def fetch_frequencies(rsids, pops, cache_dir=None, batch_size=50, workers=4):
    """Ensembl population frequencies for rsIDs. pops: Ensembl population -> (label, n).
    Small batches run 4 at a time (Ensembl takes about a second per variant); each finished batch is saved
    in cache_dir, keyed by its rsIDs, so an interrupted or repeated run reuses it."""
    ids = sorted(rsids)
    batches = [ids[i:i + batch_size] for i in range(0, len(ids), batch_size)]
    if cache_dir:
        cache_dir.mkdir(parents=True, exist_ok=True)

    def one(chunk):
        f = cache_dir / (hashlib.sha1(",".join(chunk).encode()).hexdigest()[:16] + ".json") if cache_dir else None
        if f and f.exists():
            return json.loads(f.read_text())
        res = get_json(ENSEMBL, {"ids": chunk}, tries=6, timeout=300) or {}
        if f:
            f.write_text(json.dumps(res))
        return res

    rows, seen_pops, done_n = [], set(), 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(one, c): c for c in batches}
        for fu in as_completed(futs):
            for rs, rec in fu.result().items():
                done = set()
                for p in rec.get("populations", []):
                    name = p.get("population")
                    seen_pops.add(name)
                    if name in pops and name not in done and p.get("frequency") is not None:
                        label, n = pops[name]
                        rows.append(f"{rs}\t{label}\t{p['frequency']}\t{p['allele']}\t{n or ''}")
                        done.add(name)
            done_n += len(futs[fu])
            print(f"  frequencies: {done_n}/{len(ids)} variants", flush=True)
    return rows, seen_pops


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trait", default=DEFAULT_TRAIT,
                    help="Trait name (e.g. \"type 2 diabetes\") or PGS Catalog trait ID (default: coronary artery disease)")
    ap.add_argument("--pgs-ids", help="Comma-separated PGS IDs (overrides --trait)")
    ap.add_argument("--target-ancestry", default=DEFAULT_TARGETS,
                    help=f"Comma-separated populations to check the scores in (default: {DEFAULT_TARGETS}); see --list-ancestries")
    ap.add_argument("--reference-ancestry", default=DEFAULT_REFERENCE,
                    help=f"Population closest to the scores' training data (default: {DEFAULT_REFERENCE})")
    ap.add_argument("--list-ancestries", action="store_true", help="List the ancestry codes and exit")
    ap.add_argument("--max-variants", type=int, default=5000)
    ap.add_argument("--n-each", type=int, default=3, help="European-built and diverse scores to pick")
    ap.add_argument("--workdir", default="fitcheck_real")
    a = ap.parse_args()
    if a.list_ancestries:
        list_ancestries()
        return
    ref = resolve_ancestry(a.reference_ancestry)
    targets = [resolve_ancestry(c) for c in a.target_ancestry.split(",") if c.strip()]
    pops = {e: (lab, n) for e, lab, n in [ref] + targets}
    target_labels = [lab for _, lab, _ in targets if lab != ref[1]]
    if not target_labels:
        sys.exit("--target-ancestry needs at least one population other than the reference.")

    work = Path(a.workdir)
    (work / "scores").mkdir(parents=True, exist_ok=True)
    print("1/3 Choosing scores from the PGS Catalog")
    trait = None if a.pgs_ids else resolve_trait(a.trait)
    scores = pick_scores(trait, a.pgs_ids.split(",") if a.pgs_ids else None, a.max_variants, a.n_each)
    all_rs, no_rsid = set(), []
    for s in scores:
        _, rs, nr = download_score(s, work / "scores")
        all_rs |= rs
        no_rsid += nr
        print(f"  {s['id']}  {s.get('trait_reported')}  {s.get('variants_number')} variants  "
              f"dev ancestry EUR {eur_dev_share(s)}%" + (f"  ({len(nr)} without rsIDs)" if nr else ""))
    pos_to_rs = {}
    if no_rsid:
        print(f"  Looking up rsIDs by position for {len(no_rsid)} variants published without them")
        pos_to_rs = rsids_from_positions(no_rsid, cache_dir=work / "ensembl_cache")
        print(f"  found rsIDs for {len(pos_to_rs)} of {len(no_rsid)}")
        all_rs |= set(pos_to_rs.values())
    print(f"2/3 Fetching real allele frequencies from Ensembl for {len(all_rs)} variants "
          f"(reference {ref[1]}; targets {', '.join(target_labels)})")
    rows, seen = fetch_frequencies(all_rs, pops, cache_dir=work / "ensembl_cache")
    if pos_to_rs:  # also key those frequencies by position, which is how the score identifies the variant
        by_rs = {}
        for row in rows:
            by_rs.setdefault(row.split("\t", 1)[0], []).append(row)
        rows += [f"{key}\t" + row.split("\t", 1)[1] for (b, key), rs in pos_to_rs.items() for row in by_rs.get(rs, [])]
    missing = [k for k in pops if k not in seen]
    if missing:
        print(f"  Note: Ensembl returned no data for {missing}.")
    if ref[0] in missing:
        sys.exit(f"No frequencies for the reference {ref[1]}; choose another --reference-ancestry.")
    af = work / "population_af.tsv"
    af.write_text("# Real allele frequencies from Ensembl (1000 Genomes phase 3; gnomAD where chosen)\n"
                  "rsid\tpopulation\tfrequency\tallele\tn\n" + "\n".join(rows) + "\n")
    print("3/3 Running CARML Fit-Check")
    script = Path(__file__).resolve().parent / "carml_fit_check.py"
    found_targets = [lab for e, lab, _ in targets if e not in missing and lab != ref[1]]
    cmd = [sys.executable, str(script), "--input", str(work / "scores"), "--population-af", str(af),
           "--reference-pop", ref[1], "--target-pop", ",".join(found_targets), "--fetch-metadata",
           "--output", str(work / "report")]
    subprocess.run(cmd, check=True)
    print(f"\nDone. Open {work / 'report' / 'report.md'} and {work / 'report' / 'tables' / 'fit_summary.tsv'}")


if __name__ == "__main__":
    main()
