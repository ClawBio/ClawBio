"""Prepare compact public reference and Qatar evidence caches from upstream data."""
import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import io
import json
import re
import struct
from threading import Lock
import time
from collections import defaultdict
from pathlib import Path
from urllib.request import Request, urlopen

REF = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
PANEL = REF + "integrated_call_samples_v3.20130502.ALL.panel"
SCORE = "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000804/ScoringFiles/Harmonized/PGS000804_hmPOS_GRCh37.txt.gz"
SCORE38 = SCORE.replace("GRCh37", "GRCh38")
QATAR = "https://static-content.springer.com/esm/art%3A10.1186%2Fs12920-024-01855-1/MediaObjects/12920_2024_1855_MOESM2_ESM.xlsx"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fetch(url, start=None, size=393216):
    headers = {} if start is None else {"Range": f"bytes={start}-{start + size - 1}"}
    for attempt in range(3):
        try:
            with urlopen(Request(url, headers=headers), timeout=20) as response:
                if start is not None and (
                    response.status != 206
                    or not response.headers.get("Content-Range", "").startswith(f"bytes {start}-")
                ):
                    raise RuntimeError(f"Unexpected response to byte range at {url}")
                return response.read(8_000_001 if start is None else size)
        except OSError:
            if attempt == 2:
                raise
            time.sleep(attempt + 1)


def tbi_linear(index, chrom):
    index = io.BytesIO(gzip.decompress(index))
    if index.read(4) != b"TBI\x01":
        raise ValueError("Expected tabix index")
    def integer():
        return struct.unpack("<i", index.read(4))[0]
    header = [integer() for _ in range(8)]
    for name in index.read(header[-1]).decode().rstrip("\0").split("\0"):
        for _ in range(integer()):
            index.read(4)
            index.seek(16 * integer(), 1)
        count = integer()
        if name == chrom:
            return struct.unpack(f"<{count}Q", index.read(8 * count))
        index.seek(8 * count, 1)
    raise ValueError(f"Contig {chrom} missing from index")


def bgzf(data):
    cursor = 0
    blocks = []
    while cursor + 18 <= len(data):
        size = struct.unpack_from("<H", data, cursor + 16)[0] + 1
        if size < 26:
            raise ValueError("Invalid BGZF block")
        if cursor + size > len(data):
            break
        blocks.append(gzip.decompress(data[cursor:cursor + size]))
        cursor += size
    return b"".join(blocks), cursor


def dosage(gt, ref, alt, effect, other):
    if len(ref) != 1 or len(alt) != 1 or ref == alt or {ref, alt} != {effect, other}:
        return None
    calls = gt.split(":", 1)[0].replace("/", "|").split("|")
    if len(calls) != 2 or any(call not in {"0", "1"} for call in calls):
        return None
    return calls.count("0" if effect == ref else "1")


def extract_at(url, chrom, pos, offset, reserve):
    start, skip = offset >> 16, offset & 65535
    transferred = 0
    remainder = b""
    hits = []
    for _ in range(20):
        reserve(393216)
        block = fetch(url, start)
        transferred += len(block)
        expanded, used = bgzf(block)
        if not used:
            raise RuntimeError("No complete BGZF blocks in range")
        lines = (remainder + expanded[skip:]).split(b"\n")
        remainder = lines.pop()
        for line in lines:
            fields = line.split(b"\t", 2)
            if len(fields) < 3 or fields[0].removeprefix(b"chr") != chrom.encode() or not fields[1].isdigit():
                continue
            location = int(fields[1])
            if location > pos:
                return hits, transferred
            if location == pos:
                hits.append(line.decode().split("\t"))
        start += used
        skip = 0
    return None, transferred


def dump(path, data):
    path.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


def catalog_positions(data):
    lines = gzip.decompress(data).decode().splitlines()
    rows = csv.DictReader((line for line in lines if not line.startswith("#")), delimiter="\t")
    return {row["hm_rsID"] or row["rsID"]: int(row["hm_pos"])
            for row in rows if (row["hm_rsID"] or row["rsID"]) and row["hm_pos"]}


def row_id(row):
    return row["hm_rsID"] or row["rsID"] or (
        f'{row["chr_name"]}:{row["chr_position"]}:{row["effect_allele"]}:{row["other_allele"]}'
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot-pgs000036", action="store_true",
                        help="Bounded 22-locus extraction pilot for the much larger baseline")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--range-budget-mib", type=int, default=330)
    parser.add_argument("--qatar-xlsx", type=Path, help="Existing copy of Elashi Supplementary Table 1")
    args = parser.parse_args()
    if args.range_budget_mib < 1:
        parser.error("--range-budget-mib must be positive")
    range_lock = Lock()
    requested = 0
    def reserve(size):
        nonlocal requested
        with range_lock:
            requested += size
            if requested > args.range_budget_mib * 1024 * 1024:
                raise RuntimeError("Indexed extraction exceeded the requested byte budget")
    args.output.mkdir(parents=True, exist_ok=True)
    score_url = SCORE.replace("PGS000804", "PGS000036") if args.pilot_pgs000036 else SCORE
    score_id = "PGS000036" if args.pilot_pgs000036 else "PGS000804"
    score = fetch(score_url)
    panel = fetch(PANEL)
    refs = fetch(REF).decode()
    filenames = dict(re.findall(r'href="(ALL\.chr(\d+)\.[^"]*genotypes\.vcf\.gz)"', refs))
    urls = {chrom: REF + name for name, chrom in filenames.items()}
    variants = list(csv.DictReader(
        (line for line in gzip.decompress(score).decode().splitlines() if not line.startswith("#")),
        delimiter="\t"))
    wanted = defaultdict(list)
    dropped = {}
    excluded_by_author = []
    for row in variants:
        chrom, pos = row["hm_chr"], row["hm_pos"]
        if "was not used within the score" in (row.get("variant_description") or ""):
            dropped[row_id(row)] = "author_excluded"
            excluded_by_author.append(row)
            continue
        if chrom not in urls or not pos or len(row["effect_allele"]) != 1 or len(row["other_allele"]) != 1:
            dropped[row_id(row)] = "no_supported_catalog_mapping"
            continue
        wanted[chrom].append(row)

    if args.pilot_pgs000036:
        for chrom, group in wanted.items():
            wanted[chrom] = [group[len(group) // 2]]

    def get_chrom(chrom):
        url = urls[chrom]
        index = fetch(url + ".tbi")
        offsets = tbi_linear(index, chrom)
        reserve(393216)
        header, _ = bgzf(fetch(url, 0))
        names = next(line for line in header.decode().splitlines() if line.startswith("#CHROM")).split("\t")[9:]
        return names, offsets, digest(index)

    with concurrent.futures.ThreadPoolExecutor(16) as pool:
        chrom_info = dict(zip(wanted, pool.map(get_chrom, wanted)))
        sample_names = next(iter(chrom_info.values()))[0]
        if any(names != sample_names for names, _, _ in chrom_info.values()):
            raise ValueError("Sample order varies across chromosomes")
        metadata = {row["sample"]: row for row in csv.DictReader(io.StringIO(panel.decode()), delimiter="\t")}
        if len(sample_names) != len(metadata) or set(sample_names) != set(metadata):
            raise ValueError("Phase 3 sample panel mismatch")
        def one(row):
            chrom = row["hm_chr"]
            pos = int(row["hm_pos"])
            accession = row_id(row)
            offsets = chrom_info[chrom][1]
            window = (pos - 1) >> 14
            if window >= len(offsets) or not offsets[window]:
                return accession, "absent_at_harmonized_position", 0
            hits, cost = extract_at(urls[chrom], chrom, pos, offsets[window], reserve)
            if hits is None:
                return accession, "range_limit", cost
            effect, other = row["effect_allele"], row["other_allele"]
            matches = [hit for hit in hits if {hit[3], hit[4]} == {effect, other}]
            if len(matches) != 1:
                if len(matches) > 1:
                    reason = "duplicate_exact_matches"
                elif not hits:
                    reason = "absent_at_harmonized_position"
                elif any("," in hit[4] for hit in hits):
                    reason = "multiallelic_vcf_record"
                else:
                    reason = "incompatible_biallelic_record"
                return accession, reason, cost
            site = matches[0]
            calls = [dosage(gt, site[3], site[4], effect, other) for gt in site[9:]]
            return accession, {"id": accession, "chr": chrom, "pos": pos, "effect": effect,
                               "other": other, "weight": float(row["effect_weight"]),
                               "ref": site[3], "alt": site[4],
                               "dosages": "".join("." if n is None else str(n) for n in calls)}, cost

        out, bytes_read, unresolved = [], 0, []
        for count, (accession, result, cost) in enumerate(pool.map(one, (r for group in wanted.values() for r in group)), 1):
            bytes_read += cost
            if isinstance(result, str):
                dropped[accession] = result
                if result == "range_limit":
                    unresolved.append(accession)
            else:
                out.append(result)
            if count % 50 == 0:
                print(f"Checked {count} variants, {bytes_read / 1e6:.1f} MB of ranges", flush=True)

    if args.pilot_pgs000036:
        (args.output / "baseline_pilot.json").write_text(json.dumps({
            "score": score_id, "published_rows": len(variants),
            "attempted_rows": sum(map(len, wanted.values())), "matched_rows": len(out),
            "range_bytes": bytes_read, "matched_ids": sorted(v["id"] for v in out),
            "scope": "One middle eligible row per autosome. No complete score or subset distributions calculated.",
            "reason": "Bounded feasibility pilot. Genome-wide extraction for 171249 dense rows exceeds demo budget.",
            "source": {"url": score_url, "sha256": digest(score)},
        }, indent=2), encoding="utf-8")
        print(f"Baseline pilot: {len(out)} matched rows, {bytes_read / 1e6:.1f} MB")
        return

    total_abs = sum(abs(float(row["effect_weight"])) for row in variants)
    dump(args.output / "reference.json.gz", {
        "score": "PGS000804", "build": "GRCh37", "total": len(variants), "total_abs_weight": total_abs,
        "missing": sorted(dropped), "unresolved": sorted(unresolved), "range_bytes": bytes_read,
        "missing_reasons": dict(sorted(dropped.items())),
        "author_excluded_rows": len(excluded_by_author),
        "author_excluded_abs_weight": sum(abs(float(row["effect_weight"])) for row in excluded_by_author), "samples": [[name, metadata[name]["pop"], metadata[name]["super_pop"]] for name in sample_names],
        "variants": sorted(out, key=lambda r: (int(r["chr"]), r["pos"], r["id"])),
        "sources": {"weights": {"url": SCORE, "sha256": digest(score), "license": "CC BY-NC-ND 4.0"},
                    "panel": {"url": PANEL, "sha256": digest(panel), "terms": "IGSR Phase 3 data reuse policy"},
                    "vcf_indexes": {c: {"vcf": urls[c], "sha256": d} for c, (_, _, d) in chrom_info.items()}},
    })
    print(f"{len(out)}/{len(variants)} matched; {bytes_read / 1e6:.1f} MB of genotype ranges", flush=True)

    import openpyxl
    data = args.qatar_xlsx.read_bytes() if args.qatar_xlsx else fetch(QATAR)
    sheet = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True).active
    rows = []
    for row in sheet.iter_rows(min_row=4, values_only=True):
        accession, chrom, pos, effect, other, freq, pvalue, beta = row[:8]
        if isinstance(accession, str) and accession.startswith("rs") and isinstance(freq, (int, float)):
            rows.append({"id": accession, "chr": str(chrom), "pos": pos, "effect": effect, "other": other,
                         "frequency": freq, "beta": beta, "p_reported": str(pvalue).replace("\ufffd", "×")})
    score38 = fetch(SCORE38)
    (args.output / "qatar_t2d.json").write_text(json.dumps({
        "population": "Qatar Biobank", "endpoint": "prevalent_t2d", "build": "GRCh38", "ascertainment": "selected replication loci; BMI unadjusted",
        "source": {"url": QATAR, "sha256": digest(data), "terms": "Springer source data waiver where applicable"},
        "variants": rows, "catalog_grch38": catalog_positions(score38),
        "coordinate_source": {"url": SCORE38, "sha256": digest(score38)},
    }, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
