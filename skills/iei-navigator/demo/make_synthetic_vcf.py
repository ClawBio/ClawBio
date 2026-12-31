#!/usr/bin/env python3
"""Regenerate demo/synthetic_scid_infant.vcf. Every record is invented; positions are not real variants.

A 18 Mb homozygous block on chr11 (as in a child of related parents) contains the synthetic RAG1 frameshift.
Other autosomes carry mostly heterozygous background calls.
"""
import random
from pathlib import Path

rng = random.Random(42)
HEADER = """##fileformat=VCFv4.2
##source=SYNTHETIC demo data for iei-navigator; positions, genotypes and annotations are invented
##reference=GRCh38
##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|gnomADe_AF|CLIN_SIG">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTH-SCID-01"""


def rec(chrom, pos, gt, csq="A|intron_variant|MODIFIER|.|0.2|", ref="G", alt="A"):
    dp = rng.randint(25, 60)
    ad = f"0,{dp}" if gt == "1/1" else f"{dp // 2},{dp - dp // 2}"
    return f"chr{chrom}\t{pos}\t.\t{ref}\t{alt}\t60\tPASS\tCSQ={csq}\tGT:AD:DP\t{gt}:{ad}:{dp}"


rows = []
for chrom in range(1, 23):
    for _ in range(12):
        pos = rng.randint(1_000_000, 120_000_000)
        if chrom == 11 and 30_000_000 <= pos <= 48_000_000:
            continue
        rows.append((chrom, pos, rec(chrom, pos, "1/1" if rng.random() < 0.3 else "0/1")))
for i in range(60):  # homozygous block chr11:30-48 Mb, one heterozygous call inside
    pos = 30_000_000 + i * 300_000
    rows.append((11, pos, rec(11, pos, "0/1" if i == 31 else "1/1")))
rows += [
    (11, 36_532_000, "chr11\t36532000\t.\tAG\tA\t60\tPASS\tCSQ=-|frameshift_variant|HIGH|RAG1||\tGT:AD:DP\t1/1:0,41:41"),
    (5, 35_870_000, "chr5\t35870000\t.\tC\tT\t60\tPASS\tCSQ=T|missense_variant|MODERATE|IL7R|0.0004|\tGT:AD:DP\t0/1:20,22:42"),
    (10, 14_900_000, "chr10\t14900000\t.\tG\tA\t60\tPASS\tCSQ=A|missense_variant|MODERATE|DCLRE1C|0.12|benign\tGT:AD:DP\t1/1:0,38:38"),
    (1, 55_040_000, "chr1\t55040000\t.\tT\tC\t60\tPASS\tCSQ=C|synonymous_variant|LOW|PCSK9|0.3|\tGT:AD:DP\t0/1:18,19:37"),
]
rows.sort(key=lambda r: (r[0], r[1]))
seen, out = set(), []
for c, p, line in rows:
    if (c, p) not in seen:
        seen.add((c, p)); out.append(line)
Path(__file__).with_name("synthetic_scid_infant.vcf").write_text(HEADER + "\n" + "\n".join(out) + "\n")
print(len(out), "records")
