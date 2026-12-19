#!/usr/bin/env python3
"""Build the carml-fit-check / prs-abstain allele-frequency table from plink2 .afreq files.

One .afreq file per population, e.g. made from HGDP + 1000 Genomes or a local biobank:

    plink2 --pfile hgdp1kg --keep luhya.ids  --extract score_snps.txt --freq --out LWK
    plink2 --pfile hgdp1kg --keep bedouin.ids --extract score_snps.txt --freq --out BEDOUIN

    python make_population_af.py --afreq LWK=LWK.afreq,BEDOUIN=BEDOUIN.afreq,EUR=EUR.afreq \
        --output population_af.tsv

Only summary frequencies leave this step: no genotypes. Output columns: rsid, population,
frequency (of `allele`), allele (the ALT allele), n (people, from OBS_CT / 2).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def read_afreq(path: Path):
    with open(path) as fh:
        header = fh.readline().lstrip("#").split()
        col = {h: i for i, h in enumerate(header)}
        need = {"ID", "ALT", "ALT_FREQS"}
        if not need <= col.keys():
            raise ValueError(f"{path.name}: expected plink2 .afreq columns {sorted(need)}, got {header}")
        for line in fh:
            p = line.split()
            alts, freqs = p[col["ALT"]].split(","), p[col["ALT_FREQS"]].split(",")
            if len(alts) != 1:  # skip multi-allelic sites
                continue
            n = int(p[col["OBS_CT"]]) // 2 if "OBS_CT" in col else None
            yield p[col["ID"]], float(freqs[0]), alts[0].upper(), n


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--afreq", required=True, help="POP=file.afreq[,POP=file.afreq...]")
    ap.add_argument("--output", required=True)
    a = ap.parse_args(argv)
    rows = ["# Built by carml-fit-check/make_population_af.py from plink2 .afreq files",
            "rsid\tpopulation\tfrequency\tallele\tn"]
    for item in a.afreq.split(","):
        pop, path = item.split("=", 1)
        for rsid, f, alt, n in read_afreq(Path(path)):
            rows.append(f"{rsid}\t{pop.upper()}\t{f:.5g}\t{alt}\t{'' if n is None else n}")
    Path(a.output).write_text("\n".join(rows) + "\n")
    print(f"Wrote {len(rows) - 2} rows to {a.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
