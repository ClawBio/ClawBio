#!/usr/bin/env python3
"""Write the SYNTHETIC demo reads for microbiome-read-profiler (fixed seed, byte-identical reruns).

Random A/C/G/T reads of 100 bp: not from any organism or person. Planted cases:
  demoA  paired, gzip, _R1/_R2 (200 pairs)
  demoB  paired, plain, _1/_2 (150 pairs)
  demoC  interleaved, gzip, one file (120 pairs)
  demoD  interleaved gzip cut short on purpose: must be excluded as truncated (never profiled)
  demoE  in the sample sheet only (no reads): must be listed

Usage: uv run python skills/microbiome-read-profiler/microbiome_read_profiler_make_demo.py [--out DIR]
"""
from __future__ import annotations

import argparse
import gzip
import io
import random
from pathlib import Path

SEED = 20261205
READ_LEN = 100
QUAL_CHARS = "?:FI"
LABEL = "# SYNTHETIC test data, not from any person"

README = f"""{LABEL}

Demo reads for `microbiome-read-profiler`, written by `microbiome_read_profiler_make_demo.py`
(seed {SEED}). Every read is a random A/C/G/T sequence of {READ_LEN} bp: no organism, no person.
Without `--kraken2-db` the demo reports "not run" with the planned commands. With a real database the tools run,
but Kraken2 leaves random reads unclassified, so Bracken is skipped and demoA-C are excluded as
`no_reads_classified` (measured 5 Dec 2026 with Standard-8; see SKILL.md, Demo).

| Files | Case | Expected |
|---|---|---|
| demoA_R1.fastq.gz, demoA_R2.fastq.gz | paired, gzip, 200 pairs | scanned; with a database: fastp, Kraken2, then excluded `no_reads_classified` |
| demoB_1.fq, demoB_2.fq | paired, plain, 150 pairs | as demoA |
| demoC.fastq.gz | interleaved, gzip, 120 pairs | de-interleaved, then as demoA |
| demoD.fastq.gz | interleaved gzip cut short on purpose | excluded: truncated_gzip |
| sample_sheet.csv row demoE | no reads | listed as a sheet-only sample |

Regenerate: `uv run python skills/microbiome-read-profiler/microbiome_read_profiler_make_demo.py`
"""

SHEET = f"""{LABEL}
sample_id,group,sample_type
demoA,A,sample
demoB,A,sample
demoC,B,sample
demoD,B,sample
demoE,B,sample
"""


def _record(rng: random.Random, rid: str) -> str:
    seq = "".join(rng.choice("ACGT") for _ in range(READ_LEN))
    qual = "".join(rng.choice(QUAL_CHARS) for _ in range(READ_LEN))
    return f"@{rid}\n{seq}\n+\n{qual}\n"


def _pairs(sample: str, n: int) -> tuple[list[str], list[str]]:
    rng = random.Random(f"{SEED}-{sample}")
    r1, r2 = [], []
    for i in range(1, n + 1):
        r1.append(_record(rng, f"{sample}.{i}/1"))
        r2.append(_record(rng, f"{sample}.{i}/2"))
    return r1, r2


def _gz(text: str) -> bytes:
    """gzip without file name or timestamp in the header, so reruns are byte-identical."""
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0) as fh:
        fh.write(text.encode())
    return buf.getvalue()


def write_demo(out: Path) -> list[Path]:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    files: dict[str, bytes] = {}
    a1, a2 = _pairs("demoA", 200)
    files["demoA_R1.fastq.gz"], files["demoA_R2.fastq.gz"] = _gz("".join(a1)), _gz("".join(a2))
    b1, b2 = _pairs("demoB", 150)
    files["demoB_1.fq"], files["demoB_2.fq"] = "".join(b1).encode(), "".join(b2).encode()
    c1, c2 = _pairs("demoC", 120)
    files["demoC.fastq.gz"] = _gz("".join(x + y for x, y in zip(c1, c2)))
    d1, d2 = _pairs("demoD", 300)
    full = _gz("".join(x + y for x, y in zip(d1, d2)))
    files["demoD.fastq.gz"] = full[: len(full) // 2]  # truncated on purpose
    files["sample_sheet.csv"] = SHEET.encode()
    files["README.md"] = README.encode()
    written = []
    for name, data in files.items():
        (out / name).write_bytes(data)
        written.append(out / name)
    return written


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--out", default=str(Path(__file__).resolve().parent / "demo"))
    args = p.parse_args()
    for f in write_demo(Path(args.out)):
        print(f"wrote {f.name} ({f.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
