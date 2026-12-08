#!/usr/bin/env python3
"""genome-build-check: is a human VCF GRCh37 or GRCh38? Refuses to guess."""
from __future__ import annotations

import argparse
import gzip
import re
import sys
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from clawbio.common.checksums import sha256_file  # noqa: E402
from clawbio.common.report import generate_report_footer, skill_version, write_result_json  # noqa: E402
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)
from clawbio.common.textio import write_text_lf  # noqa: E402

SKILL_DIR = Path(__file__).resolve().parent
_CHROMS = [str(i) for i in range(1, 23)] + ["X", "Y"]
# Primary chromosome lengths, UCSC hg19/hg38 chrom.sizes (see SKILL.md Citations).
LENGTHS = {
    "GRCh37": dict(zip(_CHROMS, [
        249250621, 243199373, 198022430, 191154276, 180915260, 171115067, 159138663, 146364022,
        141213431, 135534747, 135006516, 133851895, 115169878, 107349540, 102531392, 90354753,
        81195210, 78077248, 59128983, 63025520, 48129895, 51304566, 155270560, 59373566])),
    "GRCh38": dict(zip(_CHROMS, [
        248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973, 145138636,
        138394717, 133797422, 135086622, 133275309, 114364328, 107043718, 101991189, 90338345,
        83257441, 80373285, 58617616, 64444167, 46709983, 50818468, 156040895, 57227415])),
}
HINTS = {
    "GRCh37": re.compile(r"grch37|hg19|b37|hs37", re.I),
    "GRCh38": re.compile(r"grch38|hg38|hs38", re.I),
}


def _chrom(name: str) -> str | None:
    """'chr1' -> '1'. None for anything that is not 1-22, X or Y."""
    name = name[3:] if name.lower().startswith("chr") else name
    return name if name in LENGTHS["GRCh37"] else None


def _read(path: Path):
    """Return (contig lengths, header hint lines, highest POS per chromosome)."""
    contigs: dict[str, set[int]] = {}
    hint_lines: list[str] = []
    highest: dict[str, int] = {}
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        if not fh.readline().startswith("##fileformat=VCF"):
            raise ValueError(f"{path.name}: not a VCF (no ##fileformat=VCF first line)")
        for number, line in enumerate(fh, start=2):
            if line.startswith("##contig="):
                ident = re.search(r"[<,]ID=([^,>]+)", line)
                length = re.search(r"[<,]length=(\d+)", line)
                chrom = _chrom(ident.group(1)) if ident else None
                if chrom and length:
                    contigs.setdefault(chrom, set()).add(int(length.group(1)))
                assembly = re.search(r"assembly=([^,>]+)", line)
                if assembly:  # an empty assembly= carries no hint
                    hint_lines.append(assembly.group(1))
            elif line.startswith(("##reference=", "##assembly=")):
                hint_lines.append(line.split("=", 1)[1].strip())
            elif not line.startswith("#") and line.strip():
                fields = line.split("\t", 2)
                if len(fields) < 2 or not fields[1].strip().isdigit():
                    raise ValueError(f"{path.name}: line {number} has no numeric POS")
                chrom = _chrom(fields[0])
                if chrom:
                    highest[chrom] = max(highest.get(chrom, 0), int(fields[1]))
    return contigs, hint_lines, highest


def check(path: Path | str) -> dict:
    """Weigh the evidence in one VCF and return a verdict with its reasons."""
    path = Path(path)
    contigs, hint_lines, highest = _read(path)

    matches = {b: [] for b in LENGTHS}
    unknown = []
    for chrom in sorted(contigs, key=_CHROMS.index):
        for length in sorted(contigs[chrom]):
            hit = [b for b in LENGTHS if LENGTHS[b][chrom] == length]
            if hit:
                matches[hit[0]].append(chrom)
            else:
                unknown.append(chrom)
    # POS = length + 1 is legal for a telomeric breakend, so only length + 2 and up counts.
    beyond = {b: sorted((c for c, p in highest.items() if p > LENGTHS[b][c] + 1), key=_CHROMS.index)
              for b in LENGTHS}
    hinted = [b for b in LENGTHS if any(HINTS[b].search(h) for h in hint_lines)]

    supported = [b for b in LENGTHS if matches[b]]
    ruled_out = [b for b in LENGTHS if beyond[b]]
    verdict, reason = "indeterminate", "No contig length in the header matches GRCh37 or GRCh38."
    if len(supported) == 2:
        verdict, reason = "conflicting", "Header contig lengths match both builds."
    elif supported:
        build = supported[0]
        if unknown:
            verdict, reason = "conflicting", f"Some contig lengths match {build}, others match neither build."
        elif build in ruled_out:
            verdict, reason = "conflicting", f"Header lengths say {build}, but positions run past its chromosome ends."
        elif any(h != build for h in hinted):
            verdict, reason = "conflicting", f"Header lengths say {build}, but header text names the other build."
        else:
            verdict, reason = build, f"Every primary contig length in the header matches {build}."

    evidence = []
    for b in LENGTHS:
        evidence.append(("contig_length_match", b, ",".join(matches[b]) or "-"))
        evidence.append(("position_past_end", b, ",".join(beyond[b]) or "-"))
        evidence.append(("header_text", b, "yes" if b in hinted else "-"))
    evidence.append(("contig_length_unknown", "neither", ",".join(unknown) or "-"))
    return {"file": path.name, "verdict": verdict, "reason": reason,
            "ruled_out": ruled_out, "evidence": evidence}


def write_outputs(inputs: list[Path], out: Path, demo: bool) -> list[dict]:
    results = [check(p) for p in inputs]
    version = skill_version(__file__)
    (out / "tables").mkdir(parents=True, exist_ok=True)

    # No date in report.md or the table: a rerun must be byte-identical.
    lines = ["# Genome Build Check", "", f"**Skill**: genome-build-check {version}", "",
             "| File | Verdict | Reason |", "|---|---|---|"]
    lines += [f"| {r['file']} | **{r['verdict']}** | {r['reason']} |" for r in results]
    for r in results:
        lines += ["", f"## Evidence: {r['file']}", "", "| Evidence | Build | Chromosomes / value |", "|---|---|---|"]
        lines += [f"| {k} | {b} | {v} |" for k, b, v in r["evidence"]]
    lines += ["", "`indeterminate` and `conflicting` mean: do not assume a build. Confirm it with whoever "
              "produced the file. This check reads no reference FASTA and converts no coordinates."]
    write_text_lf(out / "report.md", "\n".join(lines) + "\n" + generate_report_footer())

    rows = ["file\tevidence\tbuild\tvalue"]
    rows += [f"{r['file']}\t{k}\t{b}\t{v}" for r in results for k, b, v in r["evidence"]]
    write_text_lf(out / "tables" / "evidence.tsv", "\n".join(rows) + "\n")

    write_result_json(
        out, "genome-build-check", version,
        summary={r["file"]: r["verdict"] for r in results},
        data={"files": results},
        input_checksum=sha256_file(inputs[0]) if len(inputs) == 1 else "",
    )
    args = ["--demo"] if demo else ["--input", ReproPath(inputs[0].resolve())]
    write_portable_commands_sh(
        out,
        ReproCommand(script_path=Path("skills/genome-build-check/genome_build_check.py"),
                     args=[*args, "--output", ReproPath(out, anchor="output_dir")]),
        repo_root=_ROOT,
    )
    write_environment_yml(out, env_name="clawbio-genome-build-check", pip_deps=[])
    # result.json carries a timestamp, so it is left out of the checksums.
    write_checksums([out / "report.md", out / "tables" / "evidence.tsv"], out, anchor=out)
    return results


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--input", type=Path, help="VCF or VCF.gz file (human)")
    source.add_argument("--demo", action="store_true", help="run on the bundled synthetic VCFs")
    parser.add_argument("--output", type=Path, required=True, help="output directory")
    args = parser.parse_args(argv)

    inputs = sorted((SKILL_DIR / "demo").glob("*.vcf")) if args.demo else [args.input]
    try:
        results = write_outputs(inputs, args.output, args.demo)
    except (ValueError, OSError, EOFError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    for r in results:
        print(f"{r['file']}: {r['verdict']}. {r['reason']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
