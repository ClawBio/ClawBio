#!/usr/bin/env python3
"""Cardiomyopathy Gene Check: flag carried variants in the ACMG SF v3.3 cardiomyopathy genes.

Reads an annotated VCF (Ensembl VEP CSQ, SnpEff ANN, or ClinVar GENEINFO/MC) and
sorts every carried variant in the 22 ACMG SF v3.3 cardiomyopathy genes (ARVC,
HCM, DCM) into three tiers:

  - P/LP reportable:  ClinVar-style P/LP in the input, and the gene's ACMG rule allows it
  - Needs review:     LMNA P/LP (phenotype-dependent rule), conflicting or low-penetrance
                      classifications, or a predicted truncating variant with no P/LP call
  - Not reportable:   VUS, benign, unclassified non-truncating, or TTN non-truncating

The skill does not classify variants itself. It applies the ACMG SF reporting
rules to classifications already present in the input.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import sys
from dataclasses import dataclass
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
_PROJECT_ROOT = SKILL_DIR.parents[1]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.checksums import sha256_file  # noqa: E402
from clawbio.common.report import (  # noqa: E402
    Dataset,
    generate_report_footer,
    generate_report_header,
    skill_version,
    write_result_json,
)
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

SKILL_NAME = "cardiomyopathy-gene-check"
PANEL_TSV = SKILL_DIR / "acmg_sf_v3_3_cardiomyopathy_genes.tsv"
DEMO_VCF = SKILL_DIR / "synthetic_patient_cardiomyopathy.vcf"
PANEL_DATASET = Dataset("https://doi.org", "10.1016/j.gim.2025.101454", "ACMG SF v3.3")

REPORTABLE = "P/LP reportable"
REVIEW = "Needs review"
NOT_REPORTABLE = "Not reportable"
TIER_ORDER = {REPORTABLE: 0, REVIEW: 1, NOT_REPORTABLE: 2}

# Protein-truncating consequences (Sequence Ontology names used by VEP and SnpEff,
# plus ClinVar's "nonsense"). Canonical splice sites count as truncating.
TRUNCATING_TERMS = frozenset({
    "stop_gained", "nonsense", "frameshift_variant", "frameshift",
    "splice_donor_variant", "splice_acceptor_variant",
})


@dataclass(frozen=True)
class PanelGene:
    gene: str
    phenotypes: str
    inheritance: str
    rule: str


# --------------------------------------------------------------------------- #
# Panel and rules
# --------------------------------------------------------------------------- #

def load_panel(path: Path = PANEL_TSV) -> dict[str, PanelGene]:
    lines = [l for l in Path(path).read_text().splitlines() if l and not l.startswith("#")]
    reader = csv.DictReader(lines, delimiter="\t")
    return {r["gene"]: PanelGene(r["gene"], r["phenotypes"], r["inheritance"], r["rule"])
            for r in reader}


def parse_clnsig(value: str | None) -> str:
    """Collapse a ClinVar CLNSIG (or VEP CLIN_SIG) string to one category."""
    if not value or value == ".":
        return "none"
    v = value.lower().replace(" ", "_")
    if "conflicting" in v:
        return "conflicting"
    if "low_penetrance" in v:
        return "low_penetrance"
    tokens = {t.strip("_") for t in re.split(r"[|/&,;]", v) if t.strip("_")}
    plp = bool(tokens & {"pathogenic", "likely_pathogenic"})
    other_call = bool(tokens & {"uncertain_significance", "benign", "likely_benign"})
    if plp and other_call:
        return "conflicting"
    if plp:
        return "plp"
    if "uncertain_significance" in tokens:
        return "vus"
    if tokens & {"benign", "likely_benign"}:
        return "benign"
    return "other"


def is_truncating(terms) -> bool:
    return bool({t.lower() for t in terms} & TRUNCATING_TERMS)


def classify(panel_gene: PanelGene, terms, clnsig: str) -> tuple[str, str]:
    """Apply the ACMG SF v3.3 reporting rule for this gene. Returns (tier, reason)."""
    truncating = is_truncating(terms)
    if clnsig == "plp":
        if panel_gene.rule == "truncating_only" and not truncating:
            return NOT_REPORTABLE, "ACMG SF v3.3 reports only truncating TTN variants"
        if panel_gene.rule == "phenotype_dependent":
            return REVIEW, ("LMNA: report only with case-level evidence of cardiac disease "
                            "(ACMG SF v3.3); check the variant's ClinVar evidence")
        if panel_gene.rule == "truncating_only":
            return REPORTABLE, ("P/LP truncating TTN variant; confirm the exon is used in "
                                "cardiac TTN isoforms")
        return REPORTABLE, "P/LP in the input; gene reported for all P/LP variants"
    if clnsig == "conflicting":
        return REVIEW, "conflicting classifications in the input"
    if clnsig == "low_penetrance":
        return REVIEW, "classified P/LP with low penetrance; check before reporting"
    if clnsig == "not_allele_specific":
        if truncating:
            return REVIEW, ("predicted truncating; ClinVar call at this multi-allelic site "
                            "is not allele-specific")
        return NOT_REPORTABLE, ("ClinVar call at this multi-allelic site is not "
                                "allele-specific; split the site and re-run")
    if truncating and clnsig in ("none", "other"):
        return REVIEW, "predicted truncating but no P/LP classification in the input"
    labels = {"vus": "VUS", "benign": "benign/likely benign"}
    return NOT_REPORTABLE, f"{labels.get(clnsig, 'not classified P/LP')} in the input"


# --------------------------------------------------------------------------- #
# VCF parsing
# --------------------------------------------------------------------------- #

def _open(path: Path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return open(path)


def _vep_allele(ref: str, alt: str, alts: list[str]) -> str:
    """The allele string VEP writes in CSQ: the shared first base is trimmed when
    every allele at the site shares it and lengths differ (VEP default)."""
    all_alleles = [ref, *alts]
    if any(len(a) != len(ref) for a in alts) and len({a[0] for a in all_alleles}) == 1:
        trimmed = alt[1:]
        return trimmed or "-"
    return alt


def genotype_state(gt: str, alt_index: int) -> tuple[bool, str | None]:
    alleles = re.split(r"[/|]", gt)
    if all(a == "." for a in alleles):
        return False, None
    copies = sum(1 for a in alleles if a == str(alt_index))
    if copies == 0:
        return False, None
    if len(alleles) == 1:
        return True, "hemizygous"
    if copies == len(alleles):
        return True, "homozygous"
    return True, "heterozygous"


def _info_dict(info: str) -> dict[str, str]:
    out = {}
    if info in (".", ""):
        return out
    for item in info.split(";"):
        key, _, val = item.partition("=")
        out[key] = val
    return out


def _parse_header_fields(line: str, key: str) -> list[str] | None:
    if not line.startswith(f"##INFO=<ID={key},"):
        return None
    if key == "CSQ":
        m = re.search(r"Format:\s*([^\"]+)", line)
        return [f.strip() for f in m.group(1).split("|")] if m else None
    m = re.search(r"'([^']+)'", line)
    if m:
        return [f.strip() for f in m.group(1).split("|")]
    return None


def scan_vcf(path: Path, panel: dict[str, PanelGene], sample: str | None = None) -> dict:
    """Read the VCF and return findings for carried variants in panel genes."""
    csq_fields: list[str] | None = None
    findings: list[dict] = []
    counts = {"records": 0, "panel_not_carried": 0, "panel_variants_seen": 0}
    annotation_found = False
    sample_name = None
    sample_idx = None

    with _open(path) as fh:
        first = fh.readline()
        if not first.startswith("##fileformat=VCF"):
            raise ValueError("input is not a VCF (first line must be ##fileformat=VCF...)")
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith("##"):
                fields = _parse_header_fields(line, "CSQ")
                if fields:
                    csq_fields = fields
                continue
            if line.startswith("#CHROM"):
                cols = line.lstrip("#").split("\t")
                samples = cols[9:]
                if samples:
                    if sample and sample not in samples:
                        raise ValueError(f"sample {sample!r} not in VCF (has {', '.join(samples)})")
                    sample_name = sample or samples[0]
                    sample_idx = 9 + samples.index(sample_name)
                continue
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) < 8:
                raise ValueError(f"malformed VCF record (fewer than 8 columns): {line[:60]}")
            counts["records"] += 1
            chrom, pos, vid, ref, alt_field, _q, filt, info = parts[:8]
            alts = alt_field.split(",")
            info_d = _info_dict(info)
            fmt = parts[8].split(":") if len(parts) > 8 else []
            gt = None
            if sample_idx is not None and len(parts) > sample_idx and "GT" in fmt:
                values = parts[sample_idx].split(":")
                gi = fmt.index("GT")
                gt = values[gi] if gi < len(values) else "."

            per_allele = _annotations_by_allele(info_d, csq_fields, ref, alts)
            if any(per_allele.values()):
                annotation_found = True
            raw_clnsig = info_d.get("CLNSIG")

            for i, alt in enumerate(alts, start=1):
                for gene, terms, ann_clnsig in per_allele.get(alt, []):
                    if gene not in panel:
                        continue
                    counts["panel_variants_seen"] += 1
                    if sample_idx is None or gt is None:
                        carried, zyg = True, "not genotyped"
                    else:
                        carried, zyg = genotype_state(gt, i)
                    if not carried:
                        counts["panel_not_carried"] += 1
                        continue
                    if raw_clnsig is not None:
                        clnsig = "not_allele_specific" if len(alts) > 1 else parse_clnsig(raw_clnsig)
                    else:
                        clnsig = parse_clnsig(ann_clnsig)
                    tier, reason = classify(panel[gene], terms, clnsig)
                    findings.append({
                        "gene": gene,
                        "phenotypes": panel[gene].phenotypes,
                        "chrom": chrom,
                        "pos": int(pos),
                        "id": vid,
                        "ref": ref,
                        "alt": alt,
                        "filter": filt,
                        "zygosity": zyg,
                        "consequence": "&".join(sorted(terms)) if terms else "unknown",
                        "clinvar": clnsig,
                        "clinvar_raw": raw_clnsig if raw_clnsig is not None else (ann_clnsig or ""),
                        "tier": tier,
                        "reason": reason,
                    })

    findings.sort(key=lambda f: (TIER_ORDER[f["tier"]], f["gene"], f["chrom"], f["pos"], f["alt"]))
    return {"sample": sample_name, "annotation_found": annotation_found,
            "counts": counts, "findings": findings}


def _annotations_by_allele(info_d: dict, csq_fields, ref: str, alts: list[str]
                           ) -> dict[str, list[tuple[str, set[str], str]]]:
    """Return {alt: [(gene, consequence_terms, clin_sig_from_annotation)]}, one entry per gene.

    Annotation entries are matched to the ALT they describe and never shared across alleles.
    """
    raw: dict[str, list[tuple[str, set[str], str, bool]]] = {a: [] for a in alts}

    def assign(allele_field: str, gene: str, terms: set[str], clin: str, canonical: bool):
        matched = [a for a in alts if allele_field in (a, _vep_allele(ref, a, alts))]
        if not matched and len(alts) == 1:
            matched = alts
        for a in matched[:1]:
            raw[a].append((gene, terms, clin, canonical))

    if "CSQ" in info_d and csq_fields:
        idx = {name: i for i, name in enumerate(csq_fields)}
        for entry in info_d["CSQ"].split(","):
            f = entry.split("|")
            get = lambda k: f[idx[k]] if k in idx and idx[k] < len(f) else ""  # noqa: E731
            gene = get("SYMBOL")
            if not gene:
                continue
            terms = {t for t in get("Consequence").split("&") if t}
            clin = get("ClinVar_CLNSIG") or get("CLIN_SIG")
            canonical = get("CANONICAL") == "YES" or bool(get("MANE_SELECT"))
            assign(get("Allele"), gene, terms, clin, canonical)
    elif "ANN" in info_d:
        for entry in info_d["ANN"].split(","):
            f = entry.split("|")
            if len(f) < 4 or not f[3]:
                continue
            assign(f[0], f[3], {t for t in f[1].split("&") if t}, "", False)
    elif "GENEINFO" in info_d or "GENE" in info_d:
        genes = ([g.split(":")[0] for g in info_d["GENEINFO"].split("|")]
                 if "GENEINFO" in info_d else info_d["GENE"].split(","))
        terms = {p.split("|")[-1] for p in info_d.get("MC", "").split(",") if p}
        # ClinVar VCFs hold one ALT per row; at a multi-allelic site this evidence
        # cannot be tied to one allele, so it goes to none.
        if len(alts) == 1:
            for g in genes:
                raw[alts[0]].append((g, terms, "", False))

    out: dict[str, list[tuple[str, set[str], str]]] = {}
    for a, entries in raw.items():
        by_gene: dict[str, list[tuple[set[str], str, bool]]] = {}
        for gene, terms, clin, canonical in entries:
            by_gene.setdefault(gene, []).append((terms, clin, canonical))
        merged = []
        for gene in sorted(by_gene):
            items = by_gene[gene]
            preferred = [it for it in items if it[2]] or items
            terms = set().union(*(it[0] for it in preferred))
            clin = next((it[1] for it in preferred if it[1]), "")
            merged.append((gene, terms, clin))
        out[a] = merged
    return out


# --------------------------------------------------------------------------- #
# Outputs
# --------------------------------------------------------------------------- #

TABLE_COLUMNS = ["tier", "gene", "phenotypes", "chrom", "pos", "id", "ref", "alt", "zygosity",
                 "consequence", "clinvar_raw", "filter", "reason"]


def _md_table(rows: list[dict]) -> list[str]:
    if not rows:
        return ["_None._", ""]
    out = ["| Gene | Phenotype | Variant | Zygosity | Consequence | Classification in input | Why |",
           "|---|---|---|---|---|---|---|"]
    for f in rows:
        variant = f"{f['chrom']}:{f['pos']} {f['ref']}>{f['alt']}"
        out.append(f"| {f['gene']} | {f['phenotypes'].replace(';', ', ')} | {variant} | "
                   f"{f['zygosity']} | {f['consequence']} | {f['clinvar_raw'] or '-'} | {f['reason']} |")
    out.append("")
    return out


def write_outputs(result: dict, input_path: Path, output_dir: Path, panel: dict,
                  sample_arg: str | None, demo: bool) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    version = skill_version(__file__)
    findings = result["findings"]
    groups = {t: [f for f in findings if f["tier"] == t] for t in TIER_ORDER}

    tables = output_dir / "tables"
    tables.mkdir(exist_ok=True)
    with open(tables / "panel_variants.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=TABLE_COLUMNS, extrasaction="ignore")
        w.writeheader()
        w.writerows(findings)

    lines = [generate_report_header(
        "Cardiomyopathy Gene Check (ACMG SF v3.3)", SKILL_NAME, version,
        input_files=[input_path],
        extra_metadata={"Sample": result["sample"] or "none (sites-only VCF)",
                        "Gene panel": f"ACMG SF v3.3 cardiomyopathy genes ({len(panel)})"},
    )]
    if not result["annotation_found"]:
        lines += ["> **Warning:** no gene annotation (VEP `CSQ`, SnpEff `ANN` or ClinVar "
                  "`GENEINFO`) was found in this VCF, so no variant could be assigned to a gene. "
                  "Annotate the VCF first and re-run.", ""]
    c = result["counts"]
    lines += [
        "## Summary", "",
        f"- **{len(groups[REPORTABLE])}** P/LP reportable",
        f"- **{len(groups[REVIEW])}** need expert review",
        f"- **{len(groups[NOT_REPORTABLE])}** in panel genes but not reportable",
        f"- {c['panel_not_carried']} panel-gene variant(s) present in the file but not carried by the sample",
        f"- {c['records']} VCF records read", "",
        "## P/LP reportable", "", *_md_table(groups[REPORTABLE]),
        "## Needs review", "", *_md_table(groups[REVIEW]),
        "## Not reportable under ACMG SF", "", *_md_table(groups[NOT_REPORTABLE]),
        "## Genes checked", "",
        ", ".join(sorted(panel)), "",
        "## Method", "",
        "1. Variants were assigned to genes from the VCF's own annotation, matched allele by allele.",
        "2. Only variants carried by the sample were kept.",
        "3. The classification already present in the input (ClinVar `CLNSIG` or VEP `CLIN_SIG`) "
        "was combined with the ACMG SF v3.3 rule for the gene: all P/LP, truncating-only (TTN), "
        "or phenotype-dependent (LMNA).",
        "4. This skill does not classify variants itself.", "",
        "## Limitations", "",
        "- Classifications come from the input file; an out-of-date ClinVar annotation gives out-of-date tiers.",
        "- Copy-number and structural variants are not assessed.",
        "- The ACMG SF list is a minimum list for secondary findings, not a diagnostic cardiomyopathy panel.",
        "- Arrhythmia (LQTS, CPVT), aortopathy and familial hypercholesterolaemia genes on the ACMG list are out of scope.",
    ]
    if demo:
        lines += ["- Demo run on a synthetic VCF: every variant and annotation is invented."]
    lines.append(generate_report_footer())
    (output_dir / "report.md").write_text("\n".join(lines))

    write_result_json(
        output_dir, SKILL_NAME, version,
        summary={"reportable": len(groups[REPORTABLE]), "needs_review": len(groups[REVIEW]),
                 "not_reportable": len(groups[NOT_REPORTABLE]),
                 "annotation_found": result["annotation_found"], "sample": result["sample"]},
        data={"counts": c, "findings": findings, "panel": sorted(panel)},
        input_checksum=sha256_file(input_path),
        datasets=[PANEL_DATASET],
    )

    args: list = ["--demo"] if demo else ["--input", ReproPath(input_path, anchor="auto")]
    if sample_arg:
        args += ["--sample", sample_arg]
    args += ["--output", ReproPath(output_dir, anchor="output_dir")]
    write_portable_commands_sh(
        output_dir,
        ReproCommand(Path("skills") / SKILL_NAME / Path(__file__).name, args,
                     comment="Reproduce this cardiomyopathy-gene-check run"),
        repo_root=_PROJECT_ROOT,
    )
    write_environment_yml(output_dir, "clawbio-cardiomyopathy-gene-check", pip_deps=[])
    write_checksums(
        [output_dir / "report.md", output_dir / "result.json", tables / "panel_variants.csv",
         output_dir / "reproducibility" / "commands.sh",
         output_dir / "reproducibility" / "environment.yml"],
        output_dir, anchor=output_dir,
    )


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", type=Path, help="Annotated VCF (.vcf or .vcf.gz)")
    p.add_argument("--output", type=Path, help="Output directory")
    p.add_argument("--sample", help="Sample column to read (default: the first sample)")
    p.add_argument("--demo", action="store_true", help="Run on the bundled synthetic VCF")
    a = p.parse_args(argv)

    if not a.output or not (a.demo or a.input):
        p.error("give --output and either --input or --demo")
    input_path = DEMO_VCF if a.demo else a.input
    if not input_path.is_file():
        print(f"error: input file not found: {input_path.name}", file=sys.stderr)
        return 2
    panel = load_panel()
    try:
        result = scan_vcf(input_path, panel, a.sample)
    except (ValueError, UnicodeDecodeError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    write_outputs(result, input_path, a.output, panel, a.sample, a.demo)
    s = {t: sum(f["tier"] == t for f in result["findings"]) for t in TIER_ORDER}
    print(f"{s[REPORTABLE]} reportable, {s[REVIEW]} need review, {s[NOT_REPORTABLE]} not reportable. "
          f"Report: {a.output / 'report.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
