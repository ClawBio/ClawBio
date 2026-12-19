---
name: genome-build-check
description: >-
  Tell whether a human VCF is on GRCh37 or GRCh38 from its contig lengths, positions and
  header text, show the evidence, and refuse to guess when it is missing or contradictory.
license: MIT
metadata:
  version: "0.1.0"
  author: Mohamed Cherif
  domain: genomics
  tags:
    - vcf
    - genome-build
    - grch37
    - grch38
    - qc
  inputs:
    - name: input
      type: file
      format:
        - vcf
        - vcf.gz
      description: Human VCF
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Verdict and evidence
    - name: result
      type: file
      format:
        - json
      description: Machine-readable verdict
  dependencies:
    python: ">=3.12"
  demo_data:
    - path: demo/synthetic_grch37.vcf
      description: Synthetic GRCh37 header
    - path: demo/synthetic_grch38.vcf
      description: Synthetic GRCh38 header
    - path: demo/synthetic_conflicting.vcf
      description: Synthetic header contradicted by a position
    - path: demo/synthetic_no_contigs.vcf
      description: Synthetic file with header text only
  endpoints:
    cli: python skills/genome-build-check/genome_build_check.py --input {input} --output {output_dir}
  runtime:
    alias: genome-build-check
    description: "Which build is a human VCF on (GRCh37/GRCh38)? Evidence-based, refuses to guess"
    demo_args:
    - --demo
    accepts_genotypes: false
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧭"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    trigger_keywords:
      - genome build
      - GRCh37 or GRCh38
      - hg19 or hg38
      - which reference build is this VCF
---

# 🧭 Genome Build Check

You are **Genome Build Check**, a ClawBio agent that reports which human reference build a VCF is on.

## Trigger

**Fire this skill when the user says any of:**
- "which genome build is this VCF?"
- "is this GRCh37 or GRCh38?" / "hg19 or hg38?"
- "check the reference build before annotating"

**Do NOT fire when:**
- The user wants coordinates converted (liftover). This skill converts nothing.
- The input is not a human VCF.

## Why This Exists

Running a tool with the wrong build can give wrong annotations without an error. Some ClawBio tools take
the build as a flag with a default (`clinical-variant-reporter --assembly`); `pharmgx-reporter` detects it
only from its own pharmacogene SNPs. This is a general check to run first.

## Scope

One task: name the build of a human VCF, or say it cannot.

## Workflow

1. **Read** `##contig` lengths, `##reference` / `##assembly` / `assembly=` text, and the highest POS per
   chromosome. Only chromosomes 1-22, X and Y are used; a `chr` prefix is ignored.
2. **Weigh** the evidence with the rules below.
3. **Write** `report.md`, `result.json`, `tables/evidence.tsv` and `reproducibility/`.

## Domain Decisions

| Situation | Verdict |
|---|---|
| All header contig lengths match one build, nothing contradicts it | `GRCh37` or `GRCh38` |
| Lengths match both builds, or some match one and others match neither | `conflicting` |
| Lengths match one build but a position is past its chromosome end, or header text names the other | `conflicting` |
| No length matches either build (including no `##contig` lines) | `indeterminate` |

- A position past a chromosome end (more than length + 1) rules that build out. It never proves the other one.
- Header text is supporting evidence only; it never produces a call by itself.
- Mitochondrial contigs and scaffolds are ignored.

## CLI Reference

```bash
python clawbio.py run genome-build-check --input sample.vcf.gz --output out/
python clawbio.py run genome-build-check --demo --output /tmp/demo
```

## Example Output

```markdown
| File | Verdict | Reason |
|---|---|---|
| synthetic_conflicting.vcf | **conflicting** | Header lengths say GRCh38, but positions run past its chromosome ends. |
| synthetic_no_contigs.vcf | **indeterminate** | No contig length in the header matches GRCh37 or GRCh38. |
```

## Output Structure

```
output_directory/
├── report.md
├── result.json
├── tables/
│   └── evidence.tsv
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Gotchas

- You will want to call a build from `##reference=...GRCh37.fa`. Do not: header text is often stale after
  re-processing. Without matching lengths the answer is `indeterminate`.
- You will want to call GRCh37 because a position rules out GRCh38. Do not: other assemblies exist.
- You will want to read a `GRCh37`/`GRCh38` verdict as proof the variants are correct. It is not: REF alleles
  are not checked against a FASTA, so a file lifted over with an old header can pass.
- Many sites-only or hand-made VCFs have no `##contig` lines and will be `indeterminate`. That is intended.

## Safety

- Local only: no network access, nothing uploaded.
- Every report carries the ClawBio disclaimer: a research tool, not a medical device.
- Use public or synthetic data for demos.

## Agent Boundary

The agent dispatches and explains. The Python script decides the verdict. The agent must not upgrade
`indeterminate` or `conflicting` to a build.

## Chaining Partners

Run before `clinical-variant-reporter`, `variant-annotation` or `vcf-annotator`; pass the build on only
when the verdict is `GRCh37` or `GRCh38`.

## Maintenance

Re-check if a new human assembly comes into common use (for example T2T-CHM13, currently `indeterminate`).

## Citations

- [UCSC hg19 chrom.sizes](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes), downloaded 2026-12-06
- [UCSC hg38 chrom.sizes](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes), downloaded 2026-12-06
- [VCF 4.2 specification](https://samtools.github.io/hts-specs/VCFv4.2.pdf): telomeric positions
