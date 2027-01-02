---
name: mtb-wgs
description: "Interprets Mycobacterium tuberculosis whole-genome data: lineage, drug-resistance variants via TB-Profiler (WHO-catalogue-aligned), WHO 2021 resistance category, mixed-population flags, and an HTML report."
license: MIT
metadata:
  version: 0.1.0
  author: Hana Muhammed Kadavil
  domain: microbial-genomics
  tags:
    - tuberculosis
    - mycobacterium-tuberculosis
    - wgs
    - drug-resistance
    - lineage
    - tb-profiler
    - who-catalogue
  inputs:
    - name: input_file
      type: file
      format:
        - fastq.gz
        - bam
        - vcf
        - vcf.gz
        - json
      description: Reads (single, paired or interleaved FASTQ), a BAM, a VCF on H37Rv (NC_000962.3), or a TB-Profiler results.json
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
        - html
      description: Human-readable report (report.md and a self-contained report.html)
    - name: result
      type: file
      format:
        - json
      description: Machine-readable category, lineage, resistance variants and flags
  dependencies:
    python: ">=3.12"
  demo_data:
    - path: demo/demo.vcf
      description: Synthetic 4-row VCF (rpoB, katG, gyrA at AF 0.15, plus one non-resistance site)
  openclaw:
    emoji: "🫁"
    requires:
      bins:
        - python3
    trigger_keywords:
      - tuberculosis
      - mycobacterium tuberculosis
      - TB resistance
      - MDR-TB
      - TB-Profiler
      - H37Rv
---

# 🫁 MTB WGS

Turns M. tuberculosis sequencing data into a safe, reproducible resistance summary. It does not call resistance itself: variants and lineage come from TB-Profiler and its WHO-aligned database. This skill applies QC and interpretation rules and writes the report.

## Trigger

**Fire when:**
- The user asks to analyse a TB genome, give a resistance profile, or name the lineage of an M. tuberculosis isolate.
- The input is Illumina reads, a BAM, a VCF on H37Rv (NC_000962.3), or a TB-Profiler `*.results.json`.
- The user asks for MDR, pre-XDR or XDR classification of a TB isolate.

**Do NOT fire when:**
- The organism is a non-tuberculous mycobacterium (M. abscessus, M. avium).
- The data is direct-from-sputum metagenomics with no species confirmation.
- The user wants a clinical treatment decision. This skill is research-use only.

## Scope

One skill, one task: interpret resistance and lineage for a single M. tuberculosis isolate. Transmission clustering across isolates and read-level QC with fastp or Kraken2 are not part of this version.

## Workflow

1. Detect the input type from the file extension (FASTQ, BAM, VCF, JSON). Prescriptive.
2. For FASTQ or BAM: copy inputs to a space-free scratch folder, split interleaved FASTQ into pairs, and run `tb-profiler profile` with JVM logging sent to stderr. Prescriptive.
3. For VCF: screen only the small built-in demo table of hotspots. Report this as limited. Prescriptive.
4. Read lineage, variants, allele fraction (AF), depth and catalogue confidence from the TB-Profiler JSON. Prescriptive.
5. Mark any resistance variant with depth below 10 reads as inconclusive and leave it out of the category. Prescriptive.
6. Classify (WHO 2021): Hr-TB, RR-TB, MDR/RR-TB, pre-XDR-TB, XDR-TB, or "No known resistance variant detected". Prescriptive.
7. Flag AF between 0.10 and 0.90 as a possible mixed population. These variants still count toward the category. Prescriptive.
8. Flag borderline rpoB variants (L430P, D435Y, H445N/L, I491F) for phenotypic confirmation. Prescriptive.
9. Write `report.md`, `report.html`, `result.json` and the `reproducibility/` bundle. Prescriptive.

## Example Output

Demo run (`--demo`):

```
demo_isolate: pre-XDR-TB (WHO 2021)

| Drug         | Gene | Change      | AF   | Depth | Confidence                       |
|--------------|------|-------------|------|-------|----------------------------------|
| isoniazid    | katG | p.Ser315Thr | 0.98 | 102   | demo-table (verify vs catalogue) |
| levofloxacin | gyrA | p.Asp94Gly  | 0.15 | 64    | demo-table (verify vs catalogue) |
| rifampicin   | rpoB | p.Ser450Leu | 1.00 | 88    | demo-table (verify vs catalogue) |

Flags
- Heteroresistance / mixed population: gyrA p.Asp94Gly at AF 0.15 (levofloxacin).
  Do not report this drug as susceptible; confirm phenotypically.
- rpoB variant present: confirm borderline mutations phenotypically.
```

## Output Structure

```
<output_dir>/
├── report.md
├── report.html
├── result.json
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Gotchas

- The model will want to write "susceptible" when no variant is found. Do not. Write "no known resistance variant detected": sequencing misses unknown mechanisms and phenotypic DST is the reference.
- The model will want to drop an AF 0.15 variant as noise. Do not. A 10-90% allele fraction can be heteroresistance, so keep it in the category and flag it.
- The model will want to trust the built-in VCF screen on real data. Do not. It covers a few hotspots only; real isolates must go through TB-Profiler.
- A single `.fastq.gz` from the NCBI SRA browser is usually interleaved paired-end. Do not pass it as single-end; the skill splits it.
- Spaces in file paths break TB-Profiler's Trimmomatic step. Run inputs from a space-free path (the skill stages them automatically).
- Pyrazinamide, ethambutol, ethionamide, cycloserine, bedaquiline, linezolid and clofazimine have poor genotype-phenotype correlation. Always advise phenotypic DST.

## Safety

ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.

Research-use interpretation. Not a clinical diagnostic. Treatment decisions require phenotypic DST, clinician review and the current WHO catalogue/guidelines.

Local-first: no sample data leaves the machine.

## Agent Boundary

The agent dispatches the skill and explains the report. The skill executes the analysis. If the script fails or TB-Profiler is missing, stop and give the user the exact command and the reason. Do not read variants and work out resistance by hand.

## Dependencies

- Core (demo, VCF, JSON routes): Python 3.12+, standard library only.
- FASTQ/BAM route (Linux, macOS or Windows WSL2 only): `tb-profiler` >= 6.6, Trimmomatic 0.39, JDK 21+, installed from bioconda.

```bash
mamba create -n tbprof -c conda-forge -c bioconda python=3.10 "tb-profiler>=6.6" "trimmomatic=0.39" "openjdk>=21"
```

## Chaining Partners

- `metagenomics`: confirm the sample is M. tuberculosis complex before running this skill.
- `bio-orchestrator`: routes FASTQ, BAM and VCF inputs here when the organism is M. tuberculosis.

## Maintenance

- Review when the WHO mutation catalogue or TB-Profiler database is updated.
- Stale if the demo table or catalogue version no longer matches TB-Profiler's.
- Deprecate if ClawBio adopts a general microbial AMR skill that covers M. tuberculosis.

## References

- WHO. Catalogue of mutations in Mycobacterium tuberculosis complex and their association with drug resistance (2nd ed., 2023).
- Phelan et al. 2019, Genome Medicine (TB-Profiler).
- WHO 2021 meeting report: updated definitions of XDR-TB and pre-XDR-TB.
