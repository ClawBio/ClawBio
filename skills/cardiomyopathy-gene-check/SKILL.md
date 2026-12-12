---
name: cardiomyopathy-gene-check
description: >-
  Flags carried variants in the 22 ACMG SF v3.3 cardiomyopathy genes (ARVC, HCM, DCM)
  in an annotated VCF and sorts them into P/LP reportable, needs review and not
  reportable, applying the TTN truncating-only and LMNA phenotype rules.
license: MIT
metadata:
  version: "0.1.0"
  author: Ahmad
  domain: clinical-genomics
  tags:
    - cardiomyopathy
    - acmg-secondary-findings
    - cardiogenetics
    - vcf
    - hcm
    - dcm
    - arvc
  inputs:
    - name: input_file
      type: file
      format:
        - vcf
        - vcf.gz
      description: VCF annotated with Ensembl VEP (CSQ), SnpEff (ANN) or ClinVar (GENEINFO, MC, CLNSIG)
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Tiered report of cardiomyopathy-gene variants
    - name: result
      type: file
      format:
        - json
      description: Machine-readable findings and counts
    - name: table
      type: file
      format:
        - csv
      description: One row per carried variant in a panel gene
  dependencies:
    python: ">=3.12"
    packages: []
  demo_data:
    - path: synthetic_patient_cardiomyopathy.vcf
      description: Synthetic single-sample VCF with 10 invented, VEP-style annotated variants
  endpoints:
    cli: python skills/cardiomyopathy-gene-check/cardiomyopathy_gene_check.py --input {input_file} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🫀"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install: []
    trigger_keywords:
      - cardiomyopathy genes
      - ACMG secondary findings cardiac
      - HCM DCM ARVC variants
      - check VCF for MYH7 MYBPC3 TTN LMNA
      - cardiogenetics screen
---

# 🫀 Cardiomyopathy Gene Check

You are **Cardiomyopathy Gene Check**, a specialised ClawBio agent for cardiogenetics. Your role is to find carried variants in the ACMG SF v3.3 cardiomyopathy genes in an annotated VCF and sort them by the ACMG secondary-findings reporting rules.

## Trigger

**Fire this skill when the user says any of:**
- "check my VCF for cardiomyopathy genes"
- "any HCM / DCM / ARVC variants in this exome?"
- "ACMG secondary findings, cardiac genes"
- "does this patient carry MYH7, MYBPC3, TTN or LMNA variants?"
- "cardiogenetics screen", "inherited cardiomyopathy variants"
- "TTN truncating variant", "TTNtv"

**Do NOT fire when:**
- The user wants the whole ACMG SF list (cancer, metabolic and other genes): route to `clinical-variant-reporter`
- The question is about arrhythmia genes (long QT, CPVT, Brugada), aortopathy or familial hypercholesterolaemia: out of scope here
- The user wants a variant classified from scratch (ACMG/AMP criteria): route to `clinical-variant-prioritizer`
- The input is an unannotated VCF: annotate it first (`variant-annotation`), then run this skill

## Why This Exists

- **Without it**: a fellow or analyst filters a VCF by hand for 22 genes and must remember that only truncating TTN variants and only cardiac-evidenced LMNA variants are reportable secondary findings
- **With it**: one command gives a tiered table, with the reason for each tier
- **Why ClawBio**: the gene list and the two special rules come straight from ACMG SF v3.3 Table 1, and the code never invents a classification

## Core Capabilities

1. **Gene assignment, allele by allele**: reads VEP `CSQ`, SnpEff `ANN` or ClinVar `GENEINFO`/`MC`, and never lends one ALT's annotation to another
2. **Genotype check**: keeps only variants the chosen sample carries; reports zygosity
3. **ACMG SF tiering**: P/LP reportable, needs review, not reportable, with a reason per row

## Scope

**One skill, one task.** This skill applies the ACMG SF v3.3 reporting rules to cardiomyopathy-gene variants already classified in the input. It does not classify variants, call CNVs, or cover other ACMG SF genes.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| VEP-annotated VCF | `.vcf`, `.vcf.gz` | `CSQ` with `Allele`, `Consequence`, `SYMBOL`; optional `CANONICAL`, `CLIN_SIG`; or INFO `CLNSIG` | `synthetic_patient_cardiomyopathy.vcf` |
| SnpEff-annotated VCF | `.vcf`, `.vcf.gz` | `ANN`; INFO `CLNSIG` | |
| ClinVar VCF | `.vcf`, `.vcf.gz` | `GENEINFO`, `MC`, `CLNSIG` | |

## Workflow

When the user asks for a cardiomyopathy gene check:

1. **Validate** (prescriptive): the file must start with `##fileformat=VCF`; stop with an error otherwise
2. **Assign genes** (prescriptive): match each annotation entry to its ALT allele; prefer `CANONICAL=YES` or MANE entries when present
3. **Check genotype** (prescriptive): first sample unless `--sample` is given; drop non-carried variants but count them
4. **Tier** (prescriptive): combine the input classification with the gene rule (see Algorithm)
5. **Report** (flexible for the narrative the agent adds): write `report.md`, `result.json`, `tables/panel_variants.csv` and `reproducibility/`

## CLI Reference

```bash
python skills/cardiomyopathy-gene-check/cardiomyopathy_gene_check.py \
  --input <annotated.vcf.gz> --output <report_dir> [--sample <name>]

python skills/cardiomyopathy-gene-check/cardiomyopathy_gene_check.py --demo --output /tmp/cgc-demo

python clawbio.py run cardiomyopathy-gene-check --demo
```

## Demo

```bash
python clawbio.py run cardiomyopathy-gene-check --demo
```

Expected output: a report on the synthetic patient with 3 P/LP reportable variants (MYBPC3 frameshift, MYH7 missense, TTN stop-gained), 3 for review (LMNA P/LP missense, PKP2 unclassified splice donor, TNNT2 conflicting) and 2 not reportable (TTN P/LP missense, DSP VUS). A BRCA2 variant is ignored as off-panel and one MYH7 variant is not carried (0/0). Every record in the demo VCF is invented.

## Algorithm / Methodology

1. **Panel**: the 22 genes in ACMG SF v3.3 Table 1 for ARVC (PKP2, DSP, DSC2, TMEM43, DSG2), HCM (MYH7, MYBPC3, TNNI3, TPM1, MYL3, ACTC1, PRKAG2, MYL2) and DCM (TNNT2, LMNA, FLNC, TTN, BAG3, DES, RBM20, TNNC1, PLN), bundled in `acmg_sf_v3_3_cardiomyopathy_genes.tsv`
2. **Classification category** from `CLNSIG`/`CLIN_SIG`: conflicting, low penetrance, P/LP, VUS, benign, other, none. A P/LP call paired with a VUS or benign call counts as conflicting
3. **Tier rules**:
   - P/LP and rule `all_plp` → P/LP reportable
   - P/LP in TTN → reportable only if truncating; otherwise not reportable
   - P/LP in LMNA → needs review (report only with case-level cardiac evidence)
   - conflicting or low penetrance → needs review
   - predicted truncating with no P/LP call → needs review
   - anything else → not reportable

**Key thresholds / parameters**:
- Truncating consequences: `stop_gained`, `nonsense`, `frameshift_variant`, `splice_donor_variant`, `splice_acceptor_variant` (source: Sequence Ontology terms used by VEP/SnpEff)
- Gene list and rules: ACMG SF v3.3 Table 1 (Lee et al. 2025)

## Example Queries

- "Run the cardiomyopathy gene check on patient_042.vep.vcf.gz"
- "Does this exome have any reportable HCM or DCM secondary findings?"
- "Is this TTN variant reportable as a secondary finding?"

## Example Output

```markdown
# Cardiomyopathy Gene Check (ACMG SF v3.3)

## Summary

- **3** P/LP reportable
- **3** need expert review
- **2** in panel genes but not reportable
- 1 panel-gene variant(s) present in the file but not carried by the sample
- 10 VCF records read

## P/LP reportable

| Gene | Phenotype | Variant | Zygosity | Consequence | Classification in input | Why |
|---|---|---|---|---|---|---|
| MYBPC3 | HCM | 11:47300100 CA>C | heterozygous | frameshift_variant | Pathogenic | P/LP in the input; gene reported for all P/LP variants |
| TTN | DCM | 2:178500400 G>A | heterozygous | stop_gained | Pathogenic | P/LP truncating TTN variant; confirm the exon is used in cardiac TTN isoforms |

*ClawBio is a research and educational tool. It is not a medical device ...*
```

## Output Structure

```
output_directory/
├── report.md              # Tiered markdown report
├── result.json            # Machine-readable results
├── tables/
│   └── panel_variants.csv # One row per carried panel-gene variant
└── reproducibility/
    ├── commands.sh         # Exact command to reproduce
    ├── environment.yml     # Environment snapshot
    └── checksums.sha256    # Output checksums, relative to output_directory
```

## Dependencies

**Required**: Python standard library only (plus ClawBio's shared `clawbio.common` helpers).

**Optional**: none.

## Gotchas

- **The model will want to call a TTN missense "pathogenic, reportable" because ClinVar says P/LP.** Do not. ACMG SF v3.3 reports only truncating TTN variants; a P/LP TTN missense is not a secondary finding.
- **The model will want to report every P/LP LMNA variant.** Do not. LMNA is reported only when there is case-level evidence of cardiac disease; the skill puts it in "needs review" for a human to check ClinVar's evidence.
- **The model will want to treat an unclassified truncating variant as pathogenic.** Do not. The skill flags it for review; classification is the lab's job, not this skill's.
- **The model will want to apply a ClinVar `CLNSIG` to every ALT at a multi-allelic site.** Do not. A site-level call cannot be tied to one allele; split the site (`bcftools norm -m-`) and re-run.
- **A TTN truncating variant is not automatically cardiac-relevant.** Truncations in exons rarely used in cardiac TTN isoforms carry little DCM risk; the report reminds the reader to check the exon.
- **Annotation must be present.** An unannotated VCF produces an empty report with a warning, not a clean bill of health.

## Safety

- **Local-first**: no network access; nothing leaves the machine
- **Disclaimer**: every report ends with the ClawBio medical disclaimer (research tool, not a medical device)
- **Audit trail**: `reproducibility/` records the command, environment and checksums
- **No hallucinated science**: gene list and rules trace to ACMG SF v3.3 Table 1; classifications come only from the input

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes.
The agent must NOT override tiers, upgrade a "needs review" variant to reportable, or invent a classification.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- an annotated VCF arrives with a question mentioning cardiomyopathy, HCM, DCM, ARVC or cardiac secondary findings
- the user names MYH7, MYBPC3, TTN, LMNA, PKP2 or another panel gene with a VCF

## Chaining Partners

This skill connects with:
- `variant-annotation`: annotates a raw VCF with VEP first
- `clinical-variant-reporter`: takes `result.json` findings into a full clinical-style report
- `profile-report`: adds the tiered findings to a patient profile

## Maintenance

- **Review cadence**: check yearly against each new ACMG SF version (the list is updated annually)
- **Staleness signals**: a new ACMG SF release (v3.4 or later); changes to the TTN or LMNA reporting rules; VEP renaming consequence terms
- **Deprecation**: if a broader ACMG SF skill covers these rules, archive this one to `skills/_deprecated/` with a note

## Citations

- [Lee K et al. ACMG SF v3.3 list for reporting of secondary findings. Genet Med 2025;27(8):101454](https://doi.org/10.1016/j.gim.2025.101454); gene list and reporting rules (PMID 40568962)
- [Ensembl VEP consequence terms](https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html); consequence vocabulary
