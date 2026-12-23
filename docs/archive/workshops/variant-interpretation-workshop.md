---
title: Agentic Variant Interpretation
description: Annotate a real human genome with ClawBio in Google Colab. No installation, no terminal, no prior experience required.
cards_problem:
  - icon: 🚫
    title: Reproducibility is broken
    details: Dependency hell, dead links to reference data, hardcoded paths, missing configs. Most published bioinformatics analyses cannot be re-run a year later.
  - icon: 🤖
    title: AI hallucinates biology
    details: Large language models guess star alleles, invent gene-drug associations, and cite retracted papers. Without grounded skills, AI in genomics is unreliable.
  - icon: ⏱
    title: Manual pipelines take weeks
    details: A clinical-grade variant annotation requires VEP, ClinVar lookup, gnomAD frequency checks, CPIC cross-referencing, and manual prioritisation. Each step is a separate tool with its own interface.
  - icon: 🌍
    title: Equity gaps persist
    details: 86% of GWAS participants are of European descent. Polygenic risk scores lose up to 80% accuracy in non-European populations. AI trained on biased data amplifies existing disparities.
stats_community:
  - title: '488'
    details: GitHub Stars
  - title: '85'
    details: Forks
  - title: '39'
    details: Skills
  - title: '13'
    details: Contributors
cards_materials:
  - title: variant-annotation
    details: Annotates VCF variants via Ensembl VEP REST API. Extracts ClinVar significance, gnomAD frequencies, and assigns Tier 1-4 priority. Outputs report, TSV, and JSON.
  - title: pharmgx-reporter
    details: Pharmacogenomic report from 23andMe/AncestryDNA data. 12 genes, 31 SNPs, 51 drugs. CPIC-grounded, zero external dependencies, runs offline.
  - title: clinpgx
    details: Deep gene-drug lookup via the ClinPGx API. Provides detailed CPIC guideline context, PharmGKB annotations, and FDA label information.
---

<script setup lang="ts">
import { VPFeatures } from 'vitepress/theme-without-fonts'
</script>

<Badge type="tip" text="Systems Biology Workshop" />

# Agentic _Variant Interpretation_

Hands-on with a real human genome. Annotate clinically relevant variants, interpret pharmacogenomic findings, and understand what AI changes (and does not change) about genomic analysis.

Dr Manuel Corpas · University of Westminster · 27 March 2026

[Open in Google Colab](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-variant-interpretation.ipynb){.md-button .md-button--primary}
[GitHub Repository](https://github.com/ClawBio/ClawBio){.md-button}

::: info Contents

1. [What is ClawBio?](#about)
2. [The Problem it Addresses](#problem)
3. [Community and Growth](#community)
4. [Background: Variant Interpretation](#background)
5. [Workshop Materials and Links](#materials)
6. [Step-by-Step Walkthrough](#walkthrough)
7. [Understanding Your Results](#results)
8. [Take-Home Messages](#takeaways)

:::

::: tip Step 3 of 5: Your first hands-on genomics workshop
This is **Step 3** in the ClawBio tutorial sequence. In [Step 1](/tutorials/run-your-first-skill) you ran a skill demo. In [Step 2](/tutorials/build-a-skill) you built a skill from scratch. Now you apply ClawBio to a real human genome: variant annotation, pharmacogenomics, and clinical interpretation.
:::

[View introductory slides](/workshop-slides/){.md-button}

<Badge type="tip" text="Introduction" />

## What is ClawBio? {#about}

A bioinformatics-native AI agent skill library. Curated, reproducible, open-source.

### 1. Bioinformatics skills for AI agents {#slide-1}

ClawBio is a collection of self-contained, reproducible bioinformatics skills that any AI agent can call. Each skill handles a specific task: annotating variants, scoring pharmacogenomic risk, running differential expression, searching clinical trials, and more. The skills run locally, keep genetic data on your machine, and produce structured, auditable outputs.

Think of it as a toolbox. The AI agent decides which tool to pick up. The tool does the analysis. You review the results.

### 2. Local-first. Reproducible. Open {#slide-2}

- **Local-first**: your genomic data never leaves your laptop. Skills process everything in-place.
- **Reproducible**: every skill exports `commands.sh`, `environment.yml`, and SHA-256 checksums. Re-run any analysis and get the same output.
- **Open-source**: MIT licensed. Fork it, extend it, contribute back.
- **Equity-aware**: built-in HEIM diversity metrics flag when analyses depend on biased reference data.

### 3. From raw data to clinical-grade report in one command {#slide-3}

```text
# Traditional approach: 6 manual steps across 3 tools
vep --input sample.vcf --output vep_out.txt --cache
# ...parse JSON, cross-reference ClinVar, check gnomAD, read CPIC tables...

# ClawBio: one command
python clawbio.py run variant-annotation --input sample.vcf --output report/
Annotated 21 variants. 3 Tier 1 (pathogenic). 6 Tier 2 (drug response). Report saved.
```

<Badge type="tip" text="The problem" />

## Why bioinformatics needs agent skills {#problem}

<VPFeatures :features="$frontmatter.cards_problem" />

::: info ClawBio's solution
Every skill is self-contained with pinned dependencies, demo data, and reproducibility metadata. The AI agent routes to the right skill, the skill does the grounded analysis, and the human reviews the structured output. No hallucination. No broken pipelines.
:::

ClawBio bridges that gap:

| Problem                                   | How ClawBio solves it                                                                                   |
| ----------------------------------------- | ------------------------------------------------------------------------------------------------------- |
| Manual pipelines are slow and error-prone | Each analysis is packaged as a one-click "skill" with built-in demo data                                |
| AI hallucinates biology                   | Every skill is grounded in published databases (ClinVar, CPIC, gnomAD), not language model guesses      |
| Reproducibility is broken                 | Every run produces a reproducibility bundle (exact commands, checksums, versions)                       |
| Genetic data is sensitive                 | All processing happens on your machine (or your Colab session). Nothing is uploaded to ClawBio servers. |

<Badge type="tip" text="Community" />

## Growth and contributors {#community}

<VPFeatures :features="$frontmatter.stats_community" />

The project launched in January 2026 and has been used at hackathons (Imperial College, DoraHacks), university courses (Westminster, UCL), and research labs.

### Project milestones

#### v0.4 — Galaxy Integration <Badge type="info" text="March 2026" />

Bridge to 8,000+ Galaxy tools. BioBlend SDK integration. Cross-platform skill chaining.

#### v0.3.1 — Agent-Friendly <Badge type="info" text="March 2026" />

Added `llms.txt`, `AGENTS.md`, and machine-readable `catalog.json` so any AI agent can discover and use ClawBio skills automatically.

#### v0.3 — Imperial College AI Agent Hackathon <Badge type="info" text="March 2026" />

Security audit (32 fixes). Full README overhaul. Production deployment of RoboTerri Telegram bot.

#### v0.2 — Tests and CI <Badge type="info" text="February 2026" />

57 automated tests. GitHub Actions CI pipeline. ClawHub skill registry.

#### v0.1 — First public release <Badge type="info" text="January 2026" />

Core skills: variant annotation, pharmacogenomics, equity scoring, nutrigenomics. The Corpasome as demo genome.

::: info Join the community
ClawBio is open to contributions. Wanted skills include GWAS automation (PLINK/REGENIE), clinical ACMG classification, pathway enrichment (GO/KEGG), phylogenetics, and spatial transcriptomics. See the [contributing guide](https://github.com/ClawBio/ClawBio/blob/main/CONTRIBUTING.md) to get started.
:::

<Badge type="tip" text="Background" />

## Variant interpretation: the biology before the AI {#background}

This section covers the key concepts you need before running the practical.

### 4. Genomic variation in a nutshell {#slide-4}

Every human genome carries 4 to 5 million single nucleotide polymorphisms (SNPs) compared to the reference genome. Most are benign. A small fraction affect protein function, drug metabolism, or disease risk. The challenge is finding the variants that matter in a sea of noise.

Beyond SNPs, variation includes insertions/deletions (indels), copy number variants (CNVs), and structural rearrangements. This workshop focuses on SNPs and small indels because they are what consumer genotyping platforms (23andMe, AncestryDNA) measure.

### 5. The ACMG five-tier classification {#slide-5}

The American College of Medical Genetics and Genomics (ACMG) defines five categories for variant classification:

| Category                                         | Meaning                         | Clinical action                     |
| ------------------------------------------------ | ------------------------------- | ----------------------------------- |
| <Badge type="danger" text="Pathogenic" />        | Directly contributes to disease | Report. Genetic counselling.        |
| <Badge type="danger" text="Likely pathogenic" /> | Strong evidence, not conclusive | Report with caveat.                 |
| <Badge type="warning" text="VUS" />              | Uncertain significance          | Do not act on. May be reclassified. |
| <Badge type="tip" text="Likely benign" />        | Probably no clinical effect     | Generally not reported.             |
| <Badge type="tip" text="Benign" />               | No disease association          | Not reported.                       |

**Key point:** VUS (Variant of Uncertain Significance) is the honest answer when there is not enough evidence. You will never catch up with the classification backlog. Neither will AI. Learning to communicate uncertainty is a core clinical skill.

::: warning More than half of all known variants are VUS
The classification backlog is enormous and growing. "We don't know yet" is often the most honest answer in genomics. This is true for humans and AI alike.
:::

### 6. The annotation pipeline {#slide-6}

A standard variant interpretation workflow follows this chain:

```text
VCF → VEP → ClinVar → gnomAD → ACMG → Report
```

- **VCF**: Variant Call Format, the standard file for storing genomic variants
- **VEP**: Ensembl Variant Effect Predictor, determines functional consequence (missense, synonymous, etc.)
- **ClinVar**: NCBI database of variant-disease associations
- **gnomAD**: Genome Aggregation Database, population allele frequencies across 76,000+ genomes
- **ACMG**: Classification framework that combines all evidence into a five-tier verdict

### 7. Pharmacogenomics: when your genome affects your medication {#slide-7}

Pharmacogenomics (PGx) studies how genetic variation affects drug response. The key genes and their clinical impact:

| Gene                | Drugs affected                             | Clinical consequence                                   |
| ------------------- | ------------------------------------------ | ------------------------------------------------------ |
| **CYP2D6**          | Codeine, tamoxifen, SSRIs (51 drugs total) | Poor metabolisers get no pain relief from codeine      |
| **CYP2C19**         | Clopidogrel (Plavix), PPIs                 | Poor metabolisers: clopidogrel does not work           |
| **CYP2C9 + VKORC1** | Warfarin                                   | Wrong dose causes dangerous bleeding or clotting       |
| **TPMT**            | Azathioprine, 6-MP                         | Poor metabolisers: severe bone marrow toxicity         |
| **DPYD**            | 5-fluorouracil, capecitabine               | Deficiency can be fatal at standard chemotherapy doses |

CPIC (Clinical Pharmacogenetics Implementation Consortium) publishes evidence-based guidelines that map genotype to drug recommendation. ClawBio's pharmgx-reporter skill implements these guidelines directly.

### 8. The equity problem in genomics {#slide-8}

Genomic databases are heavily biased toward European populations:

- **86%** of GWAS participants are of European ancestry
- BRCA variant databases have **30x more** entries for European populations
- Polygenic risk scores lose up to **80% accuracy** in non-European populations
- 44% of neglected tropical diseases have **zero** dedicated genomic research infrastructure

AI trained on biased data amplifies existing disparities. A variant classified as "benign" in European databases may be pathogenic in another population but simply unstudied. ClawBio's equity-scorer skill quantifies this gap using the HEIM (Health Equity Impact Metric) framework.

### 9. The Corpasome: a real open genome {#slide-9}

In 2013, Manuel Corpas published his 23andMe genotype data under a CC0 (public domain) licence, making it one of the first fully open personal genomes. This workshop uses the Corpasome as its primary dataset.

Real findings from this genome include:

- **Factor V Leiden** (rs6025): carrier for thrombophilia risk
- **HFE C282Y** (rs1800562): carrier for hereditary haemochromatosis
- **CFTR deltaF508** (rs113993960): carrier for cystic fibrosis
- **VKORC1 + CYP2C9**: warfarin sensitivity (AVOID standard dose)
- **MTHFR C677T** (rs1801133): folate metabolism variant
- **APOE e3/e4**: elevated Alzheimer's risk factor

Citation: Corpas, M. (2013). Crowdsourcing the Corpasome. _Source Code for Biology and Medicine_, 8, 13. [doi:10.1186/1751-0473-8-13](https://doi.org/10.1186/1751-0473-8-13)

<Badge type="tip" text="Materials" />

## Workshop materials and links {#materials}

Everything you need to run the practical. No local installation required.

### Essential links

| Resource                    | Link                                                                                                                           | Notes                                       |
| --------------------------- | ------------------------------------------------------------------------------------------------------------------------------ | ------------------------------------------- |
| **Google Colab notebook**   | [Open in Colab](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-variant-interpretation.ipynb) | Main practical. Runs in browser, free tier. |
| **Lecture slides (PPTX)**   | [Download](https://github.com/ClawBio/ClawBio/raw/main/slides/OpenClaw-Bio-10-Tips.pptx)                                       | ClawBio overview deck                       |
| **ClawBio GitHub**          | [github.com/ClawBio/ClawBio](https://github.com/ClawBio/ClawBio)                                                               | Source code, skills, documentation          |
| **Corpasome paper**         | [doi:10.1186/1751-0473-8-13](https://doi.org/10.1186/1751-0473-8-13)                                                           | Corpas (2013), Source Code Biol Med         |
| **Ensembl VEP**             | [ensembl.org/vep](https://www.ensembl.org/info/docs/tools/vep/index.html)                                                      | Variant Effect Predictor (public REST API)  |
| **ClinVar**                 | [ncbi.nlm.nih.gov/clinvar](https://www.ncbi.nlm.nih.gov/clinvar/)                                                              | Variant-disease associations database       |
| **gnomAD**                  | [gnomad.broadinstitute.org](https://gnomad.broadinstitute.org/)                                                                | Population allele frequency data            |
| **CPIC Guidelines**         | [cpicpgx.org](https://cpicpgx.org/)                                                                                            | Pharmacogenomics clinical guidelines        |
| **ACMG Standards**          | [Richards et al. (2015)](https://doi.org/10.1038/gim.2015.30)                                                                  | Genetics in Medicine 17(5):405-24           |
| **ClawBio Slack community** | [Join the ClawBio Slack](https://clawbio.ai/join/slack/)                                                                       |                                             |

### Skills used in this workshop

<VPFeatures :features="$frontmatter.cards_materials" />

### Requirements

- A Google account (for Colab access)
- A web browser (Chrome, Firefox, or Safari)
- No installation, no API keys, no payment required
- Approximately 30 minutes for the guided practical

### Opening the notebook

When it opens, you will see a document with text blocks and code blocks. Code blocks have a **play button** on the left. Click the play button to run each block in order, from top to bottom.

::: tip First time using Google Colab?
Google Colab is a free service that lets you run Python code in your browser. You do not need to know Python. Just click the play button on each code cell and read the output. If Colab asks you to "connect to a runtime", click **Connect** in the top right corner.
:::

<Badge type="tip" text="Walkthrough" />

## Step-by-step workshop instructions {#walkthrough}

Open the [Colab notebook](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-variant-interpretation.ipynb) and follow along.

### Step 0: Setup (2 minutes) {#step-0}

Run the first two code cells. They clone the ClawBio repository and install dependencies (`pysam`, `requests`, `pandas`, `matplotlib`). You should see:

```text
ClawBio loaded successfully
Skills available: 39
```

::: warning If Colab is slow
The git clone takes 10-20 seconds. If it times out, click "Runtime > Restart and run all". The Colab free tier occasionally throttles new sessions.
:::

### Step 1: Explore the Corpasome (5 minutes) {#step-1}

The notebook loads Manuel Corpas's 23andMe genotype file (gzipped, ~600,000 SNPs). You will see:

- The 23andMe file format: rsID, chromosome, position, genotype
- Total SNP count across all chromosomes
- A per-chromosome breakdown showing Chr 1 has the most variants and Chr 22 the fewest

**Discussion point:** Why does chromosome 1 have the most SNPs? (It is the largest chromosome, ~249 Mb.)

### Step 2: Convert to VCF (3 minutes) {#step-2}

The notebook extracts 21 clinically relevant variants from the full genotype file and converts them to VCF format. These span:

- **Pharmacogenomics**: CYP2C19, CYP2C9, CYP2D6, VKORC1, TPMT, MTHFR
- **Cancer risk**: BRCA1, TP53
- **Cardiovascular**: Factor V (F5), Prothrombin (F2), HFE
- **Other Mendelian**: CFTR, APOE, SERPINA1

The output VCF is small enough to annotate in seconds using the free Ensembl REST API.

### Step 3: Run variant annotation (5 minutes) {#step-3}

This is the core analysis step. The `variant-annotation` skill sends the 21 variants to Ensembl VEP and enriches them with ClinVar and gnomAD data. The output includes:

- A **report.md** with a prioritised summary of findings
- An **annotated\_variants.tsv** table with per-variant details
- A **result.json** for programmatic access

::: info What to watch for
The VEP API processes 21 variants in a single batch (under the 200-variant limit). You should see status messages as each batch is submitted and cached. If the API is slow, the skill will retry automatically.
:::

::: info No API key needed
The Ensembl VEP REST API is free and public. ClawBio handles all the formatting and submission automatically.
:::

### Step 4: Pharmacogenomic interpretation (5 minutes) {#step-4}

The `clinpgx` skill maps the annotated variants to CPIC drug recommendations. The key output is a gene-by-gene metaboliser profile and a drug recommendation table.

The warfarin finding is the highlight of this step: the combination of VKORC1 TT (high sensitivity) and CYP2C9 \*1/\*2 (intermediate metaboliser) triggers an **AVOID or significantly reduce dose** recommendation. Without genotyping, a standard dose could cause dangerous bleeding.

### Step 5: Exercises (15 minutes, independent work) {#step-5}

Three exercises for students:

| Exercise | Task                                                                                                                                                                | Status   |
| -------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------- |
| **5a**   | Run variant-annotation on the bundled 20-variant synthetic ClinVar panel (`--demo` flag). Compare the findings with your Corpasome results.                         | Required |
| **5b**   | Upload your own 23andMe or AncestryDNA file and re-run Steps 2-4 on your data. _Privacy note: data stays in Colab, deleted on session end._                         | Optional |
| **5c**   | Pick one gene from the results. Research its function, ACMG classification, gnomAD frequency, and write a brief interpretation: would you report this to a patient? | Required |

<Badge type="tip" text="Results guide" />

## Understanding your results {#results}

What the output tables and reports mean, and how to interpret the key findings.

### Priority tiers

The variant-annotation skill assigns every variant a priority tier based on clinical significance, population frequency, and functional impact:

| Tier                                   | Criteria                                                                    | Example from Corpasome                                    |
| -------------------------------------- | --------------------------------------------------------------------------- | --------------------------------------------------------- |
| <Badge type="danger" text="Tier 1" />  | Pathogenic or likely pathogenic in ClinVar. Rare in gnomAD (AF &lt; 0.001). | CFTR deltaF508 (rs113993960), carrier for cystic fibrosis |
| <Badge type="info" text="Tier 2" />    | Drug response variant or established risk factor. CPIC-actionable.          | VKORC1 rs9923231 TT, warfarin high sensitivity            |
| <Badge type="warning" text="Tier 3" /> | Variant of uncertain significance. Insufficient evidence to classify.       | Rare missense variants with no ClinVar entry              |
| <Badge type="tip" text="Tier 4" />     | Benign or likely benign. Common in populations (> 1% frequency).            | MTHFR A1298C (rs1801131), common polymorphism             |

### Key findings from the Corpasome

### Finding 1: Factor V Leiden (rs6025) <Badge type="danger" text="Tier 1" />

**Gene:** F5 (coagulation factor V). **Genotype:** heterozygous carrier.\
**Clinical meaning:** 3-8x increased risk of venous thromboembolism (blood clots). The most common inherited thrombophilia in Europeans (~5% carrier frequency). Relevant for oral contraceptive prescribing, surgery planning, and long-haul travel advice.\
**Action:** Reportable finding. Genetic counselling recommended for family cascade testing.

### Finding 2: HFE C282Y (rs1800562) <Badge type="danger" text="Tier 1" />

**Gene:** HFE (homeostatic iron regulator). **Genotype:** heterozygous carrier.\
**Clinical meaning:** Carrier for hereditary haemochromatosis. Homozygotes (C282Y/C282Y) accumulate excess iron, leading to liver damage, diabetes, and heart failure if untreated. Heterozygous carriers have mildly elevated iron but rarely develop clinical disease.\
**Action:** Monitor serum ferritin periodically. No treatment needed for carriers.

### Finding 3: CFTR deltaF508 (rs113993960) <Badge type="danger" text="Tier 1" />

**Gene:** CFTR (cystic fibrosis transmembrane conductance regulator). **Genotype:** heterozygous carrier.\
**Clinical meaning:** Carrier for cystic fibrosis, the most common lethal autosomal recessive condition in Europeans (~1 in 25 carrier frequency). Two copies needed for disease. Relevant for reproductive planning.\
**Action:** Partner testing recommended before family planning.

### Finding 4: Warfarin: CYP2C9 + VKORC1 <Badge type="info" text="Tier 2" />

**Genes:** CYP2C9 (\*1/\*2, intermediate metaboliser) + VKORC1 (rs9923231 TT, high sensitivity).\
**Clinical meaning:** This combination means warfarin is metabolised more slowly than average AND the drug target is more sensitive. Standard dosing would cause dangerously high drug levels and serious bleeding risk.\
**CPIC recommendation:** AVOID standard dose. Use pharmacogenomic-guided dosing algorithm or consider alternative anticoagulants (DOACs).\
**Why this matters:** Warfarin has a narrow therapeutic window. Too little means clotting; too much means haemorrhage. This is the textbook example of pharmacogenomics saving lives.

### Finding 5: APOE e3/e4 (rs429358 + rs7412) <Badge type="warning" text="Risk factor" />

**Gene:** APOE (apolipoprotein E). **Genotype:** e3/e4.\
**Clinical meaning:** The e4 allele is the strongest common genetic risk factor for late-onset Alzheimer's disease. One copy (e3/e4) increases risk approximately 3-fold compared to e3/e3. Two copies (e4/e4) increase risk ~12-fold. However, many e4 carriers never develop Alzheimer's, and many Alzheimer's patients do not carry e4.\
**Ethical note:** APOE status is an ACMG secondary finding (SF v3.2). Disclosure is recommended but must be accompanied by counselling. The result is probabilistic, not deterministic.

### Finding 6: MTHFR C677T (rs1801133) <Badge type="info" text="Tier 2" />

**Gene:** MTHFR (methylenetetrahydrofolate reductase). **Genotype:** heterozygous.\
**Clinical meaning:** Reduced enzyme activity for folate metabolism. Heterozygotes retain ~65% activity (not clinically significant for most people). Homozygotes (~35% activity) may benefit from methylfolate supplementation, especially during pregnancy. The variant is extremely common (~30-40% of Europeans are carriers).\
**Context:** MTHFR is frequently over-interpreted in direct-to-consumer reports. Most carriers require no clinical action.

### Reading the annotated variants table

The TSV output contains one row per variant. Key columns:

| Column                 | What it means                                                                     |
| ---------------------- | --------------------------------------------------------------------------------- |
| `gene`                 | Gene symbol (e.g., CYP2D6, CFTR)                                                  |
| `consequence`          | Functional effect: missense\_variant, synonymous, frameshift, etc.                |
| `impact`               | VEP impact tier: HIGH, MODERATE, LOW, MODIFIER                                    |
| `clinvar_significance` | ClinVar classification: Pathogenic, Likely pathogenic, VUS, Benign, Drug response |
| `gnomad_af`            | Global allele frequency in gnomAD. Values below 0.001 (0.1%) are considered rare. |
| `priority_tier`        | ClawBio's computed tier (1-4) combining all evidence fields                       |
| `priority_score`       | Numeric score for ranking within a tier. Higher means more clinically relevant.   |

::: warning Important limitations
Consumer genotyping arrays (23andMe, AncestryDNA) test ~600,000 of the genome's ~3 billion positions. They miss structural variants, most rare variants, and cannot reliably detect copy number changes. A "clear" report from a genotyping array does not mean the genome is free of pathogenic variants. Clinical-grade whole genome sequencing covers far more ground.
:::

<Badge type="tip" text="Summary" />

## Take-home messages {#takeaways}

### 1. The fundamentals have not changed

Variant interpretation still requires understanding of molecular biology, population genetics, clinical context, and the ACMG framework. AI accelerates the mechanical steps (annotation, database lookups, prioritisation), but it does not replace the human judgement needed to decide whether a variant is clinically actionable.

### 2. Speed has changed dramatically

What used to take a bioinformatician days (downloading tools, configuring environments, running VEP, parsing output, cross-referencing databases) now takes minutes with agent-driven skills. The bottleneck shifts from data processing to interpretation and clinical decision-making.

### 3. Pharmacogenomics is actionable today

Drug-gene interactions like warfarin/CYP2C9/VKORC1 are well-established, guideline-supported, and directly affect prescribing decisions. This is not hypothetical future medicine. It is already implemented in leading hospitals through pre-emptive PGx testing.

### 4. VUS is the honest answer

Over half of all variants in ClinVar are classified as VUS. The backlog is growing faster than reclassification efforts. Communicating uncertainty to patients, rather than overpromising on what genomics can deliver, is a core skill for anyone working in this field.

### 5. Equity gaps are real and growing

AI systems trained on biased data amplify existing disparities. A variant that appears benign in European databases may be pathogenic in an understudied population. Every genomic analysis should consider the ancestry context of the individual and the reference databases being queried.

### 6. Open data enables open science

This entire workshop runs on a CC0-licensed genome, open-source skills, free public APIs, and a free Colab notebook. Reproducible, accessible, and transparent. Anyone in the world can run the same analysis and get the same results. That is the standard to aim for.

::: danger Medical disclaimer
ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. The findings discussed in this workshop are for educational purposes only. Consult a healthcare professional before making any medical decisions based on genetic data.
:::

<Badge type="tip" text="Get involved" />

## Continue exploring

ClawBio has 39 skills covering pharmacogenomics, ancestry analysis, equity scoring, single-cell RNA-seq, GWAS, proteomics, metagenomics, and more.

[Open the Colab Notebook](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-variant-interpretation.ipynb){.md-button .md-button--primary}
[Browse Skills](/docs/skills/){.md-button}
[Join the Slack](https://clawbio.ai/join/slack/){.md-button}

## What's next

This workshop analysed a **single genome** using a **SNP array** (~600K positions). The next two workshops build on this:

| Workshop                                        | What it adds                                                                                                                                                                    | Level        |
| ----------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------ |
| [GWAS Workshop](/tutorials/gwas-workshop)       | Scale from one genome to **population-level** analysis. Query nine GWAS databases, compute polygenic risk scores, and fine-map causal variants using public summary statistics. | Intermediate |
| [30x WGS Workshop](/tutorials/30x-wgs-workshop) | Analyse the **same genome at full resolution** (30x whole-genome sequencing). Discover structural variants, indels, and copy number changes invisible to SNP arrays.            | Intermediate |

**Previous:** [Build a Skill](/tutorials/build-a-skill) | **Next step:** [GWAS Workshop](/tutorials/gwas-workshop)

**Full workshop sequence:** [Run Your First Skill](/tutorials/run-your-first-skill) [Build a Skill](/tutorials/build-a-skill) Variant Interpretation [GWAS](/tutorials/gwas-workshop) [30x WGS](/tutorials/30x-wgs-workshop)
