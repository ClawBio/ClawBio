---
title: Exploring a Personal Genome at 30x Depth
description: Explore a real 30x whole-genome sequence with ClawBio in Google Colab. Structural variants, QC metrics, pharmacogenomics. No installation required.
stats_about:
  - title: 3.7M
    details: SNPs
  - title: 912K
    details: Indels
  - title: 8,925
    details: Structural Variants
  - title: 1,387
    details: CNVs
cards_materials:
  - title: variant-annotation
    details: Annotates VCF variants via Ensembl VEP REST API. Extracts ClinVar significance, gnomAD frequencies, and assigns Tier 1-4 priority. Outputs report, TSV, and JSON.
  - title: pharmgx-reporter
    details: Pharmacogenomic report from genotype data. 12 genes, 31 SNPs, 51 drugs. CPIC-grounded, zero external dependencies, runs offline. Now compatible with WGS VCF input.
  - title: bio-orchestrator
    details: Routes queries to the right skill automatically. Handles multi-step analyses that span variant annotation, pharmacogenomics, and structural variant exploration.
stats_results:
  - title: 3.7M
    details: SNPs
  - title: 912K
    details: Indels
  - title: 8,925
    details: SVs
  - title: 1,387
    details: CNVs
  - title: '2.03'
    details: Ti/Tv
  - title: '1.63'
    details: Het/Hom
---

<script setup lang="ts">
import { VPFeatures } from 'vitepress/theme-without-fonts'
</script>

<Badge type="tip" text="Whole-Genome Sequencing Workshop" />

# Exploring a _Personal Genome_ at 30x Depth

Go beyond SNP chips. Explore 3.7 million SNPs, 912,000 indels, and 8,925 structural variants from a real human genome. Everything runs in Google Colab. No installation, no API keys, no cost.

Dr Manuel Corpas · University of Westminster · 2026

[Open in Google Colab](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/workshop-30x-wgs.ipynb){.md-button .md-button--primary}
[GitHub Repository](https://github.com/ClawBio/ClawBio){.md-button}

::: info Contents

1. [What is this dataset?](#about)
2. [Background: WGS Quality and Structural Variants](#background)
3. [Workshop Materials and Links](#materials)
4. [Step-by-Step Walkthrough](#walkthrough)
5. [Understanding Your Results](#results)
6. [Take-Home Messages](#takeaways)

:::

::: warning Early release: testers welcome
This workshop has not been fully tested end-to-end. If you hit errors, please [file an issue on GitHub](https://github.com/ClawBio/ClawBio/issues) or message Manuel directly. Your feedback makes this better for everyone.
:::

::: tip Step 5 of 5: Builds on Steps 3 and 4
This is the final step in the ClawBio tutorial sequence. In **Step 3** ([Variant Interpretation Workshop](/tutorials/variant-interpretation-workshop)) you analysed a SNP array (~600K positions). In **Step 4** ([GWAS Workshop](/tutorials/gwas-workshop)) you scaled up to population-level analysis. Now you return to the same individual genome at **full 30x whole-genome sequencing resolution**, revealing variant types that are invisible to both arrays and summary statistics.
:::

## What's new compared to previous workshops

|                   | Workshop 1 (Variant Interpretation) | Workshop 2 (GWAS)                                | This workshop (30x WGS)                             |
| ----------------- | ----------------------------------- | ------------------------------------------------ | --------------------------------------------------- |
| **Data**          | 23andMe SNP array (~600K)           | Population summary statistics                    | 30x WGS (4.6M variants)                             |
| **Variant types** | SNPs only                           | SNP associations                                 | SNPs + indels + structural variants + CNVs          |
| **New concepts**  | ACMG, VEP, ClinVar, CPIC            | PRS, fine-mapping, cross-ancestry                | QC metrics, Ti/Tv, structural variants, WGS vs chip |
| **Key insight**   | "What do my variants mean?"         | "Which variants matter at the population level?" | "What does my genome look like at full resolution?" |
| **Skills used**   | vcf-annotator, pharmgx-reporter     | gwas-lookup, gwas-prs, fine-mapping              | variant-annotation (WGS), QC baselines              |

<Badge type="tip" text="The dataset" />

## What is this dataset? {#about}

A complete human genome, sequenced at 30x depth, published under open access. What SNP arrays miss, WGS captures.

<VPFeatures :features="$frontmatter.stats_about" />

### 1. A real genome, fully open {#slide-1}

Manuel Corpas published his 30x whole-genome sequence under CC0 (public domain) on Zenodo (DOI: [10.5281/zenodo.19297389](https://doi.org/10.5281/zenodo.19297389)). The genome was sequenced by Dante Labs on an Illumina platform and aligned to the GRCh37 reference.

The dataset contains SNPs, indels, and structural variants (DEL, DUP, INV, BND, INS), plus copy number variant calls. This is a complete picture of one human genome, not a sparse sampling of pre-selected positions.

::: info Research and educational use
This dataset is provided for research and educational purposes only. It is not intended for clinical decision-making.
:::

::: info Ethics approval
Use of this personal genome data for research was approved by the UNIR Research Ethics Committee (Comite de Etica de la Investigacion) on 28 Jan 2021, under protocol **PI:029/2020** ("Healthy Genome Project"), with Manuel Corpas as principal investigator.
:::

### 2. What WGS captures that SNP arrays miss {#slide-2}

SNP chips test approximately 600,000 pre-selected positions. WGS sequences every base pair across the entire genome. The difference is not incremental; it is a different category of data.

| Metric                  | SNP Array             | 30x WGS    |
| ----------------------- | --------------------- | ---------- |
| **SNPs**                | ~600,000              | ~3,716,648 |
| **Indels**              | 0                     | ~912,009   |
| **Structural variants** | 0                     | 8,925      |
| **CNVs**                | 0                     | 1,387      |
| **Gene coverage**       | Sparse (pre-selected) | Complete   |
| **Ti/Tv ratio**         | N/A                   | 2.03       |
| **Het/Hom ratio**       | N/A                   | 1.63       |

SNP arrays are useful for population-scale screening, but they are blind to insertions, deletions, inversions, duplications, and novel variants not on the chip. WGS sees all of these.

### 3. Pre-built subsets for instant analysis {#slide-3}

The full genome VCF is large. For this workshop, we provide pre-extracted subsets committed to the repository. No bulk download needed for the tutorial.

| Subset           | Contents                                          | File                                          |
| ---------------- | ------------------------------------------------- | --------------------------------------------- |
| **chr20**        | SNPs + indels from chromosome 20 (tutorial focus) | `corpas-30x/subsets/chr20_snps_indels.vcf.gz` |
| **PGx loci**     | 5 pharmacogenomic variants                        | `corpas-30x/subsets/pgx_loci.vcf.gz`          |
| **NutriGx loci** | 11 nutrigenomic variants                          | `corpas-30x/subsets/nutrigx_loci.vcf.gz`      |
| **SV calls**     | 8,925 structural variant calls                    | `corpas-30x/subsets/sv_calls.vcf.gz`          |
| **CNV calls**    | 1,387 copy number variant calls                   | `corpas-30x/subsets/cnv_calls.vcf.gz`         |

<Badge type="tip" text="Background" />

## WGS quality, structural variants, and clinical context {#background}

The concepts you need before running the practical.

### 4. QC metrics: how to tell if a genome is good {#slide-4}

Three numbers tell you most of what you need to know about a WGS callset:

- **Ti/Tv ratio**: transitions vs transversions. Expected value for WGS is ~2.0. A ratio well below 2.0 suggests contamination, alignment artefacts, or low-quality variant calls.
- **Het/Hom ratio**: heterozygous vs homozygous variant calls. Expected range for a single individual is 1.5 to 1.7. Values outside this range may indicate sample contamination (too high) or consanguinity (too low).
- **Total variant count**: a European genome typically carries 3.5 to 4.5 million SNPs relative to GRCh37. Counts far outside this range warrant investigation.

This genome: Ti/Tv = **2.03**, Het/Hom = **1.63**, total SNPs = **3,716,648**. All within expected ranges.

::: tip Why is Ti/Tv expected to be ~2.0?
Transitions (purine to purine, or pyrimidine to pyrimidine) are chemically more likely than transversions (purine to pyrimidine or vice versa) due to the molecular structure of the bases. A random collection of errors would give Ti/Tv ~0.5, so a value near 2.0 confirms that most calls are real biological variants.
:::

### 5. Structural variants: the hidden layer {#slide-5}

Structural variants (SVs) are genomic rearrangements of 50 bp or larger. They are harder to detect than SNPs and indels, require specialised callers, and are frequently missed by standard short-read pipelines. Yet SVs contribute disproportionately to rare disease.

| SV Type | Description                                                | Count in this genome |
| ------- | ---------------------------------------------------------- | -------------------- |
| **DEL** | Deletion: segment of DNA removed                           | 5,854                |
| **BND** | Breakend / translocation: rearrangement across chromosomes | 1,413                |
| **DUP** | Duplication: segment of DNA copied                         | 778                  |
| **INV** | Inversion: segment flipped in orientation                  | 673                  |
| **INS** | Insertion: new segment of DNA added                        | 207                  |

SVs range in size from 50 bp to megabases. An estimated 20% of rare disease cases involve structural variants, but most clinical pipelines still focus primarily on SNPs and small indels.

### 6. From SNP chip to WGS: what changes clinically {#slide-6}

Moving from a genotyping array to whole-genome sequencing does not just increase the variant count. It opens entire categories of analysis that are impossible with arrays:

- **Full CYP2D6 haplotyping**: gene deletions and duplications that change metaboliser status are invisible to SNP chips. WGS detects the structural rearrangements directly.
- **HLA typing**: the HLA region is too polymorphic and structurally complex for array-based genotyping. WGS reads through the full region.
- **Novel variant discovery**: arrays only test known positions. WGS finds variants that have never been catalogued before.
- **Coding indels**: frameshift insertions and deletions in protein-coding genes are a major source of loss-of-function. Arrays do not detect them.
- **SVs disrupting gene function**: large deletions or inversions that break genes are only visible with sequencing data.

### 7. The Corpasome: 13 years of open genomics {#slide-7}

The Corpasome is one of the longest-running open personal genome projects:

- **2013**: Manuel Corpas published his 23andMe genotype data under CC0 (public domain). One of the first fully open personal genomes. Used in dozens of studies and teaching exercises worldwide.
- **2026**: The same individual, now sequenced at 30x depth by Dante Labs. Full WGS data released under CC0 on Zenodo.

Two datasets, same genome, 13 years apart. The 23andMe file has ~600,000 SNPs. The WGS file has 3.7 million SNPs, 912,000 indels, and 8,925 structural variants. Same person, radically different resolution.

Citations:\
Corpas, M. (2013). Crowdsourcing the Corpasome. _Source Code for Biology and Medicine_, 8, 13. [doi:10.1186/1751-0473-8-13](https://doi.org/10.1186/1751-0473-8-13)\
Corpas, M. (2026). 30x WGS of the Corpasome. Zenodo. [doi:10.5281/zenodo.19297389](https://doi.org/10.5281/zenodo.19297389)

<Badge type="tip" text="Materials" />

## Workshop materials and links {#materials}

Everything you need to run the practical. No local installation required.

### Essential links

| Resource                            | Link                                                                                                            | Notes                                       |
| ----------------------------------- | --------------------------------------------------------------------------------------------------------------- | ------------------------------------------- |
| **Google Colab notebook**           | [Open in Colab](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/workshop-30x-wgs.ipynb) | Main practical. Runs in browser, free tier. |
| **Zenodo dataset**                  | [doi:10.5281/zenodo.19297389](https://doi.org/10.5281/zenodo.19297389)                                          | Full 30x WGS VCF (CC0 licence)              |
| **ClawBio GitHub**                  | [github.com/ClawBio/ClawBio](https://github.com/ClawBio/ClawBio)                                                | Source code, skills, documentation          |
| **Variant interpretation workshop** | [Previous workshop](/tutorials/variant-interpretation-workshop)                                                 | SNP chip analysis with 23andMe data         |
| **Ensembl VEP**                     | [ensembl.org/vep](https://www.ensembl.org/info/docs/tools/vep/index.html)                                       | Variant Effect Predictor (public REST API)  |
| **ClinVar**                         | [ncbi.nlm.nih.gov/clinvar](https://www.ncbi.nlm.nih.gov/clinvar/)                                               | Variant-disease associations database       |
| **gnomAD**                          | [gnomad.broadinstitute.org](https://gnomad.broadinstitute.org/)                                                 | Population allele frequency data            |
| **Corpasome paper**                 | [doi:10.1186/1751-0473-8-13](https://doi.org/10.1186/1751-0473-8-13)                                            |                                             |
| **UCSC Genome Browser**             | [genome.ucsc.edu](https://genome.ucsc.edu)                                                                      |                                             |
| **CPIC Guidelines**                 | [cpicpgx.org](https://cpicpgx.org/)                                                                             |                                             |

### Skills used in this workshop

<VPFeatures :features="$frontmatter.cards_materials" />

### Requirements

- A Google account (for Colab access)
- A web browser (Chrome, Firefox, or Safari)
- No installation, no API keys, no payment required
- Approximately 40 minutes for the guided practical

### Prerequisite

This workshop assumes you have completed the [Variant Interpretation Workshop](/tutorials/variant-interpretation-workshop) and ideally the [GWAS Workshop](/tutorials/gwas-workshop). You should be comfortable with VCF files, variant annotation, and basic genomic terminology.

### Opening the notebook

When it opens, click the **play button** on each code cell in order, from top to bottom.

::: tip First time using Google Colab?
Google Colab is a free service that lets you run Python code in your browser. You do not need to know Python. Just click the play button on each code cell and read the output. If Colab asks you to "connect to a runtime", click **Connect** in the top right corner.
:::

<Badge type="tip" text="Walkthrough" />

## Step-by-step workshop instructions {#walkthrough}

Open the [Colab notebook](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/workshop-30x-wgs.ipynb) and follow along.

### Step 0: Setup (2 minutes) {#step-0}

Run the first two code cells. They clone the ClawBio repository and install dependencies (`pysam`, `requests`, `pandas`, `matplotlib`). You should see:

```text
ClawBio loaded successfully
Skills available: 39
WGS subsets found: chr20, pgx_loci, nutrigx_loci, sv_calls, cnv_calls
```

::: warning If Colab is slow
The git clone takes 10-20 seconds. If it times out, click "Runtime > Restart and run all". The Colab free tier occasionally throttles new sessions.
:::

### Step 1: Load and explore the chr20 subset (5 minutes) {#step-1}

The notebook loads the chromosome 20 VCF subset. This is a manageable slice of the full genome, small enough to process quickly but large enough to demonstrate real WGS data. You will see:

- Total variant count on chr20 (SNPs + indels)
- Breakdown by variant type: SNPs vs insertions vs deletions
- Ti/Tv ratio for chr20 (should be close to 2.0)
- Het/Hom ratio for chr20 (should be close to 1.6)

```text
# Example output
chr20 variants loaded: 98,412
SNPs: 84,291 | Insertions: 6,832 | Deletions: 7,289
Ti/Tv: 2.05 | Het/Hom: 1.61
```

**Discussion point:** Why is the Ti/Tv ratio a useful QC metric? (Transitions are biochemically more likely than transversions. A ratio near 2.0 indicates clean, unbiased variant calls.)

### Step 2: Explore structural variants (8 minutes) {#step-2}

Load the SV VCF and examine the types, sizes, and chromosomal distribution of structural variants across the genome.

- Count variants by type: DEL, DUP, INV, BND, INS
- Plot size distribution of deletions and duplications
- Identify the largest deletion and the largest duplication
- Check which genes overlap with large SVs

```text
# SV type counts
DEL:  5,854
BND:  1,413
DUP:    778
INV:    673
INS:    207
Total: 8,925
```

**Discussion point:** Why are deletions the most common SV type? (Deletions are easier to detect from short reads than insertions or complex rearrangements. This is partly biological and partly a detection bias.)

### Step 3: Extract pharmacogenomic variants from WGS (5 minutes) {#step-3}

Load the PGx loci subset extracted from the WGS data. Compare what the whole-genome sequence found at pharmacogenomic loci with what the original 23andMe chip reported.

- Load the 5 PGx variants from the WGS subset
- Cross-reference with the 23andMe findings from the [previous workshop](/tutorials/variant-interpretation-workshop)
- Identify any variants that WGS captured but the SNP chip missed
- Note differences in genotype calling between platforms

::: info Why this matters
SNP arrays can only report on positions that are physically printed on the chip. If a pharmacogenomic variant is not on the chip design, it will never appear in results, regardless of whether the patient carries it. WGS has no such blind spots.
:::

### Step 4: Annotate chr20 variants (5 minutes) {#step-4}

Run the `variant-annotation` skill on a selection of chr20 variants. The Ensembl VEP REST API has a limit of 200 variants per batch, so the notebook selects a clinically relevant subset.

- Select variants in coding regions on chr20
- Submit to VEP for functional annotation
- Retrieve ClinVar significance and gnomAD frequencies
- Review the prioritised output: Tier 1 through Tier 4

```text
# Run annotation on chr20 coding variants
python clawbio.py run variant-annotation --input chr20_coding.vcf --output report/
Annotated 87 variants. 1 Tier 1 (pathogenic). 4 Tier 2 (drug response). Report saved.
```

::: info No API key needed
The Ensembl VEP REST API is free and public. ClawBio handles all the formatting and submission automatically.
:::

### Step 5: Exercises (15 minutes, independent work) {#step-5}

Three exercises for students:

| Exercise | Task                                                                                                                                                                                    | Status   |
| -------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------- |
| **5a**   | Compare WGS PGx findings with the 23andMe PGx results from the previous workshop. Which variants are shared? Which are unique to WGS?                                                   | Required |
| **5b**   | Pick the largest structural variant (by size) from the SV callset. What genes does it overlap? What is the likely functional impact? Search ClinVar and gnomAD for supporting evidence. | Required |
| **5c**   | From the chr20 annotation results, identify any variants not present in ClinVar. These are novel or unclassified. Would you report them? What additional evidence would you need?       | Optional |

<Badge type="tip" text="Results guide" />

## Understanding your results {#results}

How to interpret QC metrics, structural variant types, and the key findings from this genome.

### QC interpretation guide

| Metric            | Expected range          | This genome   | What abnormal values mean                                                                  |
| ----------------- | ----------------------- | ------------- | ------------------------------------------------------------------------------------------ |
| **Ti/Tv ratio**   | ~2.0 for WGS            | **2.03**      | Below 1.5: possible contamination or alignment errors. Above 2.5: possible reference bias. |
| **Het/Hom ratio** | 1.5 to 1.7              | **1.63**      | Above 2.0: possible sample contamination. Below 1.2: possible consanguinity or inbreeding. |
| **Total SNPs**    | 3.5M to 4.5M (European) | **3,716,648** | Counts far outside range: possible ancestry mismatch, contamination, or pipeline error.    |
| **Total indels**  | 700K to 1.2M            | **912,009**   | Very low counts may indicate caller sensitivity issues.                                    |

### Structural variant type guide

| Type                                | What it means                                                  | Biological significance                                                                                                              |
| ----------------------------------- | -------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------ |
| <Badge type="danger" text="DEL" />  | A segment of DNA is missing compared to the reference          | Can remove entire exons or genes. Common cause of loss-of-function. Relevant to carrier screening and rare disease.                  |
| <Badge type="info" text="DUP" />    | A segment of DNA is duplicated (extra copy)                    | Gene duplications can increase gene dosage. In CYP2D6, extra copies create ultra-rapid metabolisers who burn through drugs too fast. |
| <Badge type="warning" text="INV" /> | A segment is flipped in orientation (reversed)                 | Can disrupt genes at breakpoints or alter regulatory elements. Some inversions are polymorphic and benign.                           |
| <Badge type="warning" text="BND" /> | A breakend: one side of a rearrangement, often a translocation | Suggests complex rearrangement across chromosomes. Can create fusion genes (relevant in cancer).                                     |
| <Badge type="tip" text="INS" />     | New DNA inserted relative to the reference                     | Can be mobile element insertions (Alu, LINE) or novel sequence. Hardest SV type to detect from short reads.                          |

### Key statistics from this genome

<VPFeatures :features="$frontmatter.stats_results" />

::: info What WGS found that the SNP chip missed
The 23andMe chip reported ~600,000 SNPs from this individual. The 30x WGS found over 3.7 million SNPs (6x more), plus 912,000 indels and 8,925 structural variants that were completely invisible to the array. The indels alone include frameshift variants in coding genes, and the structural variants include deletions spanning multiple exons. None of this information exists in a SNP chip report.
:::

::: tip Key insight
The 23andMe chip tested 21 pharmacogenomic positions and found genotypes at all of them (including reference-homozygous calls). The WGS found 5 variant calls at those same positions: the others are homozygous reference. Both platforms agree on the result, but WGS also captures the surrounding genomic context: nearby indels, structural variants, and novel SNPs that the chip was not designed to test.

In clinical practice, this matters most for genes like CYP2D6, where whole-gene deletions and duplications (detectable by WGS, invisible to arrays) can completely change a patient's metaboliser status and drug response.
:::

::: warning Important limitations
Short-read WGS (like this Illumina dataset) still has blind spots. Highly repetitive regions, segmental duplications, and some complex SVs are better resolved by long-read sequencing (PacBio, Oxford Nanopore). The SV callset here is conservative; the true number of structural variants is likely higher.
:::

<Badge type="tip" text="Summary" />

## Take-home messages {#takeaways}

### 1. WGS is the gold standard for variant discovery

Whole-genome sequencing captures SNPs, indels, structural variants, and CNVs in a single assay. No pre-selection bias. No missing positions. If a variant exists in the genome, WGS can find it. SNP arrays, by contrast, only interrogate a fixed set of known positions.

### 2. Structural variants are clinically significant but underexplored

SVs account for an estimated 20% of rare disease diagnoses, yet they are routinely overlooked in standard analysis pipelines. Deletions can remove entire genes. Duplications can double gene dosage. Inversions can disrupt regulatory elements. This genome alone carries 8,925 SVs, most of which have never been individually characterised.

### 3. QC metrics are your first line of defence

Before interpreting a single variant, check Ti/Tv, Het/Hom, and total variant counts. These three numbers catch contamination, pipeline errors, and sample mix-ups faster than any downstream analysis. If the QC is wrong, everything built on top of it is unreliable.

### 4. The same genome tells different stories at different resolution

A 23andMe chip sees 600,000 SNPs and reports carrier status for a handful of conditions. A 30x WGS of the same person reveals 3.7 million SNPs, 912,000 indels, and thousands of structural variants. The biology did not change. The resolution did. Clinical interpretation depends entirely on what you measure.

### 5. Open data accelerates science

This genome was published under CC0 in 2013 (23andMe) and again in 2026 (30x WGS). Both datasets are freely available for anyone to download, analyse, and build upon. Open data enables reproducible science, independent validation, and educational use at no cost. This entire workshop exists because one person chose to share their genome.

### 6. Agent-driven analysis makes WGS accessible

WGS data is large and complex. Analysing it traditionally requires bioinformatics expertise, command-line tools, and significant compute. Agent-driven skills reduce this barrier. The AI routes to the right tool, the tool runs the grounded analysis, and the user reviews structured output. WGS interpretation is no longer limited to specialist bioinformaticians.

::: danger Medical disclaimer
ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. The findings discussed in this workshop are for educational purposes only. Consult a healthcare professional before making any medical decisions based on genetic data.
:::

<Badge type="tip" text="Get involved" />

## Continue exploring

ClawBio has 39 skills covering pharmacogenomics, ancestry analysis, equity scoring, single-cell RNA-seq, GWAS, proteomics, metagenomics, and more.

[Open the Colab Notebook](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/workshop-30x-wgs.ipynb){.md-button .md-button--primary}
[Browse Skills](/docs/skills/){.md-button}
[Join the Slack](https://clawbio.ai/join/slack/){.md-button}

**Previous:** [GWAS Workshop](/tutorials/gwas-workshop) | **Back to:** [All Tutorials](/tutorials/)

**Full workshop sequence:** [Run Your First Skill](/tutorials/run-your-first-skill) [Build a Skill](/tutorials/build-a-skill) [Variant Interpretation](/tutorials/variant-interpretation-workshop) [GWAS](/tutorials/gwas-workshop) 30x WGS
