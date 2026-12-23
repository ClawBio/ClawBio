---
title: 'Variant Interpretation | ClawBio'
description: 'Slides for the ClawBio agentic variant interpretation workshop.'
layout: page
head: []
---

<script setup lang="ts">
import Slide from '../../.vitepress/theme/components/deck/Slide.vue'
import SlideDeck from '../../.vitepress/theme/components/deck/SlideDeck.vue'
</script>

<SlideDeck :total="20">

<Slide :n="0" kind="title" subtitle="From a raw genome file to clinical findings">Variant <em>Interpretation</em></Slide>

<Slide :n="1">

## Where we are

You have heard about ClawBio, how skills work, and the databases behind variant annotation. Now you will **run the full pipeline yourself** on a real genome.

The genome belongs to **Dr Manuel Corpas**, published under CC0 public domain in 2013. Everything you find is real.

<div class="callout">

**This session:** ~10 min slides, then ~20 min hands-on in Google Colab. By the end you will have annotated 21 clinical variants, identified five actionable findings, and generated a pharmacogenomics report.

</div>

</Slide>

<Slide :n="2">

## Learning objectives

1.  Load and explore a **consumer genotyping file** (~600,000 SNPs)
2.  Select **clinically relevant variants** from a genome-wide dataset
3.  Annotate variants using **Ensembl VEP, ClinVar, and gnomAD** in one command
4.  Generate a **pharmacogenomics report** using CPIC guidelines
5.  Classify variants into **priority tiers** and explain clinical significance
6.  Run all analyses in **Google Colab** with zero infrastructure

</Slide>

<Slide :n="3" kind="part" :part="1">The <em>data</em></Slide>

<Slide :n="4">

## What a genotyping file looks like

Consumer tests (23andMe, AncestryDNA) produce a text file with four columns:

| rsID        | Chromosome | Position  | Genotype |
| ----------- | ---------- | --------- | -------- |
| rs6025      | 1          | 169519049 | CT       |
| rs1800562   | 6          | 26093141  | GA       |
| rs113993960 | 7          | 117559590 | DI       |
| rs9923231   | 16         | 31107689  | TT       |

<div class="stats u-mt-1rem">

<div class="stat"><span class="num">~600K</span><span class="label">SNPs per file</span></div>

<div class="stat"><span class="num">21</span><span class="label">we will annotate</span></div>

<div class="stat"><span class="num">5</span><span class="label">actionable findings</span></div>

<div class="stat"><span class="num">0</span><span class="label">API keys needed</span></div>

</div>

</Slide>

<Slide :n="5">

## The 21 variants we will annotate

From 600,000 positions, ClawBio selects variants in genes with established clinical evidence:

<div class="card-grid three u-mt-1rem">

<div class="card">

### Drug metabolism

CYP2C19, CYP2D6, CYP2C9, VKORC1, TPMT, DPYD, MTHFR

</div>

<div class="card">

### Disease risk

Factor V (clotting), CFTR (cystic fibrosis), HFE (iron), APOE (Alzheimer's)

</div>

<div class="card">

### Cancer predisposition

BRCA1, TP53

</div>

</div>

Each variant is converted to VCF format and sent to the **Ensembl VEP REST API** (free, public, no key required). {.u-mt-1rem}

</Slide>

<Slide :n="6" kind="part" :part="2">What the pipeline <em>returns</em></Slide>

<Slide :n="7">

## Priority tiers

ClawBio assigns every annotated variant to a tier based on clinical evidence and frequency:

| Tier                                                | Definition                                                              | Example                             |
| --------------------------------------------------- | ----------------------------------------------------------------------- | ----------------------------------- |
| <span class="badge badge-t1">Tier 1</span>          | Pathogenic/likely pathogenic, rare (\<0.1%), highest clinical relevance | CFTR deltaF508 (CF carrier)         |
| <span class="badge badge-t2">Tier 2</span>          | Drug response or established risk factor, actionable under CPIC         | VKORC1 warfarin sensitivity         |
| <span class="badge badge-t3">Tier 3</span>          | VUS: insufficient evidence for classification                           | Rare missense without ClinVar entry |
| <span class="badge u-bg-tint-c-muted">Tier 4</span> | Benign/likely benign, common (\>1%)                                     | MTHFR A1298C                        |

</Slide>

<Slide :n="8">

## Reading the output table

The annotation report includes one row per variant with these columns:

| Column                 | What it tells you                                         |
| ---------------------- | --------------------------------------------------------- |
| `gene`                 | Gene harbouring the variant                               |
| `consequence`          | Protein impact: missense, synonymous, frameshift          |
| `impact`               | HIGH (protein disruption), MODERATE, LOW, MODIFIER        |
| `clinvar_significance` | Pathogenic, Likely pathogenic, VUS, Benign, Drug response |
| `gnomad_af`            | Global allele frequency. Below 0.001 (0.1%) = rare        |
| `priority_tier`        | ClawBio tier 1-4 (see previous slide)                     |

</Slide>

<Slide :n="9" kind="part" :part="3">Six key <em>findings</em></Slide>

<Slide :n="10">

## Factor V Leiden <span class="badge badge-t1">Tier 1</span>

**rs6025** in gene **F5**. Heterozygous carrier.

<div class="card-grid u-mt-1rem">

<div class="card">

### What it does

Makes blood clotting factor V resistant to inactivation. Blood clots more easily than it should.

</div>

<div class="card">

### Risk

3-8x increased risk of deep vein thrombosis (DVT). ~5% of Europeans carry this variant.

</div>

</div>

<div class="callout danger u-mt-1rem">

**Clinical actions:** Contraceptive counselling (oestrogen increases clot risk further). Perioperative planning. Long-haul flight precautions. Family testing.

</div>

</Slide>

<Slide :n="11">

## Warfarin sensitivity <span class="badge badge-t2">Tier 2</span>

Two genes, one dangerous interaction:

<div class="compare">

<div class="compare-col old u-bg-tint-bordercolor-tint">

### VKORC1 (rs9923231) {.blue}

**TT homozygous.** Warfarin's target. TT genotype = high sensitivity. The drug works too well.

</div>

<div class="compare-col new u-bg-tint-bordercolor-tint">

### CYP2C9\*2 (rs1799853) {.blue}

**Heterozygous carrier.** Slows warfarin metabolism. The drug stays in the body longer.

</div>

</div>

<div class="callout danger u-mt-1rem">

**Combined effect:** CPIC recommends starting at 50-75% lower dose. Without genetic testing, a standard dose could cause a haemorrhage. This is the textbook example of pharmacogenomics saving lives.

</div>

</Slide>

<Slide :n="12">

## Carrier findings <span class="badge badge-t1">Tier 1</span>

<div class="card-grid u-mt-1rem">

<div class="card">

### CFTR deltaF508 (rs113993960)

**Heterozygous carrier.** Cystic fibrosis requires two copies. ~1 in 25 Europeans carry one mutation.

**Action:** Partner testing recommended. If both parents carry a mutation, 25% chance of affected child. {.u-mt-0p5rem}

</div>

<div class="card">

### HFE C282Y (rs1800562)

**Heterozygous carrier.** Elevated iron absorption. Homozygotes develop hereditary haemochromatosis.

**Action:** Serum ferritin monitoring. Carriers virtually never develop disease. Homozygotes: blood donation regimen. {.u-mt-0p5rem}

</div>

</div>

</Slide>

<Slide :n="13">

## Risk factors and common variants

<div class="card-grid u-mt-1rem">

<div class="card">

### APOE e3/e4 (rs429358)

**~3-fold increased** late-onset Alzheimer's risk vs e3/e3. Two copies (e4/e4) = ~12-fold.

Probabilistic risk factor, not a diagnosis. Many carriers remain unaffected. Requires genetic counselling due to psychological impact. {.u-mt-0p5rem}

</div>

<div class="card">

### MTHFR C677T (rs1801133) <span class="badge badge-t2">Tier 2</span>

Heterozygous. ~65% enzyme activity. **30-40% of Europeans carry this.**

One of the most over-interpreted variants in consumer genomics. Heterozygotes typically need no intervention. Homozygotes may benefit from methylfolate in pregnancy. {.u-mt-0p5rem}

</div>

</div>

</Slide>

<Slide :n="14" kind="part" :part="4">
Hands-on <em>Practical</em>
<template #after>

Open Google Colab now {.big}

</template>
</Slide>

<Slide :n="15">

## What you will do

| Step  | Task                                                                   | Time   |
| ----- | ---------------------------------------------------------------------- | ------ |
| **0** | Setup: install ClawBio in Colab (two cells, ~15 seconds)               | 2 min  |
| **1** | Explore the Corpasome: load 600K SNPs, inspect chromosome distribution | 5 min  |
| **2** | Select 21 clinically relevant variants and convert to VCF              | 3 min  |
| **3** | Annotate with VEP, ClinVar, gnomAD: one command, full results table    | 5 min  |
| **4** | Pharmacogenomics: CPIC drug-gene mapping and dosing recommendations    | 5 min  |
| **5** | Exercises: demo data, personal upload (optional), variant research     | 10 min |

<div class="callout">

**Requirements:** A Google account and a web browser. Nothing to install. No API keys. No payment.

</div>

</Slide>

<Slide :n="16">

## Exercises

<table>
        <thead>
          <tr>
            <th>Exercise</th>
            <th>Task</th>
            <th aria-label="Status"></th>
          </tr>
        </thead>
        <tbody>
          <tr>
            <td><strong>5a</strong></td>
            <td>
              Rerun the pipeline on 20 synthetic variants using the <code>--demo</code> flag. Compare your output to the
              expected results.
            </td>
            <td><span class="green">Required</span></td>
          </tr>
          <tr>
            <td><strong>5b</strong></td>
            <td>Upload your own 23andMe or AncestryDNA file (if you have one) and run the pipeline on your data.</td>
            <td><span class="yellow">Optional</span></td>
          </tr>
          <tr>
            <td><strong>5c</strong></td>
            <td>
              Pick one gene from the output. Research: what is its ACMG classification? How common is it? Would you
              report it?
            </td>
            <td><span class="green">Required</span></td>
          </tr>
        </tbody>
      </table>

</Slide>

<Slide :n="17">

## What SNP arrays miss

Consumer genotyping arrays test ~600,000 positions out of 3 billion in the genome.

<div class="compare">

<div class="compare-col old">

### Not detected {.red}

- Structural variants (deletions, duplications, inversions)
- Most rare variants (private to individual or family)
- Copy number changes
- Short insertions/deletions in most regions

</div>

<div class="compare-col new">

### Detected {.green}

- Common SNPs at pre-selected positions
- Well-studied pharmacogenomic variants
- Established disease-risk variants
- Ancestry-informative markers

</div>

</div>

<div class="callout warn">

**A "clear" result does not mean the genome is free of pathogenic variants.** It means the array did not test the position where a pathogenic variant might exist.

</div>

</Slide>

<Slide :n="18">

## Take-home messages

1.  **21 variants, five actionable findings.** A real genome with real clinical implications, analysed in minutes.
2.  **Pharmacogenomics prevents harm today.** The warfarin double-hit in this genome would change a prescription right now.
3.  **Carrier status matters for family planning.** CFTR and HFE findings are not about the individual alone.
4.  **"We don't know yet" is honest.** Over half of all variants are VUS. Resist the pressure to over-interpret.
5.  **SNP arrays have blind spots.** A negative result is not a clean bill of health. 30x WGS sees far more.

</Slide>

<Slide :n="19">

## Resources

| Resource            | Link                                                                                                                                                                                     |
| ------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| ClawBio GitHub      | [github.com/ClawBio/ClawBio](https://github.com/ClawBio/ClawBio){.u-c-accent2}                                                                                                           |
| Tutorial page       | [docs.clawbio.ai/tutorials/variant-interpretation-workshop](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-variant-interpretation.ipynb){.u-c-accent2} |
| Ensembl VEP         | [ensembl.org/vep](https://ensembl.org/vep){.u-c-accent2}                                                                                                                                 |
| ClinVar             | [ncbi.nlm.nih.gov/clinvar](https://www.ncbi.nlm.nih.gov/clinvar/){.u-c-accent2}                                                                                                          |
| gnomAD              | [gnomad.broadinstitute.org](https://gnomad.broadinstitute.org){.u-c-accent2}                                                                                                             |
| CPIC guidelines     | [cpicpgx.org](https://cpicpgx.org){.u-c-accent2}                                                                                                                                         |
| Corpasome (Zenodo)  | [doi:10.5281/zenodo.19297389](https://doi.org/10.5281/zenodo.19297389){.u-c-accent2}                                                                                                     |
| GWAS session (next) | [docs.clawbio.ai/tutorials/gwas-workshop](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-gwas-workshop.ipynb){.u-c-accent2}                            |

</Slide>

</SlideDeck>
