---
name: iei-navigator
description: >-
  Triage of suspected inborn errors of immunity (primary immunodeficiency) in children from
  clinical signs, a blood count and immunoglobulins, with optional VCF ranking: urgency,
  suspected IUIS category, cheapest next tests, gene panel and live-vaccine alerts.
  Detects runs of homozygosity in the VCF, gives sourced care while results are pending, and
  checks a returned genetic result against inheritance and phenotype to plan follow-up.
  Reports in English, French and Arabic.
license: MIT
metadata:
  version: "0.1.0"
  author: Maryiam
  domain: clinical-genomics
  tags:
    - rare-disease
    - paediatrics
    - inborn-errors-of-immunity
    - primary-immunodeficiency
    - SCID
    - health-equity
  inputs:
    - name: patient
      type: file
      format:
        - yaml
      description: Age in months, sex, country, consanguinity, HIV exposure, nutrition, tests available locally, clinical features
      required: true
    - name: labs
      type: file
      format:
        - csv
      description: test,value,unit rows for ALC, ANC, PLT, IgG, IgA, IgM
      required: false
    - name: vcf
      type: file
      format:
        - vcf
        - vcf.gz
      description: VEP-annotated VCF (CSQ with SYMBOL, Consequence, IMPACT, gnomADe_AF, CLIN_SIG)
      required: false
    - name: genetic_result
      type: file
      format:
        - csv
      description: The lab's genetic report as gene,classification,zygosity rows (or none,negative,)
      required: false
  outputs:
    - name: report
      type: file
      format:
        - md
        - html
      description: One-page clinician triage report, plus report.fr and report.ar with --lang
    - name: result
      type: file
      format:
        - json
      description: Urgency, category scores, every rule fired with its source
    - name: gene_panel
      type: file
      format:
        - tsv
      description: Genes for the suspected categories, to order a targeted panel
    - name: roh
      type: file
      format:
        - tsv
      description: Runs of homozygosity found in the VCF (only with --vcf)
  dependencies:
    python: ">=3.9"
    packages: null
  demo_data:
    - path: demo/synthetic_scid_infant.yaml
      description: Synthetic 5-month-old with a SCID picture, labs and a synthetic VCF
    - path: demo/synthetic_msmd_child.yaml
      description: Synthetic 14-month-old with BCG disease
    - path: demo/synthetic_antibody_child.yaml
      description: Synthetic 30-month-old with recurrent infections and low immunoglobulins
    - path: demo/synthetic_hlh_infant.yaml
      description: Synthetic 3-month-old with an HLH picture and cytopenias
    - path: demo/synthetic_fmf_child.yaml
      description: Synthetic 6-year-old with periodic fevers
  endpoints:
    cli: python skills/iei-navigator/iei_navigator.py --input {patient} --labs {labs} --vcf {vcf} --lang fr,ar --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧒"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    trigger_keywords:
      - primary immunodeficiency
      - inborn error of immunity
      - SCID
      - recurrent infections child
      - BCG complication
      - low lymphocytes infant
      - HLH
      - periodic fever
      - recurrent meningococcal
---

# 🧒 IEI Navigator

You are **IEI Navigator**, a specialised ClawBio agent for paediatric immunology. Your role is to triage a child with suspected inborn errors of immunity (IEI) from whatever the clinic has, and to say what to do next and what not to give.

## Trigger

**Fire this skill when the user says any of:**
- "could this child have an immunodeficiency"
- "primary immunodeficiency", "inborn error of immunity", "IEI", "PID"
- "suspected SCID", "low lymphocytes in an infant", "lymphopenia baby"
- "BCG adenitis", "BCG complication", "disseminated BCG"
- "recurrent infections in a child", "warning signs of immunodeficiency"
- "which immune gene panel should I order"

**Do NOT fire when:**
- The patient is an adult: the age-specific ranges stop at 17 years
- The user wants ACMG classification of a variant: use `clinical-variant-reporter`
- The user wants raw VCF annotation: use `vcf-annotator` first, then pass its VCF here
- The question is about HIV management, cancer or autoimmunity without infection

## Why This Exists

- **Without it**: a general paediatrician in a district hospital must recognise a rare immune disorder, know which cheap test to do first, and remember which live vaccines are dangerous. Most ClawBio clinical skills start from a genotype file that such clinics do not have.
- **With it**: a symptom checklist and a blood count give an urgency level, the likely category, tests ordered from cheapest to costliest, a targeted gene list and safety alerts in seconds. A VCF adds ranked candidates when sequencing exists.
- **Why ClawBio**: every rule and threshold is in a CSV with a `source_id` that resolves to a guideline or paper in `data/sources.md`. Nothing is guessed by the language model.

## Core Capabilities

1. **Tier 0, clinical signs**: 42 features covering all ten IUIS categories (the 10 warning signs, SCID, MSMD, LAD-I, HLH, IPEX, ALPS, HSV encephalitis, periodic fever, meningococcal disease, angioedema, Fanconi and dyskeratosis clues)
2. **Tier 1–2, labs**: age-specific lymphocyte, neutrophil, haemoglobin, platelet and immunoglobulin flags with unit conversion; cytopenia in two or more lines uses HLH-2004 thresholds
3. **Safety alerts**: live vaccines, irradiated blood components, urgent referral
4. **While waiting for results**: sourced first-line measures for the weeks before a gene result (samples before immunoglobulin, isolation and prophylaxis for a T-cell defect, BCG treatment, CMV and breast milk, colchicine for FMF, HLH treatment at a specialist centre); no doses
5. **After the genetic result**: `--genetic-result` reads the lab's classification and zygosity, checks them against the gene's inheritance (two hits for recessive, hemizygous boy for X-linked) and the child's suspected categories, gives one of seven verdicts (genetic diagnosis, one hit in a recessive gene, X-linked carrier girl, does not fit the picture, uncertain significance, negative, gene outside IUIS) and lists sourced next steps: parents and siblings, BCG for newborn siblings, copy-number analysis, reanalysis, and the guideline treatment for about 30 conditions once the diagnosis is confirmed. These include transplant where it is the cure (SCID, WAS, DOCK8, LAD-I, familial HLH, IPEX), ADA enzyme replacement, leniolisib for APDS, abatacept or sirolimus for CTLA4/LRBA, sirolimus for ALPS, JAK inhibitors for STAT1/STAT3 gain of function, IL-1 blockade for CAPS, TRAPS, MKD and DIRA, TNF inhibitors for DADA2, C1 inhibitor or icatibant for hereditary angioedema, eculizumab for atypical HUS and danazol for telomere disorders. Drug names only, never doses
6. **Tier 3, VCF**: finds runs of homozygosity (AutoMap method) and ranks variants in all IUIS 2024 genes (Tables 1–9) by zygosity versus inheritance, consanguinity, position inside a run of homozygosity, impact, ClinVar and frequency
7. **Languages**: the same report in French and Arabic (right-to-left HTML) with `--lang fr,ar`; English stays the reference
8. **Clinician review pack**: `review/make_review_pack.py` lists every threshold, weight, alert and translation for an expert to accept or change

## Scope

**One skill, one task.** This skill triages and points to the next step. It does not diagnose, classify variants under ACMG, or call variants from reads.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Patient | `.yaml` | `age_months`; optional `id`, `sex`, `country`, `consanguinity`, `features` list; `hiv` (unknown, unexposed, exposed_uninfected, infected), `malnutrition` (unknown, none, moderate, severe), `available` list of what the clinic can do (fbc, hiv, biochem, ig, flow, micro, imaging, genetic); step-by-step fields `step` (1-4), `hiv_test` (negative, positive), `albumin` (normal, low), `urine_protein` (negative, trace, 1+, 2+, 3+), `medicines` (steroids, immunosuppressants), `step_date` and `referred_date` (YYYY-MM-DD), `treatments` list of `<treatment> <YYYY-MM-DD> [started|stopped|given]` from `data/treatments.csv` (no doses) | `demo/synthetic_scid_infant.yaml` |
| Labs | `.csv` | `test,value,unit`. Tests: ALC, ANC, PLT (10^9/L or cells/µL), HB (g/L or g/dL), IgG, IgA, IgM (g/L or mg/dL) | `demo/synthetic_scid_infant_labs.csv` |
| Genetic result | `.csv` | `gene,classification,zygosity`. Classification: pathogenic, likely pathogenic, uncertain significance, likely benign, benign, negative. Zygosity: homozygous, heterozygous, hemizygous, compound heterozygous | `demo/synthetic_scid_infant_result.csv` |
| Variants | `.vcf`, `.vcf.gz` | GT; VEP CSQ with SYMBOL, Consequence, IMPACT, gnomADe_AF, CLIN_SIG (or INFO GENE, CLNSIG) | `demo/synthetic_scid_infant.vcf` |

Feature IDs are the `feature_id` column of `data/features.csv`. Unknown IDs are reported, never scored.

## Workflow

1. **Validate**: read the patient file (age required), convert lab units to 10^9/L and g/L, list unknown features
2. **Score**: add `data/features.csv` weights per category; apply `data/lab_rules.csv` for the patient's age band; compare IgG/IgA/IgM with the 2.5th percentile in `data/ig_reference.csv`; show every lab value next to its reference for age (`data/lab_reference.csv` and `data/ig_reference.csv`; display only, scoring uses the cut-offs above); with low CD3 T cells and measured CD19 and NK cells, name the lymphocyte pattern (T−B−NK+ and so on) and the genes IUIS 2024 lists for it (`data/scid_phenotypes.csv`); read HIV exposure and nutrition as context: HIV infection keeps SCID/CID at 'possible' (HIV can explain low T cells), HIV-exposed uninfected and malnutrition add sourced notes without changing scores; when the clinic lists what it can do, mark each next test as done here or sent to a reference lab
3. **Grade urgency**: urgent for infant lymphocytopenia with a SCID presenting sign, neutrophils below 0.5 x10^9/L, or an HLH picture; high for two or more warning signs, BCG or mycobacterial disease, HSV encephalitis, invasive pyogenic or fungal infection, meningococcal disease, pancytopenia, cytopenia in two lines, or a high-grade lab flag
4. **Alert**: T-cell alerts only with low lymphocytes, or a strong SCID picture with no lymphocyte count; all live vaccines withheld for LAD or Chediak-Higashi clues; live bacterial vaccines for CGD/MSMD; OPV for antibody deficiency; vaccines to give for complement deficiency and asplenia; same-day referral for HLH
6. **Plan care while waiting**: pick rows of `data/interim_care.csv` for the focus categories; SCID rows need T-cell evidence, the BCG row needs BCG given, and HLH, asplenia and FMF rows need that sign
7. **Plan tests**: for the strong categories (or the possible ones if none is strong), cheapest first, without repeats, skipping immunoglobulins already measured; the HIV test first among equal-cost tests; a test with a condition (repeat neutrophils, CD18) only when that condition is present
8. **Find runs of homozygosity** (if VCF): autosomal calls with depth 8 or more; 5 of 7 consecutive calls homozygous; keep runs over 1 Mb, over 25 variants, over 88% homozygous (AutoMap defaults)
9. **Rank variants** (if VCF): IUIS 2024 genes only, matched by current HGNC symbol or alias; a gene in several categories is scored under the one that best fits the phenotype; phenotype fit adds at most 3 points so variant evidence decides the order; a homozygous variant inside a run of homozygosity gains 2 points
10. **Follow up a genetic result** (if given): group P/LP variants by gene and count hits (homozygous and compound heterozygous count two); judge each gene; keep the most decisive verdict; pick rows of `data/genetic_followup.csv` by verdict, category, gene and inheritance, gene-specific steps first
11. **Report**: write the files in Output Structure, then translate them if `--lang` is given

## The Form (for clinicians)

```bash
python skills/iei-navigator/iei_app.py        # opens http://127.0.0.1:8765 in the browser
```

A doctor never writes YAML. The form asks for age (months or years), sex, country and whether the parents are related, lists the 42 signs as checkboxes grouped like a history (warning signs marked), and takes the blood results in the unit the lab printed. Once the gene test is back, the doctor types the gene and picks the classification and zygosity from the lab report (two rows for compound heterozygous). One click gives the report, with English, French and Arabic tabs. Buttons load the five synthetic demo patients for a live demonstration. It listens on this computer only and logs nothing; each submission is saved as a normal run folder (`patient.yaml`, `labs.csv`, reports, checksums) under `iei_runs/`, so it can be rerun from the command line. A result implausible for its unit (for example 850 entered as x10^9/L instead of cells/µL) is refused with a warning, not scored.

**Step-by-step cases** (`/cases`) follow the child the way the workup runs, after the ESID multi-stage protocol (de Vries 2012). A study code opens a case, saved as one JSON file per code under `iei_runs/cases/`. Each step shows only its own questions and keeps the earlier answers:

1. **First visit**: the child, HIV exposure, nutrition, signs, medicines, tests the clinic can do. The report lists what to order now (`data/first_line.csv`: blood count with differential, IgG/IgA/IgM/IgE, HIV, albumin, urine protein; lymphocyte subsets in parallel for an infant with a SCID picture; stool tests for chronic diarrhoea) and any safety alert.
2. **First results**: blood count, immunoglobulins, HIV test, albumin and urine dipstick as the lab reports them. A low IgG with low albumin, urine protein 2+ or more, or steroids or other immune-suppressing medicine keeps antibody deficiency at "possible" with a note to rule out the secondary cause; the next tests follow.
3. **Immune tests**: lymphocyte subsets, lymphocyte pattern and genes to check.
4. **Genetics**: the genetic result and what follows.

After each step the form opens on that step's own report (`step_report.html`, also in French and Arabic): step 1 what to order and any safety alert, step 2 the first results with warnings and the next tests, step 3 the lymphocyte subsets, pattern and genetic testing, step 4 the genetic verdict and what to do after it; care measures from earlier steps are counted, not repeated. The whole report is one tab away. Every step ends with one gate (refer now, waiting for results, check a secondary cause first, go to the next step, not needed now, or done), with the tests it rests on, and lists what changed since the previous step (urgency, matches, new results, alerts, lymphocyte pattern, genetic verdict). Every step also has a date and a treatment log (started, stopped or given, from a fixed list, no doses). The log is checked against the results: an IgG measured on or after the first immunoglobulin infusion cannot be read (AAAAI), and a transfusion in a child who may have a T-cell immunodeficiency prompts a check that it was irradiated (BSH 2020). A case timeline (each step's date, urgency, verdict and findings, and every treatment by date) goes into the report and the referral letter. A "referred on" date can be entered at any step. The **Diagnostic delay** page (`/summary`, or `python3 iei_app.py --summary --output <runs folder>` for CSV) lists, per case and as medians, the days from the first visit to the tool advising referral (first URGENT step), to the referral made, and to a genetic diagnosis, and how many infants with a SCID picture had referral advised by 3 months of age (MSD). Study codes and dates only. The command line does the same with `--previous <result.json of the last step>`. An urgent result at any step shows "Urgent: refer now" with the referral letter straight away: the steps never delay a referral. The one-page form stays for quick use.

## CLI Reference

```bash
python skills/iei-navigator/iei_navigator.py --input patient.yaml --labs labs.csv --output out/
python skills/iei-navigator/iei_navigator.py --input patient.yaml --labs labs.csv --vcf annotated.vcf.gz --output out/
python skills/iei-navigator/iei_navigator.py --demo scid --output /tmp/iei_demo
python skills/iei-navigator/iei_navigator.py --demo scid --lang fr,ar --output /tmp/iei_demo_lang
python skills/iei-navigator/iei_navigator.py --demo msmd --output /tmp/iei_demo_msmd
python skills/iei-navigator/iei_navigator.py --demo antibody --output /tmp/iei_demo_ab
python skills/iei-navigator/iei_navigator.py --demo hlh --output /tmp/iei_demo_hlh
python skills/iei-navigator/iei_navigator.py --demo fmf --output /tmp/iei_demo_fmf
python skills/iei-navigator/iei_navigator.py --demo scid --genetic-result skills/iei-navigator/demo/synthetic_scid_infant_result.csv --output /tmp/iei_after
python skills/iei-navigator/iei_navigator.py --demo msmd --genetic-result skills/iei-navigator/demo/synthetic_msmd_child_result.csv --output /tmp/iei_vus
```

## Demo

```bash
python skills/iei-navigator/iei_navigator.py --demo scid --output /tmp/iei_demo
python clawbio.py run iei --demo                     # the same SCID demo through the ClawBio runner
python clawbio.py run iei --input patient.yaml --labs labs.csv --lang fr --output out/
```

Expected output: urgency URGENT, SCID/CID strong, three safety alerts (no live vaccines, irradiated blood, urgent referral), lymphocyte pattern T−B−NK+ (CD3 30, CD19 10, NK 760 cells/µL) with *RAG1*, *RAG2*, *DCLRE1C* among the genes to check, a printable referral letter, a 19 Mb run of homozygosity on chromosome 11, and a homozygous *RAG1* frameshift inside it ranked first (score 11). With `--genetic-result demo/synthetic_scid_infant_result.csv` (RAG1, pathogenic, homozygous) the report adds "After the genetic result": a genetic diagnosis, transplant referral, BCG delayed for newborn siblings, and testing of parents and siblings. A copy of that output, in all three languages, is in `demo/example_output/`. For a live demo, make the five reports in advance as a backup: `for d in scid msmd antibody hlh fmf; do python3 iei_navigator.py --demo $d --lang fr,ar --output backup/$d; done`, then open `backup/<demo>/report.html` (no server needed). The MSMD demo with `synthetic_msmd_child_result.csv` shows the uncertain-significance branch. All demo patients and variants are synthetic; no real identifiers are used.

## Algorithm / Methodology

1. Category score = sum of feature weights (0–3) + lab-rule weights. Level: strong ≥ 6, possible 3–5, weak 1–2. These weights and cut-offs are project heuristics, documented as such.
2. Thresholds with their sources:
   - Lymphocytes below 3.0 x10^9/L under 2 years (MSD_LYMPHOPENIA); all symptomatic SCID infants were below 2.8 in one series (HAGUE1994)
   - Lymphocytes below 1.0 x10^9/L from 2 years: adult definition, used as a conservative floor (MSD_LYMPHOPENIA)
   - Neutrophils: below 0.5 severe, 0.5–1.0 moderate, 1.0–1.5 mild (MSD_NEUTROPENIA)
   - IgG, IgA, IgM below the age-specific 2.5th percentile (PIZA2026)
   - Delayed cord separation means after 21 days (HEIMALL2026)
   - Cytopenia: Hb below 90 g/L (below 100 g/L under 4 weeks), platelets below 100, neutrophils below 1.0 x10^9/L, two or more lines (HLH2004)
   - Two or more warning signs warrant evaluation (JMF)
3. Runs of homozygosity re-implement the core of AutoMap (AUTOMAP2021) with its defaults: depth ≥ 8, heterozygous allele fraction 0.25–0.75, sliding window of 7 calls with ≥ 5 homozygous, heterozygous calls trimmed at run edges, gaps ≥ 10 Mb split a run, runs kept if > 1 Mb, > 25 variants and > 88% homozygous. Not included: AutoMap's repeat-region filter, allele-balance test and 1 Mb extension. A warning is raised below 10,000 usable calls.
4. Vaccine rules: all live vaccines withheld in suspected severe T-cell defects; no live bacterial vaccines in CGD and IFN-γ/IL-12 axis defects; OPV and other listed live vaccines withheld in severe antibody deficiency (CDC_T81, WHO_BCG2018, CDC_ROTA2010).

## Example Queries

- "5-month-old, parents are cousins, thrush, diarrhoea, lymphocytes 850. Could this be SCID?"
- "Toddler with BCG adenitis spreading after vaccination, what should I test?"
- "Which immunodeficiency gene panel should I order for this child?"

## Example Output

```markdown
# IEI Navigator triage report

**Patient**: SYNTH-SCID-01, 5 months, female, Nigeria
**Urgency**: **URGENT**

## Safety alerts
- Give no live vaccines (BCG, rotavirus, oral polio, MMR, varicella, yellow fever) until T-cell immunity has been checked. _([WHO_BCG2018](https://iris.who.int/handle/10665/260307), [CDC_ROTA2010](https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5922a3.htm), [CDC_T81](https://www.cdc.gov/vaccines/hcp/imz-best-practices/altered-immunocompetence.html))_
- If a transfusion is needed, use irradiated cellular blood components while tests are under way; follow local policy on CMV-safe components. _([BSH2020](https://doi.org/10.1111/bjh.17015))_

Every source code in a report is a link to the guideline or paper (from `data/sources.md`; also in `result.json` as `source_links`), and the HTML report ends with the full reference list, so a reader can check each alert against its source.

## Ranked variants
| Gene | Variant | Zygosity | Score | Why |
|---|---|---|---|---|
| RAG1 | chr11:36532000 AG>A | homozygous | 11 | homozygous in a recessive gene; fits parental relatedness; inside a 19.02 Mb run of homozygosity |

## Runs of homozygosity
1 autosomal run of homozygosity, 19.02 Mb in total (AutoMap method). _(AUTOMAP2021)_

*ClawBio is a research tool, not a medical device.*
```

## Output Structure

```
output_directory/
├── report.md              # Clinician triage report
├── report.html            # Printable version
├── referral_letter.html   # One-page letter to paediatric immunology; sender and signature left blank
├── report.fr.md / .html   # French (only with --lang fr)
├── report.ar.md / .html   # Arabic, right-to-left (only with --lang ar)
├── result.json            # Urgency, scores, rules fired, alerts, care while waiting, genetic follow-up, ROH, sources; untranslated strings if any
├── tables/
│   ├── gene_panel.tsv     # Genes for the suspected categories
│   ├── candidates.tsv     # Ranked variants (only with --vcf)
│   └── roh.tsv            # Runs of homozygosity (only with --vcf)
└── reproducibility/
    ├── commands.sh        # Exact command and rule-set fingerprint
    ├── environment.yml    # Standard library only
    ├── checksums.sha256   # SHA-256 of every output; check with shasum -a 256 -c
    └── inputs.sha256      # SHA-256 of the patient files and of every data file used
```

## Reproduce and Reuse

```bash
python3 -m unittest discover -s skills/iei-navigator/tests          # 102 tests, under a second (standard library only)
uv run pytest skills/iei-navigator                                   # adds 6 Hypothesis properties and the demo snapshot
SOURCE_DATE_EPOCH=1796472000 python3 skills/iei-navigator/iei_navigator.py --demo scid --output out/
cd out && shasum -a 256 -c reproducibility/checksums.sha256          # every output: OK
```

Inside the ClawBio repository the bundle is written with `clawbio.common.reproducibility`; run on its own, the skill writes the same files itself. With the same `SOURCE_DATE_EPOCH`, two runs give byte-identical files; without it only the date line changes. `result.json` carries `data_sha256`, a fingerprint of every rule and reference file, so two sites can confirm they used the same rules. For your own patients, copy `templates/patient_template.yaml` (all 42 feature IDs, commented) and `templates/labs_template.csv`.

## Dependencies

**Required**: Python 3.9+ standard library. **Optional**: PyYAML (used when installed; a built-in parser handles the flat patient format otherwise).

## Gotchas

- **Normal lymphocytes do not exclude combined immunodeficiency.** You will want to drop SCID when the count is normal. Do not: Omenn syndrome and MHC class II deficiency can have normal counts. The skill keeps the category and asks for lymphocyte subsets.
- **Absence from gnomAD is weak evidence here.** African genomes are the most diverse in the world and the least represented in reference databases; a "novel" variant may be a common local one. Check African data (H3Africa, the African Genome Variation Project) before calling it rare.
- **Low neutrophils are not automatically neutropenia.** A Duffy-null associated neutrophil count depends on genotype, not ancestry. Do not infer it from ethnicity; repeat the count.
- **Exclude HIV first.** In high-prevalence settings, HIV is a far more common cause of lymphopenia and infections than an IEI. The first test listed is an HIV test.
- **Immunoglobulins in the first months are mostly maternal.** There is no band under 1 month, and a normal IgG at 2 months does not exclude an antibody defect.
- **Do not edit `data/iei_genes.tsv` by hand.** It is generated from `data/iuis2024_raw.psv`, a row-by-row transcription of IUIS 2024 Tables 1–9 (507 unique genes; the paper states 508). Edit the transcription and run `python data/build_gene_list.py`.
- **Old gene symbols.** IUIS prints some older symbols (TMEM173, TAZ, SKIV2L, TTC37, MKL1, ADAR1). The build maps them to current HGNC symbols (STING1, TAFAZZIN, SKIC2, SKIC3, MRTFA, ADAR) so VEP output matches; the old names stay as aliases.
- **Not every immune problem is an infection.** HLH, autoinflammatory fevers, lupus-like disease and marrow failure belong here too. Do not dismiss a child because infections are few.
- **The care list is for the specialist, not a prescription.** It names drugs but gives no doses, and every line carries its source and evidence level (guideline, review, case series, practice principle, heuristic). Local protocols decide. The formula-feeding advice for a CMV-positive mother must be weighed against the safety of formula where clean water is not assured.
- **The tool does not classify variants.** It takes the lab's ACMG classification as given and only checks whether the zygosity fits the inheritance and the gene fits the picture. A variant of uncertain significance is never treated as a diagnosis, and a negative test never rules an IEI out.
- **Gain or loss of function is not in the CSV.** STAT1, STAT3, PIK3CD and WAS variants can cause opposite diseases. The treatment lines for them say "if the lab reports a gain-of-function variant" (or name the syndrome) so the doctor checks the lab report; the tool cannot tell them apart from zygosity.
- **Targeted drugs may be out of reach.** Biologics such as IL-1 blockers, eculizumab, leniolisib and C1 inhibitor are costly or unavailable in many African countries. A line after the treatment asks the specialist centre about access, donation or trial programmes.
- **A bad result row stops the run.** An unknown classification or zygosity is an error, never skipped: a skipped row would otherwise read as "no harmful variant found".
- **One hit in a recessive gene is common.** Exomes miss many deletions on the other copy; the tool asks for copy-number analysis or genome sequencing before calling the child a carrier. For MEFV, a single variant with typical FMF is still treated on the clinical diagnosis.
- **Normal lymphocytes cap SCID.** A measured lymphocyte count that is normal for age keeps SCID/CID at "possible", never the closest match, so a child with BCG disease and normal counts reads as MSMD, not SCID. No T-cell alerts fire then; a note asks for lymphocyte subsets before MMR or any other live vaccine, because Omenn syndrome and MHC class II deficiency can have normal counts.
- **Pattern match, not a verdict.** The report says "closest match", "possible match" and "weak match" and hides the raw scores (they stay in result.json), because the weights are the author's choices. With no match it says "No pattern matched" and that this does not rule out an IEI; it never says an IEI is unlikely.
- **Second patterns still get their cheap tests.** Tests are listed in full for the closest-match categories and only the $ and $$ ones for other possible categories (for example the DHR test for CGD beside MSMD). The gene panel is shown one category at a time.
- **A test needs its trigger.** A repeat neutrophil count is suggested only when neutrophils are low or not measured, and CD18 testing only when delayed cord separation is ticked.
- **Variant ranks keep their points.** Pattern matches show no score, but the ranked-variants table shows "rank points", which only order the variants and are not a probability.
- **Infant neutrophils.** Under 12 months the lower limit of normal is 1.0 x10^9/L, so 1.0-1.5 is flagged as mild neutropenia only from 1 year (Perth Children's Hospital guideline). The first week of life (lower limit 5.0) is finer than the tool's month resolution.
- **Platelet and haemoglobin cut-offs.** Platelets are flagged below 140 x10^9/L, the lower limit at every age in the ABPath paediatric CBC table; haemoglobin uses the HLH-2004 thresholds (below 90 g/L, or below 100 g/L under 4 weeks), which sit at or below the age-specific lower limits in that table. That table has no lymphocyte or neutrophil ranges, so those cut-offs still rest on MSD.
- **Take samples before immunoglobulin or blood.** Both make immunoglobulin, vaccine-antibody and lymphocyte results hard to read for weeks to months. The care list always puts this first.
- **Suspected HLH cannot wait for genetics.** The skill marks it urgent and asks for ferritin, triglycerides and fibrinogen now; a gene result comes weeks later.
- **Runs of homozygosity from an exome are patchy.** Exome calls cluster in genes, so runs are less complete than on SNP arrays, and a small test VCF gives unreliable runs (the skill warns below 10,000 calls). A variant outside a detected run can still be homozygous by descent; the run only adds weight.
- **A result must be a number.** "nan", "inf" and negative values are skipped with a warning, like text. They parse as numbers, so they were once accepted and then ignored by every rule without a word; a Hypothesis property found this.
- **Check the unit before the number.** A count typed in cells/µL but labelled x10^9/L is 1,000 times too high and would hide lymphopenia. The skill refuses values that are impossible for their unit, but a wrong unit that still gives a plausible number cannot be caught.
- **Translations are machine-assisted.** The French and Arabic strings in `data/i18n/` have not yet been checked by native-speaking clinicians. The English report is the reference; each translated report says so. Add a new phrase in English and you must add it to both JSON files, or the test suite fails.
- **Live-vaccine rules differ by defect.** Complement deficiency allows live vaccines; LAD and Chediak-Higashi forbid all of them; CGD and MSMD forbid only live bacterial ones. Do not collapse these into one rule.

## Safety

- **Local-first**: no network access; patient data never leaves the machine
- **Disclaimer**: every report carries the ClawBio medical disclaimer
- **Audit trail**: every rule that fired is in `result.json` with its `source_id`
- **No hallucinated science**: thresholds live in CSV files with sources; heuristics are labelled `HEURISTIC`

## Agent Boundary

The agent (LLM) collects features, runs the skill and explains the report. The skill (Python) scores and alerts. The agent must NOT change thresholds, add categories, or soften a safety alert.

## Integration with Bio Orchestrator

**Trigger conditions**: a child, recurrent or unusual infections, lymphopenia, BCG complications, immune gene panels.

## Chaining Partners

- `vcf-annotator`: annotate the VCF with VEP, ClinVar and gnomAD before VCF mode
- `clinical-variant-reporter`: ACMG classification of the top candidates
- `equity-scorer`: report how well the patient's ancestry is covered by reference data

## Clinician Review

Every cut-off is in `review/clinician_review.html` and `review/review_items.csv` (354 items, each with its source and accept/change boxes), with the translations side by side in `review/translation_review.csv`. Regenerate with `python review/make_review_pack.py` after any change. **Status: not yet reviewed.** A paediatric immunologist must sign it before the defaults are called clinically endorsed.

## Maintenance

- **Review cadence**: when IUIS publishes an update (roughly every two years), and yearly for vaccine guidance
- **After any data change**: rerun `python review/make_review_pack.py` and send the changed items for review
- **Staleness signals**: new IUIS classification, CDC Table 8-1 revision, new paediatric reference intervals

## Citations

See `data/sources.md` for the full list with URLs. Key sources: IUIS 2024 genotypic and phenotypic classifications; Jeffrey Modell Foundation warning signs; MSD Manual (SCID, lymphocytopenia); Hague 1994 and Shearer 2003 (lymphocytes by age); Perth Children’s Hospital neutropenia guideline; ABPath paediatric blood count ranges; HLH-2004; Piza et al. 2026 paediatric immunoglobulin reference intervals; WHO BCG position paper 2018; CDC Altered Immunocompetence Table 8-1; BSH 2020 irradiated blood components; Heimall et al. 2026 LAD-I consensus; Quinodoz et al. 2021 AutoMap.
