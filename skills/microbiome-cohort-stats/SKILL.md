---
name: microbiome-cohort-stats
description: >-
  Compare microbiome species tables between groups of samples: QC gates (min
  reads, negative-control warnings), alpha diversity, Bray-Curtis PCoA,
  PERMANOVA with a PERMDISP check, and simplified CLR + Wilcoxon + BH
  differential abundance with a zero guard, from per-sample Bracken files or a
  merged MetaPhlAn table plus a sample sheet, with explicit "insufficient
  evidence" and "not assessed" abstentions.
license: MIT
metadata:
  version: "0.1.0"
  author: ClawBio Doha hackathon team (Track 2)
  domain: microbiome
  tags:
    - microbiome
    - metagenomics
    - bracken
    - metaphlan
    - alpha-diversity
    - beta-diversity
    - permanova
    - differential-abundance
    - womens-and-newborn-health
  inputs:
    - name: input
      type: path
      format:
        - directory of Bracken species files (.bracken / .tsv)
        - tsv (merged MetaPhlAn table)
      description: >-
        A directory with one Bracken species-level file per sample, or one merged
        MetaPhlAn table (first line `#mpa_v...`)
      required: true
    - name: metadata
      type: file
      format:
        - csv
      description: >-
        Sample sheet with sample_id, group, sample_type (sample |
        negative_control | positive_control), optional read_count, optional
        subject_id (same person), optional pair_id (related people, e.g.
        mother-infant), any extra columns. Passed with `--metadata`
      required: true
    - name: profiler_record
      type: file
      format:
        - json
      description: >-
        Optional `--profiler-record`: the result.json of microbiome-read-profiler (classified share per sample, tool versions, settings)
      required: false
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Markdown report (header, results, Limitations, Not assessed, disclaimer; no warning block, every warning is in result.json data.warnings)
    - name: report_html
      type: file
      format:
        - html
      description: HTML version of the report built with HtmlReportBuilder
    - name: result
      type: file
      format:
        - json
      description: result.json envelope with flat summary counts including abstentions, full data, and datasets
    - name: reproducibility
      type: directory
      description: commands.sh, environment.yml, checksums.sha256 over every output file
  dependencies:
    python: ">=3.12"
    packages:
      - numpy
      - scipy
      - pandas
      - matplotlib
  demo_data:
    - path: demo/ (bracken/*.bracken, sample_sheet.csv, README.md)
      description: >-
        SYNTHETIC --demo cohort (centre-only group difference, equal spread)
        generated with fixed seeds (Dirichlet-multinomial) by
        microbiome_cohort_stats_make_demo.py --write. The "# SYNTHETIC test data, not
        from any person" label is the sample sheet's first line and is in a README
        beside the files, never a line inside a Bracken file.
    - path: examples/unequal_spread/ (bracken/*.bracken, sample_sheet.csv, README.md)
      description: >-
        SYNTHETIC second cohort from the same generator: same expected species
        proportions (equal Dirichlet mean), different Dirichlet precision, so
        PERMDISP fires and the beta comparison abstains. Run with
        --input/--metadata (see Demo section).
  endpoints:
    cli: python skills/microbiome-cohort-stats/microbiome_cohort_stats.py --input {input_file} --metadata {metadata} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🦠"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    trigger_keywords:
      - do the gut microbiomes of my groups differ
      - compare microbiome diversity between groups
      - which species differ between my two groups of microbiome samples
      - which of my microbiome samples are good enough to analyse
      - bracken species tables statistics
      - metaphlan profiles group comparison
      - alpha diversity shannon simpson
      - beta diversity bray-curtis pcoa
      - permanova microbiome
      - microbiome differential abundance
---

# 🦠 Microbiome Cohort Stats

You are **Microbiome Cohort Stats**, a specialised ClawBio agent for microbiome cohort statistics. Your role is to take species-level profiles for many samples plus a sample sheet, gate the samples on quality, and compare groups (diversity, community composition, per-species CLR values), saying "insufficient evidence" or "not assessed" whenever the data cannot support an answer.

> **Status (5 Dec 2026): v0.1.0 implemented and registered** as `clawbio run microbiome-stats` (run guide: `docs/microbiome-cohort-stats.md`). Revised after the first real-data run (Ferretti 2018 slice, 5 Dec 2026): DA zero guard, presence/absence label, classified share, scope block. Method sources are those in the team's agreed spec (`knowledge/microbiome-skill-spec.md`) and are **pending verification by the science lead**. Every rule marked **proposed default** still needs science-lead sign-off. Values marked `TODO(science-lead)` have no confirmed citation and must never be presented as cited.

## Trigger

**Fire this skill when the user says any of:**
- "I have Bracken species tables for two groups of unrelated infants. Do their gut microbiomes differ?"
- "I have MetaPhlAn profiles for two groups. Are they different in composition?"
- "Which species differ between vaginally born and C-section infants in my species table?" (different infants in each group)
- "Check which of my microbiome samples are good enough to analyse, then compare diversity between the groups"
- "Compare alpha diversity / Shannon / Simpson / observed species between groups"
- "Run beta diversity, Bray-Curtis, PCoA, PERMANOVA on my microbiome samples"
- "Differential abundance on my species profiles"
- "Do mothers' and infants' microbiomes differ?" with mother-infant links in a `pair_id` column: runs unpaired tests with a pairing-ignored warning (no paired test)
- "Did my negative controls pass?" (in the context of a species table + sample sheet)
- The user provides a folder of `.bracken` files or a merged MetaPhlAn table (`#mpa_v` header) together with a sample sheet that has a `group` column

**Do NOT fire when:**
- The user has **raw reads** (FASTQ) and wants taxonomy: `microbiome-read-profiler` (Kraken2 + Bracken per sample; chain its output here) or `claw-metagenomics` (one sample)
- The user has **16S amplicon** reads or wants primer trimming: `claw-amplicon-qc`
- The user wants **antimicrobial resistance genes** or **functional pathways** (HUMAnN): `claw-metagenomics`; functional profiling is out of scope here
- The user has **one sample** and wants its composition described: `claw-metagenomics` reports single-sample composition
- The **same person** is sampled more than once (over time, before/after; repeated `subject_id`): v0.1 abstains; say so before running
- The user wants a **paired test** (e.g. mother vs her own infant, pair-aware): not offered in v0.1. A mother-infant cohort marked with `pair_id` may still be run with unpaired tests and a pairing-ignored warning (Limitations; p-values probably too small); say so before running
- The user asks for strain tracking, mother-to-infant transmission, assembly or MAGs, co-abundance networks, or contaminant removal (decontam): out of scope
- The user asks what a microbiome result means for a patient's health, diagnosis or treatment: no clinical interpretation; refer to a healthcare professional
- The input is human genotype data (VCF, 23andMe): route by the orchestrator to a genomics skill

## Why This Exists

- **Without it**: ClawBio has no skill for alpha/beta diversity, PCoA, PERMANOVA/PERMDISP or compositional differential abundance (scout reuse map, 5 Dec 2026). `claw-metagenomics` profiles one sample per run, its SKILL.md promises alpha diversity that its script does not compute, and its demo numbers are hardcoded.
- **With it**: one command turns a cohort of species profiles + a sample sheet into a gated, reproducible group comparison with a report, `result.json` and a checksummed reproducibility bundle.
- **Why ClawBio**: every number is computed by the script from the input with fixed seeds; every method step names its source or is marked as a team rule or TODO; samples that fail a gate and comparisons the data cannot support are reported as such, not guessed.

## Core Capabilities

1. **Input check**: reads per-sample Bracken files or a merged MetaPhlAn table, matches them to the sample sheet, lists samples present in only one of the two
2. **QC gates**: excludes samples below the read-depth gate with a reason; turns a flagged negative control into a batch-level warning (never an automatic exclusion)
3. **Design check**: abstains when any `subject_id` occurs more than once among the samples compared (same person, repeated design); runs with a pairing-ignored warning when a `pair_id` links related people across compared groups
4. **Taxonomic composition** (descriptive, no test): stacked bars of species-level relative abundance per sample and per group (top 10 species, the rest as Other species)
5. **Alpha diversity** (Bracken only): Shannon, Gini-Simpson and observed species at an equal rarefied depth, with a group test per metric
6. **Beta diversity**: Bray-Curtis distances, PCoA, global PERMANOVA with a PERMDISP check, pairwise tests only when the global test allows
7. **Differential abundance** (Bracken only, exactly two groups): simplified CLR + Wilcoxon rank-sum + Benjamini-Hochberg per species, then a zero guard (abstain when the difference rests on zeros) and a presence/absence label
8. **Abstention**: under-sized groups, unequal dispersion, no within-group variation, paired designs and unsupported input paths give "insufficient evidence" or "not assessed"

## Scope

**One skill, one task.** This skill turns species-level profiles + a sample sheet into QC-gated group statistics and a report. It does not run any profiler, does not touch reads, does not remove contaminants, and does not interpret results clinically. The reads-to-Bracken front end is the separate, chained skill `microbiome-read-profiler`.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Bracken species output, one file per sample, in one directory | `.bracken`, `.tsv` | `name, taxonomy_id, taxonomy_lvl, kraken_assigned_reads, added_reads, new_est_reads, fraction_total_reads`; `new_est_reads` = read counts | `demo/bracken/` |
| Merged MetaPhlAn table | `.tsv`, `.txt` | first line `#mpa_v...` (= database version); `k__...\|s__...` lineages; values in % | `tests/fixtures/metaphlan_no_read_counts/` |
| Sample sheet | `.csv` | `sample_id`, `group`, `sample_type` (`sample` \| `negative_control` \| `positive_control`); optional `read_count` (post-QC reads), `subject_id`, `pair_id`; extra columns carried through; lines starting `#` are comments | `demo/sample_sheet.csv` |

- A Bracken file's `sample_id` is its file name without the extension. Dotfiles (`._A01.bracken`, `.DS_Store`) are skipped.
- A sample sheet whose first line starts `# SYNTHETIC` has that label echoed into the report header and Limitations; with no such line, the report never calls the data synthetic.
- Bracken files are parsed with `parse_bracken_output` from `skills/claw-metagenomics/metagenomics_profiler.py`, loaded with `importlib.util.spec_from_file_location` (not copied). It reads without `comment="#"`, so Bracken files must contain no comment lines.
- **Bracken read depth** (proposed default): the depth gate is applied to the **sum of `new_est_reads`** per sample, the counts that are analysed and rarefied. If the sheet gives `read_count` (post-QC reads), it is reported alongside, not gated on.
- **MetaPhlAn** (proposed default): only species rows (`s__`) without a strain level (`t__`) are kept. MetaPhlAn percentages are marker-based, genome-size-normalised estimates, **not read shares**: they are never multiplied by `read_count` and never rarefied. Alpha diversity and differential abundance are "not assessed" for MetaPhlAn in v0.1. Beta diversity runs on proportions (% / 100). The read-depth gate is applied to `read_count` only when given; otherwise the report says "read-depth gate not applied".
- **subject_id** (proposed, optional): identifies the **one person** a sample came from. If any `subject_id` occurs more than once among the samples being compared, **in the same group or in different groups**, that comparison abstains: "insufficient evidence: paired/repeated design not supported in v0.1". The skill never keeps one sample per subject automatically (that would be a home-made rule). With no `subject_id` column, the report states that samples are assumed independent.
- **pair_id** (team rule, proposed default pending science-lead sign-off; optional): links **related but distinct people**, e.g. a mother and her infant. It does not abstain. When a `pair_id` links samples in different compared groups, the unpaired tests still run with a warning ("Pairing ignored ... Samples within a pair are not independent, so unpaired p-values are approximate and probably too small.") in `result.json` `data.warnings` and in Limitations; `result.json` counts the comparisons run with ignored pairing. No paired test is offered in v0.1. `subject_id` = same person (abstain); `pair_id` = related people (warn).
- **Profiling record** (`--profiler-record`, optional): the `result.json` of `microbiome-read-profiler`. Read: `skill`, `version`, `datasets`, `data.parameters`, `data.tools`, and per `data.samples[]` the `sample_id` and classified share (`classified_pct` in %, or `classified_share` as a fraction; also `unclassified_*`, `host_*`, `reads_in`/`total_fragments`). Missing keys are tolerated and listed; null fields print "not stated". Only its file name is recorded. A record whose `skill` is not `microbiome-read-profiler` gives a warning (a Limitations bullet) and its datasets are never used as the profiler database; a database taken from a valid record is labelled "(from the profiling record)". Without it: "classified share not provided; unequal database coverage not assessed" and `summary.classified_share_differs_between_groups` is `null` (not assessed, never `false`).
- `--cohort-note "<text>"` (optional): printed verbatim as "Cohort note (stated by the user)" in the header and `result.json` `data.cohort_note`; never parsed.
- Profiler database name and version are **not** inside Bracken files. The front end records them; when this skill runs alone, the report says **"database not stated"** unless the user gives `--database-name` / `--database-version` or a profiling record (`--demo` or a `# SYNTHETIC` sheet: "not applicable (synthetic counts)"). For MetaPhlAn the `#mpa_v...` header is recorded as the database version.

## Workflow

When the user asks to compare microbiome samples between groups:

1. **Validate** (prescriptive): detect the input type (directory of Bracken files or `#mpa_v` MetaPhlAn table); check the sample sheet has `sample_id`, `group`, `sample_type` and only the three allowed `sample_type` values; stop with a clear error otherwise.
2. **Match** (prescriptive): join profiles to the sample sheet on `sample_id`. List every sample found in only one input in the report and `result.json`; never drop it silently. With `--profiler-record`, attach each sample's classified share (Sample QC column) and always print each group's min–max range, median and n/N passing samples covered by the record in the header.
3. **Controls** (prescriptive): controls are kept out of all statistics. A flagged negative control (limit: `TODO(science-lead)`; placeholder: any classified reads) gives a batch-level warning (`result.json` `data.warnings`; in the report, the Negative controls table) naming the control, its read count beside the median sample depth, and its top species; it **never** auto-excludes biological samples. No negative controls in the sheet → "negative controls not provided; contamination not assessed". Positive-control handling: `TODO(science-lead)` (listed, not evaluated).
4. **Read-depth gate** (prescriptive): exclude with reason "reads < 50,000" and reason code `below_read_depth_gate` (gated quantity: Bracken summed `new_est_reads`; MetaPhlAn `read_count` if given, else "read-depth gate not applied").
5. **Group size gate** (prescriptive): a group with fewer passing samples than the minimum (5, `TODO(science-lead)`) is marked "insufficient evidence" and left out of all tests.
6. **Design gate** (prescriptive): if any `subject_id` (same person) occurs more than once among the samples in a comparison (same group or different groups), that comparison is "insufficient evidence: paired/repeated design not supported in v0.1". Never auto-keep one sample per subject. If a `pair_id` (related people) links samples in different groups of a comparison, the comparison **runs** with unpaired tests and gets a warning + Limitations line (pairing ignored, not independent, unpaired p-values approximate and probably too small) and is counted in `result.json` (team rule, proposed default).
7. **Taxonomic composition** (prescriptive; descriptive only, no test): passing samples only, controls excluded. Per sample, species % = `new_est_reads` / summed `new_est_reads` × 100 on **unrarefied** counts after removing a `Homo sapiens` row (MetaPhlAn: the table's values renormalised to 100% over species rows). The top 10 species by mean % across passing samples (ties by name) get their own colour, the rest are summed as "Other species"; 10 is a **display choice**, not a threshold. Group bar = mean of per-sample % (mean of proportions, not pooled reads); a group below the minimum size is drawn hatched, labelled "below minimum group size". Fixed caveats in the report; the classified-share caveat only when the profiling record shows the coverage gap.
8. **Alpha diversity** (prescriptive; Bracken only): rarefy to the smallest depth over **all** passing samples, including groups left out of the tests (always ≥ 50,000 because of step 4), one draw, seed 42; compute Shannon (ln), Gini-Simpson (1 − Σp²), observed species. Test each metric with Wilcoxon rank-sum (2 groups) or Kruskal-Wallis (> 2 groups; scipy chi-square approximation, rough at about 5 per group, stated in the report); BH across the three metrics. A tested group whose median observed richness equals the number of species in the table gets a "ceiling, uninformative" note. MetaPhlAn → "not assessed".
9. **Beta diversity** (prescriptive): Bray-Curtis on rarefied Bracken counts as proportions (MetaPhlAn: proportions); PCoA; global PERMANOVA and PERMDISP over the groups that passed the size gate (999 permutations each, seed 42; PERMDISP settings in the Methodology table, stated in the report). If PERMDISP p < 0.05 → "insufficient evidence" (team rule). If there is no within-group variation (PERMANOVA/PERMDISP undefined) → "insufficient evidence: no within-group variation", counted in `result.json`; alpha and DA still run. Pairwise tests only if the global PERMANOVA is significant and the global PERMDISP passes; **each pairwise test runs its own PERMANOVA and its own PERMDISP and abstains on its own when its PERMDISP p < 0.05**; BH across pairs.
10. **Differential abundance** (prescriptive; Bracken only; exactly two groups, chosen with `--compare A,B` when the sheet has more): CLR on unrarefied counts over the species seen in at least one compared sample (pseudocount 0.5; proposed default pending science-lead sign-off) → prevalence filter → Wilcoxon rank-sum per species → BH over **all** tested species, q < 0.05 → **zero guard**: a species is called only if observed (count > 0) in ≥ k = max(min group size, ceil(n_higher / 2)) samples of the group called higher, else "insufficient evidence: difference rests on zeros (observed in x/n <group>)" (team rule, k `TODO(science-lead)`). A called species observed in 0/n of the other group is labelled "detected in x/n <A> vs 0/n <B>: presence/absence difference" and its median CLR gap is marked as not an effect size. `tables/differential_abundance.csv` adds `n_observed_<A>`, `n_observed_<B>`, `status`, `result`; an abstained row's `direction` is "none (abstained)". A median CLR from a group observed in ≤ half its samples is marked † (zero-floor value), in called CLR-shift rows too. The figure draws called species only (CLR shift solid, presence/absence hatched; at most 40, smallest q; the rest counted in the report); no call → no figure, and the report says so. The share of zero cells per group is reported. Otherwise "not assessed" (MetaPhlAn) or "insufficient evidence" (no two-group choice, group gate, design gate).
11. **Spread caveat** (prescriptive): when PERMDISP p < 0.05 for the compared groups, alpha and DA results are still reported, each with a caveat (spread alone can move alpha and CLR; Wilcoxon compares whole distributions) and `dispersion_differs: true` in `result.json`; when ≥ 2 called species all shift one way, a note says this often reflects the CLR geometric-mean reference. With a profiling record, median classified shares ≥ 10 percentage points apart between compared groups (`TODO(science-lead)`) give a warning that database coverage differs between groups, so sizes of differences are biased and only directions should be read (the gap decides only whether this warning appears; the ranges are always printed). Identical compositions (every distance 0) → no PCoA figure, and the report says why.
12. **Generate** (prescriptive): `figures/`, `tables/`, `result.json` (`write_result_json`), `report.md`, `report.html` (`HtmlReportBuilder` + `write_html_report`), Not assessed lists only what this run left out (negative controls given or not; paired tests and transmission only with `pair_id` or a repeated `subject_id` / linked pairs; positive controls only if listed; MetaPhlAn; no record; abstentions); what no run assesses is in docs/microbiome-cohort-stats.md. Limitations list only what this run triggered (pairing, classified share, zero guard, presence/absence, > 2 groups, no `subject_id`, PERMDISP fired, negative control, synthetic label); no section when none applies. Limits true of every run are in Method limits below, not in the report.
13. **Reproducibility** (prescriptive): write `reproducibility/` last (`write_portable_commands_sh`, `write_environment_yml`, `write_checksums` over every output file).
14. **Explain** (flexible): the agent summarises `report.md` in plain language, repeats every warning, abstention and limitation, and points to `report.html`. It adds no number, species or interpretation that is not in the outputs.

## CLI Reference

```bash
# Standard usage (Bracken directory)
uv run python skills/microbiome-cohort-stats/microbiome_cohort_stats.py \
  --input <bracken_dir/> --metadata <sample_sheet.csv> --output <report_dir> \
  [--compare A,B] \                                          # the two groups for differential abundance
  [--database-name <name>] [--database-version <version>] \  # recorded, never inferred
  [--profiler-record <profiler_out/result.json>] \           # classified share, tool versions, settings
  [--cohort-note "<source and scope, as stated by the user>"]

# Merged MetaPhlAn table (beta diversity only; alpha and DA "not assessed")
uv run python skills/microbiome-cohort-stats/microbiome_cohort_stats.py \
  --input <merged_metaphlan.tsv> --metadata <sample_sheet.csv> --output <report_dir>

# Demo mode (synthetic data shipped in the skill folder)
uv run python skills/microbiome-cohort-stats/microbiome_cohort_stats.py --demo --output out/microbiome-cohort-stats

# Via the ClawBio runner (alias microbiome-stats; every flag above is whitelisted)
uv run python clawbio.py run microbiome-stats --demo --output <dir>
```

`--compare A,B`: required for differential abundance when the sheet has more than two passing groups; with exactly two it defaults to those two. Through `clawbio run`, `--metadata` and `--profiler-record` are path flags (`extra_path_flags`); the other extra flags pass via `allowed_extra_flags` (INT-001).

## Demo

Run it with the demo mode command in CLI Reference. The script **computes** every number from the demo files (see Example Output). All synthetic data is written by `microbiome_cohort_stats_make_demo.py --write` (without `--write` it only prints help) with fixed seeds (Dirichlet-multinomial read counts around a per-group community) and saved in the skill folder. Starting communities are labelled **illustrative** unless the science lead gives a source; no real person's data is used.

Planted answers are split over two runnable cohorts and test fixtures, because a planted dispersion difference would make the global PERMDISP abstain and hide the location difference (the rule working correctly). Each planted answer must be recoverable under the skill's own rules. The demo `README.md` and the demo report header list which planted answers the cohort contains and name the second cohort for the rest.

**Cohort 1, `--demo` (`demo/`)**: groups differ in centre only, with equal Dirichlet precision in every group (equal spread is planted). Seed fixed before results are seen; the snapshot test pins global PERMDISP p ≥ 0.05. If PERMDISP fires anyway, the design is changed and the reason recorded, never the seed silently.
- 3 species that truly differ between the two main groups
- a group difference in centroid (location shift only)
- one sample under 50,000 summed `new_est_reads` (excluded)
- one dirty negative control (batch-level warning, no sample excluded)
- one group of 2 samples ("insufficient evidence")

**Cohort 2, `examples/unequal_spread/`**: same expected species proportions (equal Dirichlet mean), different Dirichlet precision (400 vs 6). By design the low-precision group is more uneven per sample, so lower alpha diversity and shifted CLR distributions are expected consequences of the spread difference (planted, not a separate effect). Planted answers: PERMDISP fires and the PERMANOVA verdict abstains; alpha and DA carry the spread caveat; the significant CLR species all shift one way; no negative controls:

```bash
uv run python skills/microbiome-cohort-stats/microbiome_cohort_stats.py \
  --input skills/microbiome-cohort-stats/examples/unequal_spread/bracken/ \
  --metadata skills/microbiome-cohort-stats/examples/unequal_spread/sample_sheet.csv \
  --output out/microbiome-cohort-stats-unequal-spread
```

**Test fixtures only**: a `subject_id` repeated within one group and across groups ("paired/repeated design not supported"); a MetaPhlAn table without `read_count` (alpha and DA "not assessed", "read-depth gate not applied").

## Algorithm / Methodology

Sources are those named in the agreed spec and are **pending science-lead verification**. "Proposed default" = team decision after science-critic rounds 1-2, pending sign-off.

| Step | Choice | Source (verify) |
|---|---|---|
| Read-depth gate | exclude when summed Bracken `new_est_reads` < 50,000 (MetaPhlAn: `read_count` if given) | **adapted from** Ferretti et al. 2018 Cell Host Microbe, whose cut was on post-QC reads (after trimming and human/phiX removal); applied here to a different, smaller quantity (proposed default) |
| Negative control | flagged control → batch-level warning with its reads vs median sample depth and top species; never auto-excludes samples; controls out of all statistics. **Placeholder** until the limit is set: any classified reads flag the control, so it will flag almost every real control: a prompt to look, not a pass/fail | team rule (proposed default); failure limit `TODO(science-lead)` |
| Independence | any `subject_id` (same person) occurring more than once among the compared samples (same group or different groups) → abstain; no automatic one-sample-per-subject choice. `pair_id` (related people, e.g. mother-infant) across compared groups → tests run unpaired with a pairing-ignored warning (p-values approximate); no paired test | team rule (proposed default, pending science-lead sign-off): rank tests and unrestricted PERMANOVA permutations assume exchangeable samples; repeats within a group are pseudoreplication |
| Alpha diversity | Bracken only: Shannon (ln), Gini-Simpson 1 − Σp², observed species, on counts rarefied (one draw) to the smallest passing depth (≥ 50,000), seed 42 | rarefying for diversity: Weiss et al. 2017 Microbiome; caveats: McMurdie & Holmes 2014 PLoS Comput Biol |
| Alpha group test | Wilcoxon rank-sum (2 groups) or Kruskal-Wallis (> 2; scipy chi-square approximation, rough at about 5 per group, noted in the report), one per metric, BH across the three metrics | proposed default; BH: Benjamini & Hochberg 1995 |
| Beta diversity | Bray-Curtis on rarefied Bracken counts as proportions (MetaPhlAn: % / 100); PCoA by eigendecomposition of the Gower-centred matrix; negative eigenvalues reported; % explained over positive eigenvalues only; no Lingoes/Cailliez correction | standard method (no specific citation in spec); data choice proposed default |
| PERMANOVA | global over groups passing the size gate; 999 permutations, seed 42; pairwise only if global p < 0.05 and global PERMDISP passes; each pair gets its own PERMANOVA and PERMDISP and abstains on its own if its PERMDISP p < 0.05; BH across pairs | Anderson 2001 Austral Ecol; > 2-group handling proposed default |
| PERMDISP | distance to the spatial median (no sqrt or additive constant on the Bray-Curtis distances); distance = sqrt(d_pos² − d_neg²), axes with negative eigenvalues taken as the imaginary part and subtracted; a negative radicand is set to 0 with a warning and counted in `result.json`; no small-sample bias adjustment; 999 permutations, seed 42; all settings stated in the report | test: Anderson 2006 Biometrics; settings: **proposed default (vegan betadisper / Anderson 2006)**, vegan `betadisper` defaults as reference implementation; bias adjustment `TODO(science-lead)` |
| PERMDISP abstention | PERMDISP p < 0.05 → PERMANOVA verdict "insufficient evidence" | **conservative team rule**, basis Anderson & Walsh 2013 Ecol Monogr (PERMANOVA largely robust to unequal dispersion in balanced designs, unreliable in unbalanced ones); not from Anderson 2006, which only defines the test |
| Differential abundance | Bracken only, exactly two groups: CLR on unrarefied counts over the species seen in at least one compared sample (proposed default; all-zero columns would add copies of log(0.5) to every geometric mean), pseudocount 0.5, computed **before** the prevalence filter → Wilcoxon rank-sum per species → BH, q < 0.05 | "CLR (compositional rationale: Gloor et al. 2017; related to ALDEx2, Fernandes et al. 2014), simplified": one CLR, no Monte Carlo Dirichlet instances, so this is **not** ALDEx2; Benjamini & Hochberg 1995 |
| DA zero guard | after BH over all tested species: called only if count > 0 in ≥ k = max(min group size, ceil(n_higher / 2)) samples of the group called higher; else "insufficient evidence: difference rests on zeros"; called with 0/n in the other group → presence/absence label, CLR gap not an effect size | **team rule** from our measured run of 5 Dec 2026 (see Gotchas), k `TODO(science-lead)`; ANCOM-BC2's separate reporting of structural zeros is a candidate reference for the science lead to verify |
| Coverage warning | with `--profiler-record`: median classified share of compared groups ≥ 10 percentage points apart → "directions only" warning | `TODO(science-lead)` (proposed default) |
| Prevalence filter | species with unrarefied count > 0 in **strictly more than 10%** of the pooled compared samples (controls, excluded samples and under-sized groups left out) | MaAsLin2 default (`min_prevalence = 0.1`, strict >) |
| Wilcoxon p-value | scipy `mannwhitneyu(method="auto")`: exact when one group has ≤ 8 samples and there are no ties, otherwise normal approximation with tie correction and continuity correction (scipy default `use_continuity=True`); CLR zeros make ties common; the method and continuity setting are recorded per test | proposed default |
| Min samples per group | 5; below → "insufficient evidence" | `TODO(science-lead)`. Supporting fact from spec: a two-sided Wilcoxon rank-sum test with 3 vs 3 cannot reach p < 0.05 |

**Key thresholds / parameters** (all proposed defaults unless marked TODO; the reports carry no TODO token: each `TODO(science-lead)` item is listed once, with its run value, under "Defaults awaiting sign-off", and inline as "proposed default"):
- Read-depth gate: 50,000 on summed `new_est_reads` (adapted from Ferretti 2018)
- Negative-control failure limit: `TODO(science-lead)`; placeholder: any classified reads flag the control (flags almost every real control). Positive controls: listed, not evaluated (`TODO(science-lead)`)
- Min passing samples per group: 5 (`TODO(science-lead)`)
- Rarefaction seed 42; PERMANOVA and PERMDISP: 999 permutations each, seed 42
- PERMDISP abstention: p < 0.05 (team rule; Anderson & Walsh 2013 basis)
- PERMDISP: spatial median, negative-eigenvalue axes subtracted as the imaginary part, negative radicand → 0 with a warning (count in `result.json`): proposed default (vegan betadisper / Anderson 2006), stated in the report
- PERMDISP small-sample bias adjustment sqrt(n/(n−1)): off (vegan default), but whether to use it is `TODO(science-lead)`
- CLR pseudocount 0.5 on counts; prevalence > 10% (strict); BH q < 0.05; zero guard k = max(5, ceil(n_higher / 2)) (`TODO(science-lead)`); coverage gap 10 points (`TODO(science-lead)`)
- Global significance level for gating pairwise tests: 0.05

**Implementation**: maths in numpy/scipy only. scikit-bio (≥ 0.7.4, extra `microbiome-cohort-stats`) is used **only** for cross-check tests, skipped when missing.

## Example Queries

- "Do the gut microbiomes of my two groups of unrelated infants differ in these Bracken tables?"
- "Show species composition per sample as stacked bars for mothers and infants"

## Example Output

Excerpt of the `--demo` `report.md` (computed by the script from `demo/`; trimmed rows and Limitations marked "excerpt"; long lines kept as written):

```markdown
# Microbiome Cohort Stats Report

**Date**: 2026-12-05 12:42 UTC
**Skill**: microbiome-cohort-stats v0.1.0
**Input**: bracken/ (Bracken, 19 files) + sample_sheet.csv
**Input SHA-256**: 44743a86e8094e0a6e4c40ff6d2e3a266700b6b74c85d7b27424f08b168eef51
**Profiler database**: not applicable (synthetic counts; database not stated)
**Samples**: 19 in sheet · 17 passed · 1 excluded · 1 controls
**Read-depth gate**: summed new_est_reads >= 50,000 (adapted from Ferretti 2018, post-QC reads)
**Groups tested**: A (n=7), B (n=8); insufficient evidence: C (n=2)
**Classified share**: classified share not provided; unequal database coverage not assessed
**Data label**: SYNTHETIC test data, not from any person (first line of sample_sheet.csv)
**Demo cohort**: SYNTHETIC, illustrative communities, not from any person. Planted here: 3 differing species, centroid shift with equal spread, 1 low-depth sample (A07, 30,000 reads), 1 dirty negative control, 1 group of 2. Unequal spread (PERMDISP abstention): see examples/unequal_spread/

## Taxonomic composition (excerpt: 3 of 11 rows; figures/composition_by_sample.png, composition_by_group.png)

- Descriptive only. No statistical test is applied to this figure.

| Species | All passing samples (n=17) | A (n=7) | B (n=8) | C (n=2, below minimum group size) |
|---|---|---|---|---|
| Bifidobacterium breve | 12.8% | 5.3% | 21.4% | 4.6% |
| Other species | 29.5% | 31.6% | 26.9% | 32.4% |

## Alpha diversity (rarefied to 80,643 reads, one draw, seed 42; Gini-Simpson = 1 − Σp²)

| Group | n | Shannon (median) | Gini-Simpson (median) | Observed (median) |
|---|---|---|---|---|
| A | 7 | 2.812 | 0.929 | 24.0 |
| B | 8 | 2.497 | 0.880 | 24.0 |
| C | 2 | insufficient evidence | insufficient evidence | insufficient evidence |

Wilcoxon rank-sum, groups A, B, BH over 3 metrics: shannon p 0.002 (exact), q 0.007 · gini-simpson p 0.006 (exact), q 0.009 · observed-species p 0.423 (normal approx., continuity-corrected), q 0.423

## Beta diversity (Bray-Curtis; PCoA axes 1-2: 41.3% / 15.1% of positive eigenvalues; 3 negative eigenvalues)

| Test | Groups | PERMANOVA pseudo-F | p (999 perm.) | BH q | PERMDISP F | PERMDISP p (spatial median) | Verdict |
|---|---|---|---|---|---|---|---|
| Global | A, B | 7.720 | 0.002 | - | 0.373 | 0.681 | evidence that group centroids differ (Bray-Curtis); associational |

PERMDISP: distance to the spatial median, vegan betadisper defaults. Negative-eigenvalue axes subtracted, no sqrt or additive constant. Small-sample bias adjustment off (proposed default). 0 distance(s) set to 0 (negative radicand). 999 permutations each, seed 42.

## Differential abundance (A vs B; simplified CLR + Wilcoxon + BH, q < 0.05)

24 species tested, with prevalence > 10% of the 15 compared samples. CLR over the 24 species seen in them, pseudocount 0.5, unrarefied counts. 3 with q < 0.05 (BH over all tested species). 3 called: 3 observed in both groups, 0 presence/absence. 0 insufficient evidence (difference rests on zeros). Zero guard: k = 5 for A, k = 5 for B; proposed default (rule in Defaults awaiting sign-off). Share of zero cells in the CLR input (before the pseudocount): A 0.0%, B 0.5% (tables/clr_zero_share.csv).

| Species | Prevalence | Observed A | Observed B | Median CLR A | Median CLR B | Test | p | q | Result |
|---|---|---|---|---|---|---|---|---|---|
| Bifidobacterium breve | 100% | 7/7 | 8/8 | 0.923 | 2.704 | Wilcoxon (exact) | 3.1e-04 | 0.007 | higher CLR in B (relative to the sample geometric mean); not an absolute abundance change |
| Veillonella parvula | 100% | 7/7 | 8/8 | 0.903 | 2.370 | Wilcoxon (exact) | 0.001 | 0.015 | higher CLR in B (relative to the sample geometric mean); not an absolute abundance change |
| Escherichia coli | 100% | 7/7 | 8/8 | 0.940 | -1.167 | Wilcoxon (exact) | 0.002 | 0.017 | higher CLR in A (relative to the sample geometric mean); not an absolute abundance change |

## Limitations (excerpt)

- Sample sheet label: SYNTHETIC test data, not from any person. Communities are illustrative, and no finding applies to real people.

## Not assessed (excerpt)

- Group "C" has 2 passing samples (< 5): insufficient evidence, left out of all tests

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
```

## Output Structure

```
output_directory/
├── report.md                  # Header, results, Methods, Defaults awaiting sign-off, Limitations, Not assessed, disclaimer (no warning block)
├── report.html                # HtmlReportBuilder: summary cards, tables, figures, Limitations, Not assessed, disclaimer
├── result.json                # write_result_json envelope (summary counts incl. abstentions, data, datasets)
├── figures/
│   ├── alpha_by_group.png     # Alpha diversity by group (Bracken only)
│   ├── pcoa.png               # PCoA of Bray-Curtis distances (not drawn when every distance is 0)
│   ├── differential_abundance.png  # called species only, at most 40 (none called: not drawn)
│   ├── composition_by_sample.png   # stacked bars, one per passing sample, top 10 species + Other
│   └── composition_by_group.png    # stacked bars, mean of per-sample % per group
├── tables/
│   ├── sample_qc.csv          # Every sample: status (passed / excluded / control), reason, classified share
│   ├── alpha_diversity.csv    # Per-sample alpha metrics
│   ├── beta_tests.csv         # PERMANOVA + PERMDISP per test (global, pairwise), with verdict
│   ├── pcoa_coordinates.csv   # PCo1/PCo2 per compared sample, with group
│   ├── differential_abundance.csv  # Per species: n_observed per group, CLR medians, method, p, q, status, result
│   ├── clr_zero_share.csv     # Per group: zero cells in the CLR input (before the pseudocount)
│   ├── composition_relative_abundance.csv  # sample_id, group, species, relative_abundance_percent, shown_in_figure (every species > 0)
│   └── composition_group_mean.csv          # group, n, species, mean_relative_abundance_percent (shown species + Other)
└── reproducibility/
    ├── commands.sh            # write_portable_commands_sh (replays from any directory)
    ├── environment.yml        # write_environment_yml
    └── checksums.sha256       # SHA-256 of every output file, relative to output_directory
```

`result.json` `summary` holds flat counts, including abstentions: samples passed, samples excluded by reason code, controls, negative controls flagged (`negative_controls_flagged`; placeholder rule, not a pass/fail), negative controls provided (yes/no), samples in only one input, comparisons tested, comparisons "insufficient evidence" (by reason: group size, dispersion, no within-group variation, paired design), comparisons run with ignored pairing (`pair_id`), analyses "not assessed", species tested, `species_q_below_threshold`, `species_significant` (called only) = `species_called_clr_shift` + `species_called_presence_absence`, `species_insufficient_evidence_zero_guard`, `profiling_record_provided`, `classified_share_differs_between_groups` (`null` without a record), PERMDISP distances set to 0 (negative radicand). `data.alpha` and `data.differential_abundance` carry `dispersion_differs` and `permdisp_p`; DA also carries `zero_share_by_group`. `data.profiling_record` holds the record's file name, tools, parameters, missing keys and classified share by group; `data.cohort_note` the note; `data.composition` the shown species in order, group means, N and the denominator (`summary.composition_species_shown`); `data.defaults_awaiting_signoff` lists every working default not yet signed off (`name`, `value` used in this run, `basis` or `null`), counted in `summary.defaults_awaiting_signoff`. `datasets` lists the profiler database name + version (or "database not stated") plus every dataset in the profiling record. No output contains an absolute input path (file names only), except `reproducibility/commands.sh`.

## Dependencies

**Required** (core ClawBio dependencies already in `pyproject.toml`):
- `numpy`, `scipy`: diversity, Bray-Curtis, PCoA, PERMANOVA, PERMDISP, CLR, Wilcoxon, Kruskal-Wallis, BH
- `pandas`: tables; `matplotlib`: figures
- `clawbio.common` (`report`, `html_report`, `reproducibility`)
- `skills/claw-metagenomics/metagenomics_profiler.py` (`parse_bracken_output`, via importlib)

**Optional**:
- `scikit-bio` (≥ 0.7.4): cross-check tests only, extra `microbiome-cohort-stats` in `pyproject.toml` (`uv sync --extra microbiome-cohort-stats`); tests skip when missing

## Gotchas

- **You will want to compute alpha diversity from MetaPhlAn percentages, or turn them into counts with `read_count`.** Do not. MetaPhlAn % values are marker-based, genome-size-normalised estimates, not read shares; % × reads is not a species read count and cannot be rarefied. Alpha diversity and DA are "not assessed" for MetaPhlAn.
- **You will want to call the 50,000 gate "from Ferretti 2018".** Do not. Ferretti gated post-QC reads; this skill gates summed Bracken `new_est_reads`. Say "adapted from Ferretti 2018" and name the gated quantity.
- **You will want to report the PERMANOVA p-value as "the groups differ" even when PERMDISP is significant.** Do not. With PERMDISP p < 0.05 the verdict is "insufficient evidence", and that rule is a conservative team rule (Anderson & Walsh 2013 basis), not something Anderson 2006 prescribes.
- **You will want to say a species is "more abundant" in a group.** Do not. The test compares CLR values: "higher CLR in B (relative to the sample geometric mean)", never an absolute abundance change. And do not call it ALDEx2: it is a simplified single CLR.
- **You will want to analyse repeated samples of one person as independent.** Do not. If any `subject_id` occurs more than once among the compared samples (same group or different groups) the skill abstains; it never picks one sample per subject. If there is no `subject_id`, the report states that samples are assumed independent.
- **You will want to put a mother and her infant under one `subject_id`, or to report a mother-infant comparison without its warning.** Do not. Related people get a shared `pair_id`, not a shared `subject_id`; the unpaired tests run but the pairing-ignored warning (p-values approximate) must be repeated, and no paired test is claimed.
- **You will want to add a DATA QUALITY WARNING block back, or call a run clean because its report has none.** Do not. The block was removed (team decision, 6 Dec 2026): every warning is in `result.json` `data.warnings`, and its content is in the report as a run-triggered Limitations / Not assessed bullet or in the Sample QC / Negative controls tables. Read and repeat those.
- **You will want to drop the biological samples of a batch whose negative control was flagged, or call the control "failed".** Do not. The flag is a batch-level warning from a placeholder rule (any classified reads) that will flag almost every real control: a prompt to look, not a pass/fail. Samples are never auto-excluded until the science lead sets a limit.
- **You will want to read significant alpha or CLR results as "the typical composition differs" when PERMDISP fired.** Do not. A spread difference alone (more dominance, more zeros) moves alpha and CLR; repeat the spread caveat. If every significant species shifts one way, say it may be the CLR reference moving.
- **You will want to test a group of 2 or 3 because "it is all the data we have".** Do not. Below the minimum group size (5, `TODO(science-lead)`) the comparison is "insufficient evidence"; a two-sided Wilcoxon 3 vs 3 cannot even reach p < 0.05.
- **You will want to drop samples missing from the sample sheet (or missing a profile) quietly.** Do not. List each one in the report and `result.json`.
- **You will want to fill in the profiler database from memory (e.g. "Standard Kraken2 DB").** Do not. Bracken files do not record it; write "database not stated" unless the user or the front end gives it.
- **You will want to report every species with q < 0.05 as a difference, because the CLR makes every cell a number.** Do not. On a sparse table the zero cells of the group with more zeros get a higher zero-floor CLR (lower geometric mean), so a species seen in 2 of 6 infants and 0 of 6 mothers reached exact p 0.002. Measured on our run of 5 Dec 2026 (Ferretti 2018 slice, Standard-8): 51 species had q < 0.05; 24 of them rested on zeros (16 at 2/6, 3 at 3/6, 5 at 4/6 in the higher group) and now abstain; 19 of the 27 calls are presence/absence. Never quote a presence/absence call's CLR gap as an effect size.
- **You will want to compare sizes of differences between groups whose reads were classified unequally.** Do not. On the same run Kraken2 Standard-8 classified 42-73% of maternal and 72-87% of infant reads (science-critic recount): profiles describe classified reads only, deeper or better-covered samples detect more low-count species (DA uses unrarefied counts), so only directions hold. Give `--profiler-record` so the report shows it.
- **You will want to put `# SYNTHETIC` at the top of demo Bracken files.** Do not. `parse_bracken_output` does not skip comments; put the label in the sample sheet and a README.
- **You will want to type demo results into the script or this file.** Do not (the `claw-metagenomics` anti-pattern). Every number is computed from the demo input.

## Safety

- **Local-first**: profiles and sample sheets never leave the machine; no network calls. **No AI at run time**: No AI model is used at run time. Every sentence in this report is fixed text in the skill's code; every number is computed from the input files.
- **Disclaimer**: every report includes the ClawBio medical disclaimer: *"ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."*
- **Audit trail**: the reproducibility bundle records the exact command, environment and checksums of every output
- **No hallucinated science**: thresholds trace to the sources in the Methodology table, are labelled team rules / proposed defaults, or are marked `TODO(science-lead)`
- **Limitations**: the report lists those this run triggered; the limits of every run are in Method limits below (capped Kraken2 builds: benlangmead.github.io/aws-indexes/k2)
- **No health claims**: no species or diversity difference is reported as good, bad, protective or harmful
- **Synthetic demo only**: no real person's data is shipped

## Method limits (apply to every run)

Not printed in each report (the report's Methods points here and to docs/microbiome-cohort-stats.md, which lists what is Not assessed in any run). The agent repeats them when explaining results:
- Results describe classified reads only. A group with a lower classified share has less complete profiles.
- Differential abundance uses unrarefied counts, so deeper samples detect more low-count species. Low-count calls in the deeper or better-classified group are the most exposed.
- No covariate or batch adjustment. Results are associations only.
- Database coverage. Taxa absent from the reference are invisible, and capped Kraken2 indexes such as Standard-8 trade some sensitivity and accuracy for size.
- Reference genomes under-represent infant, maternal/vaginal and non-Western (including Middle Eastern) microbiomes. This is a team statement, no source yet.
- Alpha diversity uses a single rarefaction draw, which adds sampling noise (rarefying: Weiss et al. 2017; caveats: McMurdie & Holmes 2014).
- The 50,000 gate is adapted from Ferretti et al. 2018, who gated post-QC reads. Here it counts summed Bracken new_est_reads, a different quantity.
- Differential abundance uses one simplified CLR (pseudocount 0.5), not ALDEx2. CLR values are relative to each sample's geometric mean, not absolute abundances.
- The minimum group size and the negative-control placeholder rule are proposed defaults. No negative-control failure limit is set yet. See Defaults awaiting sign-off.
- Independence was checked only through subject_id. Samples with different subject_ids are assumed independent.
- Results apply to this cohort only and do not transfer to other populations.
- No health claim about any participant follows from any species or diversity difference. (Demo wording: No health claim follows from any species or diversity difference.)

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes.

The agent must **never**:
- compute diversity, distances, p-values or q-values itself, or edit any number from the outputs
- change a threshold (50,000 reads, group minimum, PERMDISP 0.05, q 0.05, prevalence > 10%, pseudocount 0.5) or turn "insufficient evidence" / "not assessed" into a result
- say "higher abundance" where the output says "higher CLR", or call the method ALDEx2
- present the PERMDISP abstention as a published rule, or the 50,000 gate as Ferretti's exact criterion
- claim a group difference causes, or is caused by, anything (birth mode, disease, diet): the analysis is associational
- treat repeated samples of one person as independent, drop samples to keep one per subject, rerun without `subject_id` / `pair_id` to avoid the abstention or warning, or omit the pairing-ignored warning when it appears
- give any clinical interpretation (health, diagnosis, infection, treatment, probiotic advice)
- name a profiler database or version that is not in the outputs, or claim contaminants were removed
- describe synthetic demo results as findings about real people
- present a `TODO(science-lead)` value or a proposed default as cited
- report a zero-guard abstention as a finding, a presence/absence CLR gap as an effect size, or species sharing within a family as transmission

If the script is not run or fails, the agent stops, says why, and gives the user the exact command.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- a directory of `.bracken` files or a `#mpa_v` MetaPhlAn table arrives with a CSV sample sheet that has `group` and `sample_type`
- the user asks to compare diversity, composition or species-level CLR values between groups of microbiome samples

**Chaining partners**: this skill connects with:
- `microbiome-read-profiler`: produces per-sample Bracken files (`--input`) and a `result.json` with tool and database versions and classified share (`--profiler-record`)
- `claw-metagenomics`: source of `parse_bracken_output`; its single-sample Bracken output can be collected into a directory for this skill
- `claw-amplicon-qc`: not chained (16S reads, no species table output)

## Maintenance

- **Review cadence**: before each release and whenever a method source is re-verified by the science lead
- **Staleness signals**: Bracken output columns change; MetaPhlAn header or lineage format changes (`#mpa_v`); `parse_bracken_output` in `claw-metagenomics` changes signature or starts skipping comments; scipy changes `mannwhitneyu` `method="auto"` or `use_continuity`; vegan `betadisper` changes its defaults; the science lead replaces a `TODO(science-lead)` value or a proposed default
- **Deprecation**: if a maintained ClawBio skill supersedes it, archive to `skills/_deprecated/` with a note

## Citations

As named in `knowledge/microbiome-skill-spec.md`; **pending science-lead verification**:
- Ferretti et al. 2018, Cell Host Microbe: 50,000 post-QC read exclusion, adapted here
- Weiss et al. 2017, Microbiome: rarefying for diversity
- McMurdie & Holmes 2014, PLoS Comput Biol: caveats of rarefying
- Anderson 2001, Austral Ecol: PERMANOVA
- Anderson 2006, Biometrics: PERMDISP (multivariate dispersion test)
- Anderson & Walsh 2013, Ecol Monogr: basis of the PERMDISP team rule (PERMANOVA under unequal dispersion, balanced vs unbalanced designs)
- Gloor et al. 2017: compositional rationale for CLR; Fernandes et al. 2014: ALDEx2 (related; not implemented)
- Benjamini & Hochberg 1995: false discovery rate
- MaAsLin2 default: `min_prevalence = 0.1`, strict >

**Candidate references for the science lead to verify** (named by the science-critic, not checked, **not cited** as sources here): Salter et al. 2014 and Eisenhofer et al. 2019 (negative controls / contamination); Bourgon et al. 2010 (independent filtering before multiple testing).
