# Run guide: microbiome-cohort-stats

Compare microbiome species tables between groups of samples: sample QC gates, alpha and beta
diversity, PERMANOVA with a PERMDISP check, and CLR differential abundance that says
"insufficient evidence" instead of guessing. The method, sources and every rule are in
[`skills/microbiome-cohort-stats/SKILL.md`](../skills/microbiome-cohort-stats/SKILL.md).

Paste the commands one line at a time. Each command is one line; shell variables keep them short.
They work in zsh (the macOS default) and bash.

## 1. Install

```bash
git clone https://github.com/rishinpoolat/ClawBio.git
cd ClawBio
uv sync
```

Needs [uv](https://docs.astral.sh/uv/getting-started/installation/); uv installs Python 3.12+.
Never use pip here.

## 2. Demo (synthetic data, about 5 seconds)

```bash
mcs() { uv run python clawbio.py run microbiome-stats "$@"; }
mcs --demo --output out/mcs-demo
open out/mcs-demo/report.html
```

`mcs` is a short name for the registered runner command (alias `microbiome-stats`); define it
once per terminal. `open` is macOS; on Linux use `xdg-open`. The demo cohort is SYNTHETIC
(generated with fixed seeds, not from any person). It plants 3 differing species, one low-depth
sample, one dirty negative control and one group of 2, and the report finds each from the files.

The output folder holds `report.md`, `report.html`, `result.json`, `figures/`, `tables/` and
`reproducibility/` (replay with `bash reproducibility/commands.sh`).

## 3. Second synthetic cohort (unequal spread)

```bash
EX=skills/microbiome-cohort-stats/examples/unequal_spread
mcs --input $EX/bracken --metadata $EX/sample_sheet.csv --output out/mcs-spread
```

Same expected species proportions, different spread between the groups: PERMDISP fires, the
beta-diversity verdict is "insufficient evidence", and alpha and differential abundance carry a
spread caveat.

## 4. Your own data: input formats

`--input` is a folder with one Bracken species file per sample:

- File name = sample ID + `.bracken` (or `.tsv`), e.g. `fam07_mother.bracken`.
- Standard Bracken columns: `name`, `taxonomy_id`, `taxonomy_lvl`, `kraken_assigned_reads`,
  `added_reads`, `new_est_reads`, `fraction_total_reads`. `new_est_reads` are the counts used.
- No comment lines inside a Bracken file. Hidden files (`._A01.bracken`) are skipped.

`--metadata` is a CSV sample sheet, one row per file:

| Column | Required | Meaning |
|---|---|---|
| `sample_id` | yes | matches the Bracken file name without its extension |
| `group` | yes | the group to compare, e.g. `mother`, `infant` |
| `sample_type` | yes | `sample`, `negative_control` or `positive_control` |
| `read_count` | no | post-QC reads, reported (the gate uses summed `new_est_reads`) |
| `subject_id` | no | the person; a repeated ID among compared samples makes the run abstain |
| `pair_id` | no | links related people (mother and infant); tests run unpaired with a warning |

Lines starting with `#` are comments. With more than two groups, add `--compare A,B` to choose
the two groups for differential abundance. If you know the Kraken2 database, record it with
`--database-name` and `--database-version`; the skill never guesses it. A merged MetaPhlAn table
(first line `#mpa_v...`) is also accepted, for beta diversity only.

## 5. Real data chained from microbiome-read-profiler

`microbiome-read-profiler` turns FASTQ reads into Bracken files. Point this skill at its
`--output` folder; `--profiler-record` adds each sample's classified share, the tool and
database versions and the profiler settings to the report.

Run guide for the profiler: [microbiome-read-profiler](microbiome-read-profiler.md).

```bash
P=out/ferretti-reads
I=$P/bracken; M=$P/sample_sheet.csv; R=$P/result.json
mcs --input $I --metadata $M --profiler-record $R --output out/mcs-real
```

Here `P` is the team's profiler run on 12 published stool metagenomes: 6 mothers and their
infants at 4 months from Ferretti et al. 2018 (SRA PRJNA352475), 200,000 read pairs per sample.
Replace it with your own profiler output folder. On that run, of 51 species with q < 0.05 the
skill held back 24 whose difference rested on zeros, and labelled 19 of the 27 calls as present
in one group and absent in the other, not as effect sizes. The report also warns that mothers
and infants are paired (p-values probably too small), that database coverage differs between
the groups (classified share 42-73% in mothers, 72-87% in infants: directions only), and that
no negative controls were given.

## 6. What the status words mean

| Word | Meaning |
|---|---|
| `passed` | sample passed the read-depth gate and is analysed |
| `excluded` | sample left out, with the reason (e.g. reads < 50,000) |
| `control` | a control sample, kept out of all statistics |
| flagged | a negative control with classified reads: a batch warning, never an exclusion |
| insufficient evidence | the data cannot support an answer (group too small, unequal spread, repeated subject, difference resting on zeros) |
| not assessed | the analysis does not apply to this input (e.g. alpha diversity for MetaPhlAn) |
| `called_clr_shift` | species with q < 0.05 observed in both groups: higher CLR in one group, not an absolute abundance change |
| `called_presence_absence` | species detected in one group and absent from the other; the CLR gap is not an effect size |
| `insufficient_evidence_zeros` | q < 0.05, but observed in too few samples of the higher group: abstained |
| `not_significant` | q >= 0.05 |

The report has no warning block: every warning is in `result.json` (`data.warnings`), and the
report shows it in the Sample QC or Negative controls table, or as a Limitations / Not assessed
bullet (e.g. pairing ignored, a group too small, a test that abstained).

`result.json` counts each of these in `summary`. `classified_share_differs_between_groups` is
`null` when no profiling record was given (not assessed).

## Not assessed in any run

The report's Not assessed section lists only what that run left out: negative controls not given (or,
when given, that they only flag the batch), paired tests (only with `pair_id` or a repeated
`subject_id`), transmission and strain sharing (only when `pair_id` links compared samples), positive
controls (only when the sheet lists one), alpha diversity and differential abundance for MetaPhlAn
input, classified share without `--profiler-record`, and each abstention (group too small, repeated
subject, unequal spread). The items below hold for every run, so they are listed here instead of in
each report (team decision, 6 Dec 2026; the skill's SKILL.md is at its line limit and points here):

- Covariates and batch effects: not modelled
- Functional profiles, strains, AMR genes

## 7. Defaults awaiting sign-off

These values are working defaults chosen by the team, not published thresholds, pending review
by a domain expert. In the report each one reads "proposed default" where it is used (a badge in
report.html), and the section "Defaults awaiting sign-off" (after Methods and settings) lists
each one once with the value used in that run. `result.json` carries the same list in
`data.defaults_awaiting_signoff` (`name`, `value`, `basis` or `null`) and its length in
`summary.defaults_awaiting_signoff`. For developers they stay marked `TODO(science-lead)` in
the SKILL.md Methodology table and in the constants at the top of
`skills/microbiome-cohort-stats/microbiome_cohort_stats.py`:

- minimum passing samples per group (5)
- negative-control failure limit (placeholder: any classified reads flag the control)
- zero-guard k = max(5, half the higher group, rounded up)
- classified-share gap that triggers the "directions only" warning (10 percentage points)
- PERMDISP small-sample bias adjustment (off)
- positive-control handling (listed, not evaluated)

Three more defaults have a stated basis but still await sign-off; the report lists them under
"Defaults with a stated basis": the 50,000-read gate (adapted from Ferretti et al. 2018), the
PERMDISP abstention at p < 0.05 (a team rule, basis Anderson & Walsh 2013) and the prevalence
filter > 10% (MaAsLin2's default).

ClawBio is a research and educational tool. It is not a medical device and does not provide
clinical diagnoses. Consult a healthcare professional before making any medical decisions.
