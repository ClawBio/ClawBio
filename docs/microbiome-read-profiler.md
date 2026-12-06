# Run guide: microbiome-read-profiler

Turn raw shotgun metagenomic FASTQ files into one species table per sample: fastp read QC,
Kraken2 classification and Bracken species abundance, with a read summary (pairs before and after
QC, classified share, Homo sapiens reads as a Kraken2 estimate), every excluded sample with its
reason, and the tool and database versions. The Bracken tables are ready for
`microbiome-cohort-stats` ([run guide](microbiome-cohort-stats.md)). The method, sources and
every rule are in
[`skills/microbiome-read-profiler/SKILL.md`](../skills/microbiome-read-profiler/SKILL.md).

Paste the commands one line at a time. Each command is one line; shell variables keep them short.
They work in zsh (the macOS default) and bash. Run them inside the `ClawBio` folder after
`uv sync` (see the cohort-stats guide, section 1).

## 1. Demo (synthetic reads, no tools needed, about 1 second)

```bash
mrp() { uv run python clawbio.py run read-profiler "$@"; }
mrp --demo --output out/mrp-demo
open out/mrp-demo/report.html
```

`mrp` is a short name for the registered runner command (alias `read-profiler`); define it once
per terminal. `open` is macOS; on Linux use `xdg-open`. The demo reads are SYNTHETIC random
sequences (fixed seed, not from any organism or person): two paired samples, one interleaved
sample, one deliberately truncated gzip and a sample-sheet row with no reads. Without a database
the demo does not run the tools: it checks the files, excludes the truncated one
(`truncated_gzip`), lists the sheet row with no reads, prints the planned fastp, Kraken2 and
Bracken commands, and exits 0. The output folder holds `report.md`, `report.html`,
`result.json`, `tables/read_summary.csv`, `sample_sheet.csv` and `reproducibility/`.

## 2. Install the tools

```bash
brew install kraken2 bracken fastp
kraken2 --version | head -1
bracken -v
fastp --version
```

These are command-line tools, not Python packages, so `uv sync` does not install them. Homebrew
(homebrew/core) works on macOS and Linux; bioconda has the same three packages
(`conda install -c bioconda kraken2 bracken fastp`, not tested here). `kraken2` and `bracken` are
required; without `fastp` the reads are profiled untrimmed and the report says so. The report
header records the version each tool prints and the installed package version (they can
differ: Homebrew kraken2 2.17.2 prints 2.17.1, bracken 3.1 prints 3.0.1).

## 3. Get a Kraken2 database (Standard-8)

The database is not installed by any of the commands above. Prebuilt indexes are listed at
<https://benlangmead.github.io/aws-indexes/k2>. Standard-8 is capped at 8 GB so that it fits in a
laptop's memory (Kraken2 loads the whole database into RAM). The download is about 6 GB
(5,956,699,671 bytes for the 2025-04-02 build) and about 8 GB unpacked. Keep it outside the
repository:

```bash
mkdir -p ~/clawbio-db && cd ~/clawbio-db
curl -O https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08gb_20250402.tar.gz
mkdir k2_standard_08gb_20250402
tar -xzf k2_standard_08gb_20250402.tar.gz -C k2_standard_08gb_20250402
cd -
```

The archive unpacks without a top folder, hence the `-C`. The folder must hold `hash.k2d`,
`opts.k2d`, `taxo.k2d` and the Bracken files `database<N>mers.kmer_distrib` (50 to 300 bp);
`inspect.txt` is recommended (its SHA-256 is recorded in the report). Check it with:

```bash
K2=~/clawbio-db/k2_standard_08gb_20250402
ls $K2
```

## 4. Your own reads: input formats

`--input` is a folder of FASTQ files (`.fastq`, `.fq`, optionally `.gz`) or one FASTQ file:

- Paired files named `<id>_R1` / `<id>_R2`, `<id>_1` / `<id>_2` or Illumina `<id>_R1_001`.
- Interleaved files (mates one after the other in one file) are detected from the read IDs.
- Any other single file is single-end.
- The sample ID is the file name without the extension and the mate suffix
  (`fam07_mother_R1.fastq.gz` gives `fam07_mother`).

`--metadata` is an optional CSV sample sheet, one row per sample. It is checked against the
samples found and copied to the output folder for the next skill:

| Column | Required | Meaning |
|---|---|---|
| `sample_id` | yes | matches the sample ID taken from the file name |
| `group` | yes | the group to compare later, e.g. `mother`, `infant` |
| `sample_type` | yes | `sample`, `negative_control` or `positive_control` |
| `subject_id` | no | the person |
| `pair_id` | no | links related people (mother and infant) |

Lines starting with `#` are comments. A TSV sheet, or a sheet keyed by SRA run IDs, is not
handled: rename the files or write the CSV sheet with the file-derived IDs first.

## 5. Check first, then run

`--check` validates the files, the sample sheet, the tools and the database, and prints the
planned commands without running any tool. The example uses the team's slice of 12 published
stool metagenomes (6 mothers and their infants at 4 months, Ferretti et al. 2018, SRA
PRJNA352475, first 200,000 read pairs per run); point `D` at your own folder instead.

```bash
D=~/clawbio-data/ferretti-slice
I=$D/reads; M=$D/sample_sheet.csv
mrp --input $I --metadata $M --kraken2-db $K2 --check --output out/mrp-check
```

The real run (about 100 seconds for these 12 samples with 8 threads on a laptop):

```bash
N="first 200,000 read pairs per run (fastq-dump -X 200000)"
O=out/ferretti-reads
mrp --input $I --metadata $M --kraken2-db $K2 --subsample-note "$N" --threads 8 --output $O
```

`--subsample-note` is free text recorded per sample; without it the report says "not stated".
Other options: `--confidence` (Kraken2, default 0.0), `--bracken-threshold` (default 10),
`--read-length` (force one Bracken read length), `--skip-fastp`. Re-running into the same
`--output` replaces only the files the earlier run recorded; anything else there makes the skill
refuse (exit 2) rather than delete it. `--check` needs a new or check-only folder.

The report's Limitations section lists only what this run's data or settings triggered (for
example confidence 0, taxa removed by Bracken `-t`, binned qualities, fastp's defaults) and is left
out when nothing was. Not assessed works the same way: it lists only what this run did not do
(check only, a tool or database not found, sheet rows with no reads, no sample profiled). Limits
that hold for every run are in the skill's SKILL.md, section "Method limits (apply to every run)",
and what no run assesses (host-read removal, phiX, duplication, contamination, group statistics,
strains, functions and AMR genes, vaginal community state types, any clinical meaning) is in its
subsection "Not assessed in any run".

Exit codes: 0 = completed, `--demo` or `--check`; 1 = the run could not run or profiled no
sample (a report is still written); 2 = bad command line, bad sample sheet, input not found or an
unsafe `--output`.

## 6. Chain into microbiome-cohort-stats

```bash
P=out/ferretti-reads
I=$P/bracken; M=$P/sample_sheet.csv; R=$P/result.json
mcs() { uv run python clawbio.py run microbiome-stats "$@"; }
mcs --input $I --metadata $M --profiler-record $R --output out/mcs-real
```

`bracken/` holds one table per profiled sample with the Homo sapiens row removed
(`bracken_raw/` keeps Bracken's own output). `--profiler-record` adds each sample's classified
share, the tool and database versions and these settings to the cohort report.

## 7. What the status words mean

| Word | Meaning |
|---|---|
| `completed` | run-level: the tools ran (some samples may still be excluded) |
| `completed, no sample profiled` | report header only (`result.json` `status` stays `completed`): every sample was excluded; the Read QC line then says fastp was not run on any sample |
| `not run: …` | run-level: a required tool or the database is missing; planned commands listed |
| `check only: not run` | run-level: `--check` was given |
| `profiled` | sample classified; its Bracken table is in `bracken/` |
| `excluded` | sample left out, with a reason code (below) |
| `not run` | sample passed the file checks but no tool ran (`--check`, or a missing tool) |
| mostly human | warning: Homo sapiens reads (Kraken2 estimate) above 90%; never excludes |
| too few reads | warning: under 50,000 Bracken reads after host removal; cohort-stats excludes it |
| placeholder qualities | one quality character in the whole file: fastp's quality filter means nothing |

The report has no warning block. Every warning is in `result.json` (`data.warnings`); in the report,
"mostly human" and "too few reads" are added to the sample's Status (`profiled; too few reads
(warn)`), exclusions show their reason code, and run-level warnings are Limitations or Not assessed
bullets. Notices about the output folder (files of an earlier run removed, leftover temporary
folders) are printed in the terminal and kept in `result.json` only. In `report.html` the command
list and the fastp settings table are collapsed (click to show; printed in full).

Exclusion reasons (`reason_code`; `result.json` counts each as `summary.excluded_<code>`):

| Code | Meaning |
|---|---|
| `truncated_gzip`, `corrupt_gzip` | the gzip file ends early or is damaged; the readable part is never used |
| `truncated_fastq`, `malformed_fastq`, `empty_fastq` | the FASTQ structure is broken, or there are no reads |
| `mate_missing`, `mate_count_mismatch`, `mate_id_mismatch` | the two mate files do not belong together |
| `duplicate_sample_id` | two sets of files give the same sample ID |
| `read_length_unknown`, `no_kmer_distrib` | no Bracken file for the read length (or none requested) |
| `fastp_failed`, `no_reads_after_qc` | fastp failed, or no pair passed its filters |
| `kraken2_failed`, `no_reads_classified` | Kraken2 failed, or classified nothing (Bracken not run) |
| `bracken_failed`, `no_bracken_output`, `empty_bracken_output` | Bracken failed or wrote no species |

## 8. Measured on 5 December 2026

Measurements on this team's runs with Standard-8 (`k2_standard_08gb_20250402`), not general
properties of the tools:

- Public run SRR38402476 (1,283,530 pairs, 151 bp, no fastp), Kraken2 confidence sweep: 0.2
  classified 1.15% of reads, 0.1 gave 25.97%, 0.05 gave 67.74%, 0 gave 89.84%. On a capped
  database a higher confidence discards most reads; a high share at 0 is an upper bound that
  includes misassigned reads.
- Same run with fastp: 1,238,395 of 1,283,530 pairs kept (96.48%), classified 90.57%; Bracken
  `-t 10` kept 113 of 647 species-level taxa.
- Ferretti slice (above, 12 samples): all 12 profiled; fastp kept 99.97-100% of pairs;
  classified share 42.17-73.17% in mothers (median 47.30) and 72.37-87.18% in infants (median
  84.62); 83,176-174,084 Bracken reads per sample after host removal; Homo sapiens (Kraken2
  estimate) at most 0.01%. The groups differ in database coverage, so compare them with care.

## 9. Defaults awaiting sign-off

These values are working defaults chosen by the team, not published thresholds, pending review
by a domain expert. In the report each reads "proposed default" where it is used, and the
section "Defaults awaiting sign-off" lists each one once with the value used in that run.
`result.json` carries the same list in `data.defaults_awaiting_signoff` (`name`, `value`,
`basis` or `null`) and its length in `summary.defaults_awaiting_signoff`. For developers they
stay marked `TODO(science-lead)` in SKILL.md and in the constants of
`skills/microbiome-read-profiler/microbiome_read_profiler.py`:

- Kraken2 confidence (0.0, Kraken2's own default) and Bracken threshold (`-t 10`, Bracken's)
- Bracken read-length rule (most common read length, nearest kmer_distrib, ties to the shorter)
- "mostly human" warning above 90%; "too few reads" warning under 50,000 (same as cohort-stats)
- no unclassified-share limit (the share is reported, never gated)
- fastp minimum length (15), polyG trimming (auto-detection only), adapter detection for pairs
  and low-complexity filter (off)
- quality-binning cut-off (2 to 4 distinct quality characters = binned)
- `fraction_total_reads` in `bracken/` recomputed over the non-host, species-level reads
- the statement that reference genomes under-represent infant, maternal/vaginal and non-Western
  (including Middle Eastern) microbiomes: team statement, no source yet

ClawBio is a research and educational tool. It is not a medical device and does not provide
clinical diagnoses. Consult a healthcare professional before making any medical decisions.
