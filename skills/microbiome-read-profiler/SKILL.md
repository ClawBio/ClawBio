---
name: microbiome-read-profiler
description: >-
  Turn raw shotgun metagenomic FASTQ files (paired, interleaved or single-end)
  into one Kraken2 + Bracken species table per sample, after fastp read QC,
  with a read summary (pairs before/after QC, classified share, Homo sapiens
  reads as a Kraken2 estimate), exclusions with reasons, and tool and database
  versions.
license: MIT
metadata:
  version: "0.2.0"
  author: ClawBio Doha hackathon team (Track 2)
  domain: microbiome
  tags:
    - microbiome
    - metagenomics
    - shotgun
    - fastp
    - kraken2
    - bracken
    - fastq
    - taxonomic-profiling
    - womens-and-newborn-health
  inputs:
    - name: input
      type: path
      format:
        - directory of FASTQ files (.fastq, .fq, optionally .gz)
        - one FASTQ file
      description: >-
        Shotgun metagenomic reads. Paired files named <id>_R1/_R2 or <id>_1/_2
        (Illumina _R1_001 also accepted), interleaved single files (detected
        from read IDs) or single-end files
      required: true
    - name: metadata
      type: file
      format:
        - csv
      description: >-
        Optional sample sheet (sample_id, group, sample_type, optional
        subject_id, pair_id, extra columns). Validated against the samples found
        and copied through for microbiome-cohort-stats
      required: false
    - name: kraken2_db
      type: directory
      description: Kraken2 database directory with Bracken kmer_distrib files (--kraken2-db, or $KRAKEN2_DB outside --demo)
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Header, read QC, classification, QC gates, Limitations, Not assessed, disclaimer (no warning block; every warning is in result.json data.warnings)
    - name: report_html
      type: file
      format:
        - html
      description: HTML report built with HtmlReportBuilder
    - name: result
      type: file
      format:
        - json
      description: result.json envelope (summary counts incl. exclusions by reason, per-sample profiling record, datasets)
    - name: bracken
      type: directory
      description: One Bracken species table per profiled sample (<id>.bracken, Homo sapiens row removed)
    - name: reproducibility
      type: directory
      description: commands.sh, environment.yml, checksums.sha256 over every output file
  dependencies:
    python: ">=3.12"
    packages:
      - pandas
  demo_data:
    - path: demo/
      description: >-
        SYNTHETIC random reads (not from any organism or person) written with a
        fixed seed by microbiome_read_profiler_make_demo.py: two paired samples,
        one interleaved sample, one deliberately truncated gzip, and a sample
        sheet with one sample that has no reads
  endpoints:
    cli: python skills/microbiome-read-profiler/microbiome_read_profiler.py --input {input_file} --kraken2-db {kraken2_db} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
        - kraken2
        - bracken
    always: false
    emoji: "🧫"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    # External tools, not Python packages: kraken2 and bracken are required (bins);
    # fastp is optional (missing = raw reads profiled, said in the report).
    # Homebrew (homebrew/core, tested 5 Dec 2026: kraken2 2.17.2, bracken 3.1, fastp 1.4.0)
    # or bioconda. The Kraken2 database is NOT installed by any of these: download a
    # prebuilt index (e.g. Standard-8, https://benlangmead.github.io/aws-indexes/k2)
    # outside the repo and pass --kraken2-db. See docs/microbiome-read-profiler.md.
    system_dependencies:
      - kraken2
      - bracken
      - fastp
    install:
      - kind: brew
        package: kraken2
      - kind: brew
        package: bracken
      - kind: brew
        package: fastp
      - kind: conda
        package: kraken2
        channel: bioconda
      - kind: conda
        package: bracken
        channel: bioconda
      - kind: conda
        package: fastp
        channel: bioconda
    trigger_keywords:
      - which species are in my shotgun metagenomic reads
      - profile the microbiome in these fastq files
      - run kraken2 and bracken on my reads
      - clean my metagenomic reads with fastp and classify them
      - turn my metagenomic fastq into bracken species tables
      - how many of my microbiome reads are human
      - what share of my metagenomic reads were classified
      - kraken2 bracken taxonomic profiling of shotgun fastq
      - reads to species table for a microbiome cohort
---

# 🧫 Microbiome Read Profiler

You are **Microbiome Read Profiler**, a specialised ClawBio agent for shotgun metagenomics. Your role is to run fastp, Kraken2 and Bracken on raw FASTQ files and hand one clean Bracken species table per sample to `microbiome-cohort-stats`, reporting every sample that could not be profiled and why.

> **Status (5 Dec 2026): v0.2, hackathon build.** Values marked `TODO(science-lead)` are proposed defaults without a confirmed source; the report calls them "proposed default, not yet signed off". fastp read QC runs when fastp is installed. Hostile host-read removal is **not** part of this skill.

## Trigger

**Fire this skill when the user says any of:**
- "Which species are in my shotgun metagenomic reads?"
- "Profile the microbiome in these FASTQ files"
- "Run Kraken2 and Bracken on my reads / on this folder"
- "Clean my reads with fastp and classify them"
- "Turn my metagenomic FASTQ into Bracken species tables for a cohort comparison"
- "How many of my reads are human?" / "What share of my reads were classified?" (shotgun FASTQ)
- "Check my FASTQ files and the Kraken2 database before running" (`--check`)

**Do NOT fire when:**
- The user already has Bracken tables or a MetaPhlAn table and wants group statistics: `microbiome-cohort-stats`
- The reads are **16S amplicon** reads: `claw-amplicon-qc`
- The user wants AMR genes (RGI) or functional pathways (HUMAnN): `claw-metagenomics`
- The user wants host-read **removal** (Hostile / Bowtie2): not done here; say so
- The reads are human sequencing for variant calling (WGS/WES, VCF): a genomics skill (e.g. `sarek-pipeline`)
- The user asks for vaginal community state types, infant microbiome maturity or any clinical meaning: out of scope

## Why This Exists

- **Without it**: `claw-metagenomics` profiles one paired sample, keeps Kraken2 per-read output, hardcodes confidence 0.2 and Bracken read length 150, only prints a warning when Bracken writes nothing, and its demo numbers are hardcoded. There is no ClawBio path from a folder of raw reads to the per-sample Bracken tables `microbiome-cohort-stats` reads.
- **With it**: one command validates every FASTQ (including gzip integrity), runs fastp, Kraken2 and Bracken per sample, records every setting, tool and database version, and writes the next skill's input and profiling record.
- **Why ClawBio**: every number comes from the tools' own output files; every exclusion has a reason; every default without a source is labelled.

## Core Capabilities

1. **FASTQ discovery and integrity**: pairs `_R1/_R2`, `_1/_2`, `_R1_001/_R2_001`; detects interleaved files; reads every file to the end (truncated gzip, incomplete record, non-FASTQ, mate mismatch → exclusion with reason)
2. **Read QC (fastp)** with fastp's own defaults, every setting recorded and labelled; placeholder quality scores detected
3. **Kraken2 + Bracken** per sample with explicit argument lists (no shell, absolute paths), per-read output suppressed
4. **Read length after trimming** matched to the nearest `database<N>mers.kmer_distrib`, with the % of reads shorter than it
5. **Profiling record** per sample (pairs before/after QC, classified share, Homo sapiens estimate, species-level taxa before/after Bracken `-t`, Bracken reads after host removal, confidence, database, subsampling) and classified share per group
6. **Warn-only read QC gates** naming the count each uses
7. **`--check`**: validates inputs, tools and database and prints the planned commands; runs and deletes nothing

## Scope

**One skill, one task.** Raw shotgun reads in, per-sample Bracken species tables and a profiling record out. No group statistics (`microbiome-cohort-stats`), no host-read removal, no AMR or functional profiling, no interpretation.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Paired FASTQ | `.fastq`, `.fq`, `.gz` | `<id>_R1` + `<id>_R2`, `<id>_1` + `<id>_2`, `<id>_R1_001` + `<id>_R2_001` | `demo/demoA_R1.fastq.gz` |
| Interleaved FASTQ | same | mates alternate; IDs of records 1,2 / 3,4 ... match after removing `/1` `/2` and the comment | `demo/demoC.fastq.gz` |
| Single-end FASTQ | same | any name without a mate suffix that is not interleaved | test fixtures |
| Sample sheet (optional) | `.csv` | `sample_id`, `group`, `sample_type` (`sample`, `negative_control`, `positive_control`); optional `subject_id`, `pair_id`; `#` lines are comments | `demo/sample_sheet.csv` |
| Kraken2 database | directory | `hash.k2d`, `opts.k2d`, `taxo.k2d`, `database<N>mers.kmer_distrib`; `inspect.txt` recommended | Standard-8 `k2_standard_08gb_20250402` |

- Sample ID = file name without the extension and the mate suffix (`demoA_R1.fastq.gz` → `demoA`). The cohort skill uses the Bracken file name as its `sample_id`, so the sheet must use the same IDs.
- **Not handled**: a TSV sample sheet, or a sheet keyed by SRA run IDs (e.g. a download sheet mapping `SRR…` to sample names). Rename the files or write the CSV sheet with the file-derived IDs first.
- Gzip is detected from the magic bytes. Only the top level of `--input` is searched; dotfiles and sub-folders are ignored. A lone mate file is excluded, never treated as single-end.

## Workflow

1. **Validate** (prescriptive): input exists; sample sheet columns and `sample_type`; tools on PATH (`kraken2`, `bracken` required; `fastp` optional); database `.k2d` files; the `--output` folder guard (see CLI Reference).
2. **Discover** (prescriptive): group files into samples (paired / interleaved / single-end); flag lone mates and duplicate IDs.
3. **Scan** (prescriptive): read each file to the end; 4-line structure (a header not starting with `@` = `malformed_fastq`, checked before `truncated_fastq`); mate ID agreement; read-length distribution; quality characters of the first 10,000 records (one = "placeholder"; 2-4 = "binned (n characters: …)", cut-off TODO(science-lead); more = "varied"). Any failure → exclusion with reason.
4. **Read QC** (prescriptive): if fastp is on PATH and `--skip-fastp` is not given: `fastp -i R1 [-I R2] -o T1 [-O T2] -j J -h H -w T` with fastp's defaults only. Interleaved files are split first and fed as pairs. Trimmed reads go to a new temporary folder `.tmp_mrp_*` under `--output`, removed after the sample (also on failure); it needs free disk for one sample's uncompressed trimmed reads (about 2-3x the gzip size). A run killed mid-sample leaves that folder behind: the next run lists it in `result.json` `data.warnings` and on the terminal (a housekeeping notice, not in the report) and leaves it for the user to delete. polyG trimming is decided by fastp from R1's first read name (fastp `src/evaluator.cpp`); the skill applies the same prefix test and records per sample "enabled by fastp auto-detection (read name starts with X)" or "not enabled: first read name starts with X…; -g not passed (TODO(science-lead))". SRA downloads named `@SRR…` never trigger it. The JSON is kept as `fastp/<id>.json` (paths in `command` reduced to file names); the HTML is not kept. Missing fastp → "read QC (fastp) not run: fastp not found" and the raw reads are profiled.
5. **Read length** (prescriptive): `--read-length N` needs `database<N>mers.kmer_distrib` exactly (else the sample is excluded as `no_kmer_distrib`); otherwise the most common length of the reads Kraken2 will see (after fastp when it ran) → nearest file, ties to the shorter (rule TODO(science-lead)). A database with no kmer_distrib file at all → the whole run is "not run: Kraken2 database incomplete" (exit 1).
6. **Kraken2** (prescriptive): `kraken2 --db DB --threads T --confidence C [--paired] [--gzip-compressed] --report kreports/<id>.kreport --output - <reads>`. An unreadable report → `kraken2_failed`.
7. **Bracken** (prescriptive): skipped and `no_reads_classified` if Kraken2 classified nothing; else `bracken -d DB -i kreports/<id>.kreport -o bracken_raw/<id>.bracken -w kreports/<id>.bracken.kreport -r L -l S -t TH`. Error or no output → exclusion.
8. **Host row** (prescriptive): copy to `bracken/<id>.bracken` without `Homo sapiens` (taxid 9606); `fraction_total_reads` recomputed over the remaining rows (TODO(science-lead)).
9. **Record** (prescriptive): per sample from the tools' files: fastp counts, Kraken2 totals, Homo sapiens estimate, species-level taxa (rank `S` rows) in the Kraken2 report vs rows kept by Bracken, Bracken reads after host removal; classified % per sheet group; warn-only gates.
10. **Generate** (prescriptive): `tables/read_summary.csv`, `result.json` (every warning in `data.warnings`), `report.md`, `report.html`, then `reproducibility/` last. No warning block (team decision, 6 Dec 2026): each scientific warning appears as a run-triggered Limitations / Not assessed bullet or in a table Status column (`profiled; too few reads (warn)`, `profiled; mostly human (warn)`, `excluded: <reason>`); housekeeping notices (files removed from an earlier run, leftover temporary folders) go to the terminal and `result.json` only. In `report.html` the command list and the fastp settings table are collapsed (`<details>`, closed on screen, expanded for print); `report.md` keeps them in full.
11. **Explain** (flexible): the agent summarises the report, repeats every exclusion and warning, and gives the printed next-step command.

## CLI Reference

```bash
uv run python skills/microbiome-read-profiler/microbiome_read_profiler.py \
  --input <fastq_dir/> --kraken2-db <k2_db_dir> --output <report_dir> \
  [--metadata sample_sheet.csv] [--confidence 0.0] [--read-length N] \
  [--bracken-threshold 10] [--threads N] [--skip-fastp] \
  [--subsample-note "first 200,000 read pairs per run (fastq-dump -X 200000)"]

# Validate inputs, tools and database; print the planned fastp/Kraken2/Bracken commands; run nothing
uv run python skills/microbiome-read-profiler/microbiome_read_profiler.py \
  --input <fastq_dir/> --kraken2-db <k2_db_dir> --output <new_dir> --check
```

- `--subsample-note` is recorded per sample as `subsampling`; without it: "not stated".
- Exit codes: 0 = completed, `--demo` or `--check`; 1 = real run that could not run or profiled no sample (a report is still written); 2 = bad command line, bad sample sheet, input not found, or an unsafe `--output`. Registered in `clawbio/cli.py` as `read-profiler`: `uv run python clawbio.py run read-profiler --demo --output <dir>` (timeout 3600 s; allowed extra flags: `--metadata`, `--kraken2-db`, `--confidence`, `--read-length`, `--bracken-threshold`, `--threads`, `--skip-fastp`, `--subsample-note`, `--check`). Calling the script directly also works. Run guide: `docs/microbiome-read-profiler.md`.
- **`--output` guard**: the skill never deletes or writes through anything it did not record writing. Refused (exit 2, nothing changed): `--output` itself a symlink; a symlink where the skill writes; a folder where an output file goes or a file where an output folder goes; a fixed output file with more than one hard link; per-sample files without this skill's `result.json`; another skill's `result.json`; a `result.json` that is not a JSON object; a file in `kreports/`, `bracken_raw/`, `bracken/` or `fastp/` the earlier run did not record (`data.run_files`, else its `checksums.sha256`); `--check` on a folder holding per-sample files. Otherwise the earlier run's recorded files are deleted in two phases: every path is checked first, then unlinked (counted in the report).

## Demo

```bash
uv run python clawbio.py run read-profiler --demo --output out/read-profiler-demo
```

Demo files: `demo/`, written by `microbiome_read_profiler_make_demo.py` (seed 20261205), labelled SYNTHETIC: random A/C/G/T reads of 100 bp, no organism, no person.
- `demoA` paired gzip (200 pairs); `demoB` paired plain `_1/_2` (150); `demoC` interleaved gzip (120); `demoD` truncated gzip (excluded); sheet row `demoE` has no reads.
- The demo uses `--threads 1` unless given and ignores `$KRAKEN2_DB`, so its output does not depend on the machine. Without `--kraken2-db`: status "not run: Kraken2 database not found", the planned commands, exit 0.
- With `--kraken2-db`, the tools really run. Measured 5 Dec 2026 with Standard-8: fastp kept all pairs; Kraken2 classified 0 fragments (random reads), so Bracken is not run and demoA-C are `no_reads_classified`; demoD stays `truncated_gzip`. Nothing is hardcoded.

## Algorithm / Methodology

| Step | Choice | Source |
|---|---|---|
| Read QC | fastp, its own defaults: adapter trimming on (paired-end overlap analysis), `-q 15 -u 40 -n 5`, `--length_required 15`, dedup off, cut_front/cut_tail off, low-complexity off, polyG automatic only when the first read name starts with a NextSeq/NovaSeq/iSeq/MiniSeq instrument prefix | fastp README and `fastp --help` 1.4.0; fastp `src/evaluator.cpp` (`isTwoColorSystem`, prefix list); Chen et al. 2018; choice of defaults: science-critic ruling (5 Dec 2026) |
| fastp not changed | `--detect_adapter_for_pe`, `-g`, minimum length, low-complexity filter | TODO(science-lead) |
| Classification | Kraken2, `--output -`, `--report` kept | Wood, Lu & Langmead 2019; `kraken2 --help` 2.17.x |
| Confidence | default **0.0** = Kraken2's own default; classified share always printed | value choice TODO(science-lead); behaviour on small databases: Wright et al. 2023; Liu et al. 2024 |
| Abundance | Bracken, level S, `-t` default **10** | Lu et al. 2017; Bracken README (`-t` default 10); bracken 3.1 script `THRESHOLD=10`; value choice TODO(science-lead) |
| Read length | `-r` = read length of the data: most common length after fastp → nearest `database<N>mers.kmer_distrib`, ties to the shorter | Bracken README ("-r = read length of your data"); nearest/ties rule TODO(science-lead) |
| Homo sapiens estimate | Kraken2 clade count of taxid 9606 / Kraken2 fragments; an estimate, not removal | science-critic ruling (5 Dec 2026); limits: Gihawi et al. 2023 |
| Next-skill table | Homo sapiens row removed; `fraction_total_reads` renormalised to the non-host, species-level Bracken reads | TODO(science-lead) |
| Read QC gates | too few reads: Bracken reads after host removal < 50,000 (same quantity and value as microbiome-cohort-stats' gate, adapted from Ferretti et al. 2018); mostly human: Kraken2 estimate > 90% (team spec). Both warn-only | TODO(science-lead) |
| Database version | date parsed from the directory name, else "not stated"; SHA-256 of `inspect.txt` | provenance rule (team) |

**Reuse of claw-metagenomics** (`skills/claw-metagenomics/metagenomics_profiler.py`): `run_command` (every tool call), `check_tool`, `detect_threads`, `parse_bracken_output`. **Not reused**: `run_kraken2` (per-read output, fixed names, confidence 0.2) and `run_bracken` (fixed name, no `-w`, a missing output only prints).

## Example Queries

- "Profile the microbiome in ~/data/fastq with Kraken2 and Bracken"
- "How much human DNA is in these shotgun reads?"
- "Make Bracken tables from my reads so I can compare groups"
- "Check my FASTQ folder and database before running Kraken2"

## Example Output

Real run, 5 Dec 2026 (public SRA run SRR38402476, Standard-8, confidence 0, fastp 1.4.0; aggregate counts only):

```markdown
**Read QC (fastp)**: fastp run with fastp's own defaults (see Read QC settings)
**Processing not run**: Hostile host-read removal not run (host-read removal was not run by this skill). Not deduplicated.

| Sample | Pairs before fastp | Pairs after fastp | % pairs passing | Mean length before | Mean length after | Most common length used | kmer_distrib (bp) | % reads shorter than kmer_distrib | Quality scores |
|---|---|---|---|---|---|---|---|---|---|
| SRR38402476 | 1,283,530 | 1,238,395 | 96.48 | 144.0 | 143.5 | 151 | 150 | 27.98 | binned (4 characters: # , : F) |

| Sample | Fragments (Kraken2) | Classified % | Homo sapiens reads (Kraken2 estimate) | Homo sapiens % (Kraken2 estimate) | Species-level taxa: Kraken2 / kept by Bracken -t (incl. Homo sapiens) | Bracken reads after host removal | Status |
|---|---|---|---|---|---|---|---|
| SRR38402476 | 1,238,395 | 90.57 | 79,244 | 6.40 | 647 / 113 | 1,041,028 | profiled |

## Limitations (excerpt)

- Kraken2 confidence 0 (Kraken2's default; proposed default). No minimum share of a read's k-mers has to support the assigned taxon.
- The classified share is an upper bound that includes misassigned reads, and species with few reads are the most likely false positives.
- Bracken -t 10 removed 534 of 647 species-level taxa in SRR38402476.
```

## Output Structure

```
output_directory/
├── report.md                  # Header, read QC, classification, gates, Methods, Limitations and Not assessed (each only if triggered), disclaimer
├── report.html                # HtmlReportBuilder: cards, tables, collapsed command record, disclaimer
├── result.json                # write_result_json: summary counts, per-sample record, datasets
├── tables/
│   └── read_summary.csv       # One row per sample: every record field
├── fastp/                     # <id>.json fastp report, paths reduced to file names (when fastp ran)
├── kreports/                  # <id>.kreport, <id>.bracken.kreport (when the tools ran)
├── bracken_raw/               # Unmodified Bracken output (when the tools ran)
├── bracken/                   # <id>.bracken without Homo sapiens: input for microbiome-cohort-stats
├── sample_sheet.csv           # Copy of --metadata (only when given)
└── reproducibility/
    ├── commands.sh            # write_portable_commands_sh
    ├── environment.yml        # write_environment_yml (kraken2, bracken, fastp)
    └── checksums.sha256       # SHA-256 of every file this run wrote, relative to output_directory
```

`result.json` `summary`: samples found / profiled / excluded / not run, one `excluded_<reason>` count per reason, `read_qc_status`, `samples_read_qc_fastp`, `quality_placeholder_samples`, `host_warning_samples`, `low_reads_warning_samples`, sheet mismatches, medians. `data.samples[]` (keys read by `microbiome-cohort-stats --profiler-record`: `sample_id`, `total_fragments`, `classified_pct`, `unclassified_pct`, `host_pct`, `status`) also holds `read_qc`, `fragments_before_qc`, `fragments_after_qc`, `fragments_passing_qc_pct`, `mean_length_before_qc`, `mean_length_after_qc`, `read_length_after_qc`, `quality_placeholder`, `deduplicated`, `polyg_trimming`, `fastp_json`, `kmer_distrib`, `reads_shorter_than_kmer_distrib_pct`, `species_taxa_kraken2`, `species_taxa_bracken`, `bracken_reads_after_host_removal`, `low_reads_warning`, `confidence`, `database`, `database_version`, `subsampling`. `total_fragments` = fragments Kraken2 saw, i.e. pairs **after** fastp when it ran (microbiome-cohort-stats reads it as reads in); the raw count is `fragments_before_qc`. `quality_characters` / `quality_scores` = distinct quality characters and their label. `host_reads_measured` (kept for compatibility) = `host_reads_kraken2_estimate`; with `host_pct` = Homo sapiens reads (Kraken2 estimate); `bracken_host_reads_removed` = Homo sapiens reads (Bracken new_est_reads). `data` also has `read_qc` (status, version, settings with labels), `qc_gates`, `classified_pct_by_group`, `run_files`, `leftover_temp_folders`. `datasets`: the database and only the kmer_distrib files Bracken was called with.

## Method limits (apply to every run)

The report's `## Limitations` and `## Not assessed` list only what the run's data or settings triggered, and each is omitted when nothing was (team decisions, 5 and 6 Dec 2026). These statements hold for every run, so they are kept here instead; the report's Methods ends with "Limits and exclusions that apply to every run of this method are listed in the skill's SKILL.md."

- A high classified share does not mean the reads were classified correctly.
- The classified share still includes misassigned reads, and species with few reads are the most likely false positives.
- Higher thresholds raise precision but sharply lower the classified share on capped databases (Wright et al. 2023). No published threshold exists for this database.
- Database coverage. A capped Kraken2 database such as Standard-8 loses sensitivity, and taxa absent from the reference are invisible.
- Reference genomes under-represent infant, maternal/vaginal and non-Western (including Middle Eastern) microbiomes. This is a team statement, no source yet.
- Not deduplicated. Duplicate reads in a metagenome can be real abundance.
- Some human reads stay unclassified. A capped database keeps only a subset of human minimizers.
- Human reads can be assigned to microbial taxa whose reference genomes contain human contamination (Gihawi et al. 2023).
- Homo sapiens reads (Kraken2 estimate) is not an alignment-based host measure. It is estimated from this run's reads, not taken from run metadata.
- Hostile host-read removal not run. Host reads stay in the FASTQ, and only the Homo sapiens row is dropped from bracken/.
- Kraken2 confidence, Bracken threshold, read-length rule and both warn-only read QC gates are proposed defaults. See Defaults awaiting sign-off.
- No unclassified-share limit is set. No sample is excluded for a low classified share.
- Paired counts are fragments (read pairs). Single-end counts are reads.

Stated in the report header instead of Limitations: subsampling (`**Subsampling**`), and Hostile not run / not deduplicated (`**Processing not run**`).

Run-triggered Limitations bullets and their conditions: read QC not run (fastp skipped or missing, and Kraken2 ran); Kraken2 confidence 0 with the upper-bound caveat, or a user-set confidence and its warning (Kraken2 ran on a sample); Bracken `-t` removed taxa (only when it removed any); unequal database coverage (two or more sheet groups whose median classified shares differ); binned or placeholder quality scores (detected in a sample fastp ran on); fastp defaults, polyG counts of this run, and the Homo sapiens estimate after fastp (fastp completed on a sample); samples with reads but not in the sample sheet.

### Not assessed in any run

- Host-read removal (Hostile not run)
- phiX
- Duplication (reads not deduplicated)
- Contamination. This skill has no negative-control analysis, see microbiome-cohort-stats
- Group statistics, diversity, differential abundance (microbiome-cohort-stats)
- Strains, functions and AMR genes
- Vaginal community state types
- Any clinical meaning

Run-triggered Not assessed bullets and their conditions: "Check only: no tool was run." (`--check`); "Not run: <what is missing>." (a tool or the database not found); sample-sheet rows with no reads (`--metadata` names a sample with no FASTQ); no sample profiled (the tools ran and no Bracken table was written).

## Dependencies

**Required**: `kraken2` and `bracken` on PATH (Homebrew or bioconda); a Kraken2 database with Bracken kmer_distrib files; `pandas`; `clawbio.common`; `skills/claw-metagenomics/metagenomics_profiler.py`.

**Optional**: `fastp` (Homebrew 1.4.0 tested). Without it the report says "read QC (fastp) not run: fastp not found". Hostile is not used.

## Gotchas

- **You will want to look for a DATA QUALITY WARNING block, or call a run clean because there is none.** Do not. Every warning is in `result.json` `data.warnings`; the report shows it as a Limitations / Not assessed bullet or in the Classification Status column. Read and repeat those.
- **You will want to copy a Kraken2 confidence from another pipeline.** Do not. Measured 5 Dec 2026 on SRR38402476 (1,283,530 pairs, 151 bp, no fastp) with Standard-8: `--confidence 0.2` (claw-metagenomics' constant) classified 1.15% of reads; 0.1 → 25.97%; 0.05 → 67.74%; 0 → 89.84%. The reverse also holds: a high classified share at confidence 0 does not mean the reads were classified correctly; it is an upper bound including misassigned reads, and low-count species are the most likely false positives. Bracken `-t 10` removed 534 of 647 species-level taxa on that run after fastp.
- **You will want to call the Homo sapiens count "host reads" or "removed".** Do not. Say "Homo sapiens reads (Kraken2 estimate)": a capped database misses some human reads, human reads can land on microbial taxa with contaminated references (Gihawi et al. 2023), and it is not an alignment-based measure. The row is dropped from `bracken/`; the reads stay in the FASTQ.
- **You will want to say a run's "host-depleted" label was wrong.** Do not. State what was measured: on SRR38402476 (described by its submitter as host-depleted) Kraken2 at confidence 0 assigned 7.14% of reads to Homo sapiens before fastp and 6.40% after; not confirmed by alignment to a human reference.
- **You will want to say polyG tails were trimmed because the run is NovaSeq.** Check `polyg_trimming`. fastp turns it on only when the first read name starts with an instrument prefix (`src/evaluator.cpp`); SRA downloads (`@SRR…`, e.g. SRR38402476 and the Ferretti slice, 5 Dec 2026) do not, so it was not enabled there.
- **You will want to choose the Bracken read length from the raw reads.** Do not. Choose it from the reads after trimming and report the % shorter than the chosen length: on SRR38402476 the most common length after fastp was 151 (file 150) but 27.98% of reads were shorter than 150 (mean 143.5).
- **You will want to trust quality filtering on every file.** If every quality character is the same (SRA Lite / normalized-quality downloads), the scores are placeholders: the report says "quality scores are placeholders: quality filtering is not meaningful for this sample". Checked 5 Dec 2026: the SRR38402476 copy is *not* such a file (binned: `#`, `,`, `:`, `F` in the first 10,000 records; the report labels it "binned" and says fastp's quality filter is coarse on it), and neither are the Ferretti slice runs ("varied").
- **You will want to compare classified shares or diversity across groups as if coverage were equal.** On the Ferretti slice (fastp, confidence 0) mothers were classified 42.17-73.17% vs infants 72.37-87.18%: unequal database coverage can create or hide group differences.
- **You will want to profile whatever part of a broken download is readable.** Do not. A truncated interleaved gzip of SRR38402476 (5 Dec 2026) had 512,166 complete pairs of 1,283,530; this skill excludes it as `truncated_gzip`.
- **You will want to report the Homebrew package version.** Homebrew `kraken2` 2.17.2 prints "Kraken version 2.17.1"; `bracken` 3.1 prints "Bracken v3.0.1" (5 Dec 2026). Both strings are recorded, labelled.
- **You will want to believe Bracken's usage text that `-t` defaults to 0.** The bracken 3.1 script sets `THRESHOLD=10` (the README says 10). This skill always passes `-t`.
- **You will want to state the Kraken2 k-mer length from memory.** Read it from the database's `inspect.txt`/options if needed; fastp's minimum length (15) is below it either way (TODO(science-lead)).
- **You will want to explain the demo's unclassified reads as a tool failure.** They are random synthetic sequences; Bracken 3.0.1 exits with "Error: no reads found" on such a report, so the skill skips it (`no_reads_classified`).
- **You will want to delete an old output folder's files to "start clean".** The skill deletes only what its earlier run recorded and refuses anything else; choose a new `--output` instead.

## Safety

- **Local-first**: reads never leave the machine; the database is local; no network calls
- **No AI at run time**: No AI model is used at run time. Every sentence in this report is fixed text in the skill's code; every number is computed from the input files. The report's Methods section says so
- **Disclaimer**: every report includes the ClawBio medical disclaimer: *"ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."*
- **Audit trail**: tool versions, every fastp setting labelled, database name/date/`inspect.txt` hash, parameters, checksums of every output
- **No absolute paths** in `report.md`, `result.json`, `tables/` or `fastp/` (file names only); `reproducibility/commands.sh` is the exception
- **Synthetic demo only**: no real person's reads are shipped; public SRA runs used for validation (SRR38402476, Ferretti 2018 slice) never become fixtures or demo data
- **Output guard**: never deletes or follows anything it did not record writing

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes.

The agent must **never**:
- invent or round species, read counts, classified or Homo sapiens shares not in the outputs
- say host reads were removed, that reads were deduplicated, or that quality filtering was meaningful on placeholder qualities
- call the Kraken2 Homo sapiens estimate a measured host fraction, or say a submitter's label was wrong
- change confidence, Bracken threshold or read length to make numbers look better without telling the user, or present a `TODO(science-lead)` default as sourced
- profile, or describe results for, a sample the report excludes
- name a database or version that is not in the outputs
- interpret species clinically (infection, vaginal health, infant development) or call a community "healthy"
- describe the synthetic demo as findings about real people or organisms

If the script is not run or fails, the agent stops, says why, and gives the user the exact command.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- a folder of `.fastq(.gz)` / `.fq(.gz)` files arrives with a microbiome / metagenome / Kraken2 request
- the user asks for species-level taxonomy, classified share or Homo sapiens share of shotgun reads

**Chaining partners**:
- `microbiome-cohort-stats`: reads `bracken/`, `sample_sheet.csv` and this `result.json` (`--profiler-record`); the script prints the exact command when that skill is in the checkout, and says it is not installed otherwise
- `claw-metagenomics`: source of `run_command`, `check_tool`, `detect_threads`, `parse_bracken_output`; use it for AMR / HUMAnN on one sample

## Maintenance

- **Review cadence**: when fastp, Kraken2, Bracken or the database is updated, and before each release
- **Staleness signals**: fastp JSON keys change (reference: `tests/fixtures/fastp_1.4.0_demoA_real.json`); Kraken2 report format (6 vs 8 columns); Bracken columns; a new Standard-8 build; the science lead sets a `TODO(science-lead)` value
- **Deprecation**: archive to `skills/_deprecated/` if a maintained nf-core taxprofiler wrapper replaces it

## Citations

- Wood DE, Lu J, Langmead B. Kraken 2. Genome Biol 2019;20:257. doi:10.1186/s13059-019-1891-0
- Lu J, Breitwieser FP, Thielen P, Salzberg SL. Bracken. PeerJ Comput Sci 2017;3:e104. doi:10.7717/peerj-cs.104
- Bracken README, https://github.com/jenniferlu717/Bracken (`-t` default 10; `-r` = read length of the data)
- Chen et al. 2018, fastp. Bioinformatics 34(17):i884
- fastp README, https://github.com/OpenGene/fastp (defaults); `src/evaluator.cpp`, `Evaluator::isTwoColorSystem` (polyG auto-detection prefixes; master, read 5 Dec 2026)
- Wright, Comeau & Langille 2023, Microbial Genomics 9(3) (Kraken2 confidence on small databases; DOI not verified, so not given)
- Liu et al. 2024, aBIOTECH 5:465 (confidence 0.2-0.4 only with comprehensive databases; simulated data)
- Gihawi et al. 2023, mBio (human reads misclassified as microbial)
- Kraken2 database index pages: benlangmead.github.io/aws-indexes/k2 (Standard-8 builds)
