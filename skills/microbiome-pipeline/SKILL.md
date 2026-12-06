---
name: microbiome-pipeline
description: >-
  One command from shotgun metagenomic FASTQ reads to a cohort comparison: runs
  microbiome-read-profiler (fastp, Kraken2, Bracken) and then
  microbiome-cohort-stats on its species tables, unchanged, and writes one
  complete report that merges both stage reports verbatim (read QC,
  classification, sample QC, diversity, differential abundance, figures) and
  says plainly when a stage was skipped or failed.
license: MIT
metadata:
  version: "0.1.0"
  author: ClawBio Doha hackathon team (Track 2)
  domain: microbiome
  tags:
    - microbiome
    - metagenomics
    - pipeline
    - shotgun
    - kraken2
    - bracken
    - cohort-comparison
    - womens-and-newborn-health
  inputs:
    - name: input
      type: path
      format:
        - directory of FASTQ files (.fastq, .fq, optionally .gz)
      description: >-
        Shotgun metagenomic reads, in any layout microbiome-read-profiler accepts
        (passed to it unchanged)
      required: true
    - name: metadata
      type: file
      format:
        - csv
      description: >-
        Sample sheet (sample_id, group, sample_type, optional subject_id, pair_id).
        Without it only stage 1 runs
      required: false
    - name: kraken2_db
      type: directory
      description: Kraken2 database with Bracken kmer_distrib files (--kraken2-db, or $KRAKEN2_DB, read by stage 1)
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: One merged report; header, Summary, Part 1 (reads), Part 2 (group comparison), merged Methods, Defaults awaiting sign-off, Limitations, Not assessed, disclaimer
    - name: report_html
      type: file
      format:
        - html
      description: The same as one self-contained page (HtmlReportBuilder, sticky section nav, figures embedded)
    - name: result
      type: file
      format:
        - json
      description: result.json envelope (stages planned/run/skipped/failed; per-stage records in data.stages)
    - name: reads
      type: directory
      description: The complete microbiome-read-profiler output folder (stage 1)
    - name: stats
      type: directory
      description: The complete microbiome-cohort-stats output folder (stage 2, only when it ran)
    - name: reproducibility
      type: directory
      description: commands.sh, environment.yml, checksums.sha256 over every output file including both stage folders
  dependencies:
    python: ">=3.12"
    packages:
      - pandas
  demo_data:
    - path: demo/README.md
      description: >-
        Explains the demo: it runs the two stage skills' own SYNTHETIC demos
        (random reads with a fixed seed; synthetic Bracken tables). No data file
        of its own; no real person's data
  endpoints:
    cli: python skills/microbiome-pipeline/microbiome_pipeline.py --input {input_file} --metadata {metadata} --kraken2-db {kraken2_db} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
        - kraken2
        - bracken
    always: false
    emoji: "🧪"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    # External tools are those of stage 1 (microbiome-read-profiler), declared the same way:
    # kraken2 and bracken are required (bins); fastp is optional (missing = raw reads profiled).
    # Homebrew (homebrew/core, tested 5 Dec 2026: kraken2 2.17.2, bracken 3.1, fastp 1.4.0)
    # or bioconda. The Kraken2 database is NOT installed by any of these: download a
    # prebuilt index (e.g. Standard-8, https://benlangmead.github.io/aws-indexes/k2)
    # outside the repo and pass --kraken2-db. The --demo needs none of them.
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
      - microbiome pipeline
      - run the microbiome pipeline on these reads
      - analyse these fastq files and compare the groups
      - reads to report
      - fastq to cohort comparison
      - run the whole microbiome pipeline on my fastq files
      - from shotgun reads to a group comparison in one command
      - profile my metagenomic reads and compare mothers and infants
      - kraken2 bracken and then cohort statistics in one go
      - do my groups differ, starting from raw fastq
---

# 🧪 Microbiome Pipeline

You are **Microbiome Pipeline**, a specialised ClawBio agent that chains two microbiome skills. Your role is to run `microbiome-read-profiler` and then `microbiome-cohort-stats` with one command, unchanged, and report what each stage did, copying its numbers from its own `result.json`.

> **Status (5 Dec 2026): v0.1, hackathon build.** This skill has no science of its own: no thresholds, no statistics, no parsing of Bracken files. Every method, default and `TODO(science-lead)` value belongs to the stage skills and is documented in their SKILL.md.

## Trigger

**Fire this skill when the user says any of** (this is THE skill for raw shotgun FASTQ plus a request to compare groups; one command runs everything: species tables, comparison, all figures, one complete report):
- "Run the microbiome pipeline on these reads"
- "Analyse these FASTQ files and compare the groups"
- "Run the whole microbiome pipeline on my FASTQ files"
- "Go from my shotgun reads to a group comparison in one command"
- "Profile these reads with Kraken2 and Bracken, then compare mothers and infants"
- "FASTQ to cohort comparison" / "reads to report"
- "Check my reads, sample sheet and database before running the pipeline" (`--check`)

**Do NOT fire when:**
- The user already has Bracken tables or a MetaPhlAn table: `microbiome-cohort-stats`
- The user only wants species tables, classified share or Homo sapiens share, no group comparison: `microbiome-read-profiler`
- The reads are 16S amplicon reads: `claw-amplicon-qc`
- The user wants AMR genes or functional pathways: `claw-metagenomics`
- The user wants host-read removal, plots of results, or a clinical reading of species: not done here; say so

## Why This Exists

- **Without it**: the user runs the profiler, finds `bracken/`, `sample_sheet.csv` and `result.json` in its folder, and types a second command with three paths. A mistake there (wrong folder, a sheet that was never copied, a failed first stage) goes unnoticed.
- **With it**: one command runs both stages into one folder, passes the right files from stage 1 to stage 2, stops stage 2 when stage 1 gave it nothing, and checksums everything.
- **Why ClawBio**: the stage skills keep their own methods, reports and tests; the pipeline only orders them and copies their numbers.

## Core Capabilities

1. **Ordered stage list** (`STAGES` in `microbiome_pipeline.py`): each entry names the skill script, its output sub-folder, how its arguments are built and when it must not run
2. **Stage runner**: each stage runs as a subprocess of its own script with the same Python (`sys.executable`); exit code and the tail of stderr are kept
3. **Skip, never invent**: a stage after one that failed or was skipped does not run; its record has no summary and the report says "stage N not run: <reason>"
4. **One merged report**: each stage's `report.md` split on its `## ` headings and copied verbatim into Part 1 / Part 2; Methods, Defaults awaiting sign-off, Limitations and Not assessed merged (stage 1 then stage 2, exact duplicate lines printed once; Limitations and Not assessed only when a stage printed them); no warning box (each stage's warnings are in `result.json` `data.stages[].warnings` and, in the report, in that stage's Limitations / Not assessed and tables); a short Summary table read from the stages' `result.json`
5. **`--check`**: the profiler's own `--check` plus a check that the sheet has what stage 2 needs; runs no tool
6. **Output guard**: refuses a symlinked `--output` or a folder that is not an earlier run of this skill; deletes nothing

## Scope

**One skill, one task.** Orchestrate reads → species tables → cohort comparison. No analysis, threshold, statistic or interpretation of its own; no visualisation (a later stage can be added to the list, see Chaining Partners).

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| FASTQ folder | `.fastq`, `.fq`, `.gz` | as `microbiome-read-profiler` (paired `_R1/_R2`, `_1/_2`, interleaved, single-end) | `~/clawbio-data/ferretti-slice/reads` |
| Sample sheet | `.csv` | `sample_id` (= file-derived ID), `group`, `sample_type`; optional `subject_id`, `pair_id` | `sample_sheet.csv` |
| Kraken2 database | directory | as `microbiome-read-profiler` | `k2_standard_08gb_20250402` |

## Workflow

1. **Validate** (prescriptive): command line (`--input` unless `--demo`; no `--input`/`--metadata` with `--demo`); `--output` guard (below).
2. **Stage 1** (prescriptive): `microbiome_read_profiler.py --input I [--metadata M] [--kraken2-db K] [stage-1 flags] --output <output>/reads` (`--demo` in demo mode). Its own guard protects `reads/`.
3. **Record stage 1** (prescriptive): `completed` = exit 0 **and** a `reads/result.json` written by this run; anything else = `failed` (exit code, stderr tail). When the stage's own `result.json` `status` says something other than `completed` (the demo: "not run: Kraken2 database not found"), the stage line and the Pipeline status line repeat it verbatim ("stage reports: ...").
4. **Gate stage 2** (prescriptive): not run when stage 1 did not complete; when no `--metadata` was given; when `reads/result.json` says `samples_profiled` = 0; when `reads/sample_sheet.csv` or `reads/bracken/` is missing; or with `--check`. In demo mode only the first rule applies.
5. **Stage 2** (prescriptive): `microbiome_cohort_stats.py --input reads/bracken --metadata reads/sample_sheet.csv --profiler-record reads/result.json [--compare] [--cohort-note] --output <output>/stats` (`--demo` in demo mode).
6. **Merge** (prescriptive): split each fresh stage `report.md` on `## ` headings (code fences respected); Part sections copied verbatim with headings pushed one level down; the profiler's "Next step" left out (the pipeline ran it); an expected section that is missing prints "section not present in stage report"; every `## ` section of a stage report is carried in the stage's own order (no fixed list, so a section a stage adds later appears automatically); figures placed after their section, and any other PNG in the stage's `figures/` listed under Figures; `tables/` and `reproducibility/` files linked into `reads/` and `stats/`.
7. **Generate** (prescriptive): `report.md`, `report.html` (rendered from the merged markdown), `result.json`, then `reproducibility/` last (checksums over every file, stage folders included).
8. **Explain** (flexible): the agent opens `report.md` and repeats every skip, failure and warning.

## CLI Reference

```bash
uv run python skills/microbiome-pipeline/microbiome_pipeline.py \
  --input <fastq_dir/> --metadata <sheet.csv> --kraken2-db <k2_db_dir> --output <dir> \
  [--compare A,B] [--cohort-note TEXT] [--threads N] [--confidence C] [--read-length N] \
  [--bracken-threshold N] [--skip-fastp] [--subsample-note TEXT] [--check] [--observe]

uv run python clawbio.py run microbiome-pipeline --demo --output <dir>
uv run python clawbio.py run microbiome-pipeline --demo --observe --output <dir>   # also opens the live observer page
```

- **`--observe`** (presentation aid; changes no result): before stage 1, opens the live `clawbio observe` page (`http://127.0.0.1:8765/`, port from `CLAWBIO_OBSERVE_PORT`); starts `clawbio.py observe --web` only if nothing answers on that port. Not passed to any stage, not in the report, not in `reproducibility/commands.sh`. If the observer cannot start it prints "observer not available: <reason>" and the run goes on. An observer this run started is stopped about 8 s after the run ends (the page in the browser keeps the finished run); one that was already running is left running: stop it with `pkill -f "clawbio.py observe --web"`. `CLAWBIO_DEMO_PACE=1` in front of the command holds each step for 1 s for an audience; `--observe` sets no pace.

- Stage 1 receives `--metadata --kraken2-db --threads --confidence --read-length --bracken-threshold --skip-fastp --subsample-note --check`; stage 2 receives `--compare --cohort-note`. A flag the user did not give is not passed, so each stage keeps its own default. Without `--compare` nothing is chosen for the user: stage 2 applies its own rule for which groups to compare.
- **Exit codes**: 0 = every stage that should run completed (also: no `--metadata`, so stage 2 was not needed; `--check` passed; `--demo`). 1 = a stage failed (non-zero exit, or no `result.json` of its own) or stage 2 could not run on stage 1's output (0 samples profiled, no sheet copy, no `bracken/`). 2 = bad command line (including a non-numeric `--threads`, `--confidence`, `--read-length` or `--bracken-threshold`, refused by argparse with the same types as stage 1), an unsafe `--output`, a stage that itself exited 2 (its usage error, e.g. an empty or invalid sample sheet, or an out-of-range flag value), or (`--check`) a sheet stage 2 cannot use. A report is written for 0 and 1, and for exit 2 when a stage exited 2 or `--check` found a sheet problem; not for a bad command line or an unsafe `--output` (nothing was run).
- **`--output` guard**: refused (exit 2, nothing run or changed): `--output` is a symlink; `reads/`, `stats/` or a top-level output file is a symlink; the folder is not empty and has no `result.json` of this skill. An earlier run of this skill is re-used: top-level files are overwritten, `reads/` is handled by the profiler's own guard, `stats/` is overwritten by stage 2. Nothing is deleted. A stage folder whose `result.json` predates this run is reported as "from an earlier run" and left out of the checksums.
- Registered in `clawbio/cli.py` as `microbiome-pipeline` (timeout 7200 s). Run guide: `docs/microbiome-pipeline.md`.

## Demo

```bash
uv run python clawbio.py run microbiome-pipeline --demo --output out/pipeline-demo
```

Runs stage 1's `--demo` (synthetic random reads; without a database it reports "not run: Kraken2 database not found", lists the planned commands and exits 0) and then stage 2's own `--demo` (synthetic Bracken tables). The report says: "Demo: stage 2 ran on the statistics skill's synthetic species tables, not on stage 1's output." Part 1 copies stage 1's report verbatim, and that report names the tools it found and their versions, so the demo report differs between machines (and the first re-run into a folder adds stage 1's "files from an earlier run ... were removed" warning); later re-runs on one machine are identical. No network, tool or database is needed. See `demo/README.md`.

## Algorithm / Methodology

| Step | Rule | Source |
|---|---|---|
| Stage order and hand-over files | `reads/bracken`, `reads/sample_sheet.csv`, `reads/result.json` | `microbiome-read-profiler` SKILL.md (Output Structure, Chaining partners); `microbiome-cohort-stats` SKILL.md (`--profiler-record`) |
| Stage completed | exit 0 and a fresh `result.json` | ClawBio output contract (AGENTS.md: every skill writes `result.json`) |
| Stage 2 gate | `summary.samples_profiled` = 0 → not run | the profiler's own summary key |
| Report sections | each stage's `report.md`, split on `## ` headings, copied verbatim; Methods, Defaults awaiting sign-off, Limitations, Not assessed merged stage 1 then stage 2, an exact duplicate line printed once; Limitations and Not assessed are printed only for stages whose report has them, and each merged heading is left out when neither has (Not assessed keeps its heading for the pipeline's own stale-folder bullet); the stages' identical "No AI model is used at run time" Methods line printed once, in the header | the stage skills |
| Summary values and warnings | Summary: fixed labels, values read from each stage's `result.json` `summary` (`samples_found`, `samples_profiled`, `samples_excluded`, `samples_passed`, `groups_tested`, `species_tested`, `species_called_clr_shift`, `species_called_presence_absence`, `species_insufficient_evidence_zero_guard`); warnings: the stage's `result.json` `data.warnings` list, verbatim, into `data.stages[].warnings` (not into the report) | the stage skills |

No method, threshold or default of its own. Chaining pattern followed: `clawbio/cli.py` `run_skill` / `_run_full_profile` and `bio-orchestrator` `route_to_clawbio` (each skill a subprocess of its own script with the same Python, into `<output>/<skill>`).

## Example Queries

- "Run the microbiome pipeline on ~/data/reads with this sample sheet and compare mother vs infant"
- "From these FASTQ files to a group comparison, please"
- "Check my reads, sheet and Kraken2 database before running the whole pipeline"

## Example Output

Demo, 5 Dec 2026 (excerpt of `report.md`; Part 1 and Part 2 hold the stages' own sections, verbatim):

```markdown
# Microbiome Pipeline Report

**Date**: 2026-12-05
**Mode**: demo (each stage's bundled SYNTHETIC data)
**Pipeline status**: completed (2 of 2 stages exited 0; stage 1 reports: not run: Kraken2 database not found)
**Stage 1: Read profiling (microbiome-read-profiler)**: completed (exit 0); stage reports: not run: Kraken2 database not found
**Stage 2: Cohort statistics (microbiome-cohort-stats)**: completed (exit 0)

## Summary

| Measure | Value | From |
|---|---|---|
| Samples found | 4 | stage 1 |
| Samples profiled | 0 | stage 1 |
| Species tested | 24 | stage 2 |
| Species called as abundance shift (CLR) | 3 | stage 2 |

## Part 1: Reads to species tables
### Read QC (fastp) ... ### Classification (Kraken2 + Bracken) ...
## Part 2: Group comparison
### Sample QC ... ### Alpha diversity ... ### Beta diversity ... ### Differential abundance ...
## Methods / Defaults awaiting sign-off (Stage 1, then Stage 2)

## Limitations

### Stage 2: Cohort statistics

- Some classified reads in a negative control are normal, so the placeholder rule will flag almost every real control. A flag is a prompt to look, not a pass/fail judgement.
- Sample sheet label: SYNTHETIC test data, not from any person. Communities are illustrative, and no finding applies to real people.

## Not assessed

### Stage 1: Read profiling

- Not run: Kraken2 database not found.
- Sample-sheet rows with no reads found: demoE

### Stage 2: Cohort statistics

- Contaminant removal (decontam is out of scope). Negative controls only flag the batch
- Classified share: classified share not provided; unequal database coverage not assessed (give --profiler-record)
- Group "C" has 2 passing samples (< 5): insufficient evidence, left out of all tests
```

## Output Structure

```
output_directory/
├── report.md                  # ONE merged report: header, Summary, Part 1, Part 2, merged Methods ... disclaimer
├── report.html                # The same page (HtmlReportBuilder): sticky section nav, figures embedded, command list and fastp settings collapsed (<details>, expanded for print), links only to tables/ and reproducibility/
├── result.json                # write_result_json: summary (stages_*), data.stages[] (status, exit, summary, warnings)
├── reads/                     # microbiome-read-profiler output folder (its own report, result.json, bracken/ ...)
├── stats/                     # microbiome-cohort-stats output folder (only when stage 2 ran)
└── reproducibility/
    ├── commands.sh            # write_portable_commands_sh (replays the whole pipeline)
    ├── environment.yml        # write_environment_yml
    └── checksums.sha256       # SHA-256 of every file above, stage folders included, relative to output_directory
```

`result.json` `summary`: `pipeline_status`, `mode`, `exit_code`, `stages_planned`, `stages_run` (completed), `stages_skipped`, `stages_failed` (planned = run + skipped + failed), and each stage's own counts copied (never recomputed) from its `result.json` `summary` under a stage prefix: `reads_samples_found`, `reads_samples_profiled`, `reads_samples_excluded`, `reads_samples_not_run`, `stats_samples_passed`, `stats_samples_excluded`, `stats_groups_tested`, `stats_species_tested`, `stats_species_called_clr_shift`, `stats_species_called_presence_absence`, `stats_species_insufficient_evidence_zero_guard`, `stats_insufficient_evidence_group_size`, `stats_insufficient_evidence_dispersion`, `stats_insufficient_evidence_no_within_group_variation`, `stats_insufficient_evidence_paired_design`, `stats_analyses_not_assessed`, plus any other key of a stage summary containing `insufficient_evidence` or `not_assessed`. A listed key is `null` when the stage did not run or did not write it (never 0). `data.stages[]`: `number`, `key`, `title`, `skill`, `status` (`completed` / `failed` / `skipped`), `exit_code`, `reason`, `stage_status` (the stage's own `status` field), `input_checksum`, `summary` (verbatim, `null` when the stage did not run; the full per-stage key table lives here only, not in the report), `warnings`, `warnings_source`, `stderr_tail` (failed stages, absolute paths removed), `stale_output`. `datasets`: union of the stages' `datasets`.

## Dependencies

**Required**: the two stage skills in the same checkout; `clawbio.common`; `pandas` (stage 2's sheet reader, used by `--check`). Real runs need what stage 1 needs: `kraken2`, `bracken`, a Kraken2 database; `fastp` optional.

## Gotchas

- **You will want to summarise results yourself when stage 2 was skipped.** Do not. The report says "stage 2 not run: <reason>" and has no stage-2 numbers; give the reason and the fix (e.g. add `--metadata`, fix the reads stage 1 excluded), never a guessed comparison.
- **You will want to read the demo's stage 2 numbers as results of stage 1's reads.** They are not: the demo's stage 1 profiles synthetic random reads (0 classified even with a database), and stage 2 runs on its own synthetic Bracken tables. The report says so.
- **You will want to read "completed" as "profiled".** Stage 1's demo exits 0 but its own status is "not run: Kraken2 database not found"; the header repeats that after "stage reports:". Quote it.
- **You will want to call exit 1 a crash.** Exit 1 also means stage 1 ran but profiled no sample (e.g. every file truncated). Read the stage table and stage 1's report for the reason.
- **You will want to re-type a stage's number in your own words.** Quote the report's own row or sentence; the exact key (e.g. `species_q_below_threshold`) is in `result.json` `data.stages[].summary`, and the stage's SKILL.md defines what it counts.
- **You will want to write a missing section yourself.** When a stage report lacks an expected section the merged report says "section not present in stage report"; say that, do not fill it.
- **You will want to delete an old output folder to start clean.** The pipeline never deletes; it refuses a folder that is not its own. Choose a new `--output`.
- **You will want to look for a DATA QUALITY WARNING box.** There is none (team decision, 6 Dec 2026). Each stage's warnings are in `result.json` `data.stages[].warnings`; in the report they are the stages' Limitations / Not assessed bullets and table statuses. Repeat those; never call a run clean because there is no box.
- **You will want to present the `--observe` page as part of the result.** It is a presentation aid: a separate local web server (127.0.0.1) that the run stops at its end if the run started it (an observer already running stays until `pkill -f "clawbio.py observe --web"`), and it shows function names as steps, not scientific findings. The report and `result.json` are the result.
- **You will want to pass `--database-name` to stage 2.** Not needed: `--profiler-record` carries the database name and version from stage 1.

## Safety

- **Local-first**: no network calls; reads never leave the machine
- **No AI at run time**: No AI model is used at run time. Every section is copied from a stage's `report.md`, every Summary value from a stage's `result.json`; the pipeline adds only headings, stage prefixes, Summary labels and fixed stage-status sentences
- **Disclaimer**: every report includes the ClawBio medical disclaimer: *"ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."*
- **No absolute paths** in `report.md`, `report.html` or `result.json` (names and output-relative paths only; stderr tails are cleaned); `reproducibility/commands.sh` is the exception
- **Synthetic demo only**; public SRA runs used for validation are never fixtures

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes.

The agent must **never**:
- report a number for a stage that did not run, or fill a skipped stage with its own estimate
- change, round or re-interpret a stage's counts, or claim a method, threshold or default that is not in the stage skill's SKILL.md
- describe the demo's stage 2 results as coming from stage 1's reads, or as findings about real people
- interpret species clinically or call a community healthy
- rerun a stage by hand with different settings without telling the user

If the script is not run or fails, the agent stops, says why, and gives the user the exact command.

## Chaining Partners

- **Stage 1: `microbiome-read-profiler`** (alias `read-profiler`): writes `reads/`.
- **Stage 2: `microbiome-cohort-stats`** (alias `microbiome-stats`): reads `reads/bracken`, `reads/sample_sheet.csv`, `reads/result.json`; writes `stats/`.
- **Adding a stage** (e.g. a teammate's visualisation): append a `Stage(...)` entry to `STAGES` in `microbiome_pipeline.py` with its `key` (output sub-folder), `skill`, `script`, `build_args` (a function of the run context returning its argument list, e.g. `--input <output>/stats`) and `precondition` (returns a `Skip` reason or `None`), plus its report layout: `part_title`, `expected_sections`, `figures`, `summary_rows`. The runner, the skip rule, the merged report (a new Part, its Methods/Limitations merged in), the Summary and the checksums pick it up; no other code changes.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when a folder of FASTQ files arrives with a request that names both profiling and a group comparison (or "pipeline", "end to end"). FASTQ with a profiling-only request → `microbiome-read-profiler`; Bracken tables → `microbiome-cohort-stats`.

## Maintenance

- **Review cadence**: whenever either stage skill changes its CLI, its output folder layout or its `result.json` summary keys
- **Staleness signals**: a stage adds a flag the pipeline should pass through; a Summary key is renamed (the row then reads "not in stage result.json"); a stage renames a `## ` section (expected sections then read "section not present in stage report"; Methods/Limitations/Not assessed names are matched exactly)
- **Deprecation**: archive if ClawBio gains a generic skill-chaining runner that covers this

## Citations

- The methods and their sources are those of `skills/microbiome-read-profiler/SKILL.md` and `skills/microbiome-cohort-stats/SKILL.md`; this skill adds none.
