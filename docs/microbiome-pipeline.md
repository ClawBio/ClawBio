# Run guide: microbiome-pipeline

One command from shotgun metagenomic FASTQ reads to a cohort comparison. The pipeline runs two
skills, unchanged, one after the other, each into its own folder:

1. `microbiome-read-profiler` → `<output>/reads/` (fastp, Kraken2, Bracken;
   [run guide](microbiome-read-profiler.md))
2. `microbiome-cohort-stats` → `<output>/stats/`, on stage 1's `bracken/`, `sample_sheet.csv`
   and `result.json` ([run guide](microbiome-cohort-stats.md))

The pipeline adds no science. It writes ONE complete report (`report.md` and a single-page
`report.html` with the figures embedded): header, a short Summary, Part 1 (the
read profiler's sections), Part 2 (the cohort statistics sections), then merged Methods, Defaults
awaiting sign-off, Limitations and Not assessed (these two only when a stage's run triggered a
bullet, or the pipeline found a stale stage folder). There is no warning box: each stage's warnings are
in `result.json` (`data.stages[].warnings`), and the report shows them as the stages' Limitations /
Not assessed bullets and table statuses. In `report.html` the command list and the fastp settings
table are collapsed (click to show; printed in full); `report.md` keeps everything in full. Every section is copied verbatim from a stage's
report; every Summary value is read from a stage's `result.json`. Rules and limits:
[`skills/microbiome-pipeline/SKILL.md`](../skills/microbiome-pipeline/SKILL.md).

Paste the commands one line at a time, inside the `ClawBio` folder after `uv sync`. They work in
zsh (the macOS default) and bash.

## 1. Demo (no tools, no database, about 10 seconds)

```bash
mpl() { uv run python clawbio.py run microbiome-pipeline "$@"; }
mpl --demo --output out/mpl-demo
```

Then open `out/mpl-demo/report.html` in a browser (one page, section links at the top).
Stage 1 runs on the profiler's SYNTHETIC random reads and, without a database, lists the commands
it would run. Stage 2 runs on the statistics
skill's own SYNTHETIC species tables, **not** on stage 1's output; the report says so.

## 2. Tools and database

As for the read profiler: `kraken2` and `bracken` (and optionally `fastp`), plus a Kraken2
database such as Standard-8 outside the repository. See sections 2 and 3 of the
[read-profiler guide](microbiome-read-profiler.md).

## 3. Check first, then run

The example uses the team's slice of 12 published stool metagenomes (6 mothers and their infants,
Ferretti et al. 2018, SRA PRJNA352475, first 200,000 read pairs per run); point `D` at your own
folder and sheet instead. The sheet format is in the read-profiler guide, section 4.

```bash
K2=~/clawbio-db/k2_standard_08gb_20250402
D=~/clawbio-data/ferretti-slice
I=$D/reads; M=$D/sample_sheet.csv
F=(--kraken2-db $K2 --compare mother,infant --threads 8)
mpl --input $I --metadata $M "${F[@]}" --check --output out/mpl-check
```

`--check` runs the profiler's own check (files, sheet, tools, database, planned commands) and
reads the sheet with stage 2's reader; no tool runs. The real run (about 2 minutes here):

```bash
N="first 200,000 read pairs per run (fastq-dump -X 200000)"
C="Public research data, SRA PRJNA352475 (Ferretti et al. 2018); validation only"
O=out/mpl-run
mpl --input $I --metadata $M "${F[@]}" --subsample-note "$N" --cohort-note "$C" --output $O
```

Stage 1 receives `--metadata --kraken2-db --threads --confidence --read-length
--bracken-threshold --skip-fastp --subsample-note --check`; stage 2 receives `--compare
--cohort-note`. Flags you do not give are not passed, so each stage keeps its own default.

## 4. Presenting it live

Add `--observe` to open the live `clawbio observe` page (http://127.0.0.1:8765/) next to the run.
It is a presentation aid and changes no result; the page is a separate local web server that keeps
running after the run. Put `CLAWBIO_DEMO_PACE=1` in front to hold each step for 1 s for an audience
(without it no pace is set).

```bash
CLAWBIO_DEMO_PACE=1 uv run python clawbio.py run microbiome-pipeline --demo --observe --output out/mpl-live
CLAWBIO_DEMO_PACE=1 uv run python clawbio.py run microbiome-pipeline --input $I --metadata $M "${F[@]}" --observe --output $O
```

The run stops an observer it started about 8 s after it ends; the page keeps the finished run. An observer you started yourself keeps running: stop it with `pkill -f "clawbio.py observe --web"`. Another port: `CLAWBIO_OBSERVE_PORT=8799`.

## 5. What the pipeline reports

| Status | Meaning |
|---|---|
| `completed` | the stage exited 0 and wrote its own `result.json` in this run; if that file's own `status` says something else (the demo's stage 1: "not run: Kraken2 database not found"), it follows verbatim as "stage reports: ...", on the stage line and the Pipeline status line |
| `failed` | the stage exited non-zero, or wrote no `result.json`; the stderr tail is shown |
| `not run: <reason>` | the stage did not run: its Part is one line with the reason, and the Summary has no row from it |

Stage 2 does not run when stage 1 failed, when no `--metadata` was given, when stage 1 profiled no
sample (e.g. every FASTQ truncated), or with `--check`.

Exit codes: 0 = every stage that should run completed (also: no sheet, so stage 2 was not needed);
1 = a stage failed or stage 2 could not run on stage 1's output; 2 = bad command line (e.g.
`--threads abc`), an unsafe `--output` (a symlink, or a folder that is not an earlier run of this
skill), a stage that itself exited 2 (e.g. an empty sample sheet), or a sheet stage 2 cannot use
(`--check`). A report is written for exit 2 only when a stage exited 2 or `--check` found the problem. The pipeline never deletes anything; choose a new `--output` if refused.

The folders `reads/` and `stats/` keep each stage's own output (its report, `result.json`, tables,
figures and `reproducibility/`), so each stage can be replayed alone. `result.json` `summary`:
`stages_planned`, `stages_run`, `stages_skipped`, `stages_failed`, `exit_code`, `pipeline_status`, and
the stages' own counts copied under a stage prefix (`reads_samples_profiled`, `stats_samples_passed`,
`stats_species_insufficient_evidence_zero_guard`, `stats_insufficient_evidence_group_size`, ...;
`null` when the stage did not run or did not write the key). Each stage's full summary (every key) is
under `data.stages[].summary`.

ClawBio is a research and educational tool. It is not a medical device and does not provide
clinical diagnoses. Consult a healthcare professional before making any medical decisions.
