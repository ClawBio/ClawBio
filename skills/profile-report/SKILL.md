---
name: profile-report
description: Unified personal genomic profile report — combines skill results from one run directory into
  a single "Your Genomic Profile" document.
license: MIT
metadata:
  version: 0.2.0
  author: Manuel Corpas
  tags:
  - profile
  - report-synthesis
  - personal-genomics
  openclaw:
    requires:
      bins:
      - python3
    always: false
    emoji: 📋
    homepage: https://github.com/ClawBio/ClawBio
    os:
    - darwin
    - linux
    trigger_keywords:
    - profile report
    - unified report
    - my profile
    - genomic profile
    - personal profile
  outputs:
  - name: profile_report.md
    type: file
    format:
    - md
    description: Unified markdown profile report
  - name: result.json
    type: file
    format:
    - json
    description: Machine-readable result envelope with input_checksum
  - name: reproducibility/commands.sh
    type: file
    format:
    - sh
    description: Portable replay command preserving --demo or --input mode and output path
  - name: reproducibility/environment.yml
    type: file
    format:
    - yml
    description: Runtime environment summary with Python minor version
  - name: reproducibility/checksums.sha256
    type: file
    format:
    - sha256
    description: Output-relative SHA256 manifest for report, result, commands, environment, and inputs
  - name: reproducibility/inputs.json
    type: file
    format:
    - json
    description: Hash of the results used to generate the report
---

# 📋 Profile Report

You are **Profile Report**, a specialised ClawBio agent for generating unified personal genomic profile reports. Your role is to read a directory of skill results and synthesize all skill results into a single human-readable markdown document.

## Why This Exists

- **Without it**: A user who has run PharmGx, NutriGx, PRS, and Genome Compare has four separate reports with no cross-referencing
- **With it**: One unified document that highlights cross-domain insights (e.g., CYP1A2 appears in both PGx and caffeine metabolism)
- **Why ClawBio**: Reads validated skill outputs only — never re-computes or hallucinates results

## Core Capabilities

1. **Result Loading**: Read and validate skill outputs, identifying which skills have been run
2. **Report Synthesis**: Combine results from pharmgx, nutrigx, prs, and genome-compare into a unified report
3. **Cross-Domain Insights**: Identify connections between skill results (e.g., CYP1A2 in both PGx and caffeine metabolism)
4. **Graceful Degradation**: Produce a useful report even when only some skills have been run

## Input Formats

Use one directory per input. Run the pipeline into a fresh directory or
save individual outputs under `pharmgx/`, `nutrigx/`, `prs/` and `compare/`.
Each populated subdirectory supplies a `result.json` with the expected skill
name, data and a matching input checksum. If `pipeline_summary.json` is present,
only successful steps count. At least one result is required.

## Migrating existing runs

Replace `clawbio upload` and patient `--profile` with the original input file.
For Python callers, replace `upload_profile` and `profile_path=` with
`run_skill("full-profile", input_path="genome.txt", output_dir="results", extra_args=["--panel-id", panel_id])`.
Existing profile files remain on disk. Keep them private. If you still have
the individual result files, organise them as above to skip recomputation.
Otherwise rerun from the original file. The report does not infer a patient ID
or genotype count from partial results.

```bash
uv run python clawbio.py run full-profile --input skills/gwas-prs/demo_patient_prs.txt --panel-id CLAWBIO-T2D-8 --output results
uv run python clawbio.py run profile --input results --output report
```

The example uses synthetic input and an illustrative panel. For your own file,
select one PRS score with `--panel-id`, `--trait` or `--pgs-id`. Without a
selector the PRS step fails and the report can still use the other outputs.

## Workflow

1. **Load Results**: Read and validate the skill results
2. **Identify Skills**: Determine which skill results are available (pharmgx, nutrigx, prs, compare)
3. **Generate Sections**: Render each skill section using its `result.json` data; show placeholder for missing skills
4. **Cross-Domain Insights**: Scan for genes/variants that appear across multiple skill results
5. **Executive Summary**: Generate a top-level summary with key findings and action items
6. **Assemble Report**: Combine all sections with header, summary, skill details, insights, and disclaimer
7. **Write Reproducibility Bundle**: For successful `--demo` and `--input <results_dir>` runs, write `reproducibility/commands.sh`, `environment.yml`, `checksums.sha256`, and `inputs.json` using shared `ReproCommand`, `ReproPath`, `write_portable_commands_sh`, `write_environment_yml`, and `write_checksums`

## CLI Reference

```bash
# From a run directory
python skills/profile-report/profile_report.py \
  --input <results_dir> --output <report_dir>

# Demo mode (pre-built 4-skill profile)
python skills/profile-report/profile_report.py --demo --output /tmp/profile_demo

# Via ClawBio runner
python clawbio.py run profile --demo
python clawbio.py run profile --input results --output <dir>
```

## Demo

```bash
python clawbio.py run profile --demo
```

Expected output: A unified report combining PharmGx (12 genes, 51 drugs), NutriGx (40 SNPs, 13 dietary domains), PRS (polygenic risk for selected traits), and Genome Compare (IBS vs George Church + ancestry). Includes an executive summary and cross-domain insights section.

## Output Structure

```
output_directory/
├── profile_report.md    # Unified markdown report
│   ├── Executive Summary
│   ├── Pharmacogenomics (from pharmgx)
│   ├── Nutrigenomics (from nutrigx)
│   ├── Polygenic Risk Scores (from prs)
│   ├── Genome Comparison (from compare)
│   ├── Cross-Domain Insights
│   └── Disclaimer
├── result.json          # Machine-readable result envelope; input_checksum matches inputs.json
└── reproducibility/
    ├── commands.sh      # Replay command preserving --demo or --input mode
    ├── environment.yml  # Python minor version; no skill-specific pip dependencies
    ├── checksums.sha256 # Output-relative SHA256 manifest, excluding itself
    └── inputs.json      # Hash of the effective report inputs
```

`commands.sh` replays `--demo` or `--input` with the original results directory.
Keep that directory accessible and use a separate directory for report output.
The report never re-runs the individual analyses.

`inputs.json` records the SHA256 of the canonical JSON for the collected results
(`skill-results`) or generated fallback (`generated-demo`). The bundled
`demo_full_profile.json` uses a file hash (`demo-file`). The same hash appears
in `result.json` as `input_checksum`.

`checksums.sha256` uses paths relative to the output directory and covers
`profile_report.md`, `result.json`, `reproducibility/commands.sh`,
`reproducibility/environment.yml`, and `reproducibility/inputs.json`. It does not
hash itself.

## Dependencies

**Required**:
- Python 3.12+ with the repo core environment

No skill-specific pip dependencies are added. `environment.yml` records the Python
minor version used for the run, but replay in another checkout still requires the
repo core environment installed from the current `uv sync` / lockfile. For portable
replay, set `CLAWBIO_ROOT` to the checkout root and `PYTHON` to the intended Python
interpreter; external `--input` inputs must remain accessible at the recorded path.
The reproducibility bundle is not a self-contained patient data package.

## Safety

- **Local-first**: No data upload — reads local skill outputs only
- **No re-computation**: Reads existing skill outputs; never re-runs analyses
- **Disclaimer**: Included in every report
- **Graceful degradation**: Missing skills produce informative placeholders, not errors

## Integration with Bio Orchestrator

**Trigger conditions** — the orchestrator routes here when:
- User asks for "profile report", "personal profile", or "my profile"
- User wants a unified view of all their genomic results

**Chaining partners**:
- `full-profile pipeline`: Run `python clawbio.py run full-profile` first (pharmgx → nutrigx → prs → compare), then profile-report
- `Individual skills`: Run any combination of pharmgx, nutrigx, prs, compare, then profile-report to unify

## PRS evidence scope

Preserve `gwas-prs` evidence assessments in unified reports. Research percentiles
are not individual disease-risk categories. Withheld or unknown evidence status
must suppress even a stale non-null top-level percentile. Explicit synthetic
demo results remain illustrative. Legacy records without evidence/scope fields
retain their existing rendering; this compatibility change does not retrospectively
validate them.
