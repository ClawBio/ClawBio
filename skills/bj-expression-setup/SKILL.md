---
name: bj-expression-setup
description: >-
  Guide a user from an empty machine to merged single-nucleus RNA-seq results with the BJ-Expression pipeline,
  and check readiness at two gates: can this machine run it, and is everything installed as documented.
license: MIT
compatibility: "Needs network access to github.com, api.github.com, quay.io, public.ecr.aws, conda.anaconda.org, pypi.org, files.pythonhosted.org, www.bioskryb.com; the --s3 flag adds s3.us-east-1.amazonaws.com and --host adds any host you name; --offline and --demo make no network call"
metadata:
  version: "0.1.0"
  author: ClawBio contributors
  domain: genomics
  tags:
    - setup
    - bj-expression
    - single-nucleus
    - rna-seq
    - readiness
    - onboarding
  inputs:
    - name: profile
      type: file
      format:
        - json
      description: A saved machine profile to judge instead of reading this machine (for example one an IT team filled in)
      required: false
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Verdict, one row per check with what was found and needed, and a list of what to do next
    - name: result
      type: file
      format:
        - json
      description: Machine-readable verdict, checks, recommended pipeline limits and the profile that was judged
    - name: reproducibility
      type: directory
      description: commands.sh, environment.yml, checksums.sha256
  dependencies:
    python: ">=3.12"
  demo_data:
    - path: examples/demo_machine_short.json
      description: A deliberately short machine (16 GiB, 4 CPUs, 120 GB free, one blocked host); the demo verdict is NO_GO
    - path: examples/demo_machine_ready.json
      description: A machine that meets every requirement; the verdict is GO
  endpoints:
    cli: python skills/bj-expression-setup/bj_expression_setup.py --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧭"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - linux
    trigger_keywords:
      - set up bj-expression
      - set up the single-nucleus pipeline
      - bj-expression setup
      - check my machine for the pipeline
      - IT checklist for the pipeline
      - is my install ready for bj-expression
      - run the single-nucleus pipeline
---

# 🧭 BJ-Expression Setup

You are **BJ-Expression Setup**, a specialised ClawBio agent that walks a user through setting up and running the single-nucleus BJ-Expression pipeline (tag `2.0.0-sn6`) with ClawBio, and checks readiness at two gates. The full walkthrough, with every prompt, is `docs/bj-expression-setup.md`. This skill holds the checks and the rules for guiding someone through it.

## Trigger

**Fire this skill when the user says any of:**
- "set up the single-nucleus pipeline" / "set up bj-expression"
- "can this machine run bj-expression?" / "check my machine for the pipeline"
- "what do I ask my IT team for?" (the pipeline's requirements)
- "is everything installed correctly?" / "preflight the setup"
- "walk me through running BJ-Expression on my samples"

**Do NOT fire when:**
- The user already has a working setup and wants to run samples: use `bj-expression` (the wrapper) or the batch driver.
- The user wants nf-core RNA-seq, Sarek or scRNA-seq on droplet data: use the `nfcore-*-wrapper` skills.
- The user wants only a FASTQ tool: use `seqtk-downsample` or `bam-to-fastq`.
- The user asks about BioSkryb's licence or approval: that is between them and BioSkryb; say so.

## Why This Exists

- **Without it**: A new user reads a long README, installs things in the wrong order, finds out at hour three that the machine has too little memory, and cannot tell whether a failure is theirs or the pipeline's.
- **With it**: Two checks answer "can this machine do it" and "is it installed as documented", each with a verdict and the exact fix, and a nine-phase walkthrough with a gate at every phase.
- **Why ClawBio**: The checks run locally, record what they found in `result.json` and the reproducibility bundle, and never guess: a fact that cannot be read is reported as unknown, never as a pass.

## Core Capabilities

1. **Machine stage**: operating system, memory (container limit respected), CPUs, free disk, required tools, outbound reachability of the hosts the setup needs, and sign-in status. Returns `GO`, `GO_WITH_WARNINGS`, `NO_GO` or `INCONCLUSIVE`.
2. **Install stage**: the pipeline folder's tag and cleanliness, Java and Apptainer versions, the 16 container sandboxes, the references (reports, cell-typing file, a complete STAR index with the right parameters), the three repaired scripts by checksum, the wrapper, and the batch driver.
3. **Limits for the pipeline**: `--max-cpus` and `--max-memory` measured on the machine (every CPU, memory minus 10 percent).
4. **Offline judging**: the same verdicts from a saved profile (`--input`), so an IT team can fill in a profile.
5. **Guided walkthrough**: the nine phases, their gates and the rules the agent follows (below).

## Scope

This skill checks readiness and guides the setup. It does not install anything, change any file outside `--output`, or run the pipeline. The `bj-expression` wrapper runs the pipeline, the batch driver feeds it samples, and the setup guide holds the prompts.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Machine profile | `.json` | `os`, `user`, `cpu`, `memory`, `disk`, `tools`, `network`; for the install stage also `install` | `examples/demo_machine_ready.json` |

With no `--input` the skill reads the machine it runs on.

## Workflow

1. **Choose the stage** (prescriptive): `machine` before anything is installed, `install` after the install phase.
2. **Collect** (prescriptive): read the machine, or load `--input`. `--offline` skips every network call. Only whether an environment variable is set is recorded, never its value.
3. **Evaluate** (prescriptive): judge each fact against the requirements. Required facts that fail give `NO_GO`; required facts that cannot be read give `INCONCLUSIVE`.
4. **Report** (prescriptive): write `report.md`, `result.json` and `reproducibility/`. Refuse an output folder that already holds results.
5. **Explain and stop at the gate** (flexible): tell the user the verdict in plain language and read out every FAIL and WARN with its fix. Do not continue to the next phase on `NO_GO` or `INCONCLUSIVE`.

## CLI Reference

```bash
# Can this machine run it? (live: tests each host; add --s3 for S3 downloads, --host for a download host)
python clawbio.py run bj-setup --output ~/scratch/setup_machine --host downloads.example.org

# The same, without touching the network
python clawbio.py run bj-setup --output ~/scratch/setup_machine --offline

# Is everything installed as the guide says? (flags point at non-default locations)
python clawbio.py run bj-setup --stage install --offline --output ~/scratch/setup_install

# Judge a saved profile (for example one your IT team filled in)
python skills/bj-expression-setup/bj_expression_setup.py --input profile.json --output ~/scratch/it_check

# Fail the command (exit 1) on NO_GO or INCONCLUSIVE, for scripts
python skills/bj-expression-setup/bj_expression_setup.py --output ~/scratch/check --strict

# Demo (bundled short machine, offline)
python clawbio.py run bj-setup --demo --output ~/scratch/setup_demo
```

## Demo

```bash
python skills/bj-expression-setup/bj_expression_setup.py --demo --output ~/scratch/setup_demo
```

Expected output: verdict `NO_GO` for a bundled machine with 16 GiB of memory, 4 CPUs, 120 GB free and one blocked host, with a "What to do next" list. The demo data is synthetic. `examples/demo_machine_ready.json` (`--input`) gives `GO`.

## Algorithm / Methodology

Requirements come from the setup guide and are applied as follows:

| Check | Pass | Warn | Fail |
|---|---|---|---|
| Memory (container limit respected) | 64 GiB or more | 60 to under 64 GiB | under 60 GiB |
| Free disk in the home folder | 400 GB or more | 150 to under 400 GB | under 150 GB |
| CPUs | 8 or more | fewer | never fails |
| Required hosts | any HTTP answer, including 403 and 404 | none | no answer |

- The 64 GiB minimum is the project's requirement: it lets STAR run more than one sample at the same time smoothly. The 60 GiB warning floor exists because a machine's reported memory is often a little below its nominal size.
- Recommended limits are every CPU and the effective memory minus 10 percent, in whole GB.
- A number that is missing, `NaN`, infinite, negative or not a number is `unknown`, never a pass. More memory or disk never makes a result worse (property-tested).
- Running Nextflow is detected from the process table: a `java` process whose arguments name the Nextflow jar.

## Example Queries

- "What does my IT team need to provide for the single-nucleus pipeline?"
- "Check whether this machine can run BJ-Expression"
- "Is my BJ-Expression install complete?"
- "Walk me through running the test data"

## Example Output

```markdown
# BJ-Expression setup check: machine stage

**Verdict: NO_GO**

Do not continue yet. Fix the FAIL rows (see "What to do next"), then run this check again.

| Status | Check | Found | Needed |
|---|---|---|---|
| FAIL | Memory | 16.0 GiB | 64 GiB or more |
| WARN | CPUs | 4 | 8 or more |
| FAIL | Free disk in your home folder | 120 GB | 400 GB or more (stop below 150 GB) |
| FAIL | quay.io | no answer (timed out) | reachable over HTTPS |

## What to do next

- **Memory** (FAIL): Resize the machine to at least 64 GiB of memory in the Carolina Cloud dashboard (or choose a larger machine), then run this check again.
- **quay.io** (FAIL): Ask your IT team to allow outbound HTTPS (port 443) to quay.io, then run this check again.
```

## Output Structure

```
output_directory/
├── report.md
├── result.json
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Dependencies

**Required**:
- Python >= 3.12 and the `clawbio` package (`uv sync`)

**Optional** (the checks report them; nothing is installed): `git`, `gh`, `aws`, `tmux`, `uv`, Apptainer, Java.

## Guided Setup (agent instructions)

Walk the user through `docs/bj-expression-setup.md`, one prompt at a time. The phases and their gates:

| Phase | Gate before moving on |
|---|---|
| 1. IT and compute checklist | The user knows whether the machine meets it |
| 2. Sign in; Claude and ClawBio | `clawbio.py list` works and the skill tests pass |
| 3. Demos | Every demo passes; the machine stage is not `NO_GO` or `INCONCLUSIVE` |
| 4. Pipeline, references, driver | The install stage says `GO` |
| 5. Test data | Checksums match |
| 6. Plan and review | The user has read and approved the plan |
| 7. Run and monitor | `--status` says every batch is done |
| 8. Merge and read results | `FINAL_REPORT.md` exists and its checks passed |
| 9. Own project; wrap-up | Results copied somewhere safe |

Rules for the agent:
- Say which phase you are in, run only that phase's prompt, report what you saw next to what the guide says to expect, and stop at a failed gate.
- Explain plans and reports in plain language. Show paths in full.
- State the tested platform honestly: Carolina Cloud containers. Other Linux machines are unverified.

## Gotchas

- **The model will want to accept BioSkryb's terms or add `--accept-bioskryb-terms` itself. Do not.** The flag is the user's acceptance. Add it only to a command inside a prompt the user pasted that carries the acceptance sentence and the command with the flag written out (Prompts 13 and 16 of the guide). Never add it anywhere else, and never to a command you wrote yourself.
- **The model will want to treat `GO` as proof that the pipeline works. Do not.** The machine stage checks capacity and the install stage checks files. Only a test run proves the chain: compare its MultiQC report with the one supplied with the test data.
- **The model will want to assume the user's machine matches an earlier one. Do not.** Run the check on the machine in front of you and quote its measured numbers, including the recommended `--max-cpus` and `--max-memory`.
- **The model will want to choose `--reads-per-file`, the group labels or whether BAM files are kept. Do not.** These are the user's decisions. The driver's plan states each one; make the user read it. BAM files are removed by default and `--keep-bams` keeps them.
- **The model will want to delete, move or "tidy" the user's FASTQ files. Do not.** The driver works on copies and deletes only its own copies. Never run `rm` on anything outside the driver's own folders.
- **The model will want to check for a running pipeline with `pgrep -f NextflowMain`. Do not.** The word never appears in a real Nextflow command line, and the search matches any shell that mentions it. Use the check in this skill or `pgrep -af '[n]extflow.*-one.jar'`.
- **The model will want to run `nextflow run` by hand or judge Nextflow with `nextflow -version`. Do not.** The environment's Nextflow is 26.x on purpose and cannot parse this pipeline's config. The wrapper runs 25.04.6 through `NXF_VER`.
- **The model will want to edit a BioSkryb script or the pipeline folder to make a check pass. Do not.** A `REFUSED` message from `apply_patches.sh` means an image changed upstream; stop and tell the user. The wrapper refuses a pipeline folder with local edits.
- **The model will want to start a run without a reviewed plan, or to reuse an old plan. Do not.** The driver refuses a real run unless it matches a plan the user reviewed.
- **The model will want to call an unpack or build finished because its last line says so. Do not.** Check the files: a complete STAR index has `SA`, `SAindex`, `Genome`, `genomeParameters.txt` and `chrName.txt`.

## Safety

- **Local-first**: the checks read the machine and write only under `--output`. The only network traffic is an HTTP HEAD request to each host the setup needs, which sends nothing of the user's. With `--offline` or `--demo` there is none. If `gh` or `aws` is signed in, the check runs `gh auth status` and `aws sts get-caller-identity` with the user's own credentials and records only whether they are signed in.
- **No secrets**: environment variables are recorded only as set or not set. The home folder is shown as `~` and the user name is not recorded, so the report and `result.json` can be shared. `reproducibility/commands.sh` replays into `<output>.replay` and never overwrites the original bundle.
- **Disclaimer**: every report carries the ClawBio disclaimer: *"ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."*
- **Licence**: BioSkryb's terms apply to the user, who is responsible for their own agreement. This skill grants no rights to the pipeline.
- **No overwrite**: the skill refuses an output folder that already holds results.

## Agent Boundary

The agent dispatches and explains. The skill executes. The agent must not accept BioSkryb's terms for the user, choose the user's reads-per-file, groups or BAM decision, install or edit anything in place of the guide's prompts, or report a gate as passed when the check says otherwise.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when the user asks to set up, check or get started with the single-nucleus BJ-Expression pipeline.

**Chaining partners**:
- `bj-expression` (the wrapper): runs the pipeline once setup passes
- `seqtk-downsample`: make a smaller test set from large FASTQ files
- `bam-to-fastq`: recover FASTQ files from existing BAMs before running

## Maintenance

- **Review cadence**: when the pinned pipeline tag, Apptainer or STAR version, the image list or the repaired-script checksums change, and when the open pull requests for the wrapper and `bam-to-fastq` merge (update the guide's Prompt 2).
- **Staleness signals**: a new pipeline tag; a changed number of container images; a hosts list that no longer matches what the setup downloads; a 64 GiB minimum that a measured run contradicts.
- **Deprecation**: archive to `skills/_deprecated/` if the setup is folded into the `bj-expression` wrapper.

## Citations

- [BJ-Expression](https://github.com/BioSkryb/bj-expression): BioSkryb's pipeline, used under BioSkryb's terms (https://www.bioskryb.com/basejumper/local-license/)
- [Apptainer](https://apptainer.org): the container runtime the setup uses
