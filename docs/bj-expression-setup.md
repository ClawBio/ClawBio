# Single-nucleus RNA-seq with ClawBio: setup and run guide

This guide takes you from an empty machine to merged single-nucleus RNA-seq results, using Claude Code and
ClawBio. You paste short prompts into Claude Code, one at a time. Each prompt says what to do and what to
check, and each phase ends with a gate: a thing that must be true before you continue.

The pipeline is BioSkryb's BJ-Expression 2.0.0, modified for single-nucleus data (one nucleus per FASTQ pair)
and pinned at tag `2.0.0-sn6`. ClawBio's `bj-expression` wrapper runs it, a batch driver feeds it your
samples, and the `bj-expression-setup` skill checks each step. A five-sample test set, with FASTQ and BAM
files as the input check and a MultiQC report as the output check, lets you check the whole chain before you use
your own data.

**Tested platform.** Every step was tested on a Carolina Cloud container (Linux, no Docker, no systemd). Other
Linux machines are unverified: the container steps (Apptainer sandboxes) may differ there.

**Pull requests under review.** Two skills used here, the `bj-expression` wrapper and `bam-to-fastq`, and the
`bj-expression-setup` skill itself, are open pull requests on the ClawBio repository that are being tested and
reviewed. Prompt 2 fetches the first two from ClawBio as they stand on the day you run it, so the code can change
before it is merged. For the setup skill it offers the pull request or the feature branch it comes from. This guide always passes the pipeline tag and every path explicitly, so its commands
stay valid when a pull request is updated. If a prompt reports something different from what this guide
describes, note the commit hashes Prompt 2 prints and tell the maintainers.

## Before you begin

### Licence and access: your responsibility

The pipeline is BioSkryb software, licensed for internal research use only
(https://www.bioskryb.com/basejumper/local-license/). Section 2.5 of those terms restricts copying and
modifying the software, giving third parties access to it, and publishing benchmarks. **This guide grants you
no rights.** You are responsible for your own licence agreement with BioSkryb, and the pipeline files go only to
people who already have BioSkryb's approval.

To get access:

1. Read BioSkryb's terms and obtain BioSkryb's approval for your use.
2. Download the files listed in the tables below.

| Item | What it is | Download |
|---|---|---|
| `bj-expression-intronic-2.0.0-sn6.zip` | The pipeline build: a git repository with the tag `2.0.0-sn6` checked out, in a folder named `bj-expression-2.0.0-sn6` | https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/bj-expression-intronic-2.0.0-sn6.zip |
| `NucleiExpresionSkill.References.tar.gz` | About 41 GB: GRCh38 references with indexes already built, the cell-typing reference and the housekeeping genes. It unpacks to `GenomeReferences/`. | https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/NucleiExpresionSkill.References.tar.gz |
| `ResolveOME_v2.1-RNA.tar.gz` | The five-sample test data (about 228 MB). The data is also available from BioSkryb's BaseJumper platform (see Phase 5). | https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/ResolveOME_v2.1-RNA.tar.gz |
| `bj-expression-patches-main.zip` | The repaired container scripts and their installer. It unpacks to `bj-expression-patches-main`, which Prompt 8 renames to `bj-expression-patches`. | https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/bj-expression-patches-main.zip |
| `bj-expression-driver-main.zip` | The batch driver. It unpacks to `bj-expression-driver-main`, which Prompt 9 renames to `driver`. | https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/bj-expression-driver-main.zip |

Checksums for the downloads (Prompts 6, 7 and 11 check them):

| File | Size in bytes | SHA-256 | MD5 |
|---|---|---|---|
| `bj-expression-intronic-2.0.0-sn6.zip` | 255,260 | `3007fce7ea794fd731b970b15660e93358f400e0bcb8e10dbee2d0da5e924893` | `3291e4f710893b17c9bc0d94b4f2f888` |
| `NucleiExpresionSkill.References.tar.gz` | 41,463,756,800 | `26cad654a400811db22c1b7df152d758c180611cd2ef469c84b3f8154ed6bb0e` | `a0e75c235c2117a7f2fe46ba5bb2a63b` |
| `bj-expression-patches-main.zip` | 19,052 | `2de0deaeea14c45dedc10d444c4d38b3fd1b7fd8ebf55f3daaecb8e37bf025e8` | `71d018cadef097ff473397c2beba4d88` |
| `bj-expression-driver-main.zip` | 59,284 | `aa89e6ac006fbe72f0c30550423b5da83f2ab2b68ea5c6592e4e6c05e6670c2d` | `7e0eede32dd42bc43529604222d3bbf5` |
| `ResolveOME_v2.1-RNA.tar.gz` | 227,563,520 | `412e4522f32916599bc28865883f58927bd68c20a73884abca524c880bf48eff` | `6b5e2d6999b0925eb8b39bfda60d554e` |

### How to use the prompts

- Open Claude Code in your home folder and paste one prompt at a time. Wait for it to finish and compare
  Claude's report with **You should see**. If it differs, stop and paste the problem back before going on.
- Replace every `<placeholder>` before you paste.
- Lines that start with `!` run in your own terminal session, so passwords and logins stay out of the chat.
- Claude Code asks permission before it runs commands. Read what it asks to run. Approve commands that match
  the prompt you pasted, and decline anything that does not.
- Two prompts (13 and 16) start a run. They carry an acceptance sentence and the command with
  `--accept-bioskryb-terms` written out. **Submitting such a prompt is your acceptance of BioSkryb's terms.**
  Claude runs that command as written, and adds the flag nowhere else.
- Your sequencing data stays on your machine. Nothing in this guide uploads it. The pipeline's own container
  images are pulled from public registries.

### The nine phases

| Phase | What you do | Prompts | Gate before you continue |
|---|---|---|---|
| 1 | Check compute with your IT team | none | IT confirms the checklist |
| 2 | Sign in; set up Claude and ClawBio | 1 to 3 | ClawBio lists its skills and its tests pass |
| 3 | Run the demos | 4 | Every demo passes and the setup check says GO |
| 4 | Install the pipeline, references and driver | 5 to 10 | The install check says GO |
| 5 | Get the test data | 11 | Checksums match |
| 6 | Write the plan and review it | 12 | You have read and approved the plan |
| 7 | Run and monitor | 13 to 14 | Every batch is done |
| 8 | Merge and read the results | 15 | `FINAL_REPORT.md` exists and the checks it lists passed |
| 9 | Your own project; wrap up | 16 to 17 | Results copied somewhere safe |

Phases 6 to 8 are the loop you repeat for each project: plan, run, merge.

---

## Phase 1: Check compute with your IT team

Nothing is installed yet. Give this checklist to whoever manages your machine, and keep their answers.

| Need | Value | Why |
|---|---|---|
| Operating system | Linux (tested: a Carolina Cloud container) | The pipeline runs through Apptainer sandboxes |
| Memory | **64 GiB or more** | The minimum that lets STAR run more than one sample at the same time smoothly. Running out of memory restarts a container. |
| CPUs | 8 or more recommended | Fewer CPUs run fewer samples at once and take longer |
| Free disk in your home folder | 400 GB or more recommended (stop below 150 GB) | References about 39 GB unpacked, container images about 22 GB, each run tens of GB |
| Home folder | Writable, and the only place data may live | The pipeline's containers see only the home folder |
| Outbound HTTPS (port 443) to | `github.com`, `api.github.com`, `quay.io`, `public.ecr.aws`, `conda.anaconda.org`, `pypi.org`, `files.pythonhosted.org`, `www.bioskryb.com`, `aeneas-public.s3.us-east-1.amazonaws.com` (the download host), and `s3.us-east-1.amazonaws.com` if you will download from S3 | Package installs, container images, downloads and the repositories |
| Inbound ports | None | Nothing is served from the machine |
| Docker | Not needed | The pipeline uses Apptainer |

On a Carolina Cloud container you resize memory, CPUs and disk yourself in the dashboard. Phase 3 measures your
machine against this table and tells you what falls short.

**Gate:** you know whether the machine meets the table, or what to change.

---

## Phase 2: Sign in; set up Claude and ClawBio

On a Carolina Cloud container Claude Code is already installed. On another machine, install Claude Code first
by following Anthropic's instructions (not covered here, unverified). If Claude Code asks you to sign in,
follow its prompts.

### Prompt 1: check the downloads

You need no GitHub account: the pipeline, references, test data, repaired scripts and driver are plain downloads.
This check only looks at the links. It downloads nothing and changes nothing.

```
Check that every download link answers, without downloading anything. For each URL run
curl -sIL --max-time 30 <URL> and report the HTTP status, Content-Length and whether Accept-Ranges is bytes:
https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/bj-expression-intronic-2.0.0-sn6.zip
https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/NucleiExpresionSkill.References.tar.gz
https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/ResolveOME_v2.1-RNA.tar.gz
https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/bj-expression-patches-main.zip
https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/bj-expression-driver-main.zip
Compare each Content-Length with this list: pipeline zip 255260, references 41463756800, test data 227563520,
patches zip 19052, driver zip 59284. If a link does not answer 200 or a size differs, stop and tell me which.
```

**You should see:** five lines with status 200 and `Accept-Ranges: bytes`, and every size matching. If a link
fails, your IT team may need to allow `aeneas-public.s3.us-east-1.amazonaws.com` (Phase 1).

### Prompt 2: get ClawBio and its skills

```
Set up ClawBio in my home folder following its AGENTS.md:
1. If ~/ClawBio is missing, clone https://github.com/ClawBio/ClawBio.git there. Run uv sync, then
   python clawbio.py list, and report whether seqtk-downsample is listed.
2. Fetch the open pull requests from this same repository and make a worktree for each:
   git fetch origin pull/952/head:pr-952-bj-expression-wrapper
   git fetch origin pull/754/head:pr-754-bam-to-fastq
   git worktree add ~/ClawBio-worktrees/bj-expression-wrapper pr-952-bj-expression-wrapper
   git worktree add ~/ClawBio-worktrees/bam-to-fastq pr-754-bam-to-fastq
   Run uv sync in each worktree. If a pull request has been merged into main, tell me, and skip its worktree.
   Get the setup skill (bj-expression-setup) in one of two ways, and tell me which one you used:
   - Option A, the pull request on ClawBio:
     git fetch origin pull/1057/head:pr-bj-expression-setup
   - Option B, the feature branch it comes from, which works without waiting for a review:
     git fetch https://github.com/aeneas-vw/ClawBio.git feat/bj-expression-setup:pr-bj-expression-setup
   Then: git worktree add ~/ClawBio-worktrees/bj-expression-setup pr-bj-expression-setup
   Run uv sync in it. If python clawbio.py list in ~/ClawBio already shows bj-setup, the skill is in main: skip this.
3. Run python -m pytest -q on skills/bj-expression-wrapper/tests, skills/bam-to-fastq/tests and
   skills/bj-expression-setup/tests in their worktrees. Report the pass counts.
4. Report the commit hash each worktree is at, so I can quote it if I need help.
Do not push anything and do not edit any file.
```

**You should see:** `seqtk-downsample` listed, passing tests in each worktree, and the commit hashes. Keep the
hashes: they identify the pull request state you tested.

### Prompt 3: install the skill tools

```
Create two tool environments with micromamba and report each tool's version. If micromamba is missing, tell me
how to install it and wait for my answer.
1. ~/envs/seqtk with seqtk=1.5 (channels conda-forge and bioconda, --override-channels).
2. ~/envs/bam-tools with samtools and bedtools. Link samtools and bedtools into ~/.local/bin.
Compare with this table: seqtk 1.5-r133, samtools 1.25, bedtools 2.31.1. If a version differs, stop and tell me
before going on.
```

**You should see:** matching versions.

**Gate:** `python clawbio.py list` works and every worktree's tests pass.

---

## Phase 3: Run the demos

The demos use built-in synthetic data, so they check that Claude and ClawBio are set up and that the skills the
rest of this guide relies on work. The first one also measures your machine.

### Prompt 4: run the demos

```
Run these checks from the ClawBio worktrees, with ~/envs/seqtk/bin and ~/envs/bam-tools/bin on PATH, writing
every output under ~/scratch. Report PASS or FAIL for each with the evidence, and show me each report.md.
1. Setup check, machine stage, on this machine (live, with the network check), from
   ~/ClawBio-worktrees/bj-expression-setup:
   python clawbio.py run bj-setup --output ~/scratch/setup_machine --host aeneas-public.s3.us-east-1.amazonaws.com
   Add --s3 if I will download from S3. Show me the verdict and the "What to do next" list.
2. The ClawBio flagship demo: python clawbio.py run pharmgx --demo --output ~/scratch/demo_pharmgx
3. python clawbio.py run seqtk-downsample --demo --output ~/scratch/demo_seqtk
4. From ~/ClawBio-worktrees/bam-to-fastq: python clawbio.py run bam-to-fastq --demo --output ~/scratch/demo_bam
5. From ~/ClawBio-worktrees/bj-expression-wrapper:
   python skills/bj-expression-wrapper/bj_expression_wrapper.py --demo --output ~/scratch/demo_wrapper
   (it plans a run on synthetic data and runs nothing).
If a demo needs a tool that is missing, say which, and do not install it without asking me.
```

**You should see:** a report for each demo, and for the setup check a verdict of `GO` or `GO_WITH_WARNINGS`.
`NO_GO` means a requirement from Phase 1 is not met. The report names the fix, usually a resize in the
dashboard or a host your IT team has to open. Fix it and run item 1 again.

**Gate:** all demos pass and the setup check is not `NO_GO` or `INCONCLUSIVE`.

---

## Phase 4: Install the pipeline, references and driver

These prompts install everything and take the longest. Claude runs the long steps in detached `tmux` sessions,
so a dropped connection does not stop them.

### Prompt 5: install the pipeline tools

```
Create ~/envs/bj-expression with micromamba from conda-forge and bioconda (--override-channels): openjdk=17,
nextflow and apptainer. Put ~/envs/bj-expression/bin first on PATH for this check and report: java -version
(expect 17.0.18) and apptainer --version (expect 1.5.4). Do not judge Nextflow with nextflow -version: this
environment's Nextflow is 26.x on purpose, and the wrapper runs version 25.04.6 through NXF_VER. Never call
nextflow run by hand for this pipeline.
```

**You should see:** Java 17.0.18 and Apptainer 1.5.4. If a version differs, stop and ask.

### Prompt 6: download and install the pipeline

```
Download and install the pipeline from the URL below, and change nothing inside it:
1. Create ~/downloads if it is missing. In a detached tmux session, from ~/downloads, run
   curl -fL -C - -O "https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/bj-expression-intronic-2.0.0-sn6.zip"
   (-f stops on an HTTP error, -L follows redirects, -C - resumes an interrupted download, -O keeps the
   file's name). Tell me the session name. When it ends, report the file size.
2. Compute sha256sum and md5sum of the downloaded file and compare them with
   3007fce7ea794fd731b970b15660e93358f400e0bcb8e10dbee2d0da5e924893 and 3291e4f710893b17c9bc0d94b4f2f888.
   Stop if either differs.
3. Unzip it into my home folder. The zip holds a folder named bj-expression-2.0.0-sn6, so
   ~/bj-expression-2.0.0-sn6 must exist afterwards.
4. Verify that git -C ~/bj-expression-2.0.0-sn6 describe --tags --exact-match prints 2.0.0-sn6 and that
   git -C ~/bj-expression-2.0.0-sn6 status --porcelain prints nothing.
Report each result.
```

**You should see:** a matching checksum, the tag `2.0.0-sn6` and no pending changes. If the download stops, run
the same `curl` command again and it continues where it left off.

### Prompt 7: download and install the reference files

```
Download and install the reference files from the URL below:
1. Check that my home folder has at least 90 GB free (the archive plus the unpacked copy).
2. Create ~/downloads if it is missing. In a detached tmux session, from ~/downloads, run
   curl -fL -C - -O "https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/NucleiExpresionSkill.References.tar.gz"
   Tell me the session name and how to watch it (for example by looking at the file size grow). If it stops,
   the same command continues where it left off.
3. When it ends, compute sha256sum and md5sum of the archive and compare them with
   26cad654a400811db22c1b7df152d758c180611cd2ef469c84b3f8154ed6bb0e
   and a0e75c235c2117a7f2fe46ba5bb2a63b. Stop if either differs.
4. Unpack it with tar -xf <archive> -C ~ so that ~/GenomeReferences exists. Use a detached tmux session and
   tell me its name and how to watch it.
5. When it finishes, verify under ~/GenomeReferences/refs:
   - prepare_report.json, housekeeping_report.json and celltype_report.json exist
   - dev-resources/rnaseq_celltype_qbio/db_celltype_qbio.RDS exists
   - genomes/Homo_sapiens/NCBI/GRCh38/Sequence/star_2711b_sparseD3_rebuild contains SA, SAindex, Genome,
     genomeParameters.txt (showing genomeSAsparseD 3 and sjdbOverhang 100) and chrName.txt
   - the unpacked folder is about 39 GB
6. Report the sha256 of db_celltype_qbio.RDS and write it down for the record.
Do not delete the archive until I say so. The files are read-only on purpose; a run only reads them.
```

**You should see:** a matching checksum, every file present, a complete index folder and a size near 39 GB. A
"finished" line from `tar` alone is not proof, so the prompt checks the index files.

### Prompt 8: build the container sandboxes and install the script repairs

This pulls about 22 GB of container images.

```
Build the container sandboxes and install the repaired scripts:
1. Put ~/envs/bj-expression/bin first on PATH.
2. In the wrapper worktree ~/ClawBio-worktrees/bj-expression-wrapper, run
   skills/bj-expression-wrapper/apptainer_sandboxes.py with --cache-dir ~/bj-expression-sandboxes and
   --config-out ~/bj-expression-sandboxes/sandbox.config, building one sandbox for each image in
   skills/bj-expression-wrapper/bj_expression_2_0_0_sn6_rna_images.txt (16 images, including
   quay.io/biocontainers/star:2.7.11b--h5ca1c30_8). If that file is missing from this checkout, use
   bj_expression_2_0_0_rna_images.txt, skip the Salmon image, and add the STAR 2.7.11b image. Tell me which
   list you used.
3. Check that every sandbox has an empty folder inside it that matches my home path, for example home/ccloud
   (the bind point; without it a run stops with "destination doesn't exist in container"), and that the STAR
   sandbox reports version 2.7.11b.
4. Install the repaired scripts from the patches zip:
   a. In ~/downloads, run curl -fL -C - -O "https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/bj-expression-patches-main.zip". Compute sha256sum and md5sum of the file and
      compare them with 2de0deaeea14c45dedc10d444c4d38b3fd1b7fd8ebf55f3daaecb8e37bf025e8
      and 71d018cadef097ff473397c2beba4d88. Stop if either differs.
   b. If ~/bj-expression-patches already exists, stop and tell me. Otherwise unzip the file into my home folder
      and rename the folder it creates, bj-expression-patches-main, to ~/bj-expression-patches.
   c. In ~/bj-expression-patches run sha256sum -c SHA256SUMS (every line must say OK). Then run
      ~/bj-expression-patches/apply_patches.sh --sandboxes ~/bj-expression-sandboxes. It installs each repair
      into the image that needs it, keeps the originals, and refuses any file whose checksum it does not
      recognise. Report its output and exit status.
Never edit a BioSkryb script by hand.
```

**You should see:** 16 sandbox folders, three `applied:` lines from the installer with exit status 0, and a
`REFUSED` message only if an image changed upstream (then stop and ask).

### Prompt 9: install the batch driver

Install it now, at the location it expects: `~/snRNA-Data/driver`. The driver writes copies of your FASTQs, run
folders, logs, plans and the final folder next to that folder, under `~/snRNA-Data/`, and it logs where it is
installed every time it starts.

```
Install the batch driver at the exact location its instructions expect, then check it. Do not run any batch.
1. In ~/downloads, run curl -fL -C - -O "https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/bj-expression-driver-main.zip". Compute sha256sum and md5sum of the file and
   compare them with aa89e6ac006fbe72f0c30550423b5da83f2ab2b68ea5c6592e4e6c05e6670c2d
   and 7e0eede32dd42bc43529604222d3bbf5. Stop if either differs.
2. If ~/snRNA-Data/driver already exists, stop and tell me: it may hold logs and state from earlier runs, and
   it must never be overwritten. Otherwise create ~/snRNA-Data if it is missing, unzip the file into it, and
   rename the folder it creates, bj-expression-driver-main, to driver.
3. Run python3 ~/snRNA-Data/driver/run_all_batches.py --help and confirm that it lists --fastq-dir,
   --max-cpus, --max-memory, --keep-bams, --status and --finalize.
4. From ~/snRNA-Data/driver run
   uv run --no-project --with pytest --with hypothesis python -m pytest tests -q
   and report the result.
5. Confirm that the AWS CLI is installed (aws --version) if I will download from S3.
Report each result.
```

**You should see:** matching checksums, the folder named `driver`, the options listed and all tests passing.

### Prompt 10: check the whole install

```
From ~/ClawBio-worktrees/bj-expression-setup, run
python clawbio.py run bj-setup --stage install --output ~/scratch/setup_install --offline
with ~/envs/bj-expression/bin on PATH. It reads the pipeline folder's tag, the Java and Apptainer versions,
the sandboxes, the references, the checksums of the three repaired scripts, the wrapper and the driver.
Show me the verdict and every row that is not PASS, and the limits it recommends for --max-cpus and
--max-memory.
```

**You should see:** a verdict of `GO`, and recommended limits measured on your machine (every CPU, and memory
minus 10 percent). Single runs use those limits; the driver detects them itself. Any `FAIL` row names the prompt
to repeat. A `WARN` about another Nextflow run means wait for that run to finish.

**Gate:** the install check says `GO`.

---

## Phase 5: Get the test data

The test set is five ResolveOME v2.1 RNA samples. FASTQ files and BAM files are the **input check**, and a MultiQC
report is the **output check**. The data is available from BioSkryb's BaseJumper platform:
https://basejumper.bioskryb.com/#/workspace/1f6135dd-3e83-465a-a42b-8e81f17d2af9/pipeline/5a12b833-60f0-4753-bddf-60d07094515c
The tarball below carries the files with a checksum.

### Prompt 11: download and unpack the test data

```
Download and unpack the test data:
1. In a detached tmux session, from ~/downloads, run
   curl -fL -C - -O "https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/ResolveOME_v2.1-RNA.tar.gz"
2. Compute sha256sum and md5sum of the file and compare them with
   412e4522f32916599bc28865883f58927bd68c20a73884abca524c880bf48eff and 6b5e2d6999b0925eb8b39bfda60d554e.
   Stop if either differs.
3. Unpack it with tar -xf ResolveOME_v2.1-RNA.tar.gz -C ~/snRNA-Data (tar detects by itself whether the file is
   compressed), then list ~/snRNA-Data/ResolveOME_v2.1-RNA and report what is in it.
4. Tell me, in plain language, what the FASTQS folder, the BAM files and the MultiQC report are for. Name any
   other files in the folder and say I do not need them.
Do not change any file in that folder.
```

**You should see:** matching checksums and an explanation of the folder: `FASTQS/` (five pairs), one BAM per
sample, and a MultiQC report.

**Two exercises, if you want them.** They show the tools you can use to prepare your own data. They are optional
for the test run.

- **Make FASTQ files from BAM files** with the `bam-to-fastq` skill. A BAM is an alignment file. If you
  only have BAMs, this recovers the reads. For example:
  `python clawbio.py run bam-to-fastq --input ~/snRNA-Data/ResolveOME_v2.1-RNA/ResolveOMEv2.1-RNA-07H.bam --output ~/scratch/b2f --paired --name-sort`
  reports a read-count check.
- **Make a smaller test set** with the `seqtk-downsample` skill, which keeps a seeded random subset of reads.
  Smaller files make a trial run quicker.

The driver does not change your files: in the next phase it works on copies.

**Gate:** the test data checksums match.

---

## Phase 6: Write the plan and review it

The driver never starts a run you have not reviewed. First it writes a plan: what it found, what it will do,
and what it needs. A real run is refused unless it matches the plan you reviewed.

### Prompt 12: write the plan

```
Write the plan for the test data with the batch driver. It only reads; it copies nothing and runs nothing.
Run:
python3 ~/snRNA-Data/driver/run_all_batches.py --dry-run --prefix TEST \
  --fastq-dir ~/snRNA-Data/ResolveOME_v2.1-RNA/FASTQS --count-reads
Then read ~/snRNA-Data/driver/plan/TEST_plan.md and explain it to me in plain language: the samples and
batches, the compute settings the driver detected and whether they suit this machine, the disk check, every
warning, and the two decisions I must make. Show me ~/snRNA-Data/driver/plan/TEST_samplesheet_review.csv as a
table. Do not start a run.
```

**You should see:** `TEST_plan.md`, a sample sheet to review, and a plain-language explanation. For the test data
the plan lists 5 samples in 1 batch.

### What to review

| In the plan | What to check |
|---|---|
| Samples and batches | Every sample you expect is listed, in the right group and batch. Sample names come from the file names. |
| **Copies** | The driver makes copies of your FASTQ files in `~/snRNA-Data/all_reads/`. **Your originals are never changed, moved or deleted.** The copies need disk space and are deleted after each batch passes its checks. |
| **BAM files** | **BAM files are REMOVED after each batch passes**, because they are large. If you want to keep them, add `--keep-bams` to the command, write the plan again and check that it now says KEPT. |
| Groups | With no groups file, every sample is in one group named `all`. Give `--groups-csv` (columns `biosampleName,groups`) if you have labels. |
| This machine | The CPUs and memory it will use, and a warning under 64 GB of memory. |
| Disk | The disk check must say OK. |
| Warnings | A last batch of fewer than 3 samples skips the QC and PCA steps and will not pass the driver's check. Change `--batch-size` to avoid it. |

If anything is wrong, change the command and run Prompt 12 again.

**Gate:** you have read the plan and are happy with the samples, groups and the BAM decision.

---

## Phase 7: Run and monitor

### Prompt 13: start the run

Copy the start command from the last section of `TEST_plan.md` (it already has your options). It ends with
`--accept-bioskryb-terms`.

```
I hold BioSkryb's approval to use this pipeline, and I accept the BioSkryb BaseJumper local licence terms
(https://www.bioskryb.com/basejumper/local-license/) for my own internal research use. By submitting this
prompt I am accepting them.

Run exactly this command in a detached tmux session named TEST, with output going to
~/snRNA-Data/driver/TEST_stdout.log:

<the start command from TEST_plan.md, ending with --accept-bioskryb-terms>

Tell me the session name and the command. Do not poll in a tight loop.
```

**You should see:** the session name and the command. If the driver says there is no reviewed plan, or that the
inputs changed since the review, run Prompt 12 again and review the new plan.

### Prompt 14: check progress

Run this as often as you like. It only reads.

```
Run python3 ~/snRNA-Data/driver/run_all_batches.py --prefix TEST --status and explain the result in plain
language: how many batches are done, running, failed or waiting, how far the running batch is, free disk, and
what I should do next. If a batch failed, explain why and which section of the troubleshooting list applies.
```

**You should see:** a summary such as "0 of 1 batches done, 1 running", the pipeline tasks finished so far, and
advice. You can close your window: the job keeps going in its tmux session. For more detail,
`tail -f ~/snRNA-Data/driver/TEST_driver.log` follows the driver and
`~/snRNA-Data/TEST_b01/nextflow_run/nextflow.stdout.log` follows the pipeline. Time depends on your machine.

**Gate:** `--status` says every batch is done.

---

## Phase 8: Merge and read the results

### Prompt 15: merge the batches

```
Run python3 ~/snRNA-Data/driver/run_all_batches.py --prefix TEST --finalize. Then read
~/snRNA-Data/TEST_final/FINAL_REPORT.md and explain it to me in plain language: the checks it made, what each
file is and how to open it, and the full path of each file. Tell me which two files to open first.
```

**You should see:** a final folder, `~/snRNA-Data/TEST_final/`, and an explanation of its contents.

| In the final folder | What it is |
|---|---|
| `FINAL_REPORT.md` | **Start here.** Explains every file, lists the checks made, and gives every path |
| `intron/counts_matrix.tsv` | Genes by samples: raw read counts that include intron reads. These are the primary results. |
| `intron/cell_typing.tsv` | One row per sample: cell-cycle phase and cell-type labels. Treat them as screening output. |
| `intron/qc_metrics.csv` | One row per sample: the pipeline's QC measures |
| `intron/multiqc/` | The merged MultiQC inputs and, where MultiQC can run, one report |
| `exon/...` | The same items counted from exons only, for comparison |
| `samples.tsv`, `batches.tsv` | Every sample with its group and batch; every batch with its pipeline tag |
| `checksums.sha256` | A checksum of every file, so a copy can be verified |

Before merging, the driver checks that every batch succeeded with nothing ignored or missing, that every batch
used the same pipeline tag, that no sample appears twice, and that the table layouts match. It never overwrites an
existing final folder. `--allow-partial` merges only the finished batches and marks the report PARTIAL.

**Output check.** Open the MultiQC report and compare it with `ResolveOMEv2.1-multiqc_report.html` from the test
data. For a single batch the report is at `~/snRNA-Data/TEST_b01/results_clawbio/multiqc/multiqc_report.html`;
`FINAL_REPORT.md` names the merged report when one was made.

**Gate:** `FINAL_REPORT.md` exists, every check it lists passed, and you have compared the MultiQC report with the
one supplied with the test data.

---

## Phase 9: Your own project, and wrap-up

### Prompt 16: run your own data

Repeat Phases 6 to 8 with your data. Choose a new project name (`--prefix`), because each project needs its own.
Your FASTQs can be a folder on this machine or an S3 folder:

- Folder: `--fastq-dir <your folder>`. Subfolders are searched. File names such as `SAMPLE_R1.fastq.gz`,
  `SAMPLE_R1_001.fastq.gz`, `SAMPLE_1.fastq.gz` and `SAMPLE.R1.fastq.gz` are understood, each with a matching read 2.
- S3 folder: `--s3-uri s3://<bucket>/<folder>/`, with files named `SAMPLE_R1_001.fastq.gz` and
  `SAMPLE_R2_001.fastq.gz`. Sign in first with `! aws login`, and repeat it when the driver reports an expired
  session.

Your group labels go in a CSV with columns `biosampleName,groups`, given with `--groups-csv`.

```
Write the plan for my project with the batch driver (it only reads):
python3 ~/snRNA-Data/driver/run_all_batches.py --dry-run --prefix <PREFIX> --fastq-dir <my folder> \
  --groups-csv <groups.csv>
(or --s3-uri <S3 URI> instead of --fastq-dir). Explain the plan to me as in Prompt 12, and wait for my approval.
```

Then use Prompts 13, 14 and 15 with your project name. A large project runs for hours. The driver stops at the
first batch that fails its checks, nothing is deleted, and `--status` explains why. Rerun the same command after
the fix: finished batches are skipped.

### Prompt 17: record the environment, back up and stop

```
Create a reproducibility record in ~/snRNA-Data/environment_record/: the output of micromamba env export for
each environment under ~/envs, uv.lock from ~/ClawBio, the commit of each ClawBio worktree and of
~/bj-expression-patches and ~/snRNA-Data/driver, the pipeline tag, the checksums of the downloads I received,
the sha256 of the three repaired scripts and of db_celltype_qbio.RDS, the contents of sandbox.config, and the
list of sandbox folders. Do not copy any BioSkryb source code into it.
Then copy the final results folder and this record to ~/ccloud-s3 with s5cmd or aws s3 (use those for large
files, not cp over the FUSE mount) and report the sizes. Ask me before deleting anything.
```

Then stop the container in the dashboard. A stopped container keeps its disk and bills only for storage.
Destroying it deletes everything in your home folder, and containers have no automatic backups.

---

## Appendix A: Pinned versions

These pins make runs repeatable. Do not substitute newer versions.

| Component | Pin | Notes |
|---|---|---|
| Pipeline | **`2.0.0-sn6`** | The wrapper refuses any other tag |
| Nextflow | **25.04.6** through `NXF_VER` | The wrapper sets it on every call. Version 26.x cannot parse this pipeline's config. |
| Java | OpenJDK 17.0.18 | In `~/envs/bj-expression` |
| Apptainer | 1.5.4 | `.sif` images cannot mount in the tested container; sandbox directories work |
| STAR | **2.7.11b** | Needed for the intron-inclusive counts |
| HTSeq | 0.13.5 | Exon pass `-t exon`, intron-inclusive pass `-t gene` |
| seqtk / samtools / bedtools | 1.5-r133 / 1.25 / 2.31.1 | For the `seqtk-downsample` and `bam-to-fastq` skills |
| Genome and index | GRCh38 with Ensembl 104 annotation; STAR index `star_2711b_sparseD3_rebuild` | Inside the references archive |
| Subsampling seed | **123** only | The pipeline hard-codes it for read 2 |
| Repaired scripts (first 8 characters of SHA-256) | master stats `65269e99`, matrix `aef6755b`, cell typing `8015dc2b` | Installed from `bj-expression-patches` |

## Appendix B: Repositories, files and folders

| Item | Where | How you get it |
|---|---|---|
| ClawBio and its skills | https://github.com/ClawBio/ClawBio.git (`main` plus the open pull requests named in Prompt 2) | Public repository, no sign-in |
| Repaired container scripts | https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/bj-expression-patches-main.zip | Download (Prompt 8) |
| Batch driver | https://aeneas-public.s3.us-east-1.amazonaws.com/SOW-1201/bj-expression-driver-main.zip | Download (Prompt 9) |
| Pipeline, references, test data | The download links and checksums in "Before you begin" | Downloads |

| Folder | Contents |
|---|---|
| `~/ClawBio`, `~/ClawBio-worktrees/` | ClawBio and one worktree per pull request |
| `~/envs/` | Tool environments (`bj-expression`, `seqtk`, `bam-tools`) |
| `~/bj-expression-2.0.0-sn6` | The pipeline build |
| `~/GenomeReferences` | The reference files |
| `~/bj-expression-sandboxes` | The container sandboxes and `sandbox.config`, about 22 GB |
| `~/bj-expression-patches` | The repaired scripts |
| `~/downloads` | The downloaded archives |
| `~/snRNA-Data/driver` | The batch driver, its logs, state files and plans |
| `~/snRNA-Data/` | Test data, copies of FASTQs (`all_reads/`), batch results (`<PREFIX>_bNN/`) and final results (`<PREFIX>_final/`) |

## Appendix C: When something goes wrong

| Symptom | Likely cause | What to do |
|---|---|---|
| The setup check says `NO_GO` | A requirement from Phase 1 is not met | Read "What to do next" in the report, fix it, run the check again |
| "destination doesn't exist in container" | A sandbox lacks the empty folder that matches your home path (for example `home/ccloud`) | Create it inside that sandbox (Prompt 8, step 3) |
| Config parse error at the start | Nextflow 26.x used directly | Run through the wrapper or the driver, which set `NXF_VER=25.04.6` |
| The wrapper refuses the pipeline folder | Wrong tag or local edits | Unzip a fresh copy (Prompt 6) |
| `no reviewed plan` or `changed since you reviewed` | The real run does not match the plan you reviewed | Run the command with `--dry-run`, review the new plan, run it again |
| A Salmon folder in the results | The run used a different pipeline build | Check the pipeline folder's tag |
| `not a clean success: status=success_with_ignored_failures` | The pipeline retries a task twice, then ignores it | Read the ignored task in `result.json`, fix the cause, resume in place (`--resume-batches`) while `work/` still exists |
| The driver says another Nextflow run is active | A run is still going | Wait, or check with `pgrep -af '[n]extflow.*-one.jar'` |
| Container restarts mid-run | Out of memory | Lower `--max-memory` or resize, then rerun the same command |
| `REFUSED` from `apply_patches.sh` | An upstream image changed | Stop. The repairs must be re-derived for that image, not forced. |
| `finalize stopped` | The batches do not belong together (mixed tags, duplicate samples, a missing table) | Read the message; it names the batch and file |
| The same cell-type label for many samples | Labels are unvalidated screening output | Compare them with your own knowledge before relying on them |

When you ask for help, include the commit hashes from Prompt 2, the verdicts from the setup checks, and the
relevant `result.json` or `--status` output.

## Appendix D: Habits that keep results repeatable

- Pin everything by name: the pipeline tag, the ClawBio commits from Prompt 2, the checksums of the downloads.
- Review every plan, and keep `TEST_plan.md`-style plans with the results. The final report records the plan's
  fingerprint.
- Judge a run by `result.json`, `--status` and `FINAL_REPORT.md`, and open the outputs. An exit code of 0 has been
  wrong before.
- Use one project name per project, and never reuse an output folder.
- Use all reads (`--reads-per-file all`, the driver's setting) for final data. Mixing sampled and unsampled samples
  mixes read lengths.
- Copy results somewhere safe. Containers have no automatic backups.

## Appendix E: Make a new skill the way these were built

```
I want a new ClawBio skill that <one task>. Follow AGENTS.md exactly:
1. Create a worktree and branch feat/<skill-name> from main, then run uv sync in it.
2. Copy templates/SKILL-TEMPLATE.md and fill every required section.
3. Write the tests first (red), including a Hypothesis property test for any maths or parsing. Run them and
   show me they fail.
4. Implement until they pass (green), with --input, --output and --demo, writing only under --output, plus the
   reproducibility bundle through clawbio.common.reproducibility.
5. Register it in clawbio/cli.py, regenerate skills/catalog.json, run the full test suite and
   agentskills validate.
6. Show me the results. Do not push or open a pull request until I say so.
```
