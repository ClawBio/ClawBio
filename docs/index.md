---
title: Start here
description: Technical documentation, tutorials, and skill reference for ClawBio, the bioinformatics-native AI agent skill library.

explore:
  - title: Try Conversational Genome
    details: Ask questions about a public genome in a hosted chat. No notebook setup. Includes live skill execution and precomputed findings, with limitations explained. (Beginner · 15 min)
    link: /docs/tutorials/conversational-genome
  - title: Setup
    details: Install an AI coding agent, connect it to a model provider, and run your first prompt. (Beginner · 10 min)
    link: /docs/tutorials/setup
  - title: Build a Skill
    details: Write a SKILL.md, add Python implementation, and submit a PR. (Intermediate · 30 min)
    link: /docs/tutorials/build-a-skill
  - title: Skill Library
    details: 'Browse all available skills: pharmacogenomics, GWAS, scRNA-seq, equity scoring, and more. (Reference)'
    link: /docs/skills/
  - title: Deployment
    details: Deploy ClawBio via Docker, Railway, or private cloud. (Intermediate)
    link: /docs/deployment/
  - title: Variant Interpretation Workshop
    details: Annotate a real human genome in Google Colab. No installation, no terminal, no prior experience required. (Beginner · 60 min)
    link: https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-variant-interpretation.ipynb
  - title: 30x WGS Workshop
    details: 'Explore a real 30x whole-genome sequence: structural variants, QC metrics, and pharmacogenomics beyond SNP arrays. (Intermediate · 40 min)'
    link: https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/workshop-30x-wgs.ipynb
---

<script setup lang="ts">
import { VPFeatures } from 'vitepress/theme'
</script>

# Start here

This is for a biologist who has never opened a terminal. You will install one AI agent, then let the agent install ClawBio for you. Budget ten minutes.

::: tip What is an AI agent?
A chatbot answers questions. An agent also does things on your computer: it can install software, run programs and read the files they produce. You will type plain English and the agent will do the terminal work. Two good agents are Claude Code (Anthropic) and Codex (OpenAI). Pick whichever company you already have a paid account with; the free tiers do not include these agents.
:::

## Tutorial video

<!--@include: @/.vitepress/parts/setup-videos.md-->

## Step 1. Open a terminal

The terminal is the text window agents live in. You only need it to run three commands.

:::tabs
== Mac

Press <kbd>Cmd</kbd>+<kbd>Space</kbd>, type **Terminal**, press <kbd>Enter</kbd>.

== Windows

Press the Windows key, type **PowerShell**, press <kbd>Enter</kbd>. Your prompt starts with `PS C:\`.

== Linux

Press <kbd>Ctrl</kbd>+<kbd>Alt</kbd>+<kbd>T</kbd>, or open **Terminal** from your applications menu.

:::

## Step 2. Install an agent

Copy one line, paste it into the terminal, press <kbd>Enter</kbd>, and wait for it to finish.

:::tabs
== Claude Code

Needs a Claude **Pro, Max, Team or Enterprise** account ([claude.ai](https://claude.ai)).

**Mac and Linux**

```bash
curl -fsSL https://claude.ai/install.sh | bash
```

**Windows (PowerShell)**

```powershell
irm https://claude.ai/install.ps1 | iex
```

Close the terminal, open a new one, and check it worked:

```bash
claude --version
```

Prefer clicking to typing? The [Claude Code desktop app](https://claude.com/download) does the same job without a terminal.

== Codex

Needs a ChatGPT **Plus, Pro, Business or Enterprise** account ([chatgpt.com](https://chatgpt.com)).

**Mac and Linux**

```bash
curl -fsSL https://chatgpt.com/codex/install.sh | sh
```

**Windows (PowerShell), or any machine that already has Node.js**

```powershell
npm install -g @openai/codex
```

Close the terminal, open a new one, and check it worked:

```bash
codex --version
```

:::

## Step 3. Make a folder and start the agent in it

Agents work inside one folder at a time. Make an empty one for your genomics work and start the agent there. The first start opens your browser to sign in; say yes.

:::tabs
== Claude Code

```bash
mkdir clawbio-lab
cd clawbio-lab
claude
```

== Codex

```bash
mkdir clawbio-lab
cd clawbio-lab
codex
```

:::

## Step 4. Paste this prompt

Copy this line into the agent and press <kbd>Enter</kbd>. Say yes when it asks to install.

```text
Install ClawBio with: pip install clawbio
```

## Step 5. What you should see

The agent tells you ClawBio is installed. From here you can ask it anything in English, such as "run the PharmGx demo and explain the results" or "which of these skills works on my own 23andMe file".

::: info Where the skills live
Once ClawBio is installed, both agents can already run every skill through the `clawbio` command. Claude Code users can also load the skills as a plugin so the agent knows when to use each one without being told: type `/plugin marketplace add ClawBio/ClawBio` and then `/plugin install clawbio` inside Claude Code. Codex, Cursor and other editors that read [Agent Skills](https://agentskills.io) folders can copy any skill from `skills/` in the repository into `~/.agents/skills/`.
:::

Next: [Step 1 of the ClawBio tutorial series](/tutorials/run-your-first-skill) picks up from exactly this point.

## Quick install (already have Python?)

:::tabs
== Command line

<StepVideo name="start-command-line" title="Installing ClawBio and running a first skill on the command line" :starts="[0, 8.3, 19, 26.6]">

1. **Install ClawBio**

   Type this line into your terminal and press <kbd>Enter</kbd>. You only do this once.

   ```bash
   pip install clawbio
   ```

   > **Why this step**
   >
   > This puts ClawBio on your computer, the same way installing an app does. Everything it does from now on runs on your own machine, so your data stays with you.

2. **Run your first skill**

   Run the pharmacogenomics demo. It finishes in about two seconds.

   ```bash
   clawbio run pharmgx --demo
   ```

   > **Why this step**
   >
   > A skill is one ready-made analysis. The demo option runs it on a public sample genome that comes with ClawBio, so you can see a real result before you use your own data.

3. **Look at what it made**

   List the output folder. There is a report you can read and a bundle for checking the work.

   ```bash
   ls pharmgx_report
   ```

   > **Why this step**
   >
   > The report is written for people. The reproducibility folder keeps the exact inputs, versions and commands, so a colleague or reviewer can rerun it and get the same answer.

4. **See the other skills**

   List everything ClawBio can do. Each line is a skill you can run the same way.

   ```bash
   clawbio list
   ```

   > **Why this step**
   >
   > Each skill packs the method, the tools and the checks for one task. You pick the task by name; you do not need to know the software behind it.

</StepVideo>

== Claude Code

<StepVideo name="start-claude-code" title="Installing ClawBio and running a first skill in Claude Code" :starts="[0, 14.2, 28.8]">

1. **Add ClawBio to Claude Code**

   In Claude Code, type these two lines one at a time and press <kbd>Enter</kbd> after each.

   ```text
   /plugin marketplace add ClawBio/ClawBio
   /plugin install clawbio
   ```

   > **Why this step**
   >
   > This plugs ClawBio straight into Claude Code, so its skills are there in every session. Each skill is a complete, tested prompt plus the scripts it runs, so you never have to write or repeat a long prompt yourself.

2. **Ask in plain English**

   Say what you want. Claude picks the right skill for you.

   ```text
   Run the pharmacogenomics demo and explain the results to me
   ```

   > **Why this step**
   >
   > Claude reads your request and matches it to a skill. The analysis is the skill's own tested script, not Claude making it up, so you get the same result each time.

3. **Read the answer**

   Claude explains the report in plain words. Ask follow-up questions the same way.

   > **Why this step**
   >
   > Claude asked before it ran anything on your computer, and the report and its reproducibility bundle are saved in your folder for later.

</StepVideo>

:::

```bash
pip install clawbio                 # Python 3.11+
clawbio run pharmgx --demo
```

Prefer [conda](https://docs.conda.io/)? `conda install -c bioconda clawbio`.

Using [Claude Code](https://claude.com/claude-code)? Install the skills as a plugin:

```text
/plugin marketplace add ClawBio/ClawBio
/plugin install clawbio
```

**Developing ClawBio, or want every skill with its full demo data?** Work from a source
checkout instead ([uv](https://docs.astral.sh/uv/) recommended):

```bash
git clone https://github.com/ClawBio/ClawBio.git && cd ClawBio
uv sync
uv run python clawbio.py run pharmgx --demo
```

## Explore

<VPFeatures :features="$frontmatter.explore" />

[Skill Library](/skills/) · [SKILL.md Spec](/reference/skillmd-spec) · [Contributing](/contributing/) · [All Tutorials](/tutorials/) · [Events](/events/)
