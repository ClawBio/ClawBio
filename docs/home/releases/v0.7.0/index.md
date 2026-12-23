---
title: 'Genomics skills, in your editor. No bridge required. | ClawBio'
description: 'ClawBio 0.7.0: every skill is a plain Agent Skills folder that Claude Code, Cursor, VS Code, Codex and Zed read directly. The MCP server is deprecated, and 41 pull requests of hardening ship with it.'
layout: doc
numbers:
  - title: '97'
    details: 'Skills'
  - title: '50'
    details: 'CLI runnable'
  - title: '4,629'
    details: 'Tests'
  - title: '8,182'
    details: 'Galaxy tools'
  - title: '1,124'
    details: 'GitHub stars'
  - title: '48'
    details: 'Contributors'
head:
  - - meta
    - property: 'og:type'
      content: 'article'
  - - meta
    - property: 'og:site_name'
      content: 'ClawBio'
  - - meta
    - property: 'og:title'
      content: 'ClawBio v0.7.0: Genomics skills, in your editor'
  - - meta
    - property: 'og:description'
      content: 'Every skill is a plain Agent Skills folder that Claude Code, Cursor, VS Code, Codex and Zed read directly. The MCP server is deprecated, and 41 pull requests of hardening ship with it.'
  - - meta
    - property: 'og:image'
      content: 'https://clawbio.ai/img/clawbio-release-v070.png'
  - - meta
    - property: 'og:url'
      content: 'https://clawbio.ai/releases/v0.7.0/'
  - - meta
    - name: 'twitter:card'
      content: 'summary_large_image'
  - - meta
    - name: 'twitter:site'
      content: '@manuelcorpas'
  - - meta
    - name: 'twitter:title'
      content: 'ClawBio v0.7.0: Genomics skills, in your editor'
  - - meta
    - name: 'twitter:description'
      content: 'Every skill is a plain Agent Skills folder that Claude Code, Cursor, VS Code, Codex and Zed read directly. The MCP server is deprecated, and 41 pull requests of hardening ship with it.'
  - - meta
    - name: 'twitter:image'
      content: 'https://clawbio.ai/img/clawbio-release-v070.png'
---

<script setup lang="ts">
import { VPFeatures } from 'vitepress/theme-without-fonts'
</script>

<Badge type="tip" text="Release v0.7.0 · 3 September 2026" />

# Genomics skills, _in your editor_. No bridge required.

Every ClawBio skill is a folder: a **SKILL.md** contract, the script that executes it, demo data and tests. Claude Code installs the library as a plugin. Cursor, VS Code, Codex and Zed now read the same folders directly. So the MCP server we shipped in July is retiring, **41 pull requests** of hardening ship with it, and on 25 September we are [at the Broad](#meet) to build agents with you.

[Install in 30 seconds](#install){.md-button .md-button--primary}
[Full release notes](https://github.com/ClawBio/ClawBio/releases/tag/v0.7.0){.md-button}
[PyPI](https://pypi.org/project/clawbio/0.7.0/){.md-button}
[Broad Institute, 25 Sept](#meet){.md-button}

![ClawBio v0.7.0: 97 skills, 4 editors, 0 servers](../../../../img/clawbio-release-v070.png)

<Badge type="tip" text="The headline" />

## One library, three ways in, no server in the middle {#install}

The skills have not changed shape. What changed is who can read them. The [Agent Skills](https://agentskills.io) format ClawBio adopted at the start is now native in the editors people actually use, so the supported routes are these.

### Claude Code

The plugin ships the skills themselves. The manifests now track the package version, enforced by a test, after sitting at 0.3.0 while PyPI shipped 0.6.1.

```text
/plugin marketplace add ClawBio/ClawBio
/plugin install clawbio
```

### Cursor, VS Code, Codex, Zed

All four read `~/.agents/skills/`. Copy or symlink the folders you need. Each is self-contained.

```text
git clone https://github.com/ClawBio/ClawBio
cp -r ClawBio/skills/pharmgx-reporter \
        ~/.agents/skills/
```

### Python, or any language

The CLI and the API return the same structured result and reproducibility bundle the MCP tools returned.

```text
pip install --upgrade clawbio
clawbio run pharmgx --demo
```

<Badge type="tip" text="Meet us" />

## Build your own genomic agent at the Broad {#meet}

### Friday 25 September 2026 · Broad Institute, Cambridge MA

9am to 4pm ET at 300 Binney Street. One day, real genomic questions, agents that do useful scientific work, then show the room what they found. Hosted with Mo Tanha. Seats are limited.

[Register on Luma](https://luma.com/clawbio-broad-2026){.md-button .md-button--primary}

### The ClawBio Slack

Contributors, skill authors and the people running the hackathons are in one workspace. Ask a question, share a skill, or find a team for Cambridge.

[Join the Slack](https://join.slack.com/t/clawbioworkspace/shared_invite/zt-46i2vb0gl-k6XHMJdUWE48odbfmONGFg){.md-button}

<Badge type="tip" text="Why" />

## Retiring the MCP server

We built it in 0.6.0 for a room in Kendall Square that ran Cursor, Zed and VS Code and had no way to use ClawBio. That gap has since closed from the other side: Cursor 2.4, VS Code 1.108, Codex and Zed 1.4.2 all load Agent Skills from `~/.agents/skills/` without any server.

A remote-call shim in front of folders the editor already reads adds a process, a dependency pin (`mcp<2`) and a second code path, for no capability the skills lack. One contract to keep correct is better than two. The contract is the `SKILL.md` and the script beside it.

- **0.6.0**: 29 July: MCP server ships, stdio only, demo data by default.
- **0.7.0**: Today: deprecated. Every existing configuration keeps working and prints a notice on start. Nothing is removed.
- **0.8.0**: Removed. The [migration guide](/docs/reference/mcp) stays at the same URL.

::: info
Skills that wrap third-party MCP servers (`bioqc-mcp`, `bgpt-mcp`, `just-prs-mcp`) are unaffected. This is about ClawBio's own server only.
:::

<Badge type="tip" text="Also in this release" />

## Forty-one pull requests since 0.6.1

### Reproducibility bundles as a shared contract

SHA-256 helpers live in `clawbio.common.checksums`. The scaffold now generates a working bundle for every new skill, and `equity-scorer`, `nutrigx` and `gwas-prs` write one. Every analysis can be replayed without the agent that produced it.

### Two new skills

`deepspot-m`: virtual spatial transcriptomics from H&E tiles. `just-prs-mcp`: evidence-aware polygenic scores from VCF or WGS through a pinned local just-prs server.

### Fixes with clinical weight

`pharmgx-reporter` had three GRCh37 positions in a GRCh38 table. `nutrigx` had the rs4988235 lactose polarity inverted. `clinical-variant-reporter` now fails closed when a VEP batch fails. `gwas-prs` demo panels no longer shadow real PGS Catalog scores. `rnaseq-de` keeps gene IDs across the nf-core handoff and checks that LFC shrinkage matches the requested contrast.

### CI that can say no

The tests of any skill a PR touches now run. Skills-only PRs from new contributors are approved automatically. The scientific audit gates on a committed benchmark baseline, so a regression fails the build instead of a number in a report.

<Badge type="tip" text="By the numbers" />

## Where the library stands today

<VPFeatures :features="$frontmatter.numbers" />

Skills and Galaxy tools from `skills/catalog.json`; tests counted from `def test_` definitions in the repository; stars and contributors from the GitHub API on 3 September 2026.

<Badge type="tip" text="Thank you" />

## The people who shipped this cycle

Six external contributors landed code between 0.6.1 and 0.7.0. Reproducibility bundles, the new skills and most of the clinical fixes came from them.

- [@camlloyd](https://github.com/camlloyd)
- [@krudo-taco](https://github.com/krudo-taco)
- [@KalinNonchev](https://github.com/KalinNonchev)
- [@antonkulaga](https://github.com/antonkulaga)
- [@AmirF194](https://github.com/AmirF194)
- [@boldakov](https://github.com/boldakov)

<Badge type="tip" text="Next" />

## What 0.8.0 owes, and how to help

- 0.8.0 removes the MCP server, its extra and its subcommand. If you still depend on it, say so in [an issue](https://github.com/ClawBio/ClawBio/issues) before then.
- A skill is a folder with a contract, a script, demo data and tests. The [build-a-skill tutorial](/docs/tutorials/build-a-skill) takes about twenty minutes, and every skill PR gets a domain read as well as the scanner.
- Validation is the point. [ClawBench](https://github.com/ClawBio/ClawBench) is where a skill earns its tier, and the audit now fails the build on regression.

[Star on GitHub](https://github.com/ClawBio/ClawBio){.md-button .md-button--primary}
[Read the docs](/docs/){.md-button}

ClawBio is MIT licensed and local-first. Nothing here sends genomic data anywhere. Written by [Manuel Corpas](https://manuelcorpas.com), 3 September 2026.
