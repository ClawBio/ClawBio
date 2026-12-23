---
title: Related projects
description: Biology and biomedical AI agent skill projects across GitHub, beside ClawBio, with their readiness for OpenClaw.
outline: false
aside: false
pageClass: cb-wide
stats:
  - title: '6'
    details: Repositories
  - title: 2,000+
    details: Total Skills
  - title: '3'
    details: OpenClaw Ready
  - title: '2'
    details: Partially Ready
---

<script setup lang="ts">
import { VPFeatures } from 'vitepress/theme-without-fonts'
import { data } from '../.vitepress/data/related-projects.data.ts'

const n = (v: number | undefined): string => (v === undefined ? '?' : v.toLocaleString('en-GB'))
const stars = (repo: string): string => n(data.numbers[repo]?.stars)
const forks = (repo: string): string => n(data.numbers[repo]?.forks)
</script>

<Badge type="tip" text="OpenClaw Ecosystem" />

# Related projects

Curated biology & biomedical AI agent skills from across GitHub. ClawBio's own skills are in the [skill catalogue](/skills/).

<VPFeatures :features="$frontmatter.stats" />

Readiness for the OpenClaw ecosystem: <Badge type="tip" text="Ready" /> SKILL.md + OpenClaw frontmatter · <Badge type="warning" text="Partial" /> SKILL.md but missing metadata · <Badge type="info" text="Framework" /> Needs adaptation

## Repositories {#repositories}

| Repository                                                                                                      | Description                                                                                                                                                  | Skills |                                                      Stars |                                                      Forks | OpenClaw ready                          | Domain                                      |
| --------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------ | -----: | ---------------------------------------------------------: | ---------------------------------------------------------: | --------------------------------------- | ------------------------------------------- |
| [bioSkills](https://github.com/GPTomics/bioSkills) · GPTomics                                                   | 425 bioinformatics SKILL.md files across 62 categories. RNA-seq, variant analysis, sequencing QC, pathways, single-cell, and epigenomics.                    |    425 |                          {{ stars('GPTomics/bioSkills') }} |                          {{ forks('GPTomics/bioSkills') }} | <Badge type="tip" text="Ready" />       | RNA-seq, scRNA, variants, epigenomics       |
| [OpenClaw-Medical-Skills](https://github.com/FreedomIntelligence/OpenClaw-Medical-Skills) · FreedomIntelligence | Largest open-source medical AI skills library. 869 skills covering clinical research, genomics, drug discovery, biomedical ontologies, and lab automation.   |    869 | {{ stars('FreedomIntelligence/OpenClaw-Medical-Skills') }} | {{ forks('FreedomIntelligence/OpenClaw-Medical-Skills') }} | <Badge type="tip" text="Ready" />       | clinical, drug discovery, AlphaFold, CRISPR |
| [LabClaw](https://github.com/wu-yc/LabClaw) · Stanford                                                          | Skill operating layer for Stanford LabOS. 211 production-ready SKILL.md files for biomedical AI — biology, lab automation, drug discovery, and data science. |    211 |                               {{ stars('wu-yc/LabClaw') }} |                               {{ forks('wu-yc/LabClaw') }} | <Badge type="tip" text="Ready" />       | lab automation, COBRA, gget, CELLxGENE      |
| [claude-scientific-skills](https://github.com/K-Dense-AI/claude-scientific-skills) · K-Dense AI                 | 250+ scientific database skills with access to UniProt, ChEMBL, Ensembl, AlphaFold DB, and 60+ Python packages including BioPython, Scanpy, and RDKit.       |    250 |         {{ stars('K-Dense-AI/claude-scientific-skills') }} |         {{ forks('K-Dense-AI/claude-scientific-skills') }} | <Badge type="warning" text="Partial" /> | UniProt, ChEMBL, Ensembl, BioPython         |
| [BioClaw](https://github.com/Runchuan-BU/BioClaw) · Stanford / Princeton                                        | AI-powered bioinformatics assistant from Stanford/Princeton. NanoClaw architecture with BLAST, BWA, PyMOL, FastQC. Accessible via WhatsApp.                  |      8 |                         {{ stars('Runchuan-BU/BioClaw') }} |                         {{ forks('Runchuan-BU/BioClaw') }} | <Badge type="warning" text="Partial" /> | BLAST, BWA, PyMOL, FastQC                   |
| [Biomni](https://github.com/snap-stanford/Biomni) · Stanford SNAP                                               | General-purpose biomedical AI agent from Stanford SNAP. 105 software tools + 150 specialized bio tools + 59 databases. CRISPR, GWAS, rare disease diagnosis. |    314 |                        {{ stars('snap-stanford/Biomni') }} |                        {{ forks('snap-stanford/Biomni') }} | <Badge type="info" text="Framework" />  | CRISPR, GWAS, ADMET, rare disease           |

## Readiness checklists {#checklists}

Each project's readiness checklist: ✓ has it, ~ in part, — missing.

### bioSkills <Badge type="tip" text="Ready" />

- ✓ SKILL.md with methodology
- ✓ Structured for AI agents
- ✓ Code patterns & best practices
- ~ OpenClaw frontmatter (varies)
- — No Python CLI scripts
- — No test suites

### OpenClaw-Medical-Skills <Badge type="tip" text="Ready" />

- ✓ SKILL.md format
- ✓ OpenClaw-compatible
- ✓ Categorized skill directory
- ~ Quality varies (869 entries)
- — Methodology-only (no scripts)

### LabClaw <Badge type="tip" text="Ready" />

- ✓ SKILL.md structured format
- ✓ OpenClaw-compatible metadata
- ✓ Modular skill directory
- ✓ When/how/output guidance
- — No CLI scripts (methodology-only)

### claude-scientific-skills <Badge type="warning" text="Partial" />

- ✓ SKILL.md files present
- ~ Custom format (not full OpenClaw)
- ✓ Database API patterns
- ✓ MCP server integration
- — Missing openclaw.metadata block
- — No trigger_keywords

### BioClaw <Badge type="warning" text="Partial" />

- ✓ Built on OpenClaw ecosystem
- ~ Container-based skills
- — Not standard SKILL.md format
- — No OpenClaw metadata block
- — WhatsApp-only interface

### Biomni <Badge type="info" text="Framework" />

- ✓ Comprehensive tool library
- ✓ Research-grade evaluation
- — Custom Python framework
- — No SKILL.md files
- — No OpenClaw integration
- — Needs full adaptation

---

Data sourced from GitHub · March 2026 · descriptions, skill counts and checklists. Stars and forks: {{ data.source }}. Sources: [ClawHub Registry](https://github.com/openclaw/clawhub).

To submit a skill, follow the OpenClaw SKILL.md template and open a PR.
