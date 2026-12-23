---
title: Tutorials
description: Step-by-step guides — from AI tool setup to advanced context management and ClawBio skills.
cards1:
  - title: Setup
    details: Get started with AI coding tools — install an agent, connect to a provider, and run your first prompt. (STEP 1 · Beginner · 20 min)
    link: /docs/tutorials/setup
  - title: Penguins Analysis
    details: Data analysis with AI assistants — explore a real dataset, write code with suggestions, and produce publication-ready plots. (STEP 2 · Beginner · 30 min)
    link: /docs/tutorials/penguins-analysis
  - title: Journal Club Slides
    details: Create presentations from papers — feed a PDF to an agent and receive a structured slide deck ready to present. (STEP 3 · Intermediate · 25 min)
    link: /docs/tutorials/journal-club-slides
  - title: Single Cell Portal
    details: Build an interactive scRNA-seq viewer — scaffold a web app that lets users explore dimensionality-reduction plots. (STEP 4 · Intermediate · 30 min)
    link: /docs/tutorials/single-cell-portal
  - title: Context Management
    details: Understand context windows and costs — learn how context rot develops and how to use /compact to keep runs cheap and accurate. (STEP 5 · Advanced · 20 min)
    link: /docs/tutorials/context-management
  - title: APM
    details: Dependency manager for AI context — use the Agent Package Manager to declare, version, and inject context modules automatically. (STEP 6 · Advanced · 30 min)
    link: /docs/tutorials/apm
cards2:
  - title: Rules and Memory
    details: Create rule files and memory to customise AI agent behaviour across sessions. (Beginner · 10 min)
    link: /docs/tutorials/rules
  - title: GitHub Education
    details: Apply for GitHub Education benefits and activate Copilot Pro with Claude — free for students. (Beginner · 10 min)
    link: /docs/tutorials/github-education
  - title: Building Custom Agents
    details: Create specialised AI agents with custom instructions, temperature settings, and tool access. (Intermediate · 20 min)
    link: /docs/tutorials/making-agents
  - title: 'Agents: Local to Production'
    details: Build an agent on local Gemma 4 with Google ADK, serve its tools over MCP, and test how behaviour changes when you swap the model. (Intermediate · 2 hours)
    link: /docs/tutorials/agents-local-to-production
  - title: tmux Sessions
    details: Run multiple AI coding sessions side-by-side using tmux for parallel workflows. (Intermediate · 10 min)
    link: /docs/tutorials/tmux-sessions
  - title: Telegram Bot (Bonus)
    details: Deploy RoboTerri, a Telegram bot that runs ClawBio skills via any LLM provider. (Intermediate · 20 min)
    link: /docs/tutorial-roboterri-install
cards3:
  - title: Run Your First Skill
    details: Clone the repo, install dependencies, run the PharmGx demo, and understand ClawBio's input-output flow. (STEP 1 · Beginner · 15 min)
    link: /docs/tutorials/run-your-first-skill
  - title: Build a Skill
    details: 'Write a complete ClawBio skill from scratch: SKILL.md contract, Python implementation, demo data, and validation. (STEP 2 · Intermediate · 30 min)'
    link: /docs/tutorials/build-a-skill
  - title: Variant Interpretation Workshop
    details: Annotate a real human genome in Google Colab. Variant annotation, pharmacogenomics, and clinical interpretation. No prior experience required. (STEP 3 · Beginner · 60 min)
    link: https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-variant-interpretation.ipynb
  - title: GWAS Workshop
    details: Scale from one genome to population-level analysis. GWAS variant lookup across 9 databases, polygenic risk scores, and SuSiE fine-mapping. (STEP 4 · Intermediate · 30 min)
    link: https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-gwas-workshop.ipynb
  - title: 30x WGS Workshop
    details: Explore a real 30x whole-genome sequence. Structural variants, QC metrics, and pharmacogenomics comparison. Goes beyond what SNP arrays can see. (STEP 5 · Intermediate · 40 min)
    link: https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/workshop-30x-wgs.ipynb
---

<script setup lang="ts">
import { VPFeatures } from 'vitepress/theme-without-fonts'
</script>

# Tutorials

Hands-on guides to get productive with AI coding tools and ClawBio. Each tutorial includes difficulty ratings and time estimates.

## Basics — AI Coding Tools

<VPFeatures :features="$frontmatter.cards1" />

## Extras — AI Coding Tools

<VPFeatures :features="$frontmatter.cards2" />

## ClawBio Tutorials

<VPFeatures :features="$frontmatter.cards3" />

## Notebooks

- [Your first skill](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-first-skill.ipynb)
- [Build a skill](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-build-a-skill.ipynb)
- [GWAS Workshop](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-gwas-workshop.ipynb)
- [Variant interpretation](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-variant-interpretation.ipynb)
- [30x WGS Workshop](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/workshop-30x-wgs.ipynb)

## Prerequisites

All tutorials assume you have:

- **Python 3.11+** installed
- **Git** installed
- A **GitHub account**
- A terminal / command line

The beginner tutorials cover setup from scratch. Intermediate and advanced tutorials assume you've completed the setup tutorial or the [Hackathon Setup](/tutorials/build-a-skill#hackathon-setup).

## Extra Resources

- [Anthropic's Guide to Building Effective Agents](https://www.anthropic.com/engineering/building-effective-agents)
- [Claude Code: A Highly Agentic Coding Assistant (DeepLearning.AI)](https://learn.deeplearning.ai/courses/claude-code-a-highly-agentic-coding-assistant)
