---
title: SKILL.md specification
description: Formal specification of the SKILL.md declarative contract
---

# SKILL.md Specification

SKILL.md is a declarative contract that encodes a domain expert's analytical decisions in a format any agent framework can read, validate, and execute. This page documents the formal specification.

## Structure

Every SKILL.md file consists of two parts:

1. **YAML frontmatter** -- machine-readable metadata between `---` delimiters
2. **Markdown body** -- human-readable methodology, domain decisions, and safety rules

## YAML Frontmatter Fields

The frontmatter follows the [Agent Skills](https://agentskills.io) format, which allows only these fields at the top level:

| Field           | Required | Description                                                          |
| --------------- | -------- | -------------------------------------------------------------------- |
| `name`          | yes      | Unique skill identifier, the same as its folder (lowercase, hyphens) |
| `description`   | yes      | One line that tells people and agents what the skill does            |
| `license`       | no       | SPDX license identifier (`MIT`)                                      |
| `compatibility` | no       | What the skill needs, such as the hosts it fetches from              |
| `metadata`      | no       | The fields of ClawBio, listed below                                  |

### Fields in `metadata`

| Field          | Type   | Description                                                      |
| -------------- | ------ | ---------------------------------------------------------------- |
| `version`      | string | Semantic version (e.g., `1.0.0`)                                 |
| `author`       | string | Skill author name                                                |
| `domain`       | string | Primary domain (e.g., `pharmacogenomics`, `population-genetics`) |
| `tags`         | list   | Searchable keywords                                              |
| `inputs`       | list   | Input file types and descriptions                                |
| `outputs`      | list   | Output file types and descriptions                               |
| `dependencies` | map    | Python version and packages                                      |
| `demo_data`    | list   | Paths of the demo input files                                    |
| `endpoints`    | map    | How to run the skill                                             |
| `openclaw`     | map    | What the skill needs in OpenClaw, and its trigger keywords       |

### Example Frontmatter

```yaml
---
name: pharmgx-reporter
description: Pharmacogenomic report from consumer genetic data (23andMe or AncestryDNA)
license: MIT
metadata:
  version: '0.1.0'
  author: Manuel Corpas
  domain: pharmacogenomics
  tags:
    - pharmacogenomics
    - CPIC
  inputs:
    - name: input_file
      type: file
      format:
        - txt
      description: 23andMe or AncestryDNA raw genotype file
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Report with a drug-gene interaction table
---
```

## Markdown Body Sections

### Domain Decisions

The core of a SKILL.md. Documents every analytical decision the skill encodes:

- Classification thresholds (e.g., "Poor Metaboliser if activity score < 1.0")
- Allele-to-phenotype mappings
- Statistical parameters (e.g., p-value thresholds, effect size cutoffs)
- Reference datasets and their versions

```markdown
## Domain Decisions

### Metaboliser Classification

- Poor Metaboliser: activity score < 1.0
- Intermediate Metaboliser: activity score 1.0 -- 1.5
- Normal Metaboliser: activity score 1.5 -- 2.0
- Ultrarapid Metaboliser: activity score > 2.0

Source: CPIC 2024-01, Table 2
```

### Safety Rules

What the skill must never do and when it must defer to a human expert:

```markdown
## Safety Rules

1. Never recommend dosing changes -- only report phenotype and flag interactions
2. Always include disclaimer: "Consult a healthcare professional"
3. Flag unknown or novel alleles as "unclassified" rather than guessing
4. Refuse to process files with fewer than 10 variants (insufficient data)
```

### Agent Boundary

Defines the scope of the skill -- what questions it can and cannot answer:

```markdown
## Agent Boundary

### In Scope

- Drug-gene interaction lookup for CPIC Level A/B genes
- Metaboliser phenotype classification
- Interaction severity flagging

### Out of Scope

- Dosing recommendations (requires clinical context)
- Drug-drug interactions (not a pharmacogenomic question)
- Diagnosis of genetic conditions
```

## Validation

Check the frontmatter of a skill, as the checks on a pull request do:

```bash
uv run agentskills validate skills/<skill-name>
```

## Versioning

SKILL.md follows semantic versioning:

- **Major**: breaking changes to inputs, outputs, or domain decisions
- **Minor**: new optional fields, expanded coverage, non-breaking enhancements
- **Patch**: bug fixes, typo corrections, documentation updates
