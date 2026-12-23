/** Shapes of the repository data the docs generator reads and writes. */

/** One entry of skills/catalog.json (written by scripts/generate_catalog.py). */
export interface CatalogSkill {
  name: string
  description?: string
  status?: string
  maturity_tier?: string
  maturity_evidence?: { has_tests?: boolean; has_demo?: boolean; [k: string]: unknown }
  version?: string
  cli_alias?: string
  demo_command?: string
  license?: string
  tags?: string[]
  chaining_partners?: string[]
}

export interface Catalog {
  version: string
  generated_by: string
  skill_count: number
  galaxy_tool_count: number
  skills: CatalogSkill[]
}

/** YAML frontmatter of skills/<name>/SKILL.md (the fields the site reads). */
export interface SkillFrontmatter {
  name?: string
  description?: string
  license?: string
  metadata?: {
    version?: string
    author?: string
    tags?: string[]
    runtime?: { alias?: string }
  }
}

/** .vitepress/generated/skills.json */
export interface SkillIndexEntry {
  name: string
  title: string
  description: string
  status: string
  tier: string
  version: string
  alias: string
  demo: string
  license: string
  author: string
  /** The site's own plain tags (.vitepress/data/skill-tags.json). */
  tags: string[]
  /** The skill's own tags, from its frontmatter. */
  keywords: string[]
  category: string
  chaining: string[]
}

/** .vitepress/generated/facts.json: values that pages write as `{{ facts.pythonMin }}`. */
export interface Facts {
  skillCount: number
  pythonMin: string
}

interface LeaderboardRow {
  skill: string
  page: string
  pass: string
  rate: string
  findings: string[]
  status: string
  tone: string
}

export interface Leaderboard {
  meta: { label: string; value: string; href: string }[]
  headline: string
  summary: string
  rows: LeaderboardRow[]
}

/** [old docs.clawbio.ai URL, new route, source file] */
export type LegacyUrl = [from: string, to: string, source: string]
