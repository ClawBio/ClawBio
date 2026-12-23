// Writes the one kind of page nobody writes by hand: docs/skills/<name>.md from skills/<name>/SKILL.md
// (gitignored), and the two data files that pages and the config read (skills.json, facts.json).
// Every other page is a Markdown file in docs/: its path is its address.
import { existsSync, mkdirSync, readFileSync, readdirSync, rmSync, writeFileSync } from 'node:fs'
import { join } from 'node:path'
import matter from 'gray-matter'
import type { Catalog, CatalogSkill, Facts, SkillFrontmatter, SkillIndexEntry } from '../types.ts'

const DOCS = join(import.meta.dirname, '../..')
const REPO = join(DOCS, '..')
const read = (path: string): string => readFileSync(join(REPO, path), 'utf8')
const data = (file: string): unknown => JSON.parse(read(`docs/.vitepress/data/${file}`))

const catalog = JSON.parse(read('skills/catalog.json')) as Catalog
const tags = data('skill-tags.json') as Record<string, string[]>
const demos = data('skill-demos.json') as Record<string, { note?: string }>
const graph = (data('skill-graph.json') as { skills: Record<string, { theme: string; links: string[] }> }).skills

// ---------- Markdown ----------
const HTML =
  /^\/?(?:a|img|br|p|div|span|details|summary|su[bp]|kbd|b|i|em|strong|code|pre|table|t(?:head|body|r|d|h)|picture|source|hr|[uo]l|li|h\d|blockquote)\b/iu
const CODE_OR_TAG =
  /(^[ \t]*(`{3,}|~{3,})[\s\S]*?\n[ \t]*\2.*$|`+[^`\n]*`+)|<(?=\/?[a-z])(?!https?:|mailto:)([^<>\n]*)|\{\{|^# /gimu

/** GitHub Markdown made safe for Vue: outside code, `<sample>` and `{{ x }}` are text and a `#` is a `##`. */
export const forVue = (markdown: string): string =>
  markdown.replaceAll(CODE_OR_TAG, (all, code?: string, _fence?: string, tag?: string) => {
    if (code !== undefined || (tag !== undefined && HTML.test(tag))) {
      return all
    }
    return { '# ': '## ', '{{': '&#123;&#123;' }[all] ?? `&lt;${tag ?? ''}`
  })

// ---------- skills ----------
/** The first heading when it names the skill, else the folder's name ("ncbi-datasets" -> "Ncbi datasets"). */
export function titleOf(heading: string, name: string): string {
  const title = heading.replaceAll(/[`*_]|^[^\p{L}\p{N}]+/gu, '').trim()
  const words = name.replaceAll('-', ' ')
  return title === '' || /^(?:skill name|why this exists|overview)$/iu.test(title)
    ? words.charAt(0).toUpperCase() + words.slice(1)
    : title
}

/** A skill of the catalogue, with what its SKILL.md adds. */
export function skill(
  c: CatalogSkill,
): SkillIndexEntry & { body: string; evidence: CatalogSkill['maturity_evidence'] } {
  const file = matter(read(`skills/${c.name}/SKILL.md`))
  const [, heading = '', body = file.content] = /^\s*# (.+)\r?\n([\s\S]*)$/u.exec(file.content) ?? []
  return {
    name: c.name,
    title: titleOf(heading, c.name),
    description: c.description?.trim() ?? '',
    status: c.status ?? 'planned',
    tier: c.maturity_tier ?? 'spec-only',
    version: c.version ?? '',
    alias: c.cli_alias ?? '',
    demo: c.demo_command ?? '',
    license: c.license ?? '',
    author: (file.data as SkillFrontmatter).metadata?.author ?? '',
    tags: tags[c.name] ?? [],
    keywords: c.tags ?? [],
    category: c.tags?.[0] ?? 'other',
    chaining: c.chaining_partners ?? [],
    evidence: c.maturity_evidence,
    body,
  }
}
type Skill = ReturnType<typeof skill>

const code = (text: string): string => (text === '' ? '' : `\`${text}\``)
const yes = (v: boolean | undefined): string => (v === true ? 'yes' : 'no')

/** The table at the top of a skill's page: its facts from the catalogue, the empty ones left out. */
function factRows(s: Skill, all: ReadonlyMap<string, Skill>): string {
  const rows = {
    Status: s.status === 'mvp' ? 'Core' : 'Extended',
    'Maturity tier': s.tier,
    Version: code(s.version),
    'CLI alias': code(s.alias),
    Demo: code(s.demo),
    License: s.license,
    Author: s.author,
    Tags: s.tags.join(', '),
    'Technical keywords': s.keywords.map((k) => code(k)).join(' '),
    'Has tests / demo': `${yes(s.evidence?.has_tests)} / ${yes(s.evidence?.has_demo)}`,
    'Chains with': s.chaining.map((n) => (all.has(n) ? `[${n}](/skills/${n})` : n)).join(', '),
  }
  return Object.entries(rows)
    .filter(([, v]) => v)
    .map(([k, v]) => `| ${k} | ${v.replaceAll('|', String.raw`\|`)} |`)
    .join('\n')
}

/** The "Works with" picture: the skill and up to ten that it links to, or that link to it. */
function worksWith(s: Skill, all: ReadonlyMap<string, Skill>): object | undefined {
  const near = Object.keys(graph).filter((n) => graph[n]?.links.includes(s.name) === true)
  const node = (name: string): object => ({ name, title: all.get(name)?.title, theme: graph[name]?.theme })
  const neighbours = [...new Set([...(graph[s.name]?.links ?? []), ...near])].filter((n) => all.has(n)).slice(0, 10)
  return neighbours.length > 0
    ? { title: 'Works with', skill: node(s.name), neighbours: neighbours.map((n) => node(n)) }
    : undefined
}

/** The skill's demo with a note on its data: the demo's own (real data says so), or what the skill's tier means. */
function demoOf(s: Skill): object | undefined {
  const demo = demos[s.name]
  const note = s.tier === 'spec-only' ? 'Not built yet: shows the planned output' : 'Example data'
  return demo && { ...demo, note: demo.note ?? note }
}

/** A skill's page: its demo, its facts, a hand-written guide if it has one, and its SKILL.md. */
export function page(s: Skill, all: ReadonlyMap<string, Skill>): string {
  const demo = demoOf(s)
  const front = {
    title: s.title,
    description: s.description,
    source: `skills/${s.name}/SKILL.md`,
    outline: [2, 3],
    demo,
    graph: worksWith(s, all),
  }
  const guide = `.vitepress/parts/skills/${s.name}.md`
  return `---
${JSON.stringify(front)}
---
${demo ? `<script setup>\nimport words from '../.vitepress/data/demo-words.json'\n</script>\n` : ''}
# ${s.title} <Badge ${s.status === 'mvp' ? 'type="tip" text="Core"' : 'type="info" text="Extended"'} />

> ${forVue(s.description)}

${demo ? `<SkillDemo :demo="$frontmatter.demo" :words="words" name="${s.alias || s.name}" />` : ''}

| Field | Value |
| --- | --- |
${factRows(s, all)}

${existsSync(join(DOCS, guide)) ? `<!--@include: @/${guide}-->` : ''}

## Skill specification

${forVue(s.body)}`
}

// ---------- write ----------
/** Every skill of the catalogue, by name. */
export const all: ReadonlyMap<string, Skill> = new Map(catalog.skills.map((c) => [c.name, skill(c)]))
const facts: Facts = {
  skillCount: all.size,
  pythonMin: /requires-python\s*=\s*"\D*([\d.]+)/u.exec(read('pyproject.toml'))?.[1] ?? '',
}

/** Writes each skill's page and the two data files into the docs folder (in place of the last ones). */
export function write(docs: string): void {
  const skills = join(docs, 'skills')
  const generated = join(docs, '.vitepress/generated')
  mkdirSync(skills, { recursive: true })
  mkdirSync(generated, { recursive: true })
  for (const file of readdirSync(skills).filter((f) => f !== 'index.md')) {
    rmSync(join(skills, file))
  }
  for (const s of all.values()) {
    writeFileSync(join(skills, `${s.name}.md`), page(s, all))
  }
  const index = [...all.values()].map(({ body: _body, evidence: _evidence, ...entry }) => entry)
  writeFileSync(join(generated, 'skills.json'), JSON.stringify(index))
  writeFileSync(join(generated, 'facts.json'), JSON.stringify(facts))
}

if (import.meta.main) {
  write(DOCS)
  console.log(`[generate] ${all.size} skill pages`)
}
