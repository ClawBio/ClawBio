import graph from './skill-graph.json' with { type: 'json' }
import type { GraphSkill } from '../components/skills/graph.ts'
import { readFromRepository } from '../site.ts'

export interface CatalogSkill {
  readonly name: string
  readonly description: string
  readonly status: string
  readonly maturity_tier: string
  readonly maturity_evidence: { readonly has_tests: boolean; readonly has_demo: boolean }
  readonly version: string
  readonly cli_alias: string | null
  readonly demo_command: string | null
  readonly license: string
  readonly tags: readonly string[]
  readonly chaining_partners: readonly string[]
  readonly has_demo: boolean
  readonly has_script: boolean
}

export interface Skill extends CatalogSkill {
  readonly title: string
  readonly core: boolean
  readonly plainTags: readonly string[]
  readonly theme: string
  readonly links: readonly string[]
}

function titleOf(skillFile: string, name: string): string {
  const text = skillFile.replace(/^---\r?\n[\s\S]*?\n---\r?\n/u, '')
  const heading = /^\s*# (.+)/u.exec(text)?.[1] ?? ''
  const title = heading.replaceAll(/[`*_]|^[^\p{L}\p{N}]+/gu, '').trim()
  const words = name.replaceAll('-', ' ')
  return title === '' || /^(?:skill name|why this exists|overview)$/iu.test(title)
    ? words.charAt(0).toUpperCase() + words.slice(1)
    : title
}

export const skillFile = (name: string): string => readFromRepository(`skills/${name}/SKILL.md`)

const catalog = JSON.parse(readFromRepository('skills/catalog.json')) as { skills: CatalogSkill[] }
const nodes: Readonly<Record<string, { theme: string; links: string[]; tags: string[] }>> = graph.skills

for (const { name } of catalog.skills.filter((skill) => !nodes[skill.name])) {
  console.warn(`::warning::${name} is missing from docs/src/data/skill-graph.json`)
}

export const skills: readonly Skill[] = catalog.skills.map((skill) =>
  Object.assign(skill, {
    title: titleOf(skillFile(skill.name), skill.name),
    description: skill.description.trim().replaceAll('`', ''),
    core: skill.status === 'mvp',
    plainTags: nodes[skill.name]?.tags ?? [],
    theme: nodes[skill.name]?.theme ?? 'lab',
    links: nodes[skill.name]?.links ?? [],
  }),
)

export const { themes } = graph

export const graphSkill = ({ name, title, description, theme, links }: Skill): GraphSkill => ({
  name,
  title,
  description,
  theme,
  links: [...links],
})

export function neighboursOf({ name, links }: Skill): Skill[] {
  const near = new Set([...links, ...skills.filter((skill) => skill.links.includes(name)).map((skill) => skill.name)])
  return [...near].flatMap((other) => skills.find((skill) => skill.name === other) ?? []).slice(0, 10)
}

export const towers = themes.map(({ id, name }) => {
  const own = skills.filter((skill) => skill.theme === id)
  return {
    id,
    name,
    skills: own.length,
    demo: own.filter((skill) => skill.has_demo).length,
    names: own.map((skill) => skill.name),
  }
})
