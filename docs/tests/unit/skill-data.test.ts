// The skill pages' hand-kept data against the catalogue: it names only skills that exist, each with a
// known theme and one to three plain tags, and a link between two skills is one that a SKILL.md names.
// A new skill may still be missing here (its page leaves the picture out), so adding one never fails.
import { readFileSync } from 'node:fs'
import { join } from 'node:path'
import { describe, expect, it } from 'vitest'
import demos from '../../.vitepress/data/skill-demos.json' with { type: 'json' }
import graph from '../../.vitepress/data/skill-graph.json' with { type: 'json' }
import tags from '../../.vitepress/data/skill-tags.json' with { type: 'json' }

const REPO = join(import.meta.dirname, '../../..')
const { skills } = JSON.parse(readFileSync(join(REPO, 'skills/catalog.json'), 'utf8')) as { skills: { name: string }[] }
const names = new Set(skills.map((s) => s.name))
/** The names in the data that are not a skill's. */
const unknown = (data: object): string[] => Object.keys(data).filter((name) => !names.has(name))
const text = (name: string): string => readFileSync(join(REPO, 'skills', name, 'SKILL.md'), 'utf8')
const linked = (a: string, b: string): boolean => text(a).includes(b) || text(b).includes(a)

describe('skill data', () => {
  it('has demos of skills in the catalogue only', () => {
    expect(unknown(demos)).toStrictEqual([])
  })

  it('places skills in the themes', () => {
    const themes = new Set(graph.themes.map((t) => t.id))

    expect(unknown(graph.skills)).toStrictEqual([])
    expect(Object.values(graph.skills).filter((s) => !themes.has(s.theme))).toStrictEqual([])
  })

  it('gives a skill one to three plain tags', () => {
    expect(unknown(tags)).toStrictEqual([])
    expect(Object.values(tags).filter((t) => ![1, 2, 3].includes(t.length))).toStrictEqual([])
  })

  it('links only skills that one of their SKILL.md files names', () => {
    const unnamed = Object.entries(graph.skills).flatMap(([a, { links }]) =>
      links.filter((b) => !linked(a, b)).map((b) => `${a} - ${b}`),
    )

    expect(unnamed).toStrictEqual([])
  })
})
