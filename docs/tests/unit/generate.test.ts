// The skill pages' script (.vitepress/scripts/generate.mts). Importing it reads the repository but
// writes nothing: it only writes when it is run.
import { existsSync, mkdtempSync, readFileSync, readdirSync, rmSync, writeFileSync } from 'node:fs'
import { tmpdir } from 'node:os'
import { join } from 'node:path'
import { describe, expect, it } from 'vitest'
import { pageOf } from '../../.vitepress/one-site.ts'
import { all, forVue, page, skill, titleOf, write } from '../../.vitepress/scripts/generate.mts'
import type { LegacyUrl } from '../../.vitepress/types.ts'

const SITE = join(import.meta.dirname, '../..')

describe('a SKILL.md made safe for Vue', () => {
  it('escapes mustaches and unknown tags outside code', () => {
    expect(forVue('Hello {{ name }}')).toBe('Hello &#123;&#123; name }}')
    expect(forVue('<sample-id> and <Foo bar="1">')).toBe('&lt;sample-id> and &lt;Foo bar="1">')
  })

  it('keeps HTML, links in angle brackets and code as written', () => {
    for (const text of [
      '<b>bold</b> <br>',
      '<https://example.org>',
      'Use `{{ x }}`',
      '```\n# {{ raw }} <Unknown>\n```',
    ]) {
      expect(forVue(text)).toBe(text)
    }
  })

  it('makes a second top heading a section', () => {
    expect(forVue('# Notes\n\n## More')).toBe('## Notes\n\n## More')
  })
})

describe('skill titles', () => {
  it('is the heading, without its marks', () => {
    expect(titleOf('🧬 `VCF` Annotator', 'vcf-annotator')).toBe('VCF Annotator')
  })

  it("is the folder's name when the heading is missing or template text", () => {
    for (const heading of ['', 'Skill Name', 'Why This Exists', 'Overview']) {
      expect(titleOf(heading, 'ncbi-datasets')).toBe('Ncbi datasets')
    }
  })
})

interface Front {
  title: string
  source: string
  demo?: { note: string }
  graph?: { neighbours: { name: string }[] }
}

describe('a skill page', () => {
  const pages = [...all.values()].map((s) => page(s, all))
  /** The front matter of each skill's page (written as JSON). */
  const fronts = pages.map((text) => JSON.parse(text.split('\n---\n', 1)[0]?.slice('---\n'.length) ?? '') as Front)
  const notes = new Map(fronts.flatMap((f) => (f.demo ? [[f.source, f.demo.note] as const] : [])))
  const links = fronts.flatMap((f) => (f.graph ? [f.graph.neighbours.map((n) => n.name)] : []))

  it('has its title, its source and its facts, for every skill of the catalogue', () => {
    expect(fronts.map((f) => f.title)).toStrictEqual([...all.values()].map((s) => s.title))
    expect(fronts.map((f) => f.source)).toStrictEqual([...all.keys()].map((name) => `skills/${name}/SKILL.md`))
    expect(pages.filter((text) => !/\| Maturity tier \| .*\n[\s\S]*## Skill specification/u.test(text))).toStrictEqual(
      [],
    )
  })

  it("says what a demo's data is: real, an example, or not built yet", () => {
    expect(notes.get('skills/clinical-trial-finder/SKILL.md')).toBe('Real ClinicalTrials.gov counts')
    expect([...new Set(notes.values())].toSorted()).toStrictEqual([
      'Example data',
      'Not built yet: shows the planned output',
      'Real ClinicalTrials.gov counts',
    ])
  })

  it('links it to at most ten skills, all in the catalogue', () => {
    expect(Math.max(...links.map((l) => l.length))).toBe(10)
    expect(links.flat().filter((name) => !all.has(name))).toStrictEqual([])
  })

  it('takes the least a catalogue entry can say, and leaves out what it does not have', () => {
    const bare = skill({ name: 'gwas-lookup' })
    const text = page({ ...bare, name: 'no-demo' }, all)

    expect(bare).toMatchObject({ status: 'planned', tier: 'spec-only', category: 'other', keywords: [], chaining: [] })
    expect(text).toContain('| Status | Extended |')
    expect(text).not.toMatch(/SkillDemo|\| Version \||\| Demo \|/u)
  })

  it('is written in place of the last ones, beside the data files the config reads', () => {
    const docs = mkdtempSync(join(tmpdir(), 'clawbio-generate-'))
    write(docs)
    writeFileSync(join(docs, 'skills/removed-skill.md'), '')
    writeFileSync(join(docs, 'skills/index.md'), 'The library')
    write(docs)
    const written = readdirSync(join(docs, 'skills'))
    const facts = readFileSync(join(docs, '.vitepress/generated/facts.json'), 'utf8')
    rmSync(docs, { recursive: true })

    expect(written).toHaveLength(all.size + 1)
    expect(written).not.toContain('removed-skill.md')
    expect(JSON.parse(facts)).toMatchObject({ skillCount: all.size })
  })
})

describe('the page of a repository file', () => {
  it('is its path for a file in docs/, and its skill for a SKILL.md', () => {
    expect(pageOf('docs/usage.md')).toBe('/docs/usage')
    expect(pageOf('docs/tutorials/index.md')).toBe('/docs/tutorials/')
    expect(pageOf('docs/tutorials')).toBe('/docs/tutorials/')
    expect(pageOf('docs')).toBe('/docs/')
    expect(pageOf('skills')).toBe('/docs/skills/')
    expect(pageOf('skills/pharmgx-reporter/SKILL.md')).toBe('/docs/skills/pharmgx-reporter')
    expect(pageOf('CONTRIBUTING.md')).toBe('/docs/contributing/')
  })

  it('is none for a file the site does not build', () => {
    for (const file of [
      'CHANGELOG.md',
      'docs/genomebook.md',
      'docs/talks',
      'docs/no-such.md',
      'skills/pharmgx-reporter/x.md',
    ]) {
      expect(pageOf(file)).toBeUndefined()
    }
  })
})

describe('old docs.clawbio.ai addresses', () => {
  const legacy = JSON.parse(readFileSync(join(SITE, '.vitepress/data/legacy-urls.json'), 'utf8')) as LegacyUrl[]
  const moved = JSON.parse(readFileSync(join(SITE, 'redirects/docs.json'), 'utf8')) as Record<string, string>
  const answers = (to: string): boolean => {
    const path = to.replace(/#.*$/u, '')
    const file = path.slice(1)
    return (
      Object.hasOwn(moved, `/docs${path}`) ||
      [`${file}.md`, `${file}index.md`, `public/${file}`].some((f) => existsSync(join(SITE, f)))
    )
  }

  it('each lead to a page, or to an address that does', () => {
    expect(legacy.filter(([, to]) => !answers(to))).toStrictEqual([])
    expect(answers('/no/such/page')).toBe(false)
  })
})
