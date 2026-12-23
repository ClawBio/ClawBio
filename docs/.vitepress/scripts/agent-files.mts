// Post-build: writes the crawler and agent discovery files into .vitepress/dist.
//   robots.txt                                   allow all, point at the sitemap VitePress writes
//   sitemap.xml                                  without the pages that ask not to be indexed
//                                                (frontmatter head: meta robots noindex, such as the kitchen sink)
//   docs/.well-known/agent-skills/index.json     Agent Skills discovery index built from skills/catalog.json
//   docs/.well-known/agent-skills/<name>/SKILL.md each skill's SKILL.md, with its sha256 digest in the index
//   llms.txt                                     de-duplicated: vitepress-plugin-llms writes the table of
//                                                contents once per sidebar key, and every key holds the
//                                                whole tree, so each page was listed about 114 times
// The agent-files step of the one build (scripts/build.mts), separate from generate.mts, so it only touches dist.
import { createHash } from 'node:crypto'
import { copyFileSync, existsSync, mkdirSync, readFileSync, writeFileSync } from 'node:fs'
import { join } from 'node:path'
import { fileURLToPath } from 'node:url'

const ROOT = fileURLToPath(new URL('../../../', import.meta.url))
const DIST = fileURLToPath(new URL('../dist/', import.meta.url))
const base = (process.env['DOCS_BASE'] ?? '/docs/').replace(/\/?$/u, '/')
/** The site's base: the docs' without docs/ (the one site serves both). */
const siteBase = base.replace(/docs\/$/u, '')
const origin = 'https://clawbio.ai'

/** The built page of a sitemap URL: /a -> a.html, /a/ -> a/index.html. */
const builtPage = (loc: string): string => {
  const path = decodeURI(new URL(loc).pathname).replace(/^\//u, '')
  return path === '' || path.endsWith('/') ? `${path}index.html` : `${path}.html`
}
const NOINDEX = /<meta name="robots" content="noindex"/u

/** sitemap.xml without the <url> entries of pages that carry a robots noindex meta tag. */
export function pruneSitemap(xml: string, isNoindex: (loc: string) => boolean): { xml: string; dropped: string[] } {
  const dropped: string[] = []
  const out = xml.replaceAll(/<url>\s*<loc>([^<]+)<\/loc>[\s\S]*?<\/url>/gu, (entry, loc: string) => {
    if (!isNoindex(loc)) {
      return entry
    }
    dropped.push(loc)
    return ''
  })
  return { xml: out, dropped }
}

interface Skill {
  name: string
  description?: string
}

/** Copies each catalogued skill's SKILL.md into the build and writes their index; how many there are. */
function writeSkills(): number {
  const catalog = JSON.parse(readFileSync(join(ROOT, 'skills/catalog.json'), 'utf8')) as { skills: Skill[] }
  const out = join(DIST, 'docs/.well-known/agent-skills')
  const source = (name: string): string => join(ROOT, 'skills', name, 'SKILL.md')
  const listed = catalog.skills.filter((s) => /^[a-z0-9][a-z0-9-]*$/u.test(s.name) && existsSync(source(s.name)))
  const skills = listed.map((s) => {
    mkdirSync(join(out, s.name), { recursive: true })
    copyFileSync(source(s.name), join(out, s.name, 'SKILL.md'))
    return {
      name: s.name,
      type: 'skill-md',
      description: (s.description ?? '').trim(),
      url: `${base}.well-known/agent-skills/${s.name}/SKILL.md`,
      digest: `sha256:${createHash('sha256')
        .update(readFileSync(source(s.name)))
        .digest('hex')}`,
    }
  })
  writeFileSync(
    join(out, 'index.json'),
    `${JSON.stringify({ $schema: 'https://schemas.agentskills.io/discovery/0.2.0/schema.json', skills }, null, 2)}\n`,
  )
  return skills.length
}

/** A list of lines under one heading path. */
interface Group {
  readonly path: readonly string[]
  readonly body: string[]
}

/** The lines of a table of contents by heading path, in first-seen order; a link listed before is dropped. */
function groupLines(lines: readonly string[]): Group[] {
  const groups = new Map<string, Group>()
  const seen = new Set<string>()
  let heads: string[] = []
  for (const line of lines.filter((l) => l.trim() !== '')) {
    const depth = /^(#+) /u.exec(line)?.[1]?.length
    const target = /^\s*- \[[^\]]*\]\(([^)]+)\)/u.exec(line)?.[1]
    if (depth !== undefined) {
      heads = [...heads.slice(0, depth - 2), line]
    } else if (target === undefined || !seen.has(target)) {
      seen.add(target ?? '')
      const key = heads.join('\u0000')
      const group = groups.get(key) ?? { path: heads, body: [] }
      group.body.push(line)
      groups.set(key, group)
    }
  }
  return [...groups.values()]
}

/** The groups as lines, each heading printed once, above the first group under it. */
function printGroups(groups: readonly Group[]): string[] {
  const printed = new Set<string>()
  return groups.flatMap(({ path, body }) => {
    const headings = path.filter((_, i) => {
      const key = path.slice(0, i + 1).join('\u0000')
      const isNew = !printed.has(key)
      printed.add(key)
      return isNew
    })
    return [...headings.flatMap((h) => [h, '']), ...body, '']
  })
}

/**
 * llms.txt with each link listed once. vitepress-plugin-llms writes the table of contents once per
 * sidebar key, and every key holds the whole tree, so the same headings and pages repeat (each
 * page about 114 times). Lines are regrouped under their heading path (e.g. Skills > Planned), each
 * path printed once in first-seen order, and a link whose target was already listed is dropped.
 */
export function dedupeLlmsTxt(text: string): string {
  const lines = text.split('\n')
  const first = lines.findIndex((l) => /^##+ /u.test(l))
  if (first === -1) {
    return text
  }
  const out = [...lines.slice(0, first), ...printGroups(groupLines(lines.slice(first)))]
  return `${out.join('\n').trimEnd()}\n`
}

/** True for a page of the build that asks not to be indexed. */
function asksNoindex(loc: string): boolean {
  const file = join(DIST, builtPage(loc))
  return existsSync(file) && NOINDEX.test(readFileSync(file, 'utf8'))
}

/** Rewrites a file of the build, if the build wrote it. */
function rewrite(name: string, change: (text: string) => string): void {
  const file = join(DIST, name)
  if (existsSync(file)) {
    writeFileSync(file, change(readFileSync(file, 'utf8')))
  }
}

if (import.meta.main) {
  writeFileSync(
    join(DIST, 'robots.txt'),
    `User-agent: *\nAllow: ${siteBase}\n\nSitemap: ${origin}${siteBase}sitemap.xml\n`,
  )
  rewrite('sitemap.xml', (xml) => {
    const pruned = pruneSitemap(xml, asksNoindex)
    console.log(`agent-files: sitemap.xml without ${String(pruned.dropped.length)} noindex page(s)`)
    return pruned.xml
  })
  console.log(`agent-files: robots.txt, agent-skills index with ${String(writeSkills())} skills`)
  rewrite('llms.txt', (before) => {
    const after = dedupeLlmsTxt(before)
    console.log(`agent-files: llms.txt ${String(before.length)} -> ${String(after.length)} characters`)
    return after
  })
}
