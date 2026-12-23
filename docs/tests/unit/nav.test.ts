// The one navigation (.vitepress/nav.ts): every page of the site is in exactly one section, and the
// top bar and the sidebar name the same sections.
import { globSync, readFileSync } from 'node:fs'
import { join, matchesGlob } from 'node:path'
import { describe, expect, it } from 'vitest'
import type { DefaultTheme } from 'vitepress'
import { navTree, normal, sectionOf, sideBar, topBar } from '../../.vitepress/nav.ts'
import type { NavSection } from '../../.vitepress/nav.ts'
import { UNBUILT, rewrite } from '../../.vitepress/one-site.ts'

const SITE = join(import.meta.dirname, '../..')
const read = (p: string): unknown => JSON.parse(readFileSync(join(SITE, '.vitepress/generated', p), 'utf8'))
const skills = read('skills.json') as { name: string; title: string; status: string }[]
const tree = navTree({ skills, skillCount: skills.length })
const bar = topBar(tree)
const side = sideBar(tree)

/** Every page VitePress builds (srcDir docs/, except UNBUILT), as its URL path. */
const pages = globSync('**/*.md', {
  cwd: SITE,
  exclude: (f) => /^(?:node_modules|\.vitepress|\.cache|\.output|test-results|checks|tests|public)$/u.test(f),
})
  .filter((f) => !UNBUILT.some((g) => matchesGlob(f, g)))
  .map((f) => `/${rewrite(f.split('\\').join('/'))}`.replace(/\.md$/u, ''))

const titleOf = (items: unknown): string => String((items as DefaultTheme.SidebarItem[])[0]?.text)
const labels = bar.map((i) => i.text)
const byName = (a: string, b: string): number => a.localeCompare(b)
const hasDocs = (s: NavSection): boolean =>
  s.folders.some((f) => f.startsWith('/docs/')) ||
  s.groups.some((g) => g.items.some((i) => i.link.startsWith('/docs/')))
/** The sidebar VitePress picks for a page (default-theme support/sidebar.ts: most path segments first). */
const sidebarKeys = Object.keys(side).toSorted((a, b) => b.split('/').length - a.split('/').length)
const sidebarOf = (path: string): string => titleOf(side[sidebarKeys.find((k) => path.startsWith(k)) ?? ''])
const built = new Set(pages.map((p) => normal(p)))
/** The top-bar entries whose activeMatch a page lights. */
const lit = (p: string): string[] =>
  bar.filter((i) => new RegExp(String(i.activeMatch), 'u').test(normal(p))).map((i) => i.text)
const sectionText = (p: string): string => sectionOf(tree, p)?.text ?? ''
/** Every page the tree lists. */
const listed = tree.flatMap((s) => s.groups.flatMap((g) => g.items)).map((i) => i.link)
const docsPages = pages.filter((p) => p.startsWith('/docs/'))

describe('one navigation', () => {
  it('has the four top-bar sections, in order', () => {
    expect(labels).toStrictEqual(['Docs', 'Skills', 'Events', 'Community'])
  })

  it('names each sidebar after its top-bar section (every section with docs pages has one)', () => {
    const titles = [...new Set(Object.values(side).map((items) => titleOf(items)))]

    expect(titles.toSorted(byName)).toStrictEqual(
      tree
        .filter((s) => hasDocs(s))
        .map((s) => s.text)
        .toSorted(byName),
    )
    expect(labels).toStrictEqual(expect.arrayContaining(titles))
  })

  it("links each top-bar entry to its section's page", () => {
    expect(bar.map((i) => i.link)).toStrictEqual(tree.map((s) => s.link))
  })

  it('lists each page once', () => {
    const links = tree.flatMap((s) => s.groups.flatMap((g) => g.items.map((i) => normal(i.link))))

    expect(links.filter((l, i) => links.indexOf(l) !== i)).toStrictEqual([])
  })

  it('puts every page of the site in a section', () => {
    expect(pages.length).toBeGreaterThan(skills.length)
    // The landing page is the logo's, in no section, as vite.dev's home is; the Benchmarks page is the footer's.
    expect(pages.filter((p) => sectionOf(tree, p) === undefined)).toStrictEqual(['/index', '/benchmarks/index'])
  })

  it('lists only pages the build has', () => {
    expect(listed.filter((link) => !built.has(normal(link)))).toStrictEqual([])
  })

  it("lights only a page's own section in the top bar (the landing and Benchmarks pages light none)", () => {
    const wrong = pages.filter((p) => lit(p).join(',') !== sectionText(p))

    expect(wrong.map((p) => `${p}: ${lit(p).join(',')}`)).toStrictEqual([])
  })

  it("shows a page's own section in its sidebar", () => {
    expect(docsPages.filter((p) => sidebarOf(`${p}.md`) !== sectionOf(tree, p)?.text)).toStrictEqual([])
  })
})
