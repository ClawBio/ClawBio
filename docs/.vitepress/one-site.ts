// One site, as vite.dev is one: the clawbio.ai root pages (home/*.md) at the site's root and the
// docs (every other page) under docs/, from one srcDir, one config (config.ts) and one
// `vitepress build`. This module holds what that needs: the generated data the config reads, the
// URL rewrite, the docs' links moved under docs/, the docs' public/ folder served at docs/, and the
// root pages' extra head tags.
import { cpSync, existsSync, readFileSync, readdirSync, writeFileSync } from 'node:fs'
import { join, matchesGlob, posix, relative } from 'node:path'
import type { Plugin } from 'vite'
import type { DefaultTheme, HeadConfig, MarkdownRenderer } from 'vitepress'
import type { BenchData } from './data/leaderboard.ts'
import { navTree, sideBar, topBar } from './nav.ts'
import type { Facts } from './types.ts'

// The facts and the skill index come from .vitepress/scripts/generate.mts, which runs first.
const read = (p: string): unknown => JSON.parse(readFileSync(new URL(p, import.meta.url), 'utf8'))
export const facts = read('./generated/facts.json') as Facts
const skills = read('./generated/skills.json') as { name: string; title: string; status: string }[]

/** The one navigation (nav.ts): the top bar, the phone menu and the sidebar. */
const tree = navTree({ skills, skillCount: facts.skillCount })
export const nav = topBar(tree)

function isDeckPage(link: string): boolean {
  return /^\/workshop-(?:gwas-)?slides\//u.test(link)
}

/**
 * The sidebar, plus a key for each root page a section lists (the leaderboard, the definition, a
 * release): those are docs pages with their section's sidebar, as nav.ts lists them. The landing
 * page and the two slide decks have none (config.ts turns it off).
 */
function withRootPages(bar: DefaultTheme.SidebarMulti): DefaultTheme.SidebarMulti {
  const out = { ...bar }
  for (const s of tree) {
    const items = bar[s.folders[0] ?? ''] ?? bar[s.link]
    for (const g of s.groups) {
      for (const i of g.items) {
        if (items && i.link.startsWith('/') && i.link !== '/' && !i.link.startsWith('/docs/') && !isDeckPage(i.link)) {
          out[i.link] ??= items
        }
      }
    }
  }
  return out
}

export const sidebar = withRootPages(sideBar(tree))

// DOCS_BASE names where the docs are served (/docs/ on clawbio.ai, /<repo>/docs/ on a fork's
// preview); the site's base is that without docs/.
const docsBase = (process.env['DOCS_BASE'] ?? '/docs/').replace(/\/?$/u, '/')
export const base = docsBase.replace(/docs\/$/u, '')
/** The docs' public/ folder, served at docs/ (home/public/ is the site's public folder, at the root). */
export const PUBLIC = join(import.meta.dirname, '../public')
/** The site's source folder (srcDir). */
const SITE_DIR = join(import.meta.dirname, '..')

/** Source file -> URL path. A page's path is its address: home/ is the site's root, the rest is under /docs/. */
export const rewrite = (page: string): string =>
  page.startsWith('home/') ? page.slice('home/'.length) : `docs/${page.toLowerCase()}`

/** The first paragraph of a page as plain text: the description of a page whose front matter has none. */
export function firstParagraph(file: string): string {
  const text = readFileSync(file, 'utf8').replaceAll(/^(?:```|~~~)[\s\S]*?^(?:```|~~~)/gmu, '')
  const first = text.split(/\n\s*\n/u).find((block) => /^[\p{L}`[*]{1,2}\p{L}/u.test(block)) ?? ''
  const plain = first.replaceAll(/\]\([^)]*\)|[[\]`*]/gu, '').replaceAll(/\s+/gu, ' ')
  return plain.length > 200 ? `${plain.slice(0, 200).replace(/\s\S*$/u, '')}…` : plain
}

/** Markdown in docs/ that is not a page of the site. Every other file is one. */
export const UNBUILT = [
  'README.md',
  'archive/**',
  'talks/**',
  'genomebook.md',
  'skill-highlights.md',
  'atlas-benchmark-preflight.md',
]

/** The root pages' source folder: every page outside it renders under docs/. */
const HOME_SRC = join(import.meta.dirname, '../home/')

/**
 * True for a page that renders under docs/. Decided by the source file (env.realPath on a page
 * render, env.path when the local search renders a page for its index), as env.relativePath is the
 * rewritten path on a page render but the source path in the search index's render.
 */
export const isDocsPage = (env: unknown): boolean => {
  const { realPath, path, relativePath } = env as { realPath?: string; path?: string; relativePath?: string }
  const file = realPath ?? path
  return file === undefined ? (relativePath ?? '').startsWith('docs/') : !file.startsWith(HOME_SRC)
}

/** The root pages' URL paths (home/<page>/index.md -> /<page>/), each also without its final slash. */
const ROOT_PAGES = new Set(
  readdirSync(join(import.meta.dirname, '../home'), { recursive: true, encoding: 'utf8' })
    .filter((f) => f.endsWith('index.md') && f !== 'index.md' && !f.startsWith('.vitepress'))
    .flatMap((f) => {
      const path = `/${f
        .split('\\')
        .join('/')
        .replace(/index\.md$/u, '')}`
      return [path, path.slice(0, -1)]
    }),
)

/** A root page of clawbio.ai (/benchmarks/, /workshop-slides/, or an old .html address at the root). */
const isRootPage = (url: string): boolean =>
  ROOT_PAGES.has(url.replace(/[?#].*$/u, '')) || /^\/[^/]+\.html(?:[?#].*)?$/u.test(url)

/** A docs page's root-relative link or file, moved under docs/ (`/guide/` -> `/docs/guide/`). */
export const intoDocs = (url: string): string =>
  url.startsWith('/') && !url.startsWith('//') && !url.startsWith('/docs/') && !isRootPage(url) ? `/docs${url}` : url

const leaderboard = new URL('../../bench_runs/leaderboard.json', import.meta.url)

/** The benchmarks page's schema.org Dataset, dated by the run it shows. */
function benchmarksJsonLd(bench: Pick<BenchData, 'date'>): HeadConfig {
  const dataset = {
    '@context': 'https://schema.org',
    '@type': 'Dataset',
    name: 'ClawBio Benchmark Leaderboard',
    description:
      'Public scientific-correctness leaderboard for ClawBio bioinformatics skills, audited by an independent third-party benchmark suite.',
    url: 'https://clawbio.ai/benchmarks/',
    creator: { '@type': 'Organization', name: 'ClawBio', url: 'https://clawbio.ai' },
    license: 'https://opensource.org/licenses/MIT',
    isAccessibleForFree: true,
    dateModified: bench.date,
    keywords:
      'bioinformatics, benchmark, scientific-correctness, AI-agents, genomics, equity-scorer, fine-mapping, pharmgx, nutrigx, clawbio_bench',
  }
  return ['script', { type: 'application/ld+json' }, JSON.stringify(dataset, null, 2)]
}

/** Root pages whose first screen sets italic text (the landing and release titles, the definition's citation). */
const ITALIC_FIRST = new Set(['definitions/index.md', 'releases/v0.7.0/index.md'])

/** The root pages' own head tags: their fonts, and the benchmarks' Dataset. */
export function rootPageHead(assets: readonly string[], relativePath: string): HeadConfig[] {
  const head: HeadConfig[] = []
  // The headings' and the text's font, before the first paint: text drawn in a fallback font first
  // rewraps when its own font arrives (layout shift). Italic text only where the first screen has it.
  const fonts = ['geist-latin-wght-normal', 'inter-latin-wght-normal']
  if (ITALIC_FIRST.has(relativePath)) {
    fonts.push('inter-latin-wght-italic')
  }
  for (const font of fonts) {
    const href = assets.find((file) => file.includes(`/${font}.`))
    if (href !== undefined) {
      head.push(['link', { rel: 'preload', href, as: 'font', type: 'font/woff2', crossorigin: '' }])
    }
  }
  if (relativePath === 'benchmarks/index.md') {
    head.push(benchmarksJsonLd(JSON.parse(readFileSync(leaderboard, 'utf8')) as BenchData))
  }
  return head
}

/**
 * The link every static deck gets in its corner, back to the Events page, so a deck opened in
 * its own tab is never a dead end. Added to the built copy only: the deck files stay as they are.
 */
const deckBackLink = (href: string): string =>
  `<a class="cb-deck-back" href="${href}" style="position:fixed;left:12px;bottom:12px;z-index:2147483647;` +
  'padding:6px 12px;border-radius:16px;background:rgb(13 17 23 / 85%);color:#fff;font:600 13px/1.4 system-ui,sans-serif;' +
  'text-decoration:none">Back to ClawBio</a>'

/** Copies the docs' public/ folder to docs/ in the build (home/public/ is already at the root). */
export function copyDocsPublic(outDir: string): void {
  cpSync(PUBLIC, join(outDir, 'docs'), { recursive: true })
  const decks = join(outDir, 'docs/presentations')
  const link = deckBackLink(`${base}events/`)
  for (const file of readdirSync(join(PUBLIC, 'presentations'), { recursive: true, encoding: 'utf8' })) {
    if (file.endsWith('.html')) {
      const out = join(decks, file)
      const html = readFileSync(out, 'utf8')
      if (!html.includes('cb-deck-back')) {
        writeFileSync(
          out,
          html.replace(/<\/body>/iu, (end) => `${link}\n${end}`),
        )
      }
    }
  }
}

/**
 * The docs' public/ folder at docs/: served there by the dev server, and the images that docs pages
 * name by their /docs/... URL resolved to that URL under the base.
 */
export function docsPublic(): Plugin {
  return {
    name: 'clawbio:docs-public',
    // `import img from '/docs/assets/x.png'` (Vue's compiled <img src>) is the file's URL as it is,
    // not a bundled copy: the docs' public files keep their URLs.
    resolveId(id) {
      const file = id.startsWith('/docs/')
        ? join(PUBLIC, decodeURI(id.slice('/docs'.length).replace(/[?#].*$/u, '')))
        : ''
      return file !== '' && existsSync(file) ? `\0docs-public:${id}` : null
    },
    load(id) {
      return id.startsWith('\0docs-public:')
        ? `export default ${JSON.stringify(base + id.slice('\0docs-public:/'.length))}`
        : null
    },
    configureServer(server) {
      server.middlewares.use((req, res, next) => {
        const prefix = `${base}docs/`
        const path = decodeURIComponent((req.url ?? '').replace(/[?#].*$/u, ''))
        const file = path.startsWith(prefix) ? join(PUBLIC, path.slice(prefix.length)) : ''
        if (file !== '' && file.startsWith(PUBLIC) && existsSync(file) && !file.endsWith('/')) {
          res.end(readFileSync(file))
          return
        }
        next()
      })
    },
  }
}

type LinkToken = ReturnType<MarkdownRenderer['parse']>[number]

/** Runs `change` on each Markdown link as it renders (its href is final by then), before the rules set so far. */
export function onLinkOpen(md: MarkdownRenderer, change: (link: LinkToken, href: string, env: unknown) => void): void {
  const linkOpen =
    md.renderer.rules['link_open'] ?? ((tokens, idx, opts, _env, self) => self.renderToken(tokens, idx, opts))
  md.renderer.rules['link_open'] = (tokens, idx, opts, env, self) => {
    const link = tokens[idx]
    const href = link?.attrGet('href')
    if (link && typeof href === 'string') {
      change(link, href, env)
    }
    return linkOpen(tokens, idx, opts, env, self)
  }
}

// ---------- links to the repository ----------
// A link to a file or folder of github.com/ClawBio/ClawBio goes to its page on this site, if it has
// one, and stays a link to GitHub if not.
const skillPages = new Set(skills.map((s) => s.name))

export const GITHUB = 'https://github.com/ClawBio/ClawBio'

/** What is outside docs/ and has a page: that page includes the file, and names it as its `source`. */
const TOP_LEVEL: Record<string, string> = {
  'README.md': '/docs/',
  skills: '/docs/skills/',
  'CONTRIBUTING.md': '/docs/contributing/',
  'SECURITY.md': '/docs/reference/security',
  'GOVERNANCE.md': '/docs/community/governance',
  'MAINTAINERS.md': '/docs/community/maintainers',
}

/** The page for a file or folder of the repository, if it has one. */
export function pageOf(path: string): string | undefined {
  const [top, name = '', ...rest] = path.split('/')
  if (top === 'skills' && name !== '') {
    return skillPages.has(name) && /^(?:SKILL\.md)?$/u.test(rest.join('/')) ? `/docs/skills/${name}` : undefined
  }
  const file = path.replace(/^docs\/?/u, '')
  const page = file === '' || file.endsWith('.md') ? file || 'index.md' : posix.join(file, 'index.md')
  const built = top === 'docs' && !UNBUILT.some((p) => matchesGlob(page, p)) && existsSync(join(SITE_DIR, page))
  return built ? `/${rewrite(page).replace(/(?:(^|\/)index)?\.md$/u, '$1')}` : TOP_LEVEL[path]
}

/**
 * A page's relative link to a file of the repository, as that file's GitHub address: '' when the
 * repository has no such file. Any other link is as written, and VitePress fails the build on a dead one.
 */
function fromFile(href: string, env: unknown): string {
  const { realPath, path, frontmatter } = env as { realPath?: string; path?: string; frontmatter?: { source?: string } }
  const from = frontmatter?.source ?? posix.join('docs', relative(SITE_DIR, realPath ?? path ?? ''))
  const to = posix.join(posix.dirname(from), href)
  const exists = existsSync(join(SITE_DIR, '..', to.replace(/[?#].*$/u, '')))
  if (/^(?:[a-z][a-z0-9+.-]*:|[#/])/iu.test(href) || (!exists && to.startsWith('docs/'))) {
    return href
  }
  return exists ? `${GITHUB}/blob/main/${to}` : ''
}

const REPO_FILE = /^https:\/\/github\.com\/ClawBio\/ClawBio\/(?:blob|tree|edit|raw)\/[^/]+\/([^?#]*)[^#]*(#.*)?$/u

// This site is clawbio.ai (and docs.clawbio.ai's docs): an absolute link to either is a link
// within the site. Old root addresses go where their redirects (redirects/content.json) send them.
const OWN = /^https:\/\/(?:www\.)?(docs\.)?clawbio\.ai(\/[^?#]*)?([?#].*)?$/u
const moved = read('../redirects/content.json') as Record<string, string>
const offSite: ReadonlyMap<string, string> = new Map(
  (read('./data/root-urls.json') as [string, string, string][])
    .filter((entry) => entry[2] === 'redirect')
    .map(([from, to]) => [from, to]),
)

/** The Slack invite clawbio.ai/join/slack/ redirects to. */
export const slackInvite = offSite.get('/join/slack/') ?? 'https://clawbio.ai/join/slack/'

/** A folder URL whose page is a file (docs.clawbio.ai served /a/b/ for a/b.md): /docs/a/b. */
function pagePath(url: string): string {
  // A file in the docs' public/ (a deck's page): written from the docs' root, as docs pages write
  // links to public/ (config.ts opens it outside the router and moves it under docs/).
  const file = /^\/docs\/(.+\.[a-z0-9]+)$/u.exec(url)?.[1]
  if (file !== undefined && existsSync(join(PUBLIC, decodeURI(file)))) {
    return `/${file}`
  }
  const m = /^\/docs\/(.+)\/$/u.exec(url)
  const dir = m?.[1]
  if (dir === undefined || existsSync(join(SITE_DIR, dir, 'index.md'))) {
    return url
  }
  if (existsSync(join(SITE_DIR, `${dir}.md`))) {
    return `/docs/${dir}`
  }
  // A deck served as static HTML from the docs' public/: written from the docs' root, as docs
  // pages write links to public/ (config.ts opens it outside the router and moves it under docs/).
  return existsSync(join(PUBLIC, dir, 'index.html')) ? `/${dir}/index.html` : url
}

/** The in-site URL for an absolute clawbio.ai or docs.clawbio.ai link, else null. */
function ownSite(url: string): string | null {
  const m = OWN.exec(url)
  if (m === null) {
    return null
  }
  const [, docs, path = '/', rest = ''] = m
  const full = docs === undefined ? path : `/docs${path}`
  // A root redirect to another site (clawbio.ai/join/slack/): link its target.
  const away = offSite.get(full)
  if (away !== undefined) {
    return away
  }
  const to = pagePath(moved[full] ?? full)
  // The site's root as '/index.html', so a docs page's links (written from the docs' root) keep it.
  return (to === '/' ? '/index.html' : to) + rest
}

/**
 * The in-site URL (base-less, under /docs/ or at the root) for a link to the repository's content
 * that has a page here, or the URL unchanged for anything else.
 */
export function repoLink(url: string): string {
  const own = ownSite(url)
  if (own !== null) {
    return own
  }
  const m = REPO_FILE.exec(url)
  if (m === null) {
    return url
  }
  const path = decodeURI(m[1] ?? '').replace(/\/$/u, '')
  const hash = /^#L\d/u.test(m[2] ?? '') ? '' : (m[2] ?? '')
  const page = pageOf(path)
  return page === undefined ? url : page + hash
}

/** Raw HTML: a repository link's href becomes its page's (config.ts' rebase adds the base). */
export const rewriteRepoHrefs = (html: string): string =>
  html.replaceAll(
    /<a\b[^>]*\shref="(https:\/\/(?:github\.com\/ClawBio\/ClawBio\/|(?:www\.|docs\.)?clawbio\.ai)[^"]*)"[^>]*>/gu,
    (tag, url: string) => {
      const to = repoLink(url)
      if (to === url) {
        return tag
      }
      const inSite = tag.replaceAll(/\s(?:target|rel)="[^"]*"/gu, '')
      return inSite.replace(/\shref="[^"]*"/u, ` href="${to}"`)
    },
  )

/** Markdown links to the repository's content: to its page, or to the file on GitHub; plain text if it is gone. */
export function repoLinksPlugin(md: MarkdownRenderer): void {
  md.core.ruler.push('clawbio_repo_links', (state) => {
    for (const t of state.tokens.flatMap((token) => token.children ?? [])) {
      const href = t.type === 'link_open' ? t.attrGet('href') : null
      const to = typeof href === 'string' ? repoLink(fromFile(href, state.env)) : href
      if (to !== null && to !== href) {
        const kept = (t.attrs ?? []).filter(([name]) => !['href', 'target', 'rel'].includes(name))
        t.attrs = to === '' ? kept : [['href', to], ...kept]
      }
    }
  })
}
