// Every link in every built page (the docs, the root pages, and the legacy decks copied from public/
// as link targets): internal links must resolve to a page or file, in the right letter case, and
// fragments (#id) must name an element on the target page; every link needs an accessible name
// that says where it goes (WCAG 2.4.4: no empty names, no "click here"). Links that land on a
// redirect stub, or on the docs base without its slash (a 301), are reported as warnings, as MDN's
// "flaws" do. External links are checked by lychee in CI (docs.yml, links job).
//   npm run build && npm run test:links
import { existsSync, readFileSync, readdirSync } from 'node:fs'
import { basename, dirname, join, relative } from 'node:path'
import { BASE, DIST, HOME_BASE, HOME_DIST, fileFor, fromPublic, walk, walkRoot, writeReport } from './lib.ts'

/** Link text that does not say where a link goes (WCAG 2.4.4, G91). */
const VAGUE = /^(click here|here|click|read more|more|link|this|this page|this link|go|details)$/iu

/**
 * Open content findings, by page and href: each waived link must still exist (a waiver that matches
 * nothing fails the run).
 */
const WAIVED = new Map<string, string>([
  [
    '/docs/tutorials/penguins-analysis.html -> https://raw.githubusercontent.com/allisonhorst/palmerpenguins/main/inst/extdata/penguins.csv',
    'Verbatim. The original docs.clawbio.ai sentence, restored word for word: "You can download the CSV directly from here."',
  ],
])
const waivedSeen = new Set<string>()

interface Page {
  file: string
  url: string
  html: string
  ids: Set<string>
}
interface Problem {
  page: string
  href: string
  kind: string
  detail?: string
}

/** The URL path a built HTML file is served at. */
function urlOf(file: string): string {
  if (file.startsWith(DIST)) {
    return BASE + relative(DIST, file).replace(/(^|\/)index\.html$/u, '$1')
  }
  return HOME_BASE + relative(HOME_DIST, file).replace(/(^|\/)index\.html$/u, '$1')
}

const ID = /\s(?:id|name)="([^"]+)"/gu
const decodeEntities = (s: string): string =>
  s
    .replaceAll('&amp;', '&')
    .replaceAll('&lt;', '<')
    .replaceAll('&gt;', '>')
    .replaceAll('&quot;', '"')
    .replaceAll('&#39;', "'")
    .replaceAll(/&#(\d+);/gu, (_, n: string) => String.fromCodePoint(Number(n)))

function load(file: string): Page {
  const html = readFileSync(file, 'utf8')
  return { file, url: urlOf(file), html, ids: new Set([...html.matchAll(ID)].map((m) => decodeEntities(m[1] ?? ''))) }
}

const pageCache = new Map<string, Page | null>()
function pageAt(file: string): Page | null {
  if (!pageCache.has(file)) {
    pageCache.set(file, file.endsWith('.html') ? load(file) : null)
  }
  return pageCache.get(file) ?? null
}

/** The built folder and the path inside it for a site pathname. */
function splitPath(pathname: string): { dir: string; rel: string } {
  return pathname.startsWith(BASE)
    ? { dir: DIST, rel: pathname.slice(BASE.length) }
    : { dir: HOME_DIST, rel: pathname.slice(HOME_BASE.length) }
}

/** True when a path exists only in another letter case (GitHub Pages is case-sensitive). */
function caseMismatch(pathname: string): boolean {
  if (pathname.toLowerCase() === pathname) {
    return false
  }
  const { dir, rel } = splitPath(pathname)
  const parent = join(dir, dirname(rel))
  const want = basename(rel).toLowerCase()
  return existsSync(parent) && readdirSync(parent).some((n) => [want, `${want}.html`].includes(n.toLowerCase()))
}

const attr = (attrs: string, key: string): string | undefined => new RegExp(`\\s${key}="([^"]*)"`, 'u').exec(attrs)?.[1]

/** The text a link's inner HTML reads as (text, image alt; aria-hidden parts and SVG left out). */
function innerText(inner: string): string {
  const visible = inner
    .replaceAll(/<([a-z0-9]+)[^>]*\saria-hidden="true"[^>]*>[\s\S]*?<\/\1>/giu, ' ')
    .replaceAll(/<img[^>]*\salt="([^"]*)"[^>]*>/giu, ' $1 ')
    .replaceAll(/<svg[\s\S]*?<\/svg>/giu, ' ')
    .replaceAll(/<[^>]+>/gu, ' ')
  return decodeEntities(visible).replaceAll(/\s+/gu, ' ').trim()
}

/** The accessible name of a link: aria-label, else its text, else its title. */
function nameOf(attrs: string, inner: string): string {
  const names = [attr(attrs, 'aria-label') ?? '', innerText(inner), attr(attrs, 'title') ?? '']
  return names.map((n) => decodeEntities(n).trim()).find((n) => n !== '') ?? ''
}

const LINK = /<a\s([^>]*)>([\s\S]*?)<\/a>/giu
const isRedirectStub = (p: Page): boolean => p.html.includes('http-equiv="refresh"')

interface Found {
  errors: Problem[]
  warnings: Problem[]
}

const focusable = (attrs: string): boolean => attr(attrs, 'href') !== undefined && attr(attrs, 'aria-hidden') !== 'true'

/** Link-purpose problems: an empty or vague accessible name on a focusable link. */
function namePurpose(page: Page, attrs: string, inner: string, href: string): Problem[] {
  if (!focusable(attrs)) {
    return []
  }
  const name = nameOf(attrs, inner)
  if (name === '') {
    return [{ page: page.url, href, kind: 'empty link name' }]
  }
  return VAGUE.test(name) ? [{ page: page.url, href, kind: 'vague link text', detail: name }] : []
}

const isExternal = (href: string): boolean =>
  href === '' || /^(mailto|tel|javascript|data):/iu.test(href) || /^[a-z]+:\/\//iu.test(href) || href.startsWith('//')

const missingAnchor = (landed: Page, fragment: string): boolean =>
  !['', 'top'].includes(fragment) && !landed.ids.has(fragment)

/** Problems with the built page a link lands on: a redirect stub, or no element with the fragment's id. */
function landing(page: Page, href: string, landed: Page | null, fragment: string, out: Found): void {
  if (landed === null) {
    return
  }
  if (isRedirectStub(landed)) {
    out.warnings.push({ page: page.url, href, kind: 'redirect', detail: 'lands on a redirect page' })
  }
  if (missingAnchor(landed, fragment)) {
    out.errors.push({ page: page.url, href, kind: 'missing anchor', detail: `#${fragment} is not on ${landed.url}` })
  }
}

/** Problems with the page a link lands on: missing, redirecting, or lacking the fragment. */
function target(page: Page, href: string, out: Found): void {
  const url = new URL(href, `http://site${page.url}`)
  const pathname = decodeURIComponent(url.pathname)
  if (pathname === BASE.slice(0, -1)) {
    out.warnings.push({ page: page.url, href, kind: 'redirect', detail: `${pathname} redirects to ${BASE}` })
    return
  }
  const file = fileFor(url.pathname)
  if (file === null) {
    out.errors.push({ page: page.url, href, kind: caseMismatch(pathname) ? 'wrong letter case' : 'broken link' })
    return
  }
  landing(page, href, pageAt(file), decodeURIComponent(url.hash.slice(1)), out)
}

/** Check one link; returns its problems (errors) and warnings. */
function check(page: Page, rawAttrs: string, inner: string): Found {
  const attrs = ` ${rawAttrs}`
  const href = decodeEntities(attr(attrs, 'href') ?? '')
  const out: Found = { errors: namePurpose(page, attrs, inner, href), warnings: [] }
  if (!isExternal(href)) {
    target(page, href, out)
  }
  return out
}

/** Built pages whose links are checked: VitePress pages and root pages (decks from public/ are only targets). */
const sources = [
  ...walk(DIST)
    .filter((f) => f.endsWith('.html'))
    .filter((f) => !fromPublic(BASE + f.replace(/(^|\/)index\.html$/u, '$1')))
    .map((f) => join(DIST, f)),
  ...walkRoot()
    .filter((f) => f.endsWith('.html'))
    .map((f) => join(HOME_DIST, f)),
]
const errors: Problem[] = []
const warnings: Problem[] = []
let links = 0
for (const file of sources) {
  const page = pageAt(file)
  if (!page || isRedirectStub(page)) {
    continue
  }
  // Only the page's own markup: VitePress inlines its route table in a <script>, which has no links.
  const body = page.html.replaceAll(/<script[\s\S]*?<\/script>/giu, '')
  for (const m of body.matchAll(LINK)) {
    links += 1
    const r = check(page, m[1] ?? '', m[2] ?? '')
    for (const e of r.errors) {
      const key = `${e.page} -> ${e.href}`
      if (WAIVED.has(key)) {
        waivedSeen.add(key)
      } else {
        errors.push(e)
      }
    }
    warnings.push(...r.warnings)
  }
}
for (const key of WAIVED.keys()) {
  if (!waivedSeen.has(key)) {
    errors.push({ page: key, href: '', kind: 'stale waiver', detail: 'the waived link is gone; remove it from WAIVED' })
  }
}
const summarise = (list: Problem[]): Record<string, number> =>
  Object.fromEntries([...new Set(list.map((p) => p.kind))].map((k) => [k, list.filter((p) => p.kind === k).length]))
for (const p of errors.slice(0, 60)) {
  console.log(`FAIL ${p.kind}: ${p.page} -> ${p.href}${p.detail ? ` (${p.detail})` : ''}`)
}
for (const p of warnings.slice(0, 20)) {
  console.log(`WARN ${p.kind}: ${p.page} -> ${p.href}${p.detail ? ` (${p.detail})` : ''}`)
}
const report = writeReport('links.json', {
  pages: sources.length,
  links,
  errors: summarise(errors),
  warnings: summarise(warnings),
  waived: [...WAIVED].map(([link, reason]) => ({ link, reason })),
  errorList: errors,
  warningList: warnings,
})
console.log(
  `links: ${sources.length} pages, ${links} links, ${errors.length} errors ${JSON.stringify(summarise(errors))}, ${waivedSeen.size} waived, ${warnings.length} warnings ${JSON.stringify(summarise(warnings))}. Report: ${report}`,
)
process.exit(errors.length > 0 ? 1 : 0)
