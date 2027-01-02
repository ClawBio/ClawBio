import { existsSync, readFileSync, readdirSync } from 'node:fs'
import { basename, dirname, join, relative } from 'node:path'
import { BASE, DIST, builtHtml, builtPages, fileOnGitHubPages, urlOf, writeReport } from './lib.ts'

const VAGUE =
  /^(click here|here|click|read more|more|link|this|this page|this link|go|details)(?: \(opens in a new tab\))?$/iu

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
  return {
    file,
    url: urlOf(relative(DIST, file)),
    html,
    ids: new Set([...html.matchAll(ID)].map((m) => decodeEntities(m[1] ?? ''))),
  }
}

const pageCache = new Map<string, Page | null>()
function pageAt(file: string): Page | null {
  if (!pageCache.has(file)) {
    pageCache.set(file, file.endsWith('.html') ? load(file) : null)
  }
  return pageCache.get(file) ?? null
}

function existsInAnotherLetterCase(pathname: string): boolean {
  if (pathname.toLowerCase() === pathname) {
    return false
  }
  const rel = pathname.slice(BASE.length)
  const parent = join(DIST, dirname(rel))
  const want = basename(rel).toLowerCase()
  return existsSync(parent) && readdirSync(parent).some((n) => [want, `${want}.html`].includes(n.toLowerCase()))
}

const attr = (attrs: string, key: string): string | undefined => new RegExp(`\\s${key}="([^"]*)"`, 'u').exec(attrs)?.[1]

function innerText(inner: string): string {
  const visible = inner
    .replaceAll(/<([a-z0-9]+)[^>]*\saria-hidden="true"[^>]*>[\s\S]*?<\/\1>/giu, ' ')
    .replaceAll(/<img[^>]*\salt="([^"]*)"[^>]*>/giu, ' $1 ')
    .replaceAll(/<svg[\s\S]*?<\/svg>/giu, ' ')
    .replaceAll(/<[^>]+>/gu, ' ')
  return decodeEntities(visible).replaceAll(/\s+/gu, ' ').trim()
}

function nameOf(attrs: string, inner: string): string {
  const names = [attr(attrs, 'aria-label') ?? '', innerText(inner), attr(attrs, 'title') ?? '']
  return names.map((n) => decodeEntities(n).trim()).find((n) => n !== '') ?? ''
}

const LINK = /<a\s((?:"[^"]*"|[^">])*)>([\s\S]*?)<\/a>/giu
const HEAD_LINK = /<link\s((?:"[^"]*"|[^">])*)>/giu
const MEDIA = /<(?:img|source|video|audio|track|script)\s((?:"[^"]*"|[^">])*)>/giu
const leadsToAnotherPage = (p: Page): boolean => p.html.includes('http-equiv="refresh" content="0; url=/')

interface Found {
  errors: Problem[]
  warnings: Problem[]
}

const focusable = (attrs: string): boolean => attr(attrs, 'href') !== undefined && attr(attrs, 'aria-hidden') !== 'true'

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

function landing(page: Page, href: string, landed: Page | null, fragment: string, out: Found): void {
  if (landed === null) {
    return
  }
  if (leadsToAnotherPage(landed)) {
    out.warnings.push({ page: page.url, href, kind: 'redirect', detail: 'lands on a redirect page' })
  }
  if (missingAnchor(landed, fragment)) {
    out.errors.push({ page: page.url, href, kind: 'missing anchor', detail: `#${fragment} is not on ${landed.url}` })
  }
}

function target(page: Page, href: string, out: Found): void {
  const url = new URL(href, `http://site${page.url}`)
  const pathname = decodeURIComponent(url.pathname)
  const file = fileOnGitHubPages(url.pathname)
  if (file === null) {
    out.errors.push({
      page: page.url,
      href,
      kind: existsInAnotherLetterCase(pathname) ? 'wrong letter case' : 'broken link',
    })
    return
  }
  landing(page, href, pageAt(file), decodeURIComponent(url.hash.slice(1)), out)
}

function check(page: Page, rawAttrs: string, inner?: string): Found {
  const attrs = ` ${rawAttrs}`
  const href = decodeEntities(attr(attrs, 'href') ?? '')
  const out: Found = { errors: inner === undefined ? [] : namePurpose(page, attrs, inner, href), warnings: [] }
  if (!isExternal(href)) {
    target(page, href, out)
  }
  return out
}

function checkMedia(page: Page, rawAttrs: string): Problem[] {
  const attrs = ` ${rawAttrs}`
  const inSrcset = (attr(attrs, 'srcset') ?? '').split(',').map((entry) => entry.trim().split(/\s/u)[0] ?? '')
  return [attr(attrs, 'src') ?? '', attr(attrs, 'poster') ?? '', ...inSrcset]
    .map((address) => decodeEntities(address))
    .filter((address) => !isExternal(address))
    .filter((address) => fileOnGitHubPages(new URL(address, `http://site${page.url}`).pathname) === null)
    .map((address) => ({ page: page.url, href: address, kind: 'missing file' }))
}

const errors: Problem[] = []
const warnings: Problem[] = []
let links = 0
let media = 0
const named = new Set([...builtPages(), '404.html'])
const pages = [...new Set([...builtHtml(), '404.html'])].map((file) => load(join(DIST, file)))
for (const page of pages) {
  const body = page.html.replaceAll(/<script[\s\S]*?<\/script>/giu, '')
  const isNamed = named.has(relative(DIST, page.file))
  for (const [, attrs = '', inner] of [...body.matchAll(LINK), ...body.matchAll(HEAD_LINK)]) {
    links += 1
    const r = check(page, attrs, isNamed ? inner : undefined)
    errors.push(...r.errors)
    warnings.push(...r.warnings)
  }
  for (const [, attrs = ''] of page.html.matchAll(MEDIA)) {
    media += 1
    errors.push(...checkMedia(page, attrs))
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
  pages: pages.length,
  links,
  media,
  errors: summarise(errors),
  warnings: summarise(warnings),
  errorList: errors,
  warningList: warnings,
})
console.log(
  `links: ${pages.length} pages, ${links} links, ${media} pictures, videos and scripts, ${errors.length} errors ${JSON.stringify(summarise(errors))}, ${warnings.length} warnings ${JSON.stringify(summarise(warnings))}. Report: ${report}`,
)
process.exit(errors.length > 0 ? 1 : 0)
