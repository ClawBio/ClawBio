// Shared helpers for the browser and output audits in this folder.
// Every check serves the built site as clawbio.ai lays it out: the one VitePress build
// (.vitepress/dist) with the docs (its docs/ folder) under DOCS_BASE, the same base the build used,
// and the root pages under the base without docs/, beside the repository files the deploy stages
// with them (img/, skills/...).
import { existsSync, mkdirSync, readFileSync, readdirSync, statSync, writeFileSync } from 'node:fs'
import { createServer } from 'node:http'
import type { IncomingMessage, Server, ServerResponse } from 'node:http'
import { extname, join, relative, resolve } from 'node:path'
import { gzipSync } from 'node:zlib'
import type { BrowserContext, LaunchOptions } from 'playwright-core'

const SITE = resolve(import.meta.dirname, '..')
export const DIST = join(SITE, '.vitepress/dist/docs')
const RESULTS = join(SITE, '.cache/test-results')
export const BASE = (process.env['DOCS_BASE'] ?? '/docs/').replace(/\/?$/u, '/')
/** The root pages: landing, benchmarks, slide decks, definitions, release notes. */
export const HOME_DIST = join(SITE, '.vitepress/dist')
export const HOME_BASE = BASE.replace(/docs\/$/u, '')
const REPO = join(SITE, '..')
/** Repository folders the deploy stages at the root beside the build (docs/scripts/build.mts). */
const STAGED = new Set(['img'])

const TYPES: Record<string, string> = {
  '.html': 'text/html; charset=utf-8',
  '.js': 'text/javascript; charset=utf-8',
  '.mjs': 'text/javascript; charset=utf-8',
  '.css': 'text/css; charset=utf-8',
  '.json': 'application/json; charset=utf-8',
  '.svg': 'image/svg+xml',
  '.png': 'image/png',
  '.jpg': 'image/jpeg',
  '.jpeg': 'image/jpeg',
  '.gif': 'image/gif',
  '.webp': 'image/webp',
  '.avif': 'image/avif',
  '.ico': 'image/x-icon',
  '.woff2': 'font/woff2',
  '.txt': 'text/plain; charset=utf-8',
  '.md': 'text/markdown; charset=utf-8',
  '.xml': 'application/xml; charset=utf-8',
  '.pdf': 'application/pdf',
}

/** Files that may serve a path relative to BASE: a folder's index, or the file, its .html or its index. */
const candidatesFor = (rel: string): string[] =>
  rel === '' || rel.endsWith('/') ? [`${rel}index.html`] : [rel, `${rel}.html`, `${rel}/index.html`]

const isFile = (f: string, dir = DIST): boolean => f.startsWith(dir) && existsSync(f) && statSync(f).isFile()

/** The first candidate for rel that is a file under dir. */
const findIn = (dir: string, rel: string): string | null =>
  candidatesFor(rel)
    .map((c) => join(dir, c))
    .find((f) => isFile(f, dir)) ?? null

/** A root path from the root pages' build, else from the repository files staged beside them. */
function homeFile(rel: string): string | null {
  const staged = STAGED.has(rel.replace(/\/.*/su, ''))
  return findIn(HOME_DIST, rel) ?? (staged && rel !== '' ? findIn(REPO, rel) : null)
}

/** Resolve a URL path to a file, the way GitHub Pages does with clean URLs. */
export function fileFor(pathname: string): string | null {
  if (pathname.startsWith(BASE)) {
    return findIn(DIST, decodeURIComponent(pathname.slice(BASE.length)))
  }
  return pathname.startsWith(HOME_BASE) ? homeFile(decodeURIComponent(pathname.slice(HOME_BASE.length))) : null
}

/** GitHub Pages answers every missing path with the root 404 page; the docs' own is checked under BASE. */
const NOT_FOUND = join(HOME_DIST, '404.html')
const typeOf = (file: string): string => TYPES[extname(file)] ?? 'application/octet-stream'
const cacheFor = (file: string): string =>
  file.includes('/assets/') ? 'public, max-age=31536000, immutable' : 'no-cache'
// GitHub Pages gzips text responses; do the same so Lighthouse sees production-sized transfers
// (SERVE_GZIP=0 turns it off, to compare with an uncompressed static server).
const GZIP = process.env['SERVE_GZIP'] !== '0'
const compressible = (type: string): boolean => /text|json|xml|svg|javascript/u.test(type)
const acceptsGzip = (req: IncomingMessage): boolean => String(req.headers['accept-encoding']).includes('gzip')

/** Send a file from dist, gzipped when the client and the type allow it. */
function send(req: IncomingMessage, res: ServerResponse, status: number, file: string): void {
  const type = typeOf(file)
  const headers = { 'content-type': type, 'cache-control': cacheFor(file) }
  const body = readFileSync(file)
  if (!(GZIP && acceptsGzip(req) && compressible(type))) {
    res.writeHead(status, headers).end(body)
    return
  }
  res.writeHead(status, { ...headers, 'content-encoding': 'gzip', vary: 'Accept-Encoding' }).end(gzipSync(body))
}

const pathOf = (req: IncomingMessage): string => new URL(req.url ?? '/', 'http://x').pathname

/** One request: BASE without its slash redirects; a page or file, else 404.html. */
function handle(req: IncomingMessage, res: ServerResponse): void {
  const pathname = pathOf(req)
  if (pathname === BASE.slice(0, -1)) {
    res.writeHead(301, { location: BASE }).end()
    return
  }
  const file = fileFor(pathname)
  send(req, res, file ? 200 : 404, file ?? NOT_FOUND)
}

const portOf = (server: Server): number => {
  const addr = server.address()
  return typeof addr === 'object' && addr ? addr.port : 0
}

/** Serve both builds on 127.0.0.1 (a random port by default). */
export async function serve(port = Number(process.env['PORT'] ?? 0)): Promise<{ origin: string; server: Server }> {
  for (const dist of [DIST, HOME_DIST]) {
    if (!existsSync(join(dist, 'index.html'))) {
      throw new Error(`No build in ${dist}; run npm run build first`)
    }
  }
  const server = createServer(handle)
  await new Promise<void>((_resolve) => {
    server.listen(port, '127.0.0.1', _resolve)
  })
  return { origin: `http://127.0.0.1:${portOf(server)}`, server }
}

/** Every file under a directory, relative to it. */
export function walk(dir: string): string[] {
  return readdirSync(dir, { withFileTypes: true }).flatMap((e) =>
    e.isDirectory() ? walk(join(dir, e.name)).map((f) => join(e.name, f)) : [e.name],
  )
}

/** Files of the build outside the docs' folder: the root pages and the shared assets. */
export const walkRoot = (): string[] => walk(HOME_DIST).filter((f) => !f.startsWith('docs/'))

/** Every built HTML page as a URL path under BASE (clean URLs, no 404 page, no redirect stub). */
export function builtPages(): string[] {
  return walk(DIST)
    .filter((f) => f.endsWith('.html') && f !== '404.html')
    .filter((f) => !readFileSync(join(DIST, f), 'utf8').includes('http-equiv="refresh"'))
    .map((f) => BASE + f.replace(/(^|\/)index\.html$/u, '$1').replace(/\.html$/u, ''))
    .toSorted()
}

/**
 * Every root page as a URL path under HOME_BASE (their .html names, folders for index pages),
 * leaving out the 404 page and the redirect stubs (join/slack/), which leave the site at once.
 */
export function homePages(): string[] {
  return walkRoot()
    .filter((f) => f.endsWith('.html') && f !== '404.html')
    .filter((f) => !readFileSync(join(HOME_DIST, f), 'utf8').includes('http-equiv="refresh"'))
    .map((f) => HOME_BASE + f.replace(/(^|\/)index\.html$/u, '$1'))
    .toSorted()
}

/** True when a built page is a file copied as-is from public/ (legacy HTML decks and slides), not a VitePress page. */
export function fromPublic(path: string): boolean {
  const rel = path.slice(BASE.length)
  return [rel, `${rel}.html`, `${rel}index.html`, `${rel}/index.html`].some(
    (f) => f !== '' && existsSync(join(SITE, 'public', f)) && statSync(join(SITE, 'public', f)).isFile(),
  )
}

/** A URL path relative to BASE. */
const relToBase = (p: string): string => p.slice(BASE.length)

/** VitePress pages written by hand, and the generated skill pages (public/'s own pages are in neither). */
export function pageSets(): { handWritten: string[]; skills: string[] } {
  const all = builtPages()
  const skills = all.filter((p) => /^skills\/[^/]+$/u.test(relToBase(p)))
  return { handWritten: all.filter((p) => !skills.includes(p) && !fromPublic(p)), skills }
}

/** An even sample of n items, always including the first and last. */
export function sample<T>(items: T[], n: number): T[] {
  if (items.length <= n) {
    return items
  }
  return Array.from({ length: n }, (_, i) => Math.round((i * (items.length - 1)) / (n - 1))).flatMap((i) =>
    items.slice(i, i + 1),
  )
}

export function writeReport(name: string, data: unknown): string {
  mkdirSync(RESULTS, { recursive: true })
  const file = join(RESULTS, name)
  writeFileSync(file, `${JSON.stringify(data, null, 2)}\n`)
  return relative(process.cwd(), file)
}

/** Abort requests that leave the local server: audits measure this site, not YouTube or Luma embeds. */
export async function localOnly(context: BrowserContext, origin: string): Promise<void> {
  await context.route(
    (u) => u.origin !== origin && !u.protocol.startsWith('data'),
    (r) => r.abort(),
  )
}

/** Playwright's Chromium, or CHROME_PATH / a preinstalled one when the bundled build is absent. */
export function chromePath(): string | undefined {
  if (process.env['CHROME_PATH']) {
    return process.env['CHROME_PATH']
  }
  return existsSync('/opt/pw-browsers/chromium') ? '/opt/pw-browsers/chromium' : undefined
}

/** Launch options for Playwright: the browser from chromePath() when there is one. */
export function launchOptions(): LaunchOptions {
  const executablePath = chromePath()
  return executablePath ? { executablePath } : {}
}
