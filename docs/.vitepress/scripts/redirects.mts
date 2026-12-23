// Builds the docs.clawbio.ai redirect bundle (docs/redirects-dist/).
//
// At cutover, ClawBio/docs publishes this folder to its gh-pages branch instead of the
// MkDocs build. Every old URL then lands on the same page under https://clawbio.ai/docs/:
//  - one index.html per old MkDocs page (meta refresh + canonical + location.replace)
//  - 404.html for everything else (assets, decks, typos), keeping the path
//  - CNAME so the custom domain stays attached
//
//   node .vitepress/scripts/redirects.mts [outDir]
import { mkdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs'
import { dirname, join, resolve } from 'node:path'
import type { LegacyUrl } from '../types.ts'

const SITE = resolve(import.meta.dirname, '../..')
const TARGET = 'https://clawbio.ai/docs'
const out = resolve(process.argv[2] ?? join(SITE, 'redirects-dist'))

const escape = (s: string): string => s.replaceAll(/[&<>"']/gu, (c) => `&#${c.codePointAt(0)};`)

/** A page that sends the visitor (and search engines, via canonical) to `to`. */
export function redirectPage(
  to: string,
  says = 'The ClawBio documentation has moved to',
  title = `Moved to ${to}`,
): string {
  const url = escape(to)
  return `<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>${escape(title)}</title>
<link rel="canonical" href="${url}">
<meta name="robots" content="noindex">
<meta http-equiv="refresh" content="0; url=${url}">
<script>location.replace(${JSON.stringify(to)} + location.hash)</script>
</head>
<body>
<p>${escape(says)} <a href="${url}">${url}</a>.</p>
</body>
</html>
`
}

/** 404.html: same path under clawbio.ai/docs/, so asset and deck URLs keep working. */
export function notFoundPage(): string {
  return `<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Moved to clawbio.ai/docs</title>
<meta name="robots" content="noindex">
<script>location.replace(${JSON.stringify(TARGET)} + location.pathname + location.search + location.hash)</script>
</head>
<body>
<p>The ClawBio documentation has moved to <a href="${TARGET}/">${TARGET}/</a>.</p>
</body>
</html>
`
}

/** Old directory-style URL -> file in the bundle (`/tutorials/setup/` -> tutorials/setup/index.html). */
export const fileFor = (from: string): string => join(from.replaceAll(/^\/|\/$/gu, ''), 'index.html')

function main(): void {
  const legacy = JSON.parse(readFileSync(join(SITE, '.vitepress/data/legacy-urls.json'), 'utf8')) as LegacyUrl[]
  rmSync(out, { recursive: true, force: true })
  for (const [from, to] of legacy) {
    const file = join(out, fileFor(from))
    mkdirSync(dirname(file), { recursive: true })
    writeFileSync(file, redirectPage(TARGET + to))
  }
  writeFileSync(join(out, '404.html'), notFoundPage())
  writeFileSync(join(out, 'CNAME'), 'docs.clawbio.ai\n')
  writeFileSync(join(out, '.nojekyll'), '')
  console.log(`[redirects] ${legacy.length} pages + 404.html + CNAME -> ${out}`)
}

if (process.argv[1] && import.meta.url === new URL(`file://${resolve(process.argv[1])}`).href) {
  main()
}
