// Writes the site's redirects into the build (.vitepress/dist), one small page each:
//   - data/root-urls.json entries whose source is "redirect", such as /join/slack/;
//   - every docs/redirects/*.json file, each a {"<old path>": "<new URL>"} map (old URLs of pages
//     that moved, such as a docs page that became part of a root page).
// A redirect never replaces a page the build wrote: that fails the build.
//   node .vitepress/scripts/root-redirects.mts [outDir]
import { existsSync, mkdirSync, readFileSync, readdirSync, writeFileSync } from 'node:fs'
import { dirname, join, resolve } from 'node:path'
import type { LegacyUrl } from '../types.ts'
import { redirectPage } from './redirects.mts'

const SITE = resolve(import.meta.dirname, '../..')
/** Page titles of the redirects, as the hand-written pages had them. */
const TITLES: Record<string, string> = { '/join/slack/': 'Join the ClawBio Slack' }

/** The redirect entries of root-urls.json. */
export const rootRedirects = (urls: LegacyUrl[]): LegacyUrl[] => urls.filter((entry) => entry[2] === 'redirect')

/** Every {"from": "to"} pair of the JSON files in a folder (none when it does not exist). */
export function redirectMaps(dir: string): [string, string][] {
  if (!existsSync(dir)) {
    return []
  }
  return readdirSync(dir)
    .filter((f) => f.endsWith('.json'))
    .toSorted()
    .flatMap((f) => Object.entries(JSON.parse(readFileSync(join(dir, f), 'utf8')) as Record<string, string>))
}

/** The file that answers a path: /a.html -> a.html, /a/ or /a -> a/index.html. */
export const redirectFile = (from: string): string => {
  const path = from.replace(/^\//u, '')
  return path.endsWith('.html') ? path : join(path.replace(/\/$/u, ''), 'index.html')
}

/** The site's base (DOCS_BASE without docs/): redirect targets on this site are written from /. */
const siteBase = (process.env['DOCS_BASE'] ?? '/docs/').replace(/\/?$/u, '/').replace(/docs\/$/u, '')
const onSite = (to: string): string => (to.startsWith('/') && !to.startsWith('//') ? siteBase + to.slice(1) : to)

/** Writes every redirect into a built site; how many there are. It never replaces a page. */
export function writeRedirects(out: string): number {
  const urls = JSON.parse(readFileSync(join(SITE, '.vitepress/data/root-urls.json'), 'utf8')) as LegacyUrl[]
  const pairs: [string, string][] = [
    ...rootRedirects(urls).map(([from, to]): [string, string] => [from, to]),
    ...redirectMaps(join(SITE, 'redirects')),
  ]
  const written = new Set<string>()
  for (const [from, to] of pairs) {
    const file = join(out, redirectFile(from))
    // /a/ and /a/index.html are the same file.
    if (written.has(file)) {
      continue
    }
    written.add(file)
    if (existsSync(file)) {
      throw new Error(`redirect ${from} -> ${to} would replace the page ${file}`)
    }
    mkdirSync(dirname(file), { recursive: true })
    writeFileSync(file, redirectPage(onSite(to), 'Redirecting to', TITLES[from]))
  }
  return pairs.length
}

if (process.argv[1] && import.meta.url === new URL(`file://${resolve(process.argv[1])}`).href) {
  const out = resolve(process.argv[2] ?? join(SITE, '.vitepress/dist'))
  console.log(`[root-redirects] ${String(writeRedirects(out))} -> ${out}`)
}
