// Live-site check (`npm run test:live -- <site URL> [build id]`), run after every deploy: a publish
// is not done until it passes (site rules 9 and 10, SITE-RULES.md).
//   1. Waits (up to LIVE_WAIT_S seconds, default 600) until <site>/build.json serves the build id
//      (the argument, or the id in .output/build.json), so the check sees the deploy it follows.
//   2. Requests every URL in <site>/sitemap.xml, plus every href and src on those pages.
//      Internal URLs (under the site) must answer 200. External ones fail on 404 or 410 only
//      (anything else, such as 403 or 429 from a host that blocks robots, is reported, not failed),
//      unless checks/live-allow.json lists the host.
// Uses node: builtins and fetch only.
import { existsSync, readFileSync } from 'node:fs'
import { join } from 'node:path'
import process from 'node:process'
import { setTimeout as sleep } from 'node:timers/promises'

const [siteArg, idArg] = process.argv.slice(2)
if (siteArg === undefined) {
  console.error('usage: node checks/live.mts <site URL, e.g. https://clawbio.ai/> [build id]')
  process.exit(2)
}
const SITE = siteArg.replace(/\/?$/u, '/')
const OUTPUT_ID = join(import.meta.dirname, '../.output/build.json')
const wanted =
  idArg ?? (existsSync(OUTPUT_ID) ? (JSON.parse(readFileSync(OUTPUT_ID, 'utf8')) as { id: string }).id : undefined)
const allow = new Set(
  (
    JSON.parse(readFileSync(join(import.meta.dirname, 'live-allow.json'), 'utf8')) as {
      hosts: { host: string; reason: string }[]
    }
  ).hosts.map((h) => h.host),
)
const WAIT_S = Number(process.env['LIVE_WAIT_S'] ?? 600)
const CONCURRENCY = 16

/** The status a URL answers a request with, or 0 when it cannot be reached. */
async function answer(url: string, method: 'HEAD' | 'GET'): Promise<number> {
  try {
    const res = await fetch(url, { method, redirect: 'follow', signal: AbortSignal.timeout(20_000) })
    return res.status
  } catch {
    return 0
  }
}

/** The status of a URL: HEAD, then GET when HEAD is refused or fails. */
async function status(url: string): Promise<number> {
  const head = await answer(url, 'HEAD')
  return [0, 403, 405].includes(head) ? answer(url, 'GET') : head
}

// 1. The deploy is live.
if (wanted !== undefined) {
  const start = Date.now()
  for (;;) {
    const live = await fetch(`${SITE}build.json`, { cache: 'no-store' })
      .then(async (r) => (r.ok ? ((await r.json()) as { id: string }).id : undefined))
      .catch(() => null)
    if (live === wanted) {
      console.log(`live: ${SITE} serves build ${wanted}`)
      break
    }
    if (Date.now() - start > WAIT_S * 1000) {
      console.error(`FAIL live: ${SITE} still serves build ${String(live)} after ${WAIT_S}s, not ${wanted}`)
      process.exit(1)
    }
    await sleep(10_000)
  }
}

// 2. Every page and every link on it.
const sitemapRes = await fetch(`${SITE}sitemap.xml`)
const sitemap = await sitemapRes.text()
const pages = [...sitemap.matchAll(/<loc>([^<]+)<\/loc>/gu)].map(([, u = '']) => u)
const { origin } = new URL(SITE)
// The sitemap names the production host; check the pages on the site under test.
const onSite = (u: string): string => u.replace(/^https:\/\/clawbio\.ai(?=\/)/u, origin)
const urls = new Map<string, string>(pages.map((p) => [onSite(p), 'sitemap.xml']))
const failures: string[] = pages.length === 0 ? [`${String(sitemapRes.status)} ${SITE}sitemap.xml lists no page`] : []
const notes: string[] = []

async function each<T>(items: T[], fn: (item: T) => Promise<void>): Promise<void> {
  const queue = [...items]
  await Promise.all(
    Array.from({ length: CONCURRENCY }, async () => {
      for (let item = queue.shift(); item !== undefined; item = queue.shift()) {
        await fn(item)
      }
    }),
  )
}

/** The URLs a page's links and sources name. */
const urlsOn = (html: string, page: string): string[] =>
  [...html.matchAll(/\s(?:href|src)="([^"#]+)/gu)]
    .map(([, raw = '']) => raw)
    .filter((raw) => !/^(?:mailto|tel|javascript|data):/u.test(raw))
    .map((raw) => new URL(raw.replaceAll('&amp;', '&'), page).href)

await each([...urls.keys()], async (page) => {
  const res = await fetch(page).catch(() => Response.error())
  if (res.status !== 200) {
    failures.push(`${String(res.status)} ${page} (in sitemap.xml)`)
    return
  }
  for (const url of urlsOn(await res.text(), page)) {
    urls.set(url, urls.get(url) ?? page)
  }
})

const isInternal = (url: string): boolean => url.startsWith(origin) && url.startsWith(SITE)
/** A page that is gone: 404 or 410. */
const isGone = (code: number): boolean => code === 404 || code === 410
/** A gone external page fails too, unless its host is allowed (live-allow.json). */
const isAllowed = (url: string): boolean => allow.has(new URL(url).host)
const fails = (code: number, url: string): boolean => isInternal(url) || (isGone(code) && !isAllowed(url))

/** Lists a URL that did not answer 200 under the failures, or under the links not confirmed. */
function report(code: number, url: string): void {
  const line = `${String(code)} ${url} (on ${urls.get(url) ?? ''}`
  if (fails(code, url)) {
    failures.push(`${line})`)
  } else {
    notes.push(`${line}${isGone(code) ? '; host allowed' : ''})`)
  }
}

const inSitemap = new Set(pages.map((p) => onSite(p)))
const links = [...urls.keys()].filter((u) => !inSitemap.has(u))
await each(links, async (url) => {
  const code = await status(url)
  if (code !== 200) {
    report(code, url)
  }
})

for (const f of failures.toSorted()) {
  console.error(`FAIL ${f}`)
}
console.log(
  `live: ${String(pages.length)} pages, ${String(links.length)} links, ${String(failures.length)} failing, ` +
    `${String(notes.length)} not confirmed (external hosts that refuse robots).`,
)
process.exit(failures.length > 0 ? 1 : 0)
