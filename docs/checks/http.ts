// HTTP smoke test of the built site: key routes, the 404 pages, every old root URL of clawbio.ai
// (.vitepress/data/root-urls.json: each root page, and the redirect stubs such as /join/slack/),
// crawler and agent files, every URL in sitemap.xml, and the agent-skills index (each SKILL.md
// must match its sha256 digest).
//   npm run build && npm run test:http          (TEST_BASE_URL=http://localhost:4173 to test another server)
import assert from 'node:assert/strict'
import { createHash } from 'node:crypto'
import { readFileSync } from 'node:fs'
import type { LegacyUrl } from '../.vitepress/types.ts'
import { BASE, HOME_BASE, serve, writeReport } from './lib.ts'

const local = process.env['TEST_BASE_URL'] === undefined ? await serve() : null
const origin = (process.env['TEST_BASE_URL'] ?? local?.origin ?? '').replace(/\/$/u, '')
const checks: { path: string; status: number; type: string; ms: number }[] = []
const failures: string[] = []

/** Content type, a <title> on HTML pages, and an expected body pattern. */
function checkBody(
  path: string,
  ct: string,
  text: string,
  want: { type: RegExp | undefined; body: RegExp | undefined; page: boolean },
): void {
  if (want.type) {
    assert.match(ct, want.type, `${path}: content-type ${ct}`)
  }
  if (want.page) {
    assert.match(text, /<title>[^<]+<\/title>/u, `${path}: no <title>`)
  }
  if (want.body) {
    assert.match(text, want.body, `${path}: body does not match ${want.body}`)
  }
}

async function get(path: string, expect = 200, type?: RegExp, body?: RegExp): Promise<string> {
  const start = performance.now()
  const res = await fetch(origin + path)
  const text = await res.text()
  const ct = res.headers.get('content-type') ?? ''
  checks.push({ path, status: res.status, type: ct.replace(/;.*$/u, ''), ms: Math.round(performance.now() - start) })
  try {
    assert.equal(res.status, expect, `${path}: HTTP ${res.status}`)
    checkBody(path, ct, text, { type, body, page: ct.includes('text/html') && expect === 200 })
  } catch (error) {
    failures.push((error as Error).message)
  }
  return text
}

const html = /text\/html/u
for (const p of [
  '',
  'usage',
  'tutorials/',
  'skills/',
  'skills/pharmgx-reporter',
  'reference/skillmd-spec',
  'benchmarks/',
  'community/',
]) {
  await get(BASE + p, 200, html)
}
await get(`${BASE}this-page-does-not-exist`, 404, html)
await get(`${HOME_BASE}this-page-does-not-exist.html`, 404, html)

// The root pages keep every URL they had: a page where there was a page, a redirect stub where
// there was one (its target in a meta refresh).
const rootUrls = JSON.parse(
  readFileSync(new URL('../.vitepress/data/root-urls.json', import.meta.url), 'utf8'),
) as LegacyUrl[]
const escapeRegExp = (s: string): string => s.replaceAll(/[.*+?^${}()|[\]\\]/gu, String.raw`\$&`)
for (const [from, to, source] of rootUrls) {
  const path = HOME_BASE + from.slice(1)
  // A redirect stub must point at its target in a meta refresh.
  const body =
    source === 'redirect' ? new RegExp(`http-equiv="refresh" content="0; url=${escapeRegExp(to)}"`, 'u') : undefined
  await get(path, 200, html, body)
}
// One site: robots.txt, the sitemap and llms.txt are the site's, at its root.
await get(
  `${HOME_BASE}robots.txt`,
  200,
  /text\/plain/u,
  new RegExp(`Sitemap: https://clawbio\\.ai${HOME_BASE}sitemap\\.xml`, 'u'),
)
await get(`${HOME_BASE}llms.txt`, 200, /text\/plain/u, /^# ClawBio/mu)
await get(`${HOME_BASE}llms-full.txt`, 200, /text\/plain/u, /SKILL|skill/u)
const sitemap = await get(`${HOME_BASE}sitemap.xml`, 200, /xml/u, /<urlset/u)
const locs = [...sitemap.matchAll(/<loc>([^<]+)<\/loc>/gu)].map((m) => new URL(m[1] ?? '').pathname)
if (locs.length < 50) {
  failures.push(`sitemap.xml lists only ${locs.length} URLs`)
}
if (!locs.some((l) => l.startsWith(BASE))) {
  failures.push(`sitemap.xml lists no docs page under ${BASE}`)
}
let sitemapOk = 0
for (const l of locs) {
  const res = await fetch(origin + l, { method: 'HEAD' })
  if (res.status === 200) {
    sitemapOk += 1
  } else {
    failures.push(`sitemap ${l}: HTTP ${res.status}`)
  }
}
const index = JSON.parse(await get(`${BASE}.well-known/agent-skills/index.json`, 200, /json/u)) as {
  skills: { name: string; url: string; digest: string }[]
}
if (index.skills.length < 50) {
  failures.push(`agent-skills index lists only ${index.skills.length} skills`)
}
let digestsOk = 0
for (const s of index.skills) {
  const res = await fetch(origin + s.url)
  const buf = Buffer.from(await res.arrayBuffer())
  if (res.status === 200 && `sha256:${createHash('sha256').update(buf).digest('hex')}` === s.digest) {
    digestsOk += 1
  } else {
    failures.push(`agent skill ${s.name}: HTTP ${res.status} or digest mismatch`)
  }
}
local?.server.close()
const report = {
  origin,
  base: BASE,
  checks,
  sitemap: { urls: locs.length, ok: sitemapOk },
  agentSkills: { skills: index.skills.length, digestsOk },
  failures,
}
const file = writeReport('http.json', report)
console.log(
  `http: ${checks.length} routes, sitemap ${sitemapOk}/${locs.length} URLs 200, agent-skills ${digestsOk}/${index.skills.length} digests match, ${failures.length} failures. Report: ${file}`,
)
for (const f of failures.slice(0, 30)) {
  console.log(`  ${f}`)
}
process.exit(failures.length > 0 ? 1 : 0)
