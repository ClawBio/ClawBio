import assert from 'node:assert/strict'
import { createHash } from 'node:crypto'
import { readFileSync } from 'node:fs'
import { moved } from '../src/redirects.ts'
import { BASE, fileOnGitHubPages, serve, writeReport } from './lib.ts'

const DOCS = `${BASE}docs/`

const local = process.env['TEST_BASE_URL'] === undefined ? await serve() : null
const origin = (process.env['TEST_BASE_URL'] ?? local?.origin ?? '').replace(/\/$/u, '')
const checks: { path: string; status: number; type: string; ms: number }[] = []
const failures: string[] = []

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

async function get(path: string, expect: number, type?: RegExp, body?: RegExp): Promise<string> {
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
  'community/',
]) {
  await get(DOCS + p, 200, html)
}
await get(`${BASE}this-page-does-not-exist`, 404, html)

for (const [from, to] of Object.entries(moved)) {
  const target = to.startsWith('/') ? BASE + to.slice(1) : to
  const text = await get(BASE + from.slice(1), 200, html)
  if (!text.includes(`http-equiv="refresh" content="0; url=${target}"`)) {
    failures.push(`${from} does not send its reader to ${target}`)
  }
  if (to.startsWith('/')) {
    const { pathname, hash } = new URL(target, origin)
    const landed = fileOnGitHubPages(pathname)
    if (landed === null || (hash !== '' && !readFileSync(landed, 'utf8').includes(` id="${hash.slice(1)}"`))) {
      failures.push(`${from} sends its reader to ${target}, which does not exist`)
    }
  }
}
await get(`${BASE}robots.txt`, 200, /text\/plain/u, /^Sitemap: https:\/\/clawbio\.ai\/sitemap\.xml$/mu)
await get(`${BASE}llms.txt`, 200, /text\/plain/u, /^# ClawBio/mu)
const sitemap = await get(`${BASE}sitemap.xml`, 200, /xml/u, /<urlset/u)
const locs = [...sitemap.matchAll(/<loc>([^<]+)<\/loc>/gu)].map((m) => new URL(m[1] ?? '').pathname)
if (locs.length < 50) {
  failures.push(`sitemap.xml lists only ${locs.length} URLs`)
}
if (!locs.some((l) => l.startsWith('/docs/'))) {
  failures.push(`sitemap.xml lists no docs page`)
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
const index = JSON.parse(await get(`${DOCS}.well-known/agent-skills/index.json`, 200, /json/u)) as {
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
