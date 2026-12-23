// Bundle budgets over .vitepress/dist (the one site: root pages and docs): every JS
// and CSS file compressed with gzip -9 and brotli q11, checked against the per-entry limits in
// checks/budgets.json, plus the total each site's front page loads.
// Also flags (in the report, without failing) images over images.maxBytes and <img> tags in built pages without width and height.
//   npm run build && npm run test:size
import { readFileSync } from 'node:fs'
import { join } from 'node:path'
import { brotliCompressSync, constants, gzipSync } from 'node:zlib'
import { DIST, HOME_BASE, HOME_DIST, walk, writeReport } from './lib.ts'

interface Rule {
  name: string
  pattern: string
  gzip: number
  brotli: number
}
interface Budget {
  files: Rule[]
  initial: { page: string; gzip: number; brotli: number }
}
const budgets = JSON.parse(readFileSync(new URL('budgets.json', import.meta.url), 'utf8')) as Budget & {
  home: Pick<Budget, 'initial'>
  images: { maxBytes: number }
}
const measure = (file: string): { raw: number; gzip: number; brotli: number } => {
  const buf = readFileSync(file)
  return {
    raw: buf.length,
    gzip: gzipSync(buf, { level: 9 }).length,
    brotli: brotliCompressSync(buf, { params: { [constants.BROTLI_PARAM_QUALITY]: 11 } }).length,
  }
}
const problems: string[] = []
type Entries = Record<
  string,
  { files: number; raw: number; gzip: number; brotli: number; largest: string; largestGzip: number }
>

type Size = ReturnType<typeof measure>

/** Adds one asset's sizes to its rule's entry. */
function add(entries: Entries, name: string, f: string, s: Size): void {
  const e = entries[name] ?? { files: 0, raw: 0, gzip: 0, brotli: 0, largest: '', largestGzip: 0 }
  entries[name] = e
  e.files += 1
  e.raw += s.raw
  e.gzip += s.gzip
  e.brotli += s.brotli
  if (s.gzip > e.largestGzip) {
    Object.assign(e, { largest: f, largestGzip: s.gzip })
  }
}

/** One asset against its rule's gzip and brotli limits. */
function check(rule: Rule, f: string, s: Size, label: string): void {
  if (s.gzip > rule.gzip) {
    problems.push(`${label} ${f} (${rule.name}): gzip ${s.gzip} > ${rule.gzip}`)
  }
  if (s.brotli > rule.brotli) {
    problems.push(`${label} ${f} (${rule.name}): brotli ${s.brotli} > ${rule.brotli}`)
  }
}

/** Each asset of one build against its rules; the sizes per rule. */
function assets(dist: string, rules: readonly Rule[], label: string): Entries {
  const entries: Entries = {}
  const dir = join(dist, 'assets')
  for (const f of walk(dir).filter((name) => /\.(js|css)$/u.test(name))) {
    const rule = rules.find((r) => new RegExp(r.pattern, 'u').test(f))
    if (rule) {
      const s = measure(join(dir, f))
      add(entries, rule.name, f, s)
      check(rule, f, s, label)
    }
  }
  return entries
}

/** What a front page loads up front: its stylesheets, module scripts and modulepreloads. */
function initialLoad(
  dist: string,
  base: string,
  limit: Budget['initial'],
  label: string,
): { files: string[]; gzip: number; brotli: number } {
  const page = readFileSync(join(dist, limit.page), 'utf8')
  const urls = [...page.matchAll(/<(?:link|script)\b[^>]*?(?:href|src)="([^"]+\.(?:js|css))"/gu)]
    .flatMap((m) => m.slice(1, 2))
    .filter((u) => u.startsWith(base))
    .map((u) => u.slice(base.length))
  const initial = { files: [...new Set(urls)], gzip: 0, brotli: 0 }
  for (const f of initial.files) {
    const s = measure(join(dist, f))
    initial.gzip += s.gzip
    initial.brotli += s.brotli
  }
  if (initial.gzip > limit.gzip) {
    problems.push(`${label} initial load: gzip ${initial.gzip} > ${limit.gzip}`)
  }
  if (initial.brotli > limit.brotli) {
    problems.push(`${label} initial load: brotli ${initial.brotli} > ${limit.brotli}`)
  }
  return initial
}

// One site: one set of assets (dist/assets) for the root pages and the docs.
const entries = assets(HOME_DIST, budgets.files, 'site')
const initial = initialLoad(HOME_DIST, HOME_BASE, budgets.initial, 'docs home page')
const homeInitial = initialLoad(HOME_DIST, HOME_BASE, budgets.home.initial, 'landing page')

// Images: heavy files, and <img> without intrinsic size (layout shift).
const images = walk(DIST).filter((f) => /\.(png|jpe?g|gif|webp|avif|svg)$/iu.test(f))
const heavyImages = images
  .map((f) => ({ file: f, bytes: readFileSync(join(DIST, f)).length }))
  .filter((i) => i.bytes > budgets.images.maxBytes)
const unsized: string[] = []
for (const f of walk(DIST).filter((name) => name.endsWith('.html'))) {
  for (const m of readFileSync(join(DIST, f), 'utf8').matchAll(/<img\b[^>]*>/giu)) {
    const [tag] = m
    if (!/\bwidth=/u.test(tag) || !/\bheight=/u.test(tag)) {
      unsized.push(`${f}: ${tag.slice(0, 120)}`)
    }
  }
}

const file = writeReport('size.json', {
  budgets,
  entries,
  initial,
  home: { initial: homeInitial },
  images: images.length,
  heavyImages,
  unsizedImages: unsized,
  problems,
})
for (const [name, e] of Object.entries(entries)) {
  console.log(
    `${name.padEnd(24)} ${String(e.files).padStart(4)} files  gzip ${(e.gzip / 1024).toFixed(1)} KB  brotli ${(e.brotli / 1024).toFixed(1)} KB  largest ${e.largest} (${(e.largestGzip / 1024).toFixed(1)} KB gz)`,
  )
}
for (const [name, load] of [
  ['docs home', initial],
  ['landing', homeInitial],
] as const) {
  console.log(
    `${name} initial load: ${load.files.length} files, gzip ${(load.gzip / 1024).toFixed(1)} KB, brotli ${(load.brotli / 1024).toFixed(1)} KB`,
  )
}
console.log(
  `flagged: ${heavyImages.length} images over ${budgets.images.maxBytes / 1024} KB, ${unsized.length} <img> without width/height (see report)`,
)
console.log(`size: ${problems.length} budget problems. Report: ${file}`)
for (const p of problems.slice(0, 60)) {
  console.log(`  ${p}`)
}
process.exit(problems.length > 0 ? 1 : 0)
