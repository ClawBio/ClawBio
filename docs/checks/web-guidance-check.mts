#!/usr/bin/env node
// Usage: node checks/web-guidance-check.mts [report.json]
//
// Runs Modern Web Guidance's legacy-scan (Chrome, Edge, Firefox and MDN's guides) over the
// site's code and the published decks, and fails on any finding that is not in
// checks/web-guidance-baseline.json. The baseline holds findings we checked and chose to
// keep, each with the reason; matching is by guide and file, so moving a line doesn't break
// it. Remove an entry once its code is fixed.
import { execFile } from 'node:child_process'
import { mkdir, readFile, writeFile } from 'node:fs/promises'
import { dirname } from 'node:path'
import { promisify } from 'node:util'

interface Accepted {
  guide: string
  file: string
  reason: string
}
interface Finding {
  guide: string
  file: string
  line: number
  message: string
}
interface ScanReport {
  guides?: { guideId: string; rules?: { findings?: { file: string; line: number; message: string }[] }[] }[]
}

// oxlint-disable-next-line typescript/strict-void-return -- promisify ignores the ChildProcess that execFile returns
const run = promisify(execFile)
const out = process.argv[2] ?? 'test-results/web-guidance.json'
const version = '1.0.5'
const targets = ['.vitepress/theme', '.vitepress/config.ts', 'public']
const { accepted } = JSON.parse(await readFile('checks/web-guidance-baseline.json', 'utf8')) as { accepted: Accepted[] }
const key = (f: { guide: string; file: string }): string => `${f.guide} ${f.file}`
const known = new Set(accepted.map((f) => key(f)))

const { stdout } = await run(
  'npx',
  ['--yes', `modern-web-guidance@${version}`, 'legacy-scan', ...targets, '--json', '--telemetry=false'],
  { maxBuffer: 32 * 1024 * 1024 },
)
const report = JSON.parse(stdout) as ScanReport
const findings: Finding[] = (report.guides ?? []).flatMap((guide) =>
  (guide.rules ?? []).flatMap((rule) =>
    (rule.findings ?? []).map((f) => ({ guide: guide.guideId, file: f.file, line: f.line, message: f.message })),
  ),
)

const found = new Set(findings.map((f) => key(f)))
const fresh = findings.filter((f) => !known.has(key(f)))
const stale = accepted.filter((b) => !found.has(key(b)))
await mkdir(dirname(out), { recursive: true })
await writeFile(out, `${JSON.stringify({ version, targets, findings, fresh, stale }, null, 2)}\n`)

console.log(
  `modern-web-guidance ${version}: ${findings.length} finding(s), ${findings.length - fresh.length} accepted, ${fresh.length} new`,
)
for (const f of fresh) {
  console.log(`  NEW ${f.guide} ${f.file}:${f.line}\n      ${f.message}`)
}
for (const b of stale) {
  console.log(`  fixed, remove from the baseline: ${b.guide} ${b.file}`)
}
if (fresh.length > 0) {
  console.log(
    '\nRead the guide (npx modern-web-guidance retrieve <guide>) and fix the code,' +
      ' or add the finding to checks/web-guidance-baseline.json with the reason it stays.',
  )
}
process.exit(fresh.length > 0 || stale.length > 0 ? 1 : 0)
