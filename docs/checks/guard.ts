// Fails when the built site carries a secret, an internal host or IP, a path from someone's machine,
// or what looks like real patient data (ClawBio docs use the demo genome and synthetic fixtures only).
// Scans every text file in .vitepress/dist: the docs (docs/) and the root pages, reported as root/.... Documented exceptions (a tutorial that tells readers to open
// http://localhost:8501 on their own machine) live in checks/guard-allow.json with a reason each.
//   npm run build && npm run guard
import { readFileSync } from 'node:fs'
import { join } from 'node:path'
import { DIST, HOME_DIST, walk, walkRoot, writeReport } from './lib.ts'

const RULES: [string, RegExp][] = [
  ['private key', /-----BEGIN (?:RSA |EC |OPENSSH |DSA |PGP )?PRIVATE KEY-----/u],
  ['AWS access key', /\b(?:AKIA|ASIA)[0-9A-Z]{16}\b/u],
  ['GitHub token', /\b(?:gh[pousr]_[A-Za-z0-9]{36,}|github_pat_[A-Za-z0-9_]{50,})\b/u],
  ['Anthropic key', /\bsk-ant-[A-Za-z0-9_-]{20,}/u],
  ['OpenAI-style key', /\bsk-(?:proj-)?[A-Za-z0-9]{32,}\b/u],
  ['Google API key', /\bAIza[0-9A-Za-z_-]{35}\b/u],
  ['Slack token', /\bxox[abprs]-[A-Za-z0-9-]{10,}/u],
  ['Stripe live key', /\b[rs]k_live_[A-Za-z0-9]{20,}/u],
  ['JWT', /\beyJ[A-Za-z0-9_-]{10,}\.eyJ[A-Za-z0-9_-]{10,}\.[A-Za-z0-9_-]{10,}/u],
  ['credential in URL', /\b[a-z][a-z0-9+.-]*:\/\/[^\s/:@"'<>]+:[^\s/@"'<>]{3,}@[a-z0-9.-]+/iu],
  [
    'private IPv4',
    /\b(?:10\.(?:\d{1,3}\.){2}\d{1,3}|192\.168\.\d{1,3}\.\d{1,3}|172\.(?:1[6-9]|2\d|3[01])\.\d{1,3}\.\d{1,3})\b/u,
  ],
  ['internal host', /\b[a-z0-9-]+(?:\.[a-z0-9-]+)*\.(?:internal|corp|lan|intranet)\b/iu],
  ['loopback URL', /\bhttps?:\/\/(?:localhost|127\.0\.0\.1|0\.0\.0\.0)(?::\d+)?/iu],
  [
    'local path',
    /(?:\/home\/[a-z_][a-z0-9_-]*\/|\/Users\/[A-Za-z][\w.-]*\/|[A-Z]:\\Users\\|\/root\/|\/mnt\/(?:user-data|project-files)\/)/u,
  ],
  // Patient identifiers. Each needs its label next to the value (an NHS number, MRN or date of birth
  // with a "NHS"/"MRN"/"DOB" label), so ordinary numbers and dates do not match.
  ['NHS number', /\bNHS(?:\s+(?:number|no\.?))?\s*[:#]?\s*\d{3}[ -]?\d{3}[ -]?\d{4}\b/iu],
  ['medical record number', /\b(?:MRN|medical record (?:number|no\.?))\s*[:#]\s*[A-Z]{0,3}\d{5,}\b/iu],
  ['date of birth', /\b(?:DOB|date of birth)\s*[:=]\s*(?:\d{4}-\d{2}-\d{2}|\d{1,2}[/.-]\d{1,2}[/.-]\d{2,4})\b/iu],
  [
    'patient name with DOB',
    /\b(?:patient|name)\s*[:=]\s*[A-Z][a-z]+ [A-Z][a-z]+\b[^\n]{0,60}\b(?:DOB|date of birth)\b/u,
  ],
  // Hospital data: Sidra Medicine is a maintainer's affiliation (talks name it), so only "Sidra patients",
  // "Sidra cohort", "patients from Sidra" and the like match.
  [
    'Sidra patient data',
    /\bSidra(?:\s+Medicine)?\s+(?:patients?|cohort|MRN|medical records?|EHR|clinical data)\b|\b(?:patients?|cohort|MRN|medical records?|EHR|clinical data)\s+(?:from|at|of)\s+Sidra\b/iu,
  ],
]
interface Allow {
  file: string
  rule: string
  match: string
  reason: string
}
const { allow } = JSON.parse(readFileSync(new URL('guard-allow.json', import.meta.url), 'utf8')) as { allow: Allow[] }
const used = new Set<Allow>()
const hits: { file: string; line: number; rule: string; match: string }[] = []
const TEXT = /\.(html|js|mjs|css|json|txt|md|xml|svg|map)$/u
/** Every text file of both builds: [path as reported and allow-listed, file on disk]. */
const files = [
  ...walk(DIST).map((f) => [f, join(DIST, f)] as const),
  ...walkRoot().map((f) => [`root/${f}`, join(HOME_DIST, f)] as const),
].filter(([f]) => TEXT.test(f))
for (const [f, path] of files) {
  for (const [i, line] of readFileSync(path, 'utf8').split('\n').entries()) {
    const found = RULES.flatMap(([rule, re]) =>
      [...line.matchAll(new RegExp(re.source, `${re.flags}g`))].map((m) => ({ rule, match: m[0] })),
    )
    for (const { rule, match } of found) {
      const a = allow.find((x) => x.rule === rule && new RegExp(x.file, 'u').test(f) && match.startsWith(x.match))
      if (a) {
        used.add(a)
      } else {
        hits.push({ file: f, line: i + 1, rule, match: match.slice(0, 80) })
      }
    }
  }
}
const unused = allow.filter((a) => !used.has(a))
const file = writeReport('guard.json', {
  files: files.length,
  rules: RULES.map(([r]) => r),
  allowed: used.size,
  unusedAllowances: unused,
  hits,
})
console.log(
  `guard: ${files.length} files, ${RULES.length} rules, ${hits.length} hits, ${used.size} documented exceptions used. Report: ${file}`,
)
for (const h of hits.slice(0, 40)) {
  console.log(`  ${h.file}:${h.line} ${h.rule}: ${h.match}`)
}
for (const a of unused) {
  console.log(`  unused allowance (remove it): ${a.rule} ${a.match} in ${a.file}`)
}
process.exit(hits.length > 0 || unused.length > 0 ? 1 : 0)
