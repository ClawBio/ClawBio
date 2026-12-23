// File check on the build output, after MDN's filecheck: every file in the docs and root-page builds
// stays under a size cap (images 200 KB, anything else 500 KiB), and every SVG is safe (no script,
// no event handler attributes, no external references) and, unless it is a published copy from
// public/, already svgo-clean (svgo saves under 5%). Exceptions, each with its reason, are in
// file-exceptions.json; an exception that matches nothing fails the check.
//   npm run build && npm run test:files
import { existsSync, readFileSync, statSync } from 'node:fs'
import { join } from 'node:path'
import { optimize } from 'svgo'
import { DIST, HOME_DIST, walk, walkRoot, writeReport } from './lib.ts'

const SITE = join(import.meta.dirname, '..')
const IMAGE = /\.(png|jpe?g|gif|webp|avif)$/iu
const IMAGE_CAP = 200 * 1024
const FILE_CAP = 500 * 1024
const SVGO_SLACK = 0.05

interface Exception {
  pattern: string
  reason: string
}
const { exceptions } = JSON.parse(readFileSync(join(import.meta.dirname, 'file-exceptions.json'), 'utf8')) as {
  exceptions: Exception[]
}
const used = new Map<Exception, number>(exceptions.map((e) => [e, 0]))

const files = [
  ...walk(DIST).map((f) => ({ rel: `docs/${f}`, path: join(DIST, f), published: existsSync(join(SITE, 'public', f)) })),
  ...walkRoot().map((f) => ({ rel: `root/${f}`, path: join(HOME_DIST, f), published: false })),
]
const problems: string[] = []
const svgNotes: string[] = []
let oversized = 0
for (const f of files) {
  const { size } = statSync(f.path)
  const cap = IMAGE.test(f.rel) ? IMAGE_CAP : FILE_CAP
  if (size > cap) {
    oversized += 1
    const e = exceptions.find((x) => new RegExp(x.pattern, 'u').test(f.rel))
    if (e) {
      used.set(e, (used.get(e) ?? 0) + 1)
    } else {
      problems.push(`${f.rel}: ${Math.round(size / 1024)} KB, over the ${cap / 1024} KB cap`)
    }
  }
  if (f.rel.endsWith('.svg')) {
    const svg = readFileSync(f.path, 'utf8')
    if (/<script|\son[a-z]+\s*=|<foreignObject|(?:xlink:)?href="(?:https?:)?\/\//iu.test(svg)) {
      problems.push(`${f.rel}: SVG has a script, an event handler, foreignObject or an external reference`)
    }
    const saving = 1 - optimize(svg, { multipass: true }).data.length / svg.length
    const note = `${f.rel}: svgo would save ${Math.round(saving * 100)}%`
    if (saving > SVGO_SLACK && !f.published) {
      problems.push(`${note}; run svgo on its source`)
    } else if (saving > SVGO_SLACK) {
      svgNotes.push(`${note} (published copy from public/, not rewritten)`)
    }
  }
}
for (const [e, n] of used) {
  if (n === 0) {
    problems.push(`stale exception (matches no oversized file; remove it): ${e.pattern}`)
  }
}
for (const p of problems) {
  console.log(`FAIL ${p}`)
}
const report = writeReport('files.json', {
  files: files.length,
  oversized,
  excepted: oversized - problems.filter((p) => p.includes('cap')).length,
  exceptions: [...used].map(([exception, matched]) => ({ exception, matched })),
  svgNotes,
  problems,
})
console.log(
  `files: ${files.length} files, ${oversized} over a cap (${problems.length} problems), ${svgNotes.length} SVG notes. Report: ${report}`,
)
process.exit(problems.length > 0 ? 1 : 0)
