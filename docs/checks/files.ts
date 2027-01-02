import { readFileSync, statSync } from 'node:fs'
import { join } from 'node:path'
import { DIST, walk, writeReport } from './lib.ts'

const IMAGE = /\.(png|jpe?g|gif|webp|avif)$/iu
const IMAGE_CAP = 200 * 1024
const FILE_CAP = 500 * 1024

const files = walk(DIST)
const problems: string[] = []
for (const f of files) {
  const { size } = statSync(join(DIST, f))
  const cap = IMAGE.test(f) ? IMAGE_CAP : FILE_CAP
  if (size > cap) {
    problems.push(`${f}: ${Math.round(size / 1024)} KB, over the ${cap / 1024} KB cap`)
  }
  if (f.endsWith('.svg')) {
    const svg = readFileSync(join(DIST, f), 'utf8')
    if (/<script|\son[a-z]+\s*=|<foreignObject|(?:xlink:)?href="(?:https?:)?\/\//iu.test(svg)) {
      problems.push(`${f}: SVG has a script, an event handler, foreignObject or an external reference`)
    }
  }
}
for (const p of problems) {
  console.log(`FAIL ${p}`)
}
const report = writeReport('files.json', { files: files.length, problems })
console.log(`files: ${files.length} files, ${problems.length} problems. Report: ${report}`)
process.exit(problems.length > 0 ? 1 : 0)
