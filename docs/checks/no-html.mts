// No hand-written HTML (`npm run test:no-html`, site rule 4, SITE-RULES.md): pages are Markdown.
// Fails on any tracked .html file in the repository except the presentation decks chosen
// to keep as static HTML (docs/public/presentations/, slides/) and the skills' own example outputs and test
// fixtures (each skill folder is self-contained). Redirect stubs are generated into the build, not
// tracked, so none is listed here.
import { execFileSync } from 'node:child_process'
import { join } from 'node:path'
import process from 'node:process'

const REPO = join(import.meta.dirname, '../..')
const KEPT = [
  // The decks, kept as they are.
  /^(?:docs\/public\/presentations|slides)\//u,
  // A skill's example report, test fixture or bundled web UI belongs to the skill.
  /^skills\/[^/]+\/(?:examples|tests|demo|web)\//u,
]
const html = execFileSync('git', ['ls-files', '-z', '*.html'], { cwd: REPO, encoding: 'utf8' })
  .split('\0')
  .filter((f) => f !== '')
const bad = html.filter((f) => !KEPT.some((re) => re.test(f)))
for (const f of bad) {
  console.error(`FAIL ${f}: hand-written HTML; write the page in Markdown`)
}
console.log(`no-html: ${html.length} tracked .html files, ${bad.length} outside the kept decks and skill examples.`)
process.exit(bad.length > 0 ? 1 : 0)
