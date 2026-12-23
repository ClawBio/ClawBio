// html-validate on every built VitePress page: the docs (not the legacy decks copied as-is from
// public/) and the root pages of clawbio.ai. Every rule of html-validate's recommended, a11y (WCAG
// techniques H30, H32, H36, H37, H63, H67, H71) and document presets is on; the options and the
// rules switched off below each carry a reason. Findings in VitePress' and its plugins' own markup,
// which the site cannot change without forking the default theme, are waived one by one in
// html-validate-waivers.json (rule, selector or message pattern, and why); a waiver that matches
// nothing fails the run, so the list cannot go stale.
//   npm run build && npm run test:html
import { readFileSync } from 'node:fs'
import { join, relative } from 'node:path'
import { HtmlValidate } from 'html-validate'
import type { ConfigData, Message } from 'html-validate'
import { matches, startTag } from './html-findings.ts'
import type { Finding, Waiver } from './html-findings.ts'
import { BASE, DIST, HOME_DIST, fromPublic, walk, walkRoot, writeReport } from './lib.ts'

const config: ConfigData = {
  root: true,
  extends: ['html-validate:recommended', 'html-validate:a11y', 'html-validate:document'],
  rules: {
    // HTML5 ids: VitePress derives heading ids from heading text ("_1-exome-summary", em dashes);
    // the HTML standard allows any id without spaces, so only the HTML4 form is relaxed.
    'valid-id': ['error', { relaxed: true }],
    // A bare "&" followed by a space is valid HTML5 text; ambiguous ampersands are still errors.
    'no-raw-characters': ['error', { relaxed: true }],
    // VitePress puts the sidebar's group headings (<h2>) before the page's <h1> in source order, so a
    // page may start at <h2>; skipped levels and a second <h1> are still errors. The page having
    // exactly one <h1> is axe's page-has-heading-one, which test:a11y runs.
    'heading-level': ['error', { minInitialRank: 'h2' }],
    // Subresource integrity is for other hosts' files: the site has none, and one may not come in without it.
    'require-sri': ['error', { target: 'crossorigin' }],
    // Titles are the page's H1 plus " | ClawBio". The longest ones are the Benchmarks page's headline and
    // a skill's full name; search engines cut a title at about 60 to 70 characters.
    'long-title': ['error', { maxlength: 73 }],
    // Off: Vue and VitePress set CSS custom properties through style attributes at render; the
    // templates themselves are checked by vue/no-static-inline-styles.
    'no-inline-style': 'off',
    // Off: Vue's class merging (a component's root class plus the caller's) repeats class names in
    // the output; harmless, and not under the templates' control.
    'no-dup-class': 'off',
    // Off: whitespace in generated output (Prettier formats the sources).
    'no-trailing-whitespace': 'off',
    // Off: `disabled` and `disabled=""` are both valid; markdown-it task lists and Vue SSR pick the form.
    'attribute-boolean-style': 'off',
    'attribute-empty-style': 'off',
  },
}

const SITE = join(import.meta.dirname, '..')
const { waivers } = JSON.parse(readFileSync(join(import.meta.dirname, 'html-validate-waivers.json'), 'utf8')) as {
  waivers: Waiver[]
}

/** The built pages: docs pages that VitePress rendered, and the root pages (not redirect stubs). */
function pages(): string[] {
  const docs = walk(DIST)
    .filter((f) => f.endsWith('.html'))
    .filter((f) => !fromPublic(BASE + f.replace(/(^|\/)index\.html$/u, '$1')))
    .map((f) => join(DIST, f))
    .filter((f) => !readFileSync(f, 'utf8').includes('http-equiv="refresh"'))
  const home = walkRoot()
    .filter((f) => f.endsWith('.html'))
    .map((f) => join(HOME_DIST, f))
    .filter((f) => !readFileSync(f, 'utf8').includes('http-equiv="refresh"'))
  return [...docs, ...home]
}

const toFinding = (file: string, html: string, m: Message): Finding => ({
  file: relative(SITE, file),
  line: m.line,
  rule: m.ruleId,
  message: m.message,
  selector: m.selector ?? '',
  element: startTag(html, m.offset),
})

const validator = new HtmlValidate(config)
const files = pages()
const findings: Finding[] = []
for (const file of files) {
  const report = await validator.validateFile(file)
  const html = readFileSync(file, 'utf8')
  findings.push(...report.results.flatMap((r) => r.messages.map((m) => toFinding(file, html, m))))
}
const used = new Map<Waiver, number>(waivers.map((w) => [w, 0]))
const failing = findings.filter((f) => {
  const w = waivers.find((x) => matches(x, f))
  if (w) {
    used.set(w, (used.get(w) ?? 0) + 1)
  }
  return !w
})
const stale = waivers.filter((w) => used.get(w) === 0)
for (const rule of new Set(failing.map((f) => f.rule))) {
  const list = failing.filter((f) => f.rule === rule)
  const lines = list.slice(0, 3).map((f) => `${f.file}:${f.line} ${f.message} [${f.selector}] ${f.element}`)
  console.log(`FAIL ${rule} (${list.length}): ${lines.join('\n    ')}`)
}
for (const w of stale) {
  console.log(`STALE waiver (matches nothing; remove it): ${JSON.stringify(w)}`)
}
const report = writeReport('html-validate.json', {
  presets: config.extends,
  pages: files.length,
  findings: findings.length,
  waived: findings.length - failing.length,
  waivers: waivers.map((w) => ({ ...w, matched: used.get(w) })),
  failing,
})
console.log(
  `html-validate: ${files.length} pages, ${findings.length} findings, ${findings.length - failing.length} waived (${waivers.length} waivers), ${failing.length} failing, ${stale.length} stale waivers. Report: ${report}`,
)
process.exit(failing.length > 0 || stale.length > 0 ? 1 : 0)
