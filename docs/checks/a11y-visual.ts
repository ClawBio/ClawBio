// A second rule engine and a visual report. IBM Equal Access (accessibility-checker-engine, the
// "IBM_Accessibility" ruleset: WCAG 2.2 A/AA plus IBM's own requirements) and axe-core (with
// best-practice rules, and its "needs review" results) run on every hand-written docs page, every
// root page and both 404 pages, at 1280 and 390 px, in light and dark. Every finding is outlined on a
// full-page screenshot, numbered, and listed in an HTML report:
//   .cache/test-results/a11y-visual/index.html  (+ one PNG per page and view with findings)
// Showcase pages also get a tab-order screenshot (each tab stop numbered, in order) and a
// landmarks-and-headings screenshot, the overlays tools such as Accessibility Insights draw.
//
// Gate: an IBM violation (confidence FAIL) fails the run, unless a11y-visual-waivers.json waives
// it with a reason; a waiver that matches nothing fails too. axe violations are annotated here but
// gated by test:a11y (checks/a11y.ts), so one finding does not fail two jobs. IBM "potential" and
// "manual" violations, IBM recommendations and axe "needs review" are annotated and counted, not
// failed: each needs a person to judge it.
//   npm run build && npm run test:a11y-visual
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs'
import { join, relative } from 'node:path'
import { AxeBuilder } from '@axe-core/playwright'
import { chromium } from 'playwright-core'
import type { Browser, Page } from 'playwright-core'
import { BASE, HOME_BASE, homePages, launchOptions, localOnly, pageSets, serve, writeReport } from './lib.ts'

const SITE = join(import.meta.dirname, '..')
const OUT = join(SITE, '.cache/test-results/a11y-visual')
const ACE = join(SITE, 'node_modules/accessibility-checker-engine/ace.js')
const AXE_TAGS = ['wcag2a', 'wcag2aa', 'wcag21a', 'wcag21aa', 'wcag22aa', 'best-practice', 'experimental']
/** Pages that also get tab-order and landmark screenshots. */
const SHOWCASE = new Set([HOME_BASE, BASE, `${BASE}skills/`, `${BASE}tutorials/setup`])
const VIEWS = [
  { name: 'desktop-light', width: 1280, height: 800, scheme: 'light' },
  { name: 'desktop-dark', width: 1280, height: 800, scheme: 'dark' },
  { name: 'phone-light', width: 390, height: 844, scheme: 'light' },
  { name: 'phone-dark', width: 390, height: 844, scheme: 'dark' },
] as const
/** Full-page screenshots are cut at this height (px): a few long pages run to 30,000 px. */
const MAX_SHOT = 12_000

type Level = 'violation' | 'review' | 'recommendation'
interface Box {
  x: number
  y: number
  w: number
  h: number
}
interface Finding {
  engine: 'ibm' | 'axe'
  level: Level
  rule: string
  message: string
  snippet: string
  box: Box | null
  waived?: string
}
interface Waiver {
  engine: 'ibm' | 'axe'
  rule: string
  /** Regular expression on the page path. */
  page?: string
  /** Regular expression on the element's HTML snippet. */
  snippet?: string
  /** Regular expression on the message. */
  message?: string
  reason: string
}
interface PageResult {
  page: string
  view: string
  findings: Finding[]
  shot?: string
  extra: string[]
  error?: string
}

const { waivers } = JSON.parse(readFileSync(join(import.meta.dirname, 'a11y-visual-waivers.json'), 'utf8')) as {
  waivers: Waiver[]
}
const used = new Map<Waiver, number>(waivers.map((w) => [w, 0]))
const test = (re: string | undefined, s: string): boolean => re === undefined || new RegExp(re, 'u').test(s)

const sameRule = (x: Waiver, f: Finding): boolean => x.engine === f.engine && x.rule === f.rule
const matches = (x: Waiver, page: string, f: Finding): boolean =>
  [test(x.page, page), test(x.snippet, f.snippet), test(x.message, f.message)].every(Boolean)

function waive(page: string, f: Finding): void {
  const w = waivers.find((x) => sameRule(x, f) && matches(x, page, f))
  if (w) {
    f.waived = w.reason
    used.set(w, (used.get(w) ?? 0) + 1)
  }
}

/** IBM Equal Access on the loaded page: every result that is not a pass, with its box on the page. */
async function ibm(page: Page): Promise<Finding[]> {
  await page.addScriptTag({ path: ACE })
  return page.evaluate(async () => {
    interface Issue {
      ruleId: string
      value: [string, string]
      message: string
      snippet: string
      node: Node
    }
    const { ace } = globalThis as unknown as {
      ace: { Checker: new () => { check: (d: Document, r: string[]) => Promise<{ results: Issue[] }> } }
    }
    const report = await new ace.Checker().check(document, ['IBM_Accessibility'])
    // [policy, confidence] to a level: passes and information are dropped.
    const levels: Record<string, Level> = {
      'VIOLATION/FAIL': 'violation',
      'VIOLATION/POTENTIAL': 'review',
      'VIOLATION/MANUAL': 'review',
      'RECOMMENDATION/FAIL': 'recommendation',
      'RECOMMENDATION/POTENTIAL': 'recommendation',
      'RECOMMENDATION/MANUAL': 'recommendation',
    }
    const scroll = { x: scrollX, y: scrollY }
    const boxOfNode = (node: Node): { x: number; y: number; w: number; h: number } | null => {
      const rect = (node instanceof Element ? node : node.parentElement)?.getBoundingClientRect()
      const shown = rect !== undefined && rect.width + rect.height > 0
      return shown ? { x: rect.left + scroll.x, y: rect.top + scroll.y, w: rect.width, h: rect.height } : null
    }
    return report.results.flatMap((r) => {
      const l = levels[r.value.join('/')]
      return l === undefined
        ? []
        : [
            {
              engine: 'ibm' as const,
              level: l,
              rule: r.ruleId,
              message: r.message,
              snippet: r.snippet.slice(0, 300),
              box: boxOfNode(r.node),
            },
          ]
    })
  })
}

/** The page-coordinate box of the element a CSS selector names, if it is rendered. */
async function boxOf(page: Page, selector: string): Promise<Box | null> {
  const box = await page.evaluate((sel) => {
    const el = document.querySelector(sel)
    const rect = el?.getBoundingClientRect()
    return rect && rect.width + rect.height > 0
      ? { x: rect.left + scrollX, y: rect.top + scrollY, w: rect.width, h: rect.height }
      : null
  }, selector)
  return box
}

type AxeResult = Awaited<ReturnType<AxeBuilder['analyze']>>['violations'][number]

/** Best-practice rules are advice: a violation of one counts as a recommendation. */
const axeLevel = (v: AxeResult, level: 'violation' | 'review'): Level =>
  level === 'violation' && v.tags.includes('best-practice') ? 'recommendation' : level
const axeMessage = (v: AxeResult, n: AxeResult['nodes'][number]): string =>
  n.failureSummary?.split('\n').slice(0, 2).join(' ') ?? v.help

/** One axe node as a finding. */
async function axeFinding(
  page: Page,
  v: AxeResult,
  n: AxeResult['nodes'][number],
  level: 'violation' | 'review',
): Promise<Finding> {
  const box = await boxOf(page, String(n.target.at(-1) ?? '')).catch(() => null)
  return {
    engine: 'axe',
    level: axeLevel(v, level),
    rule: v.id,
    message: axeMessage(v, n),
    snippet: n.html.slice(0, 300),
    box,
  }
}

/** axe-core violations and "needs review" (incomplete) results, one finding per node. */
async function axe(page: Page): Promise<Finding[]> {
  const r = await new AxeBuilder({ page }).withTags(AXE_TAGS).analyze()
  const groups = [
    ...r.violations.map((v) => ({ v, level: 'violation' as const })),
    ...r.incomplete.map((v) => ({ v, level: 'review' as const })),
  ]
  const out: Finding[] = []
  for (const { v, level } of groups) {
    for (const n of v.nodes.slice(0, 20)) {
      out.push(await axeFinding(page, v, n, level))
    }
  }
  return out
}

const COLOURS: Record<Level, string> = { violation: '#d0021b', review: '#b45309', recommendation: '#1d4ed8' }

/** Draw a numbered outline around each finding's box. */
async function annotate(page: Page, findings: Finding[]): Promise<void> {
  const marks = findings.flatMap((f, i) =>
    f.box ? [{ ...f.box, n: i + 1, colour: COLOURS[f.level], dashed: f.waived !== undefined }] : [],
  )
  await page.evaluate((list) => {
    const layer = document.createElement('div')
    layer.dataset['a11yOverlay'] = ''
    layer.style.cssText =
      'position:absolute;inset:0 auto auto 0;width:0;height:0;z-index:2147483647;pointer-events:none'
    for (const m of list) {
      const box = document.createElement('div')
      box.style.cssText = `position:absolute;left:${m.x - 2}px;top:${m.y - 2}px;width:${m.w + 4}px;height:${m.h + 4}px;outline:3px ${m.dashed ? 'dashed' : 'solid'} ${m.colour};outline-offset:0`
      const tag = document.createElement('span')
      tag.textContent = String(m.n)
      tag.style.cssText = `position:absolute;left:-3px;top:-20px;background:${m.colour};color:#fff;font:700 12px/18px system-ui,sans-serif;padding:0 5px;border-radius:3px`
      box.append(tag)
      layer.append(box)
    }
    document.body.append(layer)
  }, marks)
}

async function removeOverlay(page: Page): Promise<void> {
  await page.evaluate(() => {
    for (const el of document.querySelectorAll('[data-a11y-overlay]')) {
      el.remove()
    }
  })
}

const fileName = (page: string, view: string, kind: string): string =>
  `${(page.replaceAll(/^\/+|\/+$/gu, '') || 'root').replaceAll(/[^a-z0-9]+/giu, '-')}--${view}--${kind}.png`

async function shoot(page: Page, name: string): Promise<string> {
  const height = await page.evaluate(() => document.documentElement.scrollHeight)
  const width = page.viewportSize()?.width ?? 1280
  await page.screenshot({
    path: join(OUT, name),
    fullPage: true,
    clip: { x: 0, y: 0, width, height: Math.min(height, MAX_SHOT) },
  })
  return name
}

/** Press Tab through the page and number each focused element, in order (at most 80 stops). */
async function tabOrder(page: Page): Promise<Box[]> {
  await page.evaluate(() => {
    ;(document.activeElement as HTMLElement | null)?.blur()
    window.scrollTo(0, 0)
  })
  const stops: Box[] = []
  for (let i = 0; i < 80; i += 1) {
    await page.keyboard.press('Tab')
    const box = await page.evaluate(() => {
      const el = document.activeElement
      if (!el || el === document.body) {
        return null
      }
      const r = el.getBoundingClientRect()
      return { x: r.left + scrollX, y: r.top + scrollY, w: r.width, h: r.height }
    })
    if (!box) {
      break
    }
    stops.push(box)
  }
  return stops
}

/** Outline landmarks (purple) and headings (green, with their level). */
async function landmarksAndHeadings(page: Page): Promise<void> {
  await page.evaluate(() => {
    const layer = document.createElement('div')
    layer.dataset['a11yOverlay'] = ''
    layer.style.cssText =
      'position:absolute;inset:0 auto auto 0;width:0;height:0;z-index:2147483647;pointer-events:none'
    const mark = (el: Element, label: string, colour: string): void => {
      const r = el.getBoundingClientRect()
      if (r.width + r.height === 0) {
        return
      }
      const box = document.createElement('div')
      box.style.cssText = `position:absolute;left:${r.left + scrollX}px;top:${r.top + scrollY}px;width:${r.width}px;height:${r.height}px;outline:2px solid ${colour}`
      const tag = document.createElement('span')
      tag.textContent = label
      tag.style.cssText = `position:absolute;left:0;top:0;background:${colour};color:#fff;font:700 11px/16px system-ui,sans-serif;padding:0 4px`
      box.append(tag)
      layer.append(box)
    }
    const landmarks =
      'header,nav,main,aside,footer,[role=banner],[role=navigation],[role=main],[role=complementary],[role=contentinfo],[role=search],[role=region],section[aria-label],form[aria-label]'
    for (const el of document.querySelectorAll(landmarks)) {
      const role = [el.getAttribute('role'), el.localName].find(Boolean)
      mark(el, [role, el.getAttribute('aria-label')].filter(Boolean).join(': '), '#7c3aed')
    }
    for (const el of document.querySelectorAll('h1,h2,h3,h4,h5,h6,[role=heading]')) {
      const level = el.getAttribute('aria-level')
      mark(el, level === null ? el.tagName.toLowerCase() : `h${level}`, '#047857')
    }
    document.body.append(layer)
  })
}

async function drawTabStops(page: Page, stops: Box[]): Promise<void> {
  await page.evaluate((list) => {
    const layer = document.createElement('div')
    layer.dataset['a11yOverlay'] = ''
    layer.style.cssText =
      'position:absolute;inset:0 auto auto 0;width:0;height:0;z-index:2147483647;pointer-events:none'
    for (const [i, s] of list.entries()) {
      const box = document.createElement('div')
      box.style.cssText = `position:absolute;left:${s.x - 2}px;top:${s.y - 2}px;width:${s.w + 4}px;height:${s.h + 4}px;outline:2px solid #0f766e`
      const tag = document.createElement('span')
      tag.textContent = String(i + 1)
      tag.style.cssText =
        'position:absolute;left:-10px;top:-10px;min-width:20px;height:20px;border-radius:10px;background:#0f766e;color:#fff;font:700 11px/20px system-ui,sans-serif;text-align:center'
      box.append(tag)
      layer.append(box)
    }
    document.body.append(layer)
  }, stops)
}

async function showcase(page: Page, r: PageResult): Promise<void> {
  await landmarksAndHeadings(page)
  r.extra.push(await shoot(page, fileName(r.page, r.view, 'landmarks')))
  await removeOverlay(page)
  await drawTabStops(page, await tabOrder(page))
  r.extra.push(await shoot(page, fileName(r.page, r.view, 'tab-order')))
  await removeOverlay(page)
}

/** Scan one page with both engines, then take the annotated and (for the showcase) overlay screenshots. */
async function scan(page: Page, origin: string, r: PageResult): Promise<void> {
  await page.goto(origin + r.page, { waitUntil: 'load' })
  await page.evaluate(async () => {
    await document.fonts.ready
  })
  r.findings = [...(await ibm(page)), ...(await axe(page))]
  for (const f of r.findings) {
    waive(r.page, f)
  }
  const shown = r.findings.filter((f) => f.level !== 'recommendation')
  if (shown.length > 0) {
    await annotate(page, shown)
    r.shot = await shoot(page, fileName(r.page, r.view, 'findings'))
    await removeOverlay(page)
  }
  if (SHOWCASE.has(r.page)) {
    await showcase(page, r)
  }
}

async function run(
  browser: Browser,
  origin: string,
  pages: string[],
  view: (typeof VIEWS)[number],
): Promise<PageResult[]> {
  const context = await browser.newContext({
    viewport: { width: view.width, height: view.height },
    deviceScaleFactor: 1,
    reducedMotion: 'reduce',
    colorScheme: view.scheme,
  })
  await context.addInitScript((s) => {
    localStorage.setItem('vitepress-theme-appearance', s)
  }, view.scheme)
  await localOnly(context, origin)
  const page = await context.newPage()
  const results: PageResult[] = []
  for (const path of pages) {
    const r: PageResult = { page: path, view: view.name, findings: [], extra: [] }
    await scan(page, origin, r).catch((error: unknown) => {
      r.error = error instanceof Error ? error.message : String(error)
    })
    results.push(r)
  }
  await context.close()
  return results
}

const esc = (s: string): string =>
  s.replaceAll('&', '&amp;').replaceAll('<', '&lt;').replaceAll('>', '&gt;').replaceAll('"', '&quot;')

/** One section per page and view: the annotated screenshot and the numbered findings. */
function section(r: PageResult): string {
  const shown = r.findings.filter((f) => f.level !== 'recommendation')
  const rows = shown
    .map(
      (f, i) =>
        `<tr class="${f.level}"><td>${i + 1}</td><td>${f.engine}</td><td>${f.level}${f.waived ? ' (waived)' : ''}</td><td><code>${esc(f.rule)}</code></td><td>${esc(f.message)}${f.waived ? `<br><em>Waived: ${esc(f.waived)}</em>` : ''}</td><td><code>${esc(f.snippet)}</code></td></tr>`,
    )
    .join('')
  const recs = r.findings.length - shown.length
  const imgs = [r.shot, ...r.extra]
    .filter((x) => x !== undefined)
    .map(
      (x) =>
        `<a href="${esc(x)}"><img src="${esc(x)}" alt="${esc(`${r.page} ${r.view}: ${x.replace(/.*--/u, '').replace('.png', '')}`)}" loading="lazy"></a>`,
    )
    .join('')
  return `<section><h2>${esc(r.page)} <small>${r.view}</small></h2>${r.error ? `<p class="violation">Error: ${esc(r.error)}</p>` : ''}${imgs}${rows ? `<table><thead><tr><th>#</th><th>Engine</th><th>Level</th><th>Rule</th><th>Message</th><th>Element</th></tr></thead><tbody>${rows}</tbody></table>` : ''}${recs ? `<p>${recs} recommendations (IBM recommendations and axe best-practice), in a11y-visual.json.</p>` : ''}</section>`
}

function html(results: PageResult[], summary: Record<string, number>): string {
  const shown = results.filter((r) => r.shot !== undefined || r.extra.length > 0 || r.error !== undefined)
  return `<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Accessibility visual report</title>
<style>body{font:15px/1.5 system-ui,sans-serif;margin:2rem;color:#111;background:#fff}img{max-width:48%;border:1px solid #ccc;margin:.25rem;vertical-align:top}
table{border-collapse:collapse;width:100%;font-size:13px}td,th{border:1px solid #ccc;padding:4px;text-align:left;vertical-align:top}code{word-break:break-all}
.violation td:nth-child(3){color:#d0021b;font-weight:700}.review td:nth-child(3){color:#b45309}section{border-top:2px solid #ddd;margin-top:2rem}
.legend span{display:inline-block;padding:0 6px;color:#fff;margin-right:6px;border-radius:3px}</style></head><body>
<h1>Accessibility visual report</h1>
<p>IBM Equal Access (IBM_Accessibility ruleset) and axe-core on ${summary['pages']} pages in ${VIEWS.length} views. Each finding is outlined and numbered on the page; dashed outlines are waived.</p>
<p class="legend"><span style="background:${COLOURS.violation}">violation</span><span style="background:${COLOURS.review}">needs review</span><span style="background:#0f766e">tab stop</span><span style="background:#7c3aed">landmark</span><span style="background:#047857">heading</span></p>
<ul>${Object.entries(summary)
    .map(([k, v]) => `<li>${esc(k)}: ${v}</li>`)
    .join('')}</ul>
${shown.map((r) => section(r)).join('\n')}</body></html>`
}

mkdirSync(OUT, { recursive: true })
const { handWritten } = pageSets()
const pages = [
  ...handWritten,
  ...homePages(),
  `${BASE}this-page-does-not-exist`,
  `${HOME_BASE}this-page-does-not-exist.html`,
]
const { origin, server } = await serve()
const browser = await chromium.launch(launchOptions())
/** Every page in every view, the views side by side (one browser context each). */
async function scanAll(): Promise<PageResult[]> {
  try {
    const perView = await Promise.all(VIEWS.map((v) => run(browser, origin, pages, v)))
    return perView.flat()
  } finally {
    await browser.close()
    server.close()
  }
}
const results = await scanAll()
const all = results.flatMap((r) => r.findings.map((f) => ({ ...f, page: r.page, view: r.view })))
const failing = all.filter((f) => f.engine === 'ibm' && f.level === 'violation' && f.waived === undefined)
const errors = results.filter((r) => r.error !== undefined)
const stale = waivers.filter((w) => used.get(w) === 0)
const count = (engine: string, level: Level): number =>
  all.filter((f) => f.engine === engine && f.level === level).length
const summary = {
  pages: pages.length,
  runs: results.length,
  'IBM violations (failing)': failing.length,
  'axe violations (gated by test:a11y)': count('axe', 'violation'),
  'waived IBM violations': all.filter((f) => f.engine === 'ibm' && f.level === 'violation' && f.waived !== undefined)
    .length,
  'IBM potential/manual (needs review)': count('ibm', 'review'),
  'axe incomplete (needs review)': count('axe', 'review'),
  'IBM recommendations': count('ibm', 'recommendation'),
  'axe best-practice findings': count('axe', 'recommendation'),
  'annotated screenshots': results.filter((r) => r.shot).length,
  'showcase screenshots': results.reduce((n, r) => n + r.extra.length, 0),
  errors: errors.length,
  'stale waivers': stale.length,
}
writeFileSync(join(OUT, 'index.html'), html(results, summary))
const file = writeReport('a11y-visual.json', {
  summary,
  waivers: [...used].map(([waiver, matched]) => ({ waiver, matched })),
  failing,
  errors,
  results,
})
for (const f of failing.slice(0, 40)) {
  console.log(`FAIL ${f.engine} ${f.rule} ${f.page} ${f.view}: ${f.message} ${f.snippet.slice(0, 120)}`)
}
for (const r of errors) {
  console.log(`ERROR ${r.page} ${r.view}: ${r.error ?? ''}`)
}
for (const w of stale) {
  console.log(`STALE waiver (matches nothing; remove it): ${JSON.stringify(w)}`)
}
console.log(
  `a11y-visual: ${JSON.stringify(summary)}\nReport: ${relative(process.cwd(), join(OUT, 'index.html'))}, ${file}`,
)
process.exit(failing.length > 0 || errors.length > 0 || stale.length > 0 ? 1 : 0)
