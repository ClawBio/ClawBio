import { AxeBuilder } from '@axe-core/playwright'
import axe from 'axe-core'
import type { Page } from 'playwright-core'
import { VIEWS, everyPage, scanPages } from './a11y-pages.ts'
import type { View } from './a11y-pages.ts'
import { revealAll } from './a11y-answers.ts'
import { contrastWords, textContrast } from './contrast.ts'
import { writeReport } from './lib.ts'

const RULES = axe
  .getRules()
  .filter((r) => !r.tags.includes('deprecated'))
  .map((r) => r.ruleId)
const CONTRAST = new Set(['color-contrast', 'color-contrast-enhanced'])
const HIDDEN = 'hidden-content'

interface Finding {
  page: string
  view: string
  rule: string
  message: string
  target: string
}
const findings: Finding[] = []
type AxeNode = Awaited<ReturnType<AxeBuilder['analyze']>>['violations'][number]['nodes'][number]
const targetOf = (n: AxeNode): string => n.target.join(' ')
const why = (n: AxeNode): string => n.failureSummary?.split('\n').slice(1, 3).join(' ').trim() ?? ''

interface PartOnPage {
  frame: string
  name: string
  selector: string
}
interface HiddenPart {
  page: string
  selector: string
}
const hiddenParts = new Map<string, HiddenPart>()
const shownParts = new Set<string>()

function readParts(hiddenSelectors: string[]): { shown: PartOnPage[]; hidden: PartOnPage[] } {
  const FRAMES = ['.backdrop', '.nav-screen', '.top-bar', '.page-menus', '.sidebar', '.search-dialog', '.site-footer']
  const CAN_BE_REACHED = ':is(a, button, input):not([tabindex="-1"]), [tabindex="0"]'
  const HAS_MEANING_WITHOUT_TEXT = 'img, svg, video, a, button, input'

  const placeInPage = (el: Element): string => {
    const steps: string[] = []
    for (let e: Element | null = el; e && e !== document.body; e = e.parentElement) {
      const { localName, parentElement } = e
      const sameKind = [...(parentElement?.children ?? [])].filter((sibling) => sibling.localName === localName)
      steps.unshift(`${localName}:${String(sameKind.indexOf(e))}`)
    }
    return steps.join('>')
  }
  const describe = (el: Element, selector = ''): PartOnPage => {
    const frame = FRAMES.find((one) => el.closest(one)) ?? ''
    const name = frame === '' ? placeInPage(el) : `${el.localName}.${el.classList[0] ?? ''}`
    return { frame, name, selector }
  }
  const isDecoration = (el: Element): boolean =>
    el.closest('[aria-hidden="true"]') !== null && el.querySelector(CAN_BE_REACHED) === null
  const isEmpty = (el: Element): boolean =>
    el.textContent.trim() === '' && el.querySelector(HAS_MEANING_WITHOUT_TEXT) === null

  return {
    shown: [...document.querySelectorAll('body *')].filter((el) => el.checkVisibility()).map((el) => describe(el)),
    hidden: hiddenSelectors.flatMap((selector) => {
      const el = document.querySelector(selector)
      return el && !isDecoration(el) && !isEmpty(el) ? [describe(el, selector)] : []
    }),
  }
}

async function recordParts(page: Page, path: string, hiddenSelectors: string[]): Promise<void> {
  const { shown, hidden } = await page.evaluate(readParts, hiddenSelectors)
  const keyOf = ({ frame, name }: PartOnPage): string => `${frame === '' ? path.replace(/\?.*$/u, '') : frame} ${name}`
  for (const part of shown) {
    shownParts.add(keyOf(part))
  }
  for (const part of hidden) {
    hiddenParts.set(keyOf(part), { page: path, selector: part.selector })
  }
}

async function scan(page: Page, path: string, view: View): Promise<void> {
  await revealAll(page)
  const report = await new AxeBuilder({ page }).options({ runOnly: { type: 'rule', values: RULES } }).analyze()
  const add = (rule: string, target: string, message: string): void => {
    findings.push({ page: path, view: view.name, rule, target, message })
  }
  const addAll = (rules: typeof report.violations, say: (n: AxeNode) => string): void => {
    for (const { id, node } of rules.flatMap((v) => v.nodes.map((n) => ({ id: v.id, node: n })))) {
      add(id, targetOf(node), say(node))
    }
  }
  const contrastAsked = report.incomplete.some((v) => CONTRAST.has(v.id))
  const unseen = report.incomplete.filter((v) => v.id === HIDDEN)
  addAll(report.violations, why)
  addAll(
    report.incomplete.filter((v) => !CONTRAST.has(v.id) && v.id !== HIDDEN),
    (n) => `not checked: ${why(n)}`,
  )
  await recordParts(
    page,
    path,
    unseen.flatMap((v) => v.nodes.map((n) => targetOf(n))),
  )
  for (const f of contrastAsked ? await textContrast(page) : []) {
    add('contrast on screen', f.selector, contrastWords(f))
  }
  if (await page.evaluate(() => document.documentElement.scrollWidth > innerWidth)) {
    add('sideways scroll', 'html', 'the page is wider than the window')
  }
}

const pages = everyPage()
await scanPages(pages, scan, (page, view, message) => {
  findings.push({ page, view: view.name, rule: 'error', target: '', message })
})
const neverShown = [...hiddenParts].filter(([key]) => !shownParts.has(key))
for (const [, part] of neverShown) {
  findings.push({
    page: part.page,
    view: 'every view',
    rule: HIDDEN,
    target: part.selector,
    message: 'never shown, so never scanned: show it in revealAll (a11y-answers.ts)',
  })
}
const file = writeReport('a11y.json', { rules: RULES, pages: pages.length, views: VIEWS.length, findings })
const byRule = Map.groupBy(findings, (f) => f.rule)
for (const [rule, list] of byRule) {
  console.log(`FAIL ${rule} (${String(list.length)})`)
  for (const f of list.slice(0, 10)) {
    console.log(`  ${f.page} ${f.view} ${f.target}: ${f.message}`)
  }
}
console.log(
  `a11y: ${String(RULES.length)} axe rules on ${String(pages.length)} pages x ${String(VIEWS.length)} views, ${String(findings.length)} findings. Report: ${file}`,
)
process.exit(findings.length > 0 ? 1 : 0)
