import { test as base, expect } from '@playwright/test'
import type { Page } from '@playwright/test'
import { BASE } from '../lib.ts'

export { BASE as ROOT } from '../lib.ts'
export const DOCS = `${BASE}docs/`

export const test = base.extend({
  page: async ({ page }, use) => {
    const scriptErrors: string[] = []
    page.on('pageerror', (error) => scriptErrors.push(error.message))
    await use(page)

    expect(scriptErrors, 'errors in the scripts of the page').toStrictEqual([])
  },
})

export interface FocusStop {
  label: string
  indicator: boolean
  unobscured: boolean
  rendered: boolean
  body: boolean
}

export async function tab(page: Page, key: 'Tab' | 'Shift+Tab' = 'Tab'): Promise<FocusStop> {
  await page.keyboard.press(key)
  const stop = await page.evaluate(async () => {
    await new Promise<void>((resolve) => {
      let last = Number.NaN
      let still = 0
      const frame = (): void => {
        still = scrollY === last ? still + 1 : 0
        last = scrollY
        if (still >= 3) {
          resolve()
        } else {
          requestAnimationFrame(frame)
        }
      }
      requestAnimationFrame(frame)
    })
    const focusIsOnABrowserControlIn = (el: Element): boolean => el.matches('video[controls]:not(:focus)')
    const hasRing = (el: Element): boolean => {
      const s = getComputedStyle(el)
      return [
        focusIsOnABrowserControlIn(el),
        s.outlineStyle !== 'none' && s.outlineWidth !== '0px',
        s.boxShadow !== 'none' && s.boxShadow !== '',
        s.textDecorationLine.includes('underline'),
      ].includes(true)
    }
    const labelOfRadio = (el: Element): Element | null =>
      el.matches('input[type="radio"][id]') ? document.querySelector(`label[for="${CSS.escape(el.id)}"]`) : null
    const isSame = (el: Element, top: Element | null): boolean => top !== null && (el.contains(top) || top.contains(el))
    const nameOf = (el: Element): string => {
      const text = (el.getAttribute('aria-label') ?? el.textContent).trim().replaceAll(/\s+/gu, ' ').slice(0, 40)
      const name = el.id ? `#${el.id}` : `.${[...el.classList].slice(0, 2).join('.')}`
      return `${el.tagName.toLowerCase()}${name} "${text}"`
    }
    const active = document.activeElement
    if (!active || active === document.body) {
      return { label: 'body', indicator: false, unobscured: false, rendered: false, body: true }
    }
    const el = labelOfRadio(active) ?? active
    const r = el.getBoundingClientRect()
    const points = [
      [r.left + r.width / 2, r.top + r.height / 2],
      [r.left + 1, r.top + 1],
      [r.right - 1, r.bottom - 1],
    ]
    return {
      label: nameOf(el),
      indicator: hasRing(el),
      unobscured: points.some(([x = 0, y = 0]) => isSame(el, document.elementFromPoint(x, y))),
      rendered: r.width > 0 && r.height > 0,
      body: false,
    }
  })
  return stop
}

export async function overflows(page: Page): Promise<boolean> {
  const wide = await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth + 1)
  return wide
}

export async function settle(page: Page): Promise<void> {
  await page.evaluate(async () => {
    await document.fonts.ready
  })
  await page.waitForFunction(() => document.querySelector('astro-island[ssr][client="load"]') === null)
}
