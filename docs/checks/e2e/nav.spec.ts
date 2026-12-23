// The one top bar sits in the same place on every kind of page: the logo, each top-bar entry, the
// search button, the appearance switch, the GitHub link and the phone menu button have the same box
// on the landing page, the docs home, a docs page, a skill page, the benchmarks, marketplace and
// slide-deck root pages and the 404, at desktop and phone width. A page's own styles leaking into
// the bar (the docs home once shifted it 32px left) fail here, where a 1% screenshot diff did not.
import { expect, test } from '@playwright/test'
import type { Page } from '@playwright/test'
import { DOCS, ROOT, settle } from './helpers.ts'

const PAGES = [
  ROOT,
  DOCS,
  `${DOCS}usage`,
  `${DOCS}skills/pharmgx-reporter`,
  `${ROOT}benchmarks/`,
  `${ROOT}events/`,
  `${ROOT}marketplace/`,
  `${ROOT}workshop-slides/`,
  `${ROOT}no-such-page`,
]

/** The top bar's parts, by what they are. */
const PARTS = {
  logo: '.VPNavBarTitle a',
  search: '.VPNavBarSearch button',
  menu: '.VPNavBarMenu > *',
  appearance: '.VPNavBarAppearance button',
  social: '.VPNavBarSocialLinks a',
  hamburger: '.VPNavBarHamburger',
}

/** Each visible part's box (rounded to a pixel), with its text, in document order. */
async function bar(page: Page): Promise<string[]> {
  const boxes: string[] = []
  for (const [name, selector] of Object.entries(PARTS)) {
    const found = await page.locator(selector).evaluateAll((els) =>
      els
        .filter((el) => el.getClientRects().length > 0)
        .map((el) => {
          const r = el.getBoundingClientRect()
          return `${Math.round(r.x)},${Math.round(r.y)} ${Math.round(r.width)}x${Math.round(r.height)} ${el.textContent.trim()}`
        }),
    )
    boxes.push(...found.map((box) => `${name} ${box}`))
  }
  return boxes
}

for (const width of [1280, 390]) {
  test(`the top bar is the same on every kind of page at ${width} px`, async ({ page }) => {
    await page.setViewportSize({ width, height: 800 })
    const bars: Record<string, string[]> = {}
    for (const path of PAGES) {
      await page.goto(path)
      await settle(page)
      bars[path] = await bar(page)
    }
    const landing = bars[ROOT] ?? []

    expect(landing.length).toBeGreaterThan(2)
    expect(bars).toStrictEqual(Object.fromEntries(PAGES.map((path) => [path, landing])))
  })
}
