// Keyboard: tab order with a visible, unobscured focus indicator on every stop; no keyboard traps;
// skip links that move past the navigation. Desktop width; the phone menus are in apg.spec.ts.
import { expect, test } from '@playwright/test'
import { DOCS, ROOT, settle, tab } from './helpers.ts'

/** Pages walked from top to bottom with Tab: the docs' busiest layouts and every root page with navigation. */
const WALK = [
  DOCS,
  `${DOCS}reference/kitchen-sink`,
  `${DOCS}community/contributors`,
  `${DOCS}benchmarks/`,
  ROOT,
  `${ROOT}benchmarks/`,
  `${ROOT}events/`,
  `${DOCS}community/related-projects`,
  `${ROOT}definitions/`,
]
/** Upper bound on tab stops per page; the walk stops when focus leaves the page. */
const MAX_STOPS = 400

test.describe('tab order and visible focus', () => {
  for (const path of WALK) {
    test(`every tab stop on ${path} is rendered, visible and unobscured; focus is never trapped`, async ({ page }) => {
      await page.goto(path)
      await settle(page)
      const seen: string[] = []
      const problems: string[] = []
      for (let i = 0; i < MAX_STOPS; i += 1) {
        const stop = await tab(page)
        if (stop.body) {
          break
        }
        seen.push(stop.label)
        // A trap: the last four stops already came, in the same order, earlier in the walk.
        const run = seen.slice(-4).join('|')
        if (seen.length > 8 && seen.slice(0, -4).join('|').includes(run)) {
          problems.push(`trap: focus cycles back to ${seen.slice(-4).join(' -> ')}`)
          break
        }
        if (!stop.rendered) {
          problems.push(`not rendered: ${stop.label}`)
        } else if (!stop.indicator) {
          problems.push(`no focus indicator: ${stop.label}`)
        } else if (!stop.unobscured) {
          problems.push(`obscured: ${stop.label}`)
        }
      }

      expect(seen.length, 'tab stops before focus leaves the page').toBeLessThan(MAX_STOPS)
      expect(problems).toStrictEqual([])
    })
  }

  test('Shift+Tab walks back through the same stops', async ({ page }) => {
    await page.goto(DOCS)
    await settle(page)
    const forward = [await tab(page), await tab(page), await tab(page), await tab(page)].map((s) => s.label)
    const back = [await tab(page, 'Shift+Tab'), await tab(page, 'Shift+Tab'), await tab(page, 'Shift+Tab')].map(
      (s) => s.label,
    )

    expect(back).toStrictEqual(forward.slice(0, 3).toReversed())
  })
})

test.describe('skip links', () => {
  test('the docs skip link is first, visible on focus, and moves focus to the content', async ({ page }) => {
    await page.goto(`${DOCS}reference/kitchen-sink`)
    await settle(page)
    await page.keyboard.press('Tab')
    const skip = page.locator(':focus')

    await expect(skip).toHaveText('Skip to content')
    await expect(skip).toBeInViewport()

    await page.keyboard.press('Enter')

    // VitePress moves the focus after the click has been handled.
    await expect(page.locator('#VPContent')).toBeFocused()

    await page.keyboard.press('Tab')

    await expect(page.locator('#VPContent :focus')).toHaveCount(1)
    await expect(page.locator('.VPNav :focus, .VPSidebar :focus')).toHaveCount(0)
  })

  // The root pages are in the site's one layout: VitePress' skip link, past the shared top bar and
  // the sidebar.
  const rootPages: [string, string][] = [
    [ROOT, '#VPContent'],
    [`${ROOT}benchmarks/`, '#VPContent'],
    [`${ROOT}definitions/`, '#VPContent'],
    [`${ROOT}releases/v0.7.0/`, '#VPContent'],
  ]
  for (const [path, target] of rootPages) {
    test(`${path} has a skip link to ${target} that moves past the navigation`, async ({ page }) => {
      await page.goto(path)
      await settle(page)
      await page.keyboard.press('Tab')
      const skip = page.locator(':focus')

      await expect(skip).toHaveAttribute('href', target)
      await expect(skip).toBeInViewport()
      await expect(skip).toHaveText(/^Skip to /u)

      await page.keyboard.press('Enter')
      await page.keyboard.press('Tab')

      // Past the top bar and the sidebar; the page's own "On this page" outline may come first.
      await expect(page.locator('.VPNav :focus, .VPSidebar :focus, .VPLocalNav :focus')).toHaveCount(0)
      await expect(page.locator(':focus')).toHaveCount(1)
    })
  }
})
