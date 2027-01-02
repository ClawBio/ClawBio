import { expect } from '@playwright/test'
import { DOCS, ROOT, settle, tab, test } from './helpers.ts'

const WALK = [
  DOCS,
  `${DOCS}reference/mcp`,
  `${DOCS}community/contributors`,
  ROOT,
  `${ROOT}benchmarks/`,
  `${ROOT}events/`,
  `${DOCS}community/related-projects`,
  `${ROOT}definitions/`,
]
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

      expect(seen.length, 'tab stops on the page').toBeGreaterThan(0)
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
    await page.goto(`${DOCS}reference/mcp`)
    await settle(page)
    await page.keyboard.press('Tab')
    const skip = page.locator(':focus')

    await expect(skip).toHaveText('Skip to content')
    await expect(skip).toBeInViewport()

    await page.keyboard.press('Enter')

    await expect(page.locator('#page-content')).toBeFocused()

    await page.keyboard.press('Tab')

    await expect(page.locator('#page-content :focus')).toHaveCount(1)
    await expect(page.locator('.top-bar :focus, .sidebar :focus')).toHaveCount(0)
  })

  for (const path of [ROOT, `${ROOT}benchmarks/`, `${ROOT}definitions/`, `${ROOT}releases/v0.7.0/`]) {
    test(`${path} has a skip link that moves past the navigation`, async ({ page }) => {
      await page.goto(path)
      await settle(page)
      await page.keyboard.press('Tab')
      const skip = page.locator(':focus')

      await expect(skip).toHaveAttribute('href', '#page-content')
      await expect(skip).toBeInViewport()
      await expect(skip).toHaveText(/^Skip to /u)

      await page.keyboard.press('Enter')
      await page.keyboard.press('Tab')

      await expect(page.locator('.top-bar :focus, .sidebar :focus, .page-menus :focus')).toHaveCount(0)
      await expect(page.locator(':focus')).toHaveCount(1)
    })
  }
})

test('the arrow keys go through the skill map, and Tab leads to the card of the chosen skill', async ({ page }) => {
  await page.goto(`${DOCS}skills/`)
  const map = page.getByRole('listbox', { name: /Graph of every skill/u })
  await map.scrollIntoViewIfNeeded()
  await expect(async () => {
    await map.focus()
    await page.keyboard.press('ArrowRight')

    await expect(map.getByRole('option', { selected: true })).toHaveCount(1, { timeout: 500 })
  }).toPass()
  const chosen = await map.getAttribute('aria-activedescendant')
  await page.keyboard.press('Control+Home')
  await page.keyboard.press('Control+ArrowRight')

  await expect(map).toHaveAttribute('aria-activedescendant', chosen ?? '')

  await page.keyboard.press('Tab')

  await expect(page.locator('.stage .card .close')).toBeFocused()

  await page.keyboard.press('Enter')

  await expect(map).toBeFocused()
  await expect(map.getByRole('option', { selected: true })).toHaveCount(0)
})

test('on a narrow screen the skill map stays in view while the arrow keys go through it', async ({ page }) => {
  await page.setViewportSize({ width: 320, height: 640 })
  await page.goto(`${DOCS}skills/`)
  const map = page.getByRole('listbox', { name: /Graph of every skill/u })
  await expect(async () => {
    await map.focus()
    await page.keyboard.press('Home')

    await expect(map.getByRole('option', { selected: true })).toHaveCount(1, { timeout: 500 })
  }).toPass()
  await map.evaluate((el) => {
    el.scrollIntoView({ block: 'center' })
  })
  for (let presses = 0; presses < 40; presses += 1) {
    await page.keyboard.press('ArrowDown')

    await expect(map).toBeInViewport({ ratio: 0.9 })
  }
})
