import { expect } from '@playwright/test'
import type { Page } from '@playwright/test'
import { DOCS, ROOT, settle, tab, test } from './helpers.ts'

const KEPT = ['html', '.top-bar', '.search-dialog']
const SIDEBAR = '.sidebar'

async function openAndMark(page: Page, path: string): Promise<{ errors: string[]; loads: string[] }> {
  const errors: string[] = []
  const loads: string[] = []
  await page.goto(path)
  await settle(page)
  page.on('pageerror', ({ message }) => errors.push(message))
  page.on('console', (message) => {
    if (message.type() === 'error') {
      errors.push(message.text())
    }
  })
  page.on('request', (request) => {
    if (request.isNavigationRequest()) {
      loads.push(request.url())
    }
  })
  await page.evaluate(
    (parts) => {
      for (const el of document.querySelectorAll(parts)) {
        Object.assign(el, { kept: true })
      }
    },
    [...KEPT, SIDEBAR].join(', '),
  )
  return { errors, loads }
}
const isKept = async (page: Page, part: string): Promise<boolean> => {
  const kept = await page.locator(part).evaluate((el) => 'kept' in el)
  return kept
}
async function follow(page: Page, link: string, to: string): Promise<void> {
  await page.locator(link).first().click()
  await page.waitForURL(`**${to}`)
  await settle(page)
}
const inSidebar = async (page: Page, to: string): Promise<void> => {
  await follow(page, `${SIDEBAR} a[href="${to}"]`, to)
}
const inHeader = async (page: Page, to: string): Promise<void> => {
  await follow(page, `.bar-menu a[href="${to}"]`, to)
}

test.describe('a click on a link', () => {
  test('changes the content alone, click after click', async ({ page }) => {
    const { errors, loads } = await openAndMark(page, `${DOCS}usage`)
    for (const [to, heading] of [
      [`${DOCS}architecture`, 'ClawBio Architecture'],
      [DOCS, 'Start here'],
      [`${DOCS}usage`, 'Using ClawBio'],
      [`${DOCS}architecture`, 'ClawBio Architecture'],
    ] as const) {
      await inSidebar(page, to)

      await expect(page.locator('h1')).toContainText(heading)
      await expect(page.locator(`${SIDEBAR} [aria-current=page]`)).toHaveAttribute('href', to)
      await expect(page.locator('.bar-menu .active')).toHaveText('Docs')
    }
    for (const part of [...KEPT, SIDEBAR]) {
      expect(await isKept(page, part), part).toBe(true)
    }

    expect(loads).toStrictEqual([])
    expect(errors).toStrictEqual([])
  })

  test('goes from section to section and to the home page without a load', async ({ page }) => {
    const { errors, loads } = await openAndMark(page, ROOT)
    for (const [to, name] of [
      [`${DOCS}skills/`, 'Skills'],
      [`${ROOT}events/`, 'Events'],
      [`${DOCS}community/`, 'Community'],
      [DOCS, 'Docs'],
    ] as const) {
      await inHeader(page, to)

      await expect(page.locator('.bar-menu .active')).toHaveText(name)
    }
    await follow(page, '.site-title', ROOT)

    await expect(page.locator('.bar-menu .active')).toHaveCount(0)
    await expect(page.locator(SIDEBAR)).toHaveCount(0)
    await expect(page.locator('.hero .typed')).not.toBeEmpty()
    expect(await Promise.all(KEPT.map(async (part) => isKept(page, part)))).toStrictEqual([true, true, true])
    expect(loads).toStrictEqual([])
    expect(errors).toStrictEqual([])
  })

  test('says the name of the new page, and leaves the focus where the reader is', async ({ page }) => {
    await openAndMark(page, `${DOCS}usage`)
    const link = page.locator(`${SIDEBAR} a[href="${DOCS}architecture"]`)
    await link.focus()
    await page.keyboard.press('Enter')
    await page.waitForURL(`**${DOCS}architecture`)

    await expect(page.locator('.astro-route-announcer')).toContainText('ClawBio Architecture | ClawBio')
    await expect(link).toBeFocused()
  })

  test('starts at the top of the new page when the link is gone', async ({ page }) => {
    await openAndMark(page, `${DOCS}architecture`)
    await page.locator('.page-end .pager a').last().focus()
    await page.keyboard.press('Enter')

    await expect(page.locator('h1')).not.toContainText('ClawBio Architecture')

    const { label } = await tab(page)

    expect(label).toContain('Skip to content')
  })

  test('keeps the theme that the reader chose', async ({ page }) => {
    await openAndMark(page, `${DOCS}usage`)
    const isDark = async (): Promise<boolean> => page.evaluate(() => document.documentElement.matches('.dark'))
    const before = await isDark()
    await page.locator('.bar-appearance button').click()
    for (const to of [`${DOCS}architecture`, `${DOCS}usage`]) {
      await inSidebar(page, to)

      expect(await isDark()).toBe(!before)
      await expect(page.locator('.bar-appearance button')).toHaveAttribute('aria-checked', String(!before))
      await expect(page.locator('.screen-appearance button')).toHaveAttribute('aria-checked', String(!before))
    }
    await page.locator('.bar-appearance button').click()

    expect(await isDark()).toBe(before)
  })
})

test.describe('back and forward', () => {
  test('bring the page, its marks and its place on the screen back', async ({ page }) => {
    const { errors, loads } = await openAndMark(page, `${DOCS}usage`)
    await page.evaluate(() => {
      scrollTo({ top: 900, behavior: 'instant' })
    })
    await inSidebar(page, `${DOCS}architecture`)

    expect(await page.evaluate(() => scrollY)).toBe(0)

    await inSidebar(page, DOCS)
    await page.goBack()

    await expect(page.locator('h1')).toContainText('ClawBio Architecture')

    await page.goBack()

    await expect(page.locator('h1')).toContainText('Using ClawBio')
    await expect(page.locator(`${SIDEBAR} [aria-current=page]`)).toHaveAttribute('href', `${DOCS}usage`)
    await expect.poll(async () => page.evaluate(() => scrollY)).toBe(900)

    await page.goForward()

    await expect(page.locator('h1')).toContainText('ClawBio Architecture')
    await expect(page.locator(`${SIDEBAR} [aria-current=page]`)).toHaveAttribute('href', `${DOCS}architecture`)
    expect(loads).toStrictEqual([])
    expect(errors).toStrictEqual([])
  })

  test('go through the headings of a page', async ({ page }) => {
    await openAndMark(page, `${DOCS}usage`)
    const link = page.locator('.page-outline li a').nth(2)
    await link.click()

    await expect(link).toHaveClass(/active/u)

    await inSidebar(page, `${DOCS}architecture`)
    const other = page.locator('.page-outline li a').nth(1)
    await other.click()

    await expect(other).toHaveClass(/active/u)

    await page.goBack()
    await page.goBack()

    await expect(page).toHaveURL(/usage#/u)
    await expect(page.locator('.page-outline li a').nth(2)).toHaveClass(/active/u)
  })

  test('close a menu that is open, and leave the next page whole', async ({ page }) => {
    await page.setViewportSize({ width: 390, height: 800 })
    await openAndMark(page, `${DOCS}usage`)
    const menu = page.locator('.page-menus .menu')
    for (const to of [`${DOCS}architecture`, DOCS]) {
      await menu.click()
      await follow(page, `${SIDEBAR} a[href="${to}"]`, to)

      await expect(page.locator('.sidebar.open, dialog[open]')).toHaveCount(0)
    }
    await menu.click()
    await page.goBack()

    await expect(page.locator('h1')).toContainText('ClawBio Architecture')
    await expect(page.locator('.sidebar.open, dialog[open]')).toHaveCount(0)

    await menu.click()

    await expect(page.locator(`${SIDEBAR} [aria-current=page]`)).toHaveAttribute('href', `${DOCS}architecture`)
  })
})

test.describe('after some clicks', () => {
  test('the search still finds pages, and opens them', async ({ page }) => {
    const { loads } = await openAndMark(page, `${DOCS}usage`)
    await inSidebar(page, `${DOCS}architecture`)
    for (const [text, to] of [
      ['pharmgx reporter', 'skills/pharmgx-reporter'],
      ['reference genome', 'reference-genome'],
    ] as const) {
      await page.keyboard.press('Control+k')
      await page.locator('#localsearch-input').fill(text)
      await page.locator(`.search-dialog a.hit[href*="${to}"]`).first().click()
      await page.waitForURL(`**/${to}*`)

      await expect(page.locator('.search-dialog')).toBeHidden()
      await expect(page.locator('main h1')).toBeVisible()
    }
    await page.keyboard.press('Control+k')

    await expect(page.locator('.search-dialog')).toBeVisible()

    await page.goBack()

    await expect(page.locator('.search-dialog')).toBeHidden()
    expect(loads).toStrictEqual([])
  })

  test('the search puts the right page first, and finds nothing for a word that is not there', async ({ page }) => {
    await page.goto(`${DOCS}usage`)
    await page.keyboard.press('Control+k')
    const input = page.locator('#localsearch-input')
    for (const [text, to] of [
      ['pharmgx-reporter', 'skills/pharmgx-reporter'],
      ['gwas-lookup', 'skills/gwas-lookup'],
      ['cli', 'reference/cli'],
    ] as const) {
      await input.fill(text)

      await expect(page.locator('.search-dialog a.hit').first()).toHaveAttribute('href', new RegExp(`/${to}#`, 'u'))
    }
    await input.fill('pizza')

    await expect(page.locator('.search-dialog output')).toHaveText('No results for “pizza”')
    await expect(page.locator('.search-dialog a.hit')).toHaveCount(0)
  })

  test('the search finds a word that is typed with an accent', async ({ page }) => {
    await page.goto(`${DOCS}usage`)
    await page.keyboard.press('Control+k')
    await page.locator('#localsearch-input').fill('naïve')

    await expect(page.locator('.search-dialog output')).toHaveText(/pages? found/u)
  })

  test('the skill filter finds words in any order, with or without a hyphen', async ({ page }) => {
    await page.goto(`${DOCS}skills/`)
    const list = page.locator(`main a[href$="/skills/fine-mapping"]`)
    for (const text of ['fine mapping', 'mapping fine', 'fine-mapping']) {
      await page.locator('#skill-q').fill(text)

      await expect(list.first()).toBeVisible()
      await expect(page.getByText(/^1 of \d+ skills$/u)).toBeVisible()
    }
  })

  test('the slides move one at a time', async ({ page }) => {
    const deck = `${ROOT}workshop-slides/`
    await openAndMark(page, deck)
    await page.keyboard.press('ArrowRight')
    await inHeader(page, DOCS)
    await page.goBack()

    await expect(page.locator('.cb-deck .counter')).toHaveText(/^1 \//u)

    await settle(page)
    await page.keyboard.press('ArrowRight')

    await expect(page.locator('.cb-deck .counter')).toHaveText(/^2 \//u)
  })
})
