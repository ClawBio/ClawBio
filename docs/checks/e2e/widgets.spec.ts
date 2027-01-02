import { expect } from '@playwright/test'
import type { Page } from '@playwright/test'
import { DOCS, ROOT, settle, test } from './helpers.ts'

const PAGE = `${DOCS}usage`
const PHONE = { width: 390, height: 844 }

for (const path of [PAGE, ROOT]) {
  test.describe(`disclosure: the phone menu of ${path}`, () => {
    test.use({ viewport: PHONE })

    test('opens from its button; Escape closes it and the focus returns to the button', async ({ page }) => {
      await page.goto(path)
      await settle(page)
      const button = page.locator('.menu-button')
      const menu = page.locator('#nav-screen')

      await expect(button).toHaveAccessibleName('Menu')
      await expect(button).toHaveAttribute('aria-controls', 'nav-screen')
      await expect(button).toHaveAttribute('aria-expanded', 'false')

      await button.focus()
      await page.keyboard.press('Enter')

      await expect(button).toHaveAttribute('aria-expanded', 'true')
      await expect(menu).toMatchAriaSnapshot(`
        - navigation "Main Navigation":
          - list:
            - listitem:
              - link "Docs"
            - listitem:
              - link "Skills"
            - listitem:
              - link "Events"
            - listitem:
              - link "Community"
        - paragraph: Dark mode
        - switch "Dark mode"
        - link /GitHub/
      `)

      await page.keyboard.press('Escape')

      await expect(button).toHaveAttribute('aria-expanded', 'false')
      await expect(menu).toBeHidden()
      await expect(button).toBeFocused()
    })
  })
}

test.describe('disclosure: the pages of a section, on a phone', () => {
  test.use({ viewport: PHONE })

  test('opens the sidebar over the page, out of reach; Escape closes it and returns the focus', async ({ page }) => {
    await page.goto(PAGE)
    await settle(page)
    const button = page.locator('.page-menus').getByRole('button', { name: 'Menu' })
    const sidebar = page.locator('.sidebar')

    await expect(sidebar).toBeHidden()

    await button.focus()
    await page.keyboard.press('Enter')

    await expect(sidebar).toBeInViewport()
    await expect(sidebar.getByRole('link', { name: 'Using ClawBio' })).toHaveAttribute('aria-current', 'page')
    await expect(page.locator('.page-content')).toHaveJSProperty('inert', true)

    await page.keyboard.press('Escape')

    await expect(sidebar).toBeHidden()
    await expect(page.locator('.page-content')).toHaveJSProperty('inert', false)
    await expect(button).toBeFocused()
  })
})

test.describe('disclosure: "On this page", on a phone', () => {
  test.use({ viewport: PHONE })

  test('opens with the keyboard; Escape and a link in it close it', async ({ page }) => {
    await page.goto(PAGE)
    await settle(page)
    const outline = page.locator('.outline-dropdown')
    const button = outline.getByRole('button', { name: 'On this page' })
    const link = outline.getByRole('link', { name: 'Slash Commands' })
    await button.focus()
    await page.keyboard.press('Enter')

    await expect(button).toHaveAttribute('aria-expanded', 'true')
    await expect(link).toBeVisible()

    await page.keyboard.press('Escape')

    await expect(link).toBeHidden()
    await expect(button).toBeFocused()

    await button.click()
    await link.click()

    await expect(link).toBeHidden()
    await expect(page.getByRole('heading', { name: 'Slash Commands' })).toBeInViewport()
  })
})

const enlargeTextUntilTheBarIsFull = async (page: Page): Promise<void> => {
  await page.addStyleTag({ content: '.nav-bar * { font-size: 24px !important }' })
}

test.describe('disclosure: docs "More options" flyout (flyout)', () => {
  test.use({ viewport: { width: 800, height: 800 } })

  test('button reports aria-expanded and controls its menu; Escape closes it', async ({ page }) => {
    await page.goto(PAGE)
    await enlargeTextUntilTheBarIsFull(page)
    await settle(page)
    const button = page.getByRole('button', { name: 'More options' })

    await expect(button).toHaveAttribute('aria-expanded', 'false')

    const menu = page.locator(`#${(await button.getAttribute('aria-controls')) ?? 'missing'}`)
    await button.focus()
    await page.keyboard.press('Enter')

    await expect(button).toHaveAttribute('aria-expanded', 'true')
    await expect(menu).toBeVisible()

    await page.keyboard.press('Escape')

    await expect(button).toHaveAttribute('aria-expanded', 'false')
  })
})

test.describe('switch: dark mode', () => {
  test('role switch; Space toggles aria-checked and the dark class', async ({ page }) => {
    await page.goto(PAGE)
    await settle(page)
    const toggle = page.locator('.bar-appearance button')
    const isDark = async (): Promise<boolean> => {
      const dark = await page.evaluate(() => document.documentElement.classList.contains('dark'))
      return dark
    }

    await expect(toggle).toHaveRole('switch')
    await expect(toggle).toHaveAccessibleName('Dark mode')

    const chosen = await isDark()

    await expect(toggle).toHaveAttribute('aria-checked', String(chosen))

    await toggle.focus()
    await page.keyboard.press('Space')

    await expect(toggle).toHaveAttribute('aria-checked', String(!chosen))
    expect(await isDark()).toBe(!chosen)

    await page.reload()

    expect(await isDark(), 'after a reload').toBe(!chosen)
  })
})

test.describe('dialog: search', () => {
  test('opens from its button as a modal dialog; focus moves in, stays in, and returns to the button', async ({
    page,
  }) => {
    await page.goto(PAGE)
    await settle(page)
    const trigger = page.locator('.search-button')

    await expect(trigger).toHaveAttribute('aria-keyshortcuts', /control\+k/u)

    await trigger.focus()
    await page.keyboard.press('Enter')
    const dialog = page.getByRole('dialog', { name: 'Search' })

    await expect(dialog).toBeVisible()
    await expect(page.locator('#localsearch-input')).toBeFocused()
    await expect(page.locator('dialog:modal')).toHaveCount(1)

    for (let i = 0; i < 10; i += 1) {
      await page.keyboard.press('Tab')

      await expect(page.locator(':focus:not(body, dialog *)')).toHaveCount(0)
    }
    await page.keyboard.press('Escape')

    await expect(dialog).toBeHidden()
    await expect(trigger).toBeFocused()
  })

  test('keeps every letter typed straight after Ctrl+K, also while its code still loads', async ({ page }) => {
    await page.route(/\/assets\/search\.[^/]*\.js/u, async (route) => {
      await page.waitForTimeout(500)
      await route.continue()
    })
    await page.goto(PAGE)
    await settle(page)
    await page.keyboard.press('Control+k')
    await page.keyboard.type('genome')

    await expect(page.locator('#localsearch-input')).toHaveValue('genome')
    await expect(page.locator('.search-dialog output')).toHaveText(/pages found/u)
  })

  test('APG combobox: the arrow keys move the active option of a listbox', async ({ page }) => {
    await page.goto(PAGE)
    await settle(page)
    await page.keyboard.press('Control+k')
    const input = page.locator('#localsearch-input')

    await expect(input).toBeFocused()

    await page.keyboard.type('vcf')
    const options = page.getByRole('listbox', { name: 'Search results' }).getByRole('option')

    await expect(input).toHaveRole('combobox')
    await expect(input).toHaveAttribute('aria-expanded', 'true')
    await expect(options.first()).toHaveAttribute('aria-selected', 'true')

    await page.keyboard.press('ArrowDown')

    await expect(options.nth(1)).toHaveAttribute('aria-selected', 'true')
    await expect(options.first()).not.toHaveAttribute('aria-selected', 'true')
    await expect(input).toHaveAttribute('aria-activedescendant', (await options.nth(1).getAttribute('id')) ?? '')

    const address = (await options.nth(1).getAttribute('href')) ?? ''
    await page.keyboard.press('Enter')
    await page.waitForURL((url) => url.href.endsWith(address))
  })
})

test.describe('tabs (:::tabs)', () => {
  test('tablist, tabs and labelled tabpanel; arrows, Home and End move the focus and the choice', async ({ page }) => {
    await page.goto(DOCS)
    await settle(page)
    const tabs = page.locator('.cb-tabs', { has: page.getByRole('tab', { name: 'Linux' }) })
    const tab = (name: string): ReturnType<typeof tabs.getByRole> => tabs.getByRole('tab', { name })

    await expect(tabs).toMatchAriaSnapshot(`
      - tablist:
        - tab "Mac" [selected]
        - tab "Windows"
        - tab "Linux"
      - tabpanel "Mac"
    `)

    await tab('Mac').focus()
    await page.keyboard.press('ArrowRight')

    await expect(tab('Windows')).toBeFocused()
    await expect(tab('Windows')).toHaveAttribute('aria-selected', 'true')
    await expect(tabs.getByRole('tabpanel', { name: 'Windows' })).toBeVisible()
    await expect(tabs.locator('[role=tab][tabindex="0"]')).toHaveCount(1)

    await page.keyboard.press('End')

    await expect(tab('Linux')).toBeFocused()

    await page.keyboard.press('ArrowRight')

    await expect(tab('Mac')).toBeFocused()

    await page.keyboard.press('ArrowLeft')
    await page.keyboard.press('Home')

    await expect(tab('Mac')).toBeFocused()
    await expect(tabs.getByRole('tabpanel', { name: 'Mac' })).toBeVisible()
  })
})

test.describe('the versions of a block of code (::: code-group)', () => {
  test('are a named group of radio buttons: the arrows change the block that shows, and its button copies it', async ({
    page,
    context,
  }) => {
    await context.grantPermissions(['clipboard-read', 'clipboard-write'])
    await page.goto(ROOT)
    await settle(page)
    const group = page.locator('.code-group', { has: page.getByRole('radio', { name: 'SKILL.md' }) })

    await expect(group.getByRole('radiogroup')).toHaveAccessibleName(/.+/u)

    await group.getByRole('radio', { name: 'SKILL.md' }).focus()
    await page.keyboard.press('ArrowRight')

    await expect(group.getByRole('radio', { name: 'pharmgx_reporter.py' })).toBeChecked()

    await group.locator('.active').getByRole('button', { name: 'Copy' }).click()

    await expect(page.locator('#cb-status')).toHaveText(/Copied/u)
    expect(await page.evaluate(async () => navigator.clipboard.readText())).toMatch(/\n\nimport/u)
  })
})

test.describe('skill catalog filters (DataList.vue)', () => {
  test('named search form; filtering updates the live count; Reset restores it', async ({ page }) => {
    await page.goto(`${DOCS}skills/`)
    await settle(page)
    const form = page.getByRole('search', { name: 'Filter skills' })

    await expect(form).toMatchAriaSnapshot(`
      - search "Filter skills":
        - text: Search skills
        - searchbox "Search skills"
        - group "Filter skills":
          - text: Filter skills Status
          - combobox "Status"
          - text: Tag
          - combobox "Tag"
        - button "Reset"
    `)
    const optionsMissingFromSnapshot = form.getByRole('combobox', { name: 'Status' }).locator('option')
    await expect(optionsMissingFromSnapshot).toHaveText(['All statuses', 'Core', 'Extended'])

    const count = page.getByRole('status')
    const all = await count.textContent()
    await form.getByRole('searchbox', { name: 'Search skills' }).fill('vcf')

    await expect(count).not.toHaveText(all ?? '')
    await expect(count).toHaveText(/^\d+ of \d+ skills$/u)

    await form.getByRole('combobox', { name: 'Status' }).selectOption('core')
    await form.getByRole('button', { name: 'Reset' }).click()

    await expect(count).toHaveText(all ?? '')
    await expect(form.getByRole('searchbox', { name: 'Search skills' })).toHaveValue('')
  })
})

test.describe('benchmark table (the benchmarks page, /benchmarks/; DataList.vue)', () => {
  test('a captioned table with sortable column headers and row headers', async ({ page }) => {
    await page.goto(`${ROOT}benchmarks/`)
    await settle(page)
    const table = page.getByRole('table', { name: 'Benchmark results per skill' })

    await expect(table).toMatchAriaSnapshot(`
      - table "Benchmark results per skill":
        - caption: Benchmark results per skill
        - rowgroup:
          - row "Skill Pass / Total Rate Worst Findings Status":
            - columnheader "Skill":
              - button "Skill"
            - columnheader "Pass / Total":
              - button "Pass / Total"
            - columnheader "Rate":
              - button "Rate"
            - columnheader "Worst Findings":
              - button "Worst Findings"
            - columnheader "Status":
              - button "Status"
    `)

    const rate = table.getByRole('columnheader', { name: 'Rate' })
    await rate.getByRole('button').click()

    await expect(rate).toHaveAttribute('aria-sort', 'ascending')

    await rate.getByRole('button').click()

    await expect(rate).toHaveAttribute('aria-sort', 'descending')

    const rows = table.locator('tbody tr')

    await expect(rows.first().getByRole('rowheader')).toHaveCount(1)
    expect(await rows.count()).toBeGreaterThan(5)
  })
})

test.describe('contributors (the feature cards)', () => {
  test('one card per contributor, each with its GitHub link', async ({ page }) => {
    await page.goto(`${DOCS}community/contributors`)
    await settle(page)
    const members = page.locator('.features > li')

    expect(await members.count()).toBeGreaterThan(3)
    await expect(members.first().getByRole('link')).toHaveAttribute('href', /^https:\/\/github\.com\//u)
  })
})
