// Each interactive component against the WAI-ARIA Authoring Practices Guide (APG) pattern it
// implements: roles, states, keyboard and focus, with its accessibility tree locked by
// toMatchAriaSnapshot. Where VitePress or a plugin leaves something out of the pattern, the site adds it
// (theme/a11y/, md-code-groups.ts) and a test named "APG ..." holds it.
import { expect, test } from '@playwright/test'
import type { Page } from '@playwright/test'
import { DOCS, ROOT, settle } from './helpers.ts'

const SINK = `${DOCS}reference/kitchen-sink`
const PHONE = { width: 390, height: 844 }

const isFocused = async (page: Page, selector: string): Promise<boolean> => {
  const yes = await page.evaluate((s) => document.activeElement?.matches(s) ?? false, selector)
  return yes
}

test.describe('disclosure: docs phone menu (VPNavBarHamburger)', () => {
  test.use({ viewport: PHONE })

  test('button toggles aria-expanded and the menu; Escape closes it and focus returns to the button', async ({
    page,
  }) => {
    await page.goto(SINK)
    await settle(page)
    const button = page.getByRole('button', { name: 'Menu', exact: true }).first()

    await expect(button).toHaveAttribute('aria-expanded', 'false')

    await button.focus()
    await page.keyboard.press('Enter')

    await expect(button).toHaveAttribute('aria-expanded', 'true')
    await expect(page.locator('#VPNavScreen')).toBeVisible()
    await expect(page.locator('#VPNavScreen')).toMatchAriaSnapshot(`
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
      - paragraph: Appearance
      - switch "Appearance"
      - list:
        - listitem:
          - link "github"
    `)

    await page.keyboard.press('Escape')

    await expect(button).toHaveAttribute('aria-expanded', 'false')
    await expect(page.locator('#VPNavScreen')).toBeHidden()
    expect(await isFocused(page, '.VPNavBarHamburger')).toBe(true)
  })

  test('APG disclosure: the button names the panel it controls (aria-controls)', async ({ page }) => {
    await page.goto(SINK)
    await settle(page)
    await page.locator('.VPNavBarHamburger').click()

    await expect(page.locator('.VPNavBarHamburger')).toHaveAttribute('aria-controls', 'VPNavScreen')
  })
})

test.describe('disclosure: the same phone menu on a root page (one site, one top bar)', () => {
  test.use({ viewport: PHONE })

  test('the landing page has the docs menu button: it toggles the menu; Escape closes it and returns focus', async ({
    page,
  }) => {
    await page.goto(ROOT)
    await settle(page)
    const button = page.getByRole('button', { name: 'Menu', exact: true }).first()

    await expect(button).toHaveAttribute('aria-expanded', 'false')

    await button.focus()
    await page.keyboard.press('Enter')

    await expect(button).toHaveAttribute('aria-expanded', 'true')
    await expect(page.locator('#VPNavScreen')).toBeVisible()

    await page.keyboard.press('Escape')

    await expect(button).toHaveAttribute('aria-expanded', 'false')
    expect(await isFocused(page, '.VPNavBarHamburger')).toBe(true)
  })
})

test.describe('disclosure: docs "More options" flyout (VPFlyout)', () => {
  // The flyout only appears when the top bar's items do not all fit. The four sections fit at every width
  // that shows them, so the text is enlarged, as a reader's own setting does.
  test.use({ viewport: { width: 800, height: 800 } })

  test('button reports aria-expanded and controls its menu; Escape closes it', async ({ page }) => {
    await page.goto(SINK)
    await page.addStyleTag({ content: '.VPNavBar * { font-size: 24px !important }' })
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

test.describe('switch: appearance (VPSwitchAppearance)', () => {
  // The navbar shows the switch from 1280 px; narrower, it moves into "More options".
  test.use({ viewport: { width: 1440, height: 900 } })

  test('role switch; Space toggles aria-checked and the dark class', async ({ page }) => {
    await page.goto(SINK)
    await settle(page)
    const toggle = page.locator('.VPNavBarAppearance .VPSwitchAppearance')

    await expect(toggle).toHaveRole('switch')
    await expect(toggle).toHaveAccessibleName('Appearance')

    // The page is built in dark: wait for the switch to take up the visitor's own choice.
    const chosen = await page.evaluate(() => document.documentElement.classList.contains('dark'))

    await expect(toggle).toHaveAttribute('aria-checked', String(chosen))

    await toggle.focus()
    await page.keyboard.press('Space')

    await expect(toggle).toHaveAttribute('aria-checked', String(!chosen))

    const dark = await page.evaluate(() => document.documentElement.classList.contains('dark'))

    await expect(toggle).toHaveAttribute('aria-checked', String(dark))
  })
})

test.describe('dialog: local search (VPLocalSearchBox)', () => {
  test('opens from its button as a modal dialog; focus moves in, stays in, and returns to the button', async ({
    page,
  }) => {
    await page.goto(SINK)
    await settle(page)
    const trigger = page.locator('.VPNavBarSearchButton')

    await expect(trigger).toHaveAttribute('aria-keyshortcuts', /control\+k/u)

    await trigger.focus()
    await page.keyboard.press('Enter')
    const dialog = page.getByRole('dialog', { name: 'Search' })

    await expect(dialog).toBeVisible()
    await expect(dialog).toHaveAttribute('aria-modal', 'true')
    expect(await isFocused(page, '#localsearch-input')).toBe(true)

    // Focus is contained: ten Tabs never leave the dialog.
    for (let i = 0; i < 10; i += 1) {
      await page.keyboard.press('Tab')

      expect(await isFocused(page, '.VPLocalSearchBox *')).toBe(true)
    }
    await page.keyboard.press('Escape')

    await expect(dialog).toBeHidden()
    expect(await isFocused(page, '.VPNavBarSearchButton')).toBe(true)
  })

  test('results are a listbox; arrow keys move the selected option', async ({ page }) => {
    await page.goto(SINK)
    await settle(page)
    await page.locator('.VPNavBarSearchButton').click()

    // The search box loads on the first click.
    await expect(page.locator('#localsearch-input')).toBeFocused()

    await page.keyboard.type('vcf')
    const listbox = page.getByRole('listbox')

    await expect(listbox.getByRole('option').first()).toHaveAttribute('aria-selected', 'true')

    await page.keyboard.press('ArrowDown')

    await expect(listbox.getByRole('option').nth(1)).toHaveAttribute('aria-selected', 'true')
    await expect(listbox.getByRole('option').first()).toHaveAttribute('aria-selected', 'false')
  })

  test('APG combobox: the input is a combobox that points at the listbox and the active option', async ({ page }) => {
    await page.goto(SINK)
    await settle(page)
    await page.locator('.VPNavBarSearchButton').click()
    await page.locator('#localsearch-input').fill('vcf')

    await expect(page.locator('#localsearch-input')).toHaveRole('combobox')
    await expect(page.locator('#localsearch-input')).toHaveAttribute('aria-expanded', 'true')
    await expect(page.locator('#localsearch-input')).toHaveAttribute('aria-activedescendant', /.+/u)
  })
})

test.describe('tabs: vitepress-plugin-tabs (:::tabs)', () => {
  test('tablist, tabs and labelled tabpanel; arrows move focus and selection; roving tabindex', async ({ page }) => {
    await page.goto(SINK)
    await settle(page)
    const tabs = page.locator('.plugin-tabs').first()

    await expect(tabs).toMatchAriaSnapshot(`
      - tablist:
        - tab "macOS" [selected]
        - tab "Linux"
        - tab "Windows"
      - tabpanel "macOS":
        - paragraph: Install with Homebrew.
    `)

    await tabs.getByRole('tab', { name: 'macOS' }).focus()
    await page.keyboard.press('ArrowRight')

    await expect(tabs.getByRole('tab', { name: 'Linux' })).toBeFocused()
    await expect(tabs.getByRole('tab', { name: 'Linux' })).toHaveAttribute('aria-selected', 'true')
    await expect(tabs.getByRole('tabpanel', { name: 'Linux' })).toBeVisible()
    // Roving tabindex: only the selected tab is in the tab order.
    await expect(tabs.locator('[role=tab][tabindex="0"]')).toHaveCount(1)

    await page.keyboard.press('ArrowRight')
    await page.keyboard.press('ArrowRight')

    await expect(tabs.getByRole('tab', { name: 'macOS' })).toBeFocused()
  })

  test('APG tabs: Home and End move to the first and last tab', async ({ page }) => {
    await page.goto(SINK)
    await settle(page)
    const tabs = page.locator('.plugin-tabs').first()
    await tabs.getByRole('tab', { name: 'macOS' }).focus()
    await page.keyboard.press('End')

    await expect(tabs.getByRole('tab', { name: 'Windows' })).toBeFocused()
    await expect(tabs.getByRole('tabpanel', { name: 'Windows' })).toBeVisible()

    await page.keyboard.press('Home')

    await expect(tabs.getByRole('tab', { name: 'macOS' })).toBeFocused()
  })
})

test.describe('code group (VitePress ::: code-group)', () => {
  test('radio inputs named by their labels; arrows switch the visible block', async ({ page }) => {
    await page.goto(SINK)
    await settle(page)
    const group = page.locator('.vp-code-group').first()

    await expect(group.locator('.tabs')).toMatchAriaSnapshot(`
      - radiogroup "Versions of this code":
        - radio "npm" [checked]
        - text: npm
        - radio "pnpm"
        - text: pnpm
        - radio "yarn"
        - text: yarn
    `)

    await group.getByRole('radio', { name: 'npm', exact: true }).focus()
    await page.keyboard.press('ArrowRight')

    await expect(group.getByRole('radio', { name: 'pnpm', exact: true })).toBeChecked()
    await expect(group.locator('div[class*="language-"].active')).toContainText('pnpm install')
  })

  test('APG tabs or radio group: the choices are grouped and named', async ({ page }) => {
    await page.goto(SINK)

    await expect(page.locator('.vp-code-group .tabs').first()).toHaveAttribute('role', /^(radiogroup|tablist)$/u)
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
        - text: Status
        - combobox "Status":
          - option "All statuses" [selected]
          - option "Core"
          - option "Extended"
        - text: Tag
        - combobox "Tag"
        - button "Reset"
    `)

    const count = page.getByRole('status')
    const all = await count.textContent()
    await form.getByRole('searchbox', { name: 'Search skills' }).fill('vcf')

    await expect(count).not.toHaveText(all ?? '')
    await expect(count).toHaveText(/^\d+ of \d+ skills$/u)

    await form.getByRole('combobox', { name: 'Status' }).selectOption('mvp')
    await form.getByRole('button', { name: 'Reset' }).click()

    await expect(count).toHaveText(all ?? '')
    await expect(form.getByRole('searchbox', { name: 'Search skills' })).toHaveValue('')
  })
})

test.describe('benchmark table (the benchmarks page, /benchmarks/; DataList.vue)', () => {
  test('a captioned table with sortable column headers and row headers', async ({ page }) => {
    // /docs/benchmarks/ redirects here: the leaderboard is the root benchmarks page's.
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

test.describe('contributors (VitePress feature cards)', () => {
  test('one card per contributor, each with its GitHub link', async ({ page }) => {
    await page.goto(`${DOCS}community/contributors`)
    await settle(page)
    const members = page.locator('.VPFeatures .item')

    expect(await members.count()).toBeGreaterThan(3)
    await expect(members.first().getByRole('link')).toHaveAttribute('href', /^https:\/\/github\.com\//u)
  })
})
