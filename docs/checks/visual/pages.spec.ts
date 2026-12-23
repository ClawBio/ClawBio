import { expect, test } from '@playwright/test'

const base = (process.env['DOCS_BASE'] ?? '/docs/').replace(/\/?$/u, '/')
const rootBase = base.replace(/docs\/$/u, '')
const pages = {
  home: base,
  catalog: `${base}skills/`,
  skill: `${base}skills/pharmgx-reporter`,
  guide: `${base}usage`,
  'related-projects': `${base}community/related-projects`,
}
/** The root pages of clawbio.ai, in both schemes like every other page. */
const rootPages = {
  'root-landing': rootBase,
  'root-benchmarks': `${rootBase}benchmarks/`,
  'root-events': `${rootBase}events/`,
  'root-definitions': `${rootBase}definitions/`,
  'root-release-v0.7.0': `${rootBase}releases/v0.7.0/`,
}
/** The two workshop slide decks, kept as they were: dark only, so the dark projects only. */
const decks = {
  'root-workshop-slides': `${rootBase}workshop-slides/`,
  'root-workshop-gwas-slides': `${rootBase}workshop-gwas-slides/`,
}

// The site uses the system font stack, which differs between machines; pin the fonts that Playwright's
// --with-deps installs everywhere so the Linux baselines hold on any runner.
const FONTS = `*:not(pre, code, pre *, code *) { font-family: 'DejaVu Sans', 'Noto Color Emoji', sans-serif !important; }
  pre, code, pre *, code * { font-family: 'DejaVu Sans Mono', monospace !important; }`

test.beforeEach(async ({ context, baseURL }, testInfo) => {
  const scheme = testInfo.project.use.colorScheme ?? 'light'
  // VitePress keeps the scheme in localStorage; match it to the project so the toggle agrees.
  await context.addInitScript((s) => {
    localStorage.setItem('vitepress-theme-appearance', s)
  }, scheme)
  // Before the page's own scripts: the homepage draws its letters once, in the font it finds then.
  await context.addInitScript((css) => {
    const sheet = new CSSStyleSheet()
    sheet.replaceSync(css)
    document.adoptedStyleSheets = [sheet]
  }, FONTS)
  // Only this site: third-party embeds and badges would make screenshots flaky.
  await context.route(
    (u) => u.origin !== new URL(baseURL ?? '').origin,
    async (r) => {
      await r.abort()
    },
  )
})

const all = [
  ...Object.entries(pages).map(([name, path]) => [name, path, false] as const),
  ...Object.entries(rootPages).map(([name, path]) => [name, path, false] as const),
  ...Object.entries(decks).map(([name, path]) => [name, path, true] as const),
]
for (const [name, path, darkOnly] of all) {
  test(name, async ({ page }, testInfo) => {
    test.skip(darkOnly && testInfo.project.use.colorScheme !== 'dark', 'the slide decks are dark only')

    await page.goto(path, { waitUntil: 'load' })
    await page.evaluate(async () => {
      await document.fonts.ready
    })

    await expect(page).toHaveScreenshot(`${name}.png`, { fullPage: false })
  })
}
