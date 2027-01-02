import os from 'node:os'
import { chromium } from 'playwright-core'
import type { Browser, Page } from 'playwright-core'
import { BASE, builtPages, launchOptions, localOnly, serve, urlOf } from './lib.ts'

declare global {
  var openMenuAround: (el: Element) => void
  var isOutOfReach: (el: Element) => boolean
  var nextFrame: () => Promise<void>
}

function installHelpers(): void {
  globalThis.openMenuAround = (el) => {
    const button = el.closest('[hidden]')?.parentElement?.querySelector(':scope > button[aria-expanded="false"]')
    if (button instanceof HTMLElement) {
      button.click()
    }
  }
  globalThis.isOutOfReach = (el) => {
    const dialog = document.querySelector('dialog:modal')
    return el.closest('[inert]') !== null || (dialog !== null && !dialog.contains(el))
  }
  globalThis.nextFrame = async () => {
    await new Promise<void>((resolve) => {
      requestAnimationFrame(() => {
        resolve()
      })
    })
  }
}

export const VIEWS = [
  { name: 'desktop-light', width: 1280, height: 800, scheme: 'light' },
  { name: 'desktop-dark', width: 1280, height: 800, scheme: 'dark' },
  { name: 'phone-light', width: 390, height: 844, scheme: 'light' },
  { name: 'phone-dark', width: 390, height: 844, scheme: 'dark' },
] as const
export type View = (typeof VIEWS)[number]

const PARTS_TO_OPEN: Readonly<Record<string, { views: string; button: string; opened: string; style?: string }>> = {
  menu: { views: 'phone', button: '.menu-button', opened: '#nav-screen' },
  sidebar: { views: 'phone', button: '.page-menus .menu', opened: '.sidebar' },
  outline: { views: 'phone', button: '.outline-dropdown button', opened: '.outline-dropdown .items' },
  more: {
    views: 'desktop',
    button: '.more-options > button',
    opened: '.more-options .options',
    style: '.bar-menu { padding-inline-end: 1px } .bar-menu .list { min-width: 200% } .aside { visibility: hidden }',
  },
  search: { views: '', button: '.search-button', opened: '.search-dialog' },
}
const openedIn = (path: string): (typeof PARTS_TO_OPEN)[string] | undefined =>
  PARTS_TO_OPEN[path.split('?open=')[1] ?? '']

const NOT_FOUND = `${BASE}this-page-does-not-exist`

export function everyPage(): string[] {
  const all = [
    ...builtPages().map((f) => urlOf(f)),
    NOT_FOUND,
    ...Object.keys(PARTS_TO_OPEN).map((name) => `${BASE}docs/usage?open=${name}`),
  ]
  const [part = 1, parts = 1] = (process.env['A11Y_SHARD'] ?? '1/1').split('/').map(Number)
  const only = new RegExp(process.env['A11Y_ONLY'] ?? '', 'u')
  const asked = all.filter((p, i) => i % parts === part - 1 && only.test(p))
  if (asked.length === 0) {
    throw new Error('A11Y_ONLY and A11Y_SHARD leave no page to check')
  }
  return asked
}

async function open(browser: Browser, origin: string, view: View): Promise<Page> {
  const context = await browser.newContext({
    viewport: { width: view.width, height: view.height },
    deviceScaleFactor: 1,
    reducedMotion: 'reduce',
    colorScheme: view.scheme,
  })
  await context.addInitScript((s) => {
    localStorage.setItem('theme', s)
  }, view.scheme)
  await context.addInitScript(installHelpers)
  await localOnly(context, origin)
  return context.newPage()
}

async function openPart(page: Page, path: string): Promise<void> {
  const closed = openedIn(path)
  if (closed) {
    if (closed.style) {
      await page.addStyleTag({ content: closed.style })
    }
    await page.click(closed.button)
    await page.waitForSelector(closed.opened, { state: 'visible' })
  }
}

const PAGE_SCRIPT_MS = 100

async function load(page: Page, origin: string, path: string): Promise<void> {
  const res = await page.goto(origin + path, { waitUntil: 'load' })
  const status = res?.status() ?? 0
  if (status !== (path === NOT_FOUND ? 404 : 200)) {
    throw new Error(`HTTP ${String(status)}`)
  }
  await page.evaluate(async () => {
    await document.fonts.ready
  })
  await page.waitForTimeout(PAGE_SCRIPT_MS)
  await openPart(page, path)
}

export async function scanPages(
  pages: readonly string[],
  scan: (page: Page, path: string, view: View) => Promise<void>,
  onError: (path: string, view: View, message: string) => void,
): Promise<void> {
  const { origin, server } = await serve()
  const browser = await chromium.launch(launchOptions())
  const queue = VIEWS.flatMap((view) =>
    pages.filter((path) => view.name.startsWith(openedIn(path)?.views ?? '')).map((path) => ({ path, view })),
  )
  const workers = Number(process.env['A11Y_JOBS'] ?? os.availableParallelism() + 1)
  const one = async (page: Page, path: string, view: View): Promise<void> => {
    try {
      await load(page, origin, path)
      await scan(page, path, view)
    } catch (error) {
      onError(path, view, error instanceof Error ? error.message : String(error))
    }
  }
  const work = async (): Promise<void> => {
    const tabs = new Map<View, Page>()
    for (let job = queue.shift(); job; job = queue.shift()) {
      const { path, view } = job
      const page = tabs.get(view) ?? (await open(browser, origin, view))
      tabs.set(view, page)
      await one(page, path, view)
    }
  }
  try {
    await Promise.all(Array.from({ length: workers }, work))
  } finally {
    await browser.close()
    server.close()
  }
}
