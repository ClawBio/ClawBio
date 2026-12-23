// Loads every built page (VitePress pages, the HTML decks copied from public/ and the root pages of
// clawbio.ai) in headless Chromium
// and lists console errors, uncaught page errors and 4xx/5xx responses from this site.
// Requests to other hosts are aborted (they are not ours to test, and CI has no stable network to them),
// so console noise caused by those aborts is ignored; everything served from dist must load cleanly.
//   npm run build && npm run test:sweep
import { chromium } from 'playwright-core'
import type { Page } from 'playwright-core'
import { builtPages, homePages, launchOptions, serve, writeReport } from './lib.ts'

const pages = [...homePages(), ...builtPages()]
const { origin, server } = await serve()
const browser = await chromium.launch(launchOptions())
const context = await browser.newContext({ viewport: { width: 1280, height: 860 }, deviceScaleFactor: 1 })
const external = new Set<string>()
await context.route(
  (u) => u.origin !== origin && !u.protocol.startsWith('data'),
  (r) => {
    external.add(new URL(r.request().url()).host)
    return r.abort('blockedbyclient')
  },
)
const bad: Record<string, string[]> = {}
const queue = [...pages]
/** Record console errors, page errors and failed same-origin responses of one page. */
function listen(page: Page, errs: string[]): void {
  // Aborted third-party requests (embeds, analytics) log ERR_BLOCKED_BY_CLIENT; not a site error.
  page.on('console', (m) => {
    if (m.type() === 'error' && !m.text().includes('ERR_BLOCKED_BY_CLIENT')) {
      errs.push(m.text().slice(0, 200))
    }
  })
  page.on('pageerror', (e) => errs.push(`PAGEERROR ${e.message.slice(0, 200)}`))
  page.on('response', (r) => {
    if (r.status() >= 400 && r.url().startsWith(origin)) {
      errs.push(`${r.status()} ${r.url().slice(origin.length)}`)
    }
  })
}

/** Load one page and return what went wrong on it. */
async function visit(p: string): Promise<string[]> {
  const page = await context.newPage()
  const errs: string[] = []
  listen(page, errs)
  const status = await page
    .goto(origin + p, { waitUntil: 'load', timeout: 30_000 })
    .then((res) => res?.status() ?? 0)
    .catch((error: unknown) => {
      errs.push(`NAV ${String(error).slice(0, 120)}`)
      return 200
    })
  if (status !== 200) {
    errs.push(`${status} ${p}`)
  }
  await page.waitForTimeout(250)
  await page.close()
  return [...new Set(errs)]
}

async function worker(): Promise<void> {
  for (let p = queue.shift(); p; p = queue.shift()) {
    const errs = await visit(p)
    if (errs.length > 0) {
      bad[p] = errs
    }
  }
}
await Promise.all(Array.from({ length: 4 }, worker))
await browser.close()
server.close()
const file = writeReport('sweep.json', {
  pages: pages.length,
  failing: Object.keys(bad).length,
  externalHostsBlocked: [...external].toSorted(),
  errors: bad,
})
console.log(`sweep: ${pages.length} pages, ${Object.keys(bad).length} with errors. Report: ${file}`)
for (const [p, e] of Object.entries(bad)) {
  console.log(`${p}\n   ${e.join('\n   ')}`)
}
process.exit(Object.keys(bad).length > 0 ? 1 : 0)
