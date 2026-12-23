// One navigation (site rule): every page of the site shows the sidebar, except the landing and
// Events pages (the top bar only), the two workshop slide decks (full window, opened in a new tab) and the 404
// page. Reads the build: a VitePress page (one with its #app root) must render .VPSidebar.
//   npm run build && npm run test:sidebar
import { readFileSync } from 'node:fs'
import { join } from 'node:path'
import process from 'node:process'
import { HOME_DIST, walk } from './lib.ts'

/** The pages without a sidebar, each with its reason. */
const NO_SIDEBAR: Record<string, string> = {
  'index.html': 'the landing page: the top bar only',
  'events/index.html': 'the Events page: an event landing page, the top bar only',
  'benchmarks/index.html': 'the Benchmarks page: full-width bands, the top bar only',
  'workshop-slides/index.html': 'a slide deck: the full window, opened in a new tab',
  'workshop-gwas-slides/index.html': 'a slide deck: the full window, opened in a new tab',
  '404.html': "VitePress' page not found",
  'docs/community/index.html': 'the community page: full-width bands, the top bar only',
}

const pages = walk(HOME_DIST).filter(
  (f) => f.endsWith('.html') && readFileSync(join(HOME_DIST, f), 'utf8').includes('<div id="app">'),
)
const missing = pages.filter(
  (f) => !(f in NO_SIDEBAR) && !readFileSync(join(HOME_DIST, f), 'utf8').includes('class="VPSidebar'),
)
const stale = Object.keys(NO_SIDEBAR).filter((f) => !pages.includes(f))

for (const f of missing) {
  console.error(`✗ ${f}: no sidebar (only ${Object.keys(NO_SIDEBAR).join(', ')} may have none)`)
}
for (const f of stale) {
  console.error(`✗ ${f}: listed as a page without a sidebar, but the build has no such page`)
}
if (missing.length + stale.length > 0) {
  process.exitCode = 1
} else {
  console.log(
    `sidebar: ${String(pages.length)} pages, all with the sidebar but the ${String(Object.keys(NO_SIDEBAR).length)} listed`,
  )
}
