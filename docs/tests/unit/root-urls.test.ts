// The root pages' URL list (data/root-urls.json) and their redirect stubs (join/slack/).
import { existsSync, globSync, mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs'
import { tmpdir } from 'node:os'
import { join } from 'node:path'
import { afterEach, beforeEach, describe, expect, it } from 'vitest'
import { redirectPage } from '../../.vitepress/scripts/redirects.mts'
import { rootRedirects, writeRedirects } from '../../.vitepress/scripts/root-redirects.mts'
import type { LegacyUrl } from '../../.vitepress/types.ts'

const SITE = join(import.meta.dirname, '../..')
const urls = JSON.parse(readFileSync(join(SITE, '.vitepress/data/root-urls.json'), 'utf8')) as LegacyUrl[]

describe('redirect files', () => {
  let out = ''

  beforeEach(() => {
    out = mkdtempSync(join(tmpdir(), 'redirects-'))
  })

  afterEach(() => {
    rmSync(out, { recursive: true })
  })

  it('are written into the built site, one for each address', () => {
    expect(writeRedirects(out)).toBeGreaterThan(1)
    expect(readFileSync(join(out, 'join/slack/index.html'), 'utf8')).toContain('http-equiv="refresh"')
  })

  it('never replace a page', () => {
    mkdirSync(join(out, 'join/slack'), { recursive: true })
    writeFileSync(join(out, 'join/slack/index.html'), 'A page')

    expect(() => writeRedirects(out)).toThrow(/would replace the page/u)
  })
})

describe('root URLs', () => {
  it('keeps every old root URL of clawbio.ai', () => {
    expect(urls.map(([from]) => from)).toStrictEqual(
      expect.arrayContaining([
        '/',
        '/index.html',
        '/skills.html',
        '/benchmarks.html',
        '/marketplace.html',
        '/workshop-30x-wgs.html',
        '/workshop-variant-interpretation.html',
        '/workshop-slides.html',
        '/workshop-gwas-slides.html',
        '/definitions/',
        '/releases/v0.7.0/',
        '/join/slack/',
      ]),
    )
  })

  it('lands each URL on a page of home/ or an https redirect', () => {
    const targets = rootRedirects(urls)
    const pages = urls.filter((entry) => !targets.includes(entry))
    const lost = pages.filter((entry) => !existsSync(join(SITE, entry[2])))

    expect(targets.filter(([, to]) => !to.startsWith('https://'))).toStrictEqual([])
    expect(lost).toStrictEqual([])
  })

  it('lists every page of home/', () => {
    const listed = new Set(urls.map((entry) => entry[2]))

    expect(globSync('home/**/*.md', { cwd: SITE }).filter((page) => !listed.has(page))).toStrictEqual([])
  })

  it('writes a redirect stub only for the redirect entries', () => {
    // The moved root pages redirect through redirects/content.json (their entries name it).
    expect(rootRedirects(urls).map(([from]) => from)).toStrictEqual(['/join/slack/'])

    const page = redirectPage('https://example.org/x', 'Redirecting to', 'Join us')

    expect(page).toContain('<title>Join us</title>')
    expect(page).toContain('<p>Redirecting to <a href="https://example.org/x">')
    expect(redirectPage('https://example.org/y')).toContain('<title>Moved to https://example.org/y</title>')
  })
})
