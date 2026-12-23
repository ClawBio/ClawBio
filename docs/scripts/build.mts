// The one build of the whole deployable site (`npm run build` in docs/, `make site` at the root).
// Writes docs/.output/: clawbio.ai's root pages plus the docs at docs/, exactly what pages.yml
// uploads to GitHub Pages.
//
//   1. generate      .vitepress/scripts/generate.mts: writes a page for each skill.
//   2. vitepress     the one VitePress site (.vitepress/config.ts) to .vitepress/dist: the root
//                    pages (home/*.md: landing, benchmarks, slide decks,
//                    definitions, release notes) at the root and the docs at docs/, as one site with
//                    one top bar, then the redirects (data/root-urls.json, redirects/*.json).
//                    The root pages' data loaders read skills/catalog.json, skills/directory.json,
//                    bench_runs/leaderboard.json and the GitHub API (.vitepress/data/).
//   3. agent files   robots.txt and the agent-skills index in dist.
//   4. redirects     the docs.clawbio.ai -> clawbio.ai/docs/ bundle in redirects-dist/.
//   5. accessibility every hand-written page and a sample of skill pages against WCAG 2.2 AA (axe),
//                    then the end-to-end tests (keyboard, screen reader names, zoom, what each
//                    control does), in light and in dark. A failure stops the build, so nothing is
//                    staged or deployed. Needs Playwright's Chromium (npx playwright install chromium).
//   6. stage         the build, with the repository's img/ (and CNAME on clawbio.ai), into
//                    .output/, symbolic links resolved (it fails if one is left).
//
// Environment: DOCS_BASE (docs base path; the site's base is it without docs/), SITE_PREVIEW=1 (no
// CNAME, adds .nojekyll: a fork's gh-pages preview must not claim clawbio.ai), SITE_LIVE_NUMBERS=0
// (the root pages use the committed GitHub numbers in .vitepress/data/github-stats.json instead of
// the API). `--quick` (`npm run build:quick`) leaves out the accessibility step: for local work, and
// for docs.yml, which runs those checks side by side. `--only <step>[,<step>]` runs just those steps
// (the ClawBio/docs cutover workflow runs `--only redirects`, which needs nothing else).
import { execFileSync } from 'node:child_process'
import { cpSync, existsSync, lstatSync, mkdirSync, readdirSync, rmSync, writeFileSync } from 'node:fs'
import path from 'node:path'
import process from 'node:process'

const SITE = path.join(import.meta.dirname, '..')
const REPO = path.join(SITE, '..')
const OUT = path.join(SITE, '.output')
/**
 * The repository files the site serves beside its build: the root pages' images (img/) and, on
 * clawbio.ai only, CNAME. Everything else in the repository (the Python package, tests, lockfiles,
 * skills, Markdown sources) is rendered by the site or not served at all.
 */
const SERVED = new Set(['img', 'CNAME'])

function step(name: string, command: string, args: string[], cwd = SITE): void {
  process.stdout.write(`\n[build] ${name}\n`)
  execFileSync(command, args, { cwd, stdio: 'inherit', env: process.env })
}

function isServed(rel: string, served: ReadonlySet<string>): boolean {
  return served.has(rel.replace(/\/.*/su, '')) && existsSync(path.join(REPO, rel))
}

/** Paths under a folder that are symbolic links (GitHub Pages refuses a deploy holding one). */
function symlinks(dir: string): string[] {
  return readdirSync(dir, { recursive: true, encoding: 'utf8' }).filter((f) =>
    lstatSync(path.join(dir, f)).isSymbolicLink(),
  )
}

/** Copies the repository's served files (tracked ones only, as a fresh checkout has them) into .output/. */
function copyServed(served: ReadonlySet<string>): void {
  const tracked = execFileSync('git', ['ls-files', '-z'], { cwd: REPO, encoding: 'utf8' }).split('\0')
  for (const rel of tracked.filter((r) => r !== '' && isServed(r, served))) {
    cpSync(path.join(REPO, rel), path.join(OUT, rel), { recursive: true, dereference: true })
  }
}

/** The build's id, which checks/live.mts waits for on the live site after a deploy. */
function writeBuildId(): void {
  const commit = execFileSync('git', ['rev-parse', 'HEAD'], { cwd: REPO, encoding: 'utf8' }).trim()
  const id = process.env['SITE_BUILD_ID'] ?? `${commit}-${Date.now()}`
  writeFileSync(path.join(OUT, 'build.json'), `${JSON.stringify({ id, commit }, null, 2)}\n`)
}

function stage(preview: boolean): void {
  process.stdout.write(`\n[build] stage ${path.relative(process.cwd(), OUT)}\n`)
  rmSync(OUT, { recursive: true, force: true })
  mkdirSync(OUT, { recursive: true })
  // A preview is served from github.io, so it leaves out the custom domain.
  copyServed(preview ? new Set([...SERVED].filter((f) => f !== 'CNAME')) : SERVED)
  cpSync(path.join(SITE, '.vitepress', 'dist'), OUT, { recursive: true, dereference: true })
  const links = symlinks(OUT)
  if (links.length > 0) {
    throw new Error(`[build] stage: symbolic links in the output (GitHub Pages refuses them):\n  ${links.join('\n  ')}`)
  }
  if (preview) {
    writeFileSync(path.join(OUT, '.nojekyll'), '')
  }
  writeBuildId()
}

const node = process.execPath
const STEPS: Record<string, () => void> = {
  generate: () => {
    step('generate', node, ['.vitepress/scripts/generate.mts'])
  },
  vitepress: () => {
    step('vitepress', node, [path.join(SITE, 'node_modules', 'vitepress', 'bin', 'vitepress.js'), 'build'])
    step('site redirects', node, ['.vitepress/scripts/root-redirects.mts'])
  },
  'agent-files': () => {
    step('agent files', node, ['.vitepress/scripts/agent-files.mts'])
  },
  redirects: () => {
    step('redirects', node, ['.vitepress/scripts/redirects.mts'])
  },
  accessibility: () => {
    step('accessibility: WCAG 2.2 AA', node, ['checks/a11y.ts'])
    step('accessibility: end-to-end tests', node, [
      path.join(SITE, 'node_modules', '@playwright', 'test', 'cli.js'),
      'test',
      '-c',
      'checks/e2e.config.ts',
    ])
  },
  stage: () => {
    stage(process.env['SITE_PREVIEW'] === '1')
  },
}
const onlyAt = process.argv.indexOf('--only')
const all = Object.keys(STEPS).filter((name) => name !== 'accessibility' || !process.argv.includes('--quick'))
const selected = onlyAt === -1 ? all : (process.argv[onlyAt + 1] ?? '').split(',')
for (const name of selected) {
  const run = STEPS[name]
  if (run === undefined) {
    throw new Error(`unknown build step ${name}; steps: ${Object.keys(STEPS).join(', ')}`)
  }
  run()
}
process.stdout.write(`\n[build] done: ${selected.join(', ')}\n`)
