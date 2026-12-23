// As few components as possible, each reusable (site rule). Pages are built from VitePress' own
// parts (VPButton, Badge, VPFeatures, VPTeamMembers, containers, tabs) and Markdown; the site has at
// most MAX components of its own, the finished design's animated parts included:
//   - every .vue file is the theme's Layout (.vitepress/theme/Layout.vue) or lives in
//     .vitepress/theme/components/ (deck/ holds the workshop slide decks' SlideDeck and Slide);
//   - there are at most MAX of them, the Layout included: one more fails;
//   - every one but the Layout is used by at least two pages or components (a page counts once
//     however often it uses it), unless ONE_PLACE says why it has just one;
//   - no page has its own stylesheet: no .css outside the theme's styles.css, tokens.css and the
//     shared components' CSS, and no <style> block in a Markdown page.
//   node checks/components.mts          (npm run check:components; part of npm run verify)
import { readFileSync, readdirSync } from 'node:fs'
import { basename, join, relative } from 'node:path'
import process from 'node:process'

const SITE = join(import.meta.dirname, '..')
const SKIP = /(^|\/)(node_modules|dist|cache|\.output|test-results|redirects-dist|public)(\/|$)/u

function walk(dir: string): string[] {
  return readdirSync(dir, { withFileTypes: true }).flatMap((e) => {
    const p = join(dir, e.name)
    if (SKIP.test(p)) {
      return []
    }
    return e.isDirectory() ? walk(p) : [relative(SITE, p)]
  })
}

const files = walk(SITE)
const vue = files.filter((f) => f.endsWith('.vue'))
const pages = files.filter((f) => f.endsWith('.md') && !f.startsWith('tests/'))
const text = new Map([...vue, ...pages].map((f) => [f, readFileSync(join(SITE, f), 'utf8')]))
const errors: string[] = []

/** The most components the site may have, its Layout included: Layout, DataList, SlideDeck, Slide; the landing
 * page's HelixHero, InstallBar, SourceBelt, ScrollScene, NotebookField, SameAnswer, DrugRule, SkillSkyline, PixelRex, ContributorHerd and ContributorRace; the skill pages'
 * SkillDemo, SkillGraph and SkillNeighbours; the benchmarks page's BenchHero; the Events page's EventHero and
 * EventWall; the community page's EventTrail with its TrailMap, HatchRex, PixelCards and RexCrowd; the setup
 * pages' StepVideo. */
const MAX = 27
/** Components with one place, each with its reason. */
const ONE_PLACE: Readonly<Record<string, string>> = {
  HelixHero: "the landing page's first screen",
  InstallBar: "the landing page's install command, first and last on the page",
  SourceBelt: "the landing page's evidence sources",
  ScrollScene: 'the landing page, for its two scrolling scenes',
  NotebookField: "the landing page's study of published notebooks",
  SameAnswer: "the landing page's two runs of one skill",
  DrugRule: "the landing page's picture of what a skill is",
  SkillSkyline: "the landing page's picture of the library",
  EventHero: "the Events page's first screen and next event",
  EventWall: "the Events page's past events",
  SkillGraph: "the skill catalogue's map of all skills",
  BenchHero: "the Benchmarks page's first screen and the run's picture",
  EventTrail: "the community page's year of events",
  TrailMap: "EventTrail's map",
  HatchRex: "the community page's egg",
  PixelCards: 'the community page, for its workshops, its skills and its people',
  RexCrowd: 'the community page, for the people who came',
  SkillNeighbours: 'every skill page, through the Layout',
}
if (vue.length > MAX) {
  errors.push(`${String(vue.length)} components (${vue.join(', ')}); the site may have at most ${String(MAX)}`)
}

const PLACE = /^\.vitepress\/theme\/(Layout\.vue|components\/(deck\/)?[A-Z][A-Za-z0-9]*\.vue)$/u
for (const f of vue.filter((v) => !PLACE.test(v))) {
  errors.push(`${f}: a component outside .vitepress/theme/components/ (only the theme Layout may be)`)
}

/** Pages and components that use a component: by its tag (<Name, <name-kebab) or an import of its file. */
export function users(name: string, sources: ReadonlyMap<string, string>, self: string): string[] {
  const kebab = name.replaceAll(/(?<!^)([A-Z])/gu, '-$1').toLowerCase()
  const used = new RegExp(String.raw`<(?:${name}|${kebab})[\s/>]|/${name}\.vue['"]`, 'u')
  return [...sources.entries()].filter(([f, t]) => f !== self && used.test(t)).map(([f]) => f)
}

const shared = vue.filter((f) => f.startsWith('.vitepress/theme/components/'))
const report: string[] = []
for (const f of shared) {
  const name = basename(f, '.vue')
  const by = users(name, text, f)
  report.push(`${name}: ${String(by.length)} (${by.slice(0, 4).join(', ')}${by.length > 4 ? ', ...' : ''})`)
  if (by.length < 2 && !(by.length === 1 && name in ONE_PLACE)) {
    errors.push(
      `${f}: used by ${String(by.length)} page or component (${by.join(', ') || 'none'}); a component must be used in at least two places`,
    )
  }
}

const CSS = /^\.vitepress\/theme\/(styles\.css|tokens\.css|components\/.+\.css)$/u
for (const f of files.filter((c) => c.endsWith('.css') && !CSS.test(c))) {
  errors.push(`${f}: a page's own stylesheet; style pages with the theme (styles.css) and shared components`)
}
for (const f of pages.filter((p) => /^<style\b/mu.test(text.get(p) ?? ''))) {
  errors.push(`${f}: a <style> block in a page`)
}

for (const line of report) {
  console.log(`  ${line}`)
}
if (errors.length > 0) {
  for (const e of errors) {
    console.error(`✗ ${e}`)
  }
  process.exitCode = 1
} else {
  console.log(
    `components: ${String(vue.length)} of at most ${String(MAX)} (the Layout and ${String(shared.length)} shared, each used in two or more places or with its reason); no page stylesheets`,
  )
}
