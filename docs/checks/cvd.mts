// Colour-vision check (`npm run test:cvd`). Reads the colour roles from .vitepress/theme/tokens.css in both
// schemes and fails when:
//   - two status colours that must be told apart (difficulty, skill status, alerts) are closer than
//     CIEDE2000 ΔE 10 with normal vision or simulated protanopia, deuteranopia or tritanopia
//     (Machado et al. 2009, full severity);
//   - a text colour drops below 4.5:1 (WCAG 2.2 AA) on the background it is drawn on;
//   - a shape that must be seen (the rexes, the helix, a field's edge) drops below 3:1 on its background;
//   - a badge in the built site (.vitepress/dist and the root pages, when built) carries no text, so its colour
//     would be its only meaning.
// Known failures waiting for a palette change are listed in checks/cvd-waivers.json, each with a reason;
// a waiver that no longer matches a failure fails the check too, so the list only shrinks.
// Uses node: builtins only, so the CI output job runs it without `npm ci`.
//   npm run test:cvd                 (after `npm run build` to include the badge scan)
import { existsSync, readFileSync } from 'node:fs'
import { join } from 'node:path'
import process from 'node:process'
import {
  contrast,
  deltaE2000,
  over,
  resolveColour,
  schemeVars,
  simulate,
  textlessBadges,
  toHex,
  toLab,
} from './colour.ts'
import type { Deficiency, Rgba } from './colour.ts'
import { DIST, HOME_DIST, walk, walkRoot, writeReport } from './lib.ts'

const MIN_DELTA_E = 10
const MIN_CONTRAST = 4.5
const MIN_SHAPE_CONTRAST = 3
const VISIONS: (Deficiency | 'normal')[] = ['normal', 'protanopia', 'deuteranopia', 'tritanopia']

/** Colours that carry a meaning a reader must tell apart, each with the background it sits on. */
const GROUPS: { name: string; members: [label: string, fg: string, bg: string][] }[] = [
  {
    // VitePress' Badge (theme/styles.css maps its colours): skill status (MVP tip, planned info),
    // leaderboard status (clear tip, watch warning, P1 info, P0 danger) and tutorial levels.
    name: 'badges',
    members: [
      ['tip', '--cb-accent', '--cb-accent-soft'],
      ['warning', '--cb-warn', '--cb-warn-soft'],
      ['danger', '--cb-danger', '--cb-danger-soft'],
      ['info', '--cb-text-muted', '--cb-bg-3'],
    ],
  },
  {
    name: 'alerts',
    members: [
      ['warn', '--cb-warn', '--cb-warn-soft'],
      ['danger', '--cb-danger', '--cb-danger-soft'],
      ['info', '--cb-info', '--cb-info-soft'],
    ],
  },
]

/** Further text-on-background pairs that must keep 4.5:1. */
const TEXT_PAIRS: [fg: string, bg: string][] = [
  ['--cb-text', '--cb-bg'],
  ['--cb-text', '--cb-bg-2'],
  ['--cb-text-muted', '--cb-bg'],
  ['--cb-text-muted', '--cb-bg-2'],
  ['--cb-link', '--cb-bg'],
  ['--cb-warn', '--cb-bg'],
  ['--cb-danger', '--cb-bg'],
  ['--cb-info', '--cb-bg'],
  ['--cb-text-muted', '--cb-bg-alt'],
  ['--cb-link', '--cb-bg-alt'],
  ['--cb-link', '--cb-bg-3'],
  ['--cb-link', '--cb-bg-2'],
  ['--cb-accent', '--cb-accent-soft'],
  ['--cb-on-accent', '--cb-accent'],
  ['--cb-on-action', '--cb-action'],
  ['--cb-on-action', '--cb-action-hover'],
  ['--cb-on-band', '--cb-band'],
  ['--cb-theme-lab', '--cb-bg'],
]

/** Shapes that carry a picture, a control or a line of the art: 3:1 (WCAG 2.2, non-text contrast). */
const SHAPE_PAIRS: [fg: string, bg: string][] = [
  ['--cb-input-border', '--cb-bg'],
  ['--cb-rex-deep', '--cb-bg-2'],
  ['--cb-rex-pale', '--cb-bg-2'],
  ['--cb-crown', '--cb-bg-2'],
  ['--cb-helix-2', '--cb-bg'],
  ['--cb-helix-3', '--cb-bg'],
]

/** Light mode only: in the dark these are quiet texture behind something brighter. */
const LIGHT_SHAPE_PAIRS: [fg: string, bg: string][] = [
  ['--cb-helix-1', '--cb-bg'],
  ['--cb-accent-line', '--cb-bg-alt'],
  ['--cb-idle', '--cb-bg-alt'],
]

interface CvdResult {
  scheme: string
  distances: { group: string; a: string; b: string; vision: string; deltaE: number }[]
  contrasts: { fg: string; bg: string; ratio: number; min: number; colours: [string, string] }[]
}

function seenAs(c: Rgba, vision: (typeof VISIONS)[number]): Rgba {
  return vision === 'normal' ? c : simulate(c, vision)
}

/** Colour difference of every pair in a group, under each kind of vision. */
function groupDistances(group: string, shown: readonly { label: string; colour: Rgba }[]): CvdResult['distances'] {
  const out: CvdResult['distances'] = []
  for (const [i, a] of shown.entries()) {
    for (const b of shown.slice(i + 1)) {
      for (const vision of VISIONS) {
        const deltaE = deltaE2000(toLab(seenAs(a.colour, vision)), toLab(seenAs(b.colour, vision)))
        out.push({ group, a: a.label, b: b.label, vision, deltaE })
      }
    }
  }
  return out
}

/** The colour pairs of shapes and lines in one scheme. */
const shapePairs = (scheme: string): typeof SHAPE_PAIRS =>
  scheme === 'light' ? [...SHAPE_PAIRS, ...LIGHT_SHAPE_PAIRS] : SHAPE_PAIRS

/** Every measurement for one scheme; translucent colours are painted over --cb-bg first. */
function measure(scheme: string, vars: ReadonlyMap<string, string>): CvdResult {
  const page = over(resolveColour('--cb-bg', vars), { r: 1, g: 1, b: 1, a: 1 })
  const solid = (token: string, under: Rgba = page): Rgba => over(resolveColour(token, vars), under)
  const distances: CvdResult['distances'] = []
  const contrasts: CvdResult['contrasts'] = []
  const pair = (fg: string, bg: string, min = MIN_CONTRAST): void => {
    const b = solid(bg)
    const f = solid(fg, b)
    contrasts.push({ fg, bg, ratio: contrast(f, b), min, colours: [toHex(f), toHex(b)] })
  }
  for (const g of GROUPS) {
    const shown = g.members.map(([label, fg, bg]) => {
      pair(fg, bg)
      return { label, colour: solid(fg, solid(bg)) }
    })
    distances.push(...groupDistances(g.name, shown))
  }
  for (const [fg, bg] of TEXT_PAIRS) {
    pair(fg, bg)
  }
  for (const [fg, bg] of shapePairs(scheme)) {
    pair(fg, bg, MIN_SHAPE_CONTRAST)
  }
  return { scheme, distances, contrasts }
}

if (process.argv[1] === import.meta.filename) {
  const css = readFileSync(join(import.meta.dirname, '../.vitepress/theme/tokens.css'), 'utf8')
  const { light, dark } = schemeVars(css)
  const results = [measure('light', light), measure('dark', dark)]
  const { waivers } = JSON.parse(readFileSync(join(import.meta.dirname, 'cvd-waivers.json'), 'utf8')) as {
    waivers: { pair: string; reason: string }[]
  }
  const usedWaivers = new Set<string>()
  const problems: string[] = []
  const waived: string[] = []
  for (const r of results) {
    for (const d of r.distances.filter((x) => x.deltaE < MIN_DELTA_E)) {
      const key = `${r.scheme}:${d.a}/${d.b}`
      const line = `${r.scheme}: ${d.group} ${d.a} vs ${d.b} under ${d.vision}: ΔE2000 ${d.deltaE.toFixed(1)} < ${String(MIN_DELTA_E)}`
      if (waivers.some((w) => w.pair === key)) {
        usedWaivers.add(key)
        waived.push(line)
      } else {
        problems.push(line)
      }
    }
    for (const c of r.contrasts.filter((x) => x.ratio < x.min)) {
      problems.push(
        `${r.scheme}: ${c.fg} on ${c.bg} (${c.colours.join(' on ')}) is ${c.ratio.toFixed(2)}:1 < ${String(c.min)}:1`,
      )
    }
  }
  for (const w of waivers.filter((x) => !usedWaivers.has(x.pair))) {
    problems.push(`waiver ${w.pair} no longer needed: remove it from checks/cvd-waivers.json`)
  }
  const badges: { file: string; badge: string }[] = []
  if (existsSync(DIST)) {
    const pages = [
      ...walk(DIST).map((f) => [f, join(DIST, f)] as const),
      ...(existsSync(HOME_DIST) ? walkRoot().map((f) => [`root/${f}`, join(HOME_DIST, f)] as const) : []),
    ].filter(([f]) => f.endsWith('.html'))
    for (const [f, path] of pages) {
      for (const badge of textlessBadges(readFileSync(path, 'utf8'))) {
        badges.push({ file: f, badge })
        problems.push(`${f}: badge with no text, colour is its only meaning: ${badge}`)
      }
    }
  } else {
    console.log('cvd: no .vitepress/dist, badge scan skipped (run npm run build first)')
  }
  const worst = results
    .flatMap((r) => r.distances.map((d) => ({ ...d, scheme: r.scheme })))
    .toSorted((a, b) => a.deltaE - b.deltaE)
  const file = writeReport('cvd.json', {
    minDeltaE: MIN_DELTA_E,
    minContrast: MIN_CONTRAST,
    results,
    badges,
    waived,
    problems,
  })
  console.log(
    `cvd: ${String(worst.length)} colour pairs x vision, ${String(results.reduce((n, r) => n + r.contrasts.length, 0))} contrast pairs, ${String(badges.length)} text-less badges, ${String(waived.length)} waived, ${String(problems.length)} problems. Report: ${file}`,
  )
  for (const w of worst.slice(0, 5)) {
    console.log(`  closest: ${w.scheme} ${w.group} ${w.a}/${w.b} ${w.vision} ΔE ${w.deltaE.toFixed(1)}`)
  }
  for (const p of waived) {
    console.log(`  waived: ${p}`)
  }
  for (const p of problems) {
    console.log(`  ${p}`)
  }
  process.exit(problems.length > 0 ? 1 : 0)
}
