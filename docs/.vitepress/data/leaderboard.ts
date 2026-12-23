// The public benchmark leaderboard: bench_runs/leaderboard.json, its derived figures, and the
// conversion from a clawbio_bench aggregate_report.json (docs/scripts/leaderboard.mts).
// clawbio.ai/benchmarks.html, the landing page and the docs' benchmarks page all read it.

import type { Leaderboard } from '../types.ts'
import { siteDate } from './dates.ts'

type Status = 'clear' | 'watch' | 'p1' | 'p0' | 'infra' | 'regressed'
type Tone = 'accent' | 'warn' | 'danger' | 'muted'

export interface BenchRow {
  /** Bench name as shown (clawbio-finemapping is shown as fine-mapping). */
  skill: string
  /** Folder under skills/ that the row links to. */
  folder: string
  pass: number
  evaluated: number
  harnessErrors: number
  /** Up to three worst failing categories, "name (count)" when count > 1. */
  findings: string[]
  status: Status
}

export interface BenchData {
  date: string
  suite: string
  author: string
  commit: string
  baseline: { date: string; commit: string; pass: number; total: number }
  /** What changed since the run before, in plain words, under the results; empty when nothing needs saying. */
  note: string
  rows: BenchRow[]
}

export const STATUS_LABEL: Record<Status, string> = {
  clear: 'Clear',
  watch: 'Watch',
  p1: 'P1',
  p0: 'P0',
  infra: 'Infra',
  regressed: 'Regressed',
}

/** One decimal, as clawbio_bench reports pass rates. */
export const percent = (pass: number, total: number): string =>
  total === 0 ? '0.0' : ((100 * pass) / total).toFixed(1)

const isInfra = (r: Pick<BenchRow, 'evaluated' | 'harnessErrors'>): boolean => r.evaluated === 0 && r.harnessErrors > 0

/** Colour of a row's rate: accent at 75% and up, warn from 50%, danger below, muted for a harness error. */
export function tone(r: Pick<BenchRow, 'pass' | 'evaluated' | 'harnessErrors'>): Tone {
  if (isInfra(r)) {
    return 'muted'
  }
  const rate = r.evaluated === 0 ? 0 : (100 * r.pass) / r.evaluated
  if (rate >= 75) {
    return 'accent'
  }
  return rate >= 50 ? 'warn' : 'danger'
}

interface RowView {
  passText: string
  rateText: string
  /** Bar width in percent (0 for a harness error). */
  width: number
  tone: Tone
  findings: string[]
}

export function rowView(r: BenchRow): RowView {
  const infra = isInfra(r)
  return {
    passText:
      r.evaluated > 0 ? `${String(r.pass)} / ${String(r.evaluated)}` : `0 / 0 (${String(r.harnessErrors)} infra)`,
    rateText: infra ? 'infra' : `${percent(r.pass, r.evaluated)}%`,
    width: infra ? 0 : Number(percent(r.pass, r.evaluated)),
    tone: tone(r),
    findings: r.findings.length > 0 ? r.findings : ['none'],
  }
}

export function totals(data: Pick<BenchData, 'rows'>): { pass: number; total: number; rate: string } {
  const pass = data.rows.reduce((n, r) => n + r.pass, 0)
  const total = data.rows.reduce((n, r) => n + r.evaluated, 0)
  return { pass, total, rate: percent(pass, total) }
}

/** The run in two short sentences: how much is audited, and how it compares with the first audit. */
export function summaryText(data: BenchData, skillCount: number): string {
  const b = data.baseline
  return `${String(data.rows.length)} of our ${String(skillCount)} skills have been audited so far. They pass ${totals(data).rate}% of their tests, up from ${percent(b.pass, b.total)}% at the first audit on ${siteDate(b.date)}.`
}

// ---------- from a clawbio_bench aggregate_report.json ----------

interface AggregateHarness {
  evaluated?: number
  pass_count?: number
  pass_rate?: number
  harness_errors?: number
  fail_categories?: string[]
  categories?: Record<string, number>
}

export interface AggregateReport {
  benchmark_suite_version?: string
  date?: string
  clawbio_commit?: string
  harnesses: Record<string, AggregateHarness>
}

/** Bench names whose skill folder differs from the name. */
const BENCH_FOLDER: Record<string, string> = {
  'clawbio-finemapping': 'fine-mapping',
  'cvr-variant-identity': 'clinical-variant-reporter',
  'cvr-acmg-correctness': 'clinical-variant-reporter',
}
const DISPLAY_NAME: Record<string, string> = { 'clawbio-finemapping': 'fine-mapping' }

/** A row's skill page in the docs (/docs/skills/<page>): its folder, unless the skill was renamed since. */
const skillPage = (folder: string): string => ({ 'nutrigx-advisor': 'nutrigx' })[folder] ?? folder

function status(rate: number, h: Required<Pick<AggregateHarness, 'evaluated' | 'harness_errors'>>): Status {
  if (h.evaluated === 0 && h.harness_errors > 0) {
    return 'infra'
  }
  if (rate >= 75) {
    return 'clear'
  }
  if (rate >= 50) {
    return 'watch'
  }
  return rate >= 25 ? 'p1' : 'p0'
}

function findings(h: AggregateHarness): string[] {
  const failing = new Set(h.fail_categories)
  return Object.entries(h.categories ?? {})
    .filter(([c, n]) => failing.has(c) && n > 0)
    .toSorted((a, b) => b[1] - a[1])
    .slice(0, 3)
    .map(([c, n]) => (n > 1 ? `${c} (${String(n)})` : c))
}

/** The leaderboard of one bench run: rows by pass rate (harness errors last), then name. */
export function fromAggregate(report: AggregateReport, previous: BenchData): BenchData {
  const rows = Object.entries(report.harnesses).map(([name, h]): BenchRow & { rate: number } => {
    const evaluated = h.evaluated ?? 0
    const harnessErrors = h.harness_errors ?? 0
    const rate = h.pass_rate ?? 0
    return {
      skill: DISPLAY_NAME[name] ?? name,
      folder: BENCH_FOLDER[name] ?? name,
      pass: h.pass_count ?? 0,
      evaluated,
      harnessErrors,
      findings: evaluated > 0 ? findings(h) : [`harness_error (${String(harnessErrors)})`],
      status: status(rate, { evaluated, harness_errors: harnessErrors }),
      rate: evaluated > 0 ? rate : -1,
    }
  })
  return {
    date: report.date ?? '?',
    suite: report.benchmark_suite_version ?? '?',
    author: previous.author,
    commit: (report.clawbio_commit ?? '?').slice(0, 7),
    baseline: previous.baseline,
    note: '',
    rows: rows
      .toSorted((a, b) => b.rate - a.rate || a.skill.localeCompare(b.skill))
      .map(({ rate: _rate, ...row }) => row),
  }
}

/** Every ISO date (2026-07-26) in a text as the site writes dates: "26 Jul 2026". */
const siteDates = (text: string): string => text.replaceAll(/\b\d{4}-\d{2}-\d{2}\b/gu, siteDate)

/** The run as the benchmarks page shows it: its facts, headline and summary, and a row per skill. */
// fallow-ignore-next-line unused-export -- used by home/benchmarks/index.md, which fallow does not read
export function leaderboardView(data: BenchData, skillCount: number): Leaderboard {
  const sum = totals(data)
  const suite = 'https://github.com/biostochastics/clawbio_bench'
  const commit = `https://github.com/ClawBio/ClawBio/commit/${data.commit}`
  return {
    meta: [
      { label: 'Last Run', value: siteDates(data.date), href: '' },
      { label: 'Bench', value: `clawbio_bench v${data.suite}`, href: suite },
      { label: 'Bench Author', value: data.author, href: '' },
      { label: 'ClawBio Commit', value: data.commit, href: commit },
    ],
    headline: `${String(sum.pass)} / ${String(sum.total)} tests passing (${sum.rate}%)`,
    summary: summaryText(data, skillCount),
    rows: data.rows.map((r) => {
      const view = rowView(r)
      // Two statuses have no pill of their own: they take another's.
      const pill = { infra: 'p0', regressed: 'watch' }[r.status as string] ?? r.status
      return {
        skill: r.skill,
        page: skillPage(r.folder),
        pass: view.passText,
        rate: view.rateText,
        findings: view.findings,
        status: STATUS_LABEL[r.status],
        tone: pill,
      }
    }),
  }
}
