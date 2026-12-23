// The benchmark leaderboard data (bench_runs/leaderboard.json) and its conversion from a
// clawbio_bench aggregate report.
import { readFileSync } from 'node:fs'
import { describe, expect, it } from 'vitest'
import {
  STATUS_LABEL,
  fromAggregate,
  percent,
  rowView,
  summaryText,
  tone,
  totals,
} from '../../.vitepress/data/leaderboard.ts'
import type { BenchData, BenchRow } from '../../.vitepress/data/leaderboard.ts'

const row = (over: Partial<BenchRow>): BenchRow => ({
  skill: 's',
  folder: 's',
  pass: 0,
  evaluated: 0,
  harnessErrors: 0,
  findings: [],
  status: 'clear',
  ...over,
})
const data: BenchData = {
  date: '2026-07-26',
  suite: '0.1.5',
  author: 'Bench Author',
  commit: 'abcdef0',
  baseline: { date: '2026-04-05', commit: '1234567', pass: 80, total: 140 },
  note: '',
  rows: [row({ skill: 'a', pass: 9, evaluated: 10 }), row({ skill: 'b', pass: 1, evaluated: 4 })],
}

describe('leaderboard figures', () => {
  it('formats pass rates to one decimal and guards an empty run', () => {
    expect(percent(161, 182)).toBe('88.5')
    expect(percent(0, 0)).toBe('0.0')
  })

  it('colours a rate by its band, and a harness error as muted', () => {
    expect(tone(row({ pass: 3, evaluated: 4 }))).toBe('accent')
    expect(tone(row({ pass: 1, evaluated: 2 }))).toBe('warn')
    expect(tone(row({ pass: 1, evaluated: 4 }))).toBe('danger')
    expect(tone(row({ evaluated: 0 }))).toBe('danger')
    expect(tone(row({ evaluated: 0, harnessErrors: 2 }))).toBe('muted')
  })

  it('shows a row as text, bar width and findings', () => {
    expect(rowView(row({ pass: 9, evaluated: 10, findings: ['x (2)'] }))).toStrictEqual({
      passText: '9 / 10',
      rateText: '90.0%',
      width: 90,
      tone: 'accent',
      findings: ['x (2)'],
    })
    expect(rowView(row({ evaluated: 0, harnessErrors: 3 }))).toMatchObject({
      passText: '0 / 0 (3 infra)',
      rateText: 'infra',
      width: 0,
      findings: ['none'],
    })
  })

  it('sums the rows and writes the summary sentence with the live skill count', () => {
    expect(totals(data)).toStrictEqual({ pass: 10, total: 14, rate: '71.4' })
    expect(summaryText(data, 111)).toBe(
      '2 of our 111 skills have been audited so far. They pass 71.4% of their tests, up from 57.1% at the first audit on 5 Apr 2026.',
    )
  })

  it('labels every status', () => {
    expect(Object.values(STATUS_LABEL)).toStrictEqual(['Clear', 'Watch', 'P1', 'P0', 'Infra', 'Regressed'])
  })

  it('keeps the committed leaderboard consistent with its rows', () => {
    const committed = JSON.parse(
      readFileSync(new URL('../../../bench_runs/leaderboard.json', import.meta.url), 'utf8'),
    ) as BenchData

    expect(committed.rows.length).toBeGreaterThan(0)

    for (const r of committed.rows) {
      expect(r.pass).toBeLessThanOrEqual(r.evaluated)
      expect(Object.keys(STATUS_LABEL)).toContain(r.status)
    }
  })
})

describe('fromAggregate', () => {
  it('builds rows from the harnesses: names, folders, status bands, worst findings, order', () => {
    const next = fromAggregate(
      {
        benchmark_suite_version: '0.2.0',
        date: '2026-08-01',
        clawbio_commit: '0123456789abcdef',
        harnesses: {
          'clawbio-finemapping': { evaluated: 10, pass_count: 10, pass_rate: 100 },
          'cvr-acmg-correctness': {
            evaluated: 10,
            pass_count: 6,
            pass_rate: 60,
            fail_categories: ['a', 'b', 'c', 'd'],
            categories: { a: 1, b: 3, c: 2, d: 5, ok: 9 },
          },
          'gwas-prs': { evaluated: 10, pass_count: 3, pass_rate: 30 },
          'nutrigx-advisor': { evaluated: 10, pass_count: 1, pass_rate: 10 },
          broken: { evaluated: 0, harness_errors: 4 },
        },
      },
      data,
    )

    expect(next).toMatchObject({
      date: '2026-08-01',
      suite: '0.2.0',
      commit: '0123456',
      author: 'Bench Author',
      note: '',
    })
    expect(next.baseline).toBe(data.baseline)
    expect(next.rows.map((r) => [r.skill, r.folder, r.status])).toStrictEqual([
      ['fine-mapping', 'fine-mapping', 'clear'],
      ['cvr-acmg-correctness', 'clinical-variant-reporter', 'watch'],
      ['gwas-prs', 'gwas-prs', 'p1'],
      ['nutrigx-advisor', 'nutrigx-advisor', 'p0'],
      ['broken', 'broken', 'infra'],
    ])
    expect(next.rows[1]?.findings).toStrictEqual(['d (5)', 'b (3)', 'c (2)'])
    expect(next.rows[4]?.findings).toStrictEqual(['harness_error (4)'])
  })

  it('fills unknown fields with placeholders', () => {
    const next = fromAggregate({ harnesses: { x: {} } }, data)

    expect(next).toMatchObject({ date: '?', suite: '?', commit: '?' })
    expect(next.rows[0]).toMatchObject({ pass: 0, evaluated: 0, harnessErrors: 0, status: 'p0' })
  })
})
