import { readFileSync } from 'node:fs'
import { describe, expect, it } from 'vitest'
import { fromAggregate, percent, totals } from '../../src/data/leaderboard.ts'
import type { BenchData, BenchRow } from '../../src/data/leaderboard.ts'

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
  overall: 'PASS',
  note: '',
  rows: [row({ skill: 'a', pass: 9, evaluated: 10 }), row({ skill: 'b', pass: 1, evaluated: 4 })],
}

describe('leaderboard figures', () => {
  it('formats pass rates to one decimal and guards an empty run', () => {
    expect(percent(161, 182)).toBe('88.5')
    expect(percent(0, 0)).toBe('0.0')
  })

  it('sums the rows', () => {
    expect(totals(data)).toStrictEqual({ pass: 10, total: 14, rate: '71.4' })
  })

  it('keeps the committed leaderboard consistent with its rows', () => {
    const committed = JSON.parse(
      readFileSync(new URL('../../../bench_runs/leaderboard.json', import.meta.url), 'utf8'),
    ) as BenchData

    expect(committed.rows.length).toBeGreaterThan(0)

    for (const r of committed.rows) {
      expect(r.pass).toBeLessThanOrEqual(r.evaluated)
      expect(['clear', 'watch', 'p1', 'p0', 'infra', 'regressed']).toContain(r.status)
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
          'gwas-prs': { evaluated: 10, pass_count: 3, pass_rate: 30, fail_categories: ['a'], categories: { a: 1 } },
          'equity-scorer': { evaluated: 20, pass_count: 6, pass_rate: 30 },
          'nutrigx-advisor': { evaluated: 10, pass_count: 1, pass_rate: 10 },
          broken: { evaluated: 0, harness_errors: 4 },
        },
        overall: { pass: false },
      },
      data,
    )

    expect(next).toMatchObject({
      date: '2026-08-01',
      suite: '0.2.0',
      commit: '0123456',
      author: 'Bench Author',
      overall: 'FAIL',
      note: '',
    })
    expect(next.baseline).toBe(data.baseline)
    expect(next.rows.map((r) => [r.skill, r.folder, r.status])).toStrictEqual([
      ['fine-mapping', 'fine-mapping', 'clear'],
      ['cvr-acmg-correctness', 'clinical-variant-reporter', 'watch'],
      ['equity-scorer', 'equity-scorer', 'p1'],
      ['gwas-prs', 'gwas-prs', 'p1'],
      ['nutrigx-advisor', 'nutrigx-advisor', 'p0'],
      ['broken', 'broken', 'infra'],
    ])
    expect(next.rows[1]?.findings).toStrictEqual(['d (5)', 'b (3)', 'c (2)'])
    expect(next.rows[3]?.findings).toStrictEqual(['a'])
    expect(next.rows[5]?.findings).toStrictEqual(['harness_error (4)'])
  })

  it('fills unknown fields with placeholders', () => {
    const next = fromAggregate({ harnesses: { x: {} } }, data)

    expect(next).toMatchObject({ date: '?', suite: '?', commit: '?' })
    expect(next.rows[0]).toMatchObject({ pass: 0, evaluated: 0, harnessErrors: 0, status: 'p0' })
  })

  it('says PASS only when the suite does', () => {
    expect(fromAggregate({ harnesses: {}, overall: { pass: true } }, data).overall).toBe('PASS')
    expect(fromAggregate({ harnesses: {} }, data).overall).toBe('FAIL')
  })
})
