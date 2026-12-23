// The benchmark run as its page shows it (leaderboardView): the committed run, whatever its results are.
import { readFileSync } from 'node:fs'
import { join } from 'node:path'
import { describe, expect, it } from 'vitest'
import { leaderboardView } from '../../.vitepress/data/leaderboard.ts'
import type { BenchData } from '../../.vitepress/data/leaderboard.ts'

const file = join(import.meta.dirname, '../../../bench_runs/leaderboard.json')
const run = JSON.parse(readFileSync(file, 'utf8')) as BenchData

describe("the benchmark page's view of a run", () => {
  const view = leaderboardView({ ...run, date: '2026-09-26' }, 112)

  it('names the run, with its date as the site writes dates', () => {
    expect(view.meta[0]).toStrictEqual({ label: 'Last Run', value: '26 Sep 2026', href: '' })
    expect(view.headline).toMatch(/^\d+ \/ \d+ tests passing \(\d+\.\d%\)$/u)
  })

  it('has a row for each skill, with a page and a label', () => {
    expect(view.rows.map((r) => r.skill)).toStrictEqual(run.rows.map((r) => r.skill))
    expect(view.rows.map((r) => r.page)).not.toContain('')
    expect(view.rows.map((r) => r.status)).not.toContain('')
  })

  it('gives the statuses without a pill of their own another one', () => {
    const [first] = run.rows
    const tones = ['infra', 'regressed', 'clear'].map(
      (status) => leaderboardView({ ...run, rows: [{ ...first, status }] } as BenchData, 112).rows[0]?.tone,
    )

    expect(tones).toStrictEqual(['p0', 'watch', 'clear'])
  })
})
