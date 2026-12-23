// Build-time benchmark leaderboard (bench_runs/leaderboard.json) for the root pages.
import { readFileSync } from 'node:fs'
import { defineLoader } from 'vitepress'
import type { BenchData } from './leaderboard.ts'

export declare const data: BenchData

export default defineLoader({
  load(): BenchData {
    return JSON.parse(
      readFileSync(new URL('../../../bench_runs/leaderboard.json', import.meta.url), 'utf8'),
    ) as BenchData
  },
})
