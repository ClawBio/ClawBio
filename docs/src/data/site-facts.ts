import { execFileSync } from 'node:child_process'
import benchmarks from '../../../bench_runs/leaderboard.json' with { type: 'json' }
import { everyone } from './contributors.ts'
import { fromGitHub, listFromGitHub, liveOr } from './github.ts'
import { formatCount } from '../components/shared/numbers.ts'
import { siteDate } from '../components/shared/text.ts'
import { totals } from './leaderboard.ts'
import type { BenchData } from './leaderboard.ts'
import { skills } from './skills.ts'
import { REPO } from '../site.ts'

const OWN = 'ClawBio/ClawBio'

const snapshot = { fetched: '2026-12-19', stars: 1175, forks: 293, contributors: 76 }

export const github = await liveOr<{ stars: number; forks: number; contributors: number }>(snapshot, async () => {
  const repo = await fromGitHub<{ stargazers_count: number; forks_count: number }>(OWN)
  const pulls = await listFromGitHub<{ merged_at: string | null; user: { login: string } | null }>(
    `${OWN}/pulls?state=closed`,
  )
  const authorsOfMergedPulls = pulls.flatMap(({ merged_at, user }) => (merged_at !== null && user ? [user.login] : []))
  return {
    stars: repo.stargazers_count,
    forks: repo.forks_count,
    contributors: new Set([...everyone.map(({ login }) => login), ...authorsOfMergedPulls]).size,
  }
})

const tests = execFileSync('git', ['grep', '-hE', String.raw`^\s*def test_`, '--', '*.py'], {
  cwd: REPO,
  encoding: 'utf8',
})

export const counts = {
  stars: formatCount(github.stars),
  forks: formatCount(github.forks),
  contributors: formatCount(github.contributors),
  skills: formatCount(skills.length),
  demo: formatCount(skills.filter((skill) => skill.has_demo).length),
  cli: formatCount(skills.filter((skill) => skill.has_script).length),
  tests: formatCount(tests.trim().split('\n').length),
}

export const bench = benchmarks as BenchData
export const passing = totals(bench)
export const benchRows = bench.rows.length
export const benchDate = siteDate(bench.date)
