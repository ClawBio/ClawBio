import { siteDate } from '../components/shared/text.ts'
import { percent } from './leaderboard.ts'
import type { BenchRow } from './leaderboard.ts'
import { bench, passing } from './site-facts.ts'
import type { ListItem } from '../components/list/data-list.ts'
import { SITE } from '../site.ts'

const { baseline } = bench
export const firstAudit = {
  ...baseline,
  date: siteDate(baseline.date),
  isoDate: baseline.date,
  rate: percent(baseline.pass, baseline.total),
}

export const headline = `${String(passing.pass)} / ${String(passing.total)} tests passing (${passing.rate}%)`
export const note = bench.note === '' ? 'Every skill of this run is in the list' : bench.note.replace(/\.$/u, '')
export const meta = [
  { title: bench.date, details: 'Last Run' },
  {
    title: `clawbio_bench v${bench.suite}`,
    details: 'Bench',
    link: 'https://github.com/biostochastics/clawbio_bench',
  },
  { title: bench.author, details: 'Bench Author' },
  {
    title: bench.commit,
    details: 'ClawBio Commit',
    link: `https://github.com/ClawBio/ClawBio/commit/${bench.commit}`,
  },
]

const BADGE: Record<BenchRow['status'], NonNullable<ListItem['badge']>> = {
  clear: { text: 'Clear', type: 'tip' },
  watch: { text: 'Watch', type: 'warning' },
  p1: { text: 'P1', type: 'info' },
  p0: { text: 'P0', type: 'danger' },
  infra: { text: 'Infra', type: 'danger' },
  regressed: { text: 'Regressed', type: 'warning' },
}

const PAGE_OF: Readonly<Record<string, string>> = { 'nutrigx-advisor': 'nutrigx' }

export const benchItems = bench.rows.map(
  ({ folder, skill, pass, evaluated, harnessErrors, findings, status }, n): ListItem => {
    const page = PAGE_OF[folder] ?? folder
    const badge = BADGE[status]
    return {
      id: bench.rows.findIndex((row) => row.folder === folder) === n ? page : `${page}-${String(n)}`,
      title: skill,
      link: `/docs/skills/${page}`,
      badge,
      tags: findings.length > 0 ? findings : ['none'],
      cells: {
        pass: evaluated > 0 ? `${String(pass)} / ${String(evaluated)}` : `0 / 0 (${String(harnessErrors)} infra)`,
        rate: evaluated > 0 ? `${percent(pass, evaluated)}%` : 'infra',
      },
      facets: { status: badge.text },
    }
  },
)

export const tests = bench.rows.map(({ skill, pass, evaluated }) => ({ name: skill, pass, total: evaluated }))

const columns = [
  { key: 'title', label: 'Skill' },
  { key: 'pass', label: 'Pass / Total', numeric: true },
  { key: 'rate', label: 'Rate', numeric: true },
  { key: 'tags', label: 'Worst Findings' },
  { key: 'badge', label: 'Status' },
]
export const benchLabels = {
  filter: 'Filter benchmark results',
  search: 'Search skills',
  placeholder: 'Skill or finding…',
  reset: 'Reset',
  count: '{shown} of {total} skills benchmarked',
  list: 'Benchmark results per skill',
  tags: 'Findings:',
}
export const testLabels = {
  summary: headline,
  passed: 'Test passed',
  failed: 'Test failed',
  list: benchLabels.list,
  replay: 'Replay',
}
const statuses = [...new Set(bench.rows.map(({ status }) => BADGE[status].text))]
export const benchView = {
  id: 'bench',
  columns,
  filters: [
    { key: 'status', label: 'Status', all: 'All statuses', options: statuses.map((v) => ({ value: v, label: v })) },
  ],
}

export const dataset = {
  '@context': 'https://schema.org',
  '@type': 'Dataset',
  name: 'ClawBio Benchmark Leaderboard',
  description:
    'Public scientific-correctness leaderboard for ClawBio bioinformatics skills, audited by an independent third-party benchmark suite.',
  url: `${SITE}/benchmarks/`,
  creator: { '@type': 'Organization', name: 'ClawBio', url: SITE },
  license: 'https://opensource.org/licenses/MIT',
  isAccessibleForFree: true,
  dateModified: bench.date,
  keywords:
    'bioinformatics, benchmark, scientific-correctness, AI-agents, genomics, equity-scorer, fine-mapping, pharmgx, nutrigx, clawbio_bench',
}
