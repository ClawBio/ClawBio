// The live numbers the landing page's Markdown (home/index.md) shows: GitHub stars, forks and
// contributors, the skill and test counts, and the benchmark totals, all read at build time.
import { siteDate } from './dates.ts'
import { data as bench } from './leaderboard.data.ts'
import { totals } from './leaderboard.ts'
import { data as live } from './site-facts.data.ts'
import { formatCount } from './site-facts.ts'
import facts from '../generated/facts.json' with { type: 'json' }

export { default as facts } from '../generated/facts.json' with { type: 'json' }

/** How many skills home/index.md shows as cards (keep in step with its .skill-card list); the rest are counted in "+ N more skills". */
export const SHOWCASE_COUNT = 5

export const n = {
  stars: formatCount(live.stars),
  forks: formatCount(live.forks),
  contributors: formatCount(live.contributors),
  // The skill count every page shows: the generator's.
  skills: formatCount(facts.skillCount),
  demo: formatCount(live.demo),
  cli: formatCount(live.cli),
  tests: formatCount(live.tests),
  moreSkills: formatCount(facts.skillCount - SHOWCASE_COUNT),
}

export const passing = totals(bench)
export const benchRows = bench.rows.length

/** "26 Jul 2026" */
export const benchDate = siteDate(bench.date)
