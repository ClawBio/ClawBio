// Build-time live numbers for the root pages (site-facts.ts): counts from skills/catalog.json and
// the tracked Python tests, stars, forks and contributors from the GitHub API. When the API is
// unreachable, or SITE_LIVE_NUMBERS=0 asks for a reproducible build (CI's audits and screenshots),
// the GitHub numbers come from the committed snapshot in github-stats.json.
import { execFileSync } from 'node:child_process'
import { readFileSync } from 'node:fs'
import { defineLoader } from 'vitepress'
import { catalogFacts, countTests, githubFacts } from './site-facts.ts'
import type { GithubFacts, SiteFacts } from './site-facts.ts'

const REPO = new URL('../../../', import.meta.url)

function snapshot(reason: string): GithubFacts & { githubSource: string; githubDate: string } {
  const s = JSON.parse(readFileSync(new URL('github-stats.json', import.meta.url), 'utf8')) as GithubFacts & {
    fetched: string
  }
  console.warn(`[site-facts] ${reason}; using the GitHub snapshot of ${s.fetched}`)
  return {
    stars: s.stars,
    forks: s.forks,
    contributors: s.contributors,
    githubSource: `snapshot of ${s.fetched}`,
    githubDate: s.fetched,
  }
}

const token = (): string | undefined => process.env['GH_TOKEN'] ?? process.env['GITHUB_TOKEN']

async function github(): Promise<GithubFacts & { githubSource: string; githubDate: string }> {
  if (process.env['SITE_LIVE_NUMBERS'] === '0') {
    return snapshot('SITE_LIVE_NUMBERS=0')
  }
  try {
    return {
      ...(await githubFacts(fetch, token())),
      githubSource: 'api',
      githubDate: new Date().toISOString().slice(0, 10),
    }
  } catch (error) {
    return snapshot(error instanceof Error ? error.message : String(error))
  }
}

function tests(): number {
  const files = execFileSync('git', ['ls-files', '-z', '*.py'], { cwd: REPO, encoding: 'utf8' }).split('\0')
  return countTests(files.filter(Boolean).map((f) => readFileSync(new URL(f, REPO), 'utf8')))
}

export declare const data: SiteFacts

export default defineLoader({
  async load(): Promise<SiteFacts> {
    const catalog = JSON.parse(readFileSync(new URL('skills/catalog.json', REPO), 'utf8')) as {
      skills: { has_demo?: boolean; has_script?: boolean }[]
    }
    return { ...catalogFacts(catalog.skills), tests: tests(), ...(await github()) }
  },
})
