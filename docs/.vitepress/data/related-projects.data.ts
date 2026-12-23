// Build-time numbers for /docs/community/related-projects: each project's stars and forks from the
// GitHub API. The words (descriptions, checklists) are in the page's Markdown; only the numbers are
// here. The committed snapshot (related-projects.json, March 2026) stands in when the API is
// unreachable, or when SITE_LIVE_NUMBERS=0 asks for a reproducible build (CI's audits and screenshots).
import { readFileSync } from 'node:fs'
import { defineLoader } from 'vitepress'

export interface RepoNumbers {
  stars: number
  forks: number
}

interface Snapshot {
  fetched: string
  numbers: Record<string, RepoNumbers>
}

export interface RelatedProjects {
  source: string
  numbers: Record<string, RepoNumbers>
}

const snapshot = JSON.parse(readFileSync(new URL('related-projects.json', import.meta.url), 'utf8')) as Snapshot

async function live(repo: string): Promise<[string, RepoNumbers]> {
  const token = process.env['GH_TOKEN'] ?? process.env['GITHUB_TOKEN']
  const res = await fetch(`https://api.github.com/repos/${repo}`, {
    headers: { accept: 'application/vnd.github+json', ...(token ? { authorization: `Bearer ${token}` } : {}) },
    signal: AbortSignal.timeout(5000),
  })
  if (!res.ok) {
    throw new Error(`${repo}: HTTP ${String(res.status)}`)
  }
  const r = (await res.json()) as { stargazers_count: number; forks_count: number }
  return [repo, { stars: r.stargazers_count, forks: r.forks_count }]
}

export declare const data: RelatedProjects

const fromSnapshot = (): RelatedProjects => ({ source: `snapshot of ${snapshot.fetched}`, numbers: snapshot.numbers })

export default defineLoader({
  async load(): Promise<RelatedProjects> {
    if (process.env['SITE_LIVE_NUMBERS'] === '0') {
      return fromSnapshot()
    }
    try {
      const entries = await Promise.all(
        Object.keys(snapshot.numbers).map(async (repo) => {
          const numbers = await live(repo)
          return numbers
        }),
      )
      return { source: 'GitHub API, read when the site was built', numbers: Object.fromEntries(entries) }
    } catch (error) {
      console.warn(`[related-projects] ${error instanceof Error ? error.message : String(error)}; using the snapshot`)
      return fromSnapshot()
    }
  },
})
