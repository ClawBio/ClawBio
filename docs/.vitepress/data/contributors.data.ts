// Build-time list of ClawBio's GitHub contributors for community/contributors.md.
// Reads the GitHub REST API (GH_TOKEN or GITHUB_TOKEN raises the rate limit) and falls back to the
// committed snapshot in contributors.json when the API is offline, rate-limited or slow, or when
// SITE_LIVE_NUMBERS=0 asks for a reproducible build.
import { readFileSync } from 'node:fs'
import { defineLoader } from 'vitepress'
import { siteDate } from './dates.ts'

export interface Contributor {
  login: string
  avatar_url: string
  html_url: string
  contributions: number
}

interface ContributorData {
  contributors: Contributor[]
  /** Where the list came from: the live API or the snapshot. */
  source: string
}

interface ApiContributor extends Contributor {
  type: string
}

const API = 'https://api.github.com/repos/ClawBio/ClawBio/contributors?per_page=100&anon=0'

const trim = (list: ApiContributor[]): Contributor[] =>
  list
    .filter((c) => c.type === 'User')
    .map(({ login, avatar_url, html_url, contributions }) => ({
      login,
      avatar_url: avatar_url.replace(/\?.*$/u, ''),
      html_url,
      contributions,
    }))

function snapshot(reason: string): ContributorData {
  const file = new URL('contributors.json', import.meta.url)
  const data = JSON.parse(readFileSync(file, 'utf8')) as { contributors: Contributor[]; fetched: string }
  console.warn(`[contributors] ${reason}; using the snapshot from ${data.fetched}`)
  return { contributors: data.contributors, source: `snapshot of ${siteDate(data.fetched)}` }
}

function requestHeaders(): Record<string, string> {
  const token = process.env['GH_TOKEN'] ?? process.env['GITHUB_TOKEN']
  const headers: Record<string, string> = { Accept: 'application/vnd.github+json', 'User-Agent': 'clawbio-docs' }
  if (token) {
    headers['Authorization'] = `Bearer ${token}`
  }
  return headers
}

async function fetchAll(): Promise<ContributorData> {
  const headers = requestHeaders()
  // Three pages of 100 in parallel; empty pages past the end cost nothing.
  const responses = await Promise.all(
    [1, 2, 3].map((page) => fetch(`${API}&page=${String(page)}`, { headers, signal: AbortSignal.timeout(10_000) })),
  )
  const failed = responses.find((r) => !r.ok)
  if (failed) {
    return snapshot(`GitHub API answered ${String(failed.status)}`)
  }
  const pages = await Promise.all(responses.map(async (r) => (await r.json()) as ApiContributor[]))
  const all = pages.flat()
  const contributors = trim(all)
  if (contributors.length === 0) {
    return snapshot('GitHub API returned no contributors')
  }
  return { contributors, source: 'GitHub API at build time' }
}

declare const data: ContributorData
export { data }

export default defineLoader({
  async load(): Promise<ContributorData> {
    if (process.env['SITE_LIVE_NUMBERS'] === '0') {
      return snapshot('SITE_LIVE_NUMBERS=0')
    }
    try {
      return await fetchAll()
    } catch (error) {
      return snapshot(`GitHub API unreachable (${(error as Error).message})`)
    }
  },
})
