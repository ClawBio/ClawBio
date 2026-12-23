// The live numbers of clawbio.ai (stars, forks, contributors, skill, demo, CLI and test counts),
// each from its one source. site-facts.data.ts loads them at build time; img/build_stats_hero.py
// counts the same way in Python (scripts/build_site.py).

export interface GithubFacts {
  stars: number
  forks: number
  contributors: number
}

export interface SiteFacts extends GithubFacts {
  skills: number
  demo: number
  cli: number
  tests: number
  /** Where the GitHub numbers came from: the API, or the snapshot and why. */
  githubSource: string
  /** The day the GitHub numbers were read (YYYY-MM-DD): the build's, or the snapshot's. */
  githubDate: string
}

interface CatalogFlags {
  has_demo?: boolean
  has_script?: boolean
}

/** Skill, demo and CLI counts from skills/catalog.json. */
export function catalogFacts(skills: readonly CatalogFlags[]): Pick<SiteFacts, 'skills' | 'demo' | 'cli'> {
  return {
    skills: skills.length,
    demo: skills.filter((s) => s.has_demo === true).length,
    cli: skills.filter((s) => s.has_script === true).length,
  }
}

const TEST_DEF = /^\s*def test_/gmu

/** pytest test functions in the given Python sources. */
export const countTests = (sources: readonly string[]): number =>
  sources.reduce((n, text) => n + [...text.matchAll(TEST_DEF)].length, 0)

/** 1,234 */
export const formatCount = (n: number): string => n.toLocaleString('en-US')

const API = 'https://api.github.com/repos/ClawBio/ClawBio'
/** Past this many pages of 100 the count stops growing; it bounds a broken pagination. */
const MAX_PAGES = 40

type Fetch = (url: string, init: RequestInit) => Promise<Response>

async function getJson(fetchImpl: Fetch, url: string, headers: Record<string, string>): Promise<unknown> {
  const res = await fetchImpl(url, { headers, signal: AbortSignal.timeout(15_000) })
  if (!res.ok) {
    throw new Error(`GitHub API answered ${String(res.status)} for ${url}`)
  }
  return res.json()
}

/** Every page of a list endpoint from `page` on, until a short page (one request at a time). */
async function allPages<T>(fetchImpl: Fetch, url: string, headers: Record<string, string>, page = 1): Promise<T[]> {
  const batch = (await getJson(fetchImpl, `${url}&page=${String(page)}`, headers)) as T[]
  if (batch.length < 100 || page >= MAX_PAGES) {
    return batch
  }
  return [...batch, ...(await allPages<T>(fetchImpl, url, headers, page + 1))]
}

/**
 * Stars and forks of ClawBio/ClawBio, and its contributors: the contributors API misses anyone
 * without an attributed commit, so it is joined with the authors of merged pull requests.
 */
export async function githubFacts(fetchImpl: Fetch, token?: string): Promise<GithubFacts> {
  const headers: Record<string, string> = { Accept: 'application/vnd.github+json', 'User-Agent': 'clawbio-site' }
  if (token) {
    headers['Authorization'] = `Bearer ${token}`
  }
  const repo = (await getJson(fetchImpl, API, headers)) as { stargazers_count: number; forks_count: number }
  const committers = await allPages<{ login: string }>(fetchImpl, `${API}/contributors?per_page=100`, headers)
  const pulls = await allPages<{ merged_at: string | null; user: { login: string } | null }>(
    fetchImpl,
    `${API}/pulls?state=closed&per_page=100`,
    headers,
  )
  const logins = new Set([
    ...committers.map((c) => c.login),
    ...pulls.filter((p) => p.merged_at !== null && p.user !== null).map((p) => p.user?.login ?? ''),
  ])
  return { stars: repo.stargazers_count, forks: repo.forks_count, contributors: logins.size }
}
