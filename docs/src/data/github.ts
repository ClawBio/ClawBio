import { siteDate } from '../components/shared/text.ts'

const PER_PAGE = 100

export async function fromGitHub<T>(path: string): Promise<T> {
  const token = process.env['GH_TOKEN'] ?? process.env['GITHUB_TOKEN']
  const answer = await fetch(`https://api.github.com/repos/${path}`, {
    headers: { accept: 'application/vnd.github+json', ...(token ? { authorization: `Bearer ${token}` } : {}) },
    signal: AbortSignal.timeout(15_000),
  })
  if (!answer.ok) {
    throw new Error(`GitHub answered ${String(answer.status)} for ${path}`)
  }
  return (await answer.json()) as T
}

export async function listFromGitHub<T>(path: string, page = 1): Promise<T[]> {
  const items = await fromGitHub<T[]>(
    `${path}${path.includes('?') ? '&' : '?'}per_page=${String(PER_PAGE)}&page=${String(page)}`,
  )
  return items.length < PER_PAGE ? items : [...items, ...(await listFromGitHub<T>(path, page + 1))]
}

export interface Dated {
  readonly fetched: string
}

export interface Sourced extends Dated {
  readonly source: string
}

export async function liveOr<T extends object>(snapshot: T & Dated, read: () => Promise<T>): Promise<T & Sourced> {
  if (process.env['SITE_LIVE_NUMBERS'] !== '0') {
    try {
      const live = await read()
      return {
        ...live,
        fetched: new Date().toISOString().slice(0, 10),
        source: 'GitHub API, read when the site was built',
      }
    } catch (error) {
      console.warn(`[github] ${String(error)}; using the snapshot of ${snapshot.fetched}`)
    }
  }
  return { ...snapshot, source: `snapshot of ${siteDate(snapshot.fetched)}` }
}
