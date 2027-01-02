import contributors from './contributors.json' with { type: 'json' }
import type { Person } from '../components/shared/cards.ts'
import { listFromGitHub, liveOr } from './github.ts'

interface Contributor {
  readonly login: string
  readonly avatar_url: string
  readonly html_url: string
  readonly contributions: number
}

export const ROLES: Readonly<Record<string, string>> = {
  manuelcorpas: 'Lead maintainer',
  camlloyd: 'Second maintainer',
  'jaymoore-research': 'Repository admin',
}

const AI_AGENT_ACCOUNTS = new Set(['claude', 'cursoragent'])

export const { contributors: everyone, source } = await liveOr<{ contributors: Contributor[] }>(
  contributors,
  async () => {
    const all = await listFromGitHub<Contributor & { type: string }>('ClawBio/ClawBio/contributors')
    return { contributors: all.filter(({ type }) => type === 'User') }
  },
)

export const people: Person[] = everyone
  .filter(({ login }) => !AI_AGENT_ACCOUNTS.has(login))
  .map(({ login, html_url: url, contributions: commits }) => ({
    login,
    url,
    commits,
    role: ROLES[login],
  }))
