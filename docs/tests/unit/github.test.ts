import { readFileSync } from 'node:fs'
import { join } from 'node:path'
import { afterEach, describe, expect, it, vi } from 'vitest'
import { ROLES, people } from '../../src/data/contributors.ts'
import { fromGitHub, listFromGitHub, liveOr } from '../../src/data/github.ts'
import { formatCount } from '../../src/components/shared/numbers.ts'
import { counts } from '../../src/data/site-facts.ts'
import { REPO } from '../../src/site.ts'

type Fetch = (url: string, init: RequestInit) => Promise<Response>
function answers(...bodies: object[]): ReturnType<typeof vi.fn<Fetch>> {
  const fake = vi.fn<Fetch>(async () => Promise.resolve(Response.json(bodies.shift())))
  vi.stubGlobal('fetch', fake)
  return fake
}

const snapshot = { stars: 1, fetched: '2026-07-26' }

const read = async (): Promise<{ stars: number }> => fromGitHub('a/b')

describe('gitHub', () => {
  afterEach(() => {
    vi.unstubAllGlobals()
    vi.unstubAllEnvs()
    vi.restoreAllMocks()
    vi.resetModules()
  })

  it('gets the token when there is one', async () => {
    expect.hasAssertions()

    const fake = answers({}, {})
    vi.stubEnv('GITHUB_TOKEN', '')
    vi.stubEnv('GH_TOKEN', '')
    await fromGitHub('a/b')
    vi.stubEnv('GH_TOKEN', 'secret')
    await fromGitHub('a/b')

    expect(fake.mock.calls.map(([, { headers }]) => new Headers(headers).get('authorization'))).toStrictEqual([
      null,
      'Bearer secret',
    ])
  })

  it('gives a whole list, page after page', async () => {
    expect.hasAssertions()

    const fake = answers(
      Array.from({ length: 100 }, () => 'a'),
      ['b'],
    )

    await expect(listFromGitHub('a/b/pulls?state=closed')).resolves.toHaveLength(101)
    expect(fake.mock.calls[1]?.[0]).toBe('https://api.github.com/repos/a/b/pulls?state=closed&per_page=100&page=2')
  })

  it('counts anyone with an attributed commit or a merged pull request once', async () => {
    expect.hasAssertions()

    vi.stubEnv('SITE_LIVE_NUMBERS', '1')
    const page = 'https://github.com/'
    answers(
      [
        { login: 'manuelcorpas', type: 'User', contributions: 900, html_url: page, avatar_url: '' },
        { login: 'a-bot', type: 'Bot', contributions: 3, html_url: page, avatar_url: '' },
      ],
      { stargazers_count: 1175, forks_count: 293 },
      [
        { merged_at: '2026-01-01', user: { login: 'manuelcorpas' } },
        { merged_at: '2026-01-02', user: { login: 'only-pulls' } },
        { merged_at: null, user: { login: 'closed' } },
        { merged_at: '2026-01-03', user: null },
      ],
    )
    vi.resetModules()
    const { github } = await import('../../src/data/site-facts.ts')

    expect(github).toMatchObject({ stars: 1175, forks: 293, contributors: 2 })
  })

  it('stands aside for the snapshot when it does not answer, or is not asked', async () => {
    expect.hasAssertions()

    const warn = vi.spyOn(console, 'warn').mockReturnValue()
    vi.stubGlobal('fetch', async () => Promise.resolve(new Response('', { status: 403 })))

    await expect(liveOr(snapshot, read)).resolves.toMatchObject({ stars: 1, source: 'snapshot of 26 Jul 2026' })
    expect(warn).not.toHaveBeenCalled()

    vi.stubEnv('SITE_LIVE_NUMBERS', '1')

    await expect(liveOr(snapshot, read)).resolves.toMatchObject({ stars: 1 })
    expect(warn).toHaveBeenCalledExactlyOnceWith(
      '[github] Error: GitHub answered 403 for a/b; using the snapshot of 2026-07-26',
    )
  })
})

describe('the contributors', () => {
  it('have a role only where MAINTAINERS.md names them', () => {
    const maintainers = readFileSync(join(REPO, 'MAINTAINERS.md'), 'utf8')

    expect(
      Object.keys(ROLES).filter((login) => !maintainers.includes(`[@${login}](https://github.com/${login})`)),
    ).toStrictEqual([])
  })

  it('are people, the lead maintainer first', () => {
    expect(people[0]).toMatchObject({ login: 'manuelcorpas', role: 'Lead maintainer' })
    expect(people.map(({ login }) => login)).not.toContain('claude')
  })
})

describe('the numbers of the public pages', () => {
  it('are written with a comma between the thousands', () => {
    expect(formatCount(7087)).toBe('7,087')
    expect(Object.values(counts).filter((number) => !/^\d{1,3}(?:,\d{3})*$/u.test(number))).toStrictEqual([])
  })
})
