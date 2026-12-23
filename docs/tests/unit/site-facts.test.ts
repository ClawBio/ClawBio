// The live numbers of clawbio.ai: catalog counts, pytest counts and the GitHub numbers.
import { describe, expect, it, vi } from 'vitest'
import { catalogFacts, countTests, formatCount, githubFacts } from '../../.vitepress/data/site-facts.ts'

describe('site facts', () => {
  it('counts skills, demos and CLIs in the catalog', () => {
    expect(catalogFacts([{ has_demo: true, has_script: true }, { has_demo: true }, {}])).toStrictEqual({
      skills: 3,
      demo: 2,
      cli: 1,
    })
  })

  it('counts pytest functions, nested ones too, and nothing else', () => {
    expect(countTests(['def test_a():\n    pass\n    def test_b():\n', 'def helper():\n  test_c = 1\n'])).toBe(2)
  })

  it('formats counts with thousands separators', () => {
    expect(formatCount(7087)).toBe('7,087')
  })
})

type Fetch = (url: string, init: RequestInit) => Promise<Response>
const API = 'https://api.github.com/repos/ClawBio/ClawBio'
const committers = Array.from({ length: 100 }, (_, i) => ({ login: `c${String(i)}` }))
/** The API's answers, by URL. */
const answers = new Map<string, unknown>([
  [API, { stargazers_count: 1175, forks_count: 293 }],
  [`${API}/contributors?per_page=100&page=1`, committers],
  [`${API}/contributors?per_page=100&page=2`, [{ login: 'late' }]],
  [
    `${API}/pulls?state=closed&per_page=100&page=1`,
    [
      { merged_at: '2026-01-01', user: { login: 'c0' } },
      { merged_at: '2026-01-02', user: { login: 'pr-only' } },
      { merged_at: null, user: { login: 'closed-unmerged' } },
      { merged_at: '2026-01-03', user: null },
    ],
  ],
])

describe('githubFacts', () => {
  it('joins committers with merged-PR authors, follows pages and sends the token', async () => {
    expect.hasAssertions()

    const fetchImpl = vi.fn<Fetch>(async (url) => {
      await Promise.resolve()
      return Response.json(answers.get(url))
    })

    await expect(githubFacts(fetchImpl, 'secret')).resolves.toStrictEqual({
      stars: 1175,
      forks: 293,
      contributors: 102,
    })
    expect(fetchImpl.mock.calls[0]?.[1].headers).toHaveProperty('Authorization', 'Bearer secret')
    expect(fetchImpl).toHaveBeenCalledTimes(4)
  })

  it('fails on an API error, without a token header when there is no token', async () => {
    expect.hasAssertions()

    const fetchImpl = vi.fn<Fetch>(async () => {
      await Promise.resolve()
      return Response.json({ message: 'rate limited' }, { status: 403 })
    })

    await expect(githubFacts(fetchImpl)).rejects.toThrow(/GitHub API answered 403/u)
    expect(fetchImpl.mock.calls[0]?.[1].headers).not.toHaveProperty('Authorization')
  })
})
