// The herd's and the race's people: roles as MAINTAINERS.md gives them, no AI agent among them.
import { readFileSync } from 'node:fs'
import { join } from 'node:path'
import { describe, expect, it, vi } from 'vitest'
import { people, source } from '../../.vitepress/data/people.ts'
import { ROLES } from '../../.vitepress/data/roles.ts'

vi.mock('../../.vitepress/data/contributors.data.ts', () => ({
  data: {
    source: 'snapshot',
    contributors: [
      { login: 'manuelcorpas', html_url: 'https://github.com/manuelcorpas', avatar_url: '', contributions: 900 },
      { login: 'claude', html_url: 'https://github.com/claude', avatar_url: '', contributions: 50 },
      { login: 'cursoragent', html_url: 'https://github.com/cursoragent', avatar_url: '', contributions: 3 },
      { login: 'someone', html_url: 'https://github.com/someone', avatar_url: '', contributions: 2 },
    ],
  },
}))

describe('people', () => {
  it('names a role only for people MAINTAINERS.md lists', () => {
    const maintainers = readFileSync(join(import.meta.dirname, '../../../MAINTAINERS.md'), 'utf8')

    for (const login of Object.keys(ROLES)) {
      expect(maintainers).toContain(`[@${login}](https://github.com/${login})`)
    }
  })

  it('lists people with their commits and role, and leaves out the AI accounts', () => {
    expect(source).toBe('snapshot')
    expect(people).toStrictEqual([
      { login: 'manuelcorpas', url: 'https://github.com/manuelcorpas', commits: 900, role: 'Lead maintainer' },
      { login: 'someone', url: 'https://github.com/someone', commits: 2 },
    ])
  })
})
