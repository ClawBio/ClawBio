// The contributors as the herd and the race show them (ContributorHerd.vue, ContributorRace.vue).
import { data } from './contributors.data.ts'
import { ROLES } from './roles.ts'
import type { Person } from '../theme/components/home/people.ts'

/** AI agents' accounts, which GitHub lists as people. */
const AGENTS = new Set(['claude', 'cursoragent'])

export const people: Person[] = data.contributors
  .filter((c) => !AGENTS.has(c.login))
  .map((c) => {
    const person: Person = { login: c.login, url: c.html_url, commits: c.contributions }
    const role = ROLES[c.login]
    if (role !== undefined) {
      person.role = role
    }
    return person
  })
/** Where the list came from: the live API or the snapshot. */
export const { source } = data
