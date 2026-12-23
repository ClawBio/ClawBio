// What the herd and the race know about a contributor.
export interface Person {
  login: string
  url: string
  /** Commits on the main branch, as GitHub counts them. */
  commits: number
  /** The person's role in MAINTAINERS.md; those people wear a crown. */
  role?: string
}
