import { formatCount } from '../components/shared/numbers.ts'
import { fromGitHub, liveOr } from './github.ts'

const snapshot = {
  fetched: '2026-03-12',
  numbers: {
    'GPTomics/bioSkills': {
      stars: 331,
      forks: 52,
    },
    'FreedomIntelligence/OpenClaw-Medical-Skills': {
      stars: 1037,
      forks: 123,
    },
    'wu-yc/LabClaw': {
      stars: 317,
      forks: 54,
    },
    'K-Dense-AI/claude-scientific-skills': {
      stars: 14531,
      forks: 1585,
    },
    'Runchuan-BU/BioClaw': {
      stars: 178,
      forks: 21,
    },
    'snap-stanford/Biomni': {
      stars: 2826,
      forks: 508,
    },
  },
}

const { numbers, source: from } = await liveOr<{ numbers: Record<string, { stars: number; forks: number }> }>(
  snapshot,
  async () => {
    const all = Object.keys(snapshot.numbers).map(async (name) => {
      const repo = await fromGitHub<{ stargazers_count: number; forks_count: number }>(name)
      return [name, { stars: repo.stargazers_count, forks: repo.forks_count }] as const
    })
    return { numbers: Object.fromEntries(await Promise.all(all)) }
  },
)

const count = (value: number | undefined): string => (value === undefined ? '?' : formatCount(value))
export const stars = (repo: string): string => count(numbers[repo]?.stars)
export const forks = (repo: string): string => count(numbers[repo]?.forks)
export const countedFrom = from
