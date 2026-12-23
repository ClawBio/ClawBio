// A skill as the graphs show it (SkillGraph.vue, SkillNeighbours.vue), and where the big graph
// draws each one toward.
import type { Size } from './force.ts'

export interface GraphSkill {
  name: string
  title: string
  /** One of the twelve themes (.vitepress/data/skill-graph.json). */
  theme: string
  description?: string
  /** The skills it works with, by name. */
  links?: string[]
}

export interface GraphTheme {
  id: string
  name: string
}

export interface Layout {
  /** Pairs of skills that work together, by their place in the list. */
  links: (readonly [number, number])[]
  /** Each skill's neighbours. */
  near: Set<number>[]
  /** Each skill's theme's place on a ring round the middle. */
  places: (readonly [number, number])[]
}

export function layoutOf(
  skills: readonly GraphSkill[],
  themes: readonly GraphTheme[],
  { width, height }: Size,
): Layout {
  const at = new Map(skills.map((s, i) => [s.name, i]))
  const links = skills.flatMap((s, i) =>
    (s.links ?? [])
      .map((l) => at.get(l))
      .filter((j) => j !== undefined)
      .map((j) => [i, j] as const),
  )
  const near = skills.map(() => new Set<number>())
  for (const [a, b] of links) {
    near[a]?.add(b)
    near[b]?.add(a)
  }
  const middle = [width / 2, height / 2] as const
  const ring = new Map(
    themes.map((t, i) => {
      const angle = (i / themes.length) * 2 * Math.PI - Math.PI / 2
      return [t.id, [middle[0] + width * 0.4 * Math.cos(angle), middle[1] + height * 0.37 * Math.sin(angle)] as const]
    }),
  )
  return { links, near, places: skills.map((s) => ring.get(s.theme) ?? middle) }
}
