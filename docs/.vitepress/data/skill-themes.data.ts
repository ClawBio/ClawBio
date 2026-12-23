// The skill themes (skill-graph.json) with how many skills each has, and how many of those bring
// demo data (skills/catalog.json), for the landing page's skyline.
import { readFileSync } from 'node:fs'
import { defineLoader } from 'vitepress'
import graph from './skill-graph.json' with { type: 'json' }
import type { Tower } from '../theme/components/SkillSkyline.vue'

export declare const data: Tower[]

export default defineLoader({
  load(): Tower[] {
    const catalog = JSON.parse(readFileSync(new URL('../../../skills/catalog.json', import.meta.url), 'utf8')) as {
      skills: { name: string; has_demo?: boolean }[]
    }
    const themeOf = new Map(Object.entries(graph.skills).map(([name, s]) => [name, s.theme]))
    return graph.themes.map((t) => {
      const own = catalog.skills.filter((s) => themeOf.get(s.name) === t.id)
      return {
        id: t.id,
        name: t.name,
        skills: own.length,
        demo: own.filter((s) => s.has_demo === true).length,
        names: own.map((s) => s.name),
      }
    })
  },
})
