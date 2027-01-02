import { glob } from 'astro/loaders'
import { z } from 'astro/zod'
import { defineCollection } from 'astro:content'
import { frontMatter } from './front-matter.ts'
import { PAGES, pathOf } from './site.ts'

const pages = defineCollection({
  loader: glob({ base: '.', pattern: PAGES, generateId: ({ entry }) => pathOf(entry) }),
  schema: frontMatter,
})

const skills = defineCollection({
  loader: glob({ base: '../skills', pattern: '*/SKILL.md', generateId: ({ entry }) => entry.replace('/SKILL.md', '') }),
  schema: z.looseObject({ metadata: z.looseObject({ author: z.string().optional() }).optional() }),
})

export const collections = { pages, skills }
