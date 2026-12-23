---
description: "Search ClawBio skills by name, scientific task or keyword. Each card links to its documentation, generated from the skill's SKILL.md."
title: 'Skill Library'
aside: false
outline: false
pageClass: cb-wide
---

<script setup lang="ts">
import skillGraph from '../.vitepress/data/skill-graph.json'
import skills from '../.vitepress/generated/skills.json'

// The catalog's words (its controls and counts), with the page's other text.
const labels = {
  filter: 'Filter skills',
  search: 'Search skills',
  placeholder: 'Try RNA-seq, variants, proteomics…',
  reset: 'Reset',
  count: '{shown} of {total} skills',
  list: 'Skills',
  tags: 'Tags:',
  read: 'Read the {name} documentation',
}
const STATUS = {
  mvp: { text: 'Core', type: 'tip' },
  planned: { text: 'Extended', type: 'info' },
} as const
const view = {
  id: 'skill',
  filters: [
  {
    key: 'status',
    label: 'Status',
    all: 'All statuses',
    options: [
      { value: 'mvp', label: 'Core' },
      { value: 'planned', label: 'Extended' },
    ],
  },
  { key: 'tag', label: 'Tag', all: 'All tags' },
  ],
}
// The graph's words, then its skills: their pages' titles and descriptions with the graph's themes and links.
const graphLabels = {
  graph: 'Graph of every skill, grouped by theme. The list below has the same skills.',
  full: 'Full screen',
  replay: 'Replay',
  close: 'Close',
  works: 'Works with',
  open: 'Open the skill page',
}
const nodes: Record<string, { theme: string; links: string[] }> = skillGraph.skills
const graph = skills.map(({ name, title, description }) => ({
  name,
  title,
  description,
  theme: nodes[name]?.theme ?? 'lab',
  links: nodes[name]?.links ?? [],
}))
// Every skill, from skills/catalog.json via the build (generated/skills.json).
const items = skills.map((s) => ({
  id: s.name,
  title: s.title,
  link: `/docs/skills/${s.name}`,
  meta: [s.version ? `v${s.version.replace(/^v/u, '')}` : '', s.license ? `Licence: ${s.license}` : ''].filter(Boolean),
  badge: s.status === 'mvp' ? STATUS.mvp : STATUS.planned,
  description: s.description,
  tags: s.tags,
  facets: { status: s.status, tag: s.tags },
  keywords: `${s.name} ${s.alias} ${s.keywords.join(' ')}`,
}))
</script>

<Badge type="tip" text="The ClawBio library" />

# Skill Library

Search ClawBio skills by name, scientific task or keyword. Each card links to its documentation.

**Core** skills have a runnable demo and tests. **Extended** skills are the rest of the library: each page says how far its skill is, and whether it has tests and a demo ([skill lifecycle](../skill-lifecycle)).

<DataList :items="items" :labels="labels" :view="view">

<template #above="list">
<SkillGraph :skills="graph" :themes="skillGraph.themes" :labels="graphLabels" :list="list" />
</template>

<template #empty>

No matching skills. Try a broader search or clear the search box.

</template>
</DataList>

[Skill metadata (JSON)](/.well-known/agent-skills/index.json){target="_self"}

---

Names, descriptions, versions and licences come from each skill’s frontmatter.

ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.
