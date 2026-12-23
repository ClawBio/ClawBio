<script setup lang="ts">
import DefaultTheme from 'vitepress/theme-without-fonts'
// The theme's 404 page (not among the theme's exports; ./dist/* is in VitePress' package exports).
import { onContentUpdated, useData } from 'vitepress'
import { computed } from 'vue'
import { data as facts } from '../data/site-facts.data.ts'
import SkillNeighbours from './components/SkillNeighbours.vue'
import type { GraphSkill } from './components/skills/graph-data.ts'
import NotFound from 'vitepress/dist/client/theme-default/NotFound.vue'
import { nameCodeGroups } from './a11y/widgets.ts'

/**
 * The site's one layout, as vite.dev and vitest.dev do it: VitePress' own layout,
 * with its one top bar (search, theme switch, GitHub) and footer, on every page. VitePress picks the
 * page's layout from its `layout:` frontmatter: `doc` (with the sidebar and outline), `home` (the
 * landing page) and `page` (the two workshop slide decks), all VitePress' own. The 404 page gets a
 * <main> landmark. A skill's page shows the skills it works with above its outline. The top bar ends in the GitHub link with the star count, read at build time.
 */
const { theme, frontmatter } = useData()
const stars = facts.stars.toLocaleString('en-GB')
const github = 'GitHub'
const starsLabel = `${github} ${stars} stars`
/** A skill page's own skill and neighbours (front matter written by scripts/generate.mts). */
const graph = computed(
  () => frontmatter.value['graph'] as { title: string; skill: GraphSkill; neighbours: GraphSkill[] } | undefined,
)
// A page's code groups get their name. Where a page has sections (the landing-style pages), they come
// in as it scrolls; that is loaded once the page is idle.
let settle: (() => void) | undefined
onContentUpdated(() => {
  nameCodeGroups()
  settle?.()
  settle = undefined
  if (frontmatter.value['sections'] === true) {
    const path = location.pathname
    setTimeout(async () => {
      const { revealOnScroll } = await import('./scroll-reveal.ts')
      if (path === location.pathname) {
        settle?.()
        settle = revealOnScroll(document)
      }
    }, 1000)
  }
})
</script>

<template>
  <DefaultTheme.Layout>
    <template #nav-bar-content-after>
      <a class="cb-stars" :href="theme.socialLinks[0].link" :aria-label="starsLabel" target="_blank" rel="noopener">
        {{ github }} <span class="count">{{ stars }}</span>
      </a>
    </template>
    <template #aside-outline-before>
      <SkillNeighbours v-if="graph" :skill="graph.skill" :neighbours="graph.neighbours" :title="graph.title" />
    </template>
    <template #not-found>
      <main class="cb-not-found">
        <NotFound />
      </main>
    </template>
  </DefaultTheme.Layout>
</template>
