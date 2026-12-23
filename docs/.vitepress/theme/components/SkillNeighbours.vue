<script setup lang="ts">
// Beside a skill's page: the skill and the ones it works with, each a link to its page. A small,
// still picture (the whole graph is on the catalogue, SkillGraph.vue).
import { computed } from 'vue'
import { withBase } from 'vitepress'
import type { GraphSkill } from './skills/graph-data.ts'

const { skill, neighbours, title } = defineProps<{
  skill: GraphSkill
  neighbours: GraphSkill[]
  title: string
}>()

/** A title cut to the room it has, after a whole word and outside brackets (its link's name must hold the words shown). */
const short = (name: string): string =>
  name.length > 20
    ? `${(/^.{0,20}(?![a-z\d])(?<=[a-z\d])/iu.exec(name)?.[0] ?? name.slice(0, 20)).replace(/ \([^)]*$/u, '')}…`
    : name
const round = (v: number): number => Math.round(v * 10) / 10
const placed = computed(() =>
  neighbours.map((s, i) => {
    const angle = (i / neighbours.length) * 2 * Math.PI - Math.PI / 2
    return { skill: s, x: round(140 + 90 * Math.cos(angle)), y: round(108 + 78 * Math.sin(angle)) }
  }),
)
</script>

<template>
  <nav class="neighbours" :aria-label="title">
    <p>{{ title }}</p>
    <svg viewBox="0 0 280 216">
      <line v-for="p in placed" :key="p.skill.name" x1="140" y1="108" :x2="p.x" :y2="p.y" />
      <g :class="skill.theme">
        <circle class="own" cx="140" cy="108" r="8" />
      </g>
      <a
        v-for="p in placed"
        :key="p.skill.name"
        :href="withBase(`/docs/skills/${p.skill.name}`)"
        :aria-label="p.skill.title"
      >
        <g :class="p.skill.theme">
          <circle :cx="p.x" :cy="p.y" r="6" />
          <text :x="p.x" :y="p.y - 11">{{ short(p.skill.title) }}</text>
        </g>
      </a>
    </svg>
  </nav>
</template>

<style scoped src="./skills/themes.css"></style>

<style scoped>
.neighbours {
  margin-bottom: var(--cb-space-24);
}

p {
  margin-bottom: var(--cb-space-8);
  font-family: var(--cb-font-heading);
  font-size: var(--cb-font-size-14);
  font-weight: var(--cb-weight-title);
  color: var(--cb-text);
}

svg {
  overflow: visible;
  width: 100%;
  border: var(--cb-border-width) solid var(--cb-border);
  border-radius: var(--cb-radius-sm);
}

line {
  stroke: var(--cb-border-strong);
}

circle {
  fill: var(--theme);
}

.own {
  stroke: var(--cb-text);
  stroke-width: var(--cb-border-width-2);
}

text {
  font-size: var(--cb-font-size-graph);
  text-anchor: middle;
  fill: var(--cb-text-body);
  stroke: var(--cb-bg);
  stroke-width: var(--cb-border-width-4);
  paint-order: stroke;
}

a:hover text {
  fill: var(--cb-accent);
}
</style>
