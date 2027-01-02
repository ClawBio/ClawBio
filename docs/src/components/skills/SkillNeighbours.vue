<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { THEME_STYLES } from './themes.ts'
import { computed } from 'vue'
import { withBase } from '../shared/links.ts'
import type { GraphSkill } from './graph.ts'

const { skill, neighbours, title } = defineProps<{
  skill: GraphSkill
  neighbours: GraphSkill[]
  title: string
}>()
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

const styles = {
  neighbours: css({
    marginBlockEnd: '24',
  }),
  caption: css({
    marginBlockEnd: '8',
    color: 'text',
    fontFamily: 'heading',
    fontSize: '14',
    fontWeight: 'title',
  }),
  graph: css({
    border: 'line',
    borderRadius: 'sm',
    width: 'full',
    overflow: 'visible',
  }),
  pair: css({
    stroke: 'border-strong',
  }),
  own: css({
    strokeWidth: '2',
    fill: 'var(--theme)',
    stroke: 'text',
  }),
  skill: css({
    fill: 'var(--theme)',
  }),
  skillName: css({
    strokeWidth: '4',
    fill: 'text-body',
    stroke: 'bg',
    fontSize: 'graph',
    paintOrder: 'stroke',
    textAnchor: 'middle',
    _groupHover: {
      fill: 'accent',
    },
  }),
}
</script>

<template>
  <nav :class="styles.neighbours" :aria-label="title">
    <p :class="styles.caption">{{ title }}</p>
    <svg :class="styles.graph" viewBox="0 0 280 216">
      <line v-for="p in placed" :key="p.skill.name" :class="styles.pair" x1="140" y1="108" :x2="p.x" :y2="p.y" />
      <g :class="THEME_STYLES[skill.theme]">
        <circle :class="styles.own" cx="140" cy="108" r="8" />
      </g>
      <a
        v-for="p in placed"
        :key="p.skill.name"
        class="group"
        :href="withBase(`/docs/skills/${p.skill.name}`)"
        :aria-label="p.skill.title"
      >
        <g :class="THEME_STYLES[p.skill.theme]">
          <circle :class="styles.skill" :cx="p.x" :cy="p.y" r="6" />
          <text :class="styles.skillName" :x="p.x" :y="p.y - 11">{{ short(p.skill.title) }}</text>
        </g>
      </a>
    </svg>
  </nav>
</template>
