<script setup lang="ts">
// Every skill as a dot, coloured by theme, with a line between skills that work together. Choosing
// a dot shows what the skill does and its neighbours; a dot can be dragged. It follows the list it
// sits in: skills the filters leave out fade, and the card being read has a ring round its dot. The
// list holds the same skills for keyboard and screen reader.
import { computed, onMounted, ref, shallowRef, useTemplateRef } from 'vue'
import { withBase } from 'vitepress'
import type { ListState } from './data-list.ts'
import { layoutOf } from './skills/graph-data.ts'
import type { GraphSkill, GraphTheme } from './skills/graph-data.ts'
import { useGraph } from './skills/use-graph.ts'

const { skills, themes, labels, list } = defineProps<{
  skills: GraphSkill[]
  themes: GraphTheme[]
  /** `graph`: its accessible name; `full`, `replay`, `close`: buttons; `works`: "Works with"; `open`: the link. */
  labels: Record<'close' | 'full' | 'graph' | 'open' | 'replay' | 'works', string>
  /** What the list shows (DataList's `above` slot). */
  list: ListState
}>()

const WIDE = { width: 1000, height: 400 }
const size = shallowRef(WIDE)
const svg = useTemplateRef<SVGSVGElement>('svg')
const { links, near, bodies, replay, grab } = useGraph((s) => layoutOf(skills, themes, s), size, svg)

const chosen = ref(-1)
const card = computed(() => skills[chosen.value])
const neighbours = computed(() => [...(near[chosen.value] ?? [])])
const themeName = computed(() => themes.find((t) => t.id === card.value?.theme)?.name)
const shown = computed(() => new Set(list.shown))
const off = (...dots: number[]): boolean => dots.some((i) => !shown.value.has(skills[i]?.name ?? ''))
const round = (v: number | undefined): number => Math.round((v ?? 0) * 10) / 10
const names = computed(() =>
  themes.map((t) => {
    const own = bodies.value.filter((_, i) => skills[i]?.theme === t.id)
    const mean = (of: (b: { x: number; y: number }) => number): number =>
      own.reduce((sum, b) => sum + of(b), 0) / own.length
    return { id: t.id, name: t.name, x: round(mean((b) => b.x)), y: round(mean((b) => b.y) - 22) }
  }),
)

function pick(i: number): void {
  chosen.value = i === chosen.value ? -1 : i
}

const dialog = useTemplateRef<HTMLDialogElement>('dialog')
const full = ref(false)
/** Draws for the room there is: a phone's is tall, and the full screen's is its window's shape. */
function fit(): void {
  if (full.value) {
    const width = Math.max(600, Math.min(innerWidth, 1200))
    size.value = { width, height: Math.round((width * innerHeight) / innerWidth) }
  } else {
    size.value = matchMedia('(width <= 680px)').matches ? { width: 600, height: 640 } : WIDE
  }
}
function openFull(): void {
  full.value = true
  dialog.value?.showModal()
  fit()
}
function closed(): void {
  full.value = false
  fit()
}
onMounted(fit)
</script>

<template>
  <div class="graph">
    <div class="bar">
      <button type="button" class="full" @click="openFull">{{ labels.full }}</button>
      <button type="button" class="replay" @click="replay">{{ labels.replay }}</button>
    </div>
    <dialog id="skill-graph-full" ref="dialog" :aria-label="labels.graph" @close="closed">
      <button type="button" class="shut" @click="dialog?.close()">{{ labels.close }}</button>
    </dialog>
    <Teleport to="#skill-graph-full" :disabled="!full" defer>
      <div class="stage">
        <svg
          ref="svg"
          :viewBox="`0 0 ${size.width} ${size.height}`"
          role="img"
          :aria-label="labels.graph"
          :class="{ dim: card }"
        >
          <line
            v-for="([a, b], n) in links"
            :key="n"
            :x1="round(bodies[a]?.x)"
            :y1="round(bodies[a]?.y)"
            :x2="round(bodies[b]?.x)"
            :y2="round(bodies[b]?.y)"
            :class="{ lit: a === chosen || b === chosen, off: off(a, b) }"
          />
          <circle
            v-for="(s, i) in skills"
            :key="s.name"
            :cx="round(bodies[i]?.x)"
            :cy="round(bodies[i]?.y)"
            :r="round(4 + Math.sqrt(near[i]?.size ?? 0) * 1.8)"
            :class="[
              s.theme,
              {
                lit: i === chosen || neighbours.includes(i),
                ring: i === chosen || s.name === list.reading,
                off: off(i),
              },
            ]"
            @pointerdown="grab($event, i, () => pick(i))"
          >
            <title>{{ s.title }}</title>
          </circle>
          <text v-for="t in names" :key="t.id" :x="t.x" :y="t.y">{{ t.name }}</text>
        </svg>
        <div v-if="card" class="card" aria-live="polite">
          <button type="button" class="close" :aria-label="labels.close" @click="pick(chosen)"></button>
          <p class="theme" :class="card.theme">{{ themeName }}</p>
          <p class="title">{{ card.title }}</p>
          <p>{{ card.description }}</p>
          <p v-if="neighbours.length" class="near">
            {{ labels.works }}
            <button v-for="i in neighbours" :key="i" type="button" @click="pick(i)">{{ skills[i]?.title }}</button>
          </p>
          <a :href="withBase(`/docs/skills/${card.name}`)">{{ labels.open }}</a>
        </div>
      </div>
    </Teleport>
  </div>
</template>

<style scoped src="./skills/themes.css"></style>

<style scoped src="./skills/graph.css"></style>
