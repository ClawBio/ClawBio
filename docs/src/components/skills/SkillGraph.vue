<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { THEME_STYLES } from './themes.ts'
import { computed, nextTick, onBeforeUnmount, onMounted, shallowRef, useTemplateRef } from 'vue'
import { withBase } from '../shared/links.ts'
import { listState } from '../list/data-list.ts'
import { layoutOf, useGraph } from './graph.ts'
import type { GraphSkill, GraphTheme } from './graph.ts'

const { skills, themes, labels } = defineProps<{
  skills: GraphSkill[]
  themes: GraphTheme[]
  labels: Record<'close' | 'full' | 'graph' | 'open' | 'replay' | 'works', string>
}>()

const WIDE = { width: 1000, height: 400 }
const size = shallowRef(WIDE)
const svg = useTemplateRef<SVGSVGElement>('svg')
const { links, near, bodies, replay, grab } = useGraph((s) => layoutOf(skills, themes, s), size, svg)

const chosen = shallowRef(-1)
const shown = computed(() => new Set(listState.value?.shown ?? skills.map((s) => s.name)))
const reading = computed(() => listState.value?.reading)
const off = (...dots: number[]): boolean => dots.some((i) => !shown.value.has(skills[i]?.name ?? ''))
const card = computed(() => (off(chosen.value) ? undefined : skills[chosen.value]))
const neighbours = computed(() => [...(near[chosen.value] ?? [])].filter((i) => !off(i)))
const themeName = computed(() => themes.find((t) => t.id === card.value?.theme)?.name)
const isOnTheLeft = computed(() => (bodies.value[chosen.value]?.x ?? 0) < size.value.width / 2)
const round = (v: number | undefined): number => Math.round((v ?? 0) * 10) / 10
const names = computed(() =>
  themes.map((t) => {
    const own = bodies.value.filter((_, i) => skills[i]?.theme === t.id)
    const mean = (of: (b: { x: number; y: number }) => number): number =>
      own.reduce((sum, b) => sum + of(b), 0) / own.length
    return { id: t.id, name: t.name, x: round(mean((b) => b.x)), y: round(mean((b) => b.y) - 22) }
  }),
)

const cardBox = useTemplateRef<HTMLElement>('cardBox')
async function pick(i: number): Promise<void> {
  chosen.value = i === chosen.value ? -1 : i
  await nextTick()
  cardBox.value?.scrollIntoView({ block: 'nearest' })
}

const themeOf = (i: number): number => {
  const at = themes.findIndex(({ id }) => id === skills[i]?.theme)
  return at === -1 ? themes.length : at
}
const byTheme = computed(() => [...skills.keys()].toSorted((a, b) => themeOf(a) - themeOf(b)))
function pickWithKey(event: KeyboardEvent): void {
  if (event.altKey || event.ctrlKey || event.metaKey) {
    return
  }
  const options = byTheme.value.filter((i) => !off(i))
  const at = options.indexOf(chosen.value)
  const next = {
    ArrowRight: at + 1,
    ArrowDown: at + 1,
    ArrowLeft: at - 1,
    ArrowUp: at - 1,
    Home: 0,
    End: options.length - 1,
  }[event.key]
  if (next !== undefined) {
    event.preventDefault()
    chosen.value = options[Math.max(0, Math.min(options.length - 1, next))] ?? -1
  } else if (event.key === 'Escape' && card.value) {
    event.preventDefault()
    chosen.value = -1
  }
}

const closeButton = useTemplateRef<HTMLElement>('closeButton')
async function pickFromCard(i: number): Promise<void> {
  await pick(i)
  const next = closeButton.value ?? svg.value
  next?.focus()
}

const dialog = useTemplateRef<HTMLDialogElement>('dialog')
const full = shallowRef(false)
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
let turned: MediaQueryList | undefined
onMounted(() => {
  fit()
  turned = matchMedia('(orientation: portrait)')
  turned.addEventListener('change', fit)
})
onBeforeUnmount(() => {
  turned?.removeEventListener('change', fit)
})

const styles = {
  bar: css({
    display: 'flex',
    gap: '8',
  }),
  full: css({
    background: 'bg',
  }),
  replay: css({
    background: 'bg',
    _motionReduce: {
      display: 'none',
    },
  }),
  fullScreen: css({
    border: 'none',
    maxWidth: 'full',
    width: 'full',
    height: 'full',
    maxHeight: 'full',
    padding: '0',
    color: 'text',
    background: 'bg',
    '&[open]': {
      display: 'flex',
      flexDirection: 'column',
    },
  }),
  closeButton: css({
    alignSelf: 'end',
    margin: '12',
    background: 'bg',
  }),
  stage: css({
    position: 'relative',
    gridColumn: 'all',
    '&.full': {
      flex: '1',
      minHeight: '0',
      _upToPhone: {
        display: 'flex',
        flexDirection: 'column',
      },
    },
  }),
  graph: css({
    display: 'block',
    width: 'full',
    height: 'auto',
    userSelect: 'none',
    _focusVisible: {
      outlineOffset: '-line-3',
    },
    '&.full': {
      height: 'full',
      _upToPhone: {
        flex: '1',
        aspectRatio: 'auto',
        minHeight: '0',
      },
    },
    _upToPhone: {
      aspectRatio: 'helix',
    },
  }),
  pair: css({
    stroke: 'border-strong',
    transitionDuration: '300',
    transitionProperty: 'opacity',
    '&.off': {
      opacity: '0',
      pointerEvents: 'none',
    },
    _dimmed: {
      opacity: '0',
      '&.lit': {
        stroke: 'accent',
        opacity: '1',
      },
    },
  }),
  skill: css({
    cursor: 'move',
    fill: 'var(--theme)',
    stroke: 'bg',
    touchAction: 'none',
    transitionDuration: '300',
    transitionProperty: 'opacity',
    '&.off': {
      opacity: '0',
      pointerEvents: 'none',
    },
    _dimmed: {
      opacity: 'dim',
      '&.lit': {
        opacity: '1',
      },
    },
    '&.ring': {
      strokeWidth: '2',
      stroke: 'text',
    },
    _upToPhone: {
      transform: 'grow',
      transformBox: 'fill-box',
      transformOrigin: 'center',
    },
  }),
  themeName: css({
    strokeWidth: '4',
    fill: 'text',
    stroke: 'bg',
    fontFamily: 'heading',
    fontSize: '14',
    fontWeight: 'title',
    transitionDuration: '300',
    transitionProperty: 'opacity',
    paintOrder: 'stroke',
    textAnchor: 'middle',
    pointerEvents: 'none',
    _dimmed: {
      opacity: '0',
    },
    _upToPhone: {
      fontSize: '18',
    },
  }),
  card: css({
    insetInlineStart: '12',
    insetBlockStart: '12',
    position: 'absolute',
    border: 'line',
    borderRadius: 'sm',
    width: 'graph-card-fluid',
    maxHeight: 'full-24',
    padding: '16',
    background: 'bg',
    overflow: 'auto',
    '&.right': {
      insetInlineEnd: '12',
      insetInlineStart: 'auto',
      _upToPhone: {
        insetInlineEnd: 'auto',
      },
    },
    _upToPhone: {
      insetInlineEnd: 'auto',
      insetInlineStart: 'auto',
      insetBlockStart: 'auto',
      position: 'relative',
      width: 'auto',
      maxHeight: 'none',
    },
    '&.full': {
      insetBlockEnd: '12',
      insetBlockStart: 'auto',
      _upToPhone: {
        insetBlockEnd: 'auto',
        maxHeight: '50%',
      },
    },
  }),
  close: css({
    insetInlineEnd: '8',
    insetBlockStart: '8',
    position: 'absolute',
    width: '32',
    height: '32',
    color: 'text-muted',
  }),
  theme: css({
    marginInlineEnd: '32',
    marginInlineStart: '0',
    marginBlockEnd: '8',
    marginBlockStart: '0',
    color: 'text-muted',
    fontSize: '14',
    lineHeight: 'text',
  }),
  title: css({
    marginInline: '0',
    marginBlockEnd: '8',
    marginBlockStart: '0',
    color: 'text',
    fontFamily: 'heading',
    fontSize: '18',
    fontWeight: 'title',
    lineHeight: 'text',
  }),
  description: css({
    marginInline: '0',
    marginBlockEnd: '8',
    marginBlockStart: '0',
    fontSize: '14',
    lineHeight: 'text',
  }),
  worksWith: css({
    marginInline: '0',
    marginBlockEnd: '8',
    marginBlockStart: '0',
    fontSize: '14',
    lineHeight: 'text',
  }),
  button: css({
    marginInlineEnd: '4',
    marginInlineStart: '0',
    marginBlockEnd: '0',
    marginBlockStart: '4',
    background: 'bg',
  }),
}
</script>

<template>
  <div :class="styles.bar">
    <button type="button" class="small-control" :class="styles.full" @click="openFull">{{ labels.full }}</button>
    <button type="button" class="replay small-control" :class="styles.replay" @click="replay">
      {{ labels.replay }}
    </button>
  </div>
  <dialog id="skill-graph-full" ref="dialog" :class="styles.fullScreen" :aria-label="labels.graph" @close="closed">
    <button type="button" class="small-control" :class="styles.closeButton" @click="dialog?.close()">
      {{ labels.close }}
    </button>
  </dialog>
  <Teleport to="#skill-graph-full" :disabled="!full" defer>
    <div class="stage" :class="[styles.stage, { full }]">
      <svg
        ref="svg"
        :viewBox="`0 0 ${size.width} ${size.height}`"
        role="listbox"
        tabindex="0"
        :aria-label="labels.graph"
        :aria-activedescendant="card && `skill-dot-${card.name}`"
        :class="[styles.graph, { dim: card, full }]"
        @keydown="pickWithKey"
      >
        <line
          v-for="([a, b], n) in links"
          :key="n"
          aria-hidden="true"
          :x1="round(bodies[a]?.x)"
          :y1="round(bodies[a]?.y)"
          :x2="round(bodies[b]?.x)"
          :y2="round(bodies[b]?.y)"
          :class="[styles.pair, { lit: a === chosen || b === chosen, off: off(a, b) }]"
        />
        <circle
          v-for="(s, i) in skills"
          :id="`skill-dot-${s.name}`"
          :key="s.name"
          role="option"
          :aria-selected="i === chosen"
          :aria-hidden="off(i)"
          :cx="round(bodies[i]?.x)"
          :cy="round(bodies[i]?.y)"
          :r="round(4 + Math.sqrt(near[i]?.size ?? 0) * 1.8)"
          :class="[
            styles.skill,
            THEME_STYLES[s.theme],
            {
              lit: i === chosen || neighbours.includes(i),
              ring: i === chosen || s.name === reading,
              off: off(i),
            },
          ]"
          @pointerdown.left="grab($event, i, () => pick(i))"
        >
          <title>{{ s.title }}</title>
        </circle>
        <text v-for="t in names" :key="t.id" :class="styles.themeName" aria-hidden="true" :x="t.x" :y="t.y">
          {{ t.name }}
        </text>
      </svg>
      <div
        v-if="card"
        ref="cardBox"
        class="card"
        :class="[styles.card, { right: isOnTheLeft, full }]"
        aria-live="polite"
      >
        <button
          ref="closeButton"
          type="button"
          class="close"
          :class="styles.close"
          :aria-label="labels.close"
          @click="pickFromCard(chosen)"
        >
          <span class="icon-x" aria-hidden="true"></span>
        </button>
        <p :class="[styles.theme, THEME_STYLES[card.theme]]">{{ themeName }}</p>
        <p class="title" :class="styles.title">{{ card.title }}</p>
        <p :class="styles.description">{{ card.description }}</p>
        <p v-if="neighbours.length" :class="styles.worksWith">
          {{ labels.works }}
          <button
            v-for="i in neighbours"
            :key="i"
            type="button"
            class="small-control"
            :class="styles.button"
            @click="pickFromCard(i)"
          >
            {{ skills[i]?.title }}
          </button>
        </p>
        <a :href="withBase(`/docs/skills/${card.name}`)">{{ labels.open }}</a>
      </div>
    </div>
  </Teleport>
</template>
