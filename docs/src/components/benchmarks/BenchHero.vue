<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { computed, onBeforeUnmount, shallowRef, useTemplateRef } from 'vue'
import { calm } from '../../scripts/dom.ts'
import { REX } from '../shared/dinos.ts'
import { onFirstSight } from '../shared/motion.ts'

interface Cell {
  x: number
  y: number
}

const PIXELS = new Set(
  [...`${REX.body}${REX.left}${REX.right}`.matchAll(/M(\d+) (\d+)h(\d+)/gu)].flatMap(([, x, y, width]) =>
    Array.from({ length: Number(width) / 4 }, (_, i) => `${String(Number(x) / 4 + i)},${String(Number(y) / 4)}`),
  ),
)
const STEPS = 6

function cover(cell: Cell, size: number): number {
  let hits = 0
  for (let i = 0; i < STEPS * STEPS; i += 1) {
    const x = Math.floor((cell.x + ((i % STEPS) + 0.5) / STEPS) * size)
    const y = Math.floor((cell.y + (Math.floor(i / STEPS) + 0.5) / STEPS) * size)
    hits += PIXELS.has(`${String(x)},${String(y)}`) ? 1 : 0
  }
  return hits
}

function rexCells(total: number): { cells: Cell[]; width: number; height: number } {
  const size = Math.sqrt(PIXELS.size / Math.max(total, 1))
  const width = Math.ceil(36 / size)
  const height = Math.ceil(28 / size)
  const cells = Array.from({ length: width * height }, (_, i) => ({ x: i % width, y: Math.floor(i / width) }))
    .map((cell) => ({ cell, covered: cover(cell, size) }))
    .toSorted((a, b) => b.covered - a.covered)
    .slice(0, total)
    .map(({ cell }) => cell)
    .toSorted((a, b) => a.x - b.x || a.y - b.y)
  return { cells, width, height }
}

const { rows, date, labels } = defineProps<{
  rows: { name: string; pass: number; total: number }[]
  date: string
  labels: Record<'failed' | 'list' | 'passed' | 'replay' | 'summary', string>
}>()
defineSlots<{ default: () => unknown }>()

const skills = computed(() => rows.toSorted((a, b) => b.total - a.total))
const tests = computed(() =>
  skills.value.flatMap((s) => Array.from({ length: s.total }, (_, i) => ({ skill: s.name, failed: i >= s.pass }))),
)
const rex = computed(() => rexCells(tests.value.length))
const passed = computed(() => tests.value.filter((t) => !t.failed).length)

type Step = 'clear' | 'publish' | 'rest' | 'test'
const STORY: readonly (readonly [Step, number])[] = [
  ['clear', 350],
  ['test', 1400],
  ['publish', 1350],
]
const step = shallowRef<Step>('rest')
let timer: ReturnType<typeof setTimeout> | undefined

function stop(): void {
  clearTimeout(timer)
  step.value = 'rest'
}
function play(at = 0): void {
  clearTimeout(timer)
  const [name, length] = STORY[at] ?? ['rest', 0]
  step.value = name
  if (name !== 'rest') {
    timer = setTimeout(() => {
      play(at + 1)
    }, length)
  }
}

function look(failed: boolean): 'failed' | 'passed' | 'untested' {
  const isUntested = step.value === 'clear' || (step.value === 'test' && failed)
  if (isUntested) {
    return 'untested'
  }
  return failed ? 'failed' : 'passed'
}

const wave = (i: number): number => Math.floor((10 * (rex.value.cells[i]?.x ?? 0)) / rex.value.width) / 10

const chosen = shallowRef('')
const pointed = shallowRef('')
const shown = computed(() => (step.value === 'rest' ? pointed.value || chosen.value : ''))
function choose(name: string): void {
  stop()
  chosen.value = chosen.value === name ? '' : name
}

const picture = useTemplateRef<HTMLElement>('picture')
onFirstSight(
  picture,
  () => {
    if (!calm()) {
      play()
    }
  },
  0.5,
)
onBeforeUnmount(() => {
  clearTimeout(timer)
})

const styles = {
  benchHero: css({
    display: 'grid',
    gap: '64',
    alignItems: 'center',
    gridTemplateColumns: '7-6',
    minHeight: 'event-hero',
    paddingInline: 'band-edge',
    paddingBlock: '48',
    _upToLg: {
      gap: '36',
      gridTemplateColumns: '1',
    },
  }),
  figure: css({
    margin: '0',
  }),
  svg: css({
    display: 'block',
    width: 'full',
    height: 'auto',
  }),
  rect: css({
    transformBox: 'fill-box',
    transformOrigin: 'center',
    strokeWidth: 'art-1.5',
    fill: 'art',
    stroke: 'art',
    transitionDuration: '300',
    transitionProperty: 'opacity',
    '&.failed': {
      fill: 'danger-soft',
      stroke: 'danger',
    },
    '&.untested': {
      fill: 'transparent',
      stroke: 'border',
    },
    '&.faint': {
      opacity: 'dim',
    },
    _motionSafe: {
      '&:is(.test, .publish)': {
        transitionDelay: 'wave',
        transitionDuration: '280',
        transitionProperty: 'drawing',
      },
      '&.publish.failed': {
        animationDelay: 'wave',
        animationDuration: '400',
        animationFillMode: 'backwards',
        animationName: 'break',
      },
    },
  }),
  figcaption: css({
    display: 'flex',
    alignItems: 'center',
    justifyContent: 'center',
    columnGap: '20',
    rowGap: '8',
    marginBlockStart: '24',
    color: 'text-muted',
    fontSize: '13',
    flexWrap: 'wrap',
  }),
  run: css({
    fontVariantNumeric: 'tabular-nums',
  }),
  total: css({
    color: 'text',
  }),
  passedKey: css({
    display: 'inline-block',
    border: 'art-2',
    width: '9-6',
    height: '9-6',
    marginInlineEnd: '8',
    background: 'art',
  }),
  failedKey: css({
    display: 'inline-block',
    border: 'danger-2',
    width: '9-6',
    height: '9-6',
    marginInlineEnd: '8',
    background: 'transparent',
  }),
  replay: css({
    cursor: 'pointer',
    minHeight: 'target-min',
    color: 'text',
    textDecoration: 'underline',
    textUnderlineOffset: 'link',
    _motionReduce: {
      display: 'none',
    },
  }),
  skills: css({
    display: 'grid',
    gridTemplateColumns: '5',
    borderBlock: 'line',
    paddingInline: 'band-edge',
    paddingBlock: '12',
    background: 'bg-2',
    _upToLg: {
      gridTemplateColumns: '2',
    },
  }),
  button: css({
    cursor: 'pointer',
    display: 'flex',
    flexDirection: 'column',
    marginInlineEnd: '12',
    marginInlineStart: '-12',
    paddingInline: '12',
    paddingBlock: '16',
    color: 'text-muted',
    fontSize: '13',
    textAlign: 'start',
    overflowWrap: 'anywhere',
    _hover: {
      color: 'text',
      background: 'accent-soft',
    },
    _pressed: {
      color: 'text',
      background: 'accent-soft',
    },
  }),
  score: css({
    color: 'text',
    fontFamily: 'heading',
    fontSize: '24',
    fontVariantNumeric: 'tabular-nums',
    fontWeight: 'title',
    letterSpacing: 'heading',
  }),
  row: css({
    display: 'flex',
    gap: '2',
    marginBlockStart: '6',
    flexWrap: 'wrap',
  }),
  testMark: css({
    display: 'inline-block',
    border: 'art',
    width: '6',
    height: '6',
    margin: '0',
    background: 'art',
    '&.failed': {
      borderColor: 'danger',
      background: 'transparent',
    },
  }),
}
</script>

<template>
  <div class="bench-hero" :class="[styles.benchHero, step]">
    <div class="words"><slot /></div>
    <figure ref="picture" :class="styles.figure">
      <svg
        :class="styles.svg"
        :viewBox="`0 0 ${rex.width * 10} ${rex.height * 10}`"
        role="img"
        :aria-label="labels.summary"
      >
        <rect
          v-for="(t, i) in tests"
          :key="i"
          :class="[styles.rect, step, look(t.failed), { faint: shown !== '' && shown !== t.skill }]"
          :style="{ '--at': wave(i) }"
          :x="(rex.cells[i]?.x ?? 0) * 10 + 1"
          :y="(rex.cells[i]?.y ?? 0) * 10 + 1"
          width="8"
          height="8"
        />
      </svg>
      <figcaption :class="styles.figcaption">
        <span :class="styles.run"
          >{{ date }} <strong :class="styles.total">{{ passed }} / {{ tests.length }}</strong></span
        >
        <span><i :class="styles.passedKey"></i>{{ labels.passed }}</span>
        <span><i class="failed" :class="styles.failedKey"></i>{{ labels.failed }}</span>
        <button type="button" class="replay" :class="styles.replay" @click="play()">{{ labels.replay }}</button>
      </figcaption>
    </figure>
  </div>
  <div class="skills" :class="styles.skills" role="group" :aria-label="labels.list">
    <button
      v-for="s in skills"
      :key="s.name"
      :class="styles.button"
      type="button"
      :aria-pressed="chosen === s.name"
      @pointerenter="pointed = s.name"
      @pointerleave="pointed = ''"
      @click="choose(s.name)"
    >
      {{ s.name }} <span :class="styles.score">{{ s.pass }} / {{ s.total }}</span>
      <span :class="styles.row" aria-hidden="true"
        ><i v-for="n in s.total" :key="n" :class="[styles.testMark, { failed: n > s.pass }]"></i
      ></span>
    </button>
  </div>
</template>
