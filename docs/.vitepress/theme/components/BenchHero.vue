<script setup lang="ts">
// The Benchmarks page's first screen: its Markdown (the headline) beside a rex made of the run's own
// tests, one square each. It acts out the headline's three lines once: the first audit tests the
// squares, its failures turn red, then fixes turn them green, up to today's run, where the tests that
// still fail stay red. Under it each skill has its own row of squares: point at one, or choose it, to
// find its tests in the rex. All words come from the page.
import { computed, onBeforeUnmount, onMounted, ref, useTemplateRef } from 'vue'
import { firstStates, rexCells } from './benchmarks/rex-cells.ts'
import type { State } from './benchmarks/rex-cells.ts'

const { rows, first, date, labels } = defineProps<{
  rows: { name: string; pass: number; total: number }[]
  /** The first audit, and the date of the run in `rows`. */
  first: { date: string; pass: number; total: number }
  date: string
  /** `summary`: the picture in one sentence; `passed`, `failed`: the key; `list`: the skills' accessible name. */
  labels: Record<'failed' | 'list' | 'passed' | 'replay' | 'summary', string>
}>()
defineSlots<{ default: () => unknown }>()

/** The skills with the most tests first. */
const skills = computed(() => rows.toSorted((a, b) => b.total - a.total))
const tests = computed(() =>
  skills.value.flatMap((s) => Array.from({ length: s.total }, (_, i) => ({ skill: s.name, failed: i >= s.pass }))),
)
const rex = computed(() => rexCells(tests.value.length))
const before = computed(() =>
  firstStates(
    tests.value.map((t) => t.failed),
    first,
  ),
)

/** Where the story is: `clear` empties the rex, then a step to each line of the headline; `rest` is today's run. */
type Step = 'clear' | 'fix' | 'publish' | 'rest' | 'test'
/** The steps in order, and how long each takes (ms): under five seconds in all. */
const STORY: readonly (readonly [Step, number])[] = [
  ['clear', 350],
  ['test', 1400],
  ['publish', 1350],
  ['fix', 1700],
]
const step = ref<Step>('rest')
const early = computed(() => step.value !== 'rest' && step.value !== 'fix')
const run = computed(() =>
  early.value ? first : { date, pass: tests.value.filter((t) => !t.failed).length, total: tests.value.length },
)
let timer: ReturnType<typeof setTimeout> | undefined
let observer: IntersectionObserver | undefined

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

/** How a square looks at this step. */
function look(i: number): State {
  const was = before.value[i] ?? 'untested'
  if (!early.value) {
    return tests.value[i]?.failed ? 'failed' : 'passed'
  }
  return step.value === 'publish' || (step.value === 'test' && was === 'passed') ? was : 'untested'
}

/** Which tenth of the rex a square is in, tail to nose: when a step reaches it (hero.css). */
const wave = (i: number): string => `at-${String(Math.floor((10 * (rex.value.cells[i]?.x ?? 0)) / rex.value.width))}`

/** The skill chosen, and the one under the pointer: its tests stand out. '' for none. */
const chosen = ref('')
const pointed = ref('')
const shown = computed(() => (step.value === 'rest' ? pointed.value || chosen.value : ''))
function choose(name: string): void {
  stop()
  chosen.value = chosen.value === name ? '' : name
}

const picture = useTemplateRef<HTMLElement>('picture')
onMounted(() => {
  if (picture.value && !matchMedia('(prefers-reduced-motion: reduce)').matches) {
    observer = new IntersectionObserver(
      (entries) => {
        if (entries.some((e) => e.isIntersecting)) {
          observer?.disconnect()
          play()
        }
      },
      { threshold: 0.5 },
    )
    observer.observe(picture.value)
  }
})
onBeforeUnmount(() => {
  clearTimeout(timer)
  observer?.disconnect()
})
</script>

<template>
  <div class="bench-hero" :class="step">
    <div class="words"><slot /></div>
    <figure ref="picture">
      <svg :viewBox="`0 0 ${rex.width * 10} ${rex.height * 10}`" role="img" :aria-label="labels.summary">
        <rect
          v-for="(t, i) in tests"
          :key="i"
          :class="[
            look(i),
            wave(i),
            { faint: shown !== '' && shown !== t.skill, mended: before[i] !== 'passed' && !t.failed },
          ]"
          :x="(rex.cells[i]?.x ?? 0) * 10 + 1"
          :y="(rex.cells[i]?.y ?? 0) * 10 + 1"
          width="8"
          height="8"
        />
      </svg>
      <figcaption>
        <span class="run"
          >{{ run.date }} <strong>{{ run.pass }} / {{ run.total }}</strong></span
        >
        <span><i></i>{{ labels.passed }}</span>
        <span><i class="failed"></i>{{ labels.failed }}</span>
        <button type="button" class="replay" @click="play()">{{ labels.replay }}</button>
      </figcaption>
    </figure>
  </div>
  <div class="skills" role="group" :aria-label="labels.list">
    <button
      v-for="s in skills"
      :key="s.name"
      type="button"
      :aria-pressed="chosen === s.name"
      @pointerenter="pointed = s.name"
      @pointerleave="pointed = ''"
      @click="choose(s.name)"
    >
      {{ s.name }} <strong>{{ s.pass }} / {{ s.total }}</strong>
      <span class="row" aria-hidden="true"><i v-for="n in s.total" :key="n" :class="{ failed: n > s.pass }"></i></span>
    </button>
  </div>
</template>

<style scoped src="./benchmarks/hero.css"></style>
