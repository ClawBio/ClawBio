<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { computed, onBeforeUnmount, onMounted, shallowRef, useId, useTemplateRef } from 'vue'
import { zeroToOne } from '../shared/numbers.ts'
import type { Ref, VNode } from 'vue'
import { calm } from '../../scripts/dom.ts'
import { fill } from '../shared/text.ts'
import { HEIGHT, WIDTH, randomFrom } from './draw.ts'
import type { Visual } from './draw.ts'
import { lengthOf, momentAt } from './timeline.ts'
import type { Demo } from './timeline.ts'
import { CHARTS } from './visuals/charts.ts'
import { GENOME } from './visuals/genome.ts'
import { LISTS } from './visuals/lists.ts'

const VISUALS: Readonly<Record<string, Visual<never>>> = { ...CHARTS, ...GENOME, ...LISTS }

function drawVisual(name: string, progress: number, settings: never, seed: string): VNode[] {
  return VISUALS[name]?.(zeroToOne(progress), settings, randomFrom(seed)) ?? []
}

interface Player {
  time: Ref<number>
  playing: Ref<boolean>
  replay: () => void
}

function usePlayer(length: () => number, stage: Readonly<Ref<HTMLElement | null>>): Player {
  const time = shallowRef(length())
  const playing = shallowRef(false)
  let frame = 0
  let last = 0
  let seen: IntersectionObserver | undefined
  const replay = (): void => {
    time.value = 0
    playing.value = true
  }
  const tick = (now: number): void => {
    frame = requestAnimationFrame(tick)
    if (playing.value) {
      time.value = (time.value + Math.min(0.1, (now - last) / 1000)) % length()
    }
    last = now
  }
  onMounted(() => {
    if (!calm()) {
      replay()
    }
    seen = new IntersectionObserver((entries) => {
      cancelAnimationFrame(frame)
      if (entries.some((e) => e.isIntersecting)) {
        last = performance.now()
        frame = requestAnimationFrame(tick)
      }
    })
    if (stage.value) {
      seen.observe(stage.value)
    }
  })
  onBeforeUnmount(() => {
    cancelAnimationFrame(frame)
    seen?.disconnect()
  })
  return { time, playing, replay }
}

const { demo, name, words } = defineProps<{
  demo: Demo
  name: string
  words: Record<
    | 'agent'
    | 'load'
    | 'pause'
    | 'play'
    | 'ran'
    | 'read'
    | 'replay'
    | 'result'
    | 'runs'
    | 'starting'
    | 'step'
    | 'title'
    | 'type',
    string
  >
}>()

const titleId = useId()
const stage = useTemplateRef<HTMLElement>('stage')
const steps = computed(() => [`${words.load} ${name}`, `${words.read} ${demo.file}`, ...demo.steps])
const total = computed(() => lengthOf(steps.value.length))
const { time, playing, replay } = usePlayer(() => total.value, stage)
const now = computed(() => momentAt(time.value, `/${name}`, demo.ask, steps.value.length))
const command = computed(() => now.value.typed.split(' ')[0] ?? '')
const progress = computed(() => {
  const { answering, done, finished } = now.value
  const n = steps.value.length
  if (!answering) {
    return words.starting
  }
  return finished ? fill(words.ran, { total: n }) : fill(words.step, { n: Math.min(n, done + 1), total: n })
})
const stepClass = (i: number): string => {
  if (i < now.value.done) {
    return 'ok'
  }
  return i === now.value.done && now.value.answering ? 'going' : 'waiting'
}
const picture = (): VNode[] => drawVisual(demo.visual, now.value.drawn, demo.settings, name)

const styles = {
  home: css({
    marginInline: '0',
    marginBlock: '24',
  }),
  demo: css({
    border: 'line',
    borderRadius: 'sm',
    fontSize: '14',
    lineHeight: 'text',
    background: 'bg',
    overflow: 'hidden',
  }),
  top: css({
    display: 'flex',
    gap: '12',
    alignItems: 'center',
    justifyContent: 'space-between',
    borderBlockEnd: 'line',
    paddingInline: '16',
    paddingBlock: '9-6',
    color: 'text-muted',
    fontSize: '13',
    background: 'bg-2',
  }),
  command: css({
    color: 'accent',
    fontFamily: 'mono',
    fontSize: '13',
  }),
  log: css({
    display: 'flex',
    gap: '12',
    flexDirection: 'column',
    justifyContent: 'flex-end',
    height: 'demo-height',
    padding: '16',
    overflow: 'hidden',
  }),
  user: css({
    alignSelf: 'flex-end',
    border: 'line',
    borderRadius: 'sm',
    maxWidth: '85%',
    paddingInline: '12',
    paddingBlock: '9-6',
    color: 'text',
    background: 'bg-3',
  }),
  file: css({
    display: 'block',
    border: 'line',
    width: 'fit-content',
    marginBlockStart: '8',
    paddingInline: '8',
    paddingBlock: '2',
    color: 'text-body',
    fontFamily: 'mono',
    fontSize: '12',
    background: 'bg',
    overflowWrap: 'anywhere',
  }),
  arrives: css({
    transform: 'down-16',
    opacity: '0',
    '&.on': {
      transform: 'none',
      opacity: '1',
      transitionDuration: '500',
      transitionProperty: 'transform',
      transitionTimingFunction: 'standard',
    },
  }),
  who: css({
    margin: '0',
    color: 'text-muted',
    fontSize: '13',
  }),
  runs: css({
    border: 'line',
    borderRadius: 'sm',
    marginBlockStart: '8',
    paddingInline: '12',
    paddingBlock: '8',
    background: 'bg-2',
  }),
  status: css({
    display: 'flex',
    justifyContent: 'space-between',
    margin: '0',
  }),
  count: css({
    color: 'text-muted',
    fontSize: '13',
  }),
  steps: css({
    display: 'grid',
    gap: '4',
    marginInline: '0',
    marginBlockEnd: '0',
    marginBlockStart: '8',
    padding: '0',
    fontFamily: 'mono',
    fontSize: '13',
    listStyle: 'none',
  }),
  step: css({
    margin: '0',
    _before: {
      display: 'inline-block',
      width: 'glyph',
      height: 'glyph',
      marginInlineEnd: '8',
      verticalAlign: 'middle',
      background: 'accent',
      mask: 'check',
      content: 'empty',
    },
    '&.going': {
      _before: {
        maskImage: 'dots',
      },
    },
    '&.waiting': {
      visibility: 'hidden',
    },
  }),
  drawing: css({
    display: 'block',
    border: 'line',
    borderRadius: 'sm',
    maxWidth: 'full',
    width: 'auto',
    height: 'demo-visual',
    marginBlockStart: '8',
    padding: '6',
    background: 'bg-2',
  }),
  answer: css({
    borderInlineStart: 'accent-2',
    margin: '0',
    paddingInlineStart: '12',
    color: 'text',
  }),
  field: css({
    display: 'flex',
    gap: '0',
    alignItems: 'center',
    borderBlockStart: 'line',
    minHeight: '48',
    paddingInline: '16',
    paddingBlock: '9-6',
    color: 'text-muted',
    background: 'bg-2',
    overflow: 'hidden',
    whiteSpace: 'pre',
  }),
  caret: css({
    flex: 'none',
    width: 'line-2',
    height: '16',
    marginInlineStart: 'line',
    background: 'accent',
  }),
  controls: css({
    display: 'flex',
    gap: '12',
    alignItems: 'center',
    borderBlockStart: 'line',
    paddingInline: '16',
    paddingBlock: '9-6',
    background: 'bg-2',
    flexWrap: 'wrap',
  }),
  input: css({
    flex: '1',
    minWidth: '64',
    height: 'target-min',
    accentColor: 'accent',
  }),
  note: css({
    color: 'text-muted',
    fontSize: '12',
  }),
}
</script>

<template>
  <section :class="styles.home" :aria-label="words.title">
    <div ref="stage" class="demo" :class="styles.demo">
      <div :class="styles.top">
        <span :id="titleId">{{ words.title }}</span><span :class="styles.command">{{ `/${name}` }}</span>
      </div>
      <div :class="styles.log">
        <div :class="[styles.user, styles.arrives, { on: now.sent }]">
          <span :class="styles.command">{{ `/${name}` }}</span> {{ demo.ask
          }}<span :class="styles.file">{{ demo.file }}</span>
        </div>
        <div :class="[styles.arrives, { on: now.answering }]">
          <p :class="styles.who">{{ words.agent }}</p>
          <div :class="styles.runs">
            <p :class="styles.status">
              {{ words.runs }}<span :class="styles.count">{{ progress }}</span>
            </p>
            <ol :class="styles.steps">
              <li v-for="(s, i) in steps" :key="s" :class="[styles.step, stepClass(i)]">{{ s }}</li>
            </ol>
          </div>
          <svg
            :class="styles.drawing"
            v-bind="now.drawn > 0 ? {} : { hidden: true }"
            :viewBox="`0 0 ${WIDTH} ${HEIGHT}`"
            role="img"
            :aria-label="fill(words.result, { result: demo.result })"
          >
            <component :is="picture" />
          </svg>
          <p :class="[styles.answer, styles.arrives, { on: now.answered }]">{{ demo.result }}</p>
        </div>
      </div>
      <div :class="styles.field" aria-hidden="true">
        <template v-if="now.typed">
          <span :class="styles.command">{{ command }}</span>{{ now.typed.slice(command.length)
          }}<span class="caret" :class="styles.caret"></span>
        </template>
        <template v-else>{{ words.type }}</template>
      </div>
      <div class="controls" :class="styles.controls">
        <button type="button" class="small-control" @click="playing = !playing">
          {{ playing ? words.pause : words.play }}
        </button>
        <input
          v-model.number="time"
          :class="styles.input"
          type="range"
          min="0"
          :max="total"
          step="0.1"
          :aria-labelledby="titleId"
        />
        <button type="button" class="small-control" @click="replay">{{ words.replay }}</button>
        <span :class="styles.note">{{ demo.note }}</span>
      </div>
    </div>
  </section>
</template>
