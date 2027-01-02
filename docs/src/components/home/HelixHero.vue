<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { computed, onBeforeUnmount, onMounted, useTemplateRef } from 'vue'
import { fill } from '../shared/text.ts'
import { startHelix } from './helix.ts'
import { PauseButton, paused } from '../shared/motion.ts'
import { useTyping } from './use-typing.ts'
import type { Example } from './use-typing.ts'

const { examples, agents, labels } = defineProps<{
  examples: readonly Example[]
  agents: readonly string[]
  labels: { where: string; ran: string; pause: string; play: string }
}>()
defineSlots<{ default: () => unknown; copy: () => unknown; actions: () => unknown }>()

const canvas = useTemplateRef<HTMLCanvasElement>('canvas')
const stage = useTemplateRef<HTMLElement>('stage')
const { example, typed, answered, turn } = useTyping(() => examples)
const where = computed(() => fill(labels.where, { agent: agents[turn.value % agents.length] ?? '' }))
let stop: (() => void) | null = null
let timer: ReturnType<typeof setTimeout> | undefined
onMounted(() => {
  timer = setTimeout(() => {
    if (canvas.value && stage.value) {
      stop = startHelix(canvas.value, stage.value)
    }
  }, 0)
})
onBeforeUnmount(() => {
  clearTimeout(timer)
  stop?.()
})

const styles = {
  hero: css({
    position: 'relative',
    minHeight: 'below-nav-min',
    paddingInline: 'gutter',
    paddingBlockEnd: 'hero-bottom',
    paddingBlockStart: 'hero-top',
    overflow: 'hidden',
  }),
  canvas: css({
    inset: '0',
    position: 'absolute',
    width: 'full',
    height: 'full',
    fontFamily: 'mono',
    '--ink-1': '{colors.helix-1}',
    '--ink-2': '{colors.helix-2}',
    '--ink-3': '{colors.art}',
    '--ink-4': '{colors.helix-4}',
    '--ink-5': '{colors.helix-5}',
    pointerEvents: 'none',
  }),
  words: css({
    display: 'flex',
    position: 'relative',
    alignItems: 'center',
    flexDirection: 'column',
    maxWidth: 'measure-wide',
    marginInline: 'auto',
    marginBlock: '0',
    textAlign: 'center',
  }),
  ask: css({
    border: 'line',
    borderRadius: '2xl',
    maxWidth: 'measure-prompt',
    width: 'full',
    marginBlockStart: '32',
    textAlign: 'start',
    background: 'bg-2',
  }),
  typed: css({
    minHeight: '48',
    margin: '0',
    paddingInline: '20',
    paddingBlockEnd: '0',
    paddingBlockStart: '20',
    color: 'text',
    fontSize: '16',
    _upToMd: {
      minHeight: '80',
    },
  }),
  caret: css({
    display: 'inline-block',
    width: 'line-2',
    height: '20',
    verticalAlign: 'text-bottom',
    background: 'accent',
    animation: 'caret',
    _motionReduce: {
      animationName: 'none',
    },
  }),
  ran: css({
    minHeight: '36',
    margin: '0',
    paddingInline: '20',
    paddingBlockEnd: '12',
    paddingBlockStart: '4',
    color: 'text-muted',
    fontSize: '13',
    lineHeight: 'text',
    _upToMd: {
      minHeight: '64',
    },
  }),
  tick: css({
    marginInlineEnd: '8',
    color: 'accent',
    verticalAlign: 'middle',
  }),
  skill: css({
    color: 'text',
    fontWeight: 'inherit',
  }),
  result: css({
    _before: {
      content: 'dot',
    },
  }),
  row: css({
    display: 'flex',
    gap: '8',
    alignItems: 'center',
    justifyContent: 'space-between',
    borderBlockStart: 'line',
    paddingBlock: '12',
    paddingInlineEnd: '12',
    paddingInlineStart: '20',
  }),
  where: css({
    color: 'text-muted',
    fontSize: '13',
  }),
  actions: css({
    display: 'flex',
    gap: '12',
    justifyContent: 'center',
    marginBlockStart: '24',
    flexWrap: 'wrap',
  }),
}
</script>

<template>
  <div ref="stage" class="hero" :class="styles.hero">
    <canvas ref="canvas" :class="styles.canvas" aria-hidden="true"></canvas>
    <div class="words" :class="styles.words">
      <slot />
      <div class="ask" :class="styles.ask">
        <p class="typed" :class="styles.typed">
          {{ typed }}<span v-if="!paused" class="caret" :class="styles.caret"></span>
        </p>
        <p :class="styles.ran">
          <template v-if="answered">
            <span class="icon-check" :class="styles.tick" aria-hidden="true"></span>{{ labels.ran }}
            <b :class="styles.skill">{{ example.skill }}</b><span :class="styles.result">{{ example.result }}</span>
          </template>
        </p>
        <div :class="styles.row">
          <span :class="styles.where">{{ where }}</span>
          <slot name="copy" />
        </div>
      </div>
      <div :class="styles.actions"><slot name="actions" /></div>
    </div>
    <PauseButton class="cb-pause" :pause="labels.pause" :play="labels.play" />
  </div>
</template>
