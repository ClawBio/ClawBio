<script setup lang="ts">
// The landing page's first screen: its Markdown (the headline and the links) over the helix, with a
// box that types out what someone might ask and names the skill that answers. The box is an
// illustration, not a form: its one button, from the page, copies the prompt that sets ClawBio up.
import { computed, onBeforeUnmount, onMounted, useTemplateRef } from 'vue'
import { startHelix } from './home/helix.ts'
import { icon, pauseButton, paused } from './home/motion.ts'
import { useTyping } from './home/use-typing.ts'
import type { Example } from './home/use-typing.ts'

const { examples, agents, labels } = defineProps<{
  examples: readonly Example[]
  /** The agents and editors that run skills: the box names a different one each time. */
  agents: readonly string[]
  /** "in {agent}", "Ran", and the pause button's two names. */
  labels: { where: string; ran: string; pause: string; play: string }
}>()
defineSlots<{ default: () => unknown; copy: () => unknown; actions: () => unknown }>()

const canvas = useTemplateRef<HTMLCanvasElement>('canvas')
const stage = useTemplateRef<HTMLElement>('stage')
const { example, typed, answered, turn } = useTyping(() => examples)
const where = computed(() => labels.where.replace('{agent}', agents[turn.value % agents.length] ?? ''))
let stop: (() => void) | null = null
let timer: ReturnType<typeof setTimeout> | undefined
onMounted(() => {
  // After the page has started, not as part of it: a slow phone answers a tap sooner.
  timer = setTimeout(() => {
    if (canvas.value && stage.value) {
      stop = startHelix(canvas.value, stage.value)
    }
  }, 0)
})
onBeforeUnmount(() => {
  clearTimeout(timer)
  paused.value = false
  stop?.()
})
</script>

<template>
  <div ref="stage" class="hero">
    <canvas ref="canvas" aria-hidden="true"></canvas>
    <div class="words">
      <slot />
      <div class="ask">
        <p class="typed">{{ typed }}<span v-if="!paused" class="caret"></span></p>
        <p class="ran">
          <template v-if="answered">
            <span class="tick"></span>{{ labels.ran }} <b>{{ example.skill }}</b><span class="result">{{
              example.result
            }}</span>
          </template>
        </p>
        <div class="row">
          <span class="where">{{ where }}</span>
          <slot name="copy" />
        </div>
      </div>
      <div class="actions"><slot name="actions" /></div>
    </div>
    <button type="button" class="cb-pause" v-bind="pauseButton(labels)">
      <svg viewBox="0 0 12 12" width="12" height="12" fill="currentColor" aria-hidden="true">
        <path :d="icon" />
      </svg>
    </button>
  </div>
</template>

<style scoped>
.hero {
  position: relative;
  overflow: hidden;
  min-height: calc(var(--cb-viewport-min) - var(--cb-nav-height));
  padding: var(--cb-hero-top) var(--cb-gutter) var(--cb-hero-bottom);
}

canvas {
  --ink-1: var(--cb-helix-1);
  --ink-2: var(--cb-helix-2);
  --ink-3: var(--cb-helix-3);
  --ink-4: var(--cb-helix-4);
  --ink-5: var(--cb-helix-5);

  position: absolute;
  inset: 0;
  width: 100%;
  height: 100%;
  font-family: var(--cb-font-mono);
  pointer-events: none;
}

.words {
  position: relative;
  display: flex;
  flex-direction: column;
  align-items: center;
  max-width: var(--cb-measure-wide);
  margin: 0 auto;
  text-align: center;
}

/* the links: one row */
.actions {
  display: flex;
  flex-wrap: wrap;
  gap: var(--cb-space-12);
  justify-content: center;
  margin-top: var(--cb-space-24);
}

.ask {
  width: 100%;
  max-width: var(--cb-measure-prompt);
  margin-top: var(--cb-space-32);
  border: var(--cb-border-width) solid var(--cb-border);
  border-radius: var(--cb-radius-2xl);
  text-align: start;
  background: var(--cb-raised);
}

.ask .typed {
  min-height: var(--cb-space-48);
  margin: 0;
  padding: var(--cb-space-20) var(--cb-space-20) 0;
  font-size: var(--cb-font-size-16);
  color: var(--cb-text);
}

.caret {
  display: inline-block;
  width: var(--cb-border-width-2);
  height: var(--cb-space-20);
  vertical-align: text-bottom;
  background: var(--cb-accent);
  animation: caret var(--cb-duration-1000) steps(1) infinite;
}

.ask .ran {
  min-height: var(--cb-space-36);
  margin: 0;
  padding: var(--cb-space-4) var(--cb-space-20) var(--cb-space-12);
  font-size: var(--cb-font-size-13);
  line-height: var(--cb-leading-normal);
  color: var(--cb-text-muted);
}

.ran b {
  font-weight: inherit;
  color: var(--cb-text);
}

.tick::before {
  margin-inline-end: var(--cb-space-8);
  color: var(--cb-accent);
  content: '✓' / '';
}

.result::before {
  content: ' · ';
}

.row {
  display: flex;
  gap: var(--cb-space-8);
  align-items: center;
  justify-content: space-between;
  padding: var(--cb-space-12) var(--cb-space-12) var(--cb-space-12) var(--cb-space-20);
  border-top: var(--cb-border-width) solid var(--cb-border);
}

.where {
  font-size: var(--cb-font-size-13);
  color: var(--cb-text-muted);
}

@keyframes caret {
  50% {
    opacity: 0;
  }
}

/* room for two lines each, so nothing below moves */
@media (width <= 768px) {
  .ask .typed {
    min-height: calc(5 * var(--cb-space-16));
  }

  .ask .ran {
    min-height: var(--cb-space-64);
  }
}

@media (prefers-reduced-motion: reduce) {
  .caret {
    animation: none;
  }
}
</style>
