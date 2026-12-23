<script setup lang="ts">
// A workshop slide deck (home/workshop-*.md, `layout: page`): progress bar, slide counter, the
// slides (default slot, a Slide each) and the Prev and Next buttons, all in the page's <main>
// (named by the page's title), so the deck's controls sit in a landmark.
import { provide } from 'vue'
import { useData } from 'vitepress'
import { CURRENT_SLIDE, useSlideDeck } from './slide-deck.ts'
import './deck.css'

const { total } = defineProps<{ total: number }>()
defineSlots<{ default: () => unknown }>()
const { title } = useData()
const deck = useSlideDeck(total)
provide(CURRENT_SLIDE, deck.current)
</script>

<template>
  <main class="cb-root-main" :aria-label="title">
    <div class="cb-root vp-raw">
      <div class="cb-deck">
        <svg class="progress" aria-hidden="true"><rect :width="`${deck.progress.value}%`" height="100%" /></svg>
        <div class="counter">{{ deck.counter.value }}</div>

        <div class="deck">
          <slot />
        </div>

        <div class="controls">
          <button type="button" :disabled="deck.current.value === 0" @click="deck.go(-1)">&larr; Prev</button>
          <button type="button" :disabled="deck.current.value === deck.total - 1" @click="deck.go(1)">
            Next &rarr;
          </button>
        </div>
      </div>
    </div>
  </main>
</template>
