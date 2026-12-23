<script setup lang="ts">
// One slide of a SlideDeck, shown when it is the deck's current slide (`n`, from 0). `kind` picks
// the deck's two set slides: `title` (the ClawBio Workshop badge, the title in the default slot, the
// subtitle and the byline) and `part` ("Part N" over the part's title; what follows the title goes
// in the `after` slot). Left out, the slide holds its default slot.
import { inject, ref } from 'vue'
import { withBase } from 'vitepress'
import { CURRENT_SLIDE } from './slide-deck.ts'

const {
  n,
  kind = '',
  subtitle = '',
  part = 0,
} = defineProps<{ n: number; kind?: '' | 'title' | 'part'; subtitle?: string; part?: number }>()
defineSlots<{ default: () => unknown; after?: () => unknown }>()
const current = inject(CURRENT_SLIDE, ref(0))
const KIND_CLASS = { '': '', title: 'title-slide center', part: 'section-slide center' } as const
</script>

<template>
  <div class="slide" :class="[{ active: current === n }, KIND_CLASS[kind]]">
    <div class="slide-inner">
      <template v-if="kind === 'title'">
        <div class="title-badge">
          <img :src="withBase('/img/clawbio-logo.jpeg')" alt="ClawBio logo" width="22" height="22" />ClawBio Workshop
        </div>
        <h1><slot /></h1>
        <p class="big">{{ subtitle }}</p>
        <p>Dr Manuel Corpas &middot; University of Westminster &middot; 2026</p>
      </template>
      <template v-else-if="kind === 'part'">
        <p class="big u-c-accent2">Part {{ part }}</p>
        <h1><slot /></h1>
        <slot name="after" />
      </template>
      <slot v-else />
    </div>
  </div>
</template>
