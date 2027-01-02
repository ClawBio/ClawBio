<script setup lang="ts">
import { withBase } from '../shared/links.ts'

const {
  index,
  kind = '',
  subtitle = '',
  part = 0,
} = defineProps<{
  index: number
  kind?: '' | 'title' | 'part'
  subtitle?: string
  part?: number
}>()
defineSlots<{ default: () => unknown; after?: () => unknown }>()
const WORDS = {
  logo: 'ClawBio logo',
  workshop: 'ClawBio Workshop',
  speaker: 'Dr Manuel Corpas · University of Westminster · 2026',
  part: 'Part',
}
const KIND_CLASS = { '': '', title: 'title-slide center', part: 'section-slide center' } as const
</script>

<template>
  <section
    class="slide"
    :aria-label="`Slide ${index + 1}`"
    data-scroller=""
    :class="[{ active: index === 0 }, KIND_CLASS[kind]]"
  >
    <div class="slide-inner">
      <template v-if="kind === 'title'">
        <div class="title-badge">
          <img :src="withBase('/img/clawbio-logo.jpeg')" :alt="WORDS.logo" width="22" height="22" />{{ WORDS.workshop }}
        </div>
        <h1>
          <slot /> <span class="big">{{ subtitle }}</span>
        </h1>
        <p>{{ WORDS.speaker }}</p>
      </template>
      <template v-else-if="kind === 'part'">
        <h2>
          <span class="big blue">{{ WORDS.part }} {{ part }}</span> <slot />
        </h2>
        <slot name="after" />
      </template>
      <slot v-else />
    </div>
  </section>
</template>
