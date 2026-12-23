<script setup lang="ts">
// The Events page's first screen: its Markdown (the headline and buttons) beside a photo, a herd of
// dinosaurs along the ground, and under it the next event: its ticket when one is open for
// registration, else what to do meanwhile. All words come from the page.
import { onBeforeUnmount } from 'vue'
import { withBase } from 'vitepress'
import { VPButton } from 'vitepress/theme-without-fonts'
import { DINOS } from './events/dinos.ts'
import { icon, pauseButton, paused } from './home/motion.ts'
import { linkTo } from './links.ts'
import type { NextEvent, Photo } from './events/types.ts'

const { photo, next, labels } = defineProps<{
  photo: Photo
  next: NextEvent
  /** The pause button's two names. */
  labels: { pause: string; play: string }
}>()
defineSlots<{ default: () => unknown }>()

/** The herd, left to right, at one scale. */
const HERD = ['brachio34', 'trike29', 'raptor22', 'spino26', 'para36', 'rex'] as const
const SCALE = 0.45

onBeforeUnmount(() => {
  paused.value = false
})
</script>

<template>
  <div class="dark event-hero">
    <img
      class="photo"
      :src="withBase(photo.src)"
      :alt="photo.alt"
      :width="photo.width"
      :height="photo.height"
      fetchpriority="high"
    />
    <div class="words"><slot /></div>
    <div class="herd" :class="{ hopping: !paused }" aria-hidden="true">
      <svg
        v-for="id in HERD"
        :key="id"
        :width="DINOS[id].width * SCALE"
        :height="DINOS[id].height * SCALE"
        :viewBox="`0 0 ${DINOS[id].width} ${DINOS[id].height}`"
      >
        <path :d="DINOS[id].path" fill-rule="evenodd" />
      </svg>
    </div>
    <button type="button" class="cb-pause" v-bind="pauseButton(labels)">
      <svg viewBox="0 0 12 12" width="12" height="12" aria-hidden="true"><path :d="icon" /></svg>
    </button>
  </div>
  <section class="next" :class="{ ticket: next.date }" aria-labelledby="next">
    <p v-if="next.date" class="date">
      {{ next.date.days }} <small>{{ next.date.month }}</small> <small>{{ next.date.weekdays }}</small>
    </p>
    <div>
      <h2 id="next">{{ next.title }}</h2>
      <p v-if="next.text">{{ next.text }}</p>
      <ul v-if="next.facts">
        <li v-for="f in next.facts" :key="f">{{ f }}</li>
      </ul>
    </div>
    <div class="cb-actions">
      <VPButton
        v-for="(l, i) in next.links"
        :key="l.href"
        tag="a"
        size="medium"
        :theme="i === 0 ? 'brand' : 'alt'"
        :text="l.text"
        v-bind="linkTo(l.href)"
      />
    </div>
  </section>
</template>

<style scoped>
.event-hero {
  position: relative;
  overflow: hidden;
  display: grid;
  align-items: center;
  min-height: var(--cb-event-hero);
  padding: var(--cb-space-64) max(var(--cb-gutter), calc((100% - var(--cb-measure-page)) / 2)) var(--cb-space-96);
  color: var(--cb-text-body);
  background: var(--cb-bg);
}

.event-hero .photo {
  position: absolute;
  inset: 0 0 auto auto;
  width: 62%;
  height: 100%;
  margin: 0;
  object-fit: cover;
  object-position: 50% 62%;
}

.event-hero::after {
  position: absolute;
  inset: 0;
  background:
    linear-gradient(90deg, var(--cb-bg) 38%, transparent 82%), linear-gradient(0deg, var(--cb-bg), transparent 30%);
  content: '';
}

.words,
.herd {
  position: relative;
  z-index: var(--cb-z-1);
}

.words :slotted(h1) {
  max-width: var(--cb-measure-hero);
  margin: 0;
  font-size: var(--cb-font-size-hero);
  line-height: var(--cb-leading-hero);
}

.words :slotted(p) {
  max-width: var(--cb-measure-event);
  margin: var(--cb-space-20) 0 var(--cb-space-32);
  font-size: var(--cb-font-size-18);
}

.herd {
  position: absolute;
  inset: auto var(--cb-gutter) 0;
  display: flex;
  align-items: flex-end;
  justify-content: space-around;
  color: var(--cb-accent);
}

svg {
  flex: none;
  fill: currentcolor;
}

.next {
  display: grid;
  grid-template-columns: minmax(0, 1fr) auto;
  gap: var(--cb-space-24) var(--cb-space-48);
  align-items: center;
  padding: var(--cb-space-36) max(var(--cb-gutter), calc((100% - var(--cb-measure-page)) / 2));
  background: var(--cb-accent-soft);
}

.next h2 {
  margin: 0;
  padding: 0;
  border: 0;
  font-size: var(--cb-font-size-fluid-22-3vw-32);
  line-height: var(--cb-leading-tight);
}

.next p {
  max-width: var(--cb-measure-lead);
  margin: var(--cb-space-12) 0 0;
}

.next ul {
  display: flex;
  flex-wrap: wrap;
  gap: var(--cb-space-4) var(--cb-space-24);
  margin: var(--cb-space-16) 0 0;
  padding: 0;
  list-style: none;
  font-weight: var(--cb-weight-title);
  color: var(--cb-text);
}

.next ul li {
  margin: 0;
}

.next.ticket {
  grid-template-columns: auto minmax(0, 1fr) auto;
}

.next .date {
  margin: 0;
  font-family: var(--cb-font-heading);
  font-size: var(--cb-font-size-poster);
  line-height: var(--cb-leading-hero);
  letter-spacing: var(--cb-tracking-heading);
  color: var(--cb-accent);
}

small {
  display: block;
  font-size: var(--cb-font-size-18);
  line-height: var(--cb-leading-title);
  letter-spacing: normal;
  color: var(--cb-text);
}

@media (prefers-reduced-motion: no-preference) {
  .hopping svg {
    animation: hop var(--cb-duration-1000) steps(1) infinite;
  }

  .hopping svg:nth-child(2n) {
    animation-direction: reverse;
  }
}

@keyframes hop {
  50% {
    transform: translateY(-5%);
  }
}

@media (width <= 960px) {
  .event-hero {
    display: block;
    min-height: 0;
    padding: 0 var(--cb-gutter) var(--cb-space-96);
  }

  .event-hero .photo {
    position: static;
    width: calc(100% + 2 * var(--cb-gutter));
    max-width: none;
    height: var(--cb-reel-height);
    margin: 0 calc(-1 * var(--cb-gutter));
  }

  .event-hero::after {
    inset: 0 0 auto;
    height: var(--cb-reel-height);
    background: linear-gradient(0deg, var(--cb-bg), transparent 45%);
  }

  .herd svg:nth-child(n + 3):nth-child(-n + 5) {
    display: none;
  }

  .next,
  .next.ticket {
    grid-template-columns: minmax(0, 1fr);
  }
}
</style>
