<script setup lang="ts">
// A year of events as a walk: a rex crosses a dotted map from one city to the next, with a card
// for the event it stands at. The map stays on the screen while the page scrolls through the year;
// or choose an event, or play the year from its start. In London the map moves close, and the rex
// walks from one part of the city to another. At an event without a place, which was online, it
// paces up and down. All words come from the page's Markdown.
import { computed, useTemplateRef } from 'vue'
import { withBase } from 'vitepress'
import PixelRex from './PixelRex.vue'
import TrailMap from './TrailMap.vue'
import { linkTo } from './links.ts'
import type { Link } from './links.ts'
import type { SpotName } from './community/london.ts'
import type { CityName } from './community/map.ts'
import { useYear } from './community/use-year.ts'

export interface Stop {
  /** "19 Mar" */
  date: string
  /** The event's name on its button. */
  short: string
  title: string
  venue: string
  text: string
  place?: CityName
  /** Which part of London. */
  spot?: SpotName
  /** A number worth its own line. */
  figure?: string
  /** A site path, 800 by 450. */
  image?: string
  links: readonly Link[]
}

const { stops, labels } = defineProps<{
  stops: readonly [Stop, ...Stop[]]
  /** `map`, `list`: accessible names; `online`: shown on the map while the event has no place. */
  labels: { play: string; pause: string; online: string; map: string; list: string }
}>()

const route = computed(() => stops.flatMap((s) => (s.place ? [s.place] : [])))
const { at, playing, moving, scrolled, rex, passed, play, choose } = useYear(() => stops, {
  trail: useTemplateRef<HTMLElement>('trail'),
  stage: useTemplateRef<HTMLElement>('stage'),
  buttons: useTemplateRef<HTMLElement[]>('buttons'),
})
const stop = computed(() => stops[at.value] ?? stops[0])
const where = computed(() => ({ city: stop.value.place, spot: stop.value.spot }))
</script>

<template>
  <div ref="trail" class="trail">
    <div ref="stage" class="stage">
      <button type="button" class="play" @click="play">{{ playing ? labels.pause : labels.play }}</button>
      <div class="trip">
        <div class="map" :class="{ running: moving }">
          <TrailMap :rex="rex" :route="route" :at="where" :label="labels.map" />
          <p v-if="!stop.place" class="online">{{ labels.online }}</p>
        </div>
        <article class="stop" :aria-live="scrolled ? 'off' : 'polite'">
          <div class="picture">
            <img v-if="stop.image" :src="withBase(stop.image)" alt="" width="800" height="450" decoding="async" />
            <PixelRex v-else />
          </div>
          <div class="words">
            <p class="date">{{ stop.date }}</p>
            <h3>{{ stop.title }}</h3>
            <p>{{ stop.venue }}. {{ stop.text }}</p>
            <p v-if="stop.figure" class="figure">{{ stop.figure }}</p>
            <p class="links">
              <a v-for="l in stop.links" :key="l.href" v-bind="linkTo(l.href)">{{ l.text }}</a>
            </p>
          </div>
        </article>
      </div>
      <div class="stops" role="group" :aria-label="labels.list">
        <button
          v-for="(s, i) in stops"
          :key="s.short"
          ref="buttons"
          type="button"
          :aria-pressed="i === at"
          @click="choose(i)"
        >
          <small>{{ s.date.replace(/ \d{4}$/u, '') }}</small> {{ s.short }}
        </button>
      </div>
      <svg class="passed" viewBox="0 0 100 1" preserveAspectRatio="none" aria-hidden="true">
        <rect :width="passed * 100" height="1" />
      </svg>
    </div>
    <!-- The scrolling each event takes while the map stays put. -->
    <div v-for="s in stops" :key="s.short" class="share" aria-hidden="true" />
  </div>
</template>

<style scoped src="./community/trail.css"></style>
