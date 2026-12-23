<script setup lang="ts">
// The map of the community page's year (EventTrail.vue): the cities and the roads between them, or
// London close up, and the rex. One map grows out of the other as the rex comes into London.
import { computed } from 'vue'
import PixelRex from './PixelRex.vue'
import { SPOTS, londonPath } from './community/london.ts'
import type { SpotName } from './community/london.ts'
import { CITIES, landPath, roads } from './community/map.ts'
import type { CityName } from './community/map.ts'
import { layers } from './community/walk.ts'
import type { Pose } from './community/walk.ts'

const { rex } = defineProps<{
  rex: Pose
  /** The cities in the order it goes to them. */
  route: readonly CityName[]
  /** The city, and the part of London, that it is at. */
  at: { city: CityName | undefined; spot: SpotName | undefined }
  label: string
}>()

const maps = computed(() => layers(rex.close))
const cities = Object.entries(CITIES).map(([name, c]) => ({ name, at: c }))
const spots = Object.entries(SPOTS).map(([name, c]) => ({ name, at: c }))
</script>

<template>
  <svg class="year" viewBox="0 0 1060 470" role="img" :aria-label="label">
    <defs>
      <pattern id="land-dots" width="10" height="10" patternUnits="userSpaceOnUse">
        <path class="dot" d="M2 2h6v6h-6z" />
      </pattern>
    </defs>
    <g v-show="maps.world.opacity > 0" v-bind="maps.world">
      <path :d="landPath" fill="url(#land-dots)" />
      <path v-for="d in roads(route)" :key="d" class="road" :d="d" />
      <g v-for="c in cities" :key="c.name" class="city" :class="{ on: c.name === at.city }">
        <path :d="`M${c.at.x - 7} ${c.at.y - 7}h14v14h-14z`" />
        <text
          :opacity="Math.max(0, 1 - rex.close * 3)"
          :x="c.at.x + c.at.dx"
          :y="c.at.y + c.at.dy"
          :text-anchor="c.at.anchor"
        >
          {{ c.name }}
        </text>
      </g>
    </g>
    <g v-show="maps.london.opacity > 0" v-bind="maps.london">
      <path class="ground" d="M0 0h1060v470h-1060z" />
      <path :d="londonPath" fill="url(#land-dots)" />
      <g v-for="c in spots" :key="c.name" class="city" :class="{ on: c.name === at.spot }">
        <path :d="`M${c.at.x - 7} ${c.at.y - 7}h14v14h-14z`" />
        <text :x="c.at.x + c.at.dx" :y="c.at.y + c.at.dy" :text-anchor="c.at.anchor">
          {{ c.name }}
        </text>
      </g>
    </g>
    <g class="trek" :transform="`translate(${rex.x} ${rex.y})${rex.left ? ' scale(-1 1)' : ''}`">
      <svg x="-34" y="-58" width="68" height="53" aria-hidden="true"><PixelRex /></svg>
    </g>
  </svg>
</template>

<style scoped src="./community/trail-map.css"></style>
