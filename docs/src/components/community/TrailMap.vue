<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { computed } from 'vue'
import PixelRex from '../shared/PixelRex.vue'
import { CITIES, SPOTS, landPath, layers, londonPath, roads } from './trail-map.ts'
import type { CityName, Pose, SpotName } from './trail-map.ts'

const { rex } = defineProps<{
  rex: Pose
  route: readonly CityName[]
  at: { city: CityName | undefined; spot: SpotName | undefined }
  label: string
}>()

const maps = computed(() => layers(rex.zoom))
const cities = Object.entries(CITIES).map(([name, c]) => ({ name, at: c }))
const spots = Object.entries(SPOTS).map(([name, c]) => ({ name, at: c }))

const styles = {
  year: css({
    display: 'block',
    width: 'full',
  }),
  dot: css({
    fill: 'land',
  }),
  road: css({
    strokeDasharray: 'dots',
    strokeWidth: 'art-2',
    fill: 'none',
    stroke: 'accent',
  }),
  city: css({
    strokeWidth: 'art-3',
    fill: 'bg',
    stroke: 'accent',
    '&.on': {
      fill: 'accent',
    },
  }),
  cityName: css({
    strokeWidth: 'art-6',
    fill: 'text',
    stroke: 'bg',
    fontSize: '19-2',
    fontWeight: 'title',
    paintOrder: 'stroke',
    '&.on': {
      fill: 'accent',
    },
    _upToPhone: {
      translate: 'down-8',
      strokeWidth: 'art-12',
      fontSize: '40',
    },
  }),
  ground: css({
    fill: 'bg',
  }),
  trek: css({
    color: 'text',
  }),
  trekRex: css({
    overflow: 'visible',
  }),
  rex: css({
    overflow: 'visible',
  }),
}
</script>

<template>
  <svg :class="styles.year" viewBox="0 0 1060 470" role="img" :aria-label="label">
    <defs>
      <pattern id="land-dots" width="10" height="10" patternUnits="userSpaceOnUse">
        <path :class="styles.dot" d="M2 2h6v6h-6z" />
      </pattern>
    </defs>
    <g v-show="maps.world.opacity > 0" v-bind="maps.world">
      <path :d="landPath" fill="url(#land-dots)" />
      <path v-for="d in roads(route)" :key="d" :class="styles.road" :d="d" />
      <g v-for="c in cities" :key="c.name">
        <path :class="[styles.city, { on: c.name === at.city }]" :d="`M${c.at.x - 7} ${c.at.y - 7}h14v14h-14z`" />
        <text
          :class="[styles.cityName, { on: c.name === at.city }]"
          :opacity="Math.max(0, 1 - rex.zoom * 3)"
          :x="c.at.x + c.at.dx"
          :y="c.at.y + c.at.dy"
          :text-anchor="c.at.anchor"
        >
          {{ c.name }}
        </text>
      </g>
    </g>
    <g v-show="maps.london.opacity > 0" v-bind="maps.london">
      <path :class="styles.ground" d="M0 0h1060v470h-1060z" />
      <path :d="londonPath" fill="url(#land-dots)" />
      <g v-for="c in spots" :key="c.name">
        <path :class="[styles.city, { on: c.name === at.spot }]" :d="`M${c.at.x - 7} ${c.at.y - 7}h14v14h-14z`" />
        <text
          :class="[styles.cityName, { on: c.name === at.spot }]"
          :x="c.at.x + c.at.dx"
          :y="c.at.y + c.at.dy"
          :text-anchor="c.at.anchor"
        >
          {{ c.name }}
        </text>
      </g>
    </g>
    <g :class="styles.trek" :transform="`translate(${rex.x} ${rex.y})${rex.left ? ' scale(-1 1)' : ''}`">
      <svg :class="styles.trekRex" x="-34" y="-58" width="68" height="53" aria-hidden="true">
        <PixelRex :class="styles.rex" />
      </svg>
    </g>
  </svg>
</template>
