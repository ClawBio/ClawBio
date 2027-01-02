<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { computed } from 'vue'

const ROW = 10
const WIDTH = 12
const HEIGHT = 14
const VIEW = `0 0 ${String(ROW * WIDTH)} ${String(ROW * HEIGHT)}`

const PAGE = 'h6v2h2v9h-8z'
const LINES = 'm2 4v1h4v-1zm0 2v1h4v-1zm0 2v1h2v-1z'

function groupsOf(left: readonly number[]): number[] {
  return left.map((n, i) => n - (left[i + 1] ?? 0))
}

function mixed(n: number): number[] {
  const order = Array.from({ length: n }, (_, i) => i)
  let seed = 11
  for (let i = n - 1; i > 0; i -= 1) {
    seed = (seed * 48_271) % 2_147_483_647
    const j = seed % (i + 1)
    const other = order[j] ?? 0
    order[j] = order[i] ?? 0
    order[i] = other
  }
  return order
}

function pathsOf(left: readonly number[]): string[] {
  const order = mixed(left[0] ?? 0)
  let from = 0
  return groupsOf(left).map((n) => {
    const own = order.slice(from, from + n)
    from += n
    return own
      .map((i) => `M${String((i % ROW) * WIDTH + 2)} ${String(Math.floor(i / ROW) * HEIGHT + 1)}${PAGE}${LINES}`)
      .join('')
  })
}

const { left, step } = defineProps<{
  left: readonly number[]
  step: number
  labels: { going: string; lost: string }
}>()

const paths = computed(() => pathsOf(left))
const last = computed(() => left.length - 1)
const state = (i: number): string => {
  if (i === last.value || i >= step) {
    return 'here'
  }
  return i === step - 1 ? 'lost' : 'gone'
}

const styles = {
  field: css({
    display: 'block',
    width: 'full',
    height: 'story-field',
    _upToMd: {
      height: 'story-field-phone',
    },
  }),
  notebooks: css({
    transitionDuration: '500',
    transitionProperty: 'fill',
    transitionTimingFunction: 'standard',
    '&.gone': {
      fill: 'idle',
    },
    '&.here': {
      fill: 'art',
    },
    '&.lost': {
      fill: 'danger',
    },
    _motionReduce: {
      transitionProperty: 'none',
    },
  }),
  caption: css({
    display: 'flex',
    justifyContent: 'center',
    columnGap: '20',
    rowGap: '4',
    marginInline: '0',
    marginBlockEnd: '0',
    marginBlockStart: '16',
    color: 'text-muted',
    fontSize: '13',
    flexWrap: 'wrap',
  }),
  goingKey: css({
    display: 'inline-block',
    width: '9-6',
    height: '9-6',
    marginInlineEnd: '8',
    background: 'art',
  }),
  key: css({
    visibility: 'hidden',
    '&.on': {
      visibility: 'visible',
    },
  }),
  lostKey: css({
    display: 'inline-block',
    width: '9-6',
    height: '9-6',
    marginInlineEnd: '8',
    background: 'danger',
  }),
}
</script>

<template>
  <div>
    <svg :class="styles.field" :viewBox="VIEW" shape-rendering="crispEdges">
      <path v-for="(d, i) in paths" :key="i" :class="[styles.notebooks, state(i)]" :d="d" fill-rule="evenodd" />
    </svg>
    <p :class="styles.caption">
      <span><i :class="styles.goingKey"></i>{{ labels.going }}</span>
      <span :class="[styles.key, { on: step > 0 }]"><i class="red" :class="styles.lostKey"></i>{{ labels.lost }}</span>
    </p>
  </div>
</template>
