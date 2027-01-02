<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { REX } from './dinos.ts'
import type { Dino } from './dinos.ts'

const { crown, dino = null } = defineProps<{
  crown?: boolean
  dino?: Dino | null | undefined
}>()

const styles = {
  whole: css({
    _motionSafe: {
      _running: {
        animation: 'bob',
      },
    },
  }),
  left: css({
    _motionSafe: {
      _running: {
        animation: 'step',
      },
    },
  }),
  right: css({
    _motionSafe: {
      _running: {
        animation: 'step-back',
      },
    },
  }),
  pupil: css({
    fill: 'pupil',
  }),
  eye: css({
    fill: 'eye',
  }),
  crown: css({
    fill: 'crown',
  }),
}
</script>

<template>
  <svg
    v-if="dino?.path"
    class="rex"
    :viewBox="`0 0 ${dino.width} ${dino.height}`"
    shape-rendering="crispEdges"
    aria-hidden="true"
  >
    <path
      :class="styles.whole"
      :transform="dino.turned ? `translate(${dino.width}) scale(-1 1)` : undefined"
      :d="dino.path"
    />
  </svg>
  <svg v-else class="rex" viewBox="0 0 144 112" shape-rendering="crispEdges" aria-hidden="true">
    <path :d="REX.body" />
    <path :class="styles.left" :d="REX.left" />
    <path :class="styles.right" :d="REX.right" />
    <path :class="styles.pupil" d="M100 8h8v12h-8z" />
    <path :class="styles.eye" d="M100 8h4v4h-4z" />
    <path v-if="crown" :class="styles.crown" d="M92-24h8v8h8v-8h8v8h8v-8h8v20h-40z" />
  </svg>
</template>
