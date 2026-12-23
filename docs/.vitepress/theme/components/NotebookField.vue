<script setup lang="ts">
// A hundred notebooks that stand for all those a study collected. At each step the ones that fail
// turn red, then fade, until only those that gave the same result are green.
import { computed } from 'vue'
import { VIEW, pathsOf } from './story/field.ts'

const { left, step } = defineProps<{
  /** How many of the hundred are left at each step, the first being all of them. */
  left: readonly number[]
  step: number
  /** What a green one and a red one mean. */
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
</script>

<template>
  <div class="field">
    <svg :viewBox="VIEW" shape-rendering="crispEdges">
      <path v-for="(d, i) in paths" :key="i" :class="state(i)" :d="d" fill-rule="evenodd" />
    </svg>
    <p>
      <span><i></i>{{ labels.going }}</span>
      <span class="key" :class="{ on: step > 0 }"><i class="red"></i>{{ labels.lost }}</span>
    </p>
  </div>
</template>

<style scoped>
/* fallow-ignore-file css-dead-surface -- .vp-doc is VitePress' content wrapper, an ancestor outside this component */
svg {
  display: block;
  width: 100%;
  height: var(--cb-story-field);
}

path {
  transition: var(--cb-duration-500) var(--cb-ease-standard);
  transition-property: fill;
}

.here {
  fill: var(--cb-accent);
}

.lost {
  fill: var(--cb-danger);
}

.gone {
  fill: var(--cb-idle);
}

.vp-doc p {
  display: flex;
  flex-wrap: wrap;
  justify-content: center;
  gap: var(--cb-space-4) var(--cb-space-20);
  margin: var(--cb-space-16) 0 0;
  font-size: var(--cb-font-size-13);
  color: var(--cb-text-muted);
}

i {
  display: inline-block;
  width: var(--cb-space-9-6);
  height: var(--cb-space-9-6);
  margin-inline-end: var(--cb-space-8);
  background: var(--cb-accent);
}

.red {
  background: var(--cb-danger);
}

.key {
  visibility: hidden;
}

.key.on {
  visibility: visible;
}

@media (width <= 768px) {
  svg {
    height: var(--cb-story-field-phone);
  }
}

@media (prefers-reduced-motion: reduce) {
  path {
    transition: none;
  }
}
</style>
