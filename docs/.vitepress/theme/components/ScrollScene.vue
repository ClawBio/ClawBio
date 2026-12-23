<script setup lang="ts">
// A picture that stays put while its story scrolls past: each step has its words and, if it wants,
// a number, and the picture (the slot) is told which step is being read. The steps say everything
// the picture shows, so a screen reader hears only them. All words come from the page's Markdown.
import { onBeforeUnmount, onMounted, ref, useTemplateRef } from 'vue'

export interface Step {
  /** A large number or a few words. */
  figure: string
  text: string
  /** A small line of its own. */
  note?: string
}

const { steps } = defineProps<{ steps: readonly Step[] }>()
defineSlots<{ default: (props: { step: number }) => unknown }>()

const items = useTemplateRef<HTMLElement[]>('items')
const step = ref(0)
let watching: IntersectionObserver | undefined

onMounted(() => {
  // A step is being read while it crosses a line two thirds of the way down the window.
  watching = new IntersectionObserver(
    (entries) => {
      for (const { isIntersecting, target } of entries) {
        if (isIntersecting) {
          step.value = items.value?.indexOf(target as HTMLElement) ?? 0
        }
      }
    },
    { rootMargin: '-66% 0px -33% 0px' },
  )
  for (const item of items.value ?? []) {
    watching.observe(item)
  }
})
onBeforeUnmount(() => {
  watching?.disconnect()
})
</script>

<template>
  <div class="scene">
    <div class="stage" aria-hidden="true"><slot :step="step" /></div>
    <ol>
      <li v-for="(s, i) in steps" :key="s.figure" ref="items" :class="{ on: i === step }">
        <!-- A number begins its sentence; words are a heading over theirs. -->
        <p v-if="/^\d/u.test(s.figure)">
          <span class="figure number">{{ s.figure }}</span> {{ s.text }}
        </p>
        <template v-else>
          <h3 class="figure">{{ s.figure }}</h3>
          <p>{{ s.text }}</p>
        </template>
        <p v-if="s.note" class="note">{{ s.note }}</p>
      </li>
    </ol>
  </div>
</template>

<style scoped>
/* fallow-ignore-file css-dead-surface -- .vp-doc is VitePress' content wrapper, an ancestor outside this component */
.scene {
  display: grid;
  grid-template-columns: minmax(0, 2fr) minmax(0, 3fr);
  gap: 0 var(--cb-space-64);
}

.stage {
  position: sticky;
  top: calc((var(--cb-viewport-min) + var(--cb-nav-height) - var(--cb-story-step)) / 2);
  display: grid;
  grid-row: 1;
  grid-column: 2;
  align-content: center;
  height: var(--cb-story-step);
}

.vp-doc ol {
  grid-row: 1;
  grid-column: 1;
  margin: 0;
  padding: 0;
  list-style: none;
}

.vp-doc li {
  display: flex;
  flex-direction: column;
  justify-content: center;
  min-height: var(--cb-story-step);
  margin: 0;
}

.vp-doc li p {
  max-width: var(--cb-measure-event);
  margin: var(--cb-space-12) 0 0;
  font-size: var(--cb-font-size-17-6);
}

.vp-doc li .figure {
  display: block;
  margin: 0;
  font-family: var(--cb-font-heading);
  font-size: var(--cb-font-size-hero);
  font-weight: var(--cb-weight-title);
  line-height: var(--cb-leading-hero);
  letter-spacing: var(--cb-tracking-heading);
  text-wrap: balance;
  color: var(--cb-text-muted);
  transition: color var(--cb-duration-300) var(--cb-ease-standard);
}

.vp-doc li .number {
  margin-bottom: var(--cb-space-12);
  font-size: var(--cb-font-size-poster);
  font-variant-numeric: tabular-nums;
}

.vp-doc li.on .figure {
  color: var(--cb-text);
}

.vp-doc li .note {
  font-size: var(--cb-font-size-14);
  color: var(--cb-text-muted);
}

/* On a phone, where the top bar scrolls away, the picture stays at the top and the words pass below it. */
@media (width <= 768px) {
  /* the picture stands on its band's own colour */
  .scene,
  .stage,
  .stage::after {
    background: inherit;
  }

  .scene {
    grid-template-columns: minmax(0, 1fr);
  }

  .stage {
    top: 0;
    z-index: var(--cb-z-1);
    grid-column: 1;
    height: auto;
    padding-block: var(--cb-space-16);
  }

  /* The words fade out under the picture instead of being cut off. */
  .stage::after {
    content: '';
    position: absolute;
    inset: 100% 0 auto;
    height: var(--cb-space-64);
    mask-image: linear-gradient(var(--cb-bg), transparent);
    pointer-events: none;
  }

  .vp-doc ol {
    grid-row: 2;
  }

  .vp-doc li {
    min-height: var(--cb-story-step-phone);
  }
}

@media (prefers-reduced-motion: reduce) {
  .vp-doc li .figure {
    transition: none;
  }
}
</style>
