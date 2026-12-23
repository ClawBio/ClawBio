<script setup lang="ts">
// Two rows of links that drift past each other: the open evidence sources the skills read, each
// linking to a skill that reads it. They stop while the pointer is on them, and stand still,
// wrapped, while the keyboard's focus is in them and under reduced motion. The names and texts come from the page's Markdown.
import { computed } from 'vue'
import { withBase } from 'vitepress'
import { paused } from './home/motion.ts'
import { pixelPath } from './home/pixel-art.ts'
import type { PixelArt } from './home/pixel-art.ts'

interface Source {
  name: string
  text: string
  art: PixelArt
  link: string
}

const { sources, label } = defineProps<{
  sources: Source[]
  /** The list's accessible name. */
  label: string
}>()

const rows = computed(() => {
  const half = Math.ceil(sources.length / 2)
  return [sources.slice(0, half), sources.slice(half)]
})
</script>

<template>
  <div class="belts" :class="{ off: paused }">
    <div v-for="(row, n) in rows" :key="n" class="belt">
      <!-- The second list repeats the first, so the drift has no end; only the first is read out. -->
      <!-- eslint-disable-next-line vuejs-accessibility/no-aria-hidden-on-focusable -- the repeat's links are out of the tab order too (tabindex below) -->
      <ul v-for="copy in 2" :key="copy" :class="{ copy: copy === 2 }" :aria-label="label" :aria-hidden="copy === 2">
        <li v-for="s in row" :key="s.name">
          <a :href="withBase(s.link)" :tabindex="copy === 2 ? -1 : undefined">
            <svg viewBox="0 0 9 9" shape-rendering="crispEdges" aria-hidden="true"><path :d="pixelPath(s.art)" /></svg>
            <span
              ><b>{{ s.name }}</b
              >{{ s.text }}</span
            >
          </a>
        </li>
      </ul>
    </div>
  </div>
</template>

<style scoped>
/* fallow-ignore-file css-dead-surface -- .vp-doc is VitePress' content wrapper, an ancestor outside this component */
.belts {
  overflow: hidden;
  display: grid;
  gap: var(--cb-space-12);
  mask: linear-gradient(90deg, transparent, var(--cb-text) 9%, var(--cb-text) 91%, transparent);
}

.belt {
  display: flex;
  width: max-content;
  animation: drift linear infinite;
  animation-duration: var(--cb-duration-belt);
}

.belt:nth-child(2) {
  animation-direction: reverse;
}

.belts:is(:hover, .off) .belt {
  animation-play-state: paused;
}

.vp-doc .belt ul {
  display: flex;
  margin: 0;
  padding: 0;
  list-style: none;
}

.vp-doc .belt li {
  margin: 0;
  padding-inline-end: var(--cb-space-12);
}

.vp-doc .belt a {
  display: flex;
  gap: var(--cb-space-16);
  align-items: center;
  height: var(--cb-belt-height);
  padding: 0 var(--cb-space-20);
  border: var(--cb-border-width) solid var(--cb-border);
  border-radius: var(--cb-radius-sm);
  font-size: var(--cb-font-size-13);
  line-height: var(--cb-leading-title);
  text-decoration: none;
  white-space: nowrap;
  color: var(--cb-text-muted);
  background: var(--cb-raised);
}

.vp-doc .belt a:is(:hover, :focus-visible) {
  border-color: var(--cb-accent);
}

svg {
  flex: none;
  width: var(--cb-icon-pixel);
  height: var(--cb-icon-pixel);
  fill: var(--cb-accent);
}

b {
  display: block;
  font-family: var(--cb-font-heading);
  font-size: var(--cb-font-size-17-6);
  font-weight: var(--cb-weight-title);
  color: var(--cb-text);
}

@keyframes drift {
  to {
    transform: translateX(-50%);
  }
}

/* With the keyboard's focus in them, all the sources stand in view, as under reduced motion below. */
.belts:has(a:focus-visible) {
  mask: none;
}

.belts:has(a:focus-visible) .belt {
  width: auto;
  animation: none;
}

.vp-doc .belts:has(a:focus-visible) ul {
  flex-wrap: wrap;
  row-gap: var(--cb-space-12);
}

.vp-doc .belts:has(a:focus-visible) .copy {
  display: none;
}

@media (prefers-reduced-motion: reduce) {
  .belts {
    mask: none;
  }

  .belt {
    width: auto;
    animation: none;
  }

  .vp-doc .belt ul {
    flex-wrap: wrap;
    row-gap: var(--cb-space-12);
  }

  .vp-doc .belt .copy {
    display: none;
  }
}
</style>
