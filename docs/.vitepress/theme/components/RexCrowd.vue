<script setup lang="ts">
// People as small rexes, one each, in labelled groups. The numbers and names come from the page's Markdown.
import type { Ink } from './community/guest.ts'
import { REX } from './home/rex-path.ts'

const { groups } = defineProps<{ groups: { label: string; count: number; ink?: Ink }[] }>()
</script>

<template>
  <ul class="crowd">
    <li v-for="(g, i) in groups" :key="g.label">
      <p>
        <b>{{ g.count }}</b> {{ g.label }}
      </p>
      <div class="rexes" :class="g.ink && `ink-${g.ink}`" aria-hidden="true">
        <!-- The first rex is drawn, the others repeat it. -->
        <svg v-for="k in g.count" :key="k" viewBox="0 0 144 112" shape-rendering="crispEdges">
          <path v-if="i === 0 && k === 1" id="crowd-rex" :d="REX.body + REX.left + REX.right" />
          <use v-else href="#crowd-rex" />
        </svg>
      </div>
    </li>
  </ul>
</template>

<style scoped>
.crowd {
  content-visibility: auto;
  contain-intrinsic-size: auto var(--cb-pen-tall);
  margin: var(--cb-space-32) 0 var(--cb-space-16);
  padding: 0;
  list-style: none;
}

.crowd li {
  display: grid;
  grid-template-columns: minmax(0, 1fr) minmax(0, 5fr);
  gap: var(--cb-space-8) var(--cb-space-24);
  align-items: center;
  margin: 0;
  padding: var(--cb-space-16) 0;
  border-top: var(--cb-border-width) solid var(--cb-border);
}

.crowd p {
  margin: 0;
  line-height: var(--cb-leading-title);
}

.crowd b {
  display: block;
  font-family: var(--cb-font-heading);
  font-size: var(--cb-font-size-fluid-32-4vw-40);
  font-weight: var(--cb-weight-title);
  line-height: var(--cb-leading-hero);
  color: var(--cb-text);
}

.rexes {
  display: flex;
  flex-wrap: wrap;
  gap: var(--cb-space-6);
  color: var(--cb-text-muted);
}

.rexes svg {
  width: var(--cb-rex-0);
  fill: currentcolor;
}

@media (prefers-reduced-motion: no-preference) {
  .crowd li:hover svg:nth-child(3n) {
    animation: hop var(--cb-duration-400);
  }

  .crowd li:hover svg:nth-child(3n + 1) {
    animation: hop var(--cb-duration-500);
  }
}

@keyframes hop {
  50% {
    transform: translateY(-35%);
  }
}

@media (width <= 680px) {
  .crowd li {
    grid-template-columns: minmax(0, 1fr);
  }

  .crowd b {
    display: inline;
  }

  .rexes svg {
    width: var(--cb-space-20);
  }
}
</style>

<style scoped src="./community/inks.css"></style>
