<script setup lang="ts">
// The wall of past events: a poster for each (a photo, or a word and a dinosaur), filtered by kind.
// The events and every word come from the page's front matter.
import { withBase } from 'vitepress'
import { computed, ref } from 'vue'
import { DINOS } from './events/dinos.ts'
import type { DinoName } from './events/dinos.ts'
import { linkTo } from './links.ts'
import type { PastEvent, WallLabels } from './events/types.ts'

const { events, labels } = defineProps<{ events: PastEvent[]; labels: WallLabels }>()

/** The kind shown; '' is every kind. */
const chosen = ref('')
const filters = computed(() => [
  { kind: '', text: labels.all, count: events.length },
  ...Object.entries(labels.kinds).map(([kind, text]) => ({
    kind,
    text,
    count: events.filter((e) => e.kind === kind).length,
  })),
])
const shown = computed(() => events.filter((e) => chosen.value === '' || e.kind === chosen.value))
/** A dinosaur's drawing, standing in the bottom right corner of its box. */
const drawing = (id: DinoName): { viewBox: string; preserveAspectRatio: string } => ({
  viewBox: `0 0 ${String(DINOS[id].width)} ${String(DINOS[id].height)}`,
  preserveAspectRatio: 'xMaxYMax meet',
})
const guests = (n: number): string => labels.guests.replace('{count}', n.toLocaleString('en-GB'))
</script>

<template>
  <div class="event-wall">
    <div class="filters" role="group" :aria-label="labels.show">
      <button
        v-for="f in filters"
        :key="f.kind"
        type="button"
        :aria-pressed="chosen === f.kind"
        @click="chosen = f.kind"
      >
        {{ f.text }} {{ f.count }}
      </button>
    </div>
    <ul class="cards">
      <li v-for="e in shown" :key="e.title" :class="{ big: e === events[0] }">
        <div class="dark poster" :class="e.poster.ink">
          <img v-if="e.poster.photo" :src="withBase(e.poster.photo)" alt="" width="800" height="600" loading="lazy" />
          <b v-if="e.poster.word" aria-hidden="true">{{ e.poster.word }}</b>
          <svg v-if="e.poster.dino" v-bind="drawing(e.poster.dino)" aria-hidden="true">
            <path :d="DINOS[e.poster.dino].path" fill-rule="evenodd" />
          </svg>
        </div>
        <div class="about">
          <p class="date">{{ e.date }}</p>
          <h3 :lang="e.lang">{{ e.title }}</h3>
          <p v-if="e.place">{{ e.place }}</p>
          <p v-if="e.guests">{{ guests(e.guests) }}</p>
          <p class="links">
            <a v-for="l in e.links" :key="l.href" v-bind="linkTo(l.href)" class="no-icon"
              >{{ l.text }}<span class="sr-only">: {{ e.title }}</span></a
            >
          </p>
        </div>
      </li>
      <li v-if="chosen === ''" class="dark more">
        <a v-bind="linkTo(labels.more.href)" class="no-icon">
          {{ labels.more.text }}
          <svg v-bind="drawing('dilo42')" aria-hidden="true"><path :d="DINOS.dilo42.path" fill-rule="evenodd" /></svg>
        </a>
      </li>
    </ul>
  </div>
</template>

<style scoped>
/* fallow-ignore-file css-dead-surface -- the inks' names come from the page's data (events/from-luma.ts) */
.filters {
  display: flex;
  flex-wrap: wrap;
  gap: var(--cb-space-8);
  margin: var(--cb-space-8) 0 var(--cb-space-32);
}

button {
  min-height: var(--cb-control-height);
  padding: 0 var(--cb-space-16);
  border: var(--cb-border-width) solid var(--cb-input-border);
  border-radius: var(--cb-radius-sm);
  font-size: var(--cb-font-size-15);
  font-weight: var(--cb-weight-title);
  color: var(--cb-text);
}

button:hover {
  border-color: var(--cb-text);
}

button[aria-pressed='true'] {
  border-color: var(--cb-text);
  color: var(--cb-bg);
  background: var(--cb-text);
}

.event-wall .cards {
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: var(--cb-space-16);
  margin: 0;
  padding: 0;
  list-style: none;
}

.event-wall li {
  overflow: hidden;
  display: flex;
  flex-direction: column;
  margin: 0;
  border: var(--cb-border-width) solid var(--cb-border);
  border-radius: var(--cb-radius-sm);
  background: var(--cb-bg-2);
}

svg {
  fill: currentcolor;
}

.poster {
  position: relative;
  overflow: hidden;
  aspect-ratio: 4 / 3;
  color: var(--cb-accent);
  background: var(--cb-accent-soft);
}

.poster.bright {
  color: var(--cb-accent-soft);
  background: var(--cb-accent);
}

.poster.pale {
  color: var(--cb-accent-line);
  background: var(--cb-rex-pale);
}

.poster.deep {
  color: var(--cb-rex-pale);
  background: var(--cb-accent-line);
}

.poster.plain {
  color: var(--cb-text);
  background: var(--cb-bg-2);
}

.poster img {
  width: 100%;
  height: 100%;
  margin: 0;
  object-fit: cover;
}

.poster b {
  position: absolute;
  inset: var(--cb-space-8) auto auto var(--cb-space-16);
  font-family: var(--cb-font-heading);
  font-size: var(--cb-font-size-fluid-22-3vw-32);
  font-weight: var(--cb-weight-title);
  line-height: var(--cb-leading-title);
  letter-spacing: var(--cb-tracking-heading);
}

.poster svg {
  position: absolute;
  inset: auto var(--cb-space-12) 0 auto;
  width: 72%;
  height: 58%;
}

.about {
  display: flex;
  flex: 1;
  flex-direction: column;
  gap: var(--cb-space-6);
  padding: var(--cb-space-16);
}

.event-wall h3 {
  margin: 0;
  font-size: var(--cb-font-size-17-6);
  line-height: var(--cb-leading-title);
}

.event-wall p {
  margin: 0;
  font-size: var(--cb-font-size-14);
  line-height: var(--cb-leading-normal);
  color: var(--cb-text-muted);
}

.event-wall .date {
  font-weight: var(--cb-weight-title);
  color: var(--cb-accent);
}

.event-wall .links {
  display: flex;
  flex-wrap: wrap;
  gap: var(--cb-space-4) var(--cb-space-16);
  margin-top: auto;
  padding-top: var(--cb-space-6);
}

.links a {
  min-height: var(--cb-target-min);
}
</style>

<style scoped src="./events/event-wall.css"></style>
