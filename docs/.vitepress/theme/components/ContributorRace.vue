<script setup lang="ts">
// The commit race: the top contributors run side by side, all at one speed, and each stops where
// their commits run out. It starts when it scrolls into view. Under reduced motion they stand at
// their finish. All words come from the page's Markdown.
import { onBeforeUnmount, onMounted, useTemplateRef } from 'vue'
import PixelRex from './PixelRex.vue'
import type { Person } from './home/people.ts'

const { people, labels } = defineProps<{
  /** The runners, most commits first. */
  people: Person[]
  /** `again`: the button; `commits`: "{count} commits". */
  labels: { again: string; commits: string }
}>()

const list = useTemplateRef<HTMLElement>('list')
const runners = useTemplateRef<HTMLElement[]>('runners')
let seen: IntersectionObserver | undefined

const count = (p: Person): string => p.commits.toLocaleString('en-GB')

function race(): void {
  const most = people[0]?.commits ?? 1
  const still = matchMedia('(prefers-reduced-motion: reduce)').matches
  for (const [i, el] of (runners.value ?? []).entries()) {
    const share = (people[i]?.commits ?? 0) / most
    const finish = `calc(${String(share * 100)}% - ${String(share * el.offsetWidth)}px)`
    for (const a of el.getAnimations()) {
      a.cancel()
    }
    el.style.left = finish
    if (!still) {
      el.classList.add('running')
      const run = el.animate([{ left: '0' }, { left: finish }], { duration: 300 + 2700 * share })
      run.addEventListener('finish', () => {
        el.classList.remove('running')
      })
    }
  }
}
onMounted(() => {
  seen = new IntersectionObserver(
    (entries) => {
      if (entries.some((e) => e.isIntersecting)) {
        seen?.disconnect()
        race()
      }
    },
    { threshold: 0.4 },
  )
  if (list.value) {
    seen.observe(list.value)
  }
})
onBeforeUnmount(() => {
  seen?.disconnect()
})
</script>

<template>
  <div class="race">
    <ol ref="list">
      <li v-for="(p, i) in people" :key="p.login">
        <span class="place" aria-hidden="true">{{ i + 1 }}</span>
        <a :href="p.url" class="no-icon" target="_blank" rel="noopener"
          >{{ p.login }}<small v-if="p.role">{{ p.role }}</small></a
        >
        <span class="track">
          <span ref="runners" class="runner"><PixelRex :crown="p.role !== undefined" /></span>
        </span>
        <span class="count" aria-hidden="true">{{ count(p) }}</span>
        <span class="sr-only">{{ labels.commits.replace('{count}', count(p)) }}</span>
      </li>
    </ol>
    <button type="button" @click="race">{{ labels.again }}</button>
  </div>
</template>

<style scoped>
.race ol {
  margin: 0;
  padding: 0;
  border: var(--cb-border-width) solid var(--cb-border);
  border-radius: var(--cb-radius-sm);
  list-style: none;
  background: var(--cb-bg-2);
}

.race li {
  display: grid;
  grid-template-columns: var(--cb-space-24) var(--cb-lane-name) minmax(0, 1fr) var(--cb-space-48);
  gap: var(--cb-space-16);
  align-items: center;
  height: var(--cb-lane-height);
  margin: 0;
  padding: 0 var(--cb-space-16);
}

.race li + li {
  border-top: var(--cb-border-width) solid var(--cb-border);
}

.place {
  font-family: var(--cb-font-heading);
  font-size: var(--cb-font-size-18);
  color: var(--cb-text-muted);
}

.race a {
  overflow-wrap: anywhere;
  font-size: var(--cb-font-size-14);
  font-weight: var(--cb-weight-regular);
  line-height: var(--cb-leading-title);
  text-decoration: none;
  color: var(--cb-text);
}

.race a:hover {
  color: var(--cb-accent);
}

small {
  display: block;
  font-size: var(--cb-font-size-12);
  color: var(--cb-warn);
}

.track {
  position: relative;
  height: 100%;
  background: radial-gradient(circle, var(--cb-accent-line) 14%, transparent 18%) 0 100% / var(--cb-space-9-6)
    var(--cb-space-9-6) repeat-x;
}

.runner {
  position: absolute;
  bottom: var(--cb-space-12);
  left: 0;
  width: var(--cb-space-48);
  color: var(--cb-accent);
}

.count {
  font-variant-numeric: tabular-nums;
  text-align: end;
  color: var(--cb-text);
}

.race button {
  min-height: var(--cb-space-36);
  margin-top: var(--cb-space-12);
  padding: 0 var(--cb-space-12);
  border: var(--cb-border-width) solid var(--cb-border);
  border-radius: var(--cb-radius-sm);
  font-size: var(--cb-font-size-13);
  color: var(--cb-text);
}

.race button:hover {
  border-color: var(--cb-border-strong);
}

@media (width <= 680px) {
  .race li {
    grid-template-columns: var(--cb-space-20) minmax(0, 1fr) auto;
    height: auto;
    padding: var(--cb-space-12);
  }

  .track {
    grid-row: 2;
    grid-column: 1 / -1;
    height: var(--cb-space-48);
  }
}
</style>
