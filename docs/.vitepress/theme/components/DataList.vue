<script setup lang="ts">
// The site's one searchable list: a search box, select filters, a live count and either cards (the
// skill catalog) or a table with sortable columns (the benchmark leaderboard). The items and every
// word (labels, column names) come from the page's Markdown; this file holds no prose.
import { computed, ref, watch } from 'vue'
import { withBase } from 'vitepress'
import { facetValues, fill, filterOptions, sortItems } from './data-list.ts'
import type { ListColumn, ListItem, ListLabels, ListState, ListView } from './data-list.ts'

const { items, labels, view } = defineProps<{ items: ListItem[]; labels: ListLabels; view: ListView }>()
defineSlots<{ above?: (state: ListState) => unknown; empty: () => unknown }>()

const href = (link: string): string => (/^https?:/u.test(link) ? link : withBase(link))
const filters = computed(() => view.filters ?? [])
const columns = computed(() => view.columns ?? [])
const options = computed(() => filters.value.map((f) => filterOptions(f, items)))
// Lower-cased search text per item, built once per item list.
const haystack = computed(
  () =>
    new Map(
      items.map((i) => [
        i.id,
        [i.title, i.description, i.keywords, ...(i.tags ?? [])].filter(Boolean).join(' ').toLowerCase(),
      ]),
    ),
)

const query = ref('')
// Filter on a debounced copy so typing stays responsive across 100+ items.
const search = ref('')
let timer: ReturnType<typeof setTimeout> | undefined
watch(query, (q) => {
  clearTimeout(timer)
  timer = setTimeout(() => (search.value = q), 120)
})
/** Each filter's chosen value; a filter not in here is off ("all"). */
const chosen = ref<Record<string, string>>({})
const sortKey = ref('')
const ascending = ref(true)

function sortBy(column: ListColumn): void {
  ascending.value = sortKey.value !== column.key || !ascending.value
  sortKey.value = column.key
}

const results = computed(() => {
  const q = search.value.trim().toLowerCase()
  const shown = items.filter(
    (i) =>
      filters.value.every((f) => {
        const v = chosen.value[f.key] ?? 'all'
        return v === 'all' || facetValues(i, f.key).includes(v)
      }) &&
      (q === '' || haystack.value.get(i.id)?.includes(q) === true),
  )
  const column = columns.value.find((c) => c.key === sortKey.value)
  return column ? sortItems(shown, column, ascending.value) : shown
})

/** The card being read, and what the slot above the list hears of it. */
const reading = ref('')
const state = computed(() => ({ shown: results.value.map((i) => i.id), reading: reading.value }))

function reset(): void {
  query.value = ''
  search.value = ''
  chosen.value = {}
  sortKey.value = ''
}
</script>

<template>
  <div class="data-list">
    <div class="controls" role="search" :aria-label="labels.filter">
      <label class="search">
        {{ labels.search }}
        <input
          :id="`${view.id}-q`"
          v-model="query"
          type="search"
          :placeholder="labels.placeholder"
          autocomplete="off"
        />
      </label>
      <label v-for="(f, n) in filters" :key="f.key">
        {{ f.label }}
        <select :id="`${view.id}-${f.key}`" v-model="chosen[f.key]">
          <option :value="undefined">{{ f.all }}</option>
          <option v-for="o in options[n]" :key="o.value" :value="o.value">{{ o.label }}</option>
        </select>
      </label>
      <button type="button" class="reset" @click="reset">{{ labels.reset }}</button>
    </div>

    <div class="top">
      <p :id="`${view.id}-count`" class="count" role="status" aria-live="polite">
        {{ fill(labels.count, { shown: results.length, total: items.length }) }}
      </p>
      <slot name="above" v-bind="state" />
    </div>

    <table v-if="columns.length">
      <caption class="sr-only">
        {{
          labels.list
        }}
      </caption>
      <thead>
        <tr>
          <th
            v-for="c in columns"
            :key="c.key"
            scope="col"
            :aria-sort="sortKey === c.key ? (ascending ? 'ascending' : 'descending') : undefined"
          >
            <button type="button" class="sort" @click="sortBy(c)">{{ c.label }}</button>
          </th>
        </tr>
      </thead>
      <tbody>
        <tr v-for="i in results" :id="i.id" :key="i.id">
          <template v-for="c in columns" :key="c.key">
            <th v-if="c.key === 'title'" scope="row">
              <a v-if="i.link" :href="href(i.link)">{{ i.title }}</a>
              <template v-else>{{ i.title }}</template>
            </th>
            <td v-else-if="c.key === 'badge'"><Badge v-if="i.badge" :type="i.badge.type" :text="i.badge.text" /></td>
            <td v-else-if="c.key === 'tags'">
              <span v-for="t in i.tags" :key="t" class="chip">{{ t }}</span>
            </td>
            <td v-else :class="{ num: c.numeric }">{{ i.cells?.[c.key] }}</td>
          </template>
        </tr>
      </tbody>
    </table>

    <ul v-else class="cards" :aria-label="labels.list">
      <li
        v-for="i in results"
        :id="i.id"
        :key="i.id"
        class="card"
        @pointerenter="reading = i.id"
        @pointerleave="reading = ''"
        @focusin="reading = i.id"
        @focusout="reading = ''"
      >
        <div class="about">
          <h2 class="name">{{ i.title }}</h2>
          <span v-if="i.meta?.length || i.badge" class="meta">
            <template v-if="i.meta?.[0]">{{ i.meta[0] }}</template>
            <Badge v-if="i.badge" :type="i.badge.type" :text="i.badge.text" />
          </span>
          <span v-for="m in i.meta?.slice(1)" :key="m" class="meta">{{ m }}</span>
          <span v-if="i.description" class="description">{{ i.description }}</span>
          <span v-if="i.tags?.length" class="chips">
            <span class="sr-only">{{ labels.tags }} </span>
            <span v-for="t in i.tags" :key="t" class="chip">{{ t }}</span>
          </span>
        </div>
        <p v-if="i.link && labels.read" class="detail">
          <a :href="href(i.link)">{{ fill(labels.read, { name: i.title }) }}</a>
        </p>
      </li>
    </ul>
    <div v-show="!results.length" :id="`${view.id}-empty`"><slot name="empty" /></div>
  </div>
</template>

<style scoped>
/* fallow-ignore-file css-dead-surface -- .vp-doc is VitePress' content wrapper, an ancestor outside this component */
.controls {
  display: flex;
  flex-wrap: wrap;
  gap: var(--cb-space-16);
  align-items: end;
  margin: var(--cb-space-36) 0 var(--cb-space-20);
}

.search {
  flex: 1 1 var(--cb-field-min);
}

label {
  display: block;
  font-size: var(--cb-font-size-13);
  color: var(--cb-text-muted);
}

input,
select,
.reset {
  width: 100%;
  height: calc(var(--cb-control-height) + var(--cb-space-4));
  margin-top: var(--cb-space-4);
  padding: var(--cb-space-12);
  border: var(--cb-border-width) solid var(--cb-input-border);
  border-radius: var(--cb-radius-md);
  font: inherit;
  font-size: var(--cb-font-size-16);
  color: var(--cb-text);
  background: var(--cb-raised);
}

.reset {
  width: auto;
  padding: var(--cb-space-12) var(--cb-space-16);
  cursor: pointer;
}

.reset:hover {
  border-color: var(--cb-accent);
}

.top {
  display: grid;
  grid-template-columns: 1fr auto;
  gap: var(--cb-space-8) var(--cb-space-12);
  align-items: center;
}

.count {
  min-height: var(--cb-chip-row-min);
  font-size: var(--cb-font-size-14);
  color: var(--cb-text-muted);
}

.chip {
  display: inline-block;
  margin: var(--cb-space-2) var(--cb-space-4) var(--cb-space-2) 0;
  padding: var(--cb-space-2) var(--cb-space-8);
  border-radius: var(--cb-radius-sm);
  font-size: var(--cb-font-size-12);
  color: var(--cb-text-muted);
  background: var(--cb-bg-3);
}

.cards {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: var(--cb-space-20);
  align-items: stretch;
  margin: 0;
  padding: 0;
  list-style: none;
}

.card {
  /* Off-screen cards skip layout and paint; the intrinsic size keeps the scrollbar steady. */
  content-visibility: auto;
  contain-intrinsic-size: auto var(--cb-card-estimate);
  display: flex;
  flex-direction: column;
  min-width: 0;
  margin: 0;
  padding: var(--cb-space-24);
  border: var(--cb-border-width) solid var(--cb-border);
  border-radius: var(--cb-radius-lg);
  background: var(--cb-bg-2);
  scroll-margin-top: calc(var(--cb-nav-height) + var(--cb-space-20));
}

.about {
  display: grid;
  grid-template-columns: minmax(0, 1fr);
  gap: var(--cb-space-12);
}

.vp-doc .name {
  margin: 0;
  padding: 0;
  border: 0;
  font-size: var(--cb-font-size-18);
  font-weight: var(--cb-weight-title);
  line-height: var(--cb-leading-title);
  letter-spacing: normal;
  overflow-wrap: anywhere;
}

.meta {
  font-size: var(--cb-font-size-12);
  color: var(--cb-text-muted);
}

.description {
  font-size: var(--cb-font-size-14);
  line-height: var(--cb-leading-normal);
  color: var(--cb-text);
}

.vp-doc .detail {
  margin: auto 0 0;
  padding-top: var(--cb-space-20);
  font-size: var(--cb-font-size-14);
  line-height: var(--cb-leading-normal);
}

.detail a {
  display: inline-block;
  min-height: var(--cb-target-min);
}

.sort {
  padding: 0;
  border: 0;
  font: inherit;
  text-align: inherit;
  color: inherit;
  background: none;
  cursor: pointer;
}

th[aria-sort='ascending'] .sort::after {
  content: ' ▲';
}

th[aria-sort='descending'] .sort::after {
  content: ' ▼';
}

.num {
  font-variant-numeric: tabular-nums;
  white-space: nowrap;
}

@media (width <= 1100px) {
  .cards {
    grid-template-columns: repeat(2, minmax(0, 1fr));
  }
}

@media (width <= 680px) {
  .cards {
    grid-template-columns: minmax(0, 1fr);
  }

  .card {
    padding: var(--cb-space-20);
  }
}
</style>
