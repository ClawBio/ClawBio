<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { computed, onBeforeUnmount, onMounted, ref, shallowRef, watch, watchEffect } from 'vue'
import DataCards from './DataCards.vue'
import DataTable from './DataTable.vue'
import { facetValues, filterOptions, shareListState, sortItems } from './data-list.ts'
import { fill } from '../shared/text.ts'
import type { ListColumn, ListItem, ListLabels, ListSort, ListView } from './data-list.ts'

const { items, labels, view } = defineProps<{
  items: ListItem[]
  labels: ListLabels
  view: ListView
}>()
defineSlots<{ above?: () => unknown; empty: () => unknown }>()

const filters = computed(() => view.filters ?? [])
const columns = computed(() => view.columns ?? [])
const options = computed(() => filters.value.map((f) => filterOptions(f, items)))
const haystack = computed(
  () =>
    new Map(
      items.map((i) => [
        i.id,
        [i.title, i.description, i.keywords, ...(i.tags ?? [])].filter(Boolean).join(' ').toLowerCase(),
      ]),
    ),
)

const setBeforeHydration = (field: string): string =>
  typeof document === 'undefined'
    ? ''
    : (document.querySelector<HTMLInputElement | HTMLSelectElement>(`#${view.id}-${field}`)?.value ?? '')
const query = shallowRef(setBeforeHydration('q'))
const search = shallowRef('')
watch(query, (q, _, onCleanup) => {
  const timer = setTimeout(() => {
    search.value = q
  }, 120)
  onCleanup(() => {
    clearTimeout(timer)
  })
})
const chosenBeforeHydration = (): [string, string][] =>
  filters.value.flatMap(({ key }, n) => {
    const value = setBeforeHydration(key)
    return options.value[n]?.some((option) => option.value === value) ? [[key, value]] : []
  })
const restored = chosenBeforeHydration()
const chosen = ref<Record<string, string>>({})
const sort = shallowRef<ListSort>({ key: '', ascending: true })

function sortBy(column: ListColumn): void {
  sort.value = { key: column.key, ascending: sort.value.key !== column.key || !sort.value.ascending }
}

const results = computed(() => {
  const words = search.value.toLowerCase().split(/[\s-]+/u)
  const shown = items.filter(
    (i) =>
      filters.value.every((f) => {
        const v = chosen.value[f.key]
        return v === undefined || facetValues(i, f.key).includes(v)
      }) && words.every((word) => haystack.value.get(i.id)?.includes(word) === true),
  )
  const column = columns.value.find((c) => c.key === sort.value.key)
  return column ? sortItems(shown, column, sort.value.ascending) : shown
})

const reading = shallowRef('')
onMounted(() => {
  search.value = query.value
  chosen.value = Object.fromEntries(restored)
  watchEffect(() => {
    shareListState({ shown: results.value.map((i) => i.id), reading: reading.value })
  })
})
onBeforeUnmount(() => {
  shareListState(undefined)
})

function reset(): void {
  query.value = ''
  search.value = ''
  chosen.value = {}
  sort.value = { key: '', ascending: true }
}

const styles = {
  controls: css({
    display: 'flex',
    gap: '16',
    alignItems: 'end',
    marginInline: '0',
    marginBlockEnd: '20',
    marginBlockStart: '36',
    flexWrap: 'wrap',
  }),
  search: css({
    display: 'block',
    position: 'relative',
    flexBasis: 'field-min',
    flexGrow: '1',
    flexShrink: '1',
    color: 'text-muted',
    fontSize: '13',
  }),
  input: css({
    border: 'input',
    borderRadius: 'md',
    width: 'full',
    height: 'control-height-4',
    marginBlockStart: '4',
    paddingInline: '12',
    paddingBlock: '0',
    color: 'text',
    fontSize: '16',
    background: 'bg-2',
    font: 'inherit',
  }),
  filters: css({
    display: 'contents',
  }),
  filter: css({
    display: 'block',
    position: 'relative',
    color: 'text-muted',
    fontSize: '13',
  }),
  select: css({
    appearance: 'none',
    border: 'input',
    borderRadius: 'md',
    width: 'full',
    height: 'control-height-4',
    marginBlockStart: '4',
    paddingBlock: '0',
    paddingInlineEnd: '32',
    paddingInlineStart: '12',
    color: 'text',
    fontSize: '16',
    background: 'bg-2',
    font: 'inherit',
  }),
  chevron: css({
    insetInlineEnd: '12',
    insetInlineStart: 'auto',
    insetBlockEnd: '16',
    insetBlockStart: 'auto',
    position: 'absolute',
    color: 'text',
    fontSize: '16',
    pointerEvents: 'none',
  }),
  reset: css({
    cursor: 'pointer',
    border: 'input',
    borderRadius: 'md',
    width: 'auto',
    height: 'control-height-4',
    marginBlockStart: '4',
    paddingInline: '16',
    paddingBlock: '0',
    color: 'text',
    fontSize: '16',
    background: 'bg-2',
    font: 'inherit',
    _hover: {
      borderColor: 'accent',
    },
  }),
  top: css({
    display: 'grid',
    alignItems: 'center',
    columnGap: '12',
    gridTemplateColumns: 'content-auto',
    rowGap: '8',
  }),
  count: css({
    minHeight: 'chip-row-min',
    color: 'text-muted',
    fontSize: '14',
  }),
}
</script>

<template>
  <div class="data-list">
    <div class="controls" :class="styles.controls" role="search" :aria-label="labels.filter">
      <label :class="styles.search">
        {{ labels.search }}
        <input
          :id="`${view.id}-q`"
          v-model="query"
          :class="styles.input"
          type="search"
          :placeholder="labels.placeholder"
          autocomplete="off"
        />
      </label>
      <fieldset v-if="filters.length" :class="styles.filters">
        <legend class="beside">{{ labels.filter }}</legend>
        <label v-for="(f, n) in filters" :key="f.key" :class="styles.filter">
          {{ f.label }}
          <select :id="`${view.id}-${f.key}`" v-model="chosen[f.key]" :class="styles.select">
            <option :value="undefined">{{ f.all }}</option>
            <optgroup :label="f.label">
              <option v-for="o in options[n]" :key="o.value" :value="o.value">{{ o.label }}</option>
            </optgroup>
          </select>
          <span class="icon-chevron-down" :class="styles.chevron" aria-hidden="true"></span>
        </label>
      </fieldset>
      <button type="button" :class="styles.reset" @click="reset">{{ labels.reset }}</button>
    </div>

    <div :class="styles.top">
      <p :id="`${view.id}-count`" :class="styles.count" role="status" aria-live="polite">
        {{ fill(labels.count, { shown: results.length, total: items.length }) }}
      </p>
      <slot name="above" />
    </div>

    <DataTable
      v-if="columns.length"
      :items="results"
      :columns="columns"
      :caption="labels.list"
      :sort="sort"
      @sort="sortBy"
    />
    <DataCards v-else v-model:reading="reading" :items="results" :labels="labels" />
    <div v-show="!results.length" :id="`${view.id}-empty`"><slot name="empty" /></div>
  </div>
</template>
