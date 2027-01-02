<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { withBase } from '../shared/links.ts'
import type { ListColumn, ListItem, ListSort } from './data-list.ts'

const { items, columns, caption, sort } = defineProps<{
  items: ListItem[]
  columns: ListColumn[]
  caption: string
  sort: ListSort
}>()
defineEmits<{ sort: [column: ListColumn] }>()

type Direction = 'ascending' | 'descending'
const directionOf = (key: string): Direction | undefined => {
  const direction = sort.ascending ? 'ascending' : 'descending'
  return sort.key === key ? direction : undefined
}

const styles = {
  sort: css({
    cursor: 'pointer',
    border: 'none',
    padding: '0',
    color: 'inherit',
    textAlign: 'inherit',
    background: 'transparent',
    font: 'inherit',
  }),
  cell: css({
    '&.num': {
      whiteSpace: 'nowrap',
    },
  }),
}
</script>

<template>
  <table>
    <caption class="visually-hidden">
      {{
        caption
      }}
    </caption>
    <thead>
      <tr>
        <th v-for="c in columns" :key="c.key" scope="col" :aria-sort="directionOf(c.key)">
          <button type="button" :class="styles.sort" @click="$emit('sort', c)">
            {{ c.label }}
            <span
              v-if="directionOf(c.key)"
              :class="sort.ascending ? 'icon-chevron-up' : 'icon-chevron-down'"
              aria-hidden="true"
            ></span>
          </button>
        </th>
      </tr>
    </thead>
    <tbody>
      <tr v-for="i in items" :id="i.id" :key="i.id">
        <template v-for="c in columns" :key="c.key">
          <th v-if="c.key === 'title'" scope="row">
            <a v-if="i.link" :href="withBase(i.link)">{{ i.title }}</a>
            <template v-else>{{ i.title }}</template>
          </th>
          <td v-else-if="c.key === 'badge'">
            <span v-if="i.badge" class="cb-badge" :class="i.badge.type" dir="auto">{{ i.badge.text }}</span>
          </td>
          <td v-else-if="c.key === 'tags'">
            <span v-for="t in i.tags" :key="t" class="cb-tag">{{ t }}</span>
          </td>
          <td v-else :class="[styles.cell, { num: c.numeric }]">{{ i.cells?.[c.key] }}</td>
        </template>
      </tr>
    </tbody>
  </table>
</template>
