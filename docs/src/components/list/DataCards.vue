<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { fill, QuotedText } from '../shared/text.ts'
import { withBase } from '../shared/links.ts'
import type { ListItem, ListLabels } from './data-list.ts'

const { items, labels } = defineProps<{
  items: ListItem[]
  labels: ListLabels
}>()
const reading = defineModel<string>('reading', { required: true })

const hasFacts = (item: ListItem): boolean => item.badge !== undefined || (item.meta ?? []).length > 0

const styles = {
  cards: css({
    display: 'grid',
    gap: '20',
    alignItems: 'stretch',
    gridTemplateColumns: '3',
    margin: '0',
    padding: '0',
    listStyle: 'none',
    _upToWide: {
      gridTemplateColumns: '2',
    },
    _upToPhone: {
      gridTemplateColumns: '1',
    },
  }),
  card: css({
    display: 'flex',
    flexDirection: 'column',
    border: 'line',
    borderRadius: 'lg',
    minWidth: '0',
    margin: '0',
    padding: '24',
    background: 'bg-2',
    scrollMarginBlockStart: 'nav-height-20',
    containIntrinsicSize: 'card',
    contentVisibility: 'auto',
    _upToPhone: {
      padding: '20',
    },
  }),
  about: css({
    display: 'grid',
    gap: '12',
    gridTemplateColumns: '1',
  }),
  name: css({
    border: 'none',
    margin: '0',
    padding: '0',
    fontSize: '18',
    fontWeight: 'title',
    letterSpacing: 'normal',
    lineHeight: 'title',
    overflowWrap: 'anywhere',
  }),
  meta: css({
    color: 'text-muted',
    fontSize: '12',
  }),
  description: css({
    color: 'text',
    fontSize: '14',
    lineHeight: 'text',
  }),
  detail: css({
    marginInline: '0',
    marginBlockEnd: '0',
    marginBlockStart: 'auto',
    paddingBlockStart: '20',
    color: 'text',
    fontSize: '14',
    lineHeight: 'text',
  }),
  link: css({
    display: 'inline-block',
    minHeight: 'target-min',
  }),
}
</script>

<template>
  <ul class="cards" :class="styles.cards" :aria-label="labels.list">
    <li
      v-for="i in items"
      :id="i.id"
      :key="i.id"
      class="card"
      :class="styles.card"
      @pointerenter="reading = i.id"
      @pointerleave="reading = ''"
      @focusin="reading = i.id"
      @focusout="reading = ''"
    >
      <div :class="styles.about">
        <h2 :class="styles.name">{{ i.title }}</h2>
        <span v-if="hasFacts(i)" :class="styles.meta">
          {{ i.meta?.[0]
          }}<span v-if="i.badge" class="cb-badge" :class="i.badge.type" dir="auto">{{ i.badge.text }}</span>
        </span>
        <span v-for="m in i.meta?.slice(1)" :key="m" :class="styles.meta">{{ m }}</span>
        <span v-if="i.description" :class="styles.description"><QuotedText :text="i.description" /></span>
        <span v-if="i.tags?.length">
          <span class="visually-hidden">{{ labels.tags }} </span>
          <span v-for="t in i.tags" :key="t" class="cb-tag">{{ t }}</span>
        </span>
      </div>
      <p v-if="i.link && labels.read" :class="styles.detail">
        <a :class="styles.link" :href="withBase(i.link)">{{ fill(labels.read, { name: i.title }) }}</a>
      </p>
    </li>
  </ul>
</template>
