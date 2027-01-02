<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { computed, shallowRef } from 'vue'
import { DINO_DRAWINGS } from '../shared/dinos.ts'
import type { DinoName } from '../shared/dinos.ts'
import { linkTo, newTab, withBase } from '../shared/links.ts'
import { formatCount } from '../shared/numbers.ts'
import { fill } from '../shared/text.ts'
import type { PastEvent, WallLabels } from './events.ts'

const { events, labels } = defineProps<{
  events: PastEvent[]
  labels: WallLabels
}>()

const chosen = shallowRef('')
const filters = computed(() => [
  { kind: '', text: labels.all, count: events.length },
  ...Object.entries(labels.kinds).map(([kind, text]) => ({
    kind,
    text,
    count: events.filter((e) => e.kind === kind).length,
  })),
])
const shown = computed(() => events.filter((e) => chosen.value === '' || e.kind === chosen.value))
const isBig = (e: PastEvent): boolean => e === events[0]
const drawing = (id: DinoName): { viewBox: string; preserveAspectRatio: string } => ({
  viewBox: `0 0 ${String(DINO_DRAWINGS[id].width)} ${String(DINO_DRAWINGS[id].height)}`,
  preserveAspectRatio: 'xMaxYMax meet',
})
const guests = (n: number): string => fill(labels.guests, { count: formatCount(n) })

const styles = {
  filters: css({
    display: 'flex',
    gap: '8',
    marginInline: '0',
    marginBlockEnd: '32',
    marginBlockStart: '8',
    flexWrap: 'wrap',
  }),
  filter: css({
    border: 'input',
    borderRadius: 'sm',
    minHeight: 'control-height',
    paddingInline: '16',
    paddingBlock: '0',
    color: 'text',
    fontSize: '15',
    fontWeight: 'title',
    _hover: {
      borderColor: 'text',
    },
    _pressed: {
      borderColor: 'text',
      color: 'bg',
      background: 'text',
    },
  }),
  cards: css({
    display: 'grid',
    gap: '16',
    gridTemplateColumns: '4',
    margin: '0',
    padding: '0',
    listStyle: 'none',
    _upToLg: {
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
    borderRadius: 'sm',
    margin: '0',
    background: 'bg-2',
    overflow: 'hidden',
    '&.big': {
      gridColumn: 'span-2',
      gridRow: 'span-2',
    },
    _upToLg: {
      '&.big': {
        gridRow: 'auto',
      },
    },
    _upToPhone: {
      '&.big': {
        gridColumn: 'auto',
      },
      '&:not(.big)': {
        display: 'grid',
        gridTemplateColumns: '1-2',
      },
    },
  }),
  poster: css({
    position: 'relative',
    aspectRatio: 'photo',
    color: 'accent',
    background: 'accent-soft',
    overflow: 'hidden',
    '&.bright': {
      color: 'accent-soft',
      background: 'accent',
    },
    '&.deep': {
      color: 'helix-5',
      background: 'poster-deep',
    },
    '&.pale': {
      color: 'accent-soft',
      background: 'rex-pale',
    },
    '&.plain': {
      color: 'text',
      background: 'bg-2',
    },
    '&.big': {
      flex: '1',
      aspectRatio: 'auto',
      minHeight: 'reel-height',
    },
    _upToPhone: {
      '&:not(.big)': {
        aspectRatio: 'auto',
      },
    },
  }),
  photo: css({
    objectFit: 'cover',
    width: 'full',
    height: 'full',
    margin: '0',
    '&.big': {
      inset: '0',
      position: 'absolute',
      opacity: 'faint',
    },
  }),
  posterWord: css({
    insetInlineEnd: 'auto',
    insetInlineStart: '16',
    insetBlockEnd: 'auto',
    insetBlockStart: '8',
    position: 'absolute',
    fontFamily: 'heading',
    fontSize: 'fluid-22-3vw-32',
    fontWeight: 'title',
    letterSpacing: 'heading',
    lineHeight: 'title',
    '&.big': {
      color: 'text',
      fontSize: 'poster',
      lineHeight: 'hero',
    },
    _upToPhone: {
      '&:not(.big)': {
        insetInlineStart: '8',
        fontSize: '18',
      },
    },
  }),
  posterRex: css({
    insetInlineEnd: '12',
    insetInlineStart: 'auto',
    insetBlockEnd: '0',
    insetBlockStart: 'auto',
    position: 'absolute',
    width: '72%',
    height: '58%',
    fill: 'currentColor',
  }),
  about: css({
    display: 'flex',
    flex: '1',
    gap: '6',
    flexDirection: 'column',
    padding: '16',
    '&.big': {
      flex: 'none',
      padding: '24',
    },
  }),
  date: css({
    margin: '0',
    color: 'accent',
    fontSize: '14',
    fontWeight: 'title',
    lineHeight: 'text',
  }),
  h3: css({
    margin: '0',
    fontSize: '17-6',
    lineHeight: 'title',
    '&.big': {
      fontSize: '24',
    },
  }),
  place: css({
    margin: '0',
    color: 'text-muted',
    fontSize: '14',
    lineHeight: 'text',
  }),
  links: css({
    display: 'flex',
    columnGap: '16',
    rowGap: '4',
    margin: '0',
    marginBlockStart: 'auto',
    paddingBlockStart: '6',
    color: 'text-muted',
    fontSize: '14',
    lineHeight: 'text',
    flexWrap: 'wrap',
  }),
  link: css({
    minHeight: 'target-min',
    _focusVisible: {
      outlineOffset: '-line-3',
    },
  }),
  more: css({
    display: 'flex',
    flexDirection: 'column',
    border: 'on-action',
    borderRadius: 'sm',
    margin: '0',
    background: 'accent',
    overflow: 'hidden',
    '--focus': '{colors.accent-soft}',
  }),
  moreLink: css({
    display: 'flex',
    flex: '1',
    gap: '24',
    flexDirection: 'column',
    justifyContent: 'space-between',
    padding: '16',
    color: 'accent-soft',
    textDecoration: 'none',
    fontFamily: 'heading',
    fontSize: '24',
    lineHeight: 'tight',
    _focusVisible: {
      outlineOffset: '-line-3',
    },
  }),
  moreRex: css({
    alignSelf: 'flex-end',
    width: '80%',
    height: '96',
    fill: 'currentColor',
  }),
}
</script>

<template>
  <div class="event-wall">
    <div :class="styles.filters" role="group" :aria-label="labels.show">
      <button
        v-for="f in filters"
        :key="f.kind"
        :class="styles.filter"
        type="button"
        :aria-pressed="chosen === f.kind"
        @click="chosen = f.kind"
      >
        {{ f.text }} {{ f.count }}
      </button>
    </div>
    <ul class="cards" :class="styles.cards">
      <li v-for="e in shown" :key="e.title" :class="[styles.card, { big: isBig(e) }]">
        <div class="dark" :class="[styles.poster, e.poster.ink, { big: isBig(e) }]">
          <img
            v-if="e.poster.photo"
            :class="[styles.photo, { big: isBig(e) }]"
            :src="withBase(e.poster.photo)"
            alt=""
            width="800"
            height="600"
            loading="lazy"
          />
          <b v-if="e.poster.word" :class="[styles.posterWord, { big: isBig(e) }]" aria-hidden="true">{{
            e.poster.word
          }}</b>
          <svg v-if="e.poster.dino" :class="styles.posterRex" v-bind="drawing(e.poster.dino)" aria-hidden="true">
            <path :d="DINO_DRAWINGS[e.poster.dino].path" fill-rule="evenodd" />
          </svg>
        </div>
        <div :class="[styles.about, { big: isBig(e) }]">
          <p :class="styles.date">{{ e.date }}</p>
          <h3 :class="[styles.h3, { big: isBig(e) }]" :lang="e.lang">{{ e.title }}</h3>
          <p v-if="e.place" :class="styles.place">{{ e.place }}</p>
          <p v-if="e.guests" :class="styles.place">{{ guests(e.guests) }}</p>
          <p :class="styles.links">
            <a v-for="l in e.links" :key="l.href" v-bind="linkTo(l.href)" class="no-icon" :class="styles.link"
              >{{ l.text }}<span class="visually-hidden">: {{ e.title }}{{ newTab(l.href) }}</span></a
            >
          </p>
        </div>
      </li>
      <li v-if="chosen === ''" class="dark" :class="styles.more">
        <a v-bind="linkTo(labels.more.href)" class="no-icon" :class="styles.moreLink">
          {{ labels.more.text }}<span class="visually-hidden">{{ newTab(labels.more.href) }}</span>
          <svg :class="styles.moreRex" v-bind="drawing('dilophosaurus')" aria-hidden="true">
            <path :d="DINO_DRAWINGS.dilophosaurus.path" fill-rule="evenodd" />
          </svg>
        </a>
      </li>
    </ul>
  </div>
</template>
