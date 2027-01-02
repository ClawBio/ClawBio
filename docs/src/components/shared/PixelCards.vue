<script setup lang="ts">
import { css, sva } from '../../../styled-system/css'
import { computed } from 'vue'
import PixelRex from './PixelRex.vue'
import type { Card } from './cards.ts'
import { linkTo, newTab } from './links.ts'
import { pixelPath } from './pixel-art.ts'

const { cards, layout } = defineProps<{
  cards: readonly Card[]
  layout: 'mosaic' | 'poster' | 'row' | 'portrait'
}>()

const look = sva({
  slots: ['cards', 'card', 'art', 'picture', 'word', 'pre', 'words'],
  base: {
    cards: {
      display: 'grid',
      gap: '16',
      marginInline: '0',
      marginBlockEnd: '24',
      marginBlockStart: '32',
      containIntrinsicSize: 'pen',
      contentVisibility: 'auto',
      _last: {
        marginBlockEnd: '0',
      },
    },
    card: {
      display: 'flex',
      flexDirection: 'column',
      border: 'line',
      borderRadius: 'sm',
      background: 'bg-2',
    },
    art: {
      color: 'art',
    },
    picture: {
      fill: 'currentColor',
    },
    word: {
      marginInline: '0',
      marginBlockEnd: '0',
      marginBlockStart: '6',
      lineHeight: 'text',
      _before: {
        content: 'data-word',
      },
    },
    words: {
      display: 'flex',
      flex: '1',
      flexDirection: 'column',
      padding: '20',
    },
  },
  variants: {
    layout: {
      poster: {
        cards: {
          gridTemplateColumns: '3',
          _upToLg: {
            gridTemplateColumns: '2',
          },
          _upToPhone: {
            gridTemplateColumns: '1',
          },
        },
        art: {
          display: 'grid',
          padding: '32',
          background: 'accent-soft',
          placeItems: 'center',
          '&.tint-1': {
            color: 'on-action',
            background: 'action',
          },
          '&.tint-2': {
            background: 'bg-3',
          },
        },
        picture: {
          width: '96',
        },
      },
      portrait: {
        cards: {
          gridTemplateColumns: '4',
          _upToWide: {
            gridTemplateColumns: '3',
          },
          _upToLg: {
            gridTemplateColumns: '2',
          },
          _upToPhone: {
            gap: '12',
          },
        },
        art: {
          maxWidth: 'full',
          width: 'rex-5',
          marginInline: 'auto',
          marginBlockEnd: '0',
          marginBlockStart: '36',
          '&.shade-1': {
            color: 'accent-hover',
          },
          '&.shade-2': {
            color: 'rex-pale',
          },
          '&.shade-3': {
            color: 'rex-deep',
          },
        },
        words: {
          _upToPhone: {
            padding: '12',
          },
        },
      },
      row: {
        cards: {
          columnGap: '48',
          gridTemplateColumns: '2',
          rowGap: '0',
          _upToPhone: {
            gridTemplateColumns: '1',
          },
        },
        card: {
          gap: '16',
          flexDirection: 'row',
          borderInlineWidth: '0',
          borderBlockEndWidth: '0',
          paddingInline: '0',
          paddingBlock: '20',
          background: 'transparent',
        },
        art: {
          flex: 'none',
          width: 'rex-3',
          paddingBlockStart: '4',
        },
        words: {
          padding: '0',
        },
      },
      mosaic: {
        cards: {
          gap: '12',
          gridAutoRows: 'tile',
          gridTemplateColumns: '4',
          _upToLg: {
            gridTemplateColumns: '2',
          },
        },
        card: {
          '&:is(.wide, .big)': {
            gridColumn: 'span-2',
          },
          '&.big': {
            gridRow: 'span-2',
            background: 'accent-soft',
          },
          '&:has(.word)': {
            color: 'on-action',
            background: 'action',
          },
        },
        art: {
          display: 'grid',
          flex: '1',
          paddingInline: '20',
          paddingBlockEnd: '0',
          paddingBlockStart: '20',
          placeItems: 'center start',
          '&.big': {
            placeItems: 'center',
          },
          '&:has(.word)': {
            color: 'inherit',
          },
        },
        picture: {
          width: 'rex-4',
          '&.big': {
            width: '50%',
          },
        },
        word: {
          marginBlockStart: '0',
          fontFamily: 'heading',
          fontSize: 'poster',
          fontWeight: 'title',
          letterSpacing: 'heading',
          lineHeight: 'hero',
        },
        pre: {
          whiteSpace: 'pre-wrap',
          width: 'full',
          margin: '0',
        },
        words: {
          flex: 'none',
          _upToPhone: {
            padding: '12',
          },
        },
      },
    },
  },
})
const parts = computed(() => look({ layout }))

const styles = {
  code: css({
    display: 'block',
    border: 'none',
    padding: '0',
    color: 'accent',
    fontFamily: 'mono',
    fontSize: '15',
    lineHeight: 'relaxed',
    background: 'transparent',
  }),
  tests: css({
    display: 'flex',
    gap: '4',
    flexWrap: 'wrap',
  }),
  testMark: css({
    border: 'art-2',
    width: '12',
    height: '12',
    background: 'art',
    '&.failed': {
      borderColor: 'danger',
      background: 'transparent',
    },
  }),
  h3: css({
    margin: '0',
    fontSize: '18',
    lineHeight: 'title',
    '&.big': {
      fontSize: 'fluid-22-3vw-32',
    },
    '&.on-word': {
      color: 'inherit',
    },
  }),
  titleLink: css({
    display: 'inline-block',
    minHeight: 'target-min',
  }),
  text: css({
    marginInline: '0',
    marginBlockEnd: '0',
    marginBlockStart: '6',
    lineHeight: 'text',
  }),
  note: css({
    marginInline: '0',
    marginBlockEnd: '0',
    marginBlockStart: '6',
    color: 'text-muted',
    fontSize: '14',
    lineHeight: 'text',
  }),
  links: css({
    display: 'flex',
    alignItems: 'center',
    columnGap: '16',
    rowGap: '8',
    marginInline: '0',
    marginBlockEnd: '0',
    marginBlockStart: 'auto',
    paddingBlockStart: '12',
    lineHeight: 'text',
    flexWrap: 'wrap',
  }),
  link: css({
    lineHeight: 'relaxed',
    '&.main': {
      borderRadius: 'sm',
      paddingInline: '12',
      paddingBlock: '4',
      color: 'on-action',
      textDecoration: 'none',
      fontWeight: 'title',
      background: 'action',
      _hover: {
        background: 'action-hover',
      },
    },
  }),
}
</script>

<template>
  <div :class="parts.cards">
    <article v-for="(c, i) in cards" :key="c.title" class="card" :class="[parts.card, c.size]">
      <div :class="[parts.art, c.size, `shade-${i % 4}`, `tint-${i % 3}`]">
        <p v-if="c.word" class="word" :class="parts.word" :data-word="c.word" aria-hidden="true"></p>
        <pre
          v-else-if="c.code"
          :class="parts.pre"
        ><code v-for="line in c.code" :key="line" :class="styles.code">{{ line }}</code></pre>
        <div v-else-if="c.tests" :class="styles.tests" aria-hidden="true">
          <i v-for="n in c.tests.total" :key="n" :class="[styles.testMark, { failed: n > c.tests.pass }]"></i>
        </div>
        <svg
          v-else-if="c.art"
          :class="[parts.picture, c.size]"
          viewBox="0 0 9 9"
          shape-rendering="crispEdges"
          aria-hidden="true"
        >
          <path :d="pixelPath(c.art)" />
        </svg>
        <PixelRex v-else :class="[parts.picture, c.size]" :dino="c.dino" :crown="c.crown ?? false" />
      </div>
      <div class="words" :class="parts.words">
        <h3 :class="[styles.h3, c.size, { 'on-word': c.word }]">
          <a v-if="c.link" :class="styles.titleLink" v-bind="linkTo(c.link)"
            >{{ c.title }}<span class="visually-hidden">{{ newTab(c.link) }}</span></a
          >
          <template v-else>{{ c.title }}</template>
        </h3>
        <p v-if="c.text" :class="styles.text">{{ c.text }}</p>
        <p v-if="c.note" :class="styles.note">{{ c.note }}</p>
        <p v-if="c.links?.length" :class="styles.links">
          <a
            v-for="l in c.links"
            :key="l.href"
            v-bind="linkTo(l.href)"
            :class="[styles.link, { main: l.main, 'no-icon': l.main }]"
            >{{ l.text }}<span class="visually-hidden">: {{ c.title }}{{ newTab(l.href) }}</span></a
          >
        </p>
      </div>
    </article>
  </div>
</template>
