<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { computed } from 'vue'
import { withBase } from '../shared/links.ts'
import { paused } from '../shared/motion.ts'
import { pixelPath } from '../shared/pixel-art.ts'
import type { PixelArt } from '../shared/pixel-art.ts'

interface Source {
  name: string
  text: string
  art: PixelArt
  link: string
}

const { sources, label } = defineProps<{
  sources: Source[]
  label: string
}>()

const rows = computed(() => {
  const half = Math.ceil(sources.length / 2)
  return [sources.slice(0, half), sources.slice(half)]
})

const styles = {
  belts: css({
    display: 'grid',
    gap: '12',
    overflow: 'hidden',
    mask: 'fade-sides',
    '&:has(a:focus-visible)': {
      mask: 'none',
    },
    _motionReduce: {
      mask: 'none',
    },
  }),
  belt: css({
    display: 'flex',
    width: 'max-content',
    animation: 'drift',
    '&:nth-child(2)': {
      animationDirection: 'reverse',
    },
    _groupHover: {
      animationPlayState: 'paused',
    },
    '&.off': {
      animationPlayState: 'paused',
    },
    _groupHasFocus: {
      width: 'auto',
      animationName: 'none',
    },
    _motionReduce: {
      width: 'auto',
      animationName: 'none',
    },
  }),
  row: css({
    display: 'flex',
    margin: '0',
    padding: '0',
    listStyle: 'none',
    _groupHasFocus: {
      rowGap: '12',
      flexWrap: 'wrap',
      '&.copy': {
        display: 'none',
      },
    },
    _motionReduce: {
      rowGap: '12',
      flexWrap: 'wrap',
      '&.copy': {
        display: 'none',
      },
    },
  }),
  source: css({
    margin: '0',
    paddingInlineEnd: '12',
  }),
  link: css({
    display: 'flex',
    gap: '16',
    alignItems: 'center',
    border: 'line',
    borderRadius: 'sm',
    height: 'belt-height',
    paddingInline: '20',
    paddingBlock: '0',
    color: 'text-muted',
    textDecoration: 'none',
    fontSize: '13',
    lineHeight: 'title',
    background: 'bg-2',
    whiteSpace: 'nowrap',
    '&:is(:hover, :focus-visible)': {
      borderColor: 'accent',
    },
  }),
  icon: css({
    flex: 'none',
    width: 'icon-pixel',
    height: 'icon-pixel',
    fill: 'art',
  }),
  name: css({
    display: 'block',
    color: 'text',
    fontFamily: 'heading',
    fontSize: '17-6',
    fontWeight: 'title',
  }),
}
</script>

<template>
  <div class="belts group" :class="styles.belts">
    <div v-for="(row, n) in rows" :key="n" class="belt" :class="[styles.belt, { off: paused }]">
      <ul
        v-for="copy in 2"
        :key="copy"
        :class="[styles.row, { copy: copy === 2 }]"
        :aria-label="label"
        :inert="copy === 2"
      >
        <li v-for="s in row" :key="s.name" :class="styles.source">
          <a :class="styles.link" :href="withBase(s.link)">
            <svg :class="styles.icon" viewBox="0 0 9 9" shape-rendering="crispEdges" aria-hidden="true">
              <path :d="pixelPath(s.art)" />
            </svg>
            <span
              ><b :class="styles.name">{{ s.name }}</b
              >{{ s.text }}</span
            >
          </a>
        </li>
      </ul>
    </div>
  </div>
</template>
