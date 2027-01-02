<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { INK_STYLES } from './inks.ts'
import { REX } from '../shared/dinos.ts'
import type { Ink } from '../shared/dinos.ts'

const { groups } = defineProps<{
  groups: { label: string; count: number; ink?: Ink }[]
}>()

const styles = {
  crowd: css({
    marginInline: '0',
    marginBlockEnd: '16',
    marginBlockStart: '32',
    padding: '0',
    listStyle: 'none',
    containIntrinsicSize: 'pen',
    contentVisibility: 'auto',
  }),
  group: css({
    display: 'grid',
    alignItems: 'center',
    columnGap: '24',
    gridTemplateColumns: '1-5',
    rowGap: '8',
    borderBlockStart: 'line',
    margin: '0',
    paddingInline: '0',
    paddingBlock: '16',
    _upToPhone: {
      gridTemplateColumns: '1',
    },
  }),
  groupLabel: css({
    margin: '0',
    lineHeight: 'title',
  }),
  count: css({
    display: 'block',
    color: 'text',
    fontFamily: 'heading',
    fontSize: 'fluid-32-4vw-40',
    fontWeight: 'title',
    lineHeight: 'hero',
    _upToPhone: {
      display: 'inline',
    },
  }),
  rexes: css({
    display: 'flex',
    gap: '6',
    flexWrap: 'wrap',
  }),
  plain: css({
    color: 'text-muted',
  }),
  rex: css({
    width: 'rex-0',
    fill: 'currentColor',
    _motionSafe: {
      _groupHover: {
        '&:nth-child(3n + 1)': {
          animation: 'hop-500',
        },
        '&:nth-child(3n)': {
          animation: 'hop-400',
        },
      },
    },
    _upToPhone: {
      width: '20',
    },
  }),
}
</script>

<template>
  <ul class="crowd" :class="styles.crowd">
    <li v-for="(g, i) in groups" :key="g.label" class="group" :class="styles.group">
      <p :class="styles.groupLabel">
        <b :class="styles.count">{{ g.count }}</b> {{ g.label }}
      </p>
      <div :class="[styles.rexes, g.ink ? INK_STYLES[g.ink] : styles.plain]" aria-hidden="true">
        <svg v-for="k in g.count" :key="k" :class="styles.rex" viewBox="0 0 144 112" shape-rendering="crispEdges">
          <path v-if="i === 0 && k === 1" id="crowd-rex" :d="REX.body + REX.left + REX.right" />
          <use v-else href="#crowd-rex" />
        </svg>
      </div>
    </li>
  </ul>
</template>
