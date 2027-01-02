<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { pixelPath } from '../shared/pixel-art.ts'
import type { Rule } from '../shared/cards.ts'

const { rule, step } = defineProps<{
  rule: Rule
  step: number
}>()

const styles = {
  rule: css({
    display: 'grid',
    gap: '20',
    _upToMd: {
      gap: '8',
    },
  }),
  part: css({
    display: 'grid',
    gap: '12',
    transitionDuration: '500',
    transitionProperty: 'reveal',
    transitionTimingFunction: 'standard',
    _upToMd: {
      gap: '8',
    },
    _motionReduce: {
      transitionProperty: 'none',
    },
  }),
  person: css({
    display: 'grid',
    alignItems: 'center',
    gridTemplateColumns: '3',
    border: 'line',
    fontSize: '14',
    lineHeight: 'text',
    background: 'bg-2',
    '--ink': '{colors.danger}',
    '&.works': {
      '--ink': '{colors.accent}',
    },
    _upToMd: {
      gridTemplateColumns: 'auto-1-1',
      fontSize: '12',
    },
  }),
  pill: css({
    display: 'flex',
    gap: '12',
    alignItems: 'center',
    padding: '16',
    _upToMd: {
      gap: '6',
      padding: '8',
    },
  }),
  pillIcon: css({
    flex: 'none',
    width: '32',
    height: '32',
    fill: 'var(--ink)',
    _upToMd: {
      width: '20',
      height: '20',
    },
  }),
  gene: css({
    alignContent: 'center',
    alignSelf: 'stretch',
    borderInlineColor: 'var(--ink)',
    borderInlineWidth: '2',
    padding: '16',
    borderInlineStyle: 'solid',
    _upToMd: {
      padding: '8',
    },
  }),
  result: css({
    padding: '16',
    color: 'var(--ink)',
    fontWeight: 'title',
    _upToMd: {
      padding: '8',
    },
  }),
  rulePart: css({
    border: 'line',
    paddingInline: '20',
    paddingBlock: '16',
    color: 'text',
    background: 'bg-2',
    transitionDuration: '500',
    transitionProperty: 'reveal',
    transitionTimingFunction: 'standard',
    '&.off': {
      visibility: 'hidden',
      translate: 'up-32',
      opacity: '0',
    },
    _upToMd: {
      paddingInline: '12',
      paddingBlock: '8',
    },
    _motionReduce: {
      transitionProperty: 'none',
    },
  }),
  file: css({
    margin: '0',
    marginBlockEnd: '8',
    color: 'text-muted',
    fontSize: '13',
    _upToMd: {
      marginBlockEnd: '0',
    },
  }),
  pre: css({
    margin: '0',
    background: 'transparent',
  }),
  code: css({
    display: 'block',
    border: 'none',
    padding: '0',
    color: 'inherit',
    fontFamily: 'mono',
    fontSize: '14',
    lineHeight: 'relaxed',
    background: 'transparent',
    _upToMd: {
      fontSize: '12',
    },
  }),
  agents: css({
    display: 'grid',
    gap: '12',
    gridTemplateColumns: '3',
    transitionDuration: '500',
    transitionProperty: 'reveal',
    transitionTimingFunction: 'standard',
    '&.off': {
      visibility: 'hidden',
      translate: 'up-32',
      opacity: '0',
    },
    _upToMd: {
      gap: '6',
    },
    _motionReduce: {
      transitionProperty: 'none',
    },
  }),
  agent: css({
    border: 'line',
    margin: '0',
    paddingInline: '16',
    paddingBlock: '12',
    fontSize: '14',
    background: 'bg-2',
    _upToMd: {
      paddingInline: '8',
      paddingBlock: '6',
      fontSize: '12',
    },
  }),
  answer: css({
    display: 'block',
    color: 'danger',
    fontWeight: 'title',
  }),
}
</script>

<template>
  <div :class="styles.rule">
    <div :class="styles.part">
      <div v-for="p in rule.people" :key="p.gene" :class="[styles.person, { works: p.works }]">
        <span :class="styles.pill"
          ><svg :class="styles.pillIcon" viewBox="0 0 9 9" shape-rendering="crispEdges">
            <path :d="pixelPath('pill')" /></svg
          >{{ rule.medicine }}</span
        >
        <span :class="styles.gene">{{ p.gene }}</span>
        <b :class="styles.result">{{ p.result }}</b>
      </div>
    </div>
    <div :class="[styles.rulePart, { off: step < 1 }]">
      <p :class="styles.file">{{ rule.file }}</p>
      <pre :class="styles.pre"><code v-for="c in rule.code" :key="c" :class="styles.code">{{ c }}</code></pre>
    </div>
    <div :class="[styles.agents, { off: step < 2 }]">
      <p v-for="a in rule.agents" :key="a" :class="styles.agent">
        <span>{{ a }}</span><b :class="styles.answer">{{ rule.answer }}</b>
      </p>
    </div>
  </div>
</template>
