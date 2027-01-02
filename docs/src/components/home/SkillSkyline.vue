<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { THEME_STYLES } from '../skills/themes.ts'
import { computed } from 'vue'
import PixelRex from '../shared/PixelRex.vue'
import { useTyping } from './use-typing.ts'
import type { Example } from './use-typing.ts'

interface Tower {
  id: string
  name: string
  skills: number
  demo: number
  names: readonly string[]
}

const { towers, examples, labels } = defineProps<{
  towers: readonly Tower[]
  examples: readonly Example[]
  labels: Record<'demo' | 'none' | 'summary', string>
}>()

const { example, answered } = useTyping(() => examples)

const tallestFirst = computed(() => towers.toSorted((a, b) => b.skills - a.skills))
const skyline = computed(() => {
  const [left, right]: [Tower[], Tower[]] = [[], []]
  for (const [i, t] of tallestFirst.value.entries()) {
    if (i % 2 === 0) {
      right.push(t)
    } else {
      left.unshift(t)
    }
  }
  return [...left, ...right]
})
const lit = computed(() => (answered.value ? towers.find((t) => t.names.includes(example.value.skill))?.id : undefined))
const seat = computed<string | undefined>((last) => lit.value ?? last ?? tallestFirst.value[0]?.id)

const styles = {
  root: css({
    border: 'line',
    marginInline: '0',
    marginBlockEnd: '48',
    marginBlockStart: '32',
    background: 'panel',
  }),
  skyline: css({
    display: 'grid',
    gap: '16',
    alignItems: 'end',
    gridTemplateColumns: '12',
    paddingInline: '24',
    paddingBlockEnd: '0',
    paddingBlockStart: '96',
    _upToMd: {
      gap: '12',
      gridTemplateColumns: '1',
      paddingInline: '16',
      paddingBlockEnd: '0',
      paddingBlockStart: '20',
    },
  }),
  tower: css({
    display: 'grid',
    alignSelf: 'end',
    gridTemplateRows: 'auto-auto-three-lines',
    color: 'text-body',
    fontSize: '13',
    lineHeight: 'title',
    _upToMd: {
      alignItems: 'baseline',
      columnGap: '12',
      gridTemplateColumns: 'content-auto',
      gridTemplateRows: 'none',
      rowGap: '4',
    },
  }),
  squares: css({
    display: 'flex',
    position: 'relative',
    gap: '4',
    flexWrap: 'wrap-reverse',
    _upToMd: {
      gridColumn: 'all',
      gridRow: '2',
      flexWrap: 'wrap',
    },
  }),
  skillBlock: css({
    aspectRatio: 'square',
    border: 'text-2',
    width: 'third',
    color: 'var(--theme, {colors.accent})',
    background: 'currentColor',
    transitionDuration: '300',
    transitionProperty: 'opacity',
    transitionTimingFunction: 'standard',
    _dimmed: {
      opacity: 'dim',
    },
    '&.none': {
      background: 'transparent',
    },
    _upToMd: {
      width: '12',
    },
    _motionReduce: {
      transitionProperty: 'none',
    },
  }),
  rexSeat: css({
    insetBlockEnd: 'full',
    position: 'absolute',
    width: 'full',
    color: 'art',
    animation: 'drop-300',
    _upToMd: {
      display: 'none',
    },
    _motionReduce: {
      animationName: 'none',
    },
  }),
  count: css({
    marginBlockStart: '12',
    color: 'text',
    fontFamily: 'heading',
    fontSize: '24',
    fontWeight: 'title',
    _upToMd: {
      gridColumn: '2',
      marginBlockStart: '0',
      fontSize: '16',
    },
  }),
  name: css({
    _upToMd: {
      gridColumn: '1',
      gridRow: '1',
    },
  }),
  figcaption: css({
    display: 'flex',
    columnGap: '20',
    rowGap: '8',
    paddingInline: '24',
    paddingBlockEnd: '24',
    paddingBlockStart: '0',
    color: 'text-muted',
    fontSize: '13',
    flexWrap: 'wrap',
    _upToMd: {
      paddingInline: '16',
      paddingBlockEnd: '16',
      paddingBlockStart: '16',
    },
  }),
  demoKey: css({
    display: 'inline-block',
    border: 'text-2',
    width: '9-6',
    height: '9-6',
    marginInlineEnd: '8',
    color: 'var(--theme, {colors.accent})',
    background: 'currentColor',
  }),
  noDemoKey: css({
    display: 'inline-block',
    border: 'text-2',
    width: '9-6',
    height: '9-6',
    marginInlineEnd: '8',
    color: 'var(--theme, {colors.accent})',
    background: 'transparent',
  }),
  turn: css({
    marginInlineStart: 'auto',
    _upToMd: {
      flexBasis: 'full',
      minHeight: '48',
    },
  }),
  skill: css({
    color: 'text',
    _after: {
      content: 'dot',
    },
  }),
}
</script>

<template>
  <figure :class="styles.root">
    <div :class="styles.skyline" role="img" :aria-label="labels.summary">
      <div v-for="t in skyline" :key="t.id" :class="[styles.tower, THEME_STYLES[t.id], { dim: lit && lit !== t.id }]">
        <div :class="styles.squares">
          <i v-for="n in t.skills" :key="n" :class="[styles.skillBlock, { none: n > t.demo }]"></i>
          <div v-if="t.id === seat" :class="styles.rexSeat"><PixelRex /></div>
        </div>
        <b :class="styles.count">{{ t.skills }}</b>
        <span :class="styles.name">{{ t.name }}</span>
      </div>
    </div>
    <figcaption :class="styles.figcaption">
      <span><i :class="styles.demoKey"></i>{{ labels.demo }}</span>
      <span><i class="none" :class="styles.noDemoKey"></i>{{ labels.none }}</span>
      <span :class="[styles.turn, lit && THEME_STYLES[lit]]">
        <template v-if="answered"
          ><b :class="styles.skill">{{ example.skill }}</b> {{ example.result }}</template
        >
      </span>
    </figcaption>
  </figure>
</template>
