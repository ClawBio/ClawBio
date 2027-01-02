<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { onBeforeUnmount, onMounted, shallowRef, useTemplateRef } from 'vue'
import DrugRule from './DrugRule.vue'
import NotebookField from './NotebookField.vue'
import type { Rule } from '../shared/cards.ts'

interface Step {
  figure: string
  text: string
}

const { steps, picture } = defineProps<{
  steps: readonly Step[]
  picture: Rule | { left: readonly number[]; labels: { going: string; lost: string } }
}>()

const items = useTemplateRef<HTMLElement[]>('items')
const step = shallowRef(0)
let watching: IntersectionObserver | undefined

onMounted(() => {
  watching = new IntersectionObserver(
    (entries) => {
      for (const { isIntersecting, target } of entries) {
        if (isIntersecting) {
          step.value = items.value?.findIndex((item) => item === target) ?? 0
        }
      }
    },
    { rootMargin: '-66% 0px -33% 0px' },
  )
  for (const item of items.value ?? []) {
    watching.observe(item)
  }
})
onBeforeUnmount(() => {
  watching?.disconnect()
})

const styles = {
  scene: css({
    display: 'grid',
    columnGap: '64',
    gridTemplateColumns: '2-3',
    rowGap: '0',
    _upToMd: {
      gridTemplateColumns: '1',
      background: 'inherit',
    },
  }),
  stage: css({
    display: 'grid',
    insetBlockStart: 'story-top',
    position: 'sticky',
    alignContent: 'center',
    gridColumn: '2',
    gridRow: '1',
    height: 'story-step',
    _upToMd: {
      zIndex: '1',
      insetBlockStart: '0',
      gridColumn: '1',
      height: 'auto',
      paddingBlock: '16',
      background: 'inherit',
      _after: {
        insetInline: '0',
        insetBlockEnd: 'auto',
        insetBlockStart: 'full',
        position: 'absolute',
        height: '64',
        background: 'inherit',
        maskImage: 'fade',
        content: 'empty',
        pointerEvents: 'none',
      },
    },
  }),
  steps: css({
    gridColumn: '1',
    gridRow: '1',
    margin: '0',
    padding: '0',
    listStyle: 'none',
    _upToMd: {
      gridRow: '2',
    },
  }),
  step: css({
    display: 'flex',
    flexDirection: 'column',
    justifyContent: 'center',
    minHeight: 'story-step',
    margin: '0',
    _upToMd: {
      minHeight: 'story-step-phone',
    },
  }),
  text: css({
    maxWidth: 'measure-event',
    marginInline: '0',
    marginBlockEnd: '0',
    marginBlockStart: '12',
    fontSize: '17-6',
  }),
  number: css({
    display: 'block',
    margin: '0',
    marginBlockEnd: '12',
    color: 'text-muted',
    textWrap: 'balance',
    fontFamily: 'heading',
    fontSize: 'poster',
    fontVariantNumeric: 'tabular-nums',
    fontWeight: 'title',
    letterSpacing: 'heading',
    lineHeight: 'hero',
    transitionDuration: '300',
    transitionProperty: 'color',
    transitionTimingFunction: 'standard',
    '&.on': {
      color: 'text',
    },
    _motionReduce: {
      transitionProperty: 'none',
    },
  }),
  heading: css({
    display: 'block',
    margin: '0',
    color: 'text-muted',
    textWrap: 'balance',
    fontFamily: 'heading',
    fontSize: 'hero',
    fontWeight: 'title',
    letterSpacing: 'heading',
    lineHeight: 'hero',
    transitionDuration: '300',
    transitionProperty: 'color',
    transitionTimingFunction: 'standard',
    '&.on': {
      color: 'text',
    },
    _motionReduce: {
      transitionProperty: 'none',
    },
  }),
}
</script>

<template>
  <div class="scene" :class="styles.scene">
    <div class="stage" :class="styles.stage" aria-hidden="true">
      <NotebookField v-if="'left' in picture" v-bind="picture" :step="step" />
      <DrugRule v-else :rule="picture" :step="step" />
    </div>
    <ol :class="styles.steps">
      <li v-for="(s, i) in steps" :key="s.figure" ref="items" :class="[styles.step, { on: i === step }]">
        <p v-if="/^\d/u.test(s.figure)" :class="styles.text">
          <span :class="[styles.number, { on: i === step }]">{{ s.figure }}</span> {{ s.text }}
        </p>
        <template v-else>
          <h3 :class="[styles.heading, { on: i === step }]">{{ s.figure }}</h3>
          <p :class="styles.text">{{ s.text }}</p>
        </template>
      </li>
    </ol>
  </div>
</template>
