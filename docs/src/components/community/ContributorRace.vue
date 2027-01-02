<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { useTemplateRef } from 'vue'
import PixelRex from '../shared/PixelRex.vue'
import { calm } from '../../scripts/dom.ts'
import { onFirstSight } from '../shared/motion.ts'
import { NEW_TAB } from '../shared/links.ts'
import { formatCount } from '../shared/numbers.ts'
import type { Person } from '../shared/cards.ts'

const { people } = defineProps<{ people: Person[] }>()

const AGAIN = 'Race again'
const list = useTemplateRef<HTMLElement>('list')
const runners = useTemplateRef<HTMLElement[]>('runners')

const count = (p: Person): string => formatCount(p.commits)

function race(): void {
  const most = people[0]?.commits ?? 1
  const still = calm()
  for (const [i, el] of (runners.value ?? []).entries()) {
    const share = (people[i]?.commits ?? 0) / most
    const finish = `calc(${String(share * 100)}% - ${String(share * el.offsetWidth)}px)`
    for (const a of el.getAnimations()) {
      a.cancel()
    }
    el.style.left = finish
    if (!still) {
      el.classList.add('running')
      const run = el.animate([{ left: '0' }, { left: finish }], { duration: 300 + 2700 * share })
      run.addEventListener('finish', () => {
        el.classList.remove('running')
      })
    }
  }
}
onFirstSight(list, race, 0.4)

const styles = {
  people: css({
    border: 'line',
    borderRadius: 'sm',
    margin: '0',
    padding: '0',
    background: 'bg-2',
    listStyle: 'none',
  }),
  person: css({
    display: 'grid',
    gap: '16',
    alignItems: 'center',
    gridTemplateColumns: 'lane',
    height: 'lane-height',
    margin: '0',
    paddingInline: '16',
    paddingBlock: '0',
    '&:not(:first-child)': {
      borderBlockStart: 'line',
    },
    _upToPhone: {
      gridTemplateColumns: 'mark-1-auto',
      height: 'auto',
      paddingInline: '12',
      paddingBlock: '12',
    },
  }),
  place: css({
    color: 'text-muted',
    fontFamily: 'heading',
    fontSize: '18',
  }),
  name: css({
    color: 'text',
    textDecoration: 'none',
    fontSize: '14',
    fontWeight: 'regular',
    lineHeight: 'title',
    overflowWrap: 'anywhere',
    _hover: {
      color: 'art',
    },
  }),
  role: css({
    display: 'block',
    color: 'warn',
    fontSize: '12',
  }),
  track: css({
    position: 'relative',
    height: 'full',
    _before: {
      inset: '0',
      position: 'absolute',
      content: 'empty',
      pattern: 'dotted-line',
    },
    _upToPhone: {
      gridColumn: 'all',
      gridRow: '2',
      height: '48',
    },
  }),
  runner: css({
    insetInlineStart: '0',
    insetBlockEnd: '12',
    position: 'absolute',
    width: '48',
    color: 'accent',
  }),
  count: css({
    color: 'text',
    fontVariantNumeric: 'tabular-nums',
    textAlign: 'end',
  }),
  again: css({
    border: 'line',
    borderRadius: 'sm',
    minHeight: '36',
    marginBlockStart: '12',
    paddingInline: '12',
    paddingBlock: '0',
    color: 'text',
    fontSize: '13',
    _hover: {
      borderColor: 'border-strong',
    },
    _motionReduce: {
      display: 'none',
    },
  }),
}
</script>

<template>
  <div class="race">
    <ol ref="list" :class="styles.people">
      <li v-for="(p, i) in people" :key="p.login" :class="styles.person">
        <span :class="styles.place" aria-hidden="true">{{ i + 1 }}</span>
        <a :href="p.url" class="no-icon" :class="styles.name" target="_blank" rel="noopener"
          >{{ p.login }}<small v-if="p.role" :class="styles.role">{{ p.role }}</small
          ><span class="visually-hidden">{{ NEW_TAB }}</span></a
        >
        <span :class="styles.track">
          <span ref="runners" :class="styles.runner"><PixelRex :crown="p.role !== undefined" /></span>
        </span>
        <span :class="styles.count" aria-hidden="true">{{ count(p) }}</span>
        <span class="visually-hidden">{{ `commits: ${count(p)}` }}</span>
      </li>
    </ol>
    <button :class="styles.again" type="button" @click="race">{{ AGAIN }}</button>
  </div>
</template>
