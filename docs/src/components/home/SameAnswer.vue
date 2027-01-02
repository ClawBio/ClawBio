<script setup lang="ts">
import { css } from '../../../styled-system/css'

type Answer = 'avoid' | 'caution' | 'indeterminate' | 'standard'
const { medicines } = defineProps<{
  medicines: readonly { name: string; use: string; first: Answer; second: Answer }[]
  labels: Record<'differs' | 'first' | 'match' | 'medicine' | 'same' | 'second', string>
  answers: Record<Answer, string>
  total: string
}>()

const cell = css.raw({
  border: 'none',
  paddingInline: '24',
  paddingBlock: '12',
  color: 'text',
  textAlign: 'start',
  background: 'transparent',
  _upToMd: {
    paddingInline: '8',
    paddingBlock: '12',
    fontSize: '13',
  },
})
const firstColumn = css.raw({ _upToMd: { _first: { width: '40%' } } })
const columnHead = css.raw({ color: 'text-muted', fontSize: '14', fontWeight: 'regular' })
const hiddenOnPhone = css.raw({ _upToMd: { display: 'none' } })
const styles = {
  sameAnswer: css({
    border: 'var(--frame, 0)',
    marginInline: '0',
    marginBlock: '32',
    color: 'text',
    background: 'panel',
  }),
  table: css({
    display: 'table',
    border: 'none',
    width: 'full',
    margin: '0',
    _upToMd: {
      tableLayout: 'fixed',
    },
  }),
  tr: css({
    borderBlockStart: 'line',
    background: 'transparent',
  }),
  heading: css(cell, firstColumn, columnHead),
  matchHeading: css(cell, firstColumn, columnHead, hiddenOnPhone),
  medicine: css(cell, firstColumn, { fontSize: '17-6', fontWeight: 'title' }),
  answerCell: css(cell),
  answer: css({
    display: 'flex',
    gap: '4',
    alignItems: 'center',
    _before: {
      flex: 'none',
      width: '12',
      height: '12',
      background: 'text-muted',
      content: 'empty',
    },
    '&.avoid': {
      _before: {
        background: 'danger',
      },
    },
    '&.caution': {
      _before: {
        background: 'warn',
      },
    },
    '&.standard': {
      _before: {
        background: 'art',
      },
    },
  }),
  matchCell: css(cell, hiddenOnPhone),
  verdict: css({
    '&.no': {
      color: 'danger',
    },
    '&.yes': {
      color: 'accent',
    },
  }),
  check: css({
    verticalAlign: 'middle',
  }),
  figcaption: css({
    borderBlockStart: 'line',
    paddingInline: '24',
    paddingBlock: '20',
    fontFamily: 'heading',
    fontSize: '20-8',
    letterSpacing: 'heading',
    _upToMd: {
      paddingInline: '8',
    },
  }),
}
</script>

<template>
  <figure class="same-answer" :class="styles.sameAnswer">
    <table :class="styles.table">
      <thead>
        <tr :class="styles.tr">
          <th :class="styles.heading" scope="col">{{ labels.medicine }}</th>
          <th :class="styles.heading" scope="col">{{ labels.first }}</th>
          <th :class="styles.heading" scope="col">{{ labels.second }}</th>
          <th scope="col" :class="styles.matchHeading">{{ labels.match }}</th>
        </tr>
      </thead>
      <tbody>
        <tr v-for="m in medicines" :key="m.name" :class="styles.tr">
          <th :class="styles.medicine" scope="row">
            {{ m.name }}<small class="small-line">{{ m.use }}</small>
          </th>
          <td v-for="(a, i) in [m.first, m.second]" :key="i" :class="styles.answerCell">
            <span :class="[styles.answer, a]">{{ answers[a] }}</span>
          </td>
          <td :class="styles.matchCell">
            <span :class="[styles.verdict, m.first === m.second ? 'yes' : 'no']"
              ><span v-if="m.first === m.second" class="icon-check" :class="styles.check" aria-hidden="true"></span>
              {{ m.first === m.second ? labels.same : labels.differs }}</span
            >
          </td>
        </tr>
      </tbody>
    </table>
    <figcaption :class="styles.figcaption">{{ total }}</figcaption>
  </figure>
</template>
