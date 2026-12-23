<script setup lang="ts">
// One DNA file checked twice by the same skill: some of its medicines, with the answer each run gave
// and whether the two agree. The runs are real (.vitepress/data/replay.json).
type Answer = 'avoid' | 'caution' | 'indeterminate' | 'standard'

const { medicines } = defineProps<{
  medicines: readonly { name: string; use: string; first: string; second: string }[]
  /** `medicine`, `first`, `second`, `match`: the columns; `same`, `differs`: the last one's words. */
  labels: Record<'differs' | 'first' | 'match' | 'medicine' | 'same' | 'second', string>
  /** What the skill's answers are called here. */
  answers: Record<Answer, string>
  /** The result over every medicine, not only those shown. */
  total: string
}>()
</script>

<template>
  <figure class="same-answer">
    <table>
      <thead>
        <tr>
          <th scope="col">{{ labels.medicine }}</th>
          <th scope="col">{{ labels.first }}</th>
          <th scope="col">{{ labels.second }}</th>
          <th scope="col" class="match">{{ labels.match }}</th>
        </tr>
      </thead>
      <tbody>
        <tr v-for="m in medicines" :key="m.name">
          <th scope="row">
            {{ m.name }}<small>{{ m.use }}</small>
          </th>
          <td v-for="(a, i) in [m.first, m.second]" :key="i">
            <span class="answer" :class="a">{{ answers[a as Answer] }}</span>
          </td>
          <td class="match">
            <span :class="m.first === m.second ? 'yes' : 'no'">{{
              m.first === m.second ? labels.same : labels.differs
            }}</span>
          </td>
        </tr>
      </tbody>
    </table>
    <figcaption>{{ total }}</figcaption>
  </figure>
</template>

<style scoped>
/* fallow-ignore-file css-dead-surface -- .vp-doc is VitePress' content wrapper, an ancestor outside this component */
.same-answer {
  margin: var(--cb-space-32) 0;
  color: var(--cb-text);
  background: var(--cb-bg);
}

.vp-doc table {
  display: table;
  width: 100%;
  margin: 0;
}

.vp-doc tr {
  border-top: var(--cb-border-width) solid var(--cb-border);
  background: none;
}

.vp-doc :is(th, td) {
  padding: var(--cb-space-12) var(--cb-space-24);
  border: 0;
  text-align: start;
  color: var(--cb-text);
  background: none;
}

.vp-doc thead th {
  font-size: var(--cb-font-size-14);
  font-weight: var(--cb-weight-regular);
  color: var(--cb-text-muted);
}

.vp-doc tbody th {
  font-size: var(--cb-font-size-17-6);
  font-weight: var(--cb-weight-title);
}

small {
  display: block;
  font-size: var(--cb-font-size-13);
  font-weight: var(--cb-weight-regular);
  color: var(--cb-text-muted);
}

.answer {
  display: flex;
  gap: var(--cb-space-4);
  align-items: center;
}

.answer::before {
  content: '';
  flex: none;
  width: var(--cb-space-12);
  height: var(--cb-space-12);
  background: var(--cb-text-muted);
}

.avoid::before {
  background: var(--cb-danger);
}

.caution::before {
  background: var(--cb-warn);
}

.standard::before {
  background: var(--cb-accent);
}

.yes {
  color: var(--cb-accent);
}

.yes::before {
  content: '✓ ' / '';
}

.no {
  color: var(--cb-danger);
}

figcaption {
  padding: var(--cb-space-20) var(--cb-space-24);
  border-top: var(--cb-border-width) solid var(--cb-border);
  font-family: var(--cb-font-heading);
  font-size: var(--cb-font-size-20-8);
  letter-spacing: var(--cb-tracking-heading);
}

@media (width <= 768px) {
  .vp-doc table {
    table-layout: fixed;
  }

  .vp-doc .same-answer :is(th, td) {
    padding: var(--cb-space-12) var(--cb-space-8);
    font-size: var(--cb-font-size-13);
  }

  .vp-doc th:first-child {
    width: 40%;
  }

  /* the ticks say it without the words */
  .match {
    display: none;
  }

  figcaption {
    padding-inline: var(--cb-space-8);
  }
}
</style>
