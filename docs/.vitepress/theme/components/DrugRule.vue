<script setup lang="ts">
// How one medicine's rule becomes the same answer from every agent, in three parts that appear one
// by one: what a gene does to the medicine, the skill's code for it, and what each agent says.
import { pixelPath } from './home/pixel-art.ts'

export interface Rule {
  medicine: string
  /** What happens to the medicine: with the gene working, and without. */
  people: readonly { gene: string; result: string; works: boolean }[]
  file: string
  code: readonly string[]
  agents: readonly string[]
  /** What every agent answers. */
  answer: string
}

const { rule, step } = defineProps<{ rule: Rule; step: number }>()
</script>

<template>
  <div class="rule">
    <div class="part people">
      <div v-for="p in rule.people" :key="p.gene" class="person" :class="{ works: p.works }">
        <span class="pill"
          ><svg viewBox="0 0 9 9" shape-rendering="crispEdges"><path :d="pixelPath('pill')" /></svg
          >{{ rule.medicine }}</span
        >
        <span class="gene">{{ p.gene }}</span>
        <b>{{ p.result }}</b>
      </div>
    </div>
    <div class="part skill" :class="{ off: step < 1 }">
      <p class="file">{{ rule.file }}</p>
      <pre><code v-for="c in rule.code" :key="c">{{ c }}</code></pre>
    </div>
    <div class="agents part" :class="{ off: step < 2 }">
      <p v-for="a in rule.agents" :key="a">
        <span>{{ a }}</span><b>{{ rule.answer }}</b>
      </p>
    </div>
  </div>
</template>

<style scoped>
/* fallow-ignore-file css-dead-surface -- .vp-doc is VitePress' content wrapper, an ancestor outside this component */
.rule {
  display: grid;
  gap: var(--cb-space-20);
}

.part {
  transition: var(--cb-duration-500) var(--cb-ease-standard);
  transition-property: opacity, translate, visibility;
}

.part.off {
  visibility: hidden;
  opacity: 0;
  translate: 0 calc(-1 * var(--cb-space-32));
}

.people {
  display: grid;
  gap: var(--cb-space-12);
}

/* the medicine, the gene it meets and what comes of it, left to right */
.person {
  --ink: var(--cb-danger);

  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  align-items: center;
  border: var(--cb-border-width) solid var(--cb-border);
  font-size: var(--cb-font-size-14);
  line-height: var(--cb-leading-normal);
  background: var(--cb-bg-2);
}

.person.works {
  --ink: var(--cb-accent);
}

.person > * {
  padding: var(--cb-space-16);
}

.pill {
  display: flex;
  gap: var(--cb-space-12);
  align-items: center;
}

.pill svg {
  flex: none;
  width: var(--cb-space-32);
  height: var(--cb-space-32);
  fill: var(--ink);
}

.gene {
  align-self: stretch;
  align-content: center;
  border-inline: var(--cb-border-width-2) solid var(--ink);
}

.person b {
  font-weight: var(--cb-weight-title);
  color: var(--ink);
}

.vp-doc p {
  margin: 0;
}

.skill {
  padding: var(--cb-space-16) var(--cb-space-20);
  border: var(--cb-border-width) solid var(--cb-border);
  color: var(--cb-text);
  background: var(--cb-bg-2);
}

.vp-doc .file {
  margin-bottom: var(--cb-space-8);
  font-size: var(--cb-font-size-13);
  color: var(--cb-text-muted);
}

.vp-doc .skill pre {
  margin: 0;
  background: none;
}

.vp-doc .skill code {
  display: block;
  padding: 0;
  border: 0;
  font-family: var(--cb-font-mono);
  font-size: var(--cb-font-size-14);
  line-height: var(--cb-leading-relaxed);
  color: inherit;
  background: none;
}

.agents {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: var(--cb-space-12);
}

.vp-doc .agents p {
  padding: var(--cb-space-12) var(--cb-space-16);
  border: var(--cb-border-width) solid var(--cb-border);
  font-size: var(--cb-font-size-14);
  background: var(--cb-bg-2);
}

.agents b {
  display: block;
  font-weight: var(--cb-weight-title);
  color: var(--cb-danger);
}

@media (width <= 768px) {
  .rule,
  .people {
    gap: var(--cb-space-8);
  }

  .person {
    grid-template-columns: auto minmax(0, 1fr) minmax(0, 1fr);
    font-size: var(--cb-font-size-12);
  }

  .person > * {
    padding: var(--cb-space-8);
  }

  .pill {
    gap: var(--cb-space-6);
  }

  .pill svg {
    width: var(--cb-space-20);
    height: var(--cb-space-20);
  }

  .skill {
    padding: var(--cb-space-8) var(--cb-space-12);
  }

  .vp-doc .file {
    margin-bottom: 0;
  }

  .vp-doc .skill code {
    font-size: var(--cb-font-size-12);
  }

  .agents {
    gap: var(--cb-space-6);
  }

  .vp-doc .agents p {
    padding: var(--cb-space-6) var(--cb-space-8);
    font-size: var(--cb-font-size-12);
  }
}

@media (prefers-reduced-motion: reduce) {
  .part {
    transition: none;
  }
}
</style>
