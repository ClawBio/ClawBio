<script setup lang="ts">
// The library as a skyline: a column for each theme and a square for each of its skills, an outline
// when the skill has no demo data. Example skills take turns: the rex hops to the skill's theme, the
// others dim and the line under the picture says what the skill hands back. The picture's text is
// one sentence.
import { computed, ref, watch } from 'vue'
import PixelRex from './PixelRex.vue'
import { useTyping } from './home/use-typing.ts'
import type { Example } from './home/use-typing.ts'

export interface Tower {
  /** The theme's class in skills/themes.css. */
  id: string
  name: string
  skills: number
  demo: number
  /** The skills' folder names. */
  names: readonly string[]
}

const { towers, examples, labels } = defineProps<{
  towers: readonly Tower[]
  examples: readonly Example[]
  /** `summary`: the picture in one sentence; `demo`, `none`: the key. */
  labels: Record<'demo' | 'none' | 'summary', string>
}>()

const { example, answered } = useTyping(() => examples)

/** The tallest in the middle, falling away to both sides. */
const skyline = computed(() => {
  const [left, right]: [Tower[], Tower[]] = [[], []]
  for (const [i, t] of towers.toSorted((a, b) => b.skills - a.skills).entries()) {
    if (i % 2 === 0) {
      right.push(t)
    } else {
      left.unshift(t)
    }
  }
  return [...left, ...right]
})
const tallest = computed(() => towers.toSorted((a, b) => b.skills - a.skills)[0]?.id)
/** The theme of the skill that answered, while its answer shows. */
const lit = computed(() => (answered.value ? towers.find((t) => t.names.includes(example.value.skill))?.id : undefined))
/** The rex stays where the last answer was until the next one. */
const seat = ref<string>()
watch(lit, (id) => {
  seat.value = id ?? seat.value
})
</script>

<template>
  <figure>
    <div class="skyline" role="img" :aria-label="labels.summary">
      <div v-for="t in skyline" :key="t.id" class="tower" :class="[t.id, { dim: lit && lit !== t.id }]">
        <div class="squares">
          <i v-for="n in t.skills" :key="n" :class="{ none: n > t.demo }"></i>
          <div v-if="t.id === (seat ?? tallest)" class="rex-seat"><PixelRex /></div>
        </div>
        <b>{{ t.skills }}</b>
        <span>{{ t.name }}</span>
      </div>
    </div>
    <figcaption>
      <span><i></i>{{ labels.demo }}</span>
      <span><i class="none"></i>{{ labels.none }}</span>
      <span class="turn" :class="lit">
        <template v-if="answered"
          ><b>{{ example.skill }}</b> {{ example.result }}</template
        >
      </span>
    </figcaption>
  </figure>
</template>

<style scoped src="./home/skyline.css"></style>

<style scoped src="./skills/themes.css"></style>
