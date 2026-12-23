<script setup lang="ts">
// Hatch a rex: a name, a species and a colour, and the egg cracks open. The page puts the hatched
// rex in its herd (`hatched`), and the browser remembers it. The default slot is what comes next,
// shown once it has hatched. All words come from the page's Markdown.
import { computed, onBeforeUnmount, onMounted, ref } from 'vue'
import PixelRex from './PixelRex.vue'
import { DINOS } from './community/dinos.ts'
import { EGG, SHELL, SPOTS, standing } from './community/egg.ts'
import { INKS } from './community/guest.ts'
import type { Guest, Ink } from './community/guest.ts'

const { labels } = defineProps<{
  /** `born` and `shell` take {name} and {kind}; `someone` stands in for a name left empty. */
  labels: {
    name: string
    placeholder: string
    species: string
    colour: string
    colours: Readonly<Record<Ink, string>>
    hatch: string
    waiting: string
    cracking: string
    born: string
    see: string
    herd: string
    someone: string
    egg: string
    shell: string
  }
}>()
const emit = defineEmits<{ hatched: [guest: Guest | undefined] }>()
defineSlots<{ default?: () => unknown }>()
const STORE = 'cb-rex'
/** How long the egg shakes before it opens (ms). */
const CRACK = 1300

const name = ref('')
const kind = ref(1)
const ink = ref<Ink>('green')
const state = ref<'egg' | 'cracking' | 'out'>('egg')
const dino = computed(() => DINOS[kind.value] ?? DINOS[0])
const box = computed(() => standing(dino.value.width, dino.value.height))
const guest = computed((): Guest => ({ name: name.value.trim() || labels.someone, dino: dino.value, ink: ink.value }))
const say = (text: string): string => text.replace('{name}', guest.value.name).replace('{kind}', guest.value.dino.name)
let timer: ReturnType<typeof setTimeout> | undefined

function save(): void {
  try {
    localStorage.setItem(
      STORE,
      JSON.stringify({ name: name.value, kind: dino.value.name, ink: ink.value, out: state.value === 'out' }),
    )
  } catch {
    // Storage is off: the rex lasts as long as the page.
  }
}
/** Another species or colour is another egg. */
function pick(change: () => void): void {
  if (state.value !== 'cracking') {
    change()
    state.value = 'egg'
    save()
  }
}
function open(): void {
  state.value = 'out'
  save()
  emit('hatched', guest.value)
}
function hatch(): void {
  if (state.value !== 'cracking') {
    state.value = 'cracking'
    timer = setTimeout(open, matchMedia('(prefers-reduced-motion: reduce)').matches ? 0 : CRACK)
  }
}
onMounted(() => {
  try {
    const kept = JSON.parse(localStorage.getItem(STORE) ?? '{}') as Record<string, unknown>
    const species = DINOS.findIndex((d) => d.name === kept['kind'])
    const colour = INKS.find((i) => i === kept['ink'])
    if (species !== -1 && colour !== undefined) {
      name.value = typeof kept['name'] === 'string' ? kept['name'].slice(0, 20) : ''
      kind.value = species
      ink.value = colour
      if (kept['out'] === true) {
        state.value = 'out'
        emit('hatched', guest.value)
      }
    }
  } catch {
    // Nothing readable is kept: a new egg.
  }
})
onBeforeUnmount(() => {
  clearTimeout(timer)
})
</script>

<template>
  <div class="hatch">
    <div class="nest">
      <svg
        viewBox="0 0 200 150"
        shape-rendering="crispEdges"
        role="img"
        :aria-label="state === 'out' ? say(labels.shell) : labels.egg"
      >
        <path class="ground" d="M30 146h140v4h-140z" />
        <g v-if="state === 'out'">
          <svg v-bind="box" aria-hidden="true" :class="`ink-${ink}`"><PixelRex :dino="dino" /></svg>
          <path class="shell" :d="SHELL" />
        </g>
        <g v-else class="egg" :class="state">
          <path class="shell" :d="EGG" />
          <path class="spots" :class="`ink-${ink}`" :d="SPOTS" />
        </g>
      </svg>
      <p aria-live="polite">
        <template v-if="state === 'out'"
          >{{ say(labels.born) }} <a :href="labels.herd">{{ labels.see }}</a></template
        >
        <template v-else>{{ state === 'egg' ? labels.waiting : labels.cracking }}</template>
      </p>
      <div v-if="state === 'out'" class="next"><slot></slot></div>
    </div>
    <form @submit.prevent="hatch">
      <label for="rex-name">{{ labels.name }}</label>
      <input
        id="rex-name"
        v-model="name"
        type="text"
        maxlength="20"
        autocomplete="off"
        :placeholder="labels.placeholder"
        @input="save"
      />
      <fieldset>
        <legend>{{ labels.species }}</legend>
        <button
          v-for="(d, i) in DINOS"
          :key="d.name"
          type="button"
          class="species"
          :aria-label="d.name"
          :title="d.name"
          :aria-pressed="i === kind"
          @click="pick(() => (kind = i))"
        >
          <PixelRex :dino="d" />
        </button>
      </fieldset>
      <fieldset>
        <legend>{{ labels.colour }}</legend>
        <button
          v-for="c in INKS"
          :key="c"
          type="button"
          class="colour"
          :class="`ink-${c}`"
          :aria-label="labels.colours[c]"
          :title="labels.colours[c]"
          :aria-pressed="c === ink"
          @click="pick(() => (ink = c))"
        ></button>
      </fieldset>
      <button type="submit" class="submit">{{ labels.hatch }}</button>
    </form>
  </div>
</template>

<style scoped src="./community/hatch.css"></style>

<style scoped src="./community/inks.css"></style>
