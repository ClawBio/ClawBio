<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { INK_STYLES } from './inks.ts'
import { computed, onBeforeUnmount, onMounted, shallowRef } from 'vue'
import { calm, store, stored } from '../../scripts/dom.ts'
import PixelRex from '../shared/PixelRex.vue'
import { DINOS, INKS, welcome } from '../shared/dinos.ts'
import type { Guest, Ink } from '../shared/dinos.ts'
import { fill } from '../shared/text.ts'

const ROWS = [4, 6, 8, 10, 10, 12, 12, 14, 14, 14, 14, 14, 12, 12, 10, 8]

const EGG = ROWS.map((half, y) => {
  const width = String(half * 8)
  return `M${String(100 - half * 4)} ${String(18 + y * 8)}h${width}v8h-${width}z`
}).join('')

const SPOTS = 'M80 50h16v16h-16zM112 74h16v8h8v8h-24zM72 90h16v16h-16zM104 114h16v8h-16zM104 34h8v8h-8z'

const SHELL = `M44 114${'h4v4h4v4h4v4h4v-4h4v-4h4v-4h4'.repeat(4)}v16h-8v8h-8v8h-80v-8h-8v-8h-8z`

function standing(width: number, height: number): { x: number; y: number; width: number; height: number } {
  const scale = Math.min(150 / width, 96 / height)
  const [w, h] = [width * scale, height * scale]
  return { x: 100 - w / 2, y: 128 - h, width: w, height: h }
}

const { labels } = defineProps<{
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
    hello: string
    hatched: string
  }
}>()
defineSlots<{ default?: () => unknown }>()
const STORE = 'cb-rex'
const CRACK = 1300

const name = shallowRef('')
const kind = shallowRef(1)
const ink = shallowRef<Ink>('green')
const state = shallowRef<'egg' | 'cracking' | 'out'>('egg')
const dino = computed(() => DINOS[kind.value] ?? DINOS[0])
const box = computed(() => standing(dino.value.width, dino.value.height))
const guest = computed((): Guest => ({ name: name.value.trim() || labels.someone, dino: dino.value, ink: ink.value }))
const say = (text: string): string => fill(text, { name: guest.value.name, kind: guest.value.dino.name })
let timer: ReturnType<typeof setTimeout> | undefined

function join(): void {
  welcome(guest.value)
  const lines = document.querySelectorAll('.cb-call pre .line')
  for (const [i, text] of [labels.hello, labels.hatched].entries()) {
    lines[i]?.replaceChildren(say(text))
  }
}
function save(): void {
  const rex = { name: name.value, kind: dino.value.name, ink: ink.value, out: state.value === 'out' }
  store('localStorage', STORE, JSON.stringify(rex))
}
function backToEgg(): void {
  if (state.value !== 'cracking') {
    state.value = 'egg'
    save()
  }
}
function pick(change: () => void): void {
  if (state.value !== 'cracking') {
    change()
    backToEgg()
  }
}
function open(): void {
  state.value = 'out'
  save()
  join()
}
function hatch(): void {
  if (state.value !== 'cracking') {
    state.value = 'cracking'
    timer = setTimeout(open, calm() ? 0 : CRACK)
  }
}
function saved(): Record<string, unknown> {
  try {
    const kept: unknown = JSON.parse(stored('localStorage', STORE) ?? '{}')
    return typeof kept === 'object' ? { ...kept } : {}
  } catch {
    return {}
  }
}
onMounted(() => {
  const kept = saved()
  const species = DINOS.findIndex((d) => d.name === kept['kind'])
  const colour = INKS.find((i) => i === kept['ink'])
  if (species !== -1 && colour !== undefined) {
    name.value = typeof kept['name'] === 'string' ? kept['name'].slice(0, 20) : ''
    kind.value = species
    ink.value = colour
    if (kept['out'] === true) {
      state.value = 'out'
      join()
    }
  }
})
onBeforeUnmount(() => {
  clearTimeout(timer)
})

const styles = {
  hatch: css({
    display: 'grid',
    alignItems: 'center',
    columnGap: '64',
    gridTemplateColumns: '2',
    rowGap: '32',
    marginInline: '0',
    marginBlock: '32',
    _upToMd: {
      gridTemplateColumns: '1',
    },
  }),
  nest: css({
    textAlign: 'center',
  }),
  eggDrawing: css({
    maxWidth: 'nest-max',
    width: 'full',
    marginInline: 'auto',
    marginBlock: '0',
    overflow: 'visible',
  }),
  ground: css({
    fill: 'accent-line',
  }),
  hatchedRex: css({
    overflow: 'visible',
  }),
  rex: css({
    overflow: 'visible',
  }),
  shell: css({
    fill: 'text',
  }),
  egg: css({
    _motionSafe: {
      transformBox: 'fill-box',
      transformOrigin: 'bottom',
      '&.cracking': {
        animation: 'shake',
      },
    },
  }),
  spots: css({
    fill: 'currentColor',
  }),
  news: css({
    marginInline: '0',
    marginBlock: '12',
    color: 'text',
    fontSize: '18',
  }),
  label: css({
    display: 'block',
    marginBlockEnd: '6',
    color: 'text',
    fontWeight: 'title',
  }),
  input: css({
    border: 'input',
    borderRadius: 'sm',
    width: 'full',
    minHeight: 'control-height',
    paddingInline: '12',
    paddingBlock: '8',
    color: 'text',
    fontSize: '16',
    background: 'bg',
    _placeholder: {
      color: 'text-muted',
    },
  }),
  fieldset: css({
    display: 'flex',
    gap: '8',
    marginInline: '0',
    marginBlock: '20',
    flexWrap: 'wrap',
  }),
  legend: css({
    display: 'block',
    marginBlockEnd: '6',
    color: 'text',
    fontWeight: 'title',
  }),
  species: css({
    display: 'grid',
    border: 'input',
    borderRadius: 'sm',
    width: 'rex-4',
    height: 'control-height',
    padding: '4',
    color: 'text-muted',
    background: 'bg',
    placeItems: 'center',
    _pressed: {
      outline: 'focus-text',
      outlineOffset: 'focus-offset',
      color: 'accent',
      _focusVisible: {
        outlineOffset: '6',
        outlineWidth: 'focus',
        outlineColor: 'var(--focus, {colors.focus})',
        outlineStyle: 'solid',
      },
    },
  }),
  speciesRex: css({
    height: '32',
  }),
  colour: css({
    border: 'input',
    borderRadius: 'sm',
    width: 'control-height',
    height: 'control-height',
    background: 'currentColor',
    _pressed: {
      outline: 'focus-text',
      outlineOffset: 'focus-offset',
      _focusVisible: {
        outlineOffset: '6',
        outlineWidth: 'focus',
        outlineColor: 'var(--focus, {colors.focus})',
        outlineStyle: 'solid',
      },
    },
    _highContrast: {
      forcedColorAdjust: 'none',
    },
  }),
  submit: css({
    borderRadius: 'sm',
    minHeight: 'control-height',
    paddingInline: '24',
    paddingBlock: '0',
    color: 'on-action',
    fontWeight: 'title',
    background: 'action',
    _hover: {
      background: 'action-hover',
    },
  }),
}
</script>

<template>
  <div class="hatch" :class="styles.hatch">
    <div :class="styles.nest">
      <svg
        :class="styles.eggDrawing"
        viewBox="0 0 200 150"
        shape-rendering="crispEdges"
        role="img"
        :aria-label="state === 'out' ? say(labels.shell) : labels.egg"
      >
        <path :class="styles.ground" d="M30 146h140v4h-140z" />
        <g v-if="state === 'out'">
          <svg v-bind="box" aria-hidden="true" :class="[styles.hatchedRex, INK_STYLES[ink]]">
            <PixelRex :class="styles.rex" :dino="dino" />
          </svg>
          <path :class="styles.shell" :d="SHELL" />
        </g>
        <g v-else :class="[styles.egg, state]">
          <path :class="styles.shell" :d="EGG" />
          <path :class="[styles.spots, INK_STYLES[ink]]" :d="SPOTS" />
        </g>
      </svg>
      <p :class="styles.news" aria-live="polite">
        <template v-if="state === 'out'"
          >{{ say(labels.born) }} <a :href="labels.herd">{{ labels.see }}</a></template
        >
        <template v-else>{{ state === 'egg' ? labels.waiting : labels.cracking }}</template>
      </p>
      <div v-if="state === 'out'" class="next"><slot></slot></div>
    </div>
    <form @submit.prevent="hatch">
      <label :class="styles.label" for="rex-name">{{ labels.name }}</label>
      <input
        id="rex-name"
        v-model="name"
        :class="styles.input"
        type="text"
        maxlength="20"
        autocomplete="off"
        :placeholder="labels.placeholder"
        @input="backToEgg"
      />
      <fieldset :class="styles.fieldset">
        <legend :class="styles.legend">{{ labels.species }}</legend>
        <button
          v-for="(d, i) in DINOS"
          :key="d.name"
          type="button"
          class="species"
          :class="styles.species"
          :title="d.name"
          :aria-pressed="i === kind"
          @click="pick(() => (kind = i))"
        >
          <span class="visually-hidden">{{ d.name }}</span>
          <PixelRex :class="styles.speciesRex" :dino="d" />
        </button>
      </fieldset>
      <fieldset :class="styles.fieldset">
        <legend :class="styles.legend">{{ labels.colour }}</legend>
        <button
          v-for="c in INKS"
          :key="c"
          type="button"
          :class="[styles.colour, INK_STYLES[c]]"
          :title="labels.colours[c]"
          :aria-pressed="c === ink"
          @click="pick(() => (ink = c))"
        >
          <span class="visually-hidden">{{ labels.colours[c] }}</span>
        </button>
      </fieldset>
      <button type="submit" class="submit" :class="styles.submit">{{ labels.hatch }}</button>
    </form>
  </div>
</template>
