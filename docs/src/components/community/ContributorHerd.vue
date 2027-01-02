<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { INK_STYLES } from './inks.ts'
import { computed, onBeforeUnmount, onMounted, shallowRef, useTemplateRef, watch } from 'vue'
import PixelRex from '../shared/PixelRex.vue'
import { calm } from '../../scripts/dom.ts'
import { NEW_TAB } from '../shared/links.ts'
import { formatCount } from '../shared/numbers.ts'
import { fill } from '../shared/text.ts'
import { startHerd } from './herd/herd.ts'
import { PauseButton } from '../shared/motion.ts'
import type { Herd } from './herd/herd.ts'
import type { Rex } from './herd/pen.ts'
import type { Person } from '../shared/cards.ts'
import { visitor as hatched } from '../shared/dinos.ts'

const { people, labels } = defineProps<{
  people: Person[]
  labels: {
    hint: string
    guest?: string
    pause?: string
    play?: string
  }
}>()

const WORDS = {
  profile: 'GitHub profile',
  meet: 'Meet a rex',
  feed: 'Drop a DNA snack',
  burst: 'Every rex ate a piece of a chromosome and grew. It wears off.',
}
const slots = defineSlots<{ default?: () => unknown }>()

const SIZES = [2, 6, 21, 51, 501]
const sizeOf = (commits: number): string => `size-${String(SIZES.filter((s) => commits >= s).length)}`
const say = (p: Person): string => `${p.login}, commits: ${formatCount(p.commits)}`

const pen = useTemplateRef<HTMLElement>('pen')
const snack = useTemplateRef<SVGSVGElement>('snack')
const gene = useTemplateRef<SVGSVGElement>('gene')
const canvas = useTemplateRef<HTMLCanvasElement>('canvas')
const rexes = useTemplateRef<HTMLElement[]>('rexes')
const visitor = useTemplateRef<HTMLElement>('visitor')
const words = useTemplateRef<HTMLElement>('words')
const profile = useTemplateRef<HTMLElement>('profile')
const isHydrated = shallowRef(false)
const guest = computed(() => (isHydrated.value && labels.guest !== undefined ? hatched.value : undefined))
const chosen = shallowRef(-1)
const ate = shallowRef(false)
const feast = shallowRef(false)
const met = computed(() => people[chosen.value])
const greeting = computed(() =>
  guest.value && chosen.value === people.length
    ? fill(labels.guest ?? '', { name: guest.value.name, kind: guest.value.dino.name })
    : undefined,
)
let herd: Herd | undefined

const isReaderOnProfileLink = (): boolean => profile.value !== null && profile.value === document.activeElement

function meet(index: number, eating = false): void {
  chosen.value = index
  feast.value = false
  ate.value = eating
  const body = (rexes.value?.[index] ?? visitor.value)?.firstElementChild
  if (!calm()) {
    body?.animate([{ translate: '0 0' }, { translate: '0 -34%' }, { translate: '0 0' }], { duration: 420 })
  }
}
const walker = (element: HTMLElement): Rex => ({ element, body: element.firstElementChild ?? element })
const join = (): void => {
  if (visitor.value) {
    herd?.join(walker(visitor.value))
  }
}
watch(guest, join, { flush: 'post' })
onMounted(() => {
  if (pen.value && snack.value && gene.value && canvas.value && rexes.value) {
    herd = startHerd({
      ground: pen.value,
      snack: snack.value,
      gene: gene.value,
      canvas: canvas.value,
      rexes: rexes.value.map(walker),
      words: words.value,
      onChoose: meet,
      onEat: (i) => {
        if (!isReaderOnProfileLink()) {
          meet(i, true)
        }
      },
      onBurst: () => {
        if (!isReaderOnProfileLink()) {
          chosen.value = -1
          feast.value = true
        }
      },
    })
    isHydrated.value = true
  }
})
onBeforeUnmount(() => {
  herd?.stop()
})

const nameTag = css.raw({
  _after: {
    insetInlineStart: '50%',
    insetBlockEnd: 'full-12',
    position: 'absolute',
    transform: 'centre',
    borderRadius: 'sm',
    paddingInline: '8',
    paddingBlock: '2',
    color: 'bg',
    fontSize: '12',
    background: 'text',
    content: 'data-name',
    whiteSpace: 'nowrap',
  },
})
const styles = {
  herd: css({
    border: 'line',
    borderRadius: 'sm',
    background: 'bg-2',
    '&.tall': {
      position: 'relative',
      borderInlineWidth: '0',
      borderBlockEndWidth: '1',
      borderBlockStartWidth: '0',
      isolation: 'isolate',
    },
  }),
  words: css({
    zIndex: '100',
    insetInlineStart: 'band-edge',
    insetBlockStart: '48',
    position: 'absolute',
    maxWidth: 'measure-lead-fluid',
    pointerEvents: 'none',
  }),
  pen: css({
    position: 'relative',
    height: 'pen-height',
    overflow: 'hidden',
    isolation: 'isolate',
    '&.tall': {
      height: 'pen-tall',
    },
  }),
  ground: css({
    cursor: 'pointer',
    inset: '0',
    position: 'absolute',
    mask: 'fade-top-20',
    pattern: 'dots',
    '&.tall': {
      mask: 'fade-top-34',
    },
  }),
  walker: css({
    cursor: 'pointer',
    insetInlineEnd: 'auto',
    insetInlineStart: '0',
    insetBlockEnd: 'auto',
    insetBlockStart: '0',
    position: 'absolute',
    width: 'rex-1',
    color: 'art',
    '&:not([style])': {
      visibility: 'hidden',
    },
    '&.size-0': {
      width: 'rex-0',
    },
    '&.size-2': {
      width: 'rex-2',
    },
    '&.size-3': {
      width: 'rex-3',
    },
    '&.size-4': {
      width: 'rex-4',
    },
    '&.size-5': {
      width: 'rex-5',
    },
    '&.shade-1': {
      color: 'accent-hover',
    },
    '&.shade-2': {
      color: 'rex-deep',
    },
    '&.shade-3': {
      color: 'rex-pale',
    },
    _hover: nameTag,
    '&.met': nameTag,
  }),
  body: css({
    display: 'block',
    transformOrigin: 'bottom',
    '&.flip': {
      transform: 'mirror',
    },
    '&.evolved': {
      scale: '2',
    },
  }),
  guest: css({
    cursor: 'pointer',
    insetInlineEnd: 'auto',
    insetInlineStart: '0',
    insetBlockEnd: 'auto',
    insetBlockStart: '0',
    position: 'absolute',
    width: 'rex-5',
    '&:not([style])': {
      visibility: 'hidden',
    },
    _hover: nameTag,
    '&.met': nameTag,
  }),
  snack: css({
    insetInlineStart: '0',
    insetBlockStart: '0',
    position: 'absolute',
    width: '19-2',
    fill: 'text',
    pointerEvents: 'none',
  }),
  one: css({
    fill: 'crown',
  }),
  two: css({
    fill: 'art',
  }),
  chromosome: css({
    display: 'block',
    position: 'relative',
    imageRendering: 'pixelated',
    pointerEvents: 'none',
  }),
  bar: css({
    display: 'flex',
    gap: '16',
    alignItems: 'center',
    justifyContent: 'space-between',
    borderBlockStart: 'line',
    minHeight: '64',
    paddingInline: '16',
    paddingBlock: '12',
    '&.tall': {
      paddingInline: 'band-edge',
      background: 'bg',
    },
    _upToPhone: {
      alignItems: 'flex-start',
      flexDirection: 'column',
    },
  }),
  greeting: css({
    margin: '0',
    color: 'text-muted',
    fontSize: '14',
  }),
  role: css({
    marginInlineEnd: '8',
    color: 'warn',
    fontWeight: 'regular',
  }),
  buttons: css({
    display: 'flex',
    flex: 'none',
    gap: '8',
    flexWrap: 'wrap',
  }),
  next: css({
    flex: 'none',
    border: 'line',
    borderRadius: 'sm',
    minHeight: '36',
    paddingInline: '12',
    paddingBlock: '0',
    color: 'text',
    fontSize: '13',
    _hover: {
      borderColor: 'border-strong',
    },
  }),
}
</script>

<template>
  <div class="herd" :class="[styles.herd, { tall: slots.default }]">
    <div v-if="slots.default" ref="words" class="words" :class="styles.words"><slot></slot></div>
    <div ref="pen" :class="[styles.pen, { tall: slots.default }]" aria-hidden="true">
      <div :class="[styles.ground, { tall: slots.default }]"></div>
      <span
        v-for="(p, i) in people"
        :key="p.login"
        ref="rexes"
        class="walker"
        :class="[styles.walker, sizeOf(p.commits), `shade-${i % 4}`, { met: i === chosen }]"
        :data-name="p.login"
        :data-index="i"
      >
        <span :class="styles.body"><PixelRex :crown="p.role !== undefined" /></span>
      </span>
      <span
        v-if="guest"
        ref="visitor"
        class="walker"
        :class="[styles.guest, INK_STYLES[guest.ink], { met: chosen === people.length }]"
        :data-name="guest.name"
        :data-index="people.length"
      >
        <span :class="styles.body"><PixelRex :dino="guest.dino" /></span>
      </span>
      <div hidden>
        <svg ref="snack" :class="styles.snack" viewBox="0 0 18 24" shape-rendering="crispEdges">
          <path :class="styles.one" d="M0 0h4v4h-4zM4 4h4v4h-4zM10 10h4v4h-4zM14 14h4v4h-4zM14 18h4v6h-4z" />
          <path
            d="M14 0h4v4h-4zM10 4h4v4h-4zM7 7h4v4h-4zM4 10h4v4h-4zM0 14h4v4h-4zM0 18h4v6h-4zM4 1h10v2h-10zM4 15h10v2h-10zM4 20h10v2h-10z"
          />
        </svg>
        <svg ref="gene" :class="styles.snack" viewBox="0 0 18 24" shape-rendering="crispEdges">
          <path
            d="M2 2h2v2h-2zM14 2h2v2h-2zM4 4h2v2h-2zM12 4h2v2h-2zM6 6h2v2h-2zM10 6h2v2h-2zM8 8h2v2h-2zM8 10h2v2h-2zM6 12h2v2h-2zM10 12h2v2h-2zM4 16h2v2h-2zM12 16h2v2h-2zM2 20h2v2h-2zM14 20h2v2h-2z"
          />
          <path
            :class="styles.one"
            d="M0 2h2v2h-2zM16 2h2v2h-2zM2 4h2v2h-2zM14 4h2v2h-2zM4 6h2v2h-2zM12 6h2v2h-2zM10 8h2v2h-2zM6 10h2v2h-2zM8 12h2v2h-2zM4 14h2v2h-2zM12 14h2v2h-2zM6 16h2v2h-2zM10 16h2v2h-2zM2 18h2v2h-2zM14 18h2v2h-2zM4 20h2v2h-2zM12 20h2v2h-2zM0 22h4v2h-4zM14 22h4v2h-4z"
          />
          <path
            :class="styles.two"
            d="M0 0h4v2h-4zM14 0h4v2h-4zM4 2h2v2h-2zM12 2h2v2h-2zM6 4h2v2h-2zM10 4h2v2h-2zM8 6h2v2h-2zM6 8h2v2h-2zM10 10h2v2h-2zM4 12h2v2h-2zM12 12h2v2h-2zM6 14h2v2h-2zM10 14h2v2h-2zM2 16h2v2h-2zM14 16h2v2h-2zM4 18h2v2h-2zM12 18h2v2h-2zM0 20h2v2h-2zM16 20h2v2h-2z"
          />
        </svg>
      </div>
      <canvas ref="canvas" :class="styles.chromosome"></canvas>
    </div>
    <div :class="[styles.bar, { tall: slots.default }]">
      <p :class="styles.greeting" aria-live="polite">
        <template v-if="met">
          {{ ate ? `Eaten by ${say(met)}` : say(met) }}
          <b v-if="met.role" :class="styles.role">{{ met.role }}</b>
          <a ref="profile" :href="met.url" class="no-icon" target="_blank" rel="noopener"
            >{{ WORDS.profile }}<span class="visually-hidden">{{ NEW_TAB }}</span></a
          >
        </template>
        <template v-else-if="greeting">
          {{ ate ? `Eaten by ${greeting}` : greeting }}
        </template>
        <template v-else-if="feast">{{ WORDS.burst }}</template>
        <template v-else>{{ labels.hint }}</template>
      </p>
      <div :class="styles.buttons">
        <button :class="styles.next" type="button" @click="meet((chosen + 1) % (people.length + (guest ? 1 : 0)))">
          {{ WORDS.meet }}
        </button>
        <button :class="styles.next" type="button" @click="herd?.drop()">{{ WORDS.feed }}</button>
        <PauseButton v-if="labels.pause" :class="styles.next" :pause="labels.pause" :play="labels.play" />
      </div>
    </div>
  </div>
</template>
