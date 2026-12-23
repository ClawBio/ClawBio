<script setup lang="ts">
// One pixel rex per contributor, wandering a pen: the more commits, the bigger the rex. Pointing at
// one shows who it is, choosing it (or the first button) shows their commits and profile, and a
// click on the ground lays a DNA snack there for the nearest one to eat. The second button drops one
// from the sky; pressed fast, it builds a chromosome that bursts and makes the whole herd big for
// a few seconds. Words put inside it lie over a taller pen, and a visitor's own rex (HatchRex.vue)
// can join as the `guest`. All words come from the page's Markdown.
import { computed, nextTick, onBeforeUnmount, onMounted, ref, useTemplateRef, watch } from 'vue'
import PixelRex from './PixelRex.vue'
import { startHerd } from './home/herd.ts'
import { icon, pauseButton, paused } from './home/motion.ts'
import type { Herd } from './home/herd.ts'
import type { Person } from './home/people.ts'
import type { Guest } from './community/guest.ts'

const {
  people,
  labels,
  guest = null,
} = defineProps<{
  people: Person[]
  /** `rex`: "{name}, {count} commits"; `profile`: "View on GitHub"; `eaten`: "Eaten by"; `meet`, `feed`: the buttons; `burst`: said when the herd grows; `guest`: "{name} the {kind}, hatched by you". */
  labels: {
    hint: string
    rex: string
    profile: string
    eaten: string
    feed: string
    meet: string
    burst?: string
    guest?: string
    /** The pause button's two names, on a page whose first screen has no such button. */
    pause?: string
    play?: string
  }
  /** The rex the visitor hatched, last in the herd. */
  guest?: Guest | null | undefined
}>()

const slots = defineSlots<{ default?: () => unknown }>()

/** The smallest rex starts at one commit; each size after it at this many. */
const SIZES = [2, 6, 21, 51, 501]
const sizeOf = (commits: number): string => `size-${String(SIZES.filter((s) => commits >= s).length)}`
const say = (p: Person): string =>
  labels.rex.replace('{name}', p.login).replace('{count}', p.commits.toLocaleString('en-GB'))

const pen = useTemplateRef<HTMLElement>('pen')
const snack = useTemplateRef<SVGSVGElement>('snack')
const gene = useTemplateRef<SVGSVGElement>('gene')
const canvas = useTemplateRef<HTMLCanvasElement>('canvas')
const rexes = useTemplateRef<HTMLElement[]>('rexes')
const visitor = useTemplateRef<HTMLElement>('visitor')
const words = useTemplateRef<HTMLElement>('words')
const chosen = ref(-1)
const ate = ref(false)
const feast = ref(false)
/** The rexes that ate a piece of the chromosome and are big for a while. */
const evolved = ref(new Set<number>())
const met = computed(() => people[chosen.value])
const greeting = computed(() =>
  guest && chosen.value === people.length
    ? (labels.guest ?? '').replace('{name}', guest.name).replace('{kind}', guest.dino.name)
    : undefined,
)
let herd: Herd | undefined

function meet(index: number, eating = false): void {
  chosen.value = index
  feast.value = false
  ate.value = eating
  const body = (rexes.value?.[index] ?? visitor.value)?.firstElementChild
  if (!matchMedia('(prefers-reduced-motion: reduce)').matches) {
    body?.animate([{ translate: '0 0' }, { translate: '0 -34%' }, { translate: '0 0' }], { duration: 420 })
  }
}
const join = (): void => {
  if (visitor.value) {
    herd?.join({ element: visitor.value, body: visitor.value.firstElementChild as HTMLElement })
  }
}
watch(
  () => guest,
  async () => {
    await nextTick()
    join()
  },
)
onMounted(() => {
  if (pen.value && snack.value && gene.value && canvas.value && rexes.value) {
    herd = startHerd({
      pen: pen.value,
      snack: snack.value,
      gene: gene.value,
      canvas: canvas.value,
      rexes: rexes.value.map((element) => ({ element, body: element.firstElementChild as HTMLElement })),
      words: words.value,
      onChoose: meet,
      onEat: (i) => {
        meet(i, true)
      },
      onBurst: () => {
        chosen.value = -1
        feast.value = labels.burst !== undefined
      },
      onEvolve: (i, on) => {
        evolved.value[on ? 'add' : 'delete'](i)
      },
    })
    join()
  }
})
onBeforeUnmount(() => {
  herd?.stop()
  paused.value = false
})
</script>

<template>
  <div class="herd" :class="{ tall: slots.default }">
    <div v-if="slots.default" ref="words" class="words"><slot></slot></div>
    <!-- For the pointer only: the buttons under it do the same for the keyboard and a screen reader. -->
    <div ref="pen" class="pen" aria-hidden="true">
      <div class="ground"></div>
      <span
        v-for="(p, i) in people"
        :key="p.login"
        ref="rexes"
        class="walker"
        :class="[sizeOf(p.commits), `shade-${i % 4}`, { met: i === chosen, evolved: evolved.has(i) }]"
        :data-name="p.login"
        :data-index="i"
      >
        <span class="body"><PixelRex :crown="p.role !== undefined" /></span>
      </span>
      <span
        v-if="guest"
        ref="visitor"
        class="size-5 walker"
        :class="[`ink-${guest.ink}`, { met: chosen === people.length, evolved: evolved.has(people.length) }]"
        :data-name="guest.name"
        :data-index="people.length"
      >
        <span class="body"><PixelRex :dino="guest.dino" /></span>
      </span>
      <svg ref="snack" class="snack" viewBox="0 0 18 24" shape-rendering="crispEdges" aria-hidden="true" hidden>
        <path class="one" d="M0 0h4v4h-4zM4 4h4v4h-4zM10 10h4v4h-4zM14 14h4v4h-4zM14 18h4v6h-4z" />
        <path
          d="M14 0h4v4h-4zM10 4h4v4h-4zM7 7h4v4h-4zM4 10h4v4h-4zM0 14h4v4h-4zM0 18h4v6h-4zM4 1h10v2h-10zM4 15h10v2h-10zM4 20h10v2h-10z"
        />
      </svg>
      <svg ref="gene" class="snack" viewBox="0 0 18 24" shape-rendering="crispEdges" aria-hidden="true" hidden>
        <path
          d="M2 2h2v2h-2zM14 2h2v2h-2zM4 4h2v2h-2zM12 4h2v2h-2zM6 6h2v2h-2zM10 6h2v2h-2zM8 8h2v2h-2zM8 10h2v2h-2zM6 12h2v2h-2zM10 12h2v2h-2zM4 16h2v2h-2zM12 16h2v2h-2zM2 20h2v2h-2zM14 20h2v2h-2z"
        />
        <path
          class="one"
          d="M0 2h2v2h-2zM16 2h2v2h-2zM2 4h2v2h-2zM14 4h2v2h-2zM4 6h2v2h-2zM12 6h2v2h-2zM10 8h2v2h-2zM6 10h2v2h-2zM8 12h2v2h-2zM4 14h2v2h-2zM12 14h2v2h-2zM6 16h2v2h-2zM10 16h2v2h-2zM2 18h2v2h-2zM14 18h2v2h-2zM4 20h2v2h-2zM12 20h2v2h-2zM0 22h4v2h-4zM14 22h4v2h-4z"
        />
        <path
          class="two"
          d="M0 0h4v2h-4zM14 0h4v2h-4zM4 2h2v2h-2zM12 2h2v2h-2zM6 4h2v2h-2zM10 4h2v2h-2zM8 6h2v2h-2zM6 8h2v2h-2zM10 10h2v2h-2zM4 12h2v2h-2zM12 12h2v2h-2zM6 14h2v2h-2zM10 14h2v2h-2zM2 16h2v2h-2zM14 16h2v2h-2zM4 18h2v2h-2zM12 18h2v2h-2zM0 20h2v2h-2zM16 20h2v2h-2z"
        />
      </svg>
      <canvas ref="canvas" class="chromosome"></canvas>
    </div>
    <div class="bar">
      <p aria-live="polite">
        <template v-if="met">
          {{ ate ? `${labels.eaten} ${say(met)}` : say(met) }}
          <b v-if="met.role">{{ met.role }}</b>
          <a :href="met.url" class="no-icon" target="_blank" rel="noopener">{{ labels.profile }}</a>
        </template>
        <template v-else-if="greeting">
          {{ ate ? `${labels.eaten} ${greeting}` : greeting }}
        </template>
        <template v-else-if="feast">{{ labels.burst }}</template>
        <template v-else>{{ labels.hint }}</template>
      </p>
      <div class="buttons">
        <button type="button" @click="meet((chosen + 1) % (people.length + (guest ? 1 : 0)))">{{ labels.meet }}</button>
        <button type="button" @click="herd?.drop()">{{ labels.feed }}</button>
        <button v-if="labels.pause" type="button" v-bind="pauseButton(labels)">
          <svg viewBox="0 0 12 12" width="12" height="12" fill="currentColor" aria-hidden="true">
            <path :d="icon" />
          </svg>
        </button>
      </div>
    </div>
  </div>
</template>

<style scoped src="./home/herd.css"></style>

<style scoped src="./community/inks.css"></style>
