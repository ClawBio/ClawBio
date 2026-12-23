// What the skill demos' pictures (visuals/) are drawn with: SVG shapes as Vue nodes on a 600 by 340
// sheet. Each picture is a function of its progress (0 to 1), so a demo can play, pause and jump.
// A shape's class names its colour; SkillDemo.vue's styles give the classes their tokens.
import { h } from 'vue'
import type { VNode } from 'vue'

export const HEIGHT = 340
export const WIDTH = 600

/** A visual: its progress, its settings (skill-demos.json) and repeatable random numbers. */
export type Visual<Settings> = (progress: number, settings: Settings, random: () => number) => VNode[]

export const clamp = (x: number): number => Math.max(0, Math.min(1, x))
/** Fast at first, then settling: 0 to 1. */
export const ease = (x: number): number => 1 - (1 - clamp(x)) ** 3

/** Item `i` of `n`'s own progress when they come in one after another, each taking `span` of the whole. */
export const stagger = (progress: number, i: number, n: number, span = 0.6): number =>
  ease((progress - (i / n) * (1 - span)) / span)

/** Repeatable random numbers from a word (the skill's name), so a picture is the same on every frame. */
export function randomFrom(word: string): () => number {
  let s = word.split('').reduce((sum, c) => (sum * 31 + (c.codePointAt(0) ?? 0)) % 2_147_483_647, 7) || 7
  return () => {
    s = (s * 48_271) % 2_147_483_647
    return s / 2_147_483_647
  }
}

type Anchor = 'start' | 'middle' | 'end'

export const text = (x: number, y: number, words: string, tone = 'ink', anchor: Anchor = 'start', size = 13): VNode =>
  h('text', { x, y, class: tone, 'text-anchor': anchor, 'font-size': size }, words)

export const box = (x: number, y: number, w: number, height: number, tone: string, opacity = 1): VNode =>
  h('rect', { x, y, width: Math.max(0, w), height: Math.max(0, height), rx: 2, class: tone, opacity })

export const dot = (cx: number, cy: number, r: number, tone: string, opacity = 1): VNode =>
  h('circle', { cx, cy, r, class: tone, opacity })

export const line = (x1: number, y1: number, x2: number, y2: number, tone = 'line', width = 1): VNode =>
  h('line', { x1, y1, x2, y2, class: tone, 'stroke-width': width })

export const path = (d: string, tone: string, width = 2.5): VNode =>
  h('path', { d, class: tone, 'stroke-width': width, fill: 'none' })

/** Shapes that fade in together, coming from `shift` px to the side. */
export const fade = (opacity: number, shapes: VNode[], shift = 0): VNode =>
  h('g', { opacity, transform: `translate(${String((1 - opacity) * shift)},0)` }, shapes)

/** A label along the vertical axis. */
export const upright = (words: string): VNode =>
  h(
    'text',
    { transform: 'translate(18,160) rotate(-90)', class: 'ink-muted', 'text-anchor': 'middle', 'font-size': 11 },
    words,
  )

export const axes = (x0 = 40, y0 = 300, x1 = 590, y1 = 20): VNode[] => [line(x0, y0, x1, y0), line(x0, y0, x0, y1)]

/** `n` shapes or groups of shapes, one after another. */
export const times = (n: number, shapes: (i: number) => VNode | VNode[]): VNode[] =>
  Array.from({ length: n }, (_, i) => shapes(i)).flat()

/** One colour a group, in the legend's order. */
export const group = (i: number): string => `group-${String(i % 6)}`

/** What a verdict's words mean: danger, a warning, or fine. */
export function verdict(words: string): 'danger' | 'warn' | 'accent' {
  if (/AVOID|ACTIONABLE|FAIL|NO-GO|ABSTAIN|not met|never/iu.test(words)) {
    return 'danger'
  }
  return /CAUTION|UNCERTAIN|RAW|CARRIER|warn/iu.test(words) ? 'warn' : 'accent'
}
