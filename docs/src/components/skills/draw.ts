import { zeroToOne } from '../shared/numbers.ts'
import { h } from 'vue'
import type { VNode } from 'vue'

export const HEIGHT = 340
export const WIDTH = 600

export type Visual<Settings> = (progress: number, settings: Settings, random: () => number) => VNode[]

export const ease = (x: number): number => 1 - (1 - zeroToOne(x)) ** 3

export const stagger = (progress: number, i: number, n: number, span = 0.6): number =>
  ease((progress - (i / n) * (1 - span)) / span)

export function randomFrom(word: string): () => number {
  let s = word.split('').reduce((sum, c) => (sum * 31 + (c.codePointAt(0) ?? 0)) % 2_147_483_647, 7) || 7
  return () => {
    s = (s * 48_271) % 2_147_483_647
    return s / 2_147_483_647
  }
}

export type Anchor = 'start' | 'middle' | 'end'

export const text = (x: number, y: number, words: string, tone = 'ink', anchor: Anchor = 'start', size = 13): VNode =>
  h('text', { x, y, class: tone, 'text-anchor': anchor, 'font-size': size }, words)

export const under = (words: string, x = 300): VNode => text(x, 330, words, 'ink-muted', 'middle', 11)

export const box = (x: number, y: number, w: number, height: number, tone: string, opacity = 1): VNode =>
  h('rect', { x, y, width: Math.max(0, w), height: Math.max(0, height), rx: 2, class: tone, opacity })

export const dot = (cx: number, cy: number, r: number, tone: string, opacity = 1): VNode =>
  h('circle', { cx, cy, r, class: tone, opacity })

export const line = (x1: number, y1: number, x2: number, y2: number, tone = 'line', width = 1): VNode =>
  h('line', { x1, y1, x2, y2, class: tone, 'stroke-width': width })

export const path = (d: string, tone: string, width = 2.5): VNode =>
  h('path', { d, class: tone, 'stroke-width': width, fill: 'none' })

export const appear = (shown: number, shapes: VNode[], shift = 0): VNode =>
  h('g', { opacity: shown > 0 ? 1 : 0, transform: `translate(${String((1 - shown) * shift)},0)` }, shapes)

export const upright = (words: string): VNode =>
  h(
    'text',
    { transform: 'translate(18,160) rotate(-90)', class: 'ink-muted', 'text-anchor': 'middle', 'font-size': 11 },
    words,
  )

export const axes = (x0 = 40, y0 = 300, x1 = 590, y1 = 20): VNode[] => [line(x0, y0, x1, y0), line(x0, y0, x0, y1)]

export const times = (n: number, shapes: (i: number) => VNode | VNode[]): VNode[] =>
  Array.from({ length: n }, (_, i) => shapes(i)).flat()

export const group = (i: number): string => `group-${String(i % 6)}`

export function verdict(words: string): 'danger' | 'warn' | 'accent' {
  if (/AVOID|ACTIONABLE|FAIL|NO-GO|ABSTAIN|not met|never/iu.test(words)) {
    return 'danger'
  }
  return /CAUTION|UNCERTAIN|RAW|CARRIER|warn/iu.test(words) ? 'warn' : 'accent'
}
