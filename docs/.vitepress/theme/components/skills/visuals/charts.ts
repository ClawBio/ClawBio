// The demos' charts: bars, scores, scatter plots and tracks.
import type { VNode } from 'vue'
import { axes, box, clamp, dot, ease, fade, group, line, path, stagger, text, times, upright } from '../draw.ts'
import type { Visual } from '../draw.ts'

/** A label under the horizontal axis. */
const under = (words: string, x = 300): VNode => text(x, 330, words, 'ink-muted', 'middle', 11)

const bars: Visual<{ items: [string, number][]; unit?: string; hl?: number }> = (p, { items, unit = '', hl }) => {
  const most = Math.max(...items.map(([, v]) => Math.abs(v)))
  const height = Math.min(34, 310 / items.length - 10)
  return items.flatMap(([words, value], i) => {
    const k = stagger(p, i, items.length)
    const y = 16 + i * (height + 12)
    const width = (Math.abs(value) / most) * 290 * k
    return [
      text(10, y + height / 2 + 5, words),
      box(220, y, 290, height, 'surface'),
      box(220, y, width, height, i === hl ? 'accent' : 'accent-dim'),
      text(
        226 + width,
        y + height / 2 + 5,
        `${String(Math.round(value * k * 10) / 10)} ${unit}`,
        'ink-muted',
        'start',
        12,
      ),
    ]
  })
}

const CENTRES: readonly (readonly [number, number])[] = [
  [130, 90],
  [400, 70],
  [480, 230],
  [230, 240],
  [320, 160],
]

const pca: Visual<{ groups: string[]; hl: string; far?: boolean }> = (p, { groups, hl, far }, random) => {
  const [x, y] = far === true ? [560, 300] : [300, 170]
  return [
    ...axes(40, 310),
    text(300, 332, 'PC1', 'ink-muted', 'middle', 11),
    ...groups.flatMap((words, i) => {
      const [cx, cy] = CENTRES[i % CENTRES.length] ?? [300, 170]
      return [
        ...times(40, (j) =>
          dot(cx + (random() - 0.5) * 90, cy + (random() - 0.5) * 70, 3.2, group(i), 0.8 * stagger(p, j, 40, 0.5)),
        ),
        text(cx, cy - 48, words, 'ink-muted', 'middle', 12),
      ]
    }),
    fade(ease((p - 0.75) / 0.25), [
      dot(x, y, 7, 'accent'),
      dot(x, y, 13, 'ring-accent'),
      text(x - 18, y - 18, hl, 'ink-accent', 'end'),
    ]),
  ]
}

const umap: Visual<{ clusters: string[]; mix?: boolean }> = (p, { clusters, mix = false }, random) => {
  const labels = fade(
    ease((p - 0.6) / 0.4),
    clusters.map((words, i) => {
      const angle = (i / clusters.length) * 2 * Math.PI
      return text(300 + Math.cos(angle) * 170, 222 + Math.sin(angle) * 105, words, 'ink', 'middle', 12)
    }),
  )
  const legend = clusters.flatMap((words, i) => [
    dot(470, 30 + i * 22, 5, group(i)),
    text(482, 35 + i * 22, words, 'ink-muted', 'start', 12),
  ])
  return [
    ...clusters.flatMap((_, i) => {
      const angle = (i / clusters.length) * 2 * Math.PI
      const cx = 300 + Math.cos(angle) * 170
      const cy = 170 + Math.sin(angle) * 105
      return times(55, (j) => {
        const k = stagger(p, j, 55, 0.5)
        const x = mix ? 300 + (random() - 0.5) * 420 : cx + (random() - 0.5) * 90
        const y = mix ? 170 + (random() - 0.5) * 260 : cy + (random() - 0.5) * 70
        return dot(cx + (x - cx) * k, cy + (y - cy) * k, 2.8, group(i), 0.85 * k)
      })
    }),
    ...(mix ? legend : [labels]),
  ]
}

const oddsAt = (v: number): number => 80 + ((v - 0.6) / 1.8) * 480

const forest: Visual<{ items: [string, number, number, number][] }> = (p, { items }) => [
  line(oddsAt(1), 10, oddsAt(1), 300),
  text(oddsAt(1), 322, '1.0 (no effect)', 'ink-muted', 'middle', 11),
  ...items.map(([words, value, low, high], i) => {
    const k = stagger(p, i, items.length)
    const y = 40 + i * 64
    return fade(k, [
      text(10, y - 14, words),
      line(oddsAt(low), y, oddsAt(low) + (oddsAt(high) - oddsAt(low)) * k, y, 'line-accent', 2),
      box(oddsAt(value) - 6, y - 6, 12, 12, 'accent'),
      text(oddsAt(high) + 10, y + 4, value.toFixed(2), 'ink-muted', 'start', 12),
    ])
  }),
]

const funnel: Visual<{ steps: [string, number][] }> = (p, { steps }) =>
  steps.map(([words, count], i) => {
    const k = stagger(p, i, steps.length)
    const y = 20 + i * 72
    const width = Math.max(14, Math.sqrt(count / (steps[0]?.[1] ?? 1)) * 560) * k
    return fade(k, [
      box(300 - width / 2, y, width, 46, i === steps.length - 1 ? 'accent' : 'accent-dim'),
      text(300, y + 28, Math.round(count * k).toLocaleString('en-GB'), 'ink', 'middle', 16),
      text(300, y + 64, words, 'ink-muted', 'middle', 12),
    ])
  })

const gauge: Visual<{ v: number; label: string; items: [string, number][] }> = (p, { v, label, items }) => {
  const value = v * ease(p)
  const angle = Math.PI * (1 - value / 100)
  const end = `${String(180 + 120 * Math.cos(angle))} ${String(230 - 120 * Math.sin(angle))}`
  return [
    path('M60 230 A120 120 0 0 1 300 230', 'line', 18),
    path(`M60 230 A120 120 0 0 1 ${end}`, 'line-accent', 18),
    text(180, 220, String(Math.round(value)), 'ink', 'middle', 36),
    text(180, 262, p > 0.9 ? label : '', 'ink-accent', 'middle', 16),
    ...items.flatMap(([words, points], i) => [
      text(340, 40 + i * 52, words),
      box(340, 50 + i * 52, 240, 10, 'surface'),
      box(340, 50 + i * 52, (points / 20) * 240 * stagger(p, i, items.length), 10, 'accent'),
    ]),
  ]
}

const volcano: Visual<{ up: string; down: string }> = (p, { up, down }, random) => [
  ...axes(),
  under('log2 fold change', 315),
  upright('−log10 p'),
  line(40, 200, 590, 200, 'line-threshold'),
  ...times(260, (j) => {
    const change = (random() - 0.5) * 2.2
    const strength = Math.abs(change) * random() * 1.6 + random() * 0.4
    const y = 300 - strength * 150
    const tone = change > 0 ? 'danger' : 'info'
    const notable = y < 200 && Math.abs(change) > 0.45
    return dot(315 + change * 230, y, 2.6, notable ? tone : 'faint', stagger(p, j, 260, 0.5))
  }),
  fade(ease((p - 0.7) / 0.3), [
    dot(540, 46, 5, 'danger'),
    text(530, 40, up, 'ink', 'end'),
    dot(90, 58, 5, 'info'),
    text(100, 52, down),
  ]),
]

const heatmap: Visual<{ rows: string[]; cols: number }> = (p, { rows, cols }, random) => {
  const width = 440 / cols
  return rows.flatMap((words, i) => [
    text(10, 34 + i * 48, words),
    ...times(cols, (j) => {
      const high = i < 3 === j >= cols / 2
      const value = (high ? 0.9 : 0.13) + (random() - 0.5) * 0.25
      const k = clamp(p * 1.6 - (i * cols + j) / (rows.length * cols))
      const tone = value > 0.5 ? 'danger' : 'info'
      return box(140 + j * width, 14 + i * 48, width - 3, 42, tone, clamp(Math.abs(value - 0.5) * 1.8) * k)
    }),
  ])
}

const bubble: Visual<{ items: [string, number][] }> = (p, { items }) => [
  ...items.map(([words, value], i) => {
    const k = stagger(p, i, items.length)
    const y = 36 + i * 58
    return fade(k, [
      text(10, y + 5, words),
      line(210, y, 580, y),
      dot(220 + value * 36, y, value * 2.6 * k, 'accent', 0.75),
    ])
  }),
  under('gene overlap →', 400),
]

const ageAt = (v: number): number => 140 + ((v - 40) / 30) * 420

const organs: Visual<{ age: number; items: [string, number][] }> = (p, { age, items }) => [
  line(ageAt(age), 14, ageAt(age), 300, 'line-threshold', 1.5),
  text(ageAt(age), 322, `Calendar age ${String(age)}`, 'ink-warn', 'middle', 12),
  ...items.flatMap(([words, value], i) => {
    const k = stagger(p, i, items.length)
    const y = 26 + i * 56
    return [
      text(10, y + 22, words, 'ink', 'start', 14),
      box(140, y + 6, (ageAt(value) - 140) * k, 24, value > age + 3 ? 'danger' : 'accent', 0.85),
      text(ageAt(value) * k + 140 * (1 - k) + 8, y + 24, String(Math.round(value * k + 40 * (1 - k)))),
    ]
  }),
]

const scatter: Visual<{ xl: string; yl: string }> = (p, { xl, yl }, random) => [
  ...axes(),
  under(xl, 315),
  upright(yl),
  line(40, 300, 590, 20),
  ...times(70, (j) => {
    const t = random()
    return dot(45 + t * 540, 300 - t * 280 + (random() - 0.5) * 50, 3.4, 'accent', stagger(p, j, 70, 0.5) * 0.85)
  }),
]

const signal: Visual<{ label: string; peaks: number[] }> = (p, { label, peaks }) => {
  const height = (t: number): number =>
    0.08 + 0.05 * Math.sin(t * 40) + 0.8 * peaks.reduce((sum, c) => sum + Math.exp(-((t - c) ** 2) / 0.0015), 0)
  const shape = Array.from({ length: Math.floor(140 * p) }, (_, i) => {
    const t = i / 140
    return `L${String(20 + 560 * t)} ${String(290 - height(t) * 250)}`
  })
  return [
    line(20, 290, 580, 290),
    line(20, 90, 580, 90, 'line-threshold'),
    text(578, 84, 'call threshold', 'ink-muted', 'end', 10),
    path(['M20 290', ...shape].join(' '), 'line-accent'),
    text(20, 322, label, 'ink-muted', 'start', 11),
    ...peaks.map((c) => box(c * 560 - 10, 300, 60, 8, 'accent', p > c ? 1 : 0)),
  ]
}

const qc: Visual<{ n: number; flags: [number, string, string][] }> = (p, { n, flags }) => {
  const width = 560 / n
  return [
    ...times(n, (i) => {
      const flag = flags.find(([sample]) => sample === i)
      const tone = flag?.[1] === 'fail' ? 'danger' : 'warn'
      const height = (130 + ((i * 53) % 70)) * stagger(p, i, n, 0.5)
      return [
        box(20 + i * width, 280 - height, width - 6, height, flag ? tone : 'accent-dim'),
        text(20 + i * width + width / 2 - 3, 300, `S${String(i + 1)}`, 'ink-muted', 'middle', 9),
      ]
    }),
    fade(
      ease((p - 0.6) / 0.4),
      flags.map(([sample, kind, words], j) =>
        text(
          20,
          24 + j * 20,
          `S${String(sample + 1)}: ${words}`,
          kind === 'fail' ? 'ink-danger' : 'ink-warn',
          'start',
          12,
        ),
      ),
    ),
  ]
}

const STACK = ['accent', 'accent-dim', 'warn', 'danger']

const stack: Visual<{ items: [string, number][] }> = (p, { items }) => {
  let x = 20
  return [
    text(20, 90, 'BUSCO completeness', 'ink-muted'),
    ...items.flatMap(([words, value], i) => {
      const width = (value / 100) * 560 * ease(p)
      const tone = STACK[i] ?? 'accent'
      const [kx, ky] = [20 + (i % 2) * 280, 230 + Math.floor(i / 2) * 28]
      const shapes = [
        box(x, 120, width, 60, tone),
        box(kx, ky, 12, 12, tone),
        text(kx + 20, ky + 11, `${words} ${String(value)}%`),
      ]
      x += width
      return shapes
    }),
  ]
}

export const CHARTS = {
  bars,
  pca,
  umap,
  forest,
  funnel,
  gauge,
  volcano,
  heatmap,
  bubble,
  organs,
  scatter,
  signal,
  qc,
  stack,
}
