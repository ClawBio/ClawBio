import { formatCount, zeroToOne } from '../../shared/numbers.ts'
import type { VNode } from 'vue'
import { appear, axes, box, dot, ease, group, line, path, stagger, text, times, under, upright } from '../draw.ts'
import type { Visual } from '../draw.ts'

const bars: Visual<{ items: [string, number][]; unit?: string; highlighted?: number }> = (
  progress,
  { items, unit = '', highlighted },
) => {
  const most = Math.max(...items.map(([, v]) => Math.abs(v)))
  const height = Math.min(34, 310 / items.length - 10)
  return items.flatMap(([words, value], i) => {
    const shown = stagger(progress, i, items.length)
    const y = 16 + i * (height + 12)
    const width = (Math.abs(value) / most) * 290 * shown
    return [
      text(10, y + height / 2 + 5, words),
      box(220, y, 290, height, 'surface'),
      box(220, y, width, height, i === highlighted ? 'accent' : 'accent-dim'),
      text(
        226 + width,
        y + height / 2 + 5,
        `${String(Math.round(value * shown * 10) / 10)} ${unit}`,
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

const pca: Visual<{ groups: string[]; highlighted: string; far?: boolean }> = (
  progress,
  { groups, highlighted, far },
  random,
) => {
  const [x, y] = far === true ? [560, 300] : [300, 170]
  return [
    ...axes(40, 310),
    text(300, 332, 'PC1', 'ink-muted', 'middle', 11),
    ...groups.flatMap((words, i) => {
      const [cx, cy] = CENTRES[i % CENTRES.length] ?? [300, 170]
      return [
        ...times(40, (j) =>
          dot(
            cx + (random() - 0.5) * 90,
            cy + (random() - 0.5) * 70,
            3.2,
            group(i),
            0.8 * stagger(progress, j, 40, 0.5),
          ),
        ),
        text(cx, cy - 48, words, 'ink-muted', 'middle', 12),
      ]
    }),
    appear(ease((progress - 0.75) / 0.25), [
      dot(x, y, 7, 'accent'),
      dot(x, y, 13, 'ring-accent'),
      text(x - 18, y - 18, highlighted, 'ink-accent', 'end'),
    ]),
  ]
}

const umap: Visual<{ clusters: string[]; mix?: boolean }> = (progress, { clusters, mix = false }, random) => {
  const labels = appear(
    ease((progress - 0.6) / 0.4),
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
        const shown = stagger(progress, j, 55, 0.5)
        const x = mix ? 300 + (random() - 0.5) * 420 : cx + (random() - 0.5) * 90
        const y = mix ? 170 + (random() - 0.5) * 260 : cy + (random() - 0.5) * 70
        return dot(cx + (x - cx) * shown, cy + (y - cy) * shown, 2.8, group(i), 0.85 * shown)
      })
    }),
    ...(mix ? legend : [labels]),
  ]
}

const oddsAt = (v: number): number => 80 + ((v - 0.6) / 1.8) * 480

const forest: Visual<{ items: [string, number, number, number][] }> = (progress, { items }) => [
  line(oddsAt(1), 10, oddsAt(1), 300),
  text(oddsAt(1), 322, '1.0 (no effect)', 'ink-muted', 'middle', 11),
  ...items.map(([words, value, low, high], i) => {
    const shown = stagger(progress, i, items.length)
    const y = 40 + i * 64
    return appear(shown, [
      text(10, y - 14, words),
      line(oddsAt(low), y, oddsAt(low) + (oddsAt(high) - oddsAt(low)) * shown, y, 'line-accent', 2),
      box(oddsAt(value) - 6, y - 6, 12, 12, 'accent'),
      text(oddsAt(high) + 10, y + 4, value.toFixed(2), 'ink-muted', 'start', 12),
    ])
  }),
]

const funnel: Visual<{ steps: [string, number][] }> = (progress, { steps }) =>
  steps.map(([words, count], i) => {
    const shown = stagger(progress, i, steps.length)
    const y = 20 + i * 72
    const width = Math.max(14, Math.sqrt(count / (steps[0]?.[1] ?? 1)) * 560) * shown
    return appear(shown, [
      box(300 - width / 2, y, width, 46, i === steps.length - 1 ? 'accent' : 'accent-dim'),
      text(300, y + 28, formatCount(Math.round(count * shown)), 'ink', 'middle', 16),
      text(300, y + 64, words, 'ink-muted', 'middle', 12),
    ])
  })

const gauge: Visual<{ value: number; label: string; items: [string, number][] }> = (
  progress,
  { value, label, items },
) => {
  const shown = value * ease(progress)
  const angle = Math.PI * (1 - shown / 100)
  const end = `${String(180 + 120 * Math.cos(angle))} ${String(230 - 120 * Math.sin(angle))}`
  return [
    path('M60 230 A120 120 0 0 1 300 230', 'line', 18),
    path(`M60 230 A120 120 0 0 1 ${end}`, 'line-accent', 18),
    text(180, 220, String(Math.round(shown)), 'ink', 'middle', 36),
    text(180, 262, progress > 0.9 ? label : '', 'ink-accent', 'middle', 16),
    ...items.flatMap(([words, points], i) => [
      text(340, 40 + i * 52, words),
      box(340, 50 + i * 52, 240, 10, 'surface'),
      box(340, 50 + i * 52, (points / 20) * 240 * stagger(progress, i, items.length), 10, 'accent'),
    ]),
  ]
}

const volcano: Visual<{ up: string; down: string }> = (progress, { up, down }, random) => [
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
    return dot(315 + change * 230, y, 2.6, notable ? tone : 'faint', stagger(progress, j, 260, 0.5))
  }),
  appear(ease((progress - 0.7) / 0.3), [
    dot(540, 46, 5, 'danger'),
    text(530, 40, up, 'ink', 'end'),
    dot(90, 58, 5, 'info'),
    text(100, 52, down, 'ink', 'start'),
  ]),
]

const heatmap: Visual<{ rows: string[]; columns: number }> = (progress, { rows, columns }, random) => {
  const width = 440 / columns
  return rows.flatMap((words, i) => [
    text(10, 34 + i * 48, words),
    ...times(columns, (j) => {
      const isUpperRow = i < 3
      const isRightHalf = j >= columns / 2
      const high = isUpperRow === isRightHalf
      const value = (high ? 0.9 : 0.13) + (random() - 0.5) * 0.25
      const shown = zeroToOne(progress * 1.6 - (i * columns + j) / (rows.length * columns))
      const tone = value > 0.5 ? 'danger' : 'info'
      return box(140 + j * width, 14 + i * 48, width - 3, 42, tone, zeroToOne(Math.abs(value - 0.5) * 1.8) * shown)
    }),
  ])
}

const bubble: Visual<{ items: [string, number][] }> = (progress, { items }) => [
  ...items.map(([words, value], i) => {
    const shown = stagger(progress, i, items.length)
    const y = 36 + i * 58
    return appear(shown, [
      text(10, y + 5, words),
      line(210, y, 580, y),
      dot(220 + value * 36, y, value * 2.6 * shown, 'accent', 0.75),
    ])
  }),
  under('gene overlap →', 400),
]

const ageAt = (v: number): number => 140 + ((v - 40) / 30) * 420

const organs: Visual<{ age: number; items: [string, number][] }> = (progress, { age, items }) => [
  line(ageAt(age), 14, ageAt(age), 300, 'line-threshold', 1.5),
  text(ageAt(age), 322, `Calendar age ${String(age)}`, 'ink-warn', 'middle', 12),
  ...items.flatMap(([words, value], i) => {
    const shown = stagger(progress, i, items.length)
    const y = 26 + i * 56
    return [
      text(10, y + 22, words, 'ink', 'start', 14),
      box(140, y + 6, (ageAt(value) - 140) * shown, 24, value > age + 3 ? 'danger' : 'accent', 0.85),
      text(ageAt(value) * shown + 140 * (1 - shown) + 8, y + 24, String(Math.round(value * shown + 40 * (1 - shown)))),
    ]
  }),
]

const scatter: Visual<{ xLabel: string; yLabel: string }> = (progress, { xLabel, yLabel }, random) => [
  ...axes(),
  under(xLabel, 315),
  upright(yLabel),
  line(40, 300, 590, 20),
  ...times(70, (j) => {
    const t = random()
    return dot(45 + t * 540, 300 - t * 280 + (random() - 0.5) * 50, 3.4, 'accent', stagger(progress, j, 70, 0.5) * 0.85)
  }),
]

const signal: Visual<{ label: string; peaks: number[] }> = (progress, { label, peaks }) => {
  const height = (t: number): number =>
    0.08 + 0.05 * Math.sin(t * 40) + 0.8 * peaks.reduce((sum, c) => sum + Math.exp(-((t - c) ** 2) / 0.0015), 0)
  const shape = Array.from({ length: Math.floor(140 * progress) }, (_, i) => {
    const t = i / 140
    return `L${String(20 + 560 * t)} ${String(290 - height(t) * 250)}`
  })
  return [
    line(20, 290, 580, 290),
    line(20, 90, 580, 90, 'line-threshold'),
    text(578, 84, 'call threshold', 'ink-muted', 'end', 10),
    path(['M20 290', ...shape].join(' '), 'line-accent'),
    text(20, 322, label, 'ink-muted', 'start', 11),
    ...peaks.map((c) => box(c * 560 - 10, 300, 60, 8, 'accent', progress > c ? 1 : 0)),
  ]
}

const qualityControl: Visual<{ samples: number; flags: [number, string, string][] }> = (
  progress,
  { samples, flags },
) => {
  const width = 560 / samples
  return [
    ...times(samples, (i) => {
      const flag = flags.find(([sample]) => sample === i)
      const tone = flag?.[1] === 'fail' ? 'danger' : 'warn'
      const height = (130 + ((i * 53) % 70)) * stagger(progress, i, samples, 0.5)
      return [
        box(20 + i * width, 280 - height, width - 6, height, flag ? tone : 'accent-dim'),
        text(20 + i * width + width / 2 - 3, 300, `S${String(i + 1)}`, 'ink-muted', 'middle', 9),
      ]
    }),
    appear(
      ease((progress - 0.6) / 0.4),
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

const stack: Visual<{ items: [string, number][] }> = (progress, { items }) => {
  let x = 20
  return [
    text(20, 90, 'BUSCO completeness', 'ink-muted'),
    ...items.flatMap(([words, value], i) => {
      const width = (value / 100) * 560 * ease(progress)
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

const curveOf = (height: (t: number) => number, until: number): string =>
  Array.from({ length: Math.max(1, Math.ceil(until * 88)) }, (_, i) => {
    const t = i / 88
    return `${i === 0 ? 'M' : 'L'}${String(50 + 530 * t)} ${String(300 - 260 * height(t))}`
  }).join(' ')

const curveFrame = (xLabel: string, yLabel?: string): VNode[] => [
  line(50, 300, 580, 300),
  line(50, 300, 50, 24),
  text(300, 330, xLabel, 'ink-muted', 'middle', 11),
  ...(yLabel === undefined ? [] : [upright(yLabel)]),
]

const distribution: Visual<{ mark: number; label: string; xLabel: string }> = (progress, { mark, label, xLabel }) => {
  const x = 50 + 530 * mark
  return [
    ...curveFrame(xLabel),
    path(
      curveOf((t) => 0.96 * Math.exp(-((t - 0.5) ** 2) / 0.03), 1),
      'line-accent',
    ),
    appear(ease((progress - 0.5) / 0.5), [line(x, 40, x, 300, 'line-warn', 2), text(x + 8, 56, label, 'ink-warn')]),
  ]
}

const learningCurve: Visual<{ xLabel: string; yLabel: string }> = (progress, { xLabel, yLabel }) => [
  ...curveFrame(xLabel, yLabel),
  path(
    curveOf((t) => 0.12 + 0.76 * (1 - Math.exp(-t * 3)), ease(progress)),
    'line-accent',
  ),
]

interface Comparison {
  readonly series: string[]
  readonly xLabel: string
  readonly yLabel?: string
}

const comparedCurves =
  (tones: readonly string[], height: (i: number, t: number) => number): Visual<Comparison> =>
  (progress, { series, xLabel, yLabel }) => [
    ...curveFrame(xLabel, yLabel),
    ...series.map((_, i) =>
      path(
        curveOf((t) => height(i, t), ease(progress)),
        `line-${tones[i] ?? 'muted'}`,
      ),
    ),
    ...series.flatMap((words, i) => [
      box(400, 40 + i * 22, 14, 4, tones[i] ?? 'muted'),
      text(420, 46 + i * 22, words, 'ink-muted', 'start', 12),
    ]),
  ]

const survival = comparedCurves(['accent', 'danger'], (i, t) => Math.exp(-(i === 0 ? 0.9 : 2.2) * t))

const doseResponse = comparedCurves(
  ['accent', 'warn', 'muted'],
  (i, t) => 1 / (1 + Math.exp((t - (0.35 + i * 0.22)) * 14)),
)

const rimAt = (angle: number): string => `${String(170 + 110 * Math.cos(angle))} ${String(170 + 110 * Math.sin(angle))}`

const donut: Visual<{ items: [string, number][]; centre: string }> = (progress, { items, centre }) => {
  const total = items.reduce((sum, [, v]) => sum + v, 0)
  let from = -Math.PI / 2
  const arcs = items.map(([, value], i) => {
    const to = from + (value / total) * 2 * Math.PI * 0.999 * ease(progress)
    const arc = path(
      `M${rimAt(from)} A110 110 0 ${to - from > Math.PI ? '1' : '0'} 1 ${rimAt(to)}`,
      `${group(i)}-line`,
      34,
    )
    from = to
    return arc
  })
  return [
    ...arcs,
    ...items.flatMap(([words, value], i) => [
      dot(340, 60 + i * 44, 7, group(i)),
      text(356, 65 + i * 44, `${words}  ${String(value)}%`, 'ink', 'start', 14),
    ]),
    text(170, 176, centre, 'ink', 'middle', 15),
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
  qualityControl,
  stack,
  distribution,
  learningCurve,
  survival,
  doseResponse,
  donut,
}
