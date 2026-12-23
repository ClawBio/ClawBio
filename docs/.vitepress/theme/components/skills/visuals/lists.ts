// The demos' lists, tables, documents and diagrams.
import type { VNode } from 'vue'
import {
  HEIGHT,
  box,
  clamp,
  dot,
  ease,
  fade,
  group,
  line,
  path,
  stagger,
  text,
  times,
  upright,
  verdict,
} from '../draw.ts'
import type { Visual } from '../draw.ts'

const cards: Visual<{ items: [string, string, string][] }> = (p, { items }) => {
  const height = Math.min(58, (HEIGHT - 20) / items.length - 8)
  return items.map(([title, answer, note], i) => {
    const y = 12 + i * (height + 8)
    const middle = y + height / 2
    const tone = verdict(answer)
    const shapes = [
      box(10, y, 580, height, 'surface'),
      box(10, y, 4, height, tone),
      text(28, middle - 4, title, 'ink', 'start', 16),
      text(28, middle + 15, note, 'ink-muted', 'start', 12),
      box(470, middle - 12, 108, 24, tone, 0.16),
      text(524, middle + 5, answer, `ink-${tone}`, 'middle', 12),
    ]
    return fade(stagger(p, i, items.length), shapes, 30)
  })
}

const table: Visual<{ cols: string[]; rows: string[][]; hl?: number[] }> = (p, { cols, rows, hl = [] }) => {
  const first = cols.length > 2 ? 220 : 290
  const width = (580 - first) / (cols.length - 1)
  const at = (i: number): number => (i === 0 ? 20 : 20 + first + (i - 1) * width)
  return [
    box(10, 10, 580, 30, 'surface'),
    ...cols.map((c, i) => text(at(i), 30, c, 'ink-muted', 'start', 12)),
    ...rows.map((row, j) => {
      const y = 48 + j * 40
      return fade(stagger(p, j, rows.length), [
        ...(hl.includes(j) ? [box(10, y, 580, 34, 'accent', 0.12)] : []),
        line(10, y + 38, 590, y + 38),
        ...row.map((c, i) => text(at(i), y + 22, c, i === 0 ? 'ink-strong' : 'ink')),
      ])
    }),
  ]
}

const gate: Visual<{ rules: [string, string][]; out: string; words: { title: string; note: string } }> = (
  p,
  { rules, out, words },
) => [
  ...rules.map(([rule, answer], i) => {
    const y = 16 + i * 52
    return fade(stagger(p, i, rules.length + 1), [
      box(10, y, 400, 42, 'surface'),
      text(26, y + 26, rule, 'ink', 'start', 14),
      text(398, y + 26, `${answer === 'met' ? '✓' : '✕'} ${answer}`, `ink-${verdict(answer)}`, 'end'),
    ])
  }),
  fade(stagger(p, rules.length, rules.length + 1), [
    box(430, 60, 160, 150, 'warn', 0.14),
    text(510, 120, words.title, 'ink-muted', 'middle', 12),
    text(510, 155, out, 'ink-warn', 'middle', 20),
    text(510, 182, words.note, 'ink-muted', 'middle', 11),
  ]),
]

const doc: Visual<{ title: string; secs: string[] }> = (p, { title, secs }) => [
  box(150, 8, 300, 324, 'paper'),
  text(176, 44, title, 'on-paper-strong', 'start', 16),
  line(176, 56, 424, 56, 'paper-line'),
  ...secs.map((words, i) => {
    const k = stagger(p, i, secs.length)
    const y = 84 + i * 50
    return fade(k, [
      text(176, y, words, 'on-paper', 'start', 12.5),
      box(176, y + 10, 220 * k, 5, 'paper-mark'),
      box(176, y + 20, 170 * k, 5, 'paper-mark'),
    ])
  }),
]

const flow: Visual<{ nodes: string[] }> = (p, { nodes }) => {
  const n = nodes.length
  const width = Math.min(110, (560 - (n - 1) * 14) / n)
  const start = 20 + (560 - n * width - (n - 1) * 14) / 2
  return nodes.flatMap((words, i) => {
    const x = start + i * (width + 14)
    const on = p * n > i
    return [
      ...(i > 0 ? [line(x - 14, 170, x, 170, on ? 'line-accent' : 'line', 2)] : []),
      box(x, 140, width, 60, on ? 'accent' : 'surface', on ? 0.2 : 1),
      box(x, 196, width * clamp(p * n - i), 4, 'accent'),
      text(x + width / 2, 175, words, on ? 'ink' : 'ink-muted', 'middle', 12),
    ]
  })
}

const acmg: Visual<{ gene: string; codes: [string, string][]; cls: number; classes: string[] }> = (
  p,
  { gene, codes, cls, classes },
) => [
  text(10, 26, gene, 'ink', 'start', 16),
  ...codes.map(([code, weight], i) => {
    const y = 48 + i * 44
    return fade(stagger(p, i, codes.length + 1), [
      box(10, y, 70, 32, 'accent', 0.18),
      text(45, y + 21, code, 'ink-accent', 'middle'),
      text(92, y + 21, weight, 'ink-muted'),
    ])
  }),
  ...classes.flatMap((words, i) => {
    const chosen = i === cls + 1
    return [
      box(10 + i * 116, 260, 110, 26, chosen ? 'danger' : 'surface', chosen ? 0.25 + 0.75 * ease((p - 0.6) / 0.4) : 1),
      text(65 + i * 116, 305, words, chosen ? 'ink' : 'ink-muted', 'middle', 11),
    ]
  }),
]

const points: Visual<{ secs: [string, number][]; words: { total: string; answer: string } }> = (p, { secs, words }) => {
  const grown = secs.map(([, v], i) => v * stagger(p, i, secs.length + 1))
  return [
    ...secs.map(([section, value], i) => {
      const y = 14 + i * 44
      return fade(stagger(p, i, secs.length + 1), [
        text(10, y + 22, section),
        box(330, y + 6, Math.max(2, (grown[i] ?? 0) * 200), 24, 'accent'),
        text(540, y + 24, value.toFixed(2), 'ink', 'end'),
      ])
    }),
    line(10, 240, 590, 240),
    text(10, 272, words.total, 'ink-muted'),
    text(540, 276, grown.reduce((a, b) => a + b, 0).toFixed(2), 'ink', 'end', 22),
    fade(ease((p - 0.7) / 0.3), [
      box(330, 290, 210, 34, 'danger', 0.2),
      text(435, 312, words.answer, 'ink-danger', 'middle'),
    ]),
  ]
}

const rank: Visual<{ items: string[]; hl?: number }> = (p, { items, hl }) =>
  items.map((words, i) => {
    const k = stagger(p, i, items.length)
    const y = 16 + i * 50
    const shapes = [
      box(10, y, 580, 40, i === hl ? 'accent' : 'surface', i === hl ? 0.2 : 1),
      text(28, y + 26, String(i + 1), 'ink-muted', 'start', 14),
      text(60, y + 26, words, 'ink', 'start', 15),
      box(380, y + 15, (200 - i * 28) * k, 10, 'accent-dim'),
    ]
    return fade(k, shapes, 40)
  })

const network: Visual<{ centre: string; nodes: string[] }> = (p, { centre, nodes }) => [
  ...nodes.map((words, i) => {
    const angle = (i / nodes.length) * 2 * Math.PI - Math.PI / 2
    const x = 300 + Math.cos(angle) * 200
    const y = 170 + Math.sin(angle) * 120
    const k = stagger(p, i, nodes.length)
    return fade(k, [
      line(300, 170, 300 + (x - 300) * k, 170 + (y - 170) * k, 'line-accent', 1.5),
      box(x - 58, y - 15, 116, 30, 'surface'),
      text(x, y + 5, words, 'ink', 'middle', 12),
    ])
  }),
  box(230, 150, 140, 40, 'accent'),
  text(300, 175, centre, 'on-accent', 'middle', 14),
]

const files: Visual<{ items: [string, string][] }> = (p, { items }) =>
  items.map(([name, size], i) => {
    const k = stagger(p, i, items.length)
    const y = 20 + i * 72
    return fade(k > 0 ? 1 : 0, [
      box(10, y, 580, 56, 'surface'),
      text(28, y + 24, name, 'ink', 'start', 14),
      text(572, y + 24, size, 'ink-muted', 'end', 12),
      box(28, y + 36, 530, 6, 'raised'),
      box(28, y + 36, 530 * k, 6, 'accent'),
    ])
  })

const steps: Visual<{ items: string[] }> = (p, { items }) =>
  items.map((words, i) => {
    const y = 18 + i * 52
    return fade(stagger(p, i, items.length), [
      dot(30, y + 16, 14, 'accent', 0.2),
      text(30, y + 21, String(i + 1), 'ink-accent', 'middle'),
      text(56, y + 21, words, 'ink', 'start', 14),
    ])
  })

const code: Visual<{ lines: string[] }> = (p, { lines }) => {
  let left = Math.floor(lines.join('').length * ease(p))
  return [
    box(10, 10, 580, 320, 'surface'),
    ...lines.map((words, i) => {
      const shown = words.slice(0, Math.max(0, left))
      left -= words.length
      return text(30, 48 + i * 30, shown, 'mono', 'start', 14)
    }),
  ]
}

const extract: Visual<{ words: { x: string; y: string; row: string } }> = (p, { words }, random) => {
  const tops = Array.from({ length: 6 }, (_, j) => 260 - j * 30 - random() * 30)
  return [
    box(20, 20, 260, 280, 'surface'),
    line(40, 280, 270, 280),
    line(40, 280, 40, 40),
    ...tops.flatMap((y, j) => [
      box(50 + j * 38, y, 20, 280 - y, 'accent-dim'),
      dot(60 + j * 38, y, 5, 'ring-accent', stagger(p, j, 6) > 0.6 ? 1 : 0),
    ]),
    text(320, 40, words.x, 'ink-muted', 'start', 12),
    text(420, 40, words.y, 'ink-muted', 'start', 12),
    ...tops.map((y, j) =>
      fade(stagger(p, j, 6), [
        text(320, 74 + j * 36, `${words.row} ${String(j + 1)}`),
        text(420, 74 + j * 36, (((280 - y) / 220) * 10).toFixed(2)),
      ]),
    ),
  ]
}

interface TreeNode {
  readonly x: number
  readonly y: number
}

const pairsOf = (nodes: readonly TreeNode[]): (readonly TreeNode[])[] =>
  Array.from({ length: Math.ceil(nodes.length / 2) }, (_, i) => nodes.slice(i * 2, i * 2 + 2))

const tree: Visual<{ leaves: string[] }> = (p, { leaves }) => {
  const tips = leaves.map((_, i): TreeNode => ({ x: 400, y: 30 + i * (270 / (leaves.length - 1)) }))
  const joins: { level: number; x: number; a: TreeNode; b: TreeNode }[] = []
  let nodes: readonly TreeNode[] = tips
  let level = 0
  while (nodes.length > 1) {
    level += 1
    const x = 400 - level * 85
    const above: TreeNode[] = []
    for (const [a, b] of pairsOf(nodes)) {
      if (a !== undefined && b !== undefined) {
        joins.push({ level, x, a, b })
        above.push({ x, y: (a.y + b.y) / 2 })
      } else if (a !== undefined) {
        above.push(a)
      }
    }
    nodes = above
  }
  const root = nodes[0] ?? { x: 0, y: 0 }
  return [
    line(root.x - 30, root.y, root.x, root.y, 'line-accent', 2),
    ...joins.flatMap(({ level: at, x, a, b }): VNode[] => {
      const k = ease((p * (level + 1) - (level - at)) / 1.2)
      const middle = (a.y + b.y) / 2
      return [
        line(x, middle - (middle - a.y) * k, x, middle + (b.y - middle) * k, 'line-accent', 2),
        line(x, a.y, x + (a.x - x) * k, a.y, 'line-accent', k > 0 ? 2 : 0),
        line(x, b.y, x + (b.x - x) * k, b.y, 'line-accent', k > 0 ? 2 : 0),
      ]
    }),
    ...tips.map(({ y }, i) =>
      fade(ease((p - 0.8) / 0.2), [dot(400, y, 4, 'accent'), text(412, y + 5, leaves[i] ?? '', 'ink', 'start', 14)]),
    ),
  ]
}

const curveOf = (height: (t: number) => number, until: number): string =>
  Array.from({ length: Math.max(1, Math.ceil(until * 88)) }, (_, i) => {
    const t = i / 88
    return `${i === 0 ? 'M' : 'L'}${String(50 + 530 * t)} ${String(300 - 260 * height(t))}`
  }).join(' ')

/** A survival, dose or learning curve, or where a score falls among other people's. */
const curve: Visual<{
  kind: 'dist' | 'km' | 'learn' | 'dose'
  mark?: number
  label?: string
  series?: string[]
  x: string
  y?: string
}> = (p, { kind, mark = 0.5, label = '', series = [], x: xLabel, y: yLabel }) => {
  const frame = [
    line(50, 300, 580, 300),
    line(50, 300, 50, 24),
    text(300, 330, xLabel, 'ink-muted', 'middle', 11),
    ...(yLabel === undefined ? [] : [upright(yLabel)]),
  ]
  const tones = kind === 'km' ? ['accent', 'danger'] : ['accent', 'warn', 'muted']
  const legend = series.flatMap((words, i) => [
    box(400, 40 + i * 22, 14, 4, tones[i] ?? 'muted'),
    text(420, 46 + i * 22, words, 'ink-muted', 'start', 12),
  ])
  if (kind === 'dist') {
    const x = 50 + 530 * mark
    return [
      ...frame,
      path(
        curveOf((t) => 0.96 * Math.exp(-((t - 0.5) ** 2) / 0.03), 1),
        'line-accent',
      ),
      fade(ease((p - 0.5) / 0.5), [line(x, 40, x, 300, 'line-warn', 2), text(x + 8, 56, label, 'ink-warn')]),
    ]
  }
  if (kind === 'learn') {
    return [
      ...frame,
      path(
        curveOf((t) => 0.12 + 0.76 * (1 - Math.exp(-t * 3)), ease(p)),
        'line-accent',
      ),
    ]
  }
  const shape =
    kind === 'km'
      ? (i: number, t: number): number => Math.exp(-(i === 0 ? 0.9 : 2.2) * t)
      : (i: number, t: number): number => 1 / (1 + Math.exp((t - (0.35 + i * 0.22)) * 14))
  return [
    ...frame,
    ...series.map((_, i) =>
      path(
        curveOf((t) => shape(i, t), ease(p)),
        `line-${tones[i] ?? 'muted'}`,
      ),
    ),
    ...legend,
  ]
}

const rimAt = (angle: number): string => `${String(170 + 110 * Math.cos(angle))} ${String(170 + 110 * Math.sin(angle))}`

const donut: Visual<{ items: [string, number][]; centre: string }> = (p, { items, centre }) => {
  const total = items.reduce((sum, [, v]) => sum + v, 0)
  let from = -Math.PI / 2
  const arcs = items.map(([, value], i) => {
    const to = from + (value / total) * 2 * Math.PI * 0.999 * ease(p)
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

const seq: Visual<{ seq: string; marks: [number, number, string][]; note: string }> = (
  p,
  { seq: bases, marks, note },
) => {
  const width = Math.min(22, 560 / bases.length)
  return [
    ...times(bases.length, (i) => {
      const marked = marks.some(([a, b]) => i >= a && i < b)
      const x = 20 + i * width
      return fade(p * 1.3 > i / bases.length ? 1 : 0, [
        ...(marked ? [box(x, 140, width - 1, 34, 'accent', 0.25)] : []),
        text(x + width / 2, 163, bases.charAt(i), marked ? 'ink-accent' : 'ink', 'middle', 15),
      ])
    }),
    fade(
      ease((p - 0.6) / 0.4),
      marks.map(([a, , words]) => text(20 + a * width, 206, words, 'ink-accent', 'start', 12)),
    ),
    fade(ease((p - 0.7) / 0.3), [text(20, 270, note, 'ink-muted')]),
  ]
}

export const LISTS = {
  cards,
  table,
  gate,
  doc,
  flow,
  acmg,
  points,
  rank,
  network,
  files,
  steps,
  code,
  extract,
  tree,
  curve,
  donut,
  seq,
}
