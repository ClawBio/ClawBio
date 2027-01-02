import { zeroToOne } from '../../shared/numbers.ts'
import type { VNode } from 'vue'
import { HEIGHT, appear, box, dot, ease, line, stagger, text, verdict } from '../draw.ts'
import type { Visual } from '../draw.ts'

const cards: Visual<{ items: [string, string, string][] }> = (progress, { items }) => {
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
    return appear(stagger(progress, i, items.length), shapes, 30)
  })
}

const table: Visual<{ columns: string[]; rows: string[][]; highlighted?: number[] }> = (
  progress,
  { columns, rows, highlighted = [] },
) => {
  const first = columns.length > 2 ? 220 : 290
  const width = (580 - first) / (columns.length - 1)
  const at = (i: number): number => (i === 0 ? 20 : 20 + first + (i - 1) * width)
  return [
    box(10, 10, 580, 30, 'surface'),
    ...columns.map((c, i) => text(at(i), 30, c, 'ink-muted', 'start', 12)),
    ...rows.map((row, j) => {
      const y = 48 + j * 40
      return appear(stagger(progress, j, rows.length), [
        ...(highlighted.includes(j) ? [box(10, y, 580, 34, 'accent', 0.12)] : []),
        line(10, y + 38, 590, y + 38),
        ...row.map((c, i) => text(at(i), y + 22, c, i === 0 ? 'ink-strong' : 'ink')),
      ])
    }),
  ]
}

const gate: Visual<{ rules: [string, string][]; out: string; words: { title: string; note: string } }> = (
  progress,
  { rules, out, words },
) => [
  ...rules.map(([rule, answer], i) => {
    const y = 16 + i * 52
    return appear(stagger(progress, i, rules.length + 1), [
      box(10, y, 400, 42, 'surface'),
      text(26, y + 26, rule, 'ink', 'start', 14),
      text(398, y + 26, `${answer === 'met' ? '✓' : '✕'} ${answer}`, `ink-${verdict(answer)}`, 'end'),
    ])
  }),
  appear(stagger(progress, rules.length, rules.length + 1), [
    box(430, 60, 160, 150, 'warn', 0.14),
    text(510, 120, words.title, 'ink-muted', 'middle', 12),
    text(510, 155, out, 'ink-warn', 'middle', 20),
    text(510, 182, words.note, 'ink-muted', 'middle', 11),
  ]),
]

const doc: Visual<{ title: string; sections: string[] }> = (progress, { title, sections }) => [
  box(150, 8, 300, 324, 'paper'),
  text(176, 44, title, 'on-paper-strong', 'start', 16),
  line(176, 56, 424, 56, 'paper-line'),
  ...sections.map((words, i) => {
    const shown = stagger(progress, i, sections.length)
    const y = 84 + i * 50
    return appear(shown, [
      text(176, y, words, 'on-paper', 'start', 12.5),
      box(176, y + 10, 220 * shown, 5, 'paper-mark'),
      box(176, y + 20, 170 * shown, 5, 'paper-mark'),
    ])
  }),
]

const flow: Visual<{ nodes: string[] }> = (progress, { nodes }) => {
  const n = nodes.length
  const width = Math.min(110, (560 - (n - 1) * 14) / n)
  const start = 20 + (560 - n * width - (n - 1) * 14) / 2
  return nodes.flatMap((words, i) => {
    const x = start + i * (width + 14)
    const on = progress * n > i
    return [
      ...(i > 0 ? [line(x - 14, 170, x, 170, on ? 'line-accent' : 'line', 2)] : []),
      box(x, 140, width, 60, on ? 'accent' : 'surface', on ? 0.2 : 1),
      box(x, 196, width * zeroToOne(progress * n - i), 4, 'accent'),
      text(x + width / 2, 175, words, on ? 'ink' : 'ink-muted', 'middle', words.length > 12 ? 10 : 12),
    ]
  })
}

const acmg: Visual<{ gene: string; codes: [string, string][]; chosenClass: number; classes: string[] }> = (
  progress,
  { gene, codes, chosenClass, classes },
) => [
  text(10, 26, gene, 'ink', 'start', 16),
  ...codes.map(([code, weight], i) => {
    const y = 48 + i * 44
    return appear(stagger(progress, i, codes.length + 1), [
      box(10, y, 70, 32, 'accent', 0.18),
      text(45, y + 21, code, 'ink-accent', 'middle'),
      text(92, y + 21, weight, 'ink-muted'),
    ])
  }),
  ...classes.flatMap((words, i) => {
    const chosen = i === chosenClass
    return [
      box(
        10 + i * 116,
        260,
        110,
        26,
        chosen ? 'danger' : 'surface',
        chosen ? 0.25 + 0.75 * ease((progress - 0.6) / 0.4) : 1,
      ),
      text(65 + i * 116, 305, words, chosen ? 'ink' : 'ink-muted', 'middle', 11),
    ]
  }),
]

const points: Visual<{ sections: [string, number][]; words: { total: string; answer: string } }> = (
  progress,
  { sections, words },
) => {
  const grown = sections.map(([, v], i) => v * stagger(progress, i, sections.length + 1))
  return [
    ...sections.map(([section, value], i) => {
      const y = 14 + i * 44
      return appear(stagger(progress, i, sections.length + 1), [
        text(10, y + 22, section),
        box(330, y + 6, Math.max(2, (grown[i] ?? 0) * 200), 24, 'accent'),
        text(540, y + 24, value.toFixed(2), 'ink', 'end'),
      ])
    }),
    line(10, 240, 590, 240),
    text(10, 272, words.total, 'ink-muted'),
    text(540, 276, grown.reduce((a, b) => a + b, 0).toFixed(2), 'ink', 'end', 22),
    appear(ease((progress - 0.7) / 0.3), [
      box(330, 290, 210, 34, 'danger', 0.2),
      text(435, 312, words.answer, 'ink-danger', 'middle'),
    ]),
  ]
}

const rank: Visual<{ items: string[]; highlighted?: number }> = (progress, { items, highlighted }) =>
  items.map((words, i) => {
    const shown = stagger(progress, i, items.length)
    const y = 16 + i * 50
    const shapes = [
      box(10, y, 580, 40, i === highlighted ? 'accent' : 'surface', i === highlighted ? 0.2 : 1),
      text(28, y + 26, String(i + 1), i === highlighted ? 'ink' : 'ink-muted', 'start', 14),
      text(60, y + 26, words, 'ink', 'start', 15),
      box(380, y + 15, (200 - i * 28) * shown, 10, 'accent-dim'),
    ]
    return appear(shown, shapes, 40)
  })

const network: Visual<{ centre: string; nodes: string[] }> = (progress, { centre, nodes }) => [
  ...nodes.map((words, i) => {
    const angle = (i / nodes.length) * 2 * Math.PI - Math.PI / 2
    const x = 300 + Math.cos(angle) * 200
    const y = 170 + Math.sin(angle) * 120
    const shown = stagger(progress, i, nodes.length)
    return appear(shown, [
      line(300, 170, 300 + (x - 300) * shown, 170 + (y - 170) * shown, 'line-accent', 1.5),
      box(x - 58, y - 15, 116, 30, 'surface'),
      text(x, y + 5, words, 'ink', 'middle', 12),
    ])
  }),
  box(230, 150, 140, 40, 'accent'),
  text(300, 175, centre, 'on-accent', 'middle', 14),
]

const files: Visual<{ items: [string, string][] }> = (progress, { items }) =>
  items.map(([name, size], i) => {
    const shown = stagger(progress, i, items.length)
    const y = 20 + i * 72
    return appear(shown, [
      box(10, y, 580, 56, 'surface'),
      text(28, y + 24, name, 'ink', 'start', 14),
      text(572, y + 24, size, 'ink-muted', 'end', 12),
      box(28, y + 36, 530, 6, 'raised'),
      box(28, y + 36, 530 * shown, 6, 'accent'),
    ])
  })

const steps: Visual<{ items: string[] }> = (progress, { items }) =>
  items.map((words, i) => {
    const y = 18 + i * 52
    return appear(stagger(progress, i, items.length), [
      dot(30, y + 16, 14, 'accent', 0.2),
      text(30, y + 21, String(i + 1), 'ink-accent', 'middle'),
      text(56, y + 21, words, 'ink', 'start', 14),
    ])
  })

const code: Visual<{ lines: string[] }> = (progress, { lines }) => {
  let left = Math.floor(lines.join('').length * ease(progress))
  return [
    box(10, 10, 580, 320, 'surface'),
    ...lines.map((words, i) => {
      const shown = words.slice(0, Math.max(0, left))
      left -= words.length
      return text(30, 48 + i * 30, shown, 'mono', 'start', 14)
    }),
  ]
}

const extract: Visual<{ words: { x: string; y: string; row: string } }> = (progress, { words }, random) => {
  const tops = Array.from({ length: 6 }, (_, j) => 260 - j * 30 - random() * 30)
  return [
    box(20, 20, 260, 280, 'surface'),
    line(40, 280, 270, 280),
    line(40, 280, 40, 40),
    ...tops.flatMap((y, j) => [
      box(50 + j * 38, y, 20, 280 - y, 'accent-dim'),
      dot(60 + j * 38, y, 5, 'ring-accent', stagger(progress, j, 6) > 0.6 ? 1 : 0),
    ]),
    text(320, 40, words.x, 'ink-muted', 'start', 12),
    text(420, 40, words.y, 'ink-muted', 'start', 12),
    ...tops.map((y, j) =>
      appear(stagger(progress, j, 6), [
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

const tree: Visual<{ leaves: string[] }> = (progress, { leaves }) => {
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
      const shown = ease((progress * (level + 1) - (level - at)) / 1.2)
      const middle = (a.y + b.y) / 2
      return [
        line(x, middle - (middle - a.y) * shown, x, middle + (b.y - middle) * shown, 'line-accent', 2),
        line(x, a.y, x + (a.x - x) * shown, a.y, 'line-accent', shown > 0 ? 2 : 0),
        line(x, b.y, x + (b.x - x) * shown, b.y, 'line-accent', shown > 0 ? 2 : 0),
      ]
    }),
    ...tips.map(({ y }, i) =>
      appear(ease((progress - 0.8) / 0.2), [
        dot(400, y, 4, 'accent'),
        text(412, y + 5, leaves[i] ?? '', 'ink', 'start', 14),
      ]),
    ),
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
}
