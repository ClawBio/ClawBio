// The demos' pictures of genomes, tissues, cells and proteins.
import type { VNode } from 'vue'
import { h } from 'vue'
import { axes, box, clamp, dot, ease, fade, group, line, stagger, text, times, upright } from '../draw.ts'
import type { Visual } from '../draw.ts'

const under = (words: string, x = 300): VNode => text(x, 330, words, 'ink-muted', 'middle', 11)

const pileup: Visual<object> = (p, _settings, random) => [
  box(10, 10, 580, 14, 'accent', 0.6),
  text(300, 40, 'variant position', 'ink-muted', 'middle', 11),
  ...times(14, (j) => {
    const y = 56 + j * 19
    const reads: VNode[] = []
    let x = 10 + random() * 60
    while (x < 580) {
      const width = 70 + random() * 120
      const k = clamp(p * 1.4 - j / 20)
      reads.push(box(x, y, Math.min(width, 590 - x) * k, 12, 'raised'))
      if (x < 300 && x + width > 300 && j % 2 === 0) {
        reads.push(box(296, y, 8, 12, 'accent', k))
      }
      x += width + 8
    }
    return reads
  }),
  line(300, 48, 300, 330, 'line-accent'),
  fade(ease((p - 0.7) / 0.3), [
    box(380, 300, 210, 32, 'accent', 0.18),
    text(485, 321, 'Supported: 7 of 14 reads', 'ink-accent', 'middle'),
  ]),
]

const outlier: Visual<{ gene: string; z: number }> = (p, { gene, z }, random) => [
  ...axes(),
  under('Genes (blood RNA)'),
  ...times(160, (j) => dot(45 + j * 3.4, 170 + (random() - 0.5) * 90, 2.5, 'faint', stagger(p, j, 160, 0.5))),
  fade(ease((p - 0.6) / 0.4), [
    dot(400, 290, 7, 'danger'),
    text(410, 272, `${gene}  z = ${String(z)}`, 'ink-danger', 'start', 14),
  ]),
]

const manhattan: Visual<{ peaks: number[]; zoom?: boolean }> = (p, { peaks, zoom = false }, random) => {
  const chromosomes = zoom ? 1 : 22
  const width = 540 / chromosomes
  const height = (x: number, peak: boolean): number => {
    if (zoom && Math.abs(x - 300) < 60) {
      return 260 - Math.abs(x - 300) * 3.6 + random() * 20
    }
    return peak && random() < 0.5 ? 120 + random() * 130 : random() * 65
  }
  return [
    ...axes(),
    line(40, 90, 590, 90, 'line-threshold'),
    text(588, 84, '5e-8', 'ink-muted', 'end', 10),
    ...times(chromosomes, (c) =>
      times(zoom ? 160 : 24, () => {
        const x = 45 + (c + random()) * width
        const top = height(x, !zoom && peaks.includes(c + 1))
        const k = clamp(p * 1.3 - (x - 40) / 550)
        return dot(x, 300 - top * k, 2.4, c % 2 === 0 ? 'accent' : 'accent-dim', k > 0 ? 0.9 : 0)
      }),
    ),
    text(300, 326, zoom ? 'position in window' : 'chromosomes 1 to 22', 'ink-muted', 'middle', 11),
  ]
}

const POSTERIORS = [0.02, 0.04, 0.71, 0.12, 0.05, 0.03, 0.02, 0.01]

const pip: Visual<object> = (p) => [
  text(10, 22, 'Posterior inclusion probability', 'ink-muted', 'start', 12),
  ...POSTERIORS.flatMap((value, i) => {
    const height = value * 260 * stagger(p, i, POSTERIORS.length)
    const x = 40 + i * 68
    const lead = value > 0.5
    return [
      box(x, 300 - height, 46, height, lead ? 'accent' : 'accent-dim'),
      text(x + 23, 322, `rs${String(1000 + i * 37)}`, 'ink-muted', 'middle', 10),
      text(x + 23, 290 - height, lead ? value.toFixed(2) : '', 'ink', 'middle'),
    ]
  }),
  fade(ease((p - 0.7) / 0.3), [
    box(300, 30, 280, 30, 'accent', 0.15),
    text(440, 50, '95% credible set: 3 variants', 'ink-accent', 'middle', 12),
  ]),
]

const mr: Visual<object> = (p, _settings, random) => {
  const k = ease((p - 0.5) / 0.5)
  return [
    ...axes(),
    under('Effect on LDL'),
    upright('Effect on CAD'),
    ...times(30, (j) => {
      const x = 60 + random() * 480
      return dot(x, 300 - (x - 40) * 0.45 + (random() - 0.5) * 40, 4, 'accent', stagger(p, j, 30, 0.5))
    }),
    line(40, 300, 40 + 520 * k, 300 - 234 * k, 'line-accent', 2.5),
    fade(k, [
      text(560, 40, 'IVW OR 1.62 per mmol/L', 'ink-accent', 'end'),
      text(560, 60, 'Egger, median, mode agree', 'ink-muted', 'end', 12),
    ]),
  ]
}

/** The usual colours of linkage with the lead variant, strongest first. */
function linkage(r2: number): string {
  const steps: readonly (readonly [number, string])[] = [
    [0.8, 'danger'],
    [0.6, 'warn'],
    [0.4, 'accent'],
    [0.2, 'accent-dim'],
  ]
  return steps.find(([least]) => r2 > least)?.[1] ?? 'faint'
}

const ld: Visual<object> = (p, _settings, random) => [
  ...axes(),
  under('position'),
  upright('r²'),
  ...times(120, (j) => {
    const x = 50 + j * 4.5
    const r2 = clamp(1 - Math.abs(x - 320) / 220 + (random() - 0.5) * 0.4)
    const k = stagger(p, j, 120, 0.5)
    return dot(x, 300 - r2 * 260 * k, 3, linkage(r2), k)
  }),
  fade(ease((p - 0.6) / 0.4), [
    dot(320, 40, 7, 'lead'),
    box(338, 26, 74, 22, 'surface'),
    text(375, 42, 'lead SNP', 'ink', 'middle', 12),
  ]),
]

/** One of the two signals beside each other: `words`, `y` down, its peak `tall`. */
const locusPanel = (p: number, random: () => number, y: number, words: string, tall: number): VNode[] => [
  box(360, y, 230, 130, 'surface'),
  text(370, y + 20, words, 'ink-muted', 'start', 11),
  ...times(60, (j) => {
    const x = 365 + j * 3.7
    const height = Math.max(0, 90 - Math.abs(x - 475) * 1.1) * ease(p) * tall + random() * 10
    return dot(x, y + 125 - height, 2, 'accent')
  }),
]

const locus: Visual<object> = (p, _settings, random) => [
  ...axes(40, 300, 330),
  under('eQTL −log10 p', 185),
  upright('GWAS'),
  ...times(80, (j) => {
    const t = random()
    const x = 45 + t * 270 + (random() - 0.5) * 30
    return dot(x, 300 - t * 260 + (random() - 0.5) * 30, 3, linkage(t), stagger(p, j, 80, 0.5))
  }),
  ...locusPanel(p, random, 20, 'GWAS', 1),
  ...locusPanel(p, random, 170, 'eQTL', 0.9),
  fade(ease((p - 0.7) / 0.3), [text(185, 40, 'Shared signal', 'ink-accent', 'middle', 14)]),
]

const stretchTone = (kind: string): string => (kind === 'd' || kind === 'b' ? 'warn' : 'accent')

/** Stretches of a genome: `[from, to, kind]`, on a line `len` long. */
const tracks: Visual<{
  len: number
  feats: [number, number, string][]
  labels: string[]
  splice?: boolean
  dots?: boolean
}> = (p, { len, feats, labels, splice = false, dots = false }) => {
  const at = (v: number): number => 20 + (v / len) * 560
  const second = dots ? 'accent' : 'warn'
  return [
    line(20, 170, 20 + 560 * ease(p), 170, 'line', 3),
    ...feats.flatMap(([from, to, kind], i) => {
      const k = stagger(p, i, feats.length)
      return [
        box(at(from), 150, (at(to) - at(from)) * k, 40, stretchTone(kind), kind === 'r' ? 0.3 : 1),
        ...(splice && k > 0.9 ? [from, to].map((v) => line(at(v), 130, at(v), 210, 'line-threshold', 2)) : []),
      ]
    }),
    ...times(dots ? 24 : 0, (j) => {
      const v = 4 + j * 4
      const inside = feats.some(([from, to]) => v >= from && v <= to)
      return dot(at(v), 120, 4, inside ? 'accent' : 'faint', clamp(p * 1.4 - j / 24))
    }),
    ...labels.flatMap((words, i) => [
      box(20 + i * 200, 280, 14, 14, i === 0 ? 'accent' : second, dots && i === 0 ? 0.3 : 1),
      text(40 + i * 200, 292, words, 'ink-muted', 'start', 12),
    ]),
  ]
}

const tissue: Visual<{ labels: string[] }> = (p, { labels }) => [
  ...times(34 * 20, (n) => {
    const [i, j] = [Math.floor(n / 20), n % 20]
    const x = 40 + i * 16 + (j % 2) * 8
    const y = 14 + j * 16
    const away = ((x - 300) / 250) ** 2 + ((y - 170) / 150) ** 2
    if (away > 1) {
      return []
    }
    const outer = (x < 300 ? [1, 2] : [3, 1])[y < 170 ? 0 : 1] ?? 1
    return dot(x, y, 6, group(away < 0.25 ? 0 : outer), clamp(p * 1.5 - away) * 0.9)
  }),
  ...labels.flatMap((words, i) => [
    dot(490, 240 + i * 22, 6, group(i)),
    text(502, 245 + i * 22, words, 'ink', 'start', 12),
  ]),
]

const EXPRESSION = [0.82, 0.31, 0.55, 0.67]

const he: Visual<{ genes: string[] }> = (p, { genes }, random) => [
  box(20, 20, 260, 260, 'stain'),
  ...times(140, () => dot(28 + random() * 244, 28 + random() * 244, 2 + random() * 4, 'nucleus', 0.8)),
  line(280, 150, 312, 150, 'line-accent', 2),
  ...genes.map((words, i) => {
    const k = stagger(p, i, genes.length)
    const value = EXPRESSION[i % EXPRESSION.length] ?? 0
    const y = 40 + i * 62
    return fade(k, [
      text(320, y, words, 'ink', 'start', 14),
      box(320, y + 10, 260, 12, 'surface'),
      box(320, y + 10, 260 * value * k, 12, 'accent'),
      text(586, y, (value * 6).toFixed(1), 'ink-muted', 'end', 11),
    ])
  }),
]

const cells: Visual<object> = (p, _settings, random) => {
  const found = Array.from({ length: 42 }, (_, j) => stagger(p, j, 42, 0.5) > 0.5)
  return [
    box(20, 20, 300, 300, 'surface'),
    ...found.flatMap((outlined) => {
      const [cx, cy, rx] = [40 + random() * 260, 40 + random() * 260, 7 + random() * 9]
      const ry = rx * (0.7 + random() * 0.3)
      return [
        h('ellipse', { cx, cy, rx, ry, class: 'accent-dim', opacity: 0.85 }),
        h('ellipse', { cx, cy, rx: rx + 2, ry: ry + 2, class: 'ring-accent', opacity: outlined ? 1 : 0 }),
      ]
    }),
    text(350, 80, 'Cells found', 'ink-muted'),
    text(350, 120, String(found.filter(Boolean).length), 'ink', 'start', 36),
    text(350, 170, 'Mean area 182 µm²', 'ink-muted'),
    text(350, 195, 'Mean circularity 0.84', 'ink-muted'),
  ]
}

const CONFIDENCE = [
  ['pLDDT > 90', 'accent'],
  ['70 to 90', 'warn'],
  ['< 70', 'danger'],
] as const

const foldAt = (j: number): readonly [number, number] => {
  const t = (j / 220) * 2 * Math.PI
  return [
    290 + 170 * Math.sin(t * 2.1 + 0.3) + 38 * Math.sin(t * 13),
    165 + 105 * Math.sin(t * 3.2 + 1) + 30 * Math.cos(t * 11),
  ]
}

const foldTone = (j: number): string => {
  if (j % 60 < 8) {
    return 'line-danger'
  }
  return j % 45 < 9 ? 'line-warn' : 'line-accent'
}

const structure: Visual<object> = (p) => [
  ...times(Math.floor(220 * ease(p)), (j) => {
    const [[x1, y1], [x2, y2]] = [foldAt(j), foldAt(j + 1)]
    return line(x1, y1, x2, y2, foldTone(j), 7)
  }),
  ...CONFIDENCE.flatMap(([words, colour], i) => [
    box(500, 268 + i * 20, 14, 10, colour),
    text(520, 277 + i * 20, words, 'ink-muted', 'start', 11),
  ]),
]

export const GENOME = { pileup, outlier, manhattan, pip, mr, ld, locus, tracks, tissue, he, cells, structure }
