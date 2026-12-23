// Colour maths for checks/cvd.mts: token resolution, WCAG contrast, colour-vision-deficiency
// simulation (Machado, Oliveira & Fernandes 2009, severity 1.0) and CIEDE2000 colour difference.
// Pure functions, unit-tested in tests/unit/colour.test.ts.

/** sRGB channels 0-1 and alpha 0-1. */
export interface Rgba {
  r: number
  g: number
  b: number
  a: number
}

export type Deficiency = 'protanopia' | 'deuteranopia' | 'tritanopia'
type Matrix = readonly [readonly number[], readonly number[], readonly number[]]

/** Machado et al. 2009, severity 1.0, applied to linear RGB. */
const MACHADO: Record<Deficiency, Matrix> = {
  protanopia: [
    [0.152286, 1.052583, -0.204868],
    [0.114503, 0.786281, 0.099216],
    [-0.003882, -0.048116, 1.051998],
  ],
  deuteranopia: [
    [0.367322, 0.860646, -0.227968],
    [0.280085, 0.672501, 0.047413],
    [-0.01182, 0.04294, 0.968881],
  ],
  tritanopia: [
    [1.255528, -0.076749, -0.178779],
    [-0.078411, 0.930809, 0.147602],
    [0.004733, 0.691367, 0.3039],
  ],
}

export function parseHex(hex: string): Rgba {
  let h = hex.replace(/^#/u, '')
  if (h.length === 3 || h.length === 4) {
    h = h.replaceAll(/./gu, '$&$&')
  }
  if (!/^(?:[\da-f]{6}|[\da-f]{8})$/iu.test(h)) {
    throw new Error(`Not a hex colour: ${hex}`)
  }
  const n = (i: number): number => Number.parseInt(h.slice(i, i + 2), 16) / 255
  return { r: n(0), g: n(2), b: n(4), a: h.length === 8 ? n(6) : 1 }
}

export const toHex = ({ r, g, b }: Rgba): string =>
  `#${[r, g, b]
    .map((v) =>
      Math.round(Math.min(1, Math.max(0, v)) * 255)
        .toString(16)
        .padStart(2, '0'),
    )
    .join('')}`

const NAMED: Record<string, string> = { white: '#ffffff', black: '#000000' }

/** CSS color-mix in srgb: premultiplied interpolation, p is the weight of a. */
export function mixSrgb(a: Rgba, b: Rgba, p: number): Rgba {
  const alpha = a.a * p + b.a * (1 - p)
  if (alpha === 0) {
    return { r: 0, g: 0, b: 0, a: 0 }
  }
  const ch = (x: number, y: number): number => (x * a.a * p + y * b.a * (1 - p)) / alpha
  return { r: ch(a.r, b.r), g: ch(a.g, b.g), b: ch(a.b, b.b), a: alpha }
}

function parseVar(name: string, vars: ReadonlyMap<string, string>, seen: readonly string[]): Rgba {
  if (seen.includes(name)) {
    throw new Error(`Circular token: ${[...seen, name].join(' -> ')}`)
  }
  const value = vars.get(name)
  if (value === undefined) {
    throw new Error(`Undefined token ${name}`)
  }
  // oxlint-disable-next-line no-use-before-define -- mutual recursion: a var() value is parsed again
  return parseValue(value.trim(), vars, [...seen, name])
}

/** transparent, #hex or a named colour; undefined for anything else. */
function parseLiteral(v: string): Rgba | undefined {
  if (v === 'transparent') {
    return { r: 0, g: 0, b: 0, a: 0 }
  }
  const hex = v.startsWith('#') ? v : NAMED[v]
  return hex === undefined ? undefined : parseHex(hex)
}

function parseValue(v: string, vars: ReadonlyMap<string, string>, seen: readonly string[]): Rgba {
  const [, name] = /^var\(\s*(--[\w-]+)\s*\)$/u.exec(v) ?? []
  if (name) {
    return parseVar(name, vars, seen)
  }
  const literal = parseLiteral(v)
  if (literal) {
    return literal
  }
  const mix = /^color-mix\(\s*in srgb\s*,\s*(.+?)\s+([\d.]+)%\s*,\s*(.+?)(?:\s+([\d.]+)%)?\s*\)$/u.exec(v)
  if (mix?.[1] && mix[2] && mix[3]) {
    const p = Number(mix[2]) / 100
    return mixSrgb(parseValue(mix[1], vars, seen), parseValue(mix[3], vars, seen), p)
  }
  throw new Error(`Unsupported colour value "${v}" (${seen.join(' -> ')})`)
}

/**
 * Resolves a custom property to a colour. Understands hex, white/black, transparent, var() chains and
 * color-mix(in srgb, A p%, B) (B may be transparent), which is everything tokens.css uses for colour.
 */
export function resolveColour(name: string, vars: ReadonlyMap<string, string>): Rgba {
  return parseValue(`var(${name})`, vars, [])
}

/** A translucent colour painted over an opaque one. */
export function over(top: Rgba, bottom: Rgba): Rgba {
  const ch = (x: number, y: number): number => x * top.a + y * (1 - top.a)
  return { r: ch(top.r, bottom.r), g: ch(top.g, bottom.g), b: ch(top.b, bottom.b), a: 1 }
}

const toLinear = (c: number): number => (c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4)
const fromLinear = (c: number): number => (c <= 0.0031308 ? 12.92 * c : 1.055 * c ** (1 / 2.4) - 0.055)

function luminance({ r, g, b }: Rgba): number {
  return 0.2126 * toLinear(r) + 0.7152 * toLinear(g) + 0.0722 * toLinear(b)
}

/** WCAG 2.x contrast ratio of two opaque colours. */
export function contrast(a: Rgba, b: Rgba): number {
  const [hi, lo] = [luminance(a), luminance(b)].toSorted((x, y) => y - x) as [number, number]
  return (hi + 0.05) / (lo + 0.05)
}

/** How an opaque colour looks with the given colour-vision deficiency. */
export function simulate(c: Rgba, deficiency: Deficiency): Rgba {
  const m = MACHADO[deficiency]
  const lin = [toLinear(c.r), toLinear(c.g), toLinear(c.b)]
  const row = (i: 0 | 1 | 2): number => {
    const v = m[i].reduce((sum, k, j) => sum + k * (lin[j] ?? 0), 0)
    return fromLinear(Math.min(1, Math.max(0, v)))
  }
  return { r: row(0), g: row(1), b: row(2), a: c.a }
}

/** CIE L*a*b*'s lightness curve. */
const labF = (t: number): number => (t > 216 / 24_389 ? Math.cbrt(t) : ((24_389 / 27) * t + 16) / 116)

/** CIE L*a*b* (D65) of an opaque sRGB colour. */
export function toLab(c: Rgba): [number, number, number] {
  const [r, g, b] = [toLinear(c.r), toLinear(c.g), toLinear(c.b)]
  const x = (0.4124564 * r + 0.3575761 * g + 0.1804375 * b) / 0.95047
  const y = 0.2126729 * r + 0.7151522 * g + 0.072175 * b
  const z = (0.0193339 * r + 0.119192 * g + 0.9503041 * b) / 1.08883
  return [116 * labF(y) - 16, 500 * (labF(x) - labF(y)), 200 * (labF(y) - labF(z))]
}

/** CIEDE2000 colour difference (Sharma, Wu & Dalal 2005), kL = kC = kH = 1. */
export function deltaE2000(lab1: readonly number[], lab2: readonly number[]): number {
  const [L1 = 0, a1 = 0, b1 = 0] = lab1
  const [L2 = 0, a2 = 0, b2 = 0] = lab2
  const rad = Math.PI / 180
  const C1 = Math.hypot(a1, b1)
  const C2 = Math.hypot(a2, b2)
  const Cbar7 = ((C1 + C2) / 2) ** 7
  const G = 0.5 * (1 - Math.sqrt(Cbar7 / (Cbar7 + 25 ** 7)))
  const a1p = (1 + G) * a1
  const a2p = (1 + G) * a2
  const C1p = Math.hypot(a1p, b1)
  const C2p = Math.hypot(a2p, b2)
  const hue = (b: number, a: number): number => (b === 0 && a === 0 ? 0 : (Math.atan2(b, a) / rad + 360) % 360)
  const h1p = hue(b1, a1p)
  const h2p = hue(b2, a2p)
  const dLp = L2 - L1
  const dCp = C2p - C1p
  let dhp = 0
  if (C1p * C2p !== 0) {
    dhp = h2p - h1p
    if (dhp > 180) {
      dhp -= 360
    } else if (dhp < -180) {
      dhp += 360
    }
  }
  const dHp = 2 * Math.sqrt(C1p * C2p) * Math.sin((dhp / 2) * rad)
  const Lbp = (L1 + L2) / 2
  const Cbp = (C1p + C2p) / 2
  let hbp = h1p + h2p
  if (C1p * C2p !== 0) {
    if (Math.abs(h1p - h2p) <= 180) {
      hbp /= 2
    } else {
      hbp = h1p + h2p < 360 ? (hbp + 360) / 2 : (hbp - 360) / 2
    }
  }
  const T =
    1 -
    0.17 * Math.cos((hbp - 30) * rad) +
    0.24 * Math.cos(2 * hbp * rad) +
    0.32 * Math.cos((3 * hbp + 6) * rad) -
    0.2 * Math.cos((4 * hbp - 63) * rad)
  const dTheta = 30 * Math.exp(-(((hbp - 275) / 25) ** 2))
  const Cbp7 = Cbp ** 7
  const Rc = 2 * Math.sqrt(Cbp7 / (Cbp7 + 25 ** 7))
  const Sl = 1 + (0.015 * (Lbp - 50) ** 2) / Math.sqrt(20 + (Lbp - 50) ** 2)
  const Sc = 1 + 0.045 * Cbp
  const Sh = 1 + 0.015 * Cbp * T
  const Rt = -Math.sin(2 * dTheta * rad) * Rc
  return Math.sqrt((dLp / Sl) ** 2 + (dCp / Sc) ** 2 + (dHp / Sh) ** 2 + Rt * (dCp / Sc) * (dHp / Sh))
}

const isDark = (s: string): boolean => /\.dark\b/u.test(s) && !/not\(\s*\.dark\s*\)/u.test(s)
const isRoot = (s: string): boolean => s === ':root' || s === 'html'

/** Custom properties per scheme from a flat stylesheet: `:root` first, then the scheme's own block. */
export function schemeVars(css: string): { light: Map<string, string>; dark: Map<string, string> } {
  const light = new Map<string, string>()
  const dark = new Map<string, string>()
  const blocks = [...css.replaceAll(/\/\*[\s\S]*?\*\//gu, '').matchAll(/([^{}]+)\{([^{}]*)\}/gu)].map((m) => ({
    selector: (m[1] ?? '').trim(),
    decls: [...(m[2] ?? '').matchAll(/(--[\w-]+)\s*:\s*([^;]+?)\s*(?:;|$)/gu)].map((d) => [
      d[1] ?? '',
      (d[2] ?? '').trim(),
    ]),
  }))
  // Unscoped first so scheme blocks override them, whatever order the file uses.
  for (const b of blocks.filter((x) => isRoot(x.selector))) {
    for (const [k, v] of b.decls) {
      light.set(k ?? '', v ?? '')
      dark.set(k ?? '', v ?? '')
    }
  }
  for (const b of blocks.filter((x) => !isRoot(x.selector))) {
    for (const [k, v] of b.decls) {
      ;(isDark(b.selector) ? dark : light).set(k ?? '', v ?? '')
    }
  }
  return { light, dark }
}

/** Badge elements (a class containing "badge") in an HTML text that show no text and have no aria-label. */
export function textlessBadges(html: string): string[] {
  const found = new Set<string>()
  for (const m of html.matchAll(/<(span|div|a|strong|em|mark)\b([^>]*\bclass="[^"]*badge[^"]*"[^>]*)>/giu)) {
    const tag = (m[1] ?? '').toLowerCase()
    // Inner HTML up to the matching close tag, counting nested tags of the same name.
    const re = new RegExp(`<(/?)${tag}\\b[^>]*>`, 'giu')
    const start = m.index + m[0].length
    re.lastIndex = start
    let depth = 1
    let end = html.length
    for (let t = re.exec(html); t; t = re.exec(html)) {
      depth += t[1] ? -1 : 1
      if (depth === 0) {
        end = t.index
        break
      }
    }
    const text = html
      .slice(start, end)
      .replaceAll(/<(\w+)\b[^>]*\baria-hidden="true"[^>]*>[\s\S]*?<\/\1>/giu, '')
      .replaceAll(/<[^>]+>/gu, '')
      .replaceAll(/&[#\w]+;/gu, ' ')
    if (!/[\p{L}\p{N}]/u.test(text) && !/\baria-label="[^"]+"/iu.test(m[2] ?? '')) {
      found.add(m[0].slice(0, 120))
    }
  }
  return [...found]
}
