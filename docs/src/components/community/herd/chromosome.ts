import { zeroToOne } from '../../shared/numbers.ts'
import type { Point } from './snacks.ts'

const ROWS = 46
const COUNT = 700
const MIDDLE_ROW = 18
const TURNS = 2.6
const RADIUS = 0.17
const RUNGS = 18
const COILED_TURNS = 3.7
const COILED_RADIUS = 0.076
const COILED_LENGTH = 0.86
const LEAN = 0.42
const CENTROMERE = -0.14
const GAP_AT_CENTROMERE = 0.042
const GAP_AT_ENDS = 0.245
export const FINALE = 2.4
const CANVAS_SCALE = 2
const COILED_AFTER = 1.1
const SHRINKS_AFTER = 2.05
const SPARKS_LAST = 1.3

export interface Stage {
  readonly width: number
  readonly height: number
  readonly middle: Point
  readonly tall: number
}

interface Scene extends Stage {
  readonly cell: number
}

export interface Chromosome {
  readonly grow: (part: number, now?: boolean) => void
  readonly coil: () => void
  readonly showCoiled: () => void
  readonly burst: () => void
  readonly step: (dt: number) => void
}

interface Pixel {
  readonly side: number
  readonly tone: 'text' | 'warn' | 'accent'
  readonly along: number
  readonly across: number
  readonly dice: readonly [number, number, number]
  joined: number
}

const nothing = (): void => undefined
const ease = (t: number): number => t * t * (3 - 2 * t)
const mix = (from: number, to: number, part: number): number => from + (to - from) * part

function toneOf(across: number, row: number): Pixel['tone'] {
  if (Math.abs(across) === 1) {
    return across > 0 ? 'accent' : 'warn'
  }
  return Math.abs(row - MIDDLE_ROW) % 12 > 7 ? 'warn' : 'text'
}

const acrossOf = (i: number, chance: number): number => {
  if (i % 3 === 0) {
    return chance * 1.8 - 0.9
  }
  return i % 2 === 0 ? -1 : 1
}

function pixels(): Pixel[] {
  return Array.from({ length: COUNT }, (_, i) => {
    const dice = [Math.random(), Math.random(), Math.random()] as const
    const row = Math.floor((i / COUNT) * ROWS)
    const across = acrossOf(i, dice[0])
    const along = (i / COUNT) * 2 - 1
    return {
      side: i % 4 < 2 ? 1 : -1,
      tone: toneOf(across, row),
      along: i % 3 === 0 ? Math.round((along * RUNGS) / 2) / (RUNGS / 2) : along,
      across,
      dice,
      joined: 0,
    }
  })
}

function place({ along, across, side }: Pixel, turn: number, coil: number): Point & { depth: number } {
  const wound = ease(zeroToOne(coil * 1.3 - 0.3))
  const apart = ease(zeroToOne(coil * 1.3)) * side
  const angle = along * mix(TURNS, COILED_TURNS, wound) * Math.PI + turn
  const away = along - CENTROMERE
  const slim = COILED_RADIUS * Math.min(1, 0.5 + Math.abs(away) * 2.5) * Math.sqrt(1.02 - along ** 8)
  const off = Math.cos(angle) * across * mix(RADIUS, slim, ease(zeroToOne(coil * 1.4)))
  const lean = apart * Math.sign(away) * LEAN
  return {
    x: apart * (GAP_AT_CENTROMERE + GAP_AT_ENDS * Math.abs(away) ** 1.15) + off * Math.cos(lean),
    y: (along * mix(1, COILED_LENGTH, wound)) / 2 - off * Math.sin(lean),
    depth: Math.sin(angle) * across,
  }
}

const advance = (clock: number | undefined, dt: number, end = Infinity): number | undefined =>
  clock === undefined || clock + dt >= end ? undefined : clock + dt

const beat = (clock: number): number => {
  if (clock < COILED_AFTER) {
    return 1
  }
  if (clock < SHRINKS_AFTER) {
    const part = (clock - COILED_AFTER) / (SHRINKS_AFTER - COILED_AFTER)
    return 1 + 0.06 * part + 0.08 * Math.abs(Math.sin(part * Math.PI * 2))
  }
  return mix(1.06, 0.06, zeroToOne((clock - SHRINKS_AFTER) / (FINALE - SHRINKS_AFTER)) ** 2)
}

interface Inks extends Record<Pixel['tone'], string> {
  readonly ground: string
}

const NO_INKS: Inks = { text: '', warn: '', accent: '', ground: '' }

function inksOf(canvas: HTMLCanvasElement): Inks {
  const style = getComputedStyle(canvas)
  const value = (name: string): string => style.getPropertyValue(name).trim()
  return {
    text: value('--cb-colors-text'),
    warn: value('--cb-colors-warn'),
    accent: value('--cb-colors-accent'),
    ground: value('--cb-colors-bg-2'),
  }
}

interface Paint {
  readonly brush: CanvasRenderingContext2D
  readonly inks: Inks
  readonly scene: Scene
}

function sceneOn(stage: Stage): Scene {
  const cell = CANVAS_SCALE * Math.max(2, Math.round(stage.tall / ROWS / CANVAS_SCALE))
  const { x, y } = stage.middle
  return { ...stage, cell, middle: { x: Math.round(x / cell) * cell, y: Math.round(y / cell) * cell } }
}

function clearCanvas(brush: CanvasRenderingContext2D, { width, height }: Stage): void {
  const { canvas } = brush
  const [wide, high] = [Math.ceil(width / CANVAS_SCALE), Math.ceil(height / CANVAS_SCALE)]
  const hasNewSize = canvas.width !== wide || canvas.height !== high
  if (hasNewSize) {
    canvas.width = wide
    canvas.height = high
    canvas.style.width = `${String(wide * CANVAS_SCALE)}px`
    canvas.style.height = `${String(high * CANVAS_SCALE)}px`
  }
  brush.setTransform(1 / CANVAS_SCALE, 0, 0, 1 / CANVAS_SCALE, 0, 0)
  brush.clearRect(0, 0, wide * CANVAS_SCALE, high * CANVAS_SCALE)
}

function paintSquare({ brush, scene: { cell } }: Paint, { x, y }: Point, side: number): void {
  brush.fillRect(Math.round(x / cell) * cell, Math.round(y / cell) * cell, side, side)
}

function paintGlow({ brush, inks, scene }: Paint, strength: number): void {
  if (strength <= 0) {
    return
  }
  const { width, height, middle, tall } = scene
  brush.globalAlpha = 0.72 * strength
  brush.fillStyle = inks.ground
  brush.fillRect(0, 0, width, height)
  const reach = tall * 0.75
  const glow = brush.createRadialGradient(middle.x, middle.y, 0, middle.x, middle.y, reach)
  glow.addColorStop(0, inks.accent)
  const invisibleAccent = /^#[\da-f]{6}$/iu.test(inks.accent) ? `${inks.accent}00` : 'transparent'
  glow.addColorStop(1, invisibleAccent)
  brush.globalAlpha = 0.34 * strength
  brush.fillStyle = glow
  brush.fillRect(middle.x - reach, middle.y - reach, reach * 2, reach * 2)
}

interface Helix {
  readonly pixels: readonly Pixel[]
  readonly turn: number
  readonly coil: number
  readonly size: number
}

function paintHelix(paint: Paint, { pixels: all, turn, coil, size }: Helix): void {
  const { brush, inks, scene } = paint
  const { middle, tall, width, cell } = scene
  const placed = all.filter((p) => p.joined > 0.01).map((p) => ({ p, to: place(p, turn, coil) }))
  for (const { p, to } of placed.toSorted((a, b) => a.to.depth - b.to.depth)) {
    const near = (to.depth + 1) / 2
    const joined = ease(p.joined)
    const start = { x: p.dice[0] * width, y: -40 - p.dice[1] * 160 }
    const end = { x: middle.x + to.x * tall * size, y: middle.y + to.y * tall * size }
    brush.globalAlpha = zeroToOne(p.joined * 2) * mix(0.35, 1, near)
    brush.fillStyle = inks[p.tone]
    paintSquare(paint, { x: mix(start.x, end.x, joined), y: mix(start.y, end.y, joined) }, cell * mix(0.7, 1, near))
  }
}

function paintRing(paint: Paint, clock: number): void {
  const { brush, inks, scene } = paint
  const { middle, width, height, cell } = scene
  const SQUARES = 160
  const radius = Math.max(width, height) * 0.75 * ease(zeroToOne(clock / 0.9))
  brush.globalAlpha = (1 - clock / SPARKS_LAST) * 0.8
  brush.fillStyle = inks.accent
  for (let i = 0; i < SQUARES; i += 1) {
    const angle = (i / SQUARES) * Math.PI * 2
    const at = { x: middle.x + Math.cos(angle) * radius, y: middle.y + Math.sin(angle) * radius * 0.55 }
    paintSquare(paint, at, cell)
  }
}

function paintSparks(paint: Paint, all: readonly Pixel[], clock: number): void {
  const { brush, inks, scene } = paint
  const { middle, tall, cell } = scene
  const left = 1 - clock / SPARKS_LAST
  const fallen = 240 * clock * clock
  brush.globalAlpha = zeroToOne(left * 1.6)
  for (const { dice, tone } of all) {
    const [direction, distance, chance] = dice
    const angle = direction * Math.PI * 2
    const reach = (0.25 + distance) * tall * 1.6 * (1 - left ** 2)
    const at = { x: middle.x + Math.cos(angle) * reach, y: middle.y + Math.sin(angle) * reach * 0.8 + fallen }
    brush.fillStyle = inks[chance > 0.66 ? 'accent' : tone]
    paintSquare(paint, at, cell * (0.5 + chance * 0.6))
  }
}

export function startChromosome(canvas: HTMLCanvasElement, stage: () => Stage): Chromosome {
  const brush = canvas.getContext('2d')
  if (!brush) {
    return { grow: nothing, coil: nothing, showCoiled: nothing, burst: nothing, step: nothing }
  }
  const all = pixels()
  let inks = NO_INKS
  let growTo = 0
  let grown = 0
  let turn = 0
  let coilClock: number | undefined
  let sparkClock: number | undefined
  let isBlank = true

  const joinAll = (joinedAt: (pixel: Pixel) => number): void => {
    for (const pixel of all) {
      pixel.joined = joinedAt(pixel)
    }
  }
  const paint = (): void => {
    const scene = sceneOn(stage())
    if (isBlank) {
      inks = inksOf(canvas)
    }
    clearCanvas(brush, scene)
    const on = { brush, inks, scene }
    if (sparkClock !== undefined) {
      paintGlow(on, (1 - sparkClock / SPARKS_LAST) ** 3)
      paintRing(on, sparkClock)
      paintSparks(on, all, sparkClock)
    } else if (grown > 0) {
      const clock = coilClock ?? 0
      paintGlow(on, coilClock === undefined ? grown : 1)
      paintHelix(on, { pixels: all, turn, coil: zeroToOne(clock / COILED_AFTER), size: beat(clock) })
    }
    isBlank = grown <= 0 && sparkClock === undefined
  }
  const spin = (dt: number): void => {
    turn += dt * (coilClock === undefined ? 1.6 + 5 * grown : mix(9, 3.5, zeroToOne(coilClock / COILED_AFTER)))
  }
  const gather = (dt: number): void => {
    const swift = coilClock === undefined ? 3.5 : 9
    joinAll(({ along, joined, dice }) => {
      const joins = grown > 0 && Math.abs(along) <= grown + 0.04
      return zeroToOne(joined + (joins ? swift : -swift) * dt * (0.5 + dice[1]))
    })
  }

  return {
    grow: (to, now = false) => {
      growTo = zeroToOne(to)
      if (now) {
        grown = growTo
        joinAll(({ along }) => (Math.abs(along) <= grown ? Math.ceil(grown) : 0))
        paint()
      }
    },
    coil: () => {
      growTo = 1
      coilClock = 0
    },
    showCoiled: () => {
      growTo = 1
      grown = 1
      joinAll(() => 1)
      coilClock = COILED_AFTER
      paint()
      coilClock = undefined
    },
    burst: () => {
      coilClock = undefined
      growTo = 0
      grown = 0
      joinAll(() => 0)
      sparkClock = 0
    },
    step: (dt) => {
      if (isBlank && growTo === 0 && sparkClock === undefined) {
        return
      }
      grown += (growTo - grown) * Math.min(1, dt * 7)
      grown = growTo === 0 && grown < 0.01 ? 0 : grown
      spin(dt)
      gather(dt)
      coilClock = advance(coilClock, dt)
      sparkClock = advance(sparkClock, dt, SPARKS_LAST)
      paint()
    },
  }
}
