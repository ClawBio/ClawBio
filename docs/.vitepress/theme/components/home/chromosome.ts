// What fast snack drops build in the middle of the herd's pen (herd.ts), on a canvas over it. Pixels
// rain from the sky into a turning double helix, longer and faster with every drop. A finished one
// copies itself, and the two, held at the waist, swing apart and coil up tight into a chromosome's X.
// It beats, shrinks to a point and bursts. Every step is drawn with the same pixels on the same grid.
import type { Point } from './snacks.ts'

/** The rows of pixels in the helix, and the one that its bands are counted from. */
const ROWS = 46
const COUNT = 700
const WAIST = 18
/** Half turns of the helix from its middle to an end, its radius as a part of its height, and its rungs. */
const TURNS = 2.6
const RADIUS = 0.17
const RUNGS = 18
/** The same for the two thin helices of the X, and its height as a part of the first helix's. */
const TIGHT = 3.7
const SLIM = 0.076
const SHORT = 0.86
/** Where the X's waist is (-1 to 1), and how far out its arms reach there and per step away from it. */
const PINCH = -0.14
const HELD = 0.042
const SPREAD = 0.245
/** The seconds from a finished helix to the burst: it coils, beats, and shrinks from `SHRINK` on. */
export const FINALE = 2.4
/** The canvas has one pixel for this many of the page's, each way: a quarter of the painting. */
const COARSE = 2
const COILED = 1.1
const SHRINK = 2.05
/** Seconds the sparks fly. */
const SPARKS = 1.3

export interface Stage {
  readonly width: number
  readonly height: number
  readonly middle: Point
  /** The chromosome's height. */
  readonly tall: number
}

interface Scene extends Stage {
  /** The side of a pixel. */
  readonly cell: number
}

export interface Chromosome {
  /** How much of the helix there is, 0 to 1; it gets there over the next steps, or `now`. */
  readonly grow: (part: number, now?: boolean) => void
  /** Coils the helix up, `now` or over the next steps. */
  readonly coil: (now?: boolean) => void
  readonly burst: () => void
  readonly step: (dt: number) => void
}

interface Pixel {
  /** The arm pair of the X that it goes to: -1 is the left one, 1 the right one. */
  readonly side: number
  readonly tone: 'text' | 'warn' | 'accent'
  /** Its place in the helix: how far along (-1 to 1), and how far across, -1 and 1 being the strands. */
  readonly along: number
  readonly across: number
  /** Three random numbers from 0 to 1, for where it falls from and how it flies off. */
  readonly dice: readonly [number, number, number]
  /** How much it has joined the helix, 0 to 1. */
  joined: number
}

const nothing = (): void => undefined
const ease = (t: number): number => t * t * (3 - 2 * t)
const mix = (from: number, to: number, part: number): number => from + (to - from) * part
const within = (value: number): number => Math.max(0, Math.min(1, value))

/** A strand is green or amber, and the rungs are white, with bands of amber. */
function toneOf(across: number, row: number): Pixel['tone'] {
  if (Math.abs(across) === 1) {
    return across > 0 ? 'accent' : 'warn'
  }
  return Math.abs(row - WAIST) % 12 > 7 ? 'warn' : 'text'
}

/** The strand of a pixel (-1 or 1), or its place on a rung between them, which every third one is on. */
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

/**
 * Where a pixel is from the middle, in heights of the helix, and how near it is (-1 to 1). Coiling
 * first moves the two copies apart from the waist, and then winds each thinner, tighter and shorter,
 * with a narrow waist and round ends.
 */
function place({ along, across, side }: Pixel, turn: number, coil: number): Point & { depth: number } {
  const wound = ease(within(coil * 1.3 - 0.3))
  const apart = ease(within(coil * 1.3)) * side
  const angle = along * mix(TURNS, TIGHT, wound) * Math.PI + turn
  const away = along - PINCH
  const slim = SLIM * Math.min(1, 0.5 + Math.abs(away) * 2.5) * Math.sqrt(1.02 - along ** 8)
  const off = Math.cos(angle) * across * mix(RADIUS, slim, ease(within(coil * 1.4)))
  // An arm leans, so its helix is as wide across the arm as the first one is across the page.
  const lean = apart * Math.sign(away) * 0.42
  return {
    x: apart * (HELD + SPREAD * Math.abs(away) ** 1.15) + off * Math.cos(lean),
    y: (along * mix(1, SHORT, wound)) / 2 - off * Math.sin(lean),
    depth: Math.sin(angle) * across,
  }
}

/** Seconds go by on a clock that runs, until `end`. */
const pass = (clock: number | undefined, dt: number, end = Infinity): number | undefined =>
  clock === undefined || clock + dt >= end ? undefined : clock + dt

/** The chromosome's size: it swells over two beats, and shrinks to almost nothing. */
const beat = (clock: number): number => {
  if (clock < COILED) {
    return 1
  }
  if (clock < SHRINK) {
    const part = (clock - COILED) / (SHRINK - COILED)
    return 1 + 0.06 * part + 0.08 * Math.abs(Math.sin(part * Math.PI * 2))
  }
  return mix(1.06, 0.06, within((clock - SHRINK) / (FINALE - SHRINK)) ** 2)
}

export function startChromosome(canvas: HTMLCanvasElement, stage: () => Stage): Chromosome {
  const brush = canvas.getContext('2d')
  if (!brush) {
    return { grow: nothing, coil: nothing, burst: nothing, step: nothing }
  }
  const all = pixels()
  let inks = { text: '', warn: '', accent: '', ground: '' }
  let target = 0
  let part = 0
  let turn = 0
  /** Seconds since the helix began to coil, or since the burst. */
  let coiling: number | undefined
  let sparks: number | undefined
  let blank = true

  const read = (): void => {
    const style = getComputedStyle(canvas)
    const value = (name: string): string => style.getPropertyValue(name).trim()
    inks = {
      text: value('--cb-text'),
      warn: value('--cb-warn'),
      accent: value('--cb-accent'),
      ground: value('--cb-bg-2'),
    }
  }
  const square = (x: number, y: number, side: number, cell: number): void => {
    // On a grid, as pixels are.
    brush.fillRect(Math.round(x / cell) * cell, Math.round(y / cell) * cell, side, side)
  }
  /** The herd steps back into the dark, and light gathers behind the chromosome. */
  const light = ({ width, height, middle, tall }: Stage, strength: number): void => {
    if (strength <= 0) {
      return
    }
    brush.globalAlpha = 0.72 * strength
    brush.fillStyle = inks.ground
    brush.fillRect(0, 0, width, height)
    const reach = tall * 0.75
    const glow = brush.createRadialGradient(middle.x, middle.y, 0, middle.x, middle.y, reach)
    glow.addColorStop(0, inks.accent)
    // The same colour without its strength: plain `transparent` is black, which greys a light page.
    glow.addColorStop(1, /^#[\da-f]{6}$/iu.test(inks.accent) ? `${inks.accent}00` : 'transparent')
    brush.globalAlpha = 0.34 * strength
    brush.fillStyle = glow
    brush.fillRect(middle.x - reach, middle.y - reach, reach * 2, reach * 2)
  }
  const paintHelix = (at: Scene): void => {
    const { middle, tall, width, cell } = at
    const coil = within((coiling ?? 0) / COILED)
    const size = beat(coiling ?? 0)
    light(at, Math.max(part, coiling === undefined ? 0 : 1))
    const placed = all.filter((p) => p.joined > 0.01).map((p) => ({ p, to: place(p, turn, coil) }))
    for (const { p, to } of placed.toSorted((a, b) => a.to.depth - b.to.depth)) {
      const near = (to.depth + 1) / 2
      const joined = ease(p.joined)
      brush.globalAlpha = within(p.joined * 2) * mix(0.35, 1, near)
      brush.fillStyle = inks[p.tone]
      square(
        mix(p.dice[0] * width, middle.x + to.x * tall * size, joined),
        mix(-40 - p.dice[1] * 160, middle.y + to.y * tall * size, joined),
        cell * mix(0.7, 1, near),
        cell,
      )
    }
  }
  /** A ring runs over the ground, and the pixels fly off and fall. */
  const paintSparks = (at: Scene, clock: number): void => {
    const { middle, tall, width, height, cell } = at
    const left = 1 - clock / SPARKS
    light(at, left ** 3)
    const ring = Math.max(width, height) * 0.75 * ease(within(clock / 0.9))
    brush.globalAlpha = left * 0.8
    brush.fillStyle = inks.accent
    for (let i = 0; i < 160; i += 1) {
      const angle = (i / 160) * Math.PI * 2
      square(middle.x + Math.cos(angle) * ring, middle.y + Math.sin(angle) * ring * 0.55, cell, cell)
    }
    for (const p of all) {
      const angle = p.dice[0] * Math.PI * 2
      const reach = (0.25 + p.dice[1]) * tall * 1.6 * (1 - (1 - clock / SPARKS) ** 2)
      brush.globalAlpha = within(left * 1.6)
      brush.fillStyle = inks[p.dice[2] > 0.66 ? 'accent' : p.tone]
      square(
        middle.x + Math.cos(angle) * reach,
        middle.y + Math.sin(angle) * reach * 0.8 + 240 * clock * clock,
        cell * (0.5 + p.dice[2] * 0.6),
        cell,
      )
    }
  }
  const paint = (): void => {
    const seen = stage()
    const cell = COARSE * Math.max(2, Math.round(seen.tall / ROWS / COARSE))
    const { x, y } = seen.middle
    // On the grid, as every pixel is.
    const at = { ...seen, cell, middle: { x: Math.round(x / cell) * cell, y: Math.round(y / cell) * cell } }
    if (blank) {
      read()
    }
    const [wide, high] = [Math.ceil(at.width / COARSE), Math.ceil(at.height / COARSE)]
    if (canvas.width !== wide || canvas.height !== high) {
      // A new size gives the canvas new memory, so it is set only when it changes.
      canvas.width = wide
      canvas.height = high
      canvas.style.width = `${String(wide * COARSE)}px`
      canvas.style.height = `${String(high * COARSE)}px`
    }
    brush.setTransform(1 / COARSE, 0, 0, 1 / COARSE, 0, 0)
    brush.clearRect(0, 0, wide * COARSE, high * COARSE)
    if (sparks !== undefined) {
      paintSparks(at, sparks)
    } else if (part > 0) {
      paintHelix(at)
    }
    blank = part <= 0 && sparks === undefined
  }

  const spin = (dt: number): void => {
    // It winds fast, and turns slowly once it is wound, so that the strands can be seen.
    turn += dt * (coiling === undefined ? 1.6 + 5 * part : mix(9, 3.5, within(coiling / COILED)))
  }
  /** The pixels that the helix has grown to join it, and the others leave. */
  const gather = (dt: number): void => {
    const swift = coiling === undefined ? 3.5 : 9
    for (const p of all) {
      const joins = part > 0 && Math.abs(p.along) <= part + 0.04
      p.joined = within(p.joined + (joins ? swift : -swift) * dt * (0.5 + p.dice[1]))
    }
  }

  return {
    grow: (to, now = false) => {
      target = within(to)
      if (now) {
        part = target
        for (const p of all) {
          p.joined = Math.abs(p.along) <= part ? Math.ceil(part) : 0
        }
        paint()
      }
    },
    coil: (now = false) => {
      target = 1
      coiling = now ? COILED : 0
      if (now) {
        part = 1
        for (const p of all) {
          p.joined = 1
        }
        paint()
        coiling = undefined
      }
    },
    burst: () => {
      coiling = undefined
      target = 0
      part = 0
      for (const p of all) {
        p.joined = 0
      }
      sparks = 0
    },
    step: (dt) => {
      if (blank && target === 0 && sparks === undefined) {
        return
      }
      part += (target - part) * Math.min(1, dt * 7)
      part = target === 0 && part < 0.01 ? 0 : part
      spin(dt)
      gather(dt)
      coiling = pass(coiling, dt)
      sparks = pass(sparks, dt, SPARKS)
      paint()
    },
  }
}
