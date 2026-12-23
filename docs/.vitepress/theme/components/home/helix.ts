// The landing page's double helix, drawn in letters on a canvas: a strand in real perspective, small
// and far on the left, large and near on the right. It leaves the page by the sides only, steps back
// from the words, and opens up around the pointer. Under reduced motion it is one still picture.

import { paused } from './motion.ts'

const TAU = Math.PI * 2
/** Light to dense: a cell's letter when it is not part of a base pair. */
const RAMP = ['.', ':', '-', '=', '+', '*', '#', '%', '@']
const PAIRS = ['AT', 'CG', 'TA', 'GC']
/** The still picture's moment, in seconds. */
const STILL = 2
const FRAME_MS = 33

interface End {
  readonly x: number
  readonly y: number
  readonly r: number
}

/** A fixed set of small offsets, so the strand looks the same on every visit. */
const NOISE = Array.from({ length: 997 }, (_, i) => {
  const x = Math.sin(i * 127.1 + 3) * 43_758.5453
  return x - Math.floor(x) - 0.5
})
const noise = (i: number): number => NOISE[i % NOISE.length] ?? 0
const clamp = (x: number): number => Math.max(0, Math.min(1, x))

/** How much of the strand shows at a distance (px) from the words: none beside them, all of it further off. */
const calmAt = (distance: number): number => clamp((distance - 14) / 50)

class Helix {
  private width = 0
  private height = 0
  private cell = 12
  private cols = 0
  private rows = 0
  private light = new Float32Array(0)
  private near = new Float32Array(0)
  private calm = new Float32Array(0)
  private letters: string[] = []
  private pointer = { x: 0, y: 0, over: false, pull: 0 }
  private readonly canvas: HTMLCanvasElement
  private readonly stage: HTMLElement
  private readonly context: CanvasRenderingContext2D

  public constructor(canvas: HTMLCanvasElement, stage: HTMLElement, context: CanvasRenderingContext2D) {
    this.canvas = canvas
    this.stage = stage
    this.context = context
  }

  /** Fits the grid of letters to the stage, and works out where the words are; false if it fitted already. */
  public fit(): boolean {
    const box = this.stage.getBoundingClientRect()
    if (box.width === this.width && box.height === this.height) {
      return false
    }
    const scale = Math.min(devicePixelRatio, 2)
    this.width = box.width
    this.height = box.height
    this.cell = box.width < 700 ? 9 : 12
    this.canvas.width = box.width * scale
    this.canvas.height = box.height * scale
    this.context.setTransform(scale, 0, 0, scale, 0, 0)
    this.cols = Math.ceil(box.width / this.cell)
    this.rows = Math.ceil(box.height / this.cell)
    const size = this.cols * this.rows
    this.light = new Float32Array(size)
    this.near = new Float32Array(size)
    this.letters = Array.from({ length: size }, () => '')
    const words = [...this.stage.querySelectorAll('h1, p, .ask, .VPButton, .cb-pause')].map((e) =>
      e.getBoundingClientRect(),
    )
    this.calm = Float32Array.from({ length: size }, (_, i) => {
      const x = ((i % this.cols) + 0.5) * this.cell + box.left
      const y = (Math.floor(i / this.cols) + 0.5) * this.cell + box.top
      const gaps = words.map((w) =>
        Math.hypot(Math.max(w.left - x, 0, x - w.right), Math.max(w.top - y, 0, y - w.bottom)),
      )
      return calmAt(Math.min(...gaps, 1e9))
    })
    return true
  }

  public point(x: number, y: number): void {
    const box = this.canvas.getBoundingClientRect()
    this.pointer = { ...this.pointer, x: x - box.left, y: y - box.top, over: true }
  }

  public leave(): void {
    this.pointer.over = false
  }

  /** Draws the strand as it is `seconds` in. */
  public draw(seconds: number): void {
    const { pointer } = this
    pointer.pull += ((pointer.over ? 1 : 0) - pointer.pull) * 0.12
    this.light.fill(0)
    this.near.fill(-9)
    this.letters.fill('')
    const phone = this.width < 700
    const [far, close] = this.ends(phone)
    const turns = phone ? 3.5 : 5
    const spin = seconds * 0.55
    this.strands(far, close, turns, spin)
    this.rungs(far, close, turns, spin)
    this.paint()
  }

  /** The strand's far end (left) and near end (right), off both sides of the stage. */
  private ends(phone: boolean): readonly [End, End] {
    const { width: w, height: h } = this
    if (phone) {
      return [
        { x: -0.06 * w, y: h - 62, r: 22 },
        { x: 1.08 * w, y: h - 108, r: 70 },
      ]
    }
    const size = Math.min(1.25, Math.max(0.8, h / 760))
    return [
      { x: -0.03 * w, y: h - 74 * size, r: 40 * size },
      { x: 1.04 * w, y: h * 0.6, r: 185 * size },
    ]
  }

  /** One point of the strand: `s` along it, `off` across it and `deep` toward the reader (-1 to 1). */
  private put(far: End, close: End, s: number, off: number, deep: number, strength: number, letter = ''): void {
    const dx = close.x - far.x
    const dy = close.y - far.y
    const length = Math.hypot(dx, dy)
    const zFar = 1 / far.r
    const zClose = 1 / close.r
    const z = zFar + (zClose - zFar) * s
    // How far along the line it is on the screen: the near end stretches out, as through a lens.
    const along = (s * zClose) / z
    const across = (off / z) * (1 + deep * 0.16)
    let x = far.x + dx * along - (dy / length) * across
    let y = far.y + dy * along + (dx / length) * across
    const { pointer } = this
    if (pointer.pull > 0.01) {
      const a = x - pointer.x
      const b = y - pointer.y
      const d = Math.hypot(a, b) || 1
      const push = Math.max(0, 1 - d / 120) ** 2 * 46 * pointer.pull
      x += (a / d) * push
      y += (b / d) * push
    }
    const col = Math.floor(x / this.cell)
    const row = Math.floor(y / this.cell)
    if (col < 0 || row < 0 || col >= this.cols || row >= this.rows) {
      return
    }
    const i = row * this.cols + col
    const depth = 0.34 + (0.66 * (deep + 1)) / 2
    const distance = 0.42 + 0.58 * Math.min(1, (1.5 / z) * zClose)
    const light = strength * depth * distance * (this.calm[i] ?? 0)
    const front = this.near[i] ?? 0
    if (deep > front + 0.25 || (light > (this.light[i] ?? 0) && deep > front - 0.25)) {
      this.near[i] = deep
      this.light[i] = light
      this.letters[i] = letter
    }
  }

  private strands(far: End, close: End, turns: number, spin: number): void {
    const points = Math.round((this.width / this.cell) * 9)
    const zFar = 1 / far.r
    const zClose = 1 / close.r
    for (let j = 0; j < points; j += 1) {
      const s = j / points
      const thick = 2 + Math.round(1 / (zFar + (zClose - zFar) * s) / 26)
      for (let k = 0; k < 2 * thick; k += 1) {
        const strand = k % 2
        const layer = Math.floor(k / 2)
        const e = noise(j * 7 + layer * 131 + strand * 17)
        const g = noise(j * 13 + layer * 57 + strand * 5)
        const angle = s * turns * TAU - spin + strand * 2.5 + g * 0.34
        const strength = layer === 0 ? 1 : 0.72 + e * 0.5
        this.put(far, close, s + e * 0.004, Math.sin(angle) * (1 + e * 0.16), Math.cos(angle), strength)
      }
    }
  }

  private rungs(far: End, close: End, turns: number, spin: number): void {
    const count = turns * 10
    const zFar = 1 / far.r
    const zClose = 1 / close.r
    for (let j = 0; j < count; j += 1) {
      const s = (j + 0.5) / count
      const angle = s * turns * TAU - spin
      const [y1, y2] = [Math.sin(angle), Math.sin(angle + 2.5)]
      const [z1, z2] = [Math.cos(angle), Math.cos(angle + 2.5)]
      const pair = PAIRS[(j * 7) % PAIRS.length] ?? ''
      const steps = Math.max(4, Math.round(Math.abs(y2 - y1) / (zFar + (zClose - zFar) * s) / this.cell))
      for (let m = 1; m < steps; m += 1) {
        const f = m / steps
        const letter = pair.charAt(f < 0.5 ? 0 : 1)
        this.put(far, close, s, y1 + (y2 - y1) * f, (z1 + (z2 - z1) * f) * 0.8, 0.62, letter)
      }
    }
  }

  /** The letters, in five inks from dim to bright (HelixHero.vue sets them from the tokens). */
  private paint(): void {
    const { context, cell, cols } = this
    const style = getComputedStyle(this.canvas)
    const inks = [1, 2, 3, 4, 5].map((n) => style.getPropertyValue(`--ink-${String(n)}`))
    context.clearRect(0, 0, this.width, this.height)
    context.font = `500 ${String(cell)}px ${style.fontFamily}`
    context.textAlign = 'center'
    context.textBaseline = 'middle'
    for (const [b, ink] of inks.entries()) {
      context.fillStyle = ink
      for (const [i, light] of this.light.entries()) {
        if (light >= 0.05 && Math.min(4, Math.floor(light * 5.2)) === b) {
          const letter = this.letters[i] || (RAMP[Math.min(8, Math.floor(light * 9))] ?? '')
          context.fillText(letter, ((i % cols) + 0.5) * cell, (Math.floor(i / cols) + 0.5) * cell)
        }
      }
    }
  }
}

/** Starts the helix on `canvas` behind the words of `stage`; returns what stops it. */
export function startHelix(canvas: HTMLCanvasElement, stage: HTMLElement): (() => void) | null {
  const context = canvas.getContext('2d')
  if (context === null) {
    return null
  }
  const helix = new Helix(canvas, stage, context)
  const still = matchMedia('(prefers-reduced-motion: reduce)')
  const stop = new AbortController()
  const { signal } = stop
  let frame = 0
  let last = 0
  /** How far the strand has turned, in seconds: it stops while paused. */
  let clock = 0
  let seen = true
  const loop = (now: number): void => {
    frame = requestAnimationFrame(loop)
    if (seen && !paused.value && now - last >= FRAME_MS) {
      clock += Math.min(now - last, 2 * FRAME_MS) / 1000
      last = now
      helix.draw(clock)
    }
  }
  const redraw = (): void => {
    helix.draw(still.matches ? STILL : clock)
  }
  const start = (): void => {
    cancelAnimationFrame(frame)
    redraw()
    if (!still.matches) {
      frame = requestAnimationFrame(loop)
    }
  }
  const resized = new ResizeObserver(() => {
    if (helix.fit()) {
      redraw()
    }
  })
  const shown = new IntersectionObserver((entries) => {
    seen = entries.some((e) => e.isIntersecting)
  })
  const scheme = new MutationObserver(redraw)
  stage.addEventListener(
    'pointermove',
    (e) => {
      if (e.pointerType !== 'touch') {
        helix.point(e.clientX, e.clientY)
      }
    },
    { signal },
  )
  stage.addEventListener(
    'pointerleave',
    () => {
      helix.leave()
    },
    { signal },
  )
  still.addEventListener('change', start, { signal })
  helix.fit()
  start()
  resized.observe(stage)
  shown.observe(stage)
  scheme.observe(document.documentElement, { attributeFilter: ['class'] })
  return () => {
    stop.abort()
    cancelAnimationFrame(frame)
    resized.disconnect()
    shown.disconnect()
    scheme.disconnect()
  }
}
