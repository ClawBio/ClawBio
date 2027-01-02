import { zeroToOne } from '../shared/numbers.ts'
import { paused } from '../shared/motion.ts'

const TAU = Math.PI * 2
const RAMP = ['.', ':', '-', '=', '+', '*', '#', '%', '@']
const PAIRS = ['AT', 'CG', 'TA', 'GC']
const STILL = 2
const FRAME_MS = 33
const STRANDS_APART = 2.5

interface End {
  readonly x: number
  readonly y: number
  readonly r: number
}

interface Strip {
  readonly far: End
  readonly close: End
}

interface Mark {
  readonly strip: Strip
  readonly along: number
  readonly across: number
  readonly facing: number
  readonly strength: number
  readonly letter?: string
}

interface Projected {
  readonly x: number
  readonly y: number
  readonly closeness: number
}

const SAME_DEPTH = 0.25
const PUSH_REACH = 120
const PUSH_STRENGTH = 46

const inverseRadius = ({ far, close }: Strip, along: number): number => 1 / far.r + (1 / close.r - 1 / far.r) * along

function project(strip: Strip, along: number, across: number, facing: number): Projected {
  const { far, close } = strip
  const dx = close.x - far.x
  const dy = close.y - far.y
  const length = Math.hypot(dx, dy)
  const inverse = inverseRadius(strip, along)
  const closeness = 1 / close.r / inverse
  const down = along * closeness
  const sideways = (across / inverse) * (1 + facing * 0.16)
  return {
    x: far.x + dx * down - (dy / length) * sideways,
    y: far.y + dy * down + (dx / length) * sideways,
    closeness,
  }
}

const lightFacing = (facing: number): number => 0.34 + (0.66 * (facing + 1)) / 2
const lightAt = (closeness: number): number => 0.42 + 0.58 * Math.min(1, 1.5 * closeness)

const NOISE = Array.from({ length: 997 }, (_, i) => {
  const x = Math.sin(i * 127.1 + 3) * 43_758.5453
  return x - Math.floor(x) - 0.5
})
const noise = (i: number): number => NOISE[i % NOISE.length] ?? 0

const calmAt = (distance: number): number => zeroToOne((distance - 14) / 50)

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
    const words = [...this.stage.querySelectorAll('h1, p, .ask, .cb-button, .cb-pause')].map((e) =>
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

  public draw(seconds: number): void {
    const { pointer } = this
    pointer.pull += ((pointer.over ? 1 : 0) - pointer.pull) * 0.12
    this.light.fill(0)
    this.near.fill(-9)
    this.letters.fill('')
    const phone = this.width < 700
    const strip = this.strip(phone)
    const turns = phone ? 3.5 : 5
    const spin = seconds * 0.55
    this.strands(strip, turns, spin)
    this.rungs(strip, turns, spin)
    this.paint()
  }

  private strip(phone: boolean): Strip {
    const { width: w, height: h } = this
    if (phone) {
      return { far: { x: -0.06 * w, y: h - 62, r: 22 }, close: { x: 1.08 * w, y: h - 108, r: 70 } }
    }
    const size = Math.min(1.25, Math.max(0.8, h / 760))
    return {
      far: { x: -0.03 * w, y: h - 74 * size, r: 40 * size },
      close: { x: 1.04 * w, y: h * 0.6, r: 185 * size },
    }
  }

  private put({ strip, along, across, facing, strength, letter = '' }: Mark): void {
    const { x, y, closeness } = this.pushedAway(project(strip, along, across, facing))
    const col = Math.floor(x / this.cell)
    const row = Math.floor(y / this.cell)
    if (col < 0 || row < 0 || col >= this.cols || row >= this.rows) {
      return
    }
    const i = row * this.cols + col
    const light = strength * lightFacing(facing) * lightAt(closeness) * (this.calm[i] ?? 0)
    const front = this.near[i] ?? 0
    const isClearlyInFront = facing > front + SAME_DEPTH
    const isBrighterAtSameDepth = light > (this.light[i] ?? 0) && facing > front - SAME_DEPTH
    if (isClearlyInFront || isBrighterAtSameDepth) {
      this.near[i] = facing
      this.light[i] = light
      this.letters[i] = letter
    }
  }

  private pushedAway(place: Projected): Projected {
    const { pointer } = this
    if (pointer.pull <= 0.01) {
      return place
    }
    const dx = place.x - pointer.x
    const dy = place.y - pointer.y
    const distance = Math.hypot(dx, dy) || 1
    const push = Math.max(0, 1 - distance / PUSH_REACH) ** 2 * PUSH_STRENGTH * pointer.pull
    return { ...place, x: place.x + (dx / distance) * push, y: place.y + (dy / distance) * push }
  }

  private strands(strip: Strip, turns: number, spin: number): void {
    const points = Math.round((this.width / this.cell) * 9)
    for (let point = 0; point < points; point += 1) {
      const along = point / points
      const layers = 2 + Math.round(1 / inverseRadius(strip, along) / 26)
      for (let k = 0; k < 2 * layers; k += 1) {
        const strand = k % 2
        const layer = Math.floor(k / 2)
        const wobble = noise(point * 7 + layer * 131 + strand * 17)
        const twist = noise(point * 13 + layer * 57 + strand * 5)
        const angle = along * turns * TAU - spin + strand * STRANDS_APART + twist * 0.34
        this.put({
          strip,
          along: along + wobble * 0.004,
          across: Math.sin(angle) * (1 + wobble * 0.16),
          facing: Math.cos(angle),
          strength: layer === 0 ? 1 : 0.72 + wobble * 0.5,
        })
      }
    }
  }

  private rungs(strip: Strip, turns: number, spin: number): void {
    const count = turns * 10
    for (let rung = 0; rung < count; rung += 1) {
      const along = (rung + 0.5) / count
      const angle = along * turns * TAU - spin
      const from = { across: Math.sin(angle), facing: Math.cos(angle) }
      const to = { across: Math.sin(angle + STRANDS_APART), facing: Math.cos(angle + STRANDS_APART) }
      const pair = PAIRS[(rung * 7) % PAIRS.length] ?? ''
      const length = Math.abs(to.across - from.across) / inverseRadius(strip, along)
      const steps = Math.max(4, Math.round(length / this.cell))
      for (let step = 1; step < steps; step += 1) {
        const part = step / steps
        this.put({
          strip,
          along,
          across: from.across + (to.across - from.across) * part,
          facing: (from.facing + (to.facing - from.facing) * part) * 0.8,
          strength: 0.62,
          letter: pair.charAt(part < 0.5 ? 0 : 1),
        })
      }
    }
  }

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
