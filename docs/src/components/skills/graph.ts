import { onBeforeUnmount, shallowRef, triggerRef, watch } from 'vue'
import type { Ref, ShallowRef } from 'vue'
import { calm } from '../../scripts/dom.ts'
import { onFirstSight } from '../shared/motion.ts'

export interface Body {
  x: number
  y: number
  vx: number
  vy: number
  readonly toX: number
  readonly toY: number
}

export interface Size {
  readonly width: number
  readonly height: number
}

const REPEL = 70
const PULL = 0.05
const SPRING = 0.006
const REACH = 2400
const MARGIN = 16

const bodyAt = (x: number, y: number, toX: number, toY: number): Body => ({ x, y, vx: 0, vy: 0, toX, toY })

function repel(bodies: readonly Body[], heat: number): void {
  for (const [i, a] of bodies.entries()) {
    for (const b of bodies.slice(i + 1)) {
      const dx = a.x - b.x
      const dy = a.y - b.y
      const d2 = dx * dx + dy * dy + 0.1
      if (d2 <= REACH) {
        const push = (REPEL / d2) * heat
        a.vx += dx * push
        a.vy += dy * push
        b.vx -= dx * push
        b.vy -= dy * push
      }
    }
  }
}

function attract(bodies: readonly Body[], links: readonly (readonly [number, number])[], heat: number): void {
  for (const [from, to] of links) {
    const [a, b] = [bodies[from], bodies[to]]
    if (a && b) {
      const dx = (b.x - a.x) * SPRING * heat
      const dy = (b.y - a.y) * SPRING * heat
      a.vx += dx
      a.vy += dy
      b.vx -= dx
      b.vy -= dy
    }
  }
}

const within = (v: number, size: number): number => Math.max(MARGIN, Math.min(size - MARGIN, v))

function step(
  bodies: readonly Body[],
  links: readonly (readonly [number, number])[],
  heat: number,
  { width, height }: Size,
  held?: Body,
): void {
  repel(bodies, heat)
  attract(bodies, links, heat)
  for (const b of bodies) {
    if (b === held) {
      b.vx = 0
      b.vy = 0
    } else {
      b.vx = (b.vx + (b.toX - b.x) * PULL * heat) * 0.6
      b.vy = (b.vy + (b.toY - b.y) * PULL * heat) * 0.6
      b.x = within(b.x + b.vx, width)
      b.y = within(b.y + b.vy, height)
    }
  }
}

export interface GraphSkill {
  name: string
  title: string
  theme: string
  description?: string
  links?: string[]
}

export interface GraphTheme {
  id: string
  name: string
}

export interface Layout {
  links: (readonly [number, number])[]
  near: Set<number>[]
  places: (readonly [number, number])[]
}

export function layoutOf(
  skills: readonly GraphSkill[],
  themes: readonly GraphTheme[],
  { width, height }: Size,
): Layout {
  const at = new Map(skills.map((s, i) => [s.name, i]))
  const links = skills.flatMap((s, i) =>
    (s.links ?? [])
      .map((l) => at.get(l))
      .filter((j) => j !== undefined)
      .map((j) => [i, j] as const),
  )
  const near = skills.map(() => new Set<number>())
  for (const [a, b] of links) {
    near[a]?.add(b)
    near[b]?.add(a)
  }
  const middle = [width / 2, height / 2] as const
  const ring = new Map(
    themes.map((t, i) => {
      const angle = (i / themes.length) * 2 * Math.PI - Math.PI / 2
      return [t.id, [middle[0] + width * 0.4 * Math.cos(angle), middle[1] + height * 0.37 * Math.sin(angle)] as const]
    }),
  )
  return { links, near, places: skills.map((s) => ring.get(s.theme) ?? middle) }
}

export interface Neighbourhood {
  readonly skill: GraphSkill
  readonly neighbours: GraphSkill[]
}

const COOL = 0.985
const SETTLED = 0.012

export interface Graph extends Pick<Layout, 'links' | 'near'> {
  bodies: ShallowRef<Body[]>
  replay: () => void
  grab: (event: PointerEvent, i: number, onTap: () => void) => void
}

const start = (places: Layout['places'], { width, height }: Size): Body[] =>
  places.map(([x, y], i) => {
    const r = 3 * Math.sqrt(i)
    return bodyAt(width / 2 + r * Math.cos(i * 2.4), height / 2 + r * Math.sin(i * 2.4), x, y)
  })

function settle({ links, places }: Layout, size: Size): Body[] {
  const bodies = start(places, size)
  for (let heat = 1; heat > SETTLED; heat *= COOL) {
    step(bodies, links, heat, size)
  }
  return bodies
}

export function useGraph(
  layout: (size: Size) => Layout,
  size: Readonly<Ref<Size>>,
  svg: Readonly<Ref<SVGSVGElement | null>>,
): Graph {
  const { links, near } = layout(size.value)
  const bodies = shallowRef(settle(layout(size.value), size.value))
  let heat = 0
  let held: Body | undefined
  let frame = 0

  const tick = (): void => {
    if (heat > SETTLED || held) {
      frame = requestAnimationFrame(tick)
      heat = Math.max(held ? 0.25 : 0, heat * COOL)
      step(bodies.value, links, heat, size.value, held)
      triggerRef(bodies)
    }
  }
  const warm = (to: number): void => {
    cancelAnimationFrame(frame)
    heat = Math.max(heat, to)
    frame = requestAnimationFrame(tick)
  }
  const replay = (): void => {
    if (!calm()) {
      bodies.value = start(layout(size.value).places, size.value)
      warm(1)
    }
  }
  const grab = (event: PointerEvent, i: number, onTap: () => void): void => {
    const drag = new AbortController()
    const { signal } = drag
    const from = { x: event.clientX, y: event.clientY }
    const move = (e: PointerEvent): void => {
      const toMap = svg.value?.getScreenCTM()?.inverse()
      const body = bodies.value[i]
      if (toMap && body && (held || Math.hypot(e.clientX - from.x, e.clientY - from.y) > 5)) {
        held = body
        const { x, y } = new DOMPoint(e.clientX, e.clientY).matrixTransform(toMap)
        body.x = x
        body.y = y
        warm(0.3)
      }
    }
    const drop = (): void => {
      drag.abort()
      if (held === undefined) {
        onTap()
      }
      held = undefined
    }
    event.preventDefault()
    addEventListener('pointermove', move, { signal })
    addEventListener('pointerup', drop, { signal })
    addEventListener('pointercancel', drop, { signal })
  }
  watch(size, (to) => {
    heat = 0
    bodies.value = settle(layout(to), to)
  })
  onFirstSight(svg, replay)
  onBeforeUnmount(() => {
    cancelAnimationFrame(frame)
  })
  return { links, near, bodies, replay, grab }
}
