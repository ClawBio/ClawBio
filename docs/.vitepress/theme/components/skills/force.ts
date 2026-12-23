// The skill graph's layout: dots push each other apart, links pull them together, and each is drawn
// toward its theme's place on a ring. It gives the same layout every time, on the server too.

export interface Body {
  x: number
  y: number
  vx: number
  vy: number
  /** The place it is drawn toward. */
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
/** Dots further apart than this (squared) leave each other alone. */
const REACH = 2400
const MARGIN = 16

export const bodyAt = (x: number, y: number, toX: number, toY: number): Body => ({ x, y, vx: 0, vy: 0, toX, toY })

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

/** One step of the layout; `heat` falls from 1 to 0 as it settles. `held` stays where it is. */
export function step(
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
