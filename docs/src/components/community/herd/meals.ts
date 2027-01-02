import { GROWN, after, ahead, place } from './pen.ts'
import type { Pen, Walker } from './pen.ts'
import { fall, serve } from './snacks.ts'
import type { Point, Snack } from './snacks.ts'

const GROWS = 1.25

const held = (scale: number, offset: number): Keyframe => ({ scale, offset, easing: 'steps(1)' })

function grow(body: Element): void {
  body.animate(
    [
      held(1, 0),
      held(1.5, 0.08),
      held(1, 0.17),
      held(1.5, 0.26),
      held(2, 0.36),
      held(1.5, 0.45),
      { scale: '2.1 1.7', translate: 0, offset: 0.54, easing: 'ease-out' },
      { scale: '1.85 2.25', translate: '0 -55%', offset: 0.7, easing: 'ease-in' },
      { scale: '1.95 2.1', translate: 0, offset: 0.82, easing: 'ease-out' },
      { scale: '2.4 1.55', translate: 0, offset: 0.88, easing: 'ease-in-out' },
      { scale: '1.9 2.12', translate: 0, offset: 0.95, easing: 'ease-in-out' },
      { scale: 2, translate: 0, offset: 1 },
    ],
    { duration: GROWS * 1000 },
  )
}

export function shrink(body: Element): void {
  body.animate([held(2, 0), held(1.5, 0.2), held(2, 0.4), held(1.5, 0.6), held(1, 0.8), held(1.5, 0.9), held(1, 1)], {
    duration: 600,
  })
}

export const EVOLVED = 7
export const GLIMPSE = 0.9

const nearest = (from: readonly Walker[], { x, y }: Point): Walker | undefined =>
  from.toSorted((a, b) => Math.hypot(a.x - x, a.y - y) - Math.hypot(b.x - x, b.y - y))[0]

export function clearAway({ snacks }: Pen, eaten: Snack): void {
  snacks.delete(eaten)
  eaten.element.remove()
}

export function walkToSnack({ height }: Pen, w: Walker, target: Snack): void {
  w.snack = target
  w.toX = target.spot.x + (w.x < target.spot.x ? -1 : 1) * w.width * 0.42
  w.toY = Math.max(w.height * (w.evolved > 0 ? GROWN : 1), Math.min(height - 6, target.spot.y + 2))
  w.element.classList.remove('running')
  place(w)
  w.body.classList.toggle('flip', target.spot.x < w.x)
}

export function eat(pen: Pen, w: Walker, eaten: Snack): void {
  clearAway(pen, eaten)
  w.snack = undefined
  w.wait = 0.8 + pen.rand() * 2
  w.toX = w.x
  w.toY = w.y
  if (eaten.gene) {
    w.evolved = EVOLVED + pen.rand() * 2
    w.wait += GROWS
    grow(w.body)
    w.body.classList.add('evolved')
  } else {
    pen.onEat(pen.walkers.indexOf(w))
  }
}

export function sendNearestToSnacks(pen: Pen): void {
  const wanted = new Set(pen.walkers.map((w) => w.snack))
  for (const s of pen.snacks) {
    const w = wanted.has(s)
      ? undefined
      : nearest(
          pen.walkers.filter((o) => !o.snack),
          s.spot,
        )
    if (w) {
      w.wait = 0.2
      walkToSnack(pen, w, s)
    }
  }
}

function eatAfterGlimpse(pen: Pen, s: Snack, w: Walker | undefined): void {
  after(pen, GLIMPSE, () => {
    if (w && pen.snacks.has(s)) {
      eat(pen, w, s)
    }
  })
}

export function dropSnackAt(pen: Pen, point: Point): void {
  const s = serve(pen.ground, pen.snack, point)
  pen.snacks.add(s)
  if (pen.still.matches) {
    eatAfterGlimpse(pen, s, nearest(pen.walkers, point))
  }
}

export function throwSnackToOne(pen: Pen, heat: number): void {
  const free = pen.walkers.filter((o, i) => !o.snack && i !== pen.held)
  const from = free.length > 0 ? free : pen.walkers
  const w = from[Math.floor(Math.random() * from.length)]
  if (!w) {
    return
  }
  const to = ahead(pen, w)
  const flight = { at: fall(to, 30 + Math.random() * 40 * Math.min(6, heat)), seconds: 0.8 + Math.random() * 0.4 }
  const s = serve(pen.ground, pen.snack, to, pen.still.matches ? {} : { flight })
  pen.snacks.add(s)
  if (pen.still.matches) {
    eatAfterGlimpse(pen, s, w)
  } else if (!w.snack) {
    w.wait = 0.1
    walkToSnack(pen, w, s)
  }
}
