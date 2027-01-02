import { FINALE, startChromosome } from './chromosome.ts'
import { EVOLVED, GLIMPSE, walkToSnack, clearAway } from './meals.ts'
import { GROWN, IN_FRONT, ahead, after, place, stage } from './pen.ts'
import type { Pen } from './pen.ts'
import { arc, fly, serve } from './snacks.ts'
import type { Point } from './snacks.ts'

export interface Finale {
  readonly coming: () => boolean
  readonly warm: () => number
  readonly cool: () => void
  readonly step: (dt: number) => boolean
}

const COOLING = 1.5
const WARM = 21
const HOT = 38

const shake = (part: number): string => `${(Math.sin(performance.now() / 22) * 3 * part).toFixed(1)}px 0`

function clearAll(pen: Pen): void {
  for (const s of pen.snacks) {
    clearAway(pen, s)
  }
}

function evolveAll(pen: Pen): void {
  const all = (on: boolean): void => {
    for (const { body } of pen.walkers) {
      body.classList.toggle('evolved', on)
    }
  }
  clearAll(pen)
  all(true)
  after(pen, EVOLVED, () => {
    all(false)
  })
}

function gather({ snacks, walkers }: Pen, to: Point): void {
  for (const s of snacks) {
    const from = s.flight ? s.flight.at(s.flight.part) : s.spot
    s.spot = to
    s.flight = { at: arc(from, to, 0), seconds: 0.6, part: 0 }
  }
  for (const w of walkers) {
    w.snack = undefined
    w.wait = FINALE * 2
    w.toX = to.x
    w.element.classList.remove('running')
    place(w)
  }
}

function scatter(pen: Pen, from: Point): void {
  const { height } = pen
  for (const w of pen.walkers) {
    const beside = ahead(pen, w, w.x < from.x ? -1 : 1)
    const to = { x: beside.x, y: Math.max(beside.y, Math.min(height - 8, w.height * GROWN)) }
    const flight = { at: arc(from, to, height * (0.2 + Math.random() * 0.4)), seconds: 0.8 + Math.random() * 0.9 }
    const piece = serve(pen.ground, pen.gene, to, { gene: true, flight })
    piece.element.style.zIndex = String(IN_FRONT + 2)
    pen.snacks.add(piece)
    w.wait = 0
    walkToSnack(pen, w, piece)
    w.body.animate([{ translate: 0 }, { translate: '0 -60%' }, { translate: 0 }], {
      duration: 420,
      delay: Math.hypot(w.x - from.x, w.y - from.y) * 0.8,
      easing: 'ease-out',
    })
  }
}

export function startFinale(pen: Pen): Finale {
  const { still } = pen
  const { style } = pen.ground
  pen.canvas.style.zIndex = String(IN_FRONT + 1)
  const chromosome = startChromosome(pen.canvas, () => stage(pen))
  let heat = 0
  let heatReadAt = 0
  let secondsToBurst = 0
  let isCooling = false

  const warmth = (): number => {
    const now = performance.now()
    heat = Math.max(0, heat - ((now - heatReadAt) / 1000) * COOLING)
    heatReadAt = now
    return heat
  }
  const show = (part: number): void => {
    chromosome.grow(part, still.matches)
    style.translate = part > 0 && !still.matches ? shake(part) : ''
  }
  const showHeat = (): void => {
    show((warmth() - WARM) / (HOT - WARM))
  }
  const startCoiling = (): void => {
    heat = 0
    secondsToBurst = FINALE
    if (still.matches) {
      chromosome.showCoiled()
      after(pen, GLIMPSE, () => {
        secondsToBurst = 0
        show(0)
        pen.onBurst()
        evolveAll(pen)
      })
    } else {
      chromosome.coil()
      gather(pen, stage(pen).middle)
    }
  }
  const burst = (): void => {
    secondsToBurst = 0
    show(0)
    chromosome.burst()
    clearAll(pen)
    scatter(pen, stage(pen).middle)
    pen.onBurst()
  }
  const cool = (): void => {
    if (secondsToBurst === 0) {
      showHeat()
    }
    if (heat > 0 && !isCooling) {
      isCooling = true
      after(pen, 1, () => {
        isCooling = false
        cool()
      })
    }
  }

  return {
    coming: () => secondsToBurst > 0,
    cool,
    warm: () => {
      if (![...pen.snacks].some((s) => s.gene)) {
        heat = warmth() + 1
        if (heat >= HOT) {
          startCoiling()
        }
      }
      return heat
    },
    step: (dt) => {
      chromosome.step(dt)
      for (const s of pen.snacks) {
        if (fly(s, dt) && secondsToBurst > 0) {
          clearAway(pen, s)
        }
      }
      if (secondsToBurst > 0) {
        secondsToBurst -= dt
        style.translate = shake(1)
        if (secondsToBurst <= 0) {
          burst()
        }
        return false
      }
      if (heat > 0) {
        showHeat()
      }
      return true
    },
  }
}
