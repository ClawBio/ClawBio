// The snacks in the herd's pen (herd.ts): each lies on the grass, or is on its way through the air.
export interface Point {
  readonly x: number
  readonly y: number
}

export interface Snack {
  readonly element: SVGElement
  /** Where it lies, or will land: the middle of its foot. */
  spot: Point
  /** Its way through the air, from 0 to 1. A snack without one lies on the grass. */
  flight: { readonly at: (part: number) => Point; readonly seconds: number; part: number } | undefined
  /** Leads to evolution: a piece of the chromosome. */
  readonly gene: boolean
}

/** A drawing's size, from the models in ContributorHerd.vue. */
const WIDTH = 19
const HEIGHT = 25
/** The part of a fall after which a snack has landed and bounces. */
const LANDED = 0.8

function draw({ element }: Snack, { x, y }: Point): void {
  element.style.transform = `translate(${(x - WIDTH / 2).toFixed(1)}px, ${(y - HEIGHT).toFixed(1)}px)`
}

/** Moves a snack that is in the air by `dt` seconds; true once it has arrived. */
export function fly(snack: Snack, dt: number): boolean {
  const { flight } = snack
  if (!flight) {
    return false
  }
  flight.part = Math.min(1, flight.part + dt / flight.seconds)
  draw(snack, flight.at(flight.part))
  if (flight.part < 1) {
    return false
  }
  snack.flight = undefined
  return true
}

/** From `high` above the pen, faster and faster, to `spot`, with one small bounce. */
export const fall =
  (spot: Point, high: number) =>
  (part: number): Point => {
    const bounce = (part - LANDED) / (1 - LANDED)
    return {
      x: spot.x,
      y: part < LANDED ? (spot.y + high) * (part / LANDED) ** 2 - high : spot.y - 72 * bounce * (1 - bounce),
    }
  }

/** From one point to another, over an arc `high` above the straight line. */
export const arc =
  (from: Point, to: Point, high: number) =>
  (part: number): Point => ({
    x: from.x + (to.x - from.x) * part,
    y: from.y + (to.y - from.y) * part - 4 * high * part * (1 - part),
  })

/** Puts a copy of `model` in the pen, at `spot` or on its way there. */
export function serve(
  pen: HTMLElement,
  model: SVGElement,
  spot: Point,
  options: { gene?: boolean; flight?: { at: (part: number) => Point; seconds: number } } = {},
): Snack {
  const element = document.importNode(model, true)
  element.removeAttribute('hidden')
  element.style.zIndex = String(Math.round(spot.y) + 1)
  const { flight } = options
  const snack: Snack = {
    element,
    spot,
    gene: options.gene ?? false,
    flight: flight ? { ...flight, part: 0 } : undefined,
  }
  draw(snack, flight ? flight.at(0) : spot)
  pen.append(element)
  return snack
}
