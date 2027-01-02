export interface Point {
  readonly x: number
  readonly y: number
}

export interface Snack {
  readonly element: SVGElement
  spot: Point
  flight: { readonly at: (part: number) => Point; readonly seconds: number; part: number } | undefined
  readonly gene: boolean
}

const WIDTH = 19
const HEIGHT = 25
const LANDED = 0.8

function draw({ element }: Snack, { x, y }: Point): void {
  element.style.transform = `translate(${(x - WIDTH / 2).toFixed(1)}px, ${(y - HEIGHT).toFixed(1)}px)`
}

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

export const fall =
  (spot: Point, high: number) =>
  (part: number): Point => {
    const bounce = (part - LANDED) / (1 - LANDED)
    return {
      x: spot.x,
      y: part < LANDED ? (spot.y + high) * (part / LANDED) ** 2 - high : spot.y - 72 * bounce * (1 - bounce),
    }
  }

export const arc =
  (from: Point, to: Point, high: number) =>
  (part: number): Point => ({
    x: from.x + (to.x - from.x) * part,
    y: from.y + (to.y - from.y) * part - 4 * high * part * (1 - part),
  })

export interface Serving {
  gene?: boolean
  flight?: { at: (part: number) => Point; seconds: number }
}

export function serve(pen: HTMLElement, model: SVGElement, spot: Point, options: Serving = {}): Snack {
  const element = document.importNode(model, true)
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
