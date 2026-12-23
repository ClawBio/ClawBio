// The map the community page's rex walks: the world's land as dots, the cities ClawBio has met in,
// and the arcs between them (EventTrail.vue; walk.ts moves the rex, london.ts is London close up). Land: Natural Earth (public domain), 1:50m, on a
// grid of 106 by 47 squares of 10; each row lists its runs of land as start+length.
const LAND = [
  '4+5 26+4 65+9 77+29',
  '4+6 13+1 28+1 65+10 77+3 83+23',
  '4+6 13+1 66+9 82+24',
  '3+7 12+2 65+3 70+4 79+27',
  '4+11 56+1 58+1 66+1 70+4 77+1 79+27',
  '4+12 56+4 70+4 77+1 79+27',
  '5+11 57+3 67+2 71+2 77+29',
  '2+1 4+12 57+2 67+2 70+2 77+29',
  '4+13 58+2 77+29',
  '2+17 55+2 59+2 68+1 73+2 76+30',
  '3+16 54+3 59+2 68+38',
  '3+17 54+3 58+3 65+41',
  '0+1 3+17 54+2 58+4 64+42',
  '0+18 19+1 59+3 63+43',
  '0+17 57+2 62+44',
  '0+11 14+1 18+2 61+45',
  '0+10 11+3 18+3 58+1 60+46',
  '0+9 10+3 17+4 59+47',
  '0+13 16+1 19+1 60+29 90+9 101+5',
  '0+14 16+1 60+24 86+1 89+8 101+5',
  '0+12 13+2 60+10 71+12 86+1 89+7 98+8',
  '0+10 12+1 60+7 69+2 73+9 90+6 99+7',
  '0+9 54+10 69+3 74+8 92+4 100+6',
  '0+9 55+9 70+2 75+7 92+5 100+6',
  '0+6 55+7 72+2 76+13 90+8 102+4',
  '0+6 55+6 67+1 73+1 76+2 81+17 100+6',
  '0+5 54+7 73+1 77+2 81+16 101+5',
  '0+5 55+6 70+3 77+1 81+17 101+5',
  '0+5 56+4 64+1 66+3 82+17 101+5',
  '0+5 61+8 88+18',
  '0+4 56+13 85+1 88+18',
  '0+3 55+14 87+19',
  '0+2 54+18 76+2 87+19',
  '0+1 54+19 76+6 83+2 86+20',
  '0+1 54+43 98+8',
  '0+1 53+32 86+11 99+7',
  '0+2 52+34 87+10 100+6',
  '1+1 51+35 88+10 104+2',
  '1+1 50+37 89+10 102+1',
  '50+38 89+14',
  '0+2 49+39 90+15',
  '2+2 49+40 90+15',
  '4+2 49+40 91+13',
  '7+3 49+40 92+12',
  '49+41 92+10',
  '49+41 93+7',
  '49+42 93+6',
]

/** Rows of land as rectangles, to be filled with a pattern of dots. */
export const dotted = (rows: readonly string[]): string =>
  rows
    .flatMap((row, y) =>
      row
        .split(' ')
        .filter(Boolean)
        .map((run) => {
          const [x = 0, length = 0] = run.split('+').map(Number)
          return `M${String(x * 10)} ${String(y * 10)}h${String(length * 10)}v10h-${String(length * 10)}z`
        }),
    )
    .join('')

export const landPath = dotted(LAND)

/** A square on a map, and its name beside it. */
export interface City {
  readonly x: number
  readonly y: number
  /** Where its name goes, from the city's square. */
  readonly dx: number
  readonly dy: number
  readonly anchor: 'start' | 'middle' | 'end'
}

export type CityName = 'London' | 'Madrid' | 'Berlin' | 'Cambridge' | 'Doha'

export const CITIES: Readonly<Record<CityName, City>> = {
  London: { x: 606, y: 127, dx: -14, dy: 14, anchor: 'end' },
  Madrid: { x: 580, y: 246, dx: -14, dy: 14, anchor: 'end' },
  Berlin: { x: 707, y: 115, dx: 14, dy: 14, anchor: 'start' },
  Cambridge: { x: 81, y: 227, dx: 14, dy: 14, anchor: 'start' },
  Doha: { x: 989, y: 380, dx: 4, dy: 40, anchor: 'middle' },
}

export interface Point {
  readonly x: number
  readonly y: number
}

/** The top of the arc between two cities: higher the further apart they are. */
function bend(from: Point, to: Point, high = 0.3): Point {
  const rise = Math.min(120, Math.hypot(to.x - from.x, to.y - from.y) * high)
  return { x: (from.x + to.x) / 2, y: (from.y + to.y) / 2 - rise }
}

const arc = (a: CityName, b: CityName): string => {
  const [from, to] = [CITIES[a], CITIES[b]]
  const top = bend(from, to)
  return `M${String(from.x)} ${String(from.y)}Q${String(top.x)} ${top.y.toFixed(1)} ${String(to.x)} ${String(to.y)}`
}

/** One arc for each pair of cities visited one after the other, whichever way. */
export function roads(route: readonly CityName[]): string[] {
  const pairs = new Map<string, string>()
  for (const [i, b] of route.entries()) {
    const a = route[i - 1]
    if (a !== undefined && a !== b) {
      pairs.set([a, b].toSorted((p, q) => p.localeCompare(q)).join('-'), arc(a, b))
    }
  }
  return [...pairs.values()]
}

/** `part` (0 to 1), slow at both ends. */
export const ease = (part: number): number => (part < 0.5 ? 2 * part * part : 1 - (2 - 2 * part) ** 2 / 2)

/** The point `part` (0 to 1) of the way along the arc between two points, slow at both ends; `high` is how much it bends. */
export function along(from: Point, to: Point, part: number, high?: number): Point {
  const top = bend(from, to, high)
  const t = ease(part)
  const mix = (p: number, q: number, r: number): number => (1 - t) ** 2 * p + 2 * (1 - t) * t * q + t * t * r
  return { x: mix(from.x, top.x, to.x), y: mix(from.y, top.y, to.y) }
}
