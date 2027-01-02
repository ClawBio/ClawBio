import { zeroToOne } from '../shared/numbers.ts'

const WORLD_LAND = [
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

const dotted = (rows: readonly string[]): string =>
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

export const landPath = dotted(WORLD_LAND)

export interface City {
  readonly x: number
  readonly y: number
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

function bend(from: Point, to: Point, high = 0.3): Point {
  const rise = Math.min(120, Math.hypot(to.x - from.x, to.y - from.y) * high)
  return { x: (from.x + to.x) / 2, y: (from.y + to.y) / 2 - rise }
}

const arc = (a: CityName, b: CityName): string => {
  const [from, to] = [CITIES[a], CITIES[b]]
  const top = bend(from, to)
  return `M${String(from.x)} ${String(from.y)}Q${String(top.x)} ${top.y.toFixed(1)} ${String(to.x)} ${String(to.y)}`
}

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

const ease = (part: number): number => (part < 0.5 ? 2 * part * part : 1 - (2 - 2 * part) ** 2 / 2)

function along(from: Point, to: Point, part: number, high?: number): Point {
  const top = bend(from, to, high)
  const t = ease(part)
  const mix = (p: number, q: number, r: number): number => (1 - t) ** 2 * p + 2 * (1 - t) * t * q + t * t * r
  return { x: mix(from.x, top.x, to.x), y: mix(from.y, top.y, to.y) }
}

const LONDON_LAND = [
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+66 76+30',
  '0+65 71+1 80+17 102+4',
  '0+64 66+11 84+12 98+3 103+3',
  '0+64 66+15 87+7 97+5 104+2',
  '0+64 65+19 90+1 96+6 105+1',
  '0+63 65+22 94+9 105+1',
  '0+63 65+25 91+12 105+1',
  '0+63 65+38 105+1',
  '0+63 65+38 105+1',
  '0+63 64+39 105+1',
  '0+62 64+39 105+1',
  '0+62 64+39 105+1',
  '0+62 64+39 105+1',
  '0+62 64+40 105+1',
  '0+12 17+44 63+41 105+1',
  '0+11 18+43 63+41',
  '0+9 12+5 19+39 63+41',
  '0+9 11+6 19+28 60+45',
  '0+9 11+7 20+25 58+48',
  '2+7 11+7 20+22 47+59',
  '3+6 11+7 20+21 45+61',
  '0+1 3+6 11+7 20+20 43+63',
  '0+2 4+5 11+8 20+20 42+64',
  '0+3 5+3 10+9 20+19 41+65',
  '0+3 5+3 10+9 21+18 41+65',
  '0+4 6+1 9+10 21+18 41+65',
  '0+4 9+11 22+17 41+65',
  '0+5 6+14 23+15 40+66',
  '0+21 24+13 40+66',
  '0+22 25+11 39+67',
  '0+23 27+8 38+68',
]

export const londonPath = dotted(LONDON_LAND)

export type SpotName = 'Imperial' | 'Westminster' | "King's" | 'UCL'

export const SPOTS: Readonly<Record<SpotName, City>> = {
  Imperial: { x: 200, y: 121, dx: 0, dy: 36, anchor: 'middle' },
  Westminster: { x: 562, y: 92, dx: -14, dy: 14, anchor: 'end' },
  "King's": { x: 780, y: 437, dx: 14, dy: 12, anchor: 'start' },
  UCL: { x: 622, y: 60, dx: 14, dy: 14, anchor: 'start' },
}

export interface Place {
  readonly city: CityName
  readonly spot?: SpotName | undefined
}

export interface Pose extends Point {
  readonly left: boolean
  readonly zoom: number
}

const MIDDLE: Point = { x: 530, y: 235 }
const TIMES_CLOSER = 14
const ZOOMING = 0.35
const PACE = 26

function lens(zoom: number): { scale: number; x: number; y: number } {
  const { x, y } = CITIES.London
  return {
    scale: TIMES_CLOSER ** (zoom - 1),
    x: x + (MIDDLE.x - x) * zoom,
    y: y + (MIDDLE.y - y) * zoom,
  }
}

const transform = (x: number, y: number, scale: number, from: Point): string =>
  `translate(${x.toFixed(2)} ${y.toFixed(2)}) scale(${scale.toFixed(4)}) translate(${String(-from.x)} ${String(-from.y)})`

export interface Layer {
  transform: string
  opacity: number
}

export function layers(zoom: number): Record<'world' | 'london', Layer> {
  const { scale, x, y } = lens(zoom)
  return {
    world: { transform: transform(x, y, scale * TIMES_CLOSER, CITIES.London), opacity: zeroToOne((1 - zoom) / 0.4) },
    london: { transform: transform(x, y, scale, MIDDLE), opacity: zeroToOne((zoom - 0.25) / 0.3) },
  }
}

function shown({ city, spot }: Place, zoom: number): Point {
  if (spot === undefined) {
    return CITIES[city]
  }
  const { scale, x, y } = lens(zoom)
  return { x: x + (SPOTS[spot].x - MIDDLE.x) * scale, y: y + (SPOTS[spot].y - MIDDLE.y) * scale }
}

function pace(place: Place, part: number): Pose {
  const zoom = place.spot === undefined ? 0 : 1
  const { x, y } = shown(place, zoom)
  return { x: x + Math.sin(part * 2 * Math.PI) * PACE, y, left: part > 0.25 && part < 0.75, zoom }
}

export function pose(from: Place, to: Place, part: number): Pose {
  const [startsCloseUp, endsCloseUp] = [from.spot !== undefined, to.spot !== undefined]
  if (from.city === to.city && from.spot === to.spot) {
    return pace(to, part)
  }
  if (startsCloseUp && endsCloseUp) {
    const [start, end] = [shown(from, 1), shown(to, 1)]
    return { ...along(start, end, part, 0), left: end.x < start.x, zoom: 1 }
  }
  const [start, end] = [shown(from, 0), shown(to, 0)]
  const left = end.x < start.x
  const isZoomingOut = startsCloseUp && part < ZOOMING
  if (isZoomingOut) {
    const zoom = ease(1 - part / ZOOMING)
    return { ...shown(from, zoom), left, zoom }
  }
  const isZoomingIn = endsCloseUp && part > 1 - ZOOMING
  if (isZoomingIn) {
    const zoom = ease(1 - (1 - part) / ZOOMING)
    return { ...shown(to, zoom), left, zoom }
  }
  const walkStartsAt = startsCloseUp ? ZOOMING : 0
  const walkTakes = startsCloseUp || endsCloseUp ? 1 - ZOOMING : 1
  return { ...along(start, end, (part - walkStartsAt) / walkTakes), left, zoom: 0 }
}
