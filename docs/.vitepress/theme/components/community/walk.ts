// Where the rex of the community page's map is, and how close the map looks, at any point of its
// year (EventTrail.vue). All of it follows from one number, so scrolling back walks it back.
import { SPOTS } from './london.ts'
import type { SpotName } from './london.ts'
import { CITIES, along, ease } from './map.ts'
import type { CityName, Point } from './map.ts'

/** Where the rex stands: a city and, in London, which part of it. */
export interface Place {
  readonly city: CityName
  readonly spot?: SpotName | undefined
}

export interface Pose extends Point {
  /** It faces, and moves, to the left. */
  readonly left: boolean
  /** 0: the whole map; 1: London fills it. */
  readonly close: number
}

const MIDDLE: Point = { x: 530, y: 235 }
/** How much larger London is close up than on the whole map (not to scale, or it would fill Europe). */
const ZOOM = 14
/** The part of a journey in or out of London spent on the zoom. */
const ZOOMING = 0.35
/** How far the rex paces to each side of an event without a place of its own. */
const PACE = 26

/** The scale and the origin of London's map while the whole map is `close` to it. */
function lens(close: number): { scale: number; x: number; y: number } {
  const { x, y } = CITIES.London
  return {
    scale: ZOOM ** (close - 1),
    x: x + (MIDDLE.x - x) * close,
    y: y + (MIDDLE.y - y) * close,
  }
}

const transform = (x: number, y: number, scale: number, from: Point): string =>
  `translate(${x.toFixed(2)} ${y.toFixed(2)}) scale(${scale.toFixed(4)}) translate(${String(-from.x)} ${String(-from.y)})`

const fade = (opacity: number): number => Math.max(0, Math.min(1, opacity))

/** What moves and fades the two maps, so that one grows out of the other. */
export function layers(close: number): Record<'world' | 'london', { transform: string; opacity: number }> {
  const { scale, x, y } = lens(close)
  return {
    world: { transform: transform(x, y, scale * ZOOM, CITIES.London), opacity: fade((1 - close) / 0.4) },
    london: { transform: transform(x, y, scale, MIDDLE), opacity: fade((close - 0.25) / 0.3) },
  }
}

/** A place on the map as it is shown. */
function shown({ city, spot }: Place, close: number): Point {
  if (spot === undefined) {
    return CITIES[city]
  }
  const { scale, x, y } = lens(close)
  return { x: x + (SPOTS[spot].x - MIDDLE.x) * scale, y: y + (SPOTS[spot].y - MIDDLE.y) * scale }
}

/** The rex pacing up and down at a place, `part` (0 to 1) of the way through. */
function pace(place: Place, part: number): Pose {
  const close = place.spot === undefined ? 0 : 1
  const { x, y } = shown(place, close)
  return { x: x + Math.sin(part * 2 * Math.PI) * PACE, y, left: part > 0.25 && part < 0.75, close }
}

/** The rex `part` (0 to 1) of the way from one place to the next. */
export function pose(from: Place, to: Place, part: number): Pose {
  const [near, far] = [from.spot !== undefined, to.spot !== undefined]
  if (from.city === to.city && from.spot === to.spot) {
    return pace(to, part)
  }
  if (near && far) {
    const [a, b] = [shown(from, 1), shown(to, 1)]
    return { ...along(a, b, part, 0), left: b.x < a.x, close: 1 }
  }
  const [a, b] = [shown(from, 0), shown(to, 0)]
  const left = b.x < a.x
  if (near && part < ZOOMING) {
    const close = ease(1 - part / ZOOMING)
    return { ...shown(from, close), left, close }
  }
  if (far && part > 1 - ZOOMING) {
    const close = ease(1 - (1 - part) / ZOOMING)
    return { ...shown(to, close), left, close }
  }
  const walked = near || far ? (part - (near ? ZOOMING : 0)) / (1 - ZOOMING) : part
  return { ...along(a, b, walked), left, close: 0 }
}
