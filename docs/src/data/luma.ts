import { withShortSeptember } from '../components/shared/text.ts'
import type { LumaData, LumaEvent, LumaTicket } from '../components/events/events.ts'

export interface LumaEntry {
  name: string
  start_at: string
  end_at: string
  timezone: string
  url: string
  online: boolean
  place?: string
  city?: string
}

export function lumaSlug(href: string): string | undefined {
  return /^https:\/\/(?:luma\.com|lu\.ma)\/([\w-]+)\/?(?:[?#].*)?$/u.exec(href)?.[1]
}

const DEGREES_PER_HOUR = 15

function zoneAt(longitude: number): string {
  const hoursWest = Math.round(-longitude / DEGREES_PER_HOUR)
  return hoursWest === 0 ? 'UTC' : `Etc/GMT${hoursWest > 0 ? '+' : '-'}${String(Math.abs(hoursWest))}`
}

function parseEvent(block: string): LumaEntry {
  const field = (name: string): string =>
    (new RegExp(`^${name}(?:;[^:]*)?:(.*)$`, 'mu').exec(block)?.[1] ?? '').replaceAll(
      /\\([\\,;n])/giu,
      (_, c: string) => (c.toLowerCase() === 'n' ? '\n' : c),
    )
  const time = (name: string): string =>
    field(name).replace(/^(\d{4})(\d\d)(\d\d)T(\d\d)(\d\d)(\d\d)Z$/u, '$1-$2-$3T$4:$5:$6.000Z')
  const url = /https:\S+/u.exec(field('DESCRIPTION'))?.[0] ?? ''
  if (lumaSlug(url) === undefined) {
    throw new Error('Luma feed: an event has no Luma page')
  }
  const location = field('LOCATION')
  const online = location.startsWith('https://')
  const [, longitude] = field('GEO').split(';').map(Number)
  return {
    name: field('SUMMARY'),
    start_at: time('DTSTART'),
    end_at: time('DTEND'),
    timezone: online || longitude === undefined ? 'UTC' : zoneAt(longitude),
    url,
    online,
    ...(!online && location !== '' && { place: location }),
  }
}

export function lumaEntries(feed: string): LumaEntry[] {
  if (!feed.startsWith('BEGIN:VCALENDAR')) {
    throw new Error('Luma feed: not a calendar')
  }
  return feed
    .replaceAll(/\r?\n[ \t]/gu, '')
    .split('BEGIN:VEVENT')
    .slice(1)
    .map((block) => parseEvent(block))
}

const HOUR = 3_600_000
const NIGHT_BELONGS_TO_DAY_BEFORE = 5 * HOUR
const TWO_DAYS = 48 * HOUR

function firstAndLastDay(e: LumaEntry): [Date, Date] {
  const start = new Date(e.start_at)
  const lastDay = Math.max(start.getTime(), Date.parse(e.end_at) - NIGHT_BELONGS_TO_DAY_BEFORE)
  return [start, new Date(lastDay)]
}

const formatter =
  (timeZone: string) =>
  (d: Date, options: Intl.DateTimeFormatOptions): string =>
    withShortSeptember(new Intl.DateTimeFormat('en-GB', { timeZone, ...options }).format(d))

function dateOf(e: LumaEntry): string {
  const [start, end] = firstAndLastDay(e)
  const f = formatter(e.timezone)
  const day = (d: Date): string => f(d, { day: 'numeric' })
  const month = (d: Date): string => f(d, { month: 'short' })
  const last = `${day(end)} ${month(end)} ${f(end, { year: 'numeric' })}`
  if (month(start) !== month(end)) {
    return `${day(start)} ${month(start)} to ${last}`
  }
  if (day(start) === day(end)) {
    return last
  }
  return `${day(start)} ${Number(day(end)) - Number(day(start)) === 1 ? 'and' : 'to'} ${last}`
}

function ticket(event: LumaEvent, e: LumaEntry): LumaTicket {
  const [start, end] = firstAndLastDay(e)
  const f = formatter(e.timezone)
  const span = (options: Intl.DateTimeFormatOptions, between: string): string =>
    [...new Set([f(start, options), f(end, options)])].join(between)
  const clock = { hour: '2-digit', minute: '2-digit' } as const
  const zone = f(start, { timeZoneName: 'short' }).replace(/^.* /u, '')
  const isTimeKnown = e.online || !/^(?:UTC|Etc\/)/u.test(e.timezone)
  const isOnTwoDaysInARow = Date.parse(e.end_at) - start.getTime() < TWO_DAYS
  return {
    ...event,
    days:
      f(start, { month: 'numeric' }) === f(end, { month: 'numeric' })
        ? span({ day: 'numeric' }, '–')
        : f(start, { day: 'numeric' }),
    month: span({ month: 'long', year: 'numeric' }, ' to '),
    weekdays: span({ weekday: 'long' }, isOnTwoDaysInARow ? ' and ' : ' to '),
    ...(isTimeKnown && { time: `${f(start, clock)} to ${f(new Date(e.end_at), clock)} (${zone})` }),
  }
}

const byStart = (a: LumaEvent, b: LumaEvent): number => Date.parse(a.starts) - Date.parse(b.starts)

export function lumaData(entries: readonly LumaEntry[], now: Date): LumaData {
  const events = entries.map((e) => {
    const slug = new URL(e.url).pathname.slice(1)
    const { name: title, start_at: starts, online, place, city } = e
    const event: LumaEvent = {
      slug,
      href: `https://luma.com/${slug}`,
      title,
      starts,
      date: dateOf(e),
      online,
      ...(place !== undefined && { place }),
      ...(city !== undefined && { city }),
    }
    return [event, e] as const
  })
  const isOver = (e: LumaEntry): boolean => Date.parse(e.end_at) <= now.getTime()
  return {
    past: events
      .filter(([, e]) => isOver(e))
      .map(([event]) => event)
      .toSorted((a, b) => byStart(b, a)),
    upcoming: events
      .filter(([, e]) => !isOver(e))
      .map(([event, e]) => ticket(event, e))
      .toSorted((a, b) => byStart(a, b) || Number(a.online) - Number(b.online)),
  }
}

export function withSavedPast(saved: readonly LumaEntry[], live: readonly LumaEntry[], now: Date): LumaEntry[] {
  const past = saved.filter((e) => Date.parse(e.end_at) <= now.getTime())
  const known = new Set(past.map((e) => lumaSlug(e.url)))
  return [...past, ...live.filter((e) => !known.has(lumaSlug(e.url)))]
}

export async function lumaOrSaved(
  saved: readonly LumaEntry[],
  live: () => Promise<LumaEntry[]>,
  now: Date,
  warn: (reason: string) => void,
): Promise<LumaData> {
  try {
    return lumaData(withSavedPast(saved, await live(), now), now)
  } catch (error) {
    warn(String(error))
    return lumaData(saved, now)
  }
}
