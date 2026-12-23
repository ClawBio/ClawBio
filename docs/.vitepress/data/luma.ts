// ClawBio's events from Luma's public API (docs.luma.com, "List Events"), read at build time by
// luma-events.data.ts. Only what a visitor may see leaves this file: public events, by the fields
// below. Meeting links, submitters and guest-only addresses are never copied into the site.

/** The fields of Luma's event object that the site reads (its API sends more). */
export interface LumaEntry {
  name: string
  start_at: string
  end_at: string
  /** IANA name: "Europe/London" */
  timezone: string
  url: string
  visibility: 'public' | 'members-only' | 'private'
  /** "offline", "missing", or where it is held online: "zoom", "meet", "unknown"... */
  location_type: string
  location_visibility: 'public' | 'guests-only'
  registration_open: boolean
  geo_address_json: { address?: string | null; city?: string | null } | null
}

/** One page of GET /v1/calendars/events/list. */
export interface LumaPage {
  entries: LumaEntry[]
  has_more: boolean
  next_cursor?: string
}

/** An event as the Events page shows it. */
export interface LumaEvent {
  /** The end of its Luma address: "clawbio-mzh0" */
  slug: string
  href: string
  title: string
  /** ISO 8601, for sorting */
  starts: string
  /** "5 and 6 Dec 2026" */
  date: string
  online: boolean
  place?: string
  city?: string
}

/** The next event, with what its ticket shows. */
interface LumaTicket extends LumaEvent {
  days: string
  month: string
  weekdays: string
  /** "09:00 to 17:00 (GMT+3)" */
  time: string
  open: boolean
}

export interface LumaData {
  /** Newest first. */
  past: LumaEvent[]
  /** Not over yet, soonest first. */
  upcoming: LumaTicket[]
}

const API = 'https://public-api.luma.com/v1/calendars/events/list'
/** Past this many pages the list stops growing; it bounds a broken pagination. */
const MAX_PAGES = 40

type Fetch = (url: string, init: RequestInit) => Promise<Response>

/** Every event of the calendar the key belongs to, the ones it lists but does not manage included. */
export async function lumaEntries(fetchImpl: Fetch, key: string, cursor?: string, page = 1): Promise<LumaEntry[]> {
  const url = new URL(API)
  url.searchParams.append('access', 'manage')
  url.searchParams.append('access', 'view')
  if (cursor !== undefined) {
    url.searchParams.set('pagination_cursor', cursor)
  }
  // A redirect would carry the key to another address, so it is an error.
  const res = await fetchImpl(url.href, {
    headers: { 'x-luma-api-key': key, Accept: 'application/json' },
    redirect: 'error',
    signal: AbortSignal.timeout(15_000),
  })
  if (!res.ok) {
    throw new Error(`Luma API answered ${String(res.status)}`)
  }
  const { entries, has_more: more, next_cursor: next } = (await res.json()) as LumaPage
  if (!more || next === undefined || page >= MAX_PAGES) {
    return entries
  }
  return [...entries, ...(await lumaEntries(fetchImpl, key, next, page + 1))]
}

/** The end of an event's Luma address; undefined when the address is not Luma's. */
export function lumaSlug(href: string): string | undefined {
  return /^https:\/\/(?:luma\.com|lu\.ma)\/([\w-]+)\/?(?:[?#].*)?$/u.exec(href)?.[1]
}

const HOUR = 3_600_000

/** An event's first and last day; one that ends in the small hours ends the evening before. */
function dates(e: LumaEntry): [Date, Date] {
  const start = new Date(e.start_at)
  return [start, new Date(Math.max(start.getTime(), Date.parse(e.end_at) - 5 * HOUR))]
}

const formatter =
  (timeZone: string) =>
  (d: Date, options: Intl.DateTimeFormatOptions): string =>
    new Intl.DateTimeFormat('en-GB', { timeZone, ...options }).format(d).replace('Sept', 'Sep')

/** "25 Sep 2026", "5 and 6 Dec 2026", "4 to 6 Dec 2026", "30 Nov to 1 Dec 2026" */
function dateOf(e: LumaEntry): string {
  const [start, end] = dates(e)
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

function placeOf(e: LumaEntry): Pick<LumaEvent, 'online' | 'place' | 'city'> {
  if (!['offline', 'missing'].includes(e.location_type)) {
    return { online: true }
  }
  const address = e.geo_address_json?.address ?? ''
  const city = e.geo_address_json?.city ?? ''
  if (city === '') {
    return { online: false, ...(address !== '' && e.location_visibility === 'public' && { place: address }) }
  }
  const shown = e.location_visibility === 'public' && address !== '' ? address : city
  return { online: false, city, place: shown.includes(city) ? shown : `${shown}, ${city}` }
}

function ticket(event: LumaEvent, e: LumaEntry): LumaTicket {
  const [start, end] = dates(e)
  const f = formatter(e.timezone)
  /** A part of the date once, or its first and last value when they differ. */
  const span = (options: Intl.DateTimeFormatOptions, between: string): string =>
    [...new Set([f(start, options), f(end, options)])].join(between)
  const clock = { hour: '2-digit', minute: '2-digit' } as const
  const zone = f(start, { timeZoneName: 'short' }).split(' ').at(-1) ?? ''
  const together = Date.parse(e.end_at) - start.getTime() < 48 * HOUR
  return {
    ...event,
    days:
      f(start, { month: 'numeric' }) === f(end, { month: 'numeric' })
        ? span({ day: 'numeric' }, '–')
        : f(start, { day: 'numeric' }),
    month: span({ month: 'long', year: 'numeric' }, ' to '),
    weekdays: span({ weekday: 'long' }, together ? ' and ' : ' to '),
    time: `${f(start, clock)} to ${f(new Date(e.end_at), clock)} (${zone})`,
    open: e.registration_open,
  }
}

const byStart = (a: LumaEvent, b: LumaEvent): number => Date.parse(a.starts) - Date.parse(b.starts)

/** The public events, split at `now` into the ones that are over and the ones that are not. */
export function lumaData(entries: readonly LumaEntry[], now: Date): LumaData {
  const events = entries.flatMap((e) => {
    const slug = lumaSlug(e.url)
    return e.visibility === 'public' && slug !== undefined
      ? [
          [
            {
              slug,
              href: `https://luma.com/${slug}`,
              title: e.name,
              starts: e.start_at,
              date: dateOf(e),
              ...placeOf(e),
            },
            e,
          ] as const,
        ]
      : []
  })
  const isOver = (e: LumaEntry): boolean => Date.parse(e.end_at) <= now.getTime()
  return {
    past: events
      .filter(([, e]) => isOver(e))
      .map(([event]) => event)
      .toSorted((a, b) => byStart(b, a)),
    // Of two that start together (an event and its online stream), the one in a place comes first.
    upcoming: events
      .filter(([, e]) => !isOver(e))
      .map(([event, e]) => ticket(event, e))
      .toSorted((a, b) => byStart(a, b) || Number(a.online) - Number(b.online)),
  }
}

/**
 * The sample's events with the live ones over them: a past event keeps its card if Luma stops listing
 * it. One still to come that Luma does not list is cancelled or private, so it is left out.
 */
export function overlay(sample: readonly LumaEntry[], live: readonly LumaEntry[], now: Date): LumaEntry[] {
  const known = new Set(live.map((e) => lumaSlug(e.url)))
  return [...live, ...sample.filter((e) => Date.parse(e.end_at) <= now.getTime() && !known.has(lumaSlug(e.url)))]
}

/**
 * The page's events: the live ones, or the sample when `live` fails or sends something unreadable.
 * Trouble at Luma must never stop a deploy, so nothing here rejects; `warn` says what happened.
 */
export async function lumaOrSample(
  sample: readonly LumaEntry[],
  live: () => Promise<LumaEntry[]>,
  now: Date,
  warn: (reason: string) => void,
): Promise<LumaData> {
  try {
    return lumaData(overlay(sample, await live(), now), now)
  } catch (error) {
    warn(error instanceof Error ? error.message : String(error))
    return lumaData(sample, now)
  }
}
