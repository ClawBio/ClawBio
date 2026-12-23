// The Events page's events: Luma's API (data/luma.ts) and the page's additions (events/from-luma.ts).
import { readFileSync } from 'node:fs'
import matter from 'gray-matter'
import { describe, expect, it, vi } from 'vitest'
import { lumaData, lumaEntries, lumaOrSample, lumaSlug, overlay } from '../../.vitepress/data/luma.ts'
import type { LumaEntry, LumaPage } from '../../.vitepress/data/luma.ts'
import { nextEvent, wallEvents } from '../../.vitepress/theme/components/events/from-luma.ts'

const sample = (
  JSON.parse(readFileSync(new URL('../../.vitepress/data/luma-events.json', import.meta.url), 'utf8')) as LumaPage
).entries
const after = new Date('2026-12-22T00:00:00Z')
const during = new Date('2026-12-05T12:00:00Z')

/** An event as Luma's API sends it, with private fields the site must not publish. */
const event = (over: Partial<LumaEntry> = {}): LumaEntry =>
  ({
    platform: 'luma',
    id: 'evt-1',
    name: 'An evening',
    start_at: '2027-01-29T18:00:00.000Z',
    end_at: '2027-01-29T20:00:00.000Z',
    timezone: 'Europe/London',
    url: 'https://luma.com/evening',
    visibility: 'public',
    location_type: 'offline',
    location_visibility: 'public',
    registration_open: true,
    geo_address_json: { address: '1 High Street', city: 'London' },
    meeting_url: 'https://zoom.example/secret',
    submitted_by: { email: 'someone@example.org' },
    ...over,
  }) as LumaEntry
const closed = { title: 'Nothing', text: 'Later.', links: [{ text: 'Calendar', href: 'https://luma.com/clawbio' }] }
const words = { register: 'Register', details: 'See it', online: 'Online' }
const labels = {
  show: 'Show',
  all: 'All',
  kinds: {},
  guests: '{count}',
  page: 'Event page',
  online: 'Online',
  more: { text: 'More', href: 'https://luma.com/clawbio' },
}

/** The date shown for an event from `start` to `end`. */
const date = (start: string, end: string): string | undefined =>
  lumaData([event({ start_at: start, end_at: end })], new Date('2030-01-01')).past[0]?.date

describe('luma api', () => {
  it('follows the pages with the key in its header, and refuses redirects', async () => {
    expect.hasAssertions()

    const pages: LumaPage[] = [
      { entries: [event()], has_more: true, next_cursor: 'c2' },
      { entries: [event({ name: 'Second' })], has_more: false },
    ]
    const fetchImpl = vi.fn<(url: string, init: RequestInit) => Promise<Response>>(() =>
      Promise.resolve(Response.json(pages.shift())),
    )
    const entries = await lumaEntries(fetchImpl, 'k')

    expect(entries.map((e) => e.name)).toStrictEqual(['An evening', 'Second'])
    expect(fetchImpl.mock.calls[1]?.[0]).toContain('pagination_cursor=c2')
    expect(fetchImpl.mock.calls[0]?.[0]).not.toContain('key')
    expect(fetchImpl.mock.calls[0]?.[1]).toMatchObject({ headers: { 'x-luma-api-key': 'k' }, redirect: 'error' })
  })

  it('fails on an error answer', async () => {
    expect.hasAssertions()

    await expect(lumaEntries(() => Promise.resolve(new Response('', { status: 401 })), 'k')).rejects.toThrow('401')
  })

  it('knows a Luma address from any other', () => {
    expect(
      ['https://luma.com/a-1', 'https://lu.ma/b?x=1', 'https://evil.test/c'].map((u) => lumaSlug(u)),
    ).toStrictEqual(['a-1', 'b', undefined])
  })
})

describe('luma events', () => {
  it('writes dates in the event’s own time zone', () => {
    expect(date('2026-09-14T16:30:00Z', '2026-09-14T18:00:00Z')).toBe('14 Sep 2026')
    expect(date('2026-09-14T20:00:00Z', '2026-09-15T01:00:00Z')).toBe('14 Sep 2026')
    expect(date('2026-12-05T09:00:00Z', '2026-12-06T17:00:00Z')).toBe('5 and 6 Dec 2026')
    expect(date('2026-12-04T09:00:00Z', '2026-12-06T17:00:00Z')).toBe('4 to 6 Dec 2026')
    expect(date('2026-11-30T09:00:00Z', '2026-12-01T17:00:00Z')).toBe('30 Nov to 1 Dec 2026')
  })

  it('publishes public events only, without private fields or guest-only addresses', () => {
    const data = lumaData(
      [
        event({ location_visibility: 'guests-only' }),
        event({ visibility: 'private', url: 'https://luma.com/hidden' }),
        event({ visibility: 'members-only', url: 'https://luma.com/members' }),
      ],
      after,
    )
    const text = JSON.stringify(data)

    expect(data.upcoming.map((e) => e.place)).toStrictEqual(['London'])
    expect(text).not.toMatch(/High Street|zoom\.example|example\.org|hidden|members/u)
  })

  it('keeps a past event Luma no longer lists, and takes the live version of the others', () => {
    const gone = event({ url: 'https://luma.com/gone' })
    const merged = overlay([event(), gone], [event({ name: 'Renamed' })], new Date('2027-02-01'))

    expect(merged.map((e) => e.name)).toStrictEqual(['Renamed', 'An evening'])
  })

  it('drops an event still to come that Luma no longer lists: it was cancelled', () => {
    expect(overlay([event()], [], after)).toStrictEqual([])
  })
})

/** The events still to come, as the page gets them. */
const upcoming = (...events: LumaEntry[]): ReturnType<typeof lumaData>['upcoming'] => lumaData(events, after).upcoming

describe('coming events', () => {
  it('come soonest first, one in a place before its online stream', () => {
    const later = event({ name: 'Later', start_at: '2027-02-01T18:00:00Z', end_at: '2027-02-01T20:00:00Z' })
    const stream = event({ name: 'Stream', location_type: 'zoom', geo_address_json: null })

    expect(upcoming(later, stream, event()).map((e) => e.title)).toStrictEqual(['An evening', 'Stream', 'Later'])
  })

  it('name both months of one that runs over a month’s end', () => {
    const [long] = upcoming(event({ start_at: '2027-01-29T09:00:00Z', end_at: '2027-02-02T17:00:00Z' }))

    expect(long).toMatchObject({ days: '29', month: 'January 2027 to February 2027', weekdays: 'Friday to Tuesday' })
  })

  it('show the address of a place without a city, when it is public', () => {
    const address = { address: 'A field in Kent' }
    const places = upcoming(
      event({ geo_address_json: address }),
      event({ geo_address_json: address, location_visibility: 'guests-only' }),
    ).map((e) => e.place)

    expect(places).toStrictEqual(['A field in Kent', undefined])
  })
})

describe('trouble at Luma', () => {
  it.each([
    ['an error', (): Promise<LumaEntry[]> => Promise.reject(new Error('Luma API answered 500'))],
    ['an answer without events', () => Promise.resolve(undefined as unknown as LumaEntry[])],
    ['a date nobody can read', () => Promise.resolve([event({ start_at: 'soon' })])],
    ['an unknown time zone', () => Promise.resolve([event({ timezone: 'Mars/Base' })])],
  ])('falls back to the sample on %s', async (_, live) => {
    expect.hasAssertions()

    const reasons: string[] = []
    const warn = (reason: string): void => {
      reasons.push(reason)
    }

    await expect(lumaOrSample(sample, live, after, warn)).resolves.toStrictEqual(lumaData(sample, after))
    expect(reasons).toHaveLength(1)
  })

  it('shows the live events otherwise', async () => {
    expect.hasAssertions()

    const warn = vi.fn<(reason: string) => void>()
    const data = await lumaOrSample([], () => Promise.resolve([event({ geo_address_json: {} })]), after, warn)

    expect(data.upcoming.map((e) => e.title)).toStrictEqual(['An evening'])
    expect(warn).not.toHaveBeenCalled()
  })
})

describe('next event', () => {
  it('says so when none is coming', () => {
    expect(nextEvent(lumaData(sample, after), closed, words)).toStrictEqual(closed)
  })

  it('is the ticket of the soonest one, before its online stream', () => {
    expect(nextEvent(lumaData(sample, during), closed, words)).toStrictEqual({
      title: 'Agents for Precision Health: a ClawBio Hackathon in Doha',
      date: { days: '5–6', month: 'December 2026', weekdays: 'Saturday and Sunday' },
      facts: ['09:00 to 17:00 (GMT+3)', 'Sidra Medicine, Education City, Doha, Qatar'],
      links: [{ text: 'See it', href: 'https://luma.com/clawbio-mzh0' }, ...closed.links],
    })
  })

  it('offers registration while it is open', () => {
    const online = event({ location_type: 'zoom', geo_address_json: null })
    const next = nextEvent(lumaData([online], after), closed, words)

    expect(next.links[0]?.text).toBe('Register')
    expect(next.facts).toStrictEqual(['18:00 to 20:00 (GMT)', 'Online'])
  })
})

describe('past events', () => {
  const later = new Date('2027-02-01')

  it('joins Luma’s facts with the page’s additions, newest first', () => {
    const cards = wallEvents(
      [
        { starts: '2027-01-30', kind: 'meetup', date: '30 Jan 2027', title: 'Not on Luma', poster: {}, links: [] },
        { luma: 'evening', place: 'A better name', guests: 5, links: [{ text: 'Slides', href: '/s' }] },
      ],
      lumaData([event()], later),
      labels,
    )

    expect(cards.map((c) => c.title)).toStrictEqual(['Not on Luma', 'An evening'])
    expect(cards[1]).toMatchObject({ date: '29 Jan 2027', place: 'A better name', guests: 5 })
    expect(cards[1]?.links.map((l) => l.text)).toStrictEqual(['Event page', 'Slides'])
  })

  it('gives a new event a plain card, but not the stream of a listed one', () => {
    const stream = event({ url: 'https://luma.com/stream', location_type: 'zoom', geo_address_json: null })
    const fresh = event({ url: 'https://luma.com/fresh', name: 'A Hackathon' })
    const listed = [{ luma: 'evening', links: [{ text: 'Stream', href: 'https://luma.com/stream' }] }]
    const cards = wallEvents(listed, lumaData([event(), stream, fresh], later), labels)

    expect(cards.map((c) => c.title)).toStrictEqual(['An evening', 'A Hackathon'])
    expect(cards[1]).toMatchObject({ kind: 'hackathon', place: '1 High Street, London', poster: { word: 'London' } })
  })

  it('names a plain card after its city, or else after where it takes place', () => {
    const online = event({ url: 'https://luma.com/online', location_type: 'zoom', geo_address_json: null })
    const secret = event({ url: 'https://luma.com/secret', geo_address_json: null })
    const cards = wallEvents([], lumaData([event(), online, secret], later), labels)

    expect(cards.map((c) => `${c.kind} ${String(c.poster.word)}`).toSorted()).toStrictEqual([
      'meetup ClawBio',
      'meetup London',
      'online Online',
    ])
  })

  it('leaves out one that is still to come, or that Luma has made private', () => {
    const hidden = overlay([event()], [event({ visibility: 'private' })], later)

    expect(wallEvents([{ luma: 'evening' }], lumaData([event()], after), labels)).toStrictEqual([])
    expect(wallEvents([{ luma: 'evening' }], lumaData(hidden, later), labels)).toStrictEqual([])
  })

  it('lists only slugs that the sample knows', () => {
    const page = matter(readFileSync(new URL('../../home/events/index.md', import.meta.url), 'utf8'))
    const listed = (page.data as { events: { luma?: string }[] }).events
      .map((e) => e.luma)
      .filter((slug) => slug !== undefined)
    const known = new Set(sample.map((e) => lumaSlug(e.url)))

    expect(listed.length).toBeGreaterThan(0)
    expect(listed.filter((slug) => !known.has(slug))).toStrictEqual([])
  })
})
