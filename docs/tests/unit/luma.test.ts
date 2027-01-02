import { readFileSync } from 'node:fs'
import { getEntry } from 'astro:content'
import { describe, expect, it, vi } from 'vitest'
import { lumaData, lumaEntries, lumaOrSaved, lumaSlug, withSavedPast } from '../../src/data/luma.ts'
import type { LumaEntry } from '../../src/data/luma.ts'
import { nextEvent, wallEvents } from '../../src/components/events/events.ts'

const { entries: saved } = JSON.parse(
  readFileSync(new URL('../../src/data/luma-events.json', import.meta.url), 'utf8'),
) as { entries: LumaEntry[] }
const after = new Date('2026-12-22T00:00:00Z')
const during = new Date('2026-12-05T12:00:00Z')

const event = (over: Partial<LumaEntry> = {}): LumaEntry => ({
  name: 'An evening',
  start_at: '2027-01-29T18:00:00.000Z',
  end_at: '2027-01-29T20:00:00.000Z',
  timezone: 'Europe/London',
  url: 'https://luma.com/evening',
  online: false,
  place: '1 High Street, London',
  city: 'London',
  ...over,
})
const online = (over: Partial<LumaEntry> = {}): LumaEntry => {
  const { place, city, ...rest } = event({ online: true, ...over })
  return rest
}

const FEED = String.raw`BEGIN:VCALENDAR
VERSION:2.0
X-WR-CALNAME:ClawBio
BEGIN:VEVENT
DTSTART:20260618T110000Z
DTEND:20260618T160000Z
DTSTAMP:20261230T204916Z
ORGANIZER;CN="Manuel Corpas":MAILTO:calendar-invite@lu.ma
UID:evt-snOVOGRPku1L8PD@events.lu.ma
SUMMARY:ClawBio Hackathon: Agentic Genomics @ King's
DESCRIPTION:Get up-to-date information at: https://luma.com/xevi225p\n\nAd
 dress:\nSocial Genetic and Developmental Psychiatry Centre\nLondon, United
  Kingdom\n\nHosted by Manuel Corpas & Alfredo Iacoangeli
LOCATION:Social Genetic and Developmental Psychiatry Centre, Memory Ln, Lo
 ndon SE5 8AF, UK
GEO:51.4694606;-0.08845499999999999
SEQUENCE:220826956
STATUS:TENTATIVE
END:VEVENT
BEGIN:VEVENT
DTSTART:20260624T160000Z
DTEND:20260624T173000Z
SUMMARY:ClawBio × Genomic Intelligence: Agentic Genomics in Practice
DESCRIPTION:Get up-to-date information at: https://luma.com/6mov0cxa\n\nHo
 sted by Manuel Corpas & 3 others
LOCATION:https://luma.com/event/evt-4tCrQMbZE24zWbH
END:VEVENT
BEGIN:VEVENT
DTSTART:20270129T180000Z
DTEND:20270129T200000Z
SUMMARY:Genomes\, agents\; and a meal
DESCRIPTION:Get up-to-date information at: https://luma.com/made-up\n\nHosted by nobody
END:VEVENT
END:VCALENDAR
`
const closed = { title: 'Nothing', text: 'Later.', links: [{ text: 'Calendar', href: 'https://luma.com/clawbio' }] }
const words = { details: 'See it', online: 'Online' }
const labels = {
  show: 'Show',
  all: 'All',
  kinds: {},
  guests: '{count}',
  page: 'Event page',
  online: 'Online',
  more: { text: 'More', href: 'https://luma.com/clawbio' },
}

const date = (start: string, end: string): string | undefined =>
  lumaData([event({ start_at: start, end_at: end })], new Date('2030-01-01')).past[0]?.date

async function slugsOnEvents(): Promise<string[]> {
  const page = await getEntry('pages', 'events/index')
  return (page?.data.events ?? []).flatMap(({ luma }) => luma ?? [])
}

describe('luma feed', () => {
  it('gives the name, times, page and place of every event', () => {
    expect(lumaEntries(FEED)).toStrictEqual([
      {
        name: "ClawBio Hackathon: Agentic Genomics @ King's",
        start_at: '2026-06-18T11:00:00.000Z',
        end_at: '2026-06-18T16:00:00.000Z',
        timezone: 'UTC',
        url: 'https://luma.com/xevi225p',
        online: false,
        place: 'Social Genetic and Developmental Psychiatry Centre, Memory Ln, London SE5 8AF, UK',
      },
      {
        name: 'ClawBio × Genomic Intelligence: Agentic Genomics in Practice',
        start_at: '2026-06-24T16:00:00.000Z',
        end_at: '2026-06-24T17:30:00.000Z',
        timezone: 'UTC',
        url: 'https://luma.com/6mov0cxa',
        online: true,
      },
      {
        name: 'Genomes, agents; and a meal',
        start_at: '2027-01-29T18:00:00.000Z',
        end_at: '2027-01-29T20:00:00.000Z',
        timezone: 'UTC',
        url: 'https://luma.com/made-up',
        online: false,
      },
    ])
  })

  it('reads the same from lines that end as the standard says', () => {
    expect(lumaEntries(FEED.replaceAll('\n', '\r\n'))).toStrictEqual(lumaEntries(FEED))
  })

  it('may have no events, but is a calendar', () => {
    expect(lumaEntries('BEGIN:VCALENDAR\nEND:VCALENDAR\n')).toStrictEqual([])
    expect(() => lumaEntries('<!doctype html>')).toThrow('not a calendar')
  })

  it('gives an evening in Boston the date it has there, and no time, because the feed does not say the local one', () => {
    const boston = FEED.replace('20260618T110000Z', '20270130T000000Z')
      .replace('20260618T160000Z', '20270130T030000Z')
      .replace('GEO:51.4694606;-0.08845499999999999', 'GEO:42.3664;-71.0921')
    const [evening] = lumaData(lumaEntries(boston), after).upcoming.filter(({ slug }) => slug === 'xevi225p')

    expect(evening).toMatchObject({ date: '29 Jan 2027', weekdays: 'Friday' })
    expect(evening).not.toHaveProperty('time')
  })

  it('fails on an event without its Luma page', () => {
    expect(() => lumaEntries(FEED.replace('https://luma.com/6mov0cxa', 'our website'))).toThrow('no Luma page')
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

  it('keeps the saved past events, and takes the others from the feed', () => {
    const merged = withSavedPast(
      [event()],
      [event({ name: 'As the feed has it', timezone: 'UTC' }), event({ url: 'https://luma.com/new', name: 'New' })],
      new Date('2027-02-01'),
    )

    expect(merged.map((e) => [e.name, e.timezone])).toStrictEqual([
      ['An evening', 'Europe/London'],
      ['New', 'Europe/London'],
    ])
  })

  it('drops a saved event still to come that Luma no longer lists: it was cancelled', () => {
    expect(withSavedPast([event()], [], after)).toStrictEqual([])
  })
})

const upcoming = (...events: LumaEntry[]): ReturnType<typeof lumaData>['upcoming'] => lumaData(events, after).upcoming

describe('coming events', () => {
  it('come soonest first, one in a place before its online stream', () => {
    const later = event({ name: 'Later', start_at: '2027-02-01T18:00:00Z', end_at: '2027-02-01T20:00:00Z' })
    const stream = online({ name: 'Stream' })

    expect(upcoming(later, stream, event()).map((e) => e.title)).toStrictEqual(['An evening', 'Stream', 'Later'])
  })

  it('write the whole name of September', () => {
    const [autumn] = upcoming(event({ start_at: '2027-09-14T18:00:00Z', end_at: '2027-09-14T20:00:00Z' }))

    expect(autumn).toMatchObject({ month: 'September 2027', date: '14 Sep 2027' })
  })

  it('name both months of one that runs over a month’s end', () => {
    const [long] = upcoming(event({ start_at: '2027-01-29T09:00:00Z', end_at: '2027-02-02T17:00:00Z' }))

    expect(long).toMatchObject({ days: '29', month: 'January 2027 to February 2027', weekdays: 'Friday to Tuesday' })
  })
})

describe('trouble at Luma', () => {
  it.each([
    ['an error', async (): Promise<LumaEntry[]> => Promise.reject(new Error('Luma feed answered 500'))],
    ['an answer without events', async () => Promise.resolve(undefined as unknown as LumaEntry[])],
    ['a date nobody can read', async () => Promise.resolve([event({ start_at: 'soon' })])],
    ['an unknown time zone', async () => Promise.resolve([event({ timezone: 'Mars/Base' })])],
  ])('falls back to the saved events on %s', async (_, live) => {
    expect.hasAssertions()

    const reasons: string[] = []
    const warn = (reason: string): void => {
      reasons.push(reason)
    }

    await expect(lumaOrSaved(saved, live, after, warn)).resolves.toStrictEqual(lumaData(saved, after))
    expect(reasons).toHaveLength(1)
  })

  it('shows the live events otherwise', async () => {
    expect.hasAssertions()

    const warn = vi.fn<(reason: string) => void>()
    const data = await lumaOrSaved([], async () => Promise.resolve([event()]), after, warn)

    expect(data.upcoming.map((e) => e.title)).toStrictEqual(['An evening'])
    expect(warn).not.toHaveBeenCalled()
  })
})

describe('next event', () => {
  it('says so when none is coming', () => {
    expect(nextEvent(lumaData(saved, after), closed, words)).toStrictEqual(closed)
  })

  it('is the ticket of the soonest one, before its online stream', () => {
    expect(nextEvent(lumaData(saved, during), closed, words)).toStrictEqual({
      title: 'Agents for Precision Health: a ClawBio Hackathon in Doha',
      date: { days: '5–6', month: 'December 2026', weekdays: 'Saturday and Sunday' },
      facts: ['09:00 to 17:00 (GMT+3)', 'Sidra Medicine, Education City, Doha, Qatar'],
      links: [{ text: 'See it', href: 'https://luma.com/clawbio-mzh0' }, ...closed.links],
    })
  })

  it('has no time or place when the feed has none that readers can trust', () => {
    const next = nextEvent(lumaData(lumaEntries(FEED), after), closed, words)

    expect(next).toStrictEqual({
      title: 'Genomes, agents; and a meal',
      date: { days: '29', month: 'January 2027', weekdays: 'Friday' },
      facts: [],
      links: [{ text: 'See it', href: 'https://luma.com/made-up' }, ...closed.links],
    })
  })

  it('says that one is online', () => {
    expect(nextEvent(lumaData([online()], after), closed, words).facts).toStrictEqual([
      '18:00 to 20:00 (GMT)',
      'Online',
    ])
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
    const stream = online({ url: 'https://luma.com/stream' })
    const fresh = event({ url: 'https://luma.com/fresh', name: 'A Hackathon' })
    const listed = [{ luma: 'evening', links: [{ text: 'Stream', href: 'https://luma.com/stream' }] }]
    const cards = wallEvents(listed, lumaData([event(), stream, fresh], later), labels)

    expect(cards.map((c) => c.title)).toStrictEqual(['An evening', 'A Hackathon'])
    expect(cards[1]).toMatchObject({ kind: 'hackathon', place: '1 High Street, London', poster: { word: 'London' } })
  })

  it('names a plain card after its city, or else after where it takes place', () => {
    const stream = online({ url: 'https://luma.com/online' })
    const { city, ...noCity } = event({ url: 'https://luma.com/no-city' })
    const cards = wallEvents([], lumaData([event(), stream, noCity], later), labels)

    expect(cards.map((c) => `${c.kind} ${String(c.poster.word)}`).toSorted()).toStrictEqual([
      'meetup ClawBio',
      'meetup London',
      'online Online',
    ])
  })

  it('leaves out one that is still to come', () => {
    expect(wallEvents([{ luma: 'evening' }], lumaData([event()], after), labels)).toStrictEqual([])
  })

  it('lists only slugs that the saved knows', async () => {
    expect.hasAssertions()

    const listed = await slugsOnEvents()
    const known = new Set(saved.map((e) => lumaSlug(e.url)))

    expect(listed.length).toBeGreaterThan(0)
    expect(listed.filter((slug) => !known.has(slug))).toStrictEqual([])
  })
})
