// Joins the events from Luma (data/luma-events.data.ts) with what the Events page's front matter
// adds to them: a poster, guests, slides and recordings.
import type { LumaData, LumaEvent } from '../../../data/luma.ts'
import { DINOS } from './dinos.ts'
import type { DinoName } from './dinos.ts'
import type { EventLink, ListedEvent, NextEvent, PastEvent, TicketLabels, WallLabels } from './types.ts'

const INKS = ['bright', 'pale', 'deep', 'plain'] as const
const slugOf = (l: EventLink): string => l.href.replace(/^https:\/\/luma\.com\//u, '')

/** The card of an event nobody has written about yet: its city and a dinosaur, the same at every build. */
function plainCard(e: LumaEvent, labels: WallLabels): PastEvent {
  const names = Object.keys(DINOS).filter((name): name is DinoName => name in DINOS)
  const pick = Array.from(e.slug, (c) => c.codePointAt(0) ?? 0).reduce((a, b) => a + b, 0)
  const place = e.place ?? (e.online ? labels.online : undefined)
  const elsewhere = e.online ? 'online' : 'meetup'
  return {
    kind: /hackathon/iu.test(e.title) ? 'hackathon' : elsewhere,
    date: e.date,
    title: e.title,
    ...(place !== undefined && { place }),
    poster: {
      word: e.city ?? (e.online ? labels.online : 'ClawBio'),
      dino: names[pick % names.length] ?? 'rex',
      ink: INKS[pick % INKS.length] ?? 'bright',
    },
    links: [{ text: labels.page, href: e.href }],
  }
}

/** The past events, newest first: Luma's, with the page's additions, and the page's own. */
export function wallEvents(listed: readonly ListedEvent[], luma: LumaData, labels: WallLabels): PastEvent[] {
  const past = new Map(luma.past.map((e) => [e.slug, e]))
  const written = listed.flatMap(({ luma: slug, starts, ...own }) => {
    if (slug === undefined) {
      return [{ starts: starts ?? '', card: { kind: '', date: '', title: '', poster: {}, links: [], ...own } }]
    }
    const e = past.get(slug)
    // Still to come, or made private on Luma: no card. tests/unit/luma.test.ts catches a mistyped slug.
    return e === undefined
      ? []
      : [
          {
            starts: e.starts,
            card: {
              ...plainCard(e, labels),
              ...own,
              links: [{ text: labels.page, href: e.href }, ...(own.links ?? [])],
            },
          },
        ]
  })
  // A second Luma page of a listed event (its online stream) is one of its links, not a card.
  const covered = new Set(listed.flatMap((e) => [e.luma, ...(e.links ?? []).map((l) => slugOf(l))]))
  const fresh = luma.past
    .filter((e) => !covered.has(e.slug))
    .map((e) => ({ starts: e.starts, card: plainCard(e, labels) }))
  return [...written, ...fresh].toSorted((a, b) => Date.parse(b.starts) - Date.parse(a.starts)).map(({ card }) => card)
}

/** The band under the first screen: the next event's ticket, or `closed` when none is coming. */
export function nextEvent(luma: LumaData, closed: NextEvent, labels: TicketLabels): NextEvent {
  const [e] = luma.upcoming
  if (e === undefined) {
    return closed
  }
  const place = e.place ?? (e.online ? labels.online : undefined)
  return {
    title: e.title,
    date: { days: e.days, month: e.month, weekdays: e.weekdays },
    facts: [e.time, ...(place === undefined ? [] : [place])],
    links: [{ text: e.open ? labels.register : labels.details, href: e.href }, ...closed.links],
  }
}
