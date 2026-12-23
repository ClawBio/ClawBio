// What the Events page (home/events/index.md) passes to EventHero and EventWall.
import type { DinoName } from './dinos.ts'

export interface EventLink {
  text: string
  href: string
}

export interface Photo {
  src: string
  alt: string
  width: number
  height: number
}

/** The band under the first screen: a ticket when it has a date, else what to do meanwhile. */
export interface NextEvent {
  title: string
  text?: string
  links: EventLink[]
  /** "5–6", "December 2026", "Saturday and Sunday" */
  date?: { days: string; month: string; weekdays?: string }
  facts?: string[]
}

export interface PastEvent {
  /** A key of the labels' `kinds`. */
  kind: string
  date: string
  title: string
  /** The title's language when it is not the page's. */
  lang?: string
  place?: string
  /** Guests on Luma, where Luma shows them. */
  guests?: number
  /** A photo, or a word with a dinosaur (dinos.ts) in one of the poster inks, or all three. */
  poster: { word?: string; dino?: DinoName; photo?: string; ink?: 'bright' | 'pale' | 'deep' | 'plain' }
  links: EventLink[]
}

/** A past event in the front matter: what the page adds to one on Luma, or all of one that is not. */
export interface ListedEvent extends Partial<PastEvent> {
  /** The end of its Luma address. */
  luma?: string
  /** For one not on Luma: its day, YYYY-MM-DD. */
  starts?: string
}

export interface TicketLabels {
  /** The button while registration is open, and when it is not. */
  register: string
  details: string
  online: string
}

export interface WallLabels {
  /** The filter's name, "All", and each kind's plural. */
  show: string
  all: string
  kinds: Record<string, string>
  /** "{count} guests on Luma" */
  guests: string
  /** An event's link to Luma, and the place of one held online. */
  page: string
  online: string
  /** The last card, which leads to the calendar. */
  more: EventLink
}
