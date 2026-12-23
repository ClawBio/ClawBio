import type { Dino } from './dinos.ts'

/** The colours a visitor's rex comes in; inks.css has each one's token. */
export const INKS = ['green', 'amber', 'rose', 'blue', 'violet', 'orange'] as const
export type Ink = (typeof INKS)[number]

/** A rex the visitor hatched (HatchRex.vue), as the herd shows it (ContributorHerd.vue). */
export interface Guest {
  name: string
  dino: Dino
  ink: Ink
}
