import { zeroToOne } from '../shared/numbers.ts'
export interface Demo {
  ask: string
  file: string
  steps: string[]
  visual: string
  settings: never
  result: string
  note: string
}

export interface Moment {
  typed: string
  sent: boolean
  answering: boolean
  done: number
  finished: boolean
  drawn: number
  answered: boolean
}

const SENT = 2.7
const ANSWERING = 3
const STEP = 0.7
const DRAWING = 3.2

const finishedAt = (steps: number): number => ANSWERING + 0.4 + steps * STEP
export const lengthOf = (steps: number): number => finishedAt(steps) + 6.75

export function momentAt(t: number, command: string, ask: string, steps: number): Moment {
  const finished = finishedAt(steps)
  const typed =
    command.slice(0, 1 + Math.floor(command.length * zeroToOne((t - 0.35) / 0.7))) +
    ` ${ask}`.slice(0, Math.floor((ask.length + 1) * zeroToOne((t - 1.3) / 1.1)))
  return {
    typed: t < SENT ? typed : '',
    sent: t >= SENT,
    answering: t >= ANSWERING,
    done: Math.max(0, Math.min(steps, Math.floor((t - ANSWERING - 0.3) / STEP))),
    finished: t >= finished,
    drawn: zeroToOne((t - finished - 0.35) / DRAWING),
    answered: t >= finished + 3.95,
  }
}
