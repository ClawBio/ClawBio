// A skill's example run, second by second: the command is typed and sent, the skill's steps run, its
// picture draws itself and the answer comes in. `momentAt` gives what is on the screen at a time.
import { clamp } from './draw.ts'

/** One skill's example (.vitepress/data/skill-demos.json). */
export interface Demo {
  /** What the person asks. */
  ask: string
  /** The file they hand over. */
  file: string
  /** What the skill does with it. */
  steps: string[]
  /** The picture it ends in (visuals/index.ts) and that picture's settings. */
  visual: string
  settings: object
  /** The answer in one line. */
  result: string
  /** Where the example's values come from ("Example data"). */
  note: string
}

export interface Moment {
  typed: string
  sent: boolean
  answering: boolean
  /** Steps finished; the next one is running until all are. */
  done: number
  finished: boolean
  /** The picture's progress, 0 before it starts. */
  drawn: number
  answered: boolean
}

const SENT = 2.7
const ANSWERING = 3
const STEP = 0.7
const DRAWING = 3.2

const finishedAt = (steps: number): number => ANSWERING + 0.4 + steps * STEP
/** The whole run's length in seconds, with a pause to read the answer. */
export const lengthOf = (steps: number): number => finishedAt(steps) + 6.75

/** The run at `t` seconds: `command` typed, then `ask`, then `steps` steps. */
export function momentAt(t: number, command: string, ask: string, steps: number): Moment {
  const finished = finishedAt(steps)
  const typed =
    command.slice(0, 1 + Math.floor(command.length * clamp((t - 0.35) / 0.7))) +
    ` ${ask}`.slice(0, Math.floor((ask.length + 1) * clamp((t - 1.3) / 1.1)))
  return {
    typed: t < SENT ? typed : '',
    sent: t >= SENT,
    answering: t >= ANSWERING,
    done: Math.max(0, Math.min(steps, Math.floor((t - ANSWERING - 0.3) / STEP))),
    finished: t >= finished,
    drawn: clamp((t - finished - 0.35) / DRAWING),
    answered: t >= finished + 3.95,
  }
}
