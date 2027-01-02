import type { Demo } from '../components/skills/timeline.ts'
import demos from './skill-demos.json' with { type: 'json' }
import type { Skill } from './skills.ts'

const words = {
  title: 'Example run',
  agent: 'Agent',
  type: 'Type / to run a skill',
  runs: 'Skill runs',
  load: 'Load skill',
  read: 'Read',
  starting: 'Starting',
  step: 'Step {n} of {total}',
  ran: 'Ran {total} steps',
  play: 'Play',
  pause: 'Pause',
  replay: 'Replay',
  result: 'Result: {result}',
}

export type Words = typeof words

const all = demos as unknown as Partial<Record<string, Omit<Demo, 'note'> & { note?: string }>>

export interface ExampleRun {
  name: string
  demo: Demo
  words: Words
}

export function demoOf(skill: Skill): ExampleRun | undefined {
  const demo = all[skill.name]
  if (!demo) {
    console.warn(`::warning::${skill.name} is missing from docs/src/data/skill-demos.json`)
  }
  const note = skill.maturity_tier === 'spec-only' ? 'Not built yet: shows the planned output' : 'Example data'
  return demo && { name: skill.cli_alias ?? skill.name, demo: { ...demo, note: demo.note ?? note }, words }
}
