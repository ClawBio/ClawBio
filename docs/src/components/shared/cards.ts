import type { Dino } from './dinos.ts'
import type { Link } from './links.ts'
import type { PixelArt } from './pixel-art.ts'

export interface Card {
  title: string
  text: string
  note?: string
  art?: PixelArt
  dino?: Dino | undefined
  crown?: boolean
  link?: string
  links?: readonly Link[]
  word?: string
  code?: readonly string[]
  tests?: { pass: number; total: number }
  size?: 'big' | 'wide'
}

export interface Rule {
  medicine: string
  people: readonly { gene: string; result: string; works: boolean }[]
  file: string
  code: readonly string[]
  agents: readonly string[]
  answer: string
}

export interface Person {
  login: string
  url: string
  commits: number
  role?: string | undefined
}
