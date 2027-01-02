import { h } from 'vue'
import type { FunctionalComponent, VNode } from 'vue'

export const withShortSeptember = (date: string): string => date.replace(/\bSept\b/u, 'Sep')

export const siteDate = (iso: string): string =>
  withShortSeptember(
    new Date(iso).toLocaleDateString('en-GB', { day: 'numeric', month: 'short', year: 'numeric', timeZone: 'UTC' }),
  )

const QUOTED = /"[^"]+"|(?<![\p{L}\p{N}])'[^']+'(?![\p{L}\p{N}])/gu
const wordCount = (text: string): number => text.trim().split(/\s+/u).length

export function splitQuotes(text: string): string[] {
  const parts = ['']
  let from = 0
  for (const m of text.matchAll(QUOTED)) {
    if (wordCount(m[0]) >= 3) {
      parts[parts.length - 1] = text.slice(from, m.index)
      from = m.index + m[0].length
      parts.push(m[0], '')
    }
  }
  parts[parts.length - 1] = text.slice(from)
  return parts
}

const breakableAfterSlashes = (text: string): (string | VNode)[] =>
  text
    .split(/(\S{24,})/u)
    .flatMap((run, n) =>
      n % 2 === 0 ? [run] : run.split(/(?<=\/)/u).flatMap((word, at) => (at === 0 ? [word] : [h('wbr'), word])),
    )

export const QuotedText: FunctionalComponent<{ text: string }> = ({ text }) =>
  splitQuotes(text).flatMap((part, n) => (n % 2 === 1 ? h('q', part) : breakableAfterSlashes(part)))
QuotedText.props = ['text']

const LETTERS_BEFORE_HYPHEN = new Map([
  ['Conversational', 8],
  ['dependencies', 8],
  ['implementation', 8],
  ['interpretation', 8],
  ['Interpretation', 8],
  ['pharmacogenomics', 8],
  ['comparison', 7],
  ['Deployment', 6],
  ['precomputed', 6],
  ['Intermediate', 5],
])
const SOFT_HYPHEN = '\u{AD}'

const hyphenate = (text: string): string =>
  text.replaceAll(/[a-z]{10,}/giu, (word) => {
    const letters = LETTERS_BEFORE_HYPHEN.get(word)
    return letters === undefined ? word : `${word.slice(0, letters)}${SOFT_HYPHEN}${word.slice(letters)}`
  })

export const hyphenated = <T extends { title: string; details: string }>(cards: T[]): T[] =>
  cards.map((card) => ({ ...card, title: hyphenate(card.title), details: hyphenate(card.details) }))

export const fill = (text: string, values: Record<string, string | number>): string =>
  text.replaceAll(/\{(\w+)\}/gu, (m, k: string) => String(values[k] ?? m))
