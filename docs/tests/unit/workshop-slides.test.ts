import { readFileSync } from 'node:fs'
import { join } from 'node:path'
import { describe, expect, it } from 'vitest'
import { DOCS } from '../../src/site.ts'

describe('the workshop slides', () => {
  it.each(['workshop-slides', 'workshop-gwas-slides'])('are counted and numbered in order: %s', (deck) => {
    const page = readFileSync(join(DOCS, 'home', deck, 'index.mdx'), 'utf8')
    const numbers = [...page.matchAll(/<DeckSlide index=\{(\d+)\}/gu)].map(([, index]) => Number(index))

    expect(numbers).toStrictEqual([...Array(Number(/total=\{(\d+)\}/u.exec(page)?.[1])).keys()])
  })
})
