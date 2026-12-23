// Component test for PixelCards: a drawing, words and links, in four layouts.
import { mount } from '@vue/test-utils'
import { describe, expect, it, vi } from 'vitest'
import PixelCards from '../../.vitepress/theme/components/PixelCards.vue'
import { DINOS } from '../../.vitepress/theme/components/community/dinos.ts'

vi.mock('vitepress', () => ({ withBase: (path: string) => `/base${path}` }))

describe('pixel cards', () => {
  const cards = [
    {
      title: 'A workshop',
      art: 'dna' as const,
      note: '2026',
      text: 'Words.',
      links: [{ text: 'Go', href: '/docs/a' }],
    },
    { title: 'A skill', dino: DINOS[2], text: 'Words.', link: '/docs/skills/a' },
    { title: 'A person', crown: true, text: 'Words.', links: [{ text: 'In', href: 'https://a.org', main: true }] },
    { title: 'You', open: true, text: 'Words.' },
  ]

  it('draws a picture, a species or a crowned rex, and links the title or a row of links', () => {
    const [workshop, skill, person, you] = mount(PixelCards, { props: { cards, layout: 'portrait' } }).findAll('.card')

    expect(workshop?.get('.note').text()).toBe('2026')
    expect(workshop?.get('.links a').attributes('href')).toBe('/base/docs/a')
    expect(skill?.get('.whole').attributes('transform')).toContain('scale(-1 1)')
    expect(skill?.get('h3 a').attributes('href')).toBe('/base/docs/skills/a')
    expect(person?.find('.crown').exists()).toBe(true)
    expect(person?.get('.main').attributes('target')).toBe('_blank')
    expect(you?.classes()).toContain('open')
  })

  it('draws a word, the lines of a command or a row of tests on tiles of their own size', () => {
    const tiles = [
      { title: 'A licence', text: '', word: 'MIT' },
      { title: 'A plugin', text: 'Words.', code: ['one', 'two'], size: 'wide' as const },
      { title: 'A benchmark', text: 'Words.', tests: { pass: 2, total: 3 } },
    ]
    const [licence, plugin, benchmark] = mount(PixelCards, { props: { cards: tiles, layout: 'mosaic' } }).findAll(
      '.card',
    )

    expect(licence?.get('.word').text()).toBe('MIT')
    expect(licence?.findAll('.words p')).toHaveLength(0)
    expect(plugin?.classes()).toContain('wide')
    expect(plugin?.findAll('code').map((c) => c.text())).toStrictEqual(['one', 'two'])
    expect(benchmark?.findAll('.tests i')).toHaveLength(3)
    expect(benchmark?.findAll('.failed')).toHaveLength(1)
  })
})
