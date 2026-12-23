// Component test for EventWall: the Events page's past events and their filter.
import { mount } from '@vue/test-utils'
import type { VueWrapper } from '@vue/test-utils'
import { describe, expect, it, vi } from 'vitest'
import EventWall from '../../.vitepress/theme/components/EventWall.vue'

vi.mock('vitepress', () => ({ withBase: (p: string) => `/preview${p}` }))

const labels = {
  show: 'Show',
  all: 'All',
  kinds: { hackathon: 'Hackathons', online: 'Online' },
  guests: '{count} guests',
  page: 'Event page',
  online: 'Online',
  more: { text: 'See the calendar', href: 'https://luma.com/x' },
}
const events = [
  {
    kind: 'hackathon',
    date: '5 Dec 2026',
    title: 'First',
    place: 'Doha',
    guests: 1240,
    poster: { word: 'Doha', dino: 'rex' as const },
    links: [
      { text: 'Event page', href: 'https://luma.com/y' },
      { text: 'Slides', href: '/docs/presentations/x/index.html' },
      { text: 'Programme', href: '/docs/hackathon/' },
      { text: 'Photos', href: '#photos' },
    ],
  },
  { kind: 'online', date: '1 Jan 2026', title: 'Second', place: 'Zoom', poster: { photo: '/b.webp' }, links: [] },
]
const wall = (): VueWrapper => mount(EventWall, { props: { events, labels } })

describe('event wall', () => {
  it('shows every event, the newest large, and the calendar last', () => {
    const w = wall()

    expect(w.findAll('h3').map((h) => h.text())).toStrictEqual(['First', 'Second'])
    expect(w.findAll('.big')).toHaveLength(1)
    expect(w.get('.big').text()).toContain('1,240 guests')
    expect(w.findAll('.cards > li').at(-1)?.text()).toBe('See the calendar')
    expect(w.get('.big svg').attributes('viewBox')).toBe('0 0 144 112')
    expect(w.get('img').attributes('src')).toBe('/preview/b.webp')
  })

  it('opens other sites and slide decks in a new tab, pages in the same one', () => {
    const links = wall().findAll('.big .links a')

    expect(links.map((a) => a.attributes('target'))).toStrictEqual(['_blank', '_blank', undefined, undefined])
    expect(links.map((a) => a.attributes('href')).slice(2)).toStrictEqual(['/preview/docs/hackathon/', '#photos'])
  })

  it('filters by kind, with the count of each', async () => {
    expect.hasAssertions()

    const w = wall()
    const buttons = w.findAll('button')

    expect(buttons.map((b) => b.text())).toStrictEqual(['All 2', 'Hackathons 1', 'Online 1'])

    await buttons[2]?.trigger('click')

    expect(w.findAll('h3').map((h) => h.text())).toStrictEqual(['Second'])
    expect(w.find('.more').exists()).toBe(false)
    expect(buttons.map((b) => b.attributes('aria-pressed'))).toStrictEqual(['false', 'false', 'true'])
  })
})
