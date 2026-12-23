// Component test for EventTrail: a year of events, walked by a rex on a map.
import { mount } from '@vue/test-utils'
import type { VueWrapper } from '@vue/test-utils'
import { afterEach, describe, expect, it, vi } from 'vitest'
import { nextTick } from 'vue'
import EventTrail from '../../.vitepress/theme/components/EventTrail.vue'
import type { Stop } from '../../.vitepress/theme/components/EventTrail.vue'
import { CITIES, along, roads } from '../../.vitepress/theme/components/community/map.ts'
import { browser, violations } from './browser.ts'

vi.mock('vitepress', () => ({ withBase: (path: string) => `/base${path}` }))

const stops: [Stop, ...Stop[]] = [
  {
    date: '1 Mar 2026',
    short: 'First',
    title: 'The first',
    venue: 'A hall',
    text: 'It began.',
    place: 'London',
    figure: '70 people',
    image: '/docs/a.webp',
    links: [
      { text: 'Slides', href: '/docs/presentations/a/index.html' },
      { text: 'Recap', href: '/docs/recap' },
    ],
  },
  { date: '2 Apr 2026', short: 'Call', title: 'The call', venue: 'Online', text: 'We spoke.', links: [] },
  {
    date: '3 May 2026',
    short: 'Third',
    title: 'The third',
    venue: 'A lab',
    text: 'It went on.',
    place: 'Cambridge',
    links: [{ text: 'Luma', href: 'https://luma.com/x' }],
  },
]
const labels = { play: 'Play', pause: 'Pause', online: 'Online', map: 'A map', list: 'Events' }
const trail = (): VueWrapper => mount(EventTrail, { props: { stops, labels }, attachTo: document.body })
const at = (city: keyof typeof CITIES): string => `translate(${String(CITIES[city].x)} ${String(CITIES[city].y)})`

/** Lays the page out so that it scrolls 1000 px past the map; the result scrolls to a point of the year. */
function pinned(): (year: number) => void {
  let y = 0
  vi.stubGlobal('scrollTo', ({ top }: { top: number }) => {
    y = top
  })
  vi.spyOn(globalThis, 'scrollY', 'get').mockImplementation(() => y)
  vi.spyOn(globalThis, 'getComputedStyle').mockReturnValue({ top: '0px' } as CSSStyleDeclaration)
  vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockImplementation(function height(this: HTMLElement) {
    return this.classList.contains('trail') ? 1500 : 500
  })
  vi.spyOn(HTMLElement.prototype, 'getBoundingClientRect').mockImplementation(function box(this: HTMLElement) {
    return new DOMRect(0, this.classList.contains('trail') ? -y : 0, 100, 100)
  })
  return (year) => {
    y = (1000 * year) / stops.length
  }
}

describe('event trail', () => {
  afterEach(() => {
    vi.useRealTimers()
    vi.unstubAllGlobals()
    vi.restoreAllMocks()
    document.body.innerHTML = ''
  })

  it('starts at the first event, with its links opening where they would in Markdown', () => {
    expect.hasAssertions()

    browser()
    const w = trail()
    const [slides, recap] = w.findAll('.links a')

    expect(w.get('.stop h3').text()).toBe('The first')
    expect(w.get('.stop img').attributes('src')).toBe('/base/docs/a.webp')
    expect(w.get('.figure').text()).toBe('70 people')
    expect(w.get('.city.on').text()).toBe('London')
    expect(w.get('.trek').attributes('transform')).toBe(at('London'))
    expect(slides?.attributes()).toMatchObject({ target: '_blank', rel: 'noopener' })
    expect(recap?.attributes()).toStrictEqual(expect.objectContaining({ href: '/base/docs/recap' }))
    expect(recap?.attributes('target')).toBeUndefined()
  })

  it('stays put for an online event, then walks to the next city', async () => {
    expect.hasAssertions()

    const page = browser()
    const w = trail()
    const buttons = w.findAll('.stops button')
    await buttons[1]?.trigger('click')

    expect(w.get('.online').text()).toBe('Online')
    expect(w.find('.city.on').exists()).toBe(false)
    expect(w.get('.trek').attributes('transform')).toBe(at('London'))

    await buttons[2]?.trigger('click')
    page.run(500)
    await nextTick()

    expect(w.get('.trek').attributes('transform')).toContain('scale(-1 1)')
    expect(w.get('.map').classes()).toContain('running')

    page.run(1500)
    await nextTick()

    expect(w.get('.trek').attributes('transform')).toContain(at('Cambridge'))
    expect(buttons.map((b) => b.attributes('aria-pressed'))).toStrictEqual(['false', 'false', 'true'])
  })

  it('plays the year to its end, and stops when asked', async () => {
    expect.hasAssertions()

    vi.useFakeTimers()
    browser({ still: true })
    const w = trail()
    const play = w.get('.play')
    await play.trigger('click')

    expect(play.text()).toBe('Pause')

    await vi.advanceTimersByTimeAsync(3200 * 2)

    expect(w.get('.stop h3').text()).toBe('The third')
    expect(w.get('.trek').attributes('transform')).toBe(at('Cambridge'))

    await vi.advanceTimersByTimeAsync(3200)

    expect(play.text()).toBe('Play')

    await play.trigger('click')
    await play.trigger('click')
    await vi.advanceTimersByTimeAsync(20_000)

    expect(play.text()).toBe('Play')
    expect(w.get('.stop h3').text()).toBe('The first')

    w.unmount()
  })

  it('draws one road between two cities, and walks it from end to end', () => {
    expect.hasAssertions()

    expect(roads(['London', 'London', 'Madrid', 'London', 'Doha'])).toHaveLength(2)
    expect(along(CITIES.London, CITIES.Doha, 0)).toStrictEqual({ x: CITIES.London.x, y: CITIES.London.y })
    expect(along(CITIES.London, CITIES.Doha, 1)).toStrictEqual({ x: CITIES.Doha.x, y: CITIES.Doha.y })
  })

  it('goes through the year with the page, and back', async () => {
    expect.hasAssertions()

    const page = browser()
    const to = pinned()
    const w = trail()
    const read = async (year: number): Promise<string> => {
      to(year)
      dispatchEvent(new Event('scroll'))
      page.run(50)
      await nextTick()
      return w.get('.stop h3').text()
    }

    await expect(read(0.9)).resolves.toBe('The first')
    await expect(read(1.6)).resolves.toBe('The call')
    expect(w.get('.map').classes()).toContain('running')
    expect(w.get('.stop').attributes('aria-live')).toBe('off')

    await expect(read(2.9)).resolves.toBe('The third')
    expect(w.get('.trek').attributes('transform')).toBe(`${at('Cambridge')} scale(-1 1)`)

    // Backwards, the rex turns round.
    await expect(read(2.4)).resolves.toBe('The third')
    expect(w.get('.trek').attributes('transform')).not.toContain('scale')
    await expect(read(1.2)).resolves.toBe('The first')
  })

  it('brings the page along when an event is chosen, without taking that for scrolling', async () => {
    expect.hasAssertions()

    const page = browser()
    pinned()
    const w = trail()
    await w.findAll('.stops button')[2]?.trigger('click')
    dispatchEvent(new Event('scroll'))
    page.run(2000)
    await nextTick()

    expect(scrollY).toBeCloseTo((1000 * 2.85) / 3)
    expect(w.get('.stop h3').text()).toBe('The third')
    expect(w.get('.stop').attributes('aria-live')).toBe('polite')
  })

  it('has no accessibility violations', async () => {
    expect.hasAssertions()

    browser()

    await expect(violations(trail())).resolves.toStrictEqual([])
  })
})
