// Component test for ContributorHerd: the pen of pixel rexes, one per contributor.
import { mount } from '@vue/test-utils'
import type { VueWrapper } from '@vue/test-utils'
import type { Mock } from 'vitest'
import { afterEach, describe, expect, it, vi } from 'vitest'
import { nextTick } from 'vue'
import ContributorHerd from '../../.vitepress/theme/components/ContributorHerd.vue'
import type { Guest } from '../../.vitepress/theme/components/community/guest.ts'
import { DINOS } from '../../.vitepress/theme/components/community/dinos.ts'
import { browser, violations } from './browser.ts'

const people = [
  { login: 'ada', url: 'https://github.com/ada', commits: 1200, role: 'Lead maintainer' },
  { login: 'grace', url: 'https://github.com/grace', commits: 25 },
  { login: 'tu', url: 'https://github.com/tu', commits: 1 },
]
const labels = {
  hint: 'Choose a rex',
  rex: '{name}, commits: {count}',
  profile: 'GitHub profile',
  eaten: 'Eaten by',
  feed: 'Drop a DNA snack',
  meet: 'Meet a rex',
  burst: 'Every rex evolved',
}
const guest = (name: string): { guest: Guest } => ({ guest: { name, dino: DINOS[0], ink: 'rose' } })
const herd = (): VueWrapper => mount(ContributorHerd, { props: { people, labels }, attachTo: document.body })
const drop = async (w: VueWrapper, times = 1): Promise<void> => {
  for (let i = 0; i < times; i += 1) {
    // oxlint-disable-next-line no-await-in-loop -- one press after the other, as a visitor makes them
    await w.findAll('.buttons button')[1]?.trigger('click')
  }
}
/** The snacks in the pen: all but the two drawings they are copied from. */
const snacks = (w: VueWrapper): Element[] => [...(w.element as Element).querySelectorAll('.snack:not([hidden])')]
/** A stand-in for the canvas's brush, which happy-dom lacks: its fillRect. */
const canvas = (): Mock => {
  const fillRect = vi.fn<() => void>()
  const brush = {
    fillRect,
    setTransform: vi.fn<() => void>(),
    clearRect: vi.fn<() => void>(),
    createRadialGradient: () => ({ addColorStop: vi.fn<() => void>() }),
  }
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(brush as unknown as RenderingContext)
  return fillRect
}
const size = (): void => {
  vi.spyOn(HTMLElement.prototype, 'clientWidth', 'get').mockReturnValue(800)
  vi.spyOn(HTMLElement.prototype, 'clientHeight', 'get').mockReturnValue(400)
}

describe('contributor herd', () => {
  afterEach(() => {
    vi.unstubAllGlobals()
    vi.restoreAllMocks()
    document.body.innerHTML = ''
  })

  it('stands still while paused, on a page that gives it the button', async () => {
    expect.hasAssertions()

    const page = browser()
    const w = mount(ContributorHerd, {
      props: { people, labels: { ...labels, pause: 'Pause', play: 'Play' } },
      attachTo: document.body,
    })
    page.show(true)
    page.run(8000)
    await w.get('[data-pause]').trigger('click')
    page.run(100)
    const places = (): (string | undefined)[] => w.findAll('.walker').map((r) => r.attributes('style'))
    const before = places()
    page.run(8000)

    expect(places()).toStrictEqual(before)
    expect(w.find('.running').exists()).toBe(false)

    await w.get('[data-pause]').trigger('click')
    page.run(8000)

    expect(places()).not.toStrictEqual(before)

    w.unmount()
  })

  it('has one rex per contributor, bigger with more commits, that says who it is', async () => {
    expect.hasAssertions()

    browser()
    const w = herd()
    const rexes = w.findAll('.walker')

    expect(rexes.map((r) => r.attributes('data-name'))).toStrictEqual(['ada', 'grace', 'tu'])
    expect(rexes.map((r) => r.classes().find((c) => c.startsWith('size-')))).toStrictEqual([
      'size-5',
      'size-3',
      'size-0',
    ])
    expect(w.get('.bar p').text()).toBe('Choose a rex')

    await rexes[0]?.trigger('click')

    expect(w.get('.bar p').text()).toContain('Lead maintainer')
    expect(w.get('.bar p').text()).toContain('ada, commits: 1,200')
    expect(w.get('.bar a').attributes('href')).toBe('https://github.com/ada')

    await w.get('.buttons button').trigger('click')

    expect(w.get('.bar p').text()).toContain('grace, commits: 25')
    expect(w.findAll('.walker.met')).toHaveLength(1)
  })

  it('walks, and a snack dropped from the sky lands in front of a rex, which eats it', async () => {
    expect.hasAssertions()

    size()
    const page = browser()
    const w = herd()
    page.show(true)
    page.run(12_000)
    page.resize()
    const [first] = w.findAll('.walker')
    await first?.trigger('pointerover')
    await w.get('.ground').trigger('pointerover')
    await first?.trigger('pointerover')
    await w.get('.pen').trigger('pointerleave')
    await drop(w)
    const [snack] = snacks(w)

    // Above the pen's top edge, then on its way down.
    expect(snack?.getAttribute('style')).toMatch(/, -\d/u)

    const start = snack?.getAttribute('style')
    page.run(300)

    expect(snack?.getAttribute('style')).not.toBe(start)
    expect(w.get('.bar p').text()).toBe('Choose a rex')

    page.run(6000)
    await nextTick()

    expect(w.get('.bar p').text()).toMatch(/^Eaten by (?:ada|grace|tu), commits/u)
    expect(snacks(w)).toHaveLength(0)

    w.unmount()
  })

  it('has as many snacks at once as were dropped or laid, and all are eaten', async () => {
    expect.hasAssertions()

    size()
    const page = browser()
    const w = herd()
    page.show(true)
    await drop(w, 5)
    await w.get('.ground').trigger('click', { clientX: 300, clientY: 90 })
    await w.get('.ground').trigger('click', { clientX: 500, clientY: 350 })

    expect(snacks(w)).toHaveLength(7)
    // A snack laid on the ground stays where it was clicked.
    expect(snacks(w)[5]?.getAttribute('style')).toContain('translate(290.5px, 65.0px)')

    page.run(150)

    expect(snacks(w)[5]?.getAttribute('style')).toContain('translate(290.5px, 65.0px)')

    page.resize()
    page.run(40_000)

    expect(snacks(w)).toHaveLength(0)
  })

  it('rains more with fast drops, until a chromosome bursts and evolves every rex for a while', async () => {
    expect.hasAssertions()

    size()
    const page = browser()
    const drawn = canvas()
    const w = herd()
    page.show(true)
    await drop(w, 13)

    // More snacks than drops: the rain gets heavier.
    expect(snacks(w).length).toBeGreaterThan(13)

    page.run(50)

    // Not yet hot enough for the helix.
    expect(drawn).not.toHaveBeenCalled()

    await drop(w, 20)
    page.run(1500)

    expect(drawn.mock.calls.length).toBeGreaterThan(0)

    // It fades if the visitor stops.
    page.run(200_000)
    drawn.mockClear()
    page.run(500)

    expect(drawn).not.toHaveBeenCalled()
    expect(snacks(w)).toHaveLength(0)

    await drop(w, 40)
    page.run(1000)
    page.resize()
    // Nothing drops while it coils and beats; then there is a piece for every rex.
    await drop(w)
    page.run(1450)
    await nextTick()

    expect(w.get('.bar p').text()).toBe('Every rex evolved')
    expect(snacks(w)).toHaveLength(3)

    page.run(5000)
    await nextTick()

    expect(w.findAll('.walker.evolved')).toHaveLength(3)

    page.run(10_000)
    await nextTick()

    expect(w.findAll('.walker.evolved')).toHaveLength(0)
  })

  it('has no falling under reduced motion: a snack is there for a moment, then eaten', async () => {
    expect.hasAssertions()

    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] })
    size()
    const page = browser({ still: true })
    const drawn = canvas()
    const w = herd()
    page.show(true)
    await w.get('.ground').trigger('click', { clientX: 300, clientY: 300 })
    await drop(w)

    expect(snacks(w)).toHaveLength(2)

    vi.advanceTimersByTime(1000)
    await nextTick()

    expect(snacks(w)).toHaveLength(0)
    expect(w.get('.bar p').text()).toContain('Eaten by')

    await drop(w, 30)

    expect(drawn.mock.calls.length).toBeGreaterThan(0)

    await drop(w, 10)
    vi.advanceTimersByTime(1000)
    await nextTick()

    expect(w.findAll('.walker.evolved')).toHaveLength(3)

    vi.advanceTimersByTime(8000)
    await nextTick()

    expect(w.findAll('.walker.evolved')).toHaveLength(0)
    expect(page.animated()).toBe(0)

    await drop(w)
    w.unmount()
    vi.useRealTimers()
  })

  it('keeps clear of the words over it, and takes in a rex the visitor hatched', async () => {
    expect.hasAssertions()

    size()
    vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockReturnValue(120)
    vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockReturnValue(100)
    const page = browser({ still: true })
    const w = mount(ContributorHerd, {
      props: { people, labels: { ...labels, guest: '{name} the {kind}, yours' } },
      slots: { default: 'Every rex is a person' },
      attachTo: document.body,
    })
    page.show(true)
    page.resize()

    expect(w.classes()).toContain('tall')
    expect(w.get('.words').text()).toBe('Every rex is a person')

    await w.setProps(guest('Mo'))
    await nextTick()
    await w.setProps(guest('Bo'))
    await nextTick()
    await w.get('.ink-rose').trigger('click')

    expect(w.findAll('.walker')).toHaveLength(4)
    expect(w.get('.bar p').text()).toBe('Bo the T. rex, yours')

    await w.get('.buttons button').trigger('click')

    expect(w.get('.bar p').text()).toContain('ada')
  })

  it('has no accessibility violations', async () => {
    expect.hasAssertions()

    browser()

    await expect(violations(herd())).resolves.toStrictEqual([])
  })
})
