// Component test for SkillGraph: the catalogue's map of skills, its card, the list's filters, the full screen and dragging.
import { mount } from '@vue/test-utils'
import type { VueWrapper } from '@vue/test-utils'
import { afterEach, describe, expect, it, vi } from 'vitest'
import { nextTick } from 'vue'
import SkillGraph from '../../.vitepress/theme/components/SkillGraph.vue'
import { browser, violations } from './browser.ts'

vi.mock('vitepress', () => ({ withBase: (p: string) => `/preview${p}` }))

const skills = [
  { name: 'a', title: 'Skill A', theme: 'medicines', description: 'Does A', links: ['b', 'gone'] },
  { name: 'b', title: 'Skill B', theme: 'medicines', description: 'Does B' },
  { name: 'c', title: 'Skill C', theme: 'risk', description: 'Does C' },
]
const themes = [
  { id: 'medicines', name: 'Medicines' },
  { id: 'risk', name: 'Risk' },
]
const labels = {
  graph: 'Map of skills',
  full: 'Full screen',
  replay: 'Replay',
  close: 'Close',
  works: 'Works with',
  open: 'Open',
}
const list = { shown: ['a', 'b', 'c'], reading: '' }
// Rendered in place: the dialog is part of the same page.
const graph = (): VueWrapper =>
  mount(SkillGraph, {
    props: { skills, themes, labels, list },
    attachTo: document.body,
    global: { stubs: { teleport: true } },
  })
const point = (type: string, x: number, y = 0): void => {
  dispatchEvent(new PointerEvent(type, { clientX: x, clientY: y }))
}
const places = (w: VueWrapper): (string | undefined)[] => w.findAll('circle').map((c) => c.attributes('cx'))
/** To the nearest whole unit. */
const near = (w: VueWrapper): number[] => places(w).map((x) => Math.round(Number(x)))

describe('skill graph', () => {
  afterEach(() => {
    vi.unstubAllGlobals()
    vi.restoreAllMocks()
    document.body.innerHTML = ''
  })

  it('draws a dot per skill and a line per known link, and spreads them out when seen', async () => {
    expect.hasAssertions()

    const page = browser()
    const w = graph()

    expect(w.findAll('circle')).toHaveLength(3)
    expect(w.findAll('line')).toHaveLength(1)

    const settled = near(w)
    page.show(true)
    await nextTick()

    expect(near(w)).not.toStrictEqual(settled)

    page.run(20_000)
    await nextTick()

    expect(near(w)).toStrictEqual(settled)

    w.unmount()
  })

  it('shows a chosen skill, its neighbours and the way to its page', async () => {
    expect.hasAssertions()

    browser({ still: true })
    const w = graph()
    await w.findAll('circle')[0]?.trigger('pointerdown')
    point('pointerup', 0)
    await nextTick()

    expect(w.get('.card').text()).toContain('Does A')
    expect(w.get('.card .theme').text()).toBe('Medicines')
    expect(w.get('.card a').attributes('href')).toBe('/preview/docs/skills/a')
    expect(w.findAll('circle.lit')).toHaveLength(2)

    await w.get('.near button').trigger('click')

    expect(w.get('.card').text()).toContain('Does B')

    await w.get('.close').trigger('click')

    expect(w.find('.card').exists()).toBe(false)
  })

  it('fades what the list leaves out, and rings the card being read', async () => {
    expect.hasAssertions()

    browser({ still: true })
    const w = graph()

    expect(w.findAll('.off')).toHaveLength(0)

    await w.setProps({ list: { shown: ['a'], reading: 'a' } })

    expect(w.findAll('circle').map((c) => c.classes('off'))).toStrictEqual([false, true, true])
    expect(w.get('line').classes('off')).toBe(true)
    expect(w.findAll('circle').map((c) => c.classes('ring'))).toStrictEqual([true, false, false])
  })

  it('fills the screen and comes back', async () => {
    expect.hasAssertions()

    browser()
    vi.stubGlobal('innerWidth', 2000)
    vi.stubGlobal('innerHeight', 1000)
    const w = graph()

    expect(w.get('svg').attributes('viewBox')).toBe('0 0 1000 400')

    await w.get('.full').trigger('click')

    expect(w.get('dialog').element.open).toBe(true)
    expect(w.get('svg').attributes('viewBox')).toBe('0 0 1200 600')

    await w.get('.shut').trigger('click')
    await nextTick()

    expect(w.get('dialog').element.open).toBe(false)
    expect(w.get('svg').attributes('viewBox')).toBe('0 0 1000 400')
  })

  it('drags a dot without choosing it', async () => {
    expect.hasAssertions()

    const page = browser({ still: true })
    const w = graph()
    await nextTick()
    w.get('svg').element.getBoundingClientRect = () => new DOMRect(0, 0, 600, 640)
    page.show(true)
    await w.findAll('circle')[2]?.trigger('pointerdown', { clientX: 0, clientY: 0 })
    point('pointermove', 2)
    point('pointermove', 700, 200)
    page.run(50)
    await nextTick()

    expect(places(w)[2]).toBe('700')

    point('pointerup', 700, 200)
    page.run(500)
    await nextTick()

    expect(w.find('.card').exists()).toBe(false)
  })

  it('has no accessibility violations', async () => {
    expect.hasAssertions()

    browser({ still: true })

    await expect(violations(graph())).resolves.toStrictEqual([])
  })
})
