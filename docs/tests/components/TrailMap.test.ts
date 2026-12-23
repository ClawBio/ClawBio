// Component test for TrailMap: the year's map, from the whole of it to London close up, and the walk across it.
import { mount } from '@vue/test-utils'
import { describe, expect, it } from 'vitest'
import TrailMap from '../../.vitepress/theme/components/TrailMap.vue'
import { SPOTS } from '../../.vitepress/theme/components/community/london.ts'
import { CITIES } from '../../.vitepress/theme/components/community/map.ts'
import { layers, pose } from '../../.vitepress/theme/components/community/walk.ts'
import type { Place } from '../../.vitepress/theme/components/community/walk.ts'
import { violations } from './browser.ts'

const map = (at: Place): ReturnType<typeof mount> =>
  mount(TrailMap, {
    props: {
      rex: pose(at, at, 0),
      route: ['London', 'Madrid'],
      at: { city: at.city, spot: at.spot },
      label: 'A map',
    },
    attachTo: document.body,
  })

describe('trail map', () => {
  it('shows the cities, or London close up', () => {
    const [world, london] = map({ city: 'Madrid' }).findAll('svg > g')
    const [away, close] = map({ city: 'London', spot: 'UCL' }).findAll('svg > g')

    expect(world?.get('.on').text()).toBe('Madrid')
    expect(world?.isVisible()).toBe(true)
    expect(london?.isVisible()).toBe(false)
    expect(close?.get('.on').text()).toBe('UCL')
    expect(close?.isVisible()).toBe(true)
    expect(away?.isVisible()).toBe(false)
  })

  it('has no accessibility violations', async () => {
    expect.hasAssertions()

    await expect(violations(map({ city: 'London' }))).resolves.toStrictEqual([])
  })
})

describe('the walk', () => {
  const london = { city: 'London' } as const
  const imperial = { city: 'London', spot: 'Imperial' } as const
  const kings = { city: 'London', spot: "King's" } as const
  const madrid = { city: 'Madrid' } as const

  it('walks between two parts of London on its own map', () => {
    expect(pose(imperial, kings, 0)).toMatchObject({ x: SPOTS.Imperial.x, y: SPOTS.Imperial.y, close: 1 })
    expect(pose(imperial, kings, 1)).toMatchObject({ x: SPOTS["King's"].x, y: SPOTS["King's"].y, left: false })
  })

  it('moves close on the way into London, and away on the way out', () => {
    expect([0, 0.5, 0.9, 1].map((part) => pose(madrid, imperial, part).close > 0)).toStrictEqual([
      false,
      false,
      true,
      true,
    ])
    expect(pose(imperial, madrid, 0)).toMatchObject({ x: SPOTS.Imperial.x, close: 1 })
    expect(pose(imperial, madrid, 1)).toMatchObject({ x: CITIES.Madrid.x, y: CITIES.Madrid.y, close: 0 })
  })

  it.each([
    ['into London', london, imperial],
    ['on the spot', imperial, imperial],
    ['across London', imperial, kings],
    ['out of London', kings, madrid],
    ['from abroad', madrid, imperial],
  ])('never jumps: %s', (_, from, to) => {
    const steps = Array.from(
      { length: 200 },
      (__, i) => [pose(from, to, i / 200), pose(from, to, (i + 1) / 200)] as const,
    )

    expect(Math.max(...steps.map(([a, b]) => Math.hypot(b.x - a.x, b.y - a.y)))).toBeLessThan(20)
  })

  it('shows one map or the other, and never neither', () => {
    expect(layers(0)).toMatchObject({ world: { opacity: 1 }, london: { opacity: 0 } })
    expect(layers(1)).toMatchObject({ world: { opacity: 0 }, london: { opacity: 1 } })
    expect([0.2, 0.4, 0.6, 0.8].every((c) => layers(c).world.opacity + layers(c).london.opacity >= 1)).toBe(true)
  })
})
