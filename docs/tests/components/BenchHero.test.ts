// Component test for BenchHero: the benchmark run as a rex of one square per test.
import { mount } from '@vue/test-utils'
import { describe, expect, it, vi } from 'vitest'
import BenchHero from '../../.vitepress/theme/components/BenchHero.vue'
import { firstStates, rexCells } from '../../.vitepress/theme/components/benchmarks/rex-cells.ts'
import { violations } from './browser.ts'

const rows = [
  { name: 'small', pass: 0, total: 2 },
  { name: 'large', pass: 3, total: 4 },
]
const labels = {
  summary: '3 of 6 tests pass',
  passed: 'Passed',
  failed: 'Failed',
  list: 'Results per skill',
  replay: 'Replay',
}
const first = { date: '5 Apr 2026', pass: 1, total: 5 }
const props = { rows, first, date: '26 Jul 2026', labels }

describe('benchmark hero', () => {
  it('draws a square per test, the failed ones hollow, the largest skill first', () => {
    const w = mount(BenchHero, { props })

    expect(w.findAll('rect')).toHaveLength(6)
    expect(w.findAll('rect.failed')).toHaveLength(3)
    expect(w.findAll('.skills strong').map((c) => c.text())).toStrictEqual(['3 / 4', '0 / 2'])
    expect(w.get('[role=img]').attributes('aria-label')).toBe('3 of 6 tests pass')
  })

  it('picks out the tests of the skill chosen or pointed at', async () => {
    expect.hasAssertions()

    const w = mount(BenchHero, { props })
    const [large, small] = w.findAll('.skills button')

    await large?.trigger('click')

    expect(large?.attributes('aria-pressed')).toBe('true')
    expect(w.findAll('.faint')).toHaveLength(2)

    await small?.trigger('pointerenter')

    expect(w.findAll('.faint')).toHaveLength(4)

    await small?.trigger('pointerleave')
    await large?.trigger('click')

    expect(w.findAll('.faint')).toHaveLength(0)
  })

  it('acts out the first audit, its failures and the fixes, and ends on the run as it is', async () => {
    expect.hasAssertions()

    vi.useFakeTimers()
    const w = mount(BenchHero, { props })
    const seen = (): string[] => [
      w.get('.run').text(),
      ...['passed', 'failed', 'untested'].map((s) => String(w.findAll(`rect.${s}`).length)),
    ]
    await w.get('.replay').trigger('click')

    expect(seen()).toStrictEqual(['5 Apr 2026 1 / 5', '0', '0', '6'])

    await vi.advanceTimersByTimeAsync(400)

    expect(seen()).toStrictEqual(['5 Apr 2026 1 / 5', '1', '0', '5'])

    await vi.advanceTimersByTimeAsync(1400)

    expect(seen()).toStrictEqual(['5 Apr 2026 1 / 5', '1', '4', '1'])

    await vi.advanceTimersByTimeAsync(1400)

    expect(seen()).toStrictEqual(['26 Jul 2026 3 / 6', '3', '3', '0'])
    expect(w.find('.bench-hero.fix').exists()).toBe(true)

    await vi.advanceTimersByTimeAsync(2000)

    expect(w.find('.bench-hero.rest').exists()).toBe(true)

    w.unmount()
    vi.useRealTimers()
  })

  it("keeps the first audit's own counts, whatever today's run has", () => {
    const now = Array.from({ length: 182 }, (_, i) => i % 9 === 0)
    const states = firstStates(now, { pass: 80, total: 140 })

    expect(['passed', 'failed', 'untested'].map((s) => states.filter((v) => v === s).length)).toStrictEqual([
      80, 60, 42,
    ])
  })

  it.each([1, 100, 182, 183, 260, 500])('has a square of its own for each of %i tests', (total) => {
    const { cells } = rexCells(total)

    expect(new Set(cells.map((c) => `${String(c.x)},${String(c.y)}`)).size).toBe(total)
  })

  it('has no accessibility violations', async () => {
    expect.hasAssertions()

    await expect(violations(mount(BenchHero, { props, attachTo: document.body }))).resolves.toStrictEqual([])
  })
})
