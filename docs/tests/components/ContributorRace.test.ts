// Component test for ContributorRace: the top contributors' race, each stopping at their commits.
import { mount } from '@vue/test-utils'
import { afterEach, describe, expect, it, vi } from 'vitest'
import ContributorRace from '../../.vitepress/theme/components/ContributorRace.vue'
import { browser } from './browser.ts'

const people = [
  { login: 'ada', url: 'https://github.com/ada', commits: 1200, role: 'Lead maintainer' },
  { login: 'grace', url: 'https://github.com/grace', commits: 300 },
]
const labels = { again: 'Race again', commits: 'commits: {count}' }

describe('commit race', () => {
  afterEach(() => {
    vi.unstubAllGlobals()
    vi.restoreAllMocks()
  })

  it('lists the runners in order with their commits', () => {
    browser()
    const w = mount(ContributorRace, { props: { people, labels } })

    expect(w.findAll('li a').map((a) => a.text())).toStrictEqual(['adaLead maintainer', 'grace'])
    expect(w.findAll('.sr-only').map((s) => s.text())).toStrictEqual(['commits: 1,200', 'commits: 300'])

    w.unmount()
  })

  it('runs once it is in view, and again on request', async () => {
    expect.hasAssertions()

    const page = browser()
    const w = mount(ContributorRace, { props: { people, labels } })
    page.show(false)

    expect(page.animated()).toBe(0)

    page.show(true)

    expect(page.animated()).toBe(2)
    expect(w.findAll('.running')).toHaveLength(2)

    await w.get('button').trigger('click')

    expect(page.animated()).toBe(4)

    page.finish()

    expect(w.findAll('.running')).toHaveLength(0)
  })

  it('has nothing to run without people', () => {
    const page = browser()
    mount(ContributorRace, { props: { people: [], labels } })
    page.show(true)

    expect(page.animated()).toBe(0)
  })

  it('stands at the finish under reduced motion', () => {
    const page = browser({ still: true })
    const w = mount(ContributorRace, { props: { people, labels } })
    page.show(true)

    expect(page.animated()).toBe(0)
    expect(w.findAll<HTMLElement>('.runner').every((r) => r.element.style.left !== '')).toBe(true)
  })
})
