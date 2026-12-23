// Component test for SkillSkyline: a tower for each theme, a square for each skill, and the example
// skills that light a tower.
import { readFileSync } from 'node:fs'
import { mount } from '@vue/test-utils'
import matter from 'gray-matter'
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest'
import { nextTick } from 'vue'
import graph from '../../.vitepress/data/skill-graph.json' with { type: 'json' }
import SkillSkyline from '../../.vitepress/theme/components/SkillSkyline.vue'
import { browser, violations } from './browser.ts'

const towers = [
  { id: 'risk', name: 'Risk', skills: 2, demo: 2, names: ['a'] },
  { id: 'lab', name: 'Lab', skills: 5, demo: 4, names: ['b'] },
  { id: 'cancer', name: 'Cancer', skills: 3, demo: 3, names: ['c'] },
]
const labels = {
  summary: '10 skills in 3 themes',
  demo: 'Has demo data',
  none: 'No demo data',
  next: 'Next',
  where: 'in {agent}',
  ran: 'Ran',
}
const examples = [
  { ask: 'Is it safe?', skill: 'a', result: 'Yes' },
  { ask: 'What is it?', skill: 'c', result: 'A cell' },
]
const props = { towers, labels, examples }

describe('skill skyline', () => {
  beforeEach(() => {
    vi.useFakeTimers({ toFake: ['setInterval', 'clearInterval'] })
    browser()
  })

  afterEach(() => {
    vi.useRealTimers()
    vi.unstubAllGlobals()
  })

  it('stands the tallest in the middle with the rex on it, and outlines the skills without demo data', () => {
    const w = mount(SkillSkyline, { props })

    expect(w.findAll('.tower').map((t) => t.get('span').text())).toStrictEqual(['Cancer', 'Lab', 'Risk'])
    expect(w.findAll('.squares i')).toHaveLength(10)
    expect(w.findAll('.squares .none')).toHaveLength(1)
    expect(w.findAll('.rex-seat')).toHaveLength(1)
  })

  it('lights the tower of the skill whose turn it is and seats the rex on it', async () => {
    expect.hasAssertions()

    const w = mount(SkillSkyline, { props })

    expect(w.findAll('.dim')).toHaveLength(0)
    expect(w.get('.lab').find('.rex-seat').exists()).toBe(true)

    vi.advanceTimersByTime(38 * 33)
    await nextTick()

    expect(w.get('.turn').text()).toBe('a Yes')
    expect(w.findAll('.dim')).toHaveLength(2)
    expect(w.get('.tower.risk').find('.rex-seat').exists()).toBe(true)

    w.unmount()
  })

  it('gives turns to skills that are in the library', () => {
    const page = matter(readFileSync('home/index.md', 'utf8')).data as { examples: { skill: string }[] }

    expect(page.examples.filter((e) => !(e.skill in graph.skills))).toStrictEqual([])
  })

  it('has no accessibility violations', async () => {
    expect.hasAssertions()

    vi.useRealTimers()

    await expect(violations(mount(SkillSkyline, { props, attachTo: document.body }))).resolves.toStrictEqual([])
  })
})
