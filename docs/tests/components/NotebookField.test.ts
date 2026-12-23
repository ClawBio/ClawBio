// Component test for NotebookField: a hundred notebooks shared out over a study's steps.
import { mount } from '@vue/test-utils'
import { describe, expect, it } from 'vitest'
import NotebookField from '../../.vitepress/theme/components/NotebookField.vue'
import { groupsOf, pathsOf } from '../../.vitepress/theme/components/story/field.ts'

const left = [100, 70, 46, 5, 4]
const labels = { going: 'Going', lost: 'Lost' }
const classes = (step: number): (string | undefined)[] =>
  mount(NotebookField, { props: { left, labels, step } })
    .findAll('path')
    .map((p) => p.attributes('class'))

describe('notebook field', () => {
  it('shares the notebooks out over the steps, each used once', () => {
    expect(groupsOf(left)).toStrictEqual([30, 24, 41, 1, 4])

    const places = pathsOf(left)
      .join('')
      .match(/M\d+ \d+/gu)

    expect(new Set(places).size).toBe(100)
  })

  it("rounds the study's own counts to every hundred", () => {
    const counts = [22_578, 15_817, 10_388, 1203, 879]

    expect(counts.map((c) => Math.round((c / 22_578) * 100))).toStrictEqual(left)
  })

  it('marks what a step loses, fades what went before and keeps the last group green', () => {
    expect(classes(0)).toStrictEqual(['here', 'here', 'here', 'here', 'here'])
    expect(classes(2)).toStrictEqual(['gone', 'lost', 'here', 'here', 'here'])
    expect(classes(4)).toStrictEqual(['gone', 'gone', 'gone', 'lost', 'here'])
  })
})
