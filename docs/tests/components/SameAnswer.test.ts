// Component test for SameAnswer: what each run said about a medicine, and whether the two agree.
import { mount } from '@vue/test-utils'
import { describe, expect, it } from 'vitest'
import replay from '../../.vitepress/data/replay.json' with { type: 'json' }
import SameAnswer from '../../.vitepress/theme/components/SameAnswer.vue'
import { violations } from './browser.ts'

const labels = {
  medicine: 'Medicine',
  first: 'First',
  second: 'Second',
  match: 'Match',
  same: 'Same',
  differs: 'Different',
}
const answers = { avoid: 'Avoid', caution: 'Take care', standard: 'Usual dose', indeterminate: 'Not enough data' }

describe('same answer', () => {
  it('says which medicines got the same answer twice', () => {
    const medicines = [
      { name: 'A', use: 'x', first: 'avoid', second: 'avoid' },
      { name: 'B', use: 'y', first: 'avoid', second: 'standard' },
    ]
    const w = mount(SameAnswer, { props: { medicines, labels, answers, total: '1 of 2' } })

    expect(w.findAll('td.match').map((c) => c.text())).toStrictEqual(['Same', 'Different'])
    expect(w.findAll('.answer').map((c) => c.text())).toStrictEqual(['Avoid', 'Avoid', 'Avoid', 'Usual dose'])
  })

  it('shows the recorded runs, all the same, without accessibility violations', async () => {
    expect.hasAssertions()

    const { medicines, same, total } = replay
    const w = mount(SameAnswer, {
      props: { medicines, labels, answers, total: `${same} of ${total}` },
      attachTo: document.body,
    })

    expect(same).toBe(total)
    expect(w.findAll('.yes')).toHaveLength(medicines.length)
    await expect(violations(w)).resolves.toStrictEqual([])
  })
})
