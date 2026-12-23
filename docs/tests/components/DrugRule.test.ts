// Component test for DrugRule: the medicine, the code and the agents, one after another, and that
// the code it shows is the skill's own.
import { readFileSync } from 'node:fs'
import { mount } from '@vue/test-utils'
import { describe, expect, it } from 'vitest'
import DrugRule from '../../.vitepress/theme/components/DrugRule.vue'

const people = [
  { gene: 'Works', result: 'On', works: true },
  { gene: 'Broken', result: 'Off', works: false },
]
const rule = { medicine: 'Pill', people, file: 'a.py', code: ['x = {', '}'], agents: ['One', 'Two'], answer: 'avoid' }
const hidden = (step: number): number => mount(DrugRule, { props: { rule, step } }).findAll('.off').length

describe('drug rule', () => {
  it('adds a part at each step', () => {
    expect([hidden(0), hidden(1), hidden(2)]).toStrictEqual([2, 1, 0])
  })

  it('tells the gene that works from the one that does not', () => {
    const w = mount(DrugRule, { props: { rule, step: 0 } })

    expect(w.findAll('.person').map((p) => p.classes('works'))).toStrictEqual([true, false])
  })

  it('gives every agent the same answer', () => {
    const w = mount(DrugRule, { props: { rule, step: 2 } })

    expect(w.findAll('.agents p').map((p) => p.text())).toStrictEqual(['Oneavoid', 'Twoavoid'])
  })

  it("shows a rule that is in the skill's code", () => {
    const skill = readFileSync('../skills/pharmgx-reporter/pharmgx_reporter.py', 'utf8')

    expect(skill).toMatch(/"CYP2C19": \{[\s\S]*?"Poor Metabolizer": +\["\*2\/\*2"/u)
    expect(skill).toMatch(/"Clopidogrel": \{[^}]*"poor_metabolizer": "avoid"/u)
  })
})
