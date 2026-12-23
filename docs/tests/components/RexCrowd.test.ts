// Component test for RexCrowd: people as small rexes, in groups.
import { mount } from '@vue/test-utils'
import { describe, expect, it } from 'vitest'
import RexCrowd from '../../.vitepress/theme/components/RexCrowd.vue'
import { violations } from './browser.ts'

describe('rex crowd', () => {
  it('draws one small rex for each person in the crowd', async () => {
    expect.hasAssertions()

    const groups = [
      { label: 'Researchers', count: 5, ink: 'green' as const },
      { label: 'Others', count: 3 },
    ]
    const w = mount(RexCrowd, { props: { groups }, attachTo: document.body })

    expect(w.findAll('.rexes').map((g) => g.findAll('svg').length)).toStrictEqual([5, 3])
    expect(w.findAll('#crowd-rex')).toHaveLength(1)
    await expect(violations(w)).resolves.toStrictEqual([])
  })
})
