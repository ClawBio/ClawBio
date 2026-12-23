// Component test for PixelRex: the pixel dinosaur of the herd and the race.
import { mount } from '@vue/test-utils'
import { describe, expect, it } from 'vitest'
import PixelRex from '../../.vitepress/theme/components/PixelRex.vue'

describe('pixel rex', () => {
  it('is a picture for the eye only, with a crown for the people who run the project', () => {
    const plain = mount(PixelRex, { props: { crown: false } })
    const crowned = mount(PixelRex, { props: { crown: true } })

    expect(plain.get('svg').attributes('aria-hidden')).toBe('true')
    expect(crowned.findAll('path').length + crowned.findAll('rect').length).toBeGreaterThan(
      plain.findAll('path').length + plain.findAll('rect').length,
    )
  })
})
