// Component test for SourceBelt: the landing page's two drifting rows of evidence sources.
import { mount } from '@vue/test-utils'
import { describe, expect, it, vi } from 'vitest'
import SourceBelt from '../../.vitepress/theme/components/SourceBelt.vue'

vi.mock('vitepress', () => ({ withBase: (p: string) => `/preview${p}` }))

const sources = ['CPIC', 'ClinVar', 'gnomAD'].map((name) => ({
  name,
  text: `What ${name} holds`,
  art: 'dna' as const,
  link: '/docs/skills/x',
}))

describe('source belt', () => {
  it('shows every source once to a reader and links it to its skill', () => {
    const w = mount(SourceBelt, { props: { sources, label: 'Sources' } })
    const read = w.findAll('ul:not([aria-hidden="true"]) a')

    expect(read.map((a) => a.get('b').text())).toStrictEqual(['CPIC', 'ClinVar', 'gnomAD'])
    expect(read[0]?.attributes('href')).toBe('/preview/docs/skills/x')
    expect(w.findAll('.belt')).toHaveLength(2)
  })

  it('keeps the repeat that hides the seam out of the tab order', () => {
    const w = mount(SourceBelt, { props: { sources, label: 'Sources' } })

    expect(w.findAll('ul[aria-hidden="true"] a').every((a) => a.attributes('tabindex') === '-1')).toBe(true)
  })
})
