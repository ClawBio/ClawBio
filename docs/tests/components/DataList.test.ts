// Component test for DataList: the site's one searchable list (skill catalog cards, leaderboard table).
import { mount } from '@vue/test-utils'
import { nextTick } from 'vue'
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest'
import DataList from '../../.vitepress/theme/components/DataList.vue'
import type { ListItem } from '../../.vitepress/theme/components/data-list.ts'

vi.mock('vitepress', () => ({ withBase: (p: string) => p }))

const Badge = { props: ['text', 'type'], template: '<span class="badge">{{ text }}</span>' }
const labels = {
  filter: 'Filter skills',
  search: 'Search skills',
  placeholder: 'Try…',
  reset: 'Reset',
  count: '{shown} of {total} skills',
  list: 'Skills',
  tags: 'Tags:',
  read: 'Read the {name} documentation',
}
const items: ListItem[] = [
  {
    id: 'pharmgx-reporter',
    title: 'pharmgx-reporter',
    link: '/docs/skills/pharmgx-reporter',
    meta: ['v0.2.0', 'Licence: MIT'],
    badge: { text: 'MVP', type: 'tip' },
    description: 'Pharmacogenomic report',
    tags: ['genomics', 'pgx'],
    cells: { pass: '43 / 44', rate: '97.7%' },
    facets: { status: 'mvp', tag: ['genomics', 'pgx'] },
  },
  {
    id: 'rnaseq-de',
    title: 'rnaseq-de',
    link: '/docs/skills/rnaseq-de',
    badge: { text: 'MVP', type: 'tip' },
    description: 'Differential expression',
    tags: ['transcriptomics', 'genomics'],
    cells: { pass: '9 / 13', rate: '69.2%' },
    facets: { status: 'mvp', tag: ['transcriptomics', 'genomics'] },
  },
  {
    id: 'proteomics-qc',
    title: 'proteomics-qc',
    badge: { text: 'Planned', type: 'info' },
    description: 'Proteomics QC',
    tags: ['transcriptomics'],
    cells: { pass: '5 / 5', rate: '100.0%' },
    facets: { status: 'planned', tag: ['transcriptomics'] },
  },
]
const filters = [
  {
    key: 'status',
    label: 'Status',
    all: 'All statuses',
    options: [
      { value: 'mvp', label: 'MVP' },
      { value: 'planned', label: 'Planned' },
    ],
  },
  { key: 'tag', label: 'Tag', all: 'All tags' },
]

function cards(): ReturnType<typeof mount<typeof DataList>> {
  return mount(DataList, {
    props: { items, labels, view: { id: 'skill', filters } },
    slots: { empty: 'No matching skills.' },
    global: { components: { Badge } },
    attachTo: document.body,
  })
}

async function search(w: ReturnType<typeof cards>, text: string): Promise<void> {
  await w.get('#skill-q').setValue(text)
  vi.advanceTimersByTime(150)
  await nextTick()
}

const names = (w: ReturnType<typeof cards>): string[] => w.findAll('h2.name').map((h) => h.text())

describe('dataList', () => {
  beforeEach(() => vi.useFakeTimers())

  afterEach(() => vi.useRealTimers())

  it('renders a card per item with its link, meta, badge and chips', () => {
    const w = cards()

    expect(names(w)).toStrictEqual(['pharmgx-reporter', 'rnaseq-de', 'proteomics-qc'])
    expect(w.get('#skill-count').text()).toBe('3 of 3 skills')

    const first = w.get('#pharmgx-reporter')

    expect(first.get('a').attributes('href')).toBe('/docs/skills/pharmgx-reporter')
    expect(first.get('a').text()).toBe('Read the pharmgx-reporter documentation')
    expect(first.text()).toContain('v0.2.0')
    expect(first.text()).toContain('Licence: MIT')
    expect(first.get('.badge').text()).toBe('MVP')
    expect(w.get('#proteomics-qc').find('a').exists()).toBe(false)

    w.unmount()
  })

  it('offers fixed options, or the values shared by more than one item, most used first (ties alphabetical)', () => {
    const w = cards()

    expect(w.findAll('#skill-status option').map((o) => o.text())).toStrictEqual(['All statuses', 'MVP', 'Planned'])
    expect(w.findAll('#skill-tag option').map((o) => o.text())).toStrictEqual([
      'All tags',
      'genomics (2)',
      'transcriptomics (2)',
    ])

    w.unmount()
  })

  it('filters by debounced search, by each filter, shows the empty slot, and resets', async () => {
    expect.hasAssertions()

    const w = cards()
    await w.get('#skill-q').setValue('proteomics')

    expect(names(w)).toHaveLength(3)

    vi.advanceTimersByTime(150)
    await nextTick()

    expect(names(w)).toStrictEqual(['proteomics-qc'])

    await search(w, '')
    await w.get('#skill-status').setValue('mvp')
    await w.get('#skill-tag').setValue('transcriptomics')

    expect(names(w)).toStrictEqual(['rnaseq-de'])
    expect(w.get('#skill-empty').isVisible()).toBe(false)

    await search(w, 'nothing matches this')

    expect(names(w)).toStrictEqual([])
    expect(w.get('#skill-count').text()).toBe('0 of 3 skills')
    expect(w.get('#skill-empty').isVisible()).toBe(true)
    expect(w.get('#skill-empty').text()).toBe('No matching skills.')

    await w.get('button.reset').trigger('click')

    expect(names(w)).toHaveLength(3)
    expect((w.get('#skill-q').element as HTMLInputElement).value).toBe('')

    w.unmount()
  })

  it('tells a picture above the list what it shows and which card is being read', async () => {
    expect.hasAssertions()

    const w = mount(DataList, {
      props: { items, labels, view: { id: 'skill', filters } },
      slots: { above: `<template #above="s"><i>{{ s.shown.join() }}:{{ s.reading }}</i></template>` },
      global: { components: { Badge } },
    })
    await w.get('#skill-status').setValue('planned')

    expect(w.get('i').text()).toBe('proteomics-qc:')

    const card = w.get('#proteomics-qc')
    await card.trigger('pointerenter')

    expect(w.get('i').text()).toBe('proteomics-qc:proteomics-qc')

    await card.trigger('pointerleave')
    await card.trigger('focusin')

    expect(w.get('i').text()).toBe('proteomics-qc:proteomics-qc')

    await card.trigger('focusout')

    expect(w.get('i').text()).toBe('proteomics-qc:')
  })

  it('renders a table with row headers when given columns, and sorts by a column both ways', async () => {
    expect.hasAssertions()

    const w = mount(DataList, {
      props: {
        items,
        labels,
        view: {
          id: 'bench',
          columns: [
            { key: 'title', label: 'Skill' },
            { key: 'rate', label: 'Rate', numeric: true },
            { key: 'tags', label: 'Worst findings' },
            { key: 'badge', label: 'Status' },
          ],
        },
      },
      global: { components: { Badge } },
    })
    const rows = (): string[] => w.findAll('tbody th').map((th) => th.text())

    expect(w.findAll('thead th').map((th) => th.text())).toStrictEqual(['Skill', 'Rate', 'Worst findings', 'Status'])
    expect(rows()).toStrictEqual(['pharmgx-reporter', 'rnaseq-de', 'proteomics-qc'])
    expect(w.get('tbody th a').attributes('href')).toBe('/docs/skills/pharmgx-reporter')

    const [, rate] = w.findAll('thead th')
    await rate?.get('button').trigger('click')

    expect(rate?.attributes('aria-sort')).toBe('ascending')
    expect(rows()).toStrictEqual(['rnaseq-de', 'pharmgx-reporter', 'proteomics-qc'])

    await rate?.get('button').trigger('click')

    expect(rate?.attributes('aria-sort')).toBe('descending')
    expect(rows()).toStrictEqual(['proteomics-qc', 'pharmgx-reporter', 'rnaseq-de'])
  })
})
