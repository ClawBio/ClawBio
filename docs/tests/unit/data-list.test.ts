// The list's helpers (data-list.ts): a filter's options, a cell's text and the order of the rows.
import { describe, expect, it } from 'vitest'
import { cellText, facetValues, fill, filterOptions, sortItems } from '../../.vitepress/theme/components/data-list.ts'
import type { ListItem } from '../../.vitepress/theme/components/data-list.ts'

const items: ListItem[] = [
  { id: 'a', title: 'Beta', cells: { score: '9 / 44' }, facets: { area: ['genes', 'drugs'] } },
  { id: 'b', title: 'alpha', cells: { score: '43 / 44' }, facets: { area: 'genes' }, tags: ['one', 'two'] },
  { id: 'c', title: 'Gamma', badge: { text: 'New', type: 'tip' } },
  { id: 'd', title: 'Delta', facets: { area: ['drugs', 'food'] } },
]
const area = { key: 'area', label: 'Area', all: 'All areas' }
const ids = (list: ListItem[]): string => list.map((i) => i.id).join('')

describe('data list', () => {
  it('fills the labels, and leaves a key it does not know', () => {
    expect(fill('{shown} of {total}', { shown: 2 })).toBe('2 of {total}')
  })

  it("reads an item's values for a filter: none, one or several", () => {
    expect(items.map((i) => facetValues(i, 'area'))).toStrictEqual([
      ['genes', 'drugs'],
      ['genes'],
      [],
      ['drugs', 'food'],
    ])
  })

  it('offers the values that more than one item has, or the fixed options', () => {
    const options = [{ value: 'x', label: 'X' }]

    expect(filterOptions(area, items).map((o) => o.label)).toStrictEqual(['drugs (2)', 'genes (2)'])
    expect(filterOptions({ ...area, options }, items)).toBe(options)
  })

  it('shows the title, the badge, the tags or a cell, and nothing for one that is missing', () => {
    expect(['title', 'badge', 'tags', 'score'].map((key) => items.map((i) => cellText(i, key)))).toStrictEqual([
      ['Beta', 'alpha', 'Gamma', 'Delta'],
      ['', '', 'New', ''],
      ['', 'one two', '', ''],
      ['9 / 44', '43 / 44', '', ''],
    ])
  })

  it('sorts text by letter and numbers by value, both ways', () => {
    expect(ids(sortItems(items, { key: 'title', label: 'Title' }, true))).toBe('badc')
    expect(ids(sortItems(items, { key: 'score', label: 'Score', numeric: true }, true))).toBe('cdab')
    expect(ids(sortItems(items, { key: 'score', label: 'Score', numeric: true }, false))).toBe('bacd')
  })
})
