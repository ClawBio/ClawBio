import { shallowReadonly, shallowRef } from 'vue'

export type BadgeType = 'tip' | 'info' | 'warning' | 'danger'

export interface ListItem {
  id: string
  title: string
  link?: string
  meta?: string[]
  badge?: { text: string; type: BadgeType }
  description?: string
  tags?: string[]
  cells?: Record<string, string>
  facets?: Record<string, string | string[]>
  keywords?: string
}

export interface ListState {
  shown: string[]
  reading: string
}
const state = shallowRef<ListState>()
export const listState = shallowReadonly(state)
export const shareListState = (to: ListState | undefined): void => {
  state.value = to
}

export interface ListColumn {
  key: string
  label: string
  numeric?: boolean
}

export interface ListSort {
  key: string
  ascending: boolean
}

export interface ListFilter {
  key: string
  label: string
  all: string
  options?: ListOption[]
}

export interface ListOption {
  value: string
  label: string
}

export interface ListLabels {
  filter: string
  search: string
  placeholder: string
  reset: string
  count: string
  list: string
  tags: string
  read?: string
}

export interface ListView {
  id: string
  filters?: ListFilter[]
  columns?: ListColumn[]
}

export function facetValues(item: ListItem, key: string): string[] {
  const v = item.facets?.[key]
  return v === undefined ? [] : [v].flat()
}

export function filterOptions(filter: ListFilter, items: readonly ListItem[]): ListOption[] {
  if (filter.options) {
    return filter.options
  }
  const counts = new Map<string, number>()
  for (const item of items) {
    for (const v of facetValues(item, filter.key)) {
      counts.set(v, (counts.get(v) ?? 0) + 1)
    }
  }
  return [...counts.entries()]
    .filter(([, n]) => n > 1)
    .toSorted((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]))
    .map(([value, n]) => ({ value, label: `${value} (${String(n)})` }))
}

function cellText(item: ListItem, key: string): string {
  if (key === 'title') {
    return item.title
  }
  if (key === 'badge') {
    return item.badge?.text ?? ''
  }
  if (key === 'tags') {
    return (item.tags ?? []).join(' ')
  }
  return item.cells?.[key] ?? ''
}

export function sortItems(items: readonly ListItem[], column: ListColumn, ascending: boolean): ListItem[] {
  const sign = ascending ? 1 : -1
  const value = (i: ListItem): string | number => {
    const text = cellText(i, column.key)
    return column.numeric === true ? Number(/^-?\d+(?:\.\d+)?/u.exec(text)?.[0] ?? 0) : text.toLowerCase()
  }
  return items.toSorted((a, b) => {
    const x = value(a)
    const y = value(b)
    return sign * (typeof x === 'number' && typeof y === 'number' ? x - y : String(x).localeCompare(String(y)))
  })
}
