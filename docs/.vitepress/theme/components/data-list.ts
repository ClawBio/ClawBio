// DataList.vue's types and pure helpers: what an item, a column and a filter are, and how the list
// fills its labels, reads an item's filter values, builds filter options and sorts.

type BadgeType = 'tip' | 'info' | 'warning' | 'danger'

export interface ListItem {
  /** Unique; also the card's or row's element id, so /docs/skills/#name links to its card. */
  id: string
  title: string
  /** Site path (base added by the list) or full URL. */
  link?: string
  /** Short lines under the title (version, licence). */
  meta?: string[]
  badge?: { text: string; type: BadgeType }
  description?: string
  /** Chips: a skill's tags, a benchmark row's findings. */
  tags?: string[]
  /** Table cells by column key. */
  cells?: Record<string, string>
  /** Each filter's value(s) for this item, by filter key. */
  facets?: Record<string, string | string[]>
  /** Extra search text beyond the title, description and tags. */
  keywords?: string
}

/** What the list shows now, for a picture of the same items above it. */
export interface ListState {
  /** The items the search and filters leave, by id. */
  shown: string[]
  /** The card under the pointer or holding the focus, by id; '' for none. */
  reading: string
}

export interface ListColumn {
  /** `title`, `badge`, `tags`, or a key of the items' cells. */
  key: string
  label: string
  /** Sort by the cell's leading number rather than its text. */
  numeric?: boolean
}

export interface ListFilter {
  key: string
  label: string
  /** The option that turns the filter off ("All statuses"). */
  all: string
  /** Fixed options; left out, they are the items' values used more than once, most used first. */
  options?: ListOption[]
}

export interface ListOption {
  value: string
  label: string
}

/** The list's words, from the page's Markdown. */
export interface ListLabels {
  filter: string
  search: string
  placeholder: string
  reset: string
  /** "{shown} of {total} skills" */
  count: string
  list: string
  /** Read-out prefix before the chips ("Tags:"). */
  tags: string
  /** A card's link text, "Read the {name} documentation" (cards only). */
  read?: string
}

/** How the list is laid out: its element id prefix, its filters, and its columns (a table) or none (cards). */
export interface ListView {
  id: string
  filters?: ListFilter[]
  columns?: ListColumn[]
}

/** `text` with each {key} replaced by its value. */
export const fill = (text: string, values: Record<string, string | number>): string =>
  text.replaceAll(/\{(\w+)\}/gu, (m, k: string) => String(values[k] ?? m))

/** An item's values for one filter (none, one or several). */
export function facetValues(item: ListItem, key: string): string[] {
  const v = item.facets?.[key]
  return v === undefined ? [] : [v].flat()
}

/** A filter's options: its fixed ones, or the values more than one item has, most used first. */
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

/** The text an item shows in a column. */
export function cellText(item: ListItem, key: string): string {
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

/** Items sorted by a column, ascending or descending (numbers by value, text alphabetically). */
export function sortItems(items: readonly ListItem[], column: ListColumn, ascending: boolean): ListItem[] {
  const sign = ascending ? 1 : -1
  const value = (i: ListItem): string | number => {
    const text = cellText(i, column.key)
    // A numeric cell sorts by its leading number ("43 / 44" by 43, "97.7%" by 97.7).
    return column.numeric === true ? Number(/^-?\d+(?:\.\d+)?/u.exec(text)?.[0] ?? 0) : text.toLowerCase()
  }
  return items.toSorted((a, b) => {
    const x = value(a)
    const y = value(b)
    return sign * (typeof x === 'number' && typeof y === 'number' ? x - y : String(x).localeCompare(String(y)))
  })
}
