import type { MarkdownRenderer } from 'vitepress'

// A Markdown table whose top-left header cell is empty is a matrix: its first column labels the rows.
// Render those cells as <th scope="row"> so screen readers announce them with each value
// (axe td-has-header; WCAG 1.3.1), and their column headers <th scope="col">, as a table with both
// row and column headers needs (WCAG H63, html-validate wcag/h63). Tables with a first header label
// are left as they are.
type Token = ReturnType<MarkdownRenderer['parse']>[number]

/** Index of the first header cell of the table opening at i, when that cell is empty; else -1. */
function emptyCornerAt(t: Token[], i: number): number {
  const th = t.findIndex((tok, j) => j > i && tok.type === 'th_open')
  return th !== -1 && t[th + 1]?.content.trim() === '' ? th : -1
}

/** Turn the cell opening at j (and its closing token) into a row header. */
function toRowHeader(t: Token[], j: number): void {
  const open = t[j]
  const close = t.find((tok, k) => k > j && tok.type === 'td_close')
  if (!open || !close) {
    return
  }
  open.type = 'th_open'
  open.tag = 'th'
  open.attrSet('scope', 'row')
  close.type = 'th_close'
  close.tag = 'th'
}

/** A table row whose first cell is a data cell. */
const isBodyRow = (tok: Token, next: Token | undefined): boolean => tok.type === 'tr_open' && next?.type === 'td_open'

/** Rewrite the first cell of each body row of a matrix table that starts at token from. */
function markRows(t: Token[], from: number): void {
  const end = t.findIndex((tok, k) => k > from && tok.type === 'table_close')
  const rowStarts = t.slice(from, end).flatMap((tok, k) => (isBodyRow(tok, t[from + k + 1]) ? [from + k + 1] : []))
  for (const j of rowStarts) {
    toRowHeader(t, j)
  }
}

/**
 * Give the column headers of the matrix table whose corner cell is at corner scope="col" (WCAG H63),
 * and make the empty corner a data cell: it heads nothing.
 */
function markColumns(t: Token[], corner: number): void {
  const end = t.findIndex((tok, k) => k > corner && tok.type === 'thead_close')
  for (const tok of t.slice(corner + 1, end)) {
    if (tok.type === 'th_open') {
      tok.attrSet('scope', 'col')
    }
  }
  const open = t[corner]
  const close = t.find((tok, k) => k > corner && tok.type === 'th_close')
  if (open && close) {
    open.type = 'td_open'
    open.tag = 'td'
    close.type = 'td_close'
    close.tag = 'td'
  }
}

export function rowHeaders(md: MarkdownRenderer): void {
  md.core.ruler.push('clawbio-row-headers', (state) => {
    const t = state.tokens
    for (const [i, tok] of t.entries()) {
      const corner = tok.type === 'table_open' ? emptyCornerAt(t, i) : -1
      if (corner !== -1) {
        markRows(t, corner)
        markColumns(t, corner)
      }
    }
  })
}
