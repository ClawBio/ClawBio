// VitePress' local search box (VPLocalSearchBox) is a modal, but its root says role="button"
// aria-expanded aria-haspopup="listbox", and closing it leaves focus on <body>. This gives it the
// WAI-ARIA dialog pattern without changing how it looks or forking the component: when the box
// mounts it becomes role="dialog" aria-modal="true", named "Search"; when it closes, focus goes back
// to the element that opened it (the Search button, or whatever had focus for Ctrl+K and "/").
// Its input already names the list and the chosen result, but is not a combobox, so a screen reader
// ignores them: it gets that role, and says whether there is a list.
// The component sets the box's attributes only once, at creation, so Vue never puts them back.
// Checked by checks/e2e/apg.spec.ts.

const BOX = '.VPLocalSearchBox'

/** Make the search box's input a combobox: VitePress sets its aria-controls while there are results. */
function asCombobox(input: Element): void {
  const sync = (): void => {
    input.setAttribute('aria-expanded', String(input.hasAttribute('aria-controls')))
  }
  input.setAttribute('role', 'combobox')
  sync()
  new MutationObserver(sync).observe(input, { attributeFilter: ['aria-controls'] })
}

/** Make a just-mounted search box a named modal dialog. */
export function asDialog(box: Element): void {
  box.setAttribute('role', 'dialog')
  box.setAttribute('aria-modal', 'true')
  box.setAttribute('aria-label', 'Search')
  for (const name of ['aria-expanded', 'aria-haspopup', 'aria-labelledby']) {
    box.removeAttribute(name)
  }
  const input = box.querySelector('input')
  if (input) {
    asCombobox(input)
  }
}

const isBox = (node: Node): node is Element => node instanceof Element && node.matches(BOX)

/** Where focus goes when the box closes: its opener if still on the page, else the Search button. */
function returnTarget(doc: Document, opener: HTMLElement | null): HTMLElement | null {
  return opener?.isConnected === true ? opener : doc.querySelector<HTMLElement>('.VPNavBarSearchButton')
}

/** Watch the document for the search box opening and closing. Returns a function that stops watching. */
export function searchDialog(doc: Document = document): () => void {
  let lastOutside: HTMLElement | null = null
  let opener: HTMLElement | null = null
  const onFocus = (event: FocusEvent): void => {
    if (event.target instanceof HTMLElement && event.target.closest(BOX) === null) {
      lastOutside = event.target
    }
  }
  const opened = (box: Element): void => {
    opener = lastOutside
    asDialog(box)
  }
  const closed = (): void => {
    const focusLost = doc.activeElement === null || doc.activeElement === doc.body
    if (focusLost) {
      returnTarget(doc, opener)?.focus()
    }
    opener = null
  }
  const observer = new MutationObserver((records) => {
    const added = records.flatMap((r) => [...r.addedNodes]).find((n): n is Element => isBox(n))
    const removed = records.flatMap((r) => [...r.removedNodes]).some((n) => isBox(n))
    if (added) {
      opened(added)
    }
    if (removed) {
      closed()
    }
  })
  observer.observe(doc.body, { childList: true })
  doc.addEventListener('focusin', onFocus)
  return () => {
    observer.disconnect()
    doc.removeEventListener('focusin', onFocus)
  }
}
