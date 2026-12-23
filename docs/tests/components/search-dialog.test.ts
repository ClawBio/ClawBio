// The search box becomes a named modal dialog when it mounts, and focus returns to its opener on close.
import { afterEach, describe, expect, it } from 'vitest'
import { searchDialog } from '../../.vitepress/theme/a11y/search-dialog.ts'

/** Let the MutationObserver callbacks run. */
const tick = async (): Promise<void> => {
  await new Promise((resolve) => {
    setTimeout(resolve, 0)
  })
}

function searchBox(): HTMLElement {
  const box = document.createElement('div')
  box.className = 'VPLocalSearchBox'
  box.setAttribute('role', 'button')
  box.setAttribute('aria-expanded', 'true')
  box.setAttribute('aria-haspopup', 'listbox')
  box.setAttribute('aria-labelledby', 'localsearch-label')
  box.innerHTML = '<input id="localsearch-input">'
  return box
}

let stop = (): void => undefined

describe('searchDialog', () => {
  afterEach(() => {
    stop()
    document.body.innerHTML = ''
  })

  it('turns the search box into a named modal dialog', async () => {
    expect.assertions(6)

    stop = searchDialog()
    const box = searchBox()
    document.body.append(box)
    await tick()

    expect(box.getAttribute('role')).toBe('dialog')
    expect(box.getAttribute('aria-modal')).toBe('true')
    expect(box.getAttribute('aria-label')).toBe('Search')
    expect(box.hasAttribute('aria-expanded')).toBe(false)
    expect(box.hasAttribute('aria-haspopup')).toBe(false)
    expect(box.hasAttribute('aria-labelledby')).toBe(false)
  })

  it('makes the input a combobox that says whether there are results', async () => {
    expect.assertions(3)

    stop = searchDialog()
    const box = searchBox()
    document.body.append(box)
    await tick()
    const input = box.querySelector('input')

    expect(input?.getAttribute('role')).toBe('combobox')
    expect(input?.getAttribute('aria-expanded')).toBe('false')

    input?.setAttribute('aria-controls', 'localsearch-list')
    await tick()

    expect(input?.getAttribute('aria-expanded')).toBe('true')
  })

  it('returns focus to the element that opened it', async () => {
    expect.assertions(1)

    stop = searchDialog()
    const opener = document.createElement('button')
    document.body.append(opener)
    opener.focus()
    const box = searchBox()
    document.body.append(box)
    await tick()
    box.querySelector('input')?.focus()
    box.remove()
    await tick()

    expect(document.activeElement).toBe(opener)
  })

  it('falls back to the Search button when the opener is gone', async () => {
    expect.assertions(1)

    stop = searchDialog()
    const button = document.createElement('button')
    button.className = 'VPNavBarSearchButton'
    document.body.append(button)
    const box = searchBox()
    document.body.append(box)
    await tick()
    box.querySelector('input')?.focus()
    box.remove()
    await tick()

    expect(document.activeElement).toBe(button)
  })

  it('stops watching', async () => {
    expect.assertions(1)

    searchDialog()()
    const box = searchBox()
    document.body.append(box)
    await tick()

    expect(box.getAttribute('role')).toBe('button')
  })
})
