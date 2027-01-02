import Combobox from '@github/combobox-nav'
import { LAST_SEARCH, store } from './dom.ts'

interface Pagefind {
  readonly options: (options: {
    baseUrl: string
    excerptLength: number
    ranking: { termSimilarity: number }
  }) => Promise<void>
  readonly debouncedSearch: (text: string) => Promise<{ results: { data: () => Promise<PageResult> }[] } | null>
}
interface PageResult {
  readonly meta: { readonly title?: string }
  readonly sub_results: readonly Record<'title' | 'url' | 'excerpt', string>[]
}

const MAX_PAGES = 8
const MAX_SECTIONS_PER_PAGE = 2

const isPagefind = (module: unknown): module is Pagefind =>
  typeof module === 'object' && module !== null && 'debouncedSearch' in module

async function load(): Promise<Pagefind> {
  const file = `${import.meta.env.BASE_URL}pagefind/pagefind.js`
  const pagefind: unknown = await import(
    /* @vite-ignore */
    file
  )
  if (!isPagefind(pagefind)) {
    throw new TypeError('This is not Pagefind')
  }
  await pagefind.options({ baseUrl: import.meta.env.BASE_URL, excerptLength: 24, ranking: { termSimilarity: 9 } })
  return pagefind
}

const withoutAccents = (text: string): string => text.normalize('NFD').replaceAll(/\p{M}/gu, '').toLowerCase()

function resemblesSearch(text: string, pages: readonly PageResult[]): boolean {
  const beginnings = withoutAccents(text)
    .split(/[^\p{L}\p{N}]+/u)
    .filter(Boolean)
    .map((word) => word.slice(0, Math.min(3, Math.ceil(word.length / 2))))
  const excerpts = pages.flatMap((page) => page.sub_results.map(({ excerpt }) => excerpt)).join(' ')
  const highlights = [...excerpts.matchAll(/<mark>(.*?)<\/mark>/gu)].map(([, word = '']) => withoutAccents(word))
  return beginnings.some((beginning) => highlights.some((word) => word.includes(beginning)))
}

const linksToSections = ({ meta, sub_results: sections }: PageResult): HTMLElement[] =>
  sections.slice(0, MAX_SECTIONS_PER_PAGE).map(({ title, url, excerpt: excerptHtml }) => {
    const option = document.createElement('a')
    option.role = 'option'
    option.className = 'hit'
    option.tabIndex = -1
    option.href = url.replace(/\.html(?=$|#)/u, '')
    option.innerHTML = `<div class="title"></div><div class="excerpt">${excerptHtml}</div>`
    option.firstElementChild?.append([...new Set([meta.title ?? title, title])].join(' › '))
    return option
  })

function setUpSearchBox(): () => Promise<void> {
  const dialog = document.querySelector<HTMLDialogElement>('.search-dialog')
  const [input, close, status, list] = ['input', '.close', 'output', '.search-results'].map((part) =>
    dialog?.querySelector<HTMLInputElement>(part),
  )
  if (!dialog || !input || !close || !status || !list) {
    throw new Error('The search box lacks a part')
  }
  const pagefind = load()
  list.role = 'listbox'
  list.ariaLabel = 'Search results'
  const box = new Combobox(input, list, { tabInsertsSuggestions: false, firstOptionSelectionMode: 'selected' })

  const show = (text: string, options: readonly HTMLElement[] = []): void => {
    box.stop()
    status.textContent = text
    list.replaceChildren(...options)
    list.hidden = options.length === 0
    if (options.length > 0) {
      box.start()
    }
  }
  const search = async (): Promise<void> => {
    const text = input.value.trim()
    store('sessionStorage', LAST_SEARCH, text)
    try {
      const { debouncedSearch } = await pagefind
      const found = await debouncedSearch(text.replaceAll('-', ' '))
      const results = found?.results ?? []
      const pages = await Promise.all(results.slice(0, MAX_PAGES).map(async (page) => page.data()))
      if (found && text === input.value.trim()) {
        const count = `${String(results.length)} ${results.length === 1 ? 'page' : 'pages'} found`
        const none = text === '' ? '' : `No results for “${text}”`
        if (resemblesSearch(text, pages)) {
          show(
            count,
            pages.flatMap((page) => linksToSections(page)),
          )
        } else {
          show(none)
        }
      }
    } catch {
      show('The search did not load. Reload the page to try again.')
    }
  }
  const keepFocusInDialog = (event: KeyboardEvent): void => {
    if (event.key === 'Tab') {
      event.preventDefault()
      const next = document.activeElement === input ? close : input
      next.focus()
    }
  }
  dialog.addEventListener('keydown', keepFocusInDialog)
  input.addEventListener('input', () => {
    void search()
  })
  return search
}

export const search = setUpSearchBox()
