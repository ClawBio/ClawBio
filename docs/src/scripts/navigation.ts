import { store } from './dom.ts'

export function restoreSidebar(): void {
  const list = document.querySelector('.sidebar')
  if (!list) {
    return
  }
  const remembered = (): string => {
    try {
      return sessionStorage.getItem('sidebar') ?? ''
    } catch {
      return ''
    }
  }
  const [name, scrollTop, open = ''] = remembered().split('|')
  if (name === list.querySelector('.text')?.textContent) {
    for (const [i, group] of list.querySelectorAll('.sidebar-item.collapsible').entries()) {
      const isOpen = open[i] === '1' || group.matches('.has-active')
      group.querySelector('ul')?.toggleAttribute('hidden', !isOpen)
      group.querySelector('.caret')?.setAttribute('aria-expanded', String(isOpen))
    }
    list.scrollTop = Number(scrollTop)
  }
  const link = list.querySelector('[aria-current=page]')?.getBoundingClientRect()
  const { top, bottom, height } = list.getBoundingClientRect()
  if (link && (link.top < top || link.bottom > bottom)) {
    list.scrollTop += link.top - top - height / 2
  }
}

export function rememberSidebar(): void {
  const list = document.querySelector('.sidebar')
  if (list) {
    const groups = list.querySelectorAll('.sidebar-item.collapsible')
    const open = Array.from(groups, (group) => Number(group.querySelector('ul')?.hidden === false)).join('')
    store('sessionStorage', 'sidebar', [list.querySelector('.text')?.textContent, list.scrollTop, open].join('|'))
  }
}

const KEPT = '[data-astro-transition-persist]'
const nameOf = (part: HTMLElement): string | undefined => part.dataset['astroTransitionPersist']

const MARKS = ['active', 'has-active']
const MARKED = 'a, .sidebar-item'

function copyActiveMarks(from: ParentNode, to: ParentNode): void {
  const parts = new Map(Array.from(from.querySelectorAll<HTMLElement>(KEPT), (part) => [nameOf(part), part]))
  for (const part of to.querySelectorAll<HTMLElement>(KEPT)) {
    const marked = parts.get(nameOf(part))?.querySelectorAll(MARKED)
    for (const [i, item] of marked ? [...part.querySelectorAll(MARKED)].entries() : []) {
      for (const mark of MARKS) {
        item.classList.toggle(mark, marked?.[i]?.classList.contains(mark) === true)
      }
      const current = marked?.[i]?.getAttribute('aria-current')
      item[current ? 'setAttribute' : 'removeAttribute']('aria-current', current ?? '')
    }
  }
}

const keepTheme = (newDocument: Document): void => {
  newDocument.documentElement.className = document.documentElement.className
}

export function onEachPage(setUp: (signal: AbortSignal) => void): void {
  let page = new AbortController()
  setUp(page.signal)
  document.addEventListener('astro:before-swap', ({ newDocument }) => {
    page.abort()
    page = new AbortController()
    rememberSidebar()
    document.querySelector<HTMLDialogElement>('.search-dialog')?.close()
    keepTheme(newDocument)
    copyActiveMarks(newDocument, document)
  })
  document.addEventListener('astro:after-swap', () => {
    restoreSidebar()
    setUp(page.signal)
  })
}
