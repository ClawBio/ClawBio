import { appearance } from './appearance.ts'
import { listenToCodeBlocks, tabs } from './code.ts'
import { LAST_SEARCH, stored } from './dom.ts'
import { menus, topBar } from './menus.ts'
import { onEachPage, rememberSidebar } from './navigation.ts'
import { outline } from './outline.ts'

const SCROLLERS = '.prose :is(pre, table), .cb-deck :is(pre, table), [data-scroller]'

function makeScrollersFocusable(root: ParentNode, signal: AbortSignal): void {
  for (const scroller of root.querySelectorAll(SCROLLERS)) {
    const sizes = new ResizeObserver(() => {
      const isLarger = scroller.scrollWidth > scroller.clientWidth || scroller.scrollHeight > scroller.clientHeight
      const canScroll = isLarger && getComputedStyle(scroller).overflowX !== 'visible'
      scroller[canScroll ? 'setAttribute' : 'removeAttribute']('tabindex', '0')
    })
    const boxAndContents = [scroller, ...scroller.children]
    for (const part of boxAndContents) {
      sizes.observe(part)
    }
    signal.addEventListener('abort', () => {
      sizes.disconnect()
    })
  }
}

async function findPages(dialog: HTMLDialogElement): Promise<void> {
  try {
    const { search } = await import('./search.ts')
    await search()
  } catch {
    dialog.querySelector('output')?.replaceChildren('The search did not load. Reload the page to try again.')
  }
}

function openSearch(): void {
  const dialog = document.querySelector<HTMLDialogElement>('.search-dialog')
  const input = dialog?.querySelector('input')
  if (dialog && input && !dialog.open) {
    input.value = stored('sessionStorage', LAST_SEARCH) ?? ''
    dialog.showModal()
    input.select()
    void findPages(dialog)
  }
}

listenToCodeBlocks()
document.addEventListener('click', ({ target }) => {
  if (!(target instanceof Element)) {
    return
  }
  if (target.closest('.search-button')) {
    openSearch()
  } else if (target.matches('.search-dialog') || target.closest('.search-dialog :is(a, .close)')) {
    document.querySelector<HTMLDialogElement>('.search-dialog')?.close()
  }
})
document.addEventListener('keydown', (event) => {
  if (['k', 'K'].includes(event.key) && (event.ctrlKey || event.metaKey) && !event.shiftKey) {
    event.preventDefault()
    openSearch()
  }
})
addEventListener('pagehide', rememberSidebar)

onEachPage((signal) => {
  for (const work of [appearance, topBar, menus, outline, tabs]) {
    work(signal)
  }
  makeScrollersFocusable(document, signal)
  const afterVueRedraws = ({ target }: Event): void => {
    if (target instanceof Element) {
      makeScrollersFocusable(target, signal)
    }
  }
  document.addEventListener('astro:hydrate', afterVueRedraws, { capture: true, signal })
  const isLandingPage = document.querySelector('.cb-section') !== null
  if (isLandingPage) {
    void import('./scroll-reveal.ts').then(({ revealOnScroll }) => {
      revealOnScroll(signal)
    })
  }
})
