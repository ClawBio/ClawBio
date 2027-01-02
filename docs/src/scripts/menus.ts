import { calm } from './dom.ts'

const partsFromLast = (selector: string): HTMLElement[] =>
  [...document.querySelectorAll<HTMLElement>(selector)].toReversed()

function moveOverflowIntoMenu(menu: HTMLElement, list: HTMLElement, signal: AbortSignal): void {
  const inBar = partsFromLast('.bar-menu li, .bar-appearance')
  const inMenu = partsFromLast('.more-options :is(.option, .appearance)')
  const fit = (): void => {
    let moved = -1
    do {
      moved += 1
      for (const [i, part] of inBar.entries()) {
        part.hidden = i < moved
      }
      for (const [i, part] of inMenu.entries()) {
        part.hidden = i >= moved
      }
      menu.hidden = moved === 0
    } while (list.offsetWidth > (list.parentElement?.clientWidth ?? 0) && moved < inBar.length)
  }
  const sizes = new ResizeObserver(fit)
  sizes.observe(list.parentElement ?? list)
  document.fonts.addEventListener('loadingdone', fit, { signal })
  signal.addEventListener('abort', () => {
    sizes.disconnect()
  })
}

export function topBar(signal: AbortSignal): void {
  const [bar, menu, list, returnToTop] = ['.nav-bar', '.more-options', '.bar-menu .list', '.page-menus.fixed'].map(
    (part) => document.querySelector<HTMLElement>(part),
  )
  if (menu && list) {
    moveOverflowIntoMenu(menu, list, signal)
  }
  const update = (): void => {
    const hasTopBarLeft = scrollY >= (bar?.offsetHeight ?? 0)
    returnToTop?.toggleAttribute('hidden', !hasTopBarLeft)
  }
  update()
  addEventListener('scroll', update, { passive: true, signal })
  document.querySelector('.return-to-top')?.addEventListener('click', () => {
    scrollTo({ top: 0, behavior: calm() ? 'auto' : 'smooth' })
  })
}

const MENUS = [
  { button: '.menu-button', holder: '.top-bar', hiddenPart: '#nav-screen' },
  { button: '.page-menus .menu', holder: '.sidebar', hiddenPart: '.backdrop' },
  {
    button: '.outline-dropdown button',
    holder: '.outline-dropdown',
    hiddenPart: '#outline-menu',
  },
  { button: '.more-options button', holder: '.more-options', hiddenPart: '#more-options' },
]
const MENUS_THAT_COVER_THE_PAGE = '.top-bar, .sidebar'
const PARTS_OF_THE_PAGE = '.skip-link, .top-bar, .page-menus, .sidebar, .page-content, .site-footer'

function disclosure(button: HTMLElement, holder: HTMLElement, hiddenPart: HTMLElement, signal: AbortSignal): void {
  const covered = holder.matches(MENUS_THAT_COVER_THE_PAGE)
    ? document.querySelectorAll<HTMLElement>(PARTS_OF_THE_PAGE)
    : []
  const isInside = (node: EventTarget | null): boolean =>
    node instanceof Node && (holder.contains(node) || button.contains(node))
  const isOpen = (): boolean => button.getAttribute('aria-expanded') === 'true'
  const show = (open: boolean): void => {
    const hadFocus = isInside(document.activeElement) || hiddenPart.contains(document.activeElement)
    button.setAttribute('aria-expanded', String(open))
    hiddenPart.hidden = !open
    for (const part of [button, holder, ...holder.children]) {
      part.classList.toggle('open', open)
    }
    for (const part of covered) {
      part.inert = open && part !== holder
    }
    if (open) {
      holder.querySelector<HTMLElement>('#sidebar-nav')?.focus()
    } else if (hadFocus) {
      button.focus()
    }
  }
  const close = (): void => {
    if (isOpen()) {
      show(false)
    }
  }
  button.addEventListener(
    'click',
    () => {
      show(!isOpen())
    },
    { signal },
  )
  for (const type of ['click', 'focusin']) {
    document.addEventListener(
      type,
      ({ target }) => {
        const isOnCloseButton = type === 'focusin' && target instanceof Node && hiddenPart.contains(target)
        const hasLeft = !isInside(target) && !isOnCloseButton
        const hasChosen = type === 'click' && target instanceof Element && target.closest('.items a') !== null
        if (hasLeft || hasChosen) {
          close()
        }
      },
      { signal },
    )
  }
  document.addEventListener(
    'keydown',
    ({ key }) => {
      if (key === 'Escape') {
        close()
      }
    },
    { signal },
  )
  const closeIfButtonIsGone = (): void => {
    if (button.offsetParent === null) {
      close()
    }
  }
  addEventListener('resize', closeIfButtonIsGone, { signal })
  signal.addEventListener('abort', close)
}

function sidebarSections(signal: AbortSignal): void {
  for (const title of document.querySelectorAll('.sidebar-item.collapsible > .item')) {
    const toggle = ({ target }: Event): void => {
      const isLink = target instanceof Element && target.closest('a') !== null
      if (!isLink) {
        const isClosed = title.nextElementSibling?.toggleAttribute('hidden') === true
        title.querySelector('.caret')?.setAttribute('aria-expanded', String(!isClosed))
      }
    }
    title.addEventListener('click', toggle, { signal })
  }
}

export function menus(signal: AbortSignal): void {
  for (const menu of MENUS) {
    const button = document.querySelector<HTMLElement>(menu.button)
    const holder = document.querySelector<HTMLElement>(menu.holder)
    const hiddenPart = document.querySelector<HTMLElement>(menu.hiddenPart)
    if (button && holder && hiddenPart) {
      disclosure(button, holder, hiddenPart, signal)
    }
  }
  sidebarSections(signal)
}
