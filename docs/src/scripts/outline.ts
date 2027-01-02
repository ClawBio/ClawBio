const TOLERANCE_PX = 4

function isReached(heading: Element): boolean {
  const placeAfterLink = Number(getComputedStyle(heading).scrollMarginTop.replace('px', ''))
  return heading.getBoundingClientRect().top <= placeAfterLink + TOLERANCE_PX
}

export function outline(signal: AbortSignal): void {
  const list = document.querySelector('.page-outline')
  const marker = list?.querySelector<HTMLElement>('.outline-marker')
  if (!list || !marker) {
    return
  }
  const links = [...list.querySelectorAll<HTMLAnchorElement>('.outline-link')]
  const headings = links.map(({ hash }) => document.querySelector(`#${CSS.escape(decodeURIComponent(hash.slice(1)))}`))
  let shown: HTMLAnchorElement | undefined
  const update = (): void => {
    const isAtStart = scrollY < 1
    const isAtEnd = scrollY + innerHeight >= document.documentElement.scrollHeight
    const current = headings.findLastIndex((heading) => heading !== null && (isAtEnd || isReached(heading)))
    const link = isAtStart ? undefined : links[current]
    if (link === shown || !list.checkVisibility()) {
      return
    }
    shown?.classList.remove('active')
    link?.classList.add('active')
    shown = link
    marker.style.opacity = link ? '1' : '0'
    if (link) {
      const { top, height } = link.getBoundingClientRect()
      const start = marker.offsetParent?.getBoundingClientRect().top ?? 0
      marker.style.top = `${String(top - start + (height - marker.offsetHeight) / 2)}px`
      link.scrollIntoView({ block: 'nearest' })
    } else {
      list.closest('.aside-scroller')?.scrollTo({ top: 0 })
    }
  }
  update()
  addEventListener('scroll', update, { passive: true, signal })
  addEventListener('resize', update, { signal })
}
