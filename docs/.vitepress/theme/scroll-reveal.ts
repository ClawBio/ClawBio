// The landing-style pages' scroll animation: each heading, paragraph, card and row rises into place
// as the reader reaches it. The design system's motion rules set the numbers: 400 ms for a reveal, at
// most 12 px of movement, 40 ms between items and one easing curve (--cb-ease-standard).
//
// The page is complete without it. A part is hidden only while it waits just below the window, so
// what is on the screen at the start, a page without scripts and everything further down stay visible.
// Under reduced motion nothing happens at all.

const PARTS = '.cb-section > *'
/** Lists of items that come in one by one. */
const LISTS = '.cards, .same-answer, ul:not(.crowd), .VPFeatures'
const ITEMS = '.cards > *, .same-answer tr, ul > li, .VPFeatures .item'
/** Parts that move on their own as the page scrolls, or stay put while it does. */
const OWN = '.scene, .trail, .herd, .race, .hatch, .crowd, .data-list'

const RISE = { opacity: [0, 1], translate: ['0 12px', '0 0'] }
const TIMING = { duration: 400, easing: 'cubic-bezier(0.22, 1, 0.36, 1)', fill: 'backwards' } as const
const STAGGER_MS = 40
/** The longest wait of a group's last item, in items. */
const MOST = 8

/** The things that come in on their own: a list's items, else the part itself. */
function pieces(root: ParentNode): Element[] {
  const found: Element[] = []
  for (const part of root.querySelectorAll(PARTS)) {
    if (part.matches(LISTS)) {
      found.push(...part.querySelectorAll(ITEMS))
    } else if (!part.matches(OWN)) {
      found.push(part)
    }
  }
  return found
}

/** Starts the reveals under `root`; returns what stops them and shows everything (nothing, under reduced motion). */
export function revealOnScroll(root: ParentNode): (() => void) | undefined {
  if (matchMedia('(prefers-reduced-motion: reduce)').matches) {
    return undefined
  }
  const waiting = new Map<Element, Animation>()
  const stop = new AbortController()

  const showing = new IntersectionObserver(
    (entries) => {
      const due = entries.filter((e) => e.isIntersecting)
      for (const [i, { target }] of due.entries()) {
        const run = waiting.get(target)
        run?.effect?.updateTiming({ delay: Math.min(i, MOST) * STAGGER_MS })
        run?.play()
        waiting.delete(target)
        showing.unobserve(target)
      }
    },
    { rootMargin: '0px 0px -48px' },
  )
  const near = new IntersectionObserver(
    (entries) => {
      for (const { isIntersecting, boundingClientRect, target } of entries) {
        if (isIntersecting) {
          near.unobserve(target)
          // Already on the screen, or passed: it stays as it is.
          if (boundingClientRect.top >= innerHeight) {
            const run = target.animate(RISE, TIMING)
            run.pause()
            waiting.set(target, run)
            showing.observe(target)
          }
        }
      }
    },
    { rootMargin: '0px 0px 50%' },
  )
  const showAll = (): void => {
    for (const run of waiting.values()) {
      run.cancel()
    }
    waiting.clear()
  }
  // The keyboard can reach a part at the window's very edge, and paper has no scrolling.
  document.addEventListener(
    'focusin',
    ({ target }) => {
      for (const [part, run] of waiting) {
        if (target instanceof Node && part.contains(target)) {
          run.cancel()
          waiting.delete(part)
        }
      }
    },
    { signal: stop.signal },
  )
  addEventListener('beforeprint', showAll, { signal: stop.signal })

  for (const piece of pieces(root)) {
    near.observe(piece)
  }
  return () => {
    stop.abort()
    near.disconnect()
    showing.disconnect()
    showAll()
  }
}
