import { calm } from './dom.ts'

const PARTS = '.cb-section > *'
const LISTS = '.cards, .same-answer, ul:not(.crowd), .features'
const ITEMS = '.cards > *, .same-answer tr, ul > li, .features > *'
const OWN = '.scene, .trail, .herd, .race, .hatch, .crowd, .data-list'

const RISE = { opacity: [0, 1], translate: ['0 12px', '0 0'] }
const TIMING = { duration: 400, easing: 'cubic-bezier(0.22, 1, 0.36, 1)', fill: 'backwards' } as const
const STAGGER_MS = 40
const MOST = 8

function pieces(): Element[] {
  const found: Element[] = []
  for (const child of document.querySelectorAll(PARTS)) {
    const part = child.matches('astro-island') ? (child.firstElementChild ?? child) : child
    if (part.matches(LISTS)) {
      found.push(...part.querySelectorAll(ITEMS))
    } else if (!part.matches(OWN)) {
      found.push(part)
    }
  }
  return found
}

export function revealOnScroll(signal: AbortSignal): void {
  if (calm()) {
    return
  }
  const waiting = new Map<Element, Animation>()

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
    { signal },
  )
  addEventListener(
    'beforeprint',
    () => {
      for (const run of waiting.values()) {
        run.cancel()
      }
      waiting.clear()
    },
    { signal },
  )

  for (const piece of pieces()) {
    near.observe(piece)
  }
}
