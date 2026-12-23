// The landing-style pages' scroll animation: what it moves, when, and that it never leaves a part hidden.
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest'
import { revealOnScroll } from '../../.vitepress/theme/scroll-reveal.ts'

type Report = (entries: Partial<IntersectionObserverEntry>[]) => void

const reports: Report[] = []
const unobserve = vi.fn<(e: Element) => void>()
const watched: Element[] = []
const observe = (e: Element): void => {
  watched.push(e)
}
const runs = new Map<Element, { delay: number; state: string }>()

/** Tells the observer (0: below the window, 1: on the screen) about elements at `top`. */
function report(which: 0 | 1, elements: Element[], top = innerHeight + 50): void {
  // The code makes the observer of what shows first.
  reports[1 - which]?.(
    elements.map((target) => ({ target, isIntersecting: true, boundingClientRect: new DOMRect(0, top, 100, 50) })),
  )
}
/** Element.animate, noting what becomes of each animation in `runs`. */
function animate(this: Element): Animation {
  const run = { delay: 0, state: 'running' }
  runs.set(this, run)
  return {
    pause: () => (run.state = 'paused'),
    play: () => (run.state = 'running'),
    cancel: () => (run.state = 'cancelled'),
    effect: { updateTiming: ({ delay }: { delay: number }) => (run.delay = delay) },
  } as unknown as Animation
}

const all = (selector: string): Element[] => [...document.querySelectorAll(selector)]

describe('scroll reveal', () => {
  beforeEach(() => {
    document.body.innerHTML = `<section class="cb-section"><h2>Title</h2><p><a href="/">Link</a></p>
      <div class="scene"><p>Own</p></div><div class="cards"><a>1</a><a>2</a></div></section>`
    vi.stubGlobal('matchMedia', () => ({ matches: false }))
    vi.stubGlobal(
      'IntersectionObserver',
      class {
        public unobserve = unobserve
        public disconnect = vi.fn<() => void>()
        public constructor(r: Report) {
          reports.push(r)
        }
        public observe = observe
      },
    )
    Element.prototype.animate = animate
  })

  afterEach(() => {
    vi.unstubAllGlobals()
    reports.length = 0
    watched.length = 0
    runs.clear()
    document.body.innerHTML = ''
  })

  it('brings in headings, text and each card, one after another, and leaves scenes alone', () => {
    revealOnScroll(document)

    expect(watched).toStrictEqual(all('h2, section > p, .cards > a'))

    report(0, all('.cards > a'))

    expect(all('.cards > a').map((e) => runs.get(e)?.state)).toStrictEqual(['paused', 'paused'])

    report(1, all('.cards > a'))

    expect(all('.cards > a').map((e) => runs.get(e))).toStrictEqual([
      { delay: 0, state: 'running' },
      { delay: 40, state: 'running' },
    ])
  })

  it('never hides what is on the screen already', () => {
    revealOnScroll(document)
    report(0, all('h2'), 100)

    expect(runs.size).toBe(0)
  })

  it('shows a waiting part when the keyboard reaches it, and all of them for paper or at the end', () => {
    const stop = revealOnScroll(document)
    report(0, all('h2, section > p, .cards > a'))
    document.querySelector('a')?.dispatchEvent(new FocusEvent('focusin', { bubbles: true }))

    expect(all('h2, section > p').map((e) => runs.get(e)?.state)).toStrictEqual(['paused', 'cancelled'])

    dispatchEvent(new Event('beforeprint'))

    expect([...runs.values()].every((r) => r.state === 'cancelled')).toBe(true)

    report(0, all('h2'))
    stop?.()

    expect(runs.get(document.querySelector('h2') as Element)?.state).toBe('cancelled')
  })

  it('does nothing under reduced motion', () => {
    vi.stubGlobal('matchMedia', () => ({ matches: true }))

    expect(revealOnScroll(document)).toBeUndefined()
    expect(watched).toHaveLength(0)
  })
})
