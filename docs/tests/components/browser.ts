// What the animated components use of a browser and happy-dom lacks: a clock for animation frames,
// observers that report when told to, Element.animate and the reduced-motion setting.
import type { VueWrapper } from '@vue/test-utils'
import axe from 'axe-core'
import { vi } from 'vitest'

type Seen = (entries: { isIntersecting: boolean }[]) => void

export interface Browser {
  /** Runs animation frames for `ms` milliseconds, one every 50. */
  run: (ms: number) => void
  /** Tells every observer that its element is on, or off, the screen. */
  show: (isIntersecting: boolean) => void
  resize: () => void
  /** Animations started with Element.animate; `finish` ends them. */
  animated: () => number
  finish: () => void
}

/** An observer class that keeps its callback in `watching` from observe() to disconnect(). */
const observer = <T>(watching: Set<T>): new (report: T) => { observe: () => void; disconnect: () => void } =>
  class {
    private readonly report: T
    public constructor(report: T) {
      this.report = report
    }
    public observe(): void {
      watching.add(this.report)
    }
    public disconnect(): void {
      watching.delete(this.report)
    }
  }

/** Accessibility violations of a mounted component (colours and page regions are checked in the built site). */
export async function violations(w: VueWrapper): Promise<string[]> {
  const result = await axe.run(w.element as Element, {
    rules: { 'color-contrast': { enabled: false }, region: { enabled: false } },
  })
  return result.violations.map((v) => v.id)
}

/** Stands in for the browser until vi.unstubAllGlobals(). */
export function browser({ still = false } = {}): Browser {
  const frames = new Map<number, FrameRequestCallback>()
  const seen = new Set<Seen>()
  const sized = new Set<() => void>()
  const running: (() => void)[] = []
  let count = 0
  let id = 0
  let now = 0
  vi.spyOn(performance, 'now').mockImplementation(() => now)
  vi.stubGlobal('requestAnimationFrame', (f: FrameRequestCallback) => {
    id += 1
    frames.set(id, f)
    return id
  })
  vi.stubGlobal('cancelAnimationFrame', (n: number) => frames.delete(n))
  vi.stubGlobal('matchMedia', () => ({ matches: still, addEventListener: vi.fn<() => void>() }))
  vi.stubGlobal('IntersectionObserver', observer(seen))
  vi.stubGlobal('ResizeObserver', observer(sized))
  Element.prototype.animate = function animate() {
    count += 1
    return {
      addEventListener: (_: string, end: () => void) => running.push(end),
      cancel: vi.fn<() => void>(),
    } as unknown as Animation
  }
  Element.prototype.getAnimations = () =>
    running.length > 0 ? [{ cancel: vi.fn<() => void>() } as unknown as Animation] : []
  return {
    run: (ms) => {
      for (const until = now + ms; now < until;) {
        now += 50
        const due = [...frames.values()]
        frames.clear()
        for (const f of due) {
          f(now)
        }
      }
    },
    show: (isIntersecting) => {
      for (const report of seen) {
        report([{ isIntersecting }])
      }
    },
    resize: () => {
      for (const report of sized) {
        report()
      }
    },
    animated: () => count,
    finish: () => {
      for (const end of running.splice(0)) {
        end()
      }
    },
  }
}
