// Component test for ScrollScene: the picture follows the step that is being read.
import { mount } from '@vue/test-utils'
import { afterEach, describe, expect, it, vi } from 'vitest'
import { h, nextTick } from 'vue'
import ScrollScene from '../../.vitepress/theme/components/ScrollScene.vue'
import { violations } from './browser.ts'

type Report = (entries: { isIntersecting: boolean; target: Element }[]) => void

const steps = [
  { figure: '100', text: 'began' },
  { figure: 'Two left', text: 'ended', note: 'a source' },
]
const scene = (): ReturnType<typeof mount> =>
  mount(ScrollScene, {
    props: { steps },
    slots: { default: ({ step }: { step: number }) => h('b', `picture ${String(step)}`) },
    attachTo: document.body,
  })

/** Stands in for IntersectionObserver; returns what reports to it. */
function observer(): { report: Report; stopped: () => boolean } {
  const own: { report?: Report } = {}
  const disconnect = vi.fn<() => void>()
  vi.stubGlobal(
    'IntersectionObserver',
    class {
      public observe = vi.fn<() => void>()
      public disconnect = disconnect
      public constructor(report: Report) {
        own.report = report
      }
    },
  )
  return {
    report: (entries) => {
      own.report?.(entries)
    },
    stopped: () => disconnect.mock.calls.length > 0,
  }
}

describe('scrolling scene', () => {
  afterEach(() => {
    vi.unstubAllGlobals()
  })

  it('shows the picture of the step on screen, and keeps it when that step leaves', async () => {
    expect.hasAssertions()

    const { report, stopped } = observer()
    const w = scene()

    expect(w.get('.stage').text()).toBe('picture 0')

    const target = w.findAll('li')[1]?.element as Element
    report([{ isIntersecting: true, target }])
    await nextTick()

    expect(w.get('.stage').text()).toBe('picture 1')
    expect(w.get('li.on').text()).toContain('a source')

    report([{ isIntersecting: false, target }])
    await nextTick()

    expect(w.get('.stage').text()).toBe('picture 1')

    w.unmount()

    expect(stopped()).toBe(true)
  })

  it('says every step in its text and has no accessibility violations', async () => {
    expect.hasAssertions()

    observer()
    const w = scene()

    expect(w.findAll('li').map((li) => li.get('.figure').text())).toStrictEqual(['100', 'Two left'])
    await expect(violations(w)).resolves.toStrictEqual([])

    w.unmount()
  })
})
