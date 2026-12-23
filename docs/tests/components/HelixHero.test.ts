// Component test for HelixHero: the landing page's first screen, its typed examples and its helix.
import { mount } from '@vue/test-utils'
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest'
import { nextTick } from 'vue'
import HelixHero from '../../.vitepress/theme/components/HelixHero.vue'
import { paused } from '../../.vitepress/theme/components/home/motion.ts'
import { browser, violations } from './browser.ts'

const examples = [
  { ask: 'Is it safe?', skill: 'pharmgx-reporter', result: 'Yes' },
  { ask: 'What is it?', skill: 'vcf-annotator', result: 'A variant' },
]
const props = {
  examples,
  agents: ['Claude Code', 'Codex'],
  labels: { where: 'in {agent}', ran: 'Ran', pause: 'Pause', play: 'Play' },
}
const slots = { default: '<h1>Title</h1>', copy: '<button>Copy</button>', actions: '<a href="/">Start</a>' }

describe('helix hero', () => {
  beforeEach(() => {
    vi.useFakeTimers({ toFake: ['setInterval', 'clearInterval', 'setTimeout', 'clearTimeout'] })
  })

  afterEach(() => {
    vi.useRealTimers()
    vi.unstubAllGlobals()
    vi.restoreAllMocks()
    document.body.innerHTML = ''
  })

  it('types a question, names the skill that ran, then moves to the next question and agent', async () => {
    expect.hasAssertions()

    browser()
    const w = mount(HelixHero, { props, slots })

    expect(w.text()).toContain('Title')
    expect(w.text()).toContain('Start')
    expect(w.get('.where').text()).toBe('in Claude Code')

    vi.advanceTimersByTime(38 * 3)
    await nextTick()

    expect(w.get('.typed').text()).toBe('Is')

    vi.advanceTimersByTime(38 * 30)
    await nextTick()

    expect(w.get('.typed').text()).toBe('Is it safe?')
    expect(w.get('.ran').text()).toContain('pharmgx-reporter')

    vi.advanceTimersByTime(38 * 101)
    await nextTick()

    expect(w.get('.where').text()).toBe('in Codex')

    expect(w.get('.ask button').text()).toBe('Copy')

    w.unmount()
  })

  it('pauses the typing and the page, and goes on from there', async () => {
    expect.hasAssertions()

    browser()
    const w = mount(HelixHero, { props, slots })
    vi.advanceTimersByTime(38 * 3)
    await w.get('.cb-pause').trigger('click')
    vi.advanceTimersByTime(38 * 30)
    await nextTick()

    expect(w.get('.typed').text()).toBe('Is')
    expect(w.get('.cb-pause').attributes('aria-label')).toBe('Play')
    expect(paused.value).toBe(true)

    await w.get('.cb-pause').trigger('click')
    vi.advanceTimersByTime(38 * 30)
    await nextTick()

    expect(w.get('.typed').text()).toBe('Is it safe?')

    await w.get('.cb-pause').trigger('click')
    w.unmount()

    expect(paused.value).toBe(false)
  })

  it('shows each question complete under reduced motion', async () => {
    expect.hasAssertions()

    browser({ still: true })
    const w = mount(HelixHero, { props, slots })
    vi.advanceTimersByTime(40)
    await nextTick()

    expect(w.get('.typed').text()).toBe('Is it safe?')
    expect(w.get('.ran').text()).toContain('Yes')
  })

  it('draws the helix once the page has started, while it is on the screen, and stops with the page', () => {
    const page = browser()
    const fillText = vi.fn<() => void>()
    const pen = { fillText, clearRect: vi.fn<() => void>(), setTransform: vi.fn<() => void>() }
    vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(pen as never)
    // The stage fills the window; the words take a corner of it, which the helix leaves calm.
    vi.spyOn(HTMLElement.prototype, 'getBoundingClientRect').mockReturnValue(new DOMRect(0, 0, 60, 20))
    vi.spyOn(HTMLDivElement.prototype, 'getBoundingClientRect')
      .mockReturnValueOnce(new DOMRect(0, 0, 900, 700))
      .mockReturnValue(new DOMRect(0, 0, 60, 20))
    const w = mount(HelixHero, { props, slots, attachTo: document.body })

    expect(fillText).not.toHaveBeenCalled()

    vi.runOnlyPendingTimers()
    page.show(true)
    w.get('.hero').element.dispatchEvent(
      new PointerEvent('pointermove', { clientX: 450, clientY: 350, pointerType: 'mouse' }),
    )
    page.run(400)
    w.get('.hero').element.dispatchEvent(new PointerEvent('pointerleave'))
    page.run(400)

    expect(fillText.mock.calls.length).toBeGreaterThan(100)

    page.show(false)
    fillText.mockClear()
    page.run(400)

    expect(fillText).not.toHaveBeenCalled()

    w.unmount()
  })

  it('has no accessibility violations', async () => {
    expect.hasAssertions()

    browser()
    const w = mount(HelixHero, { props, slots, attachTo: document.body })
    vi.useRealTimers()

    await expect(violations(w)).resolves.toStrictEqual([])
  })
})
