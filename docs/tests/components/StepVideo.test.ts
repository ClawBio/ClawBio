// Component test for StepVideo: a walkthrough video and the steps under it.
import { mount } from '@vue/test-utils'
import type { VueWrapper } from '@vue/test-utils'
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest'
import { nextTick } from 'vue'
import StepVideo from '../../.vitepress/theme/components/StepVideo.vue'
import { browser, violations } from './browser.ts'

vi.mock('vitepress', () => ({ withBase: (p: string) => p }))

const slot = '<ol><li><p>Open Terminal</p></li><li><p>Install</p></li><li><p>Read the report</p></li></ol>'
const page = (): VueWrapper =>
  mount(StepVideo, {
    props: { name: 'setup', starts: [0, 10, 20], title: 'Setting up' },
    slots: { default: slot },
    attachTo: document.body,
  })
const film = (w: VueWrapper): HTMLVideoElement => w.get('video').element
/** The steps on show: one. */
const shown = (w: VueWrapper): string[] => w.findAll('li.on').map((li) => li.text())
const playTo = async (w: VueWrapper, seconds: number): Promise<void> => {
  film(w).currentTime = seconds
  await w.get('video').trigger('timeupdate')
}

describe('step video', () => {
  beforeEach(() => {
    vi.spyOn(HTMLMediaElement.prototype, 'play').mockImplementation(async function play(this: HTMLMediaElement) {
      this.dispatchEvent(new Event('play'))
      await Promise.resolve()
    })
    vi.spyOn(HTMLMediaElement.prototype, 'pause').mockImplementation(function pause(this: HTMLMediaElement) {
      this.dispatchEvent(new Event('pause'))
    })
  })

  afterEach(() => {
    vi.unstubAllGlobals()
    vi.restoreAllMocks()
    document.body.innerHTML = ''
  })

  it('plays while it is on the screen and shows the step that is playing', async () => {
    expect.hasAssertions()

    const { show } = browser()
    const w = page()

    expect(shown(w)).toStrictEqual(['Open Terminal'])

    show(true)
    await nextTick()

    expect(w.get('.controls button').text()).toBe('Pause')

    await playTo(w, 12)

    expect(shown(w)).toStrictEqual(['Install'])
    expect(w.get('[aria-current]').text()).toBe('2. Install')
    expect(w.findAll('rect').map((r) => r.attributes('width'))).toStrictEqual(['1', '0.2', '0'])

    show(false)
    await nextTick()

    expect(w.get('.controls button').text()).toBe('Play')
  })

  it('jumps to a step and back to the start', async () => {
    expect.hasAssertions()

    browser()
    const w = page()
    await w.findAll('.list button')[2]?.trigger('click')

    expect(film(w).currentTime).toBe(20)
    expect(shown(w)).toStrictEqual(['Read the report'])

    await w.findAll('.controls button')[1]?.trigger('click')

    expect(shown(w)).toStrictEqual(['Open Terminal'])
    expect(w.get('.controls button').text()).toBe('Pause')
  })

  it('opens full screen where the browser can', async () => {
    expect.hasAssertions()

    browser()
    const full = vi.fn<() => Promise<void>>()
    Object.defineProperty(document, 'fullscreenEnabled', { configurable: true, value: true })
    const w = page()
    film(w).requestFullscreen = full
    await nextTick()
    await w.findAll('.controls button')[2]?.trigger('click')

    expect(full).toHaveBeenCalledExactlyOnceWith()
  })

  it('stays on a step while the reader uses it, until they press play', async () => {
    expect.hasAssertions()

    const { show } = browser()
    const w = page()
    show(true)
    await w.get('.steps').trigger('pointerdown')
    show(true)
    await nextTick()

    expect(w.get('.controls button').text()).toBe('Play')

    await w.get('.controls button').trigger('click')

    expect(w.get('.controls button').text()).toBe('Pause')
  })

  it('waits for the reader under reduced motion', async () => {
    expect.hasAssertions()

    const { show } = browser({ still: true })
    const w = page()
    show(true)
    await nextTick()

    expect(w.get('.controls button').text()).toBe('Play')
  })

  it('has no accessibility violations', async () => {
    expect.hasAssertions()

    browser()

    await expect(violations(page())).resolves.toStrictEqual([])
  })
})
