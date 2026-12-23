// Component tests for the workshop slide decks of clawbio.ai (.vitepress/theme/home): the keys,
// buttons and swipes of SlideDeck, with slides as home/workshop-*-slides.md writes them.
import { mount } from '@vue/test-utils'
import axe from 'axe-core'
import { afterEach, describe, expect, it, vi } from 'vitest'
import { defineComponent, h, nextTick } from 'vue'
import Slide from '../../.vitepress/theme/components/deck/Slide.vue'
import SlideDeck from '../../.vitepress/theme/components/deck/SlideDeck.vue'

vi.mock('vitepress', async () => {
  const { defineComponent: define, h: render } = await import('vue')
  return {
    withBase: (path: string) => `/preview${path}`,
    useData: () => ({ title: { value: 'Deck' } }),
    Content: define({ render: () => render('p', 'Markdown') }),
  }
})

/** A five-slide deck: a title slide, a part slide and three plain ones. */
const Deck = defineComponent({
  render: () =>
    h(SlideDeck, { total: 5 }, () => [
      h(Slide, { n: 0, kind: 'title', subtitle: 'Subtitle' }, () => 'Title'),
      h(Slide, { n: 1 }, () => h('h2', 'One')),
      h(Slide, { n: 2, kind: 'part', part: 1 }, { default: () => 'Part', after: () => h('p', 'After') }),
      h(Slide, { n: 3 }, () => h('h2', 'Three')),
      h(Slide, { n: 4 }, () => h('h2', 'Four')),
    ]),
})

/** A touch event at x, as the deck reads it. */
const touch = (type: string, x: number): void => {
  const event = new Event(type) as Event & { touches: { clientX: number }[]; changedTouches: { clientX: number }[] }
  event.touches = [{ clientX: x }]
  event.changedTouches = [{ clientX: x }]
  document.dispatchEvent(event)
}

/** Presses a key; false when the deck took it (preventDefault). */
const press = (from: EventTarget, init: KeyboardEventInit): boolean =>
  from.dispatchEvent(new KeyboardEvent('keydown', { bubbles: true, cancelable: true, ...init }))

describe('workshop pages', () => {
  afterEach(() => {
    document.body.innerHTML = ''
  })

  describe('slide decks', () => {
    it('moves with the buttons, the keys and a swipe, and keeps within the deck', async () => {
      expect.hasAssertions()

      const w = mount(Deck, { attachTo: document.body })
      const slides = w.findAll('.slide')

      expect(slides[0]?.text()).toContain('ClawBio Workshop')
      expect(slides[2]?.text()).toContain('Part 1')
      expect(slides[2]?.classes()).toContain('section-slide')

      expect(w.get('.counter').text()).toBe(`1 / ${String(slides.length)}`)
      expect(w.findAll('.controls button')[0]?.attributes()).toHaveProperty('disabled')

      document.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight' }))
      document.dispatchEvent(new KeyboardEvent('keydown', { key: ' ' }))
      await nextTick()

      expect(w.get('.counter').text()).toBe(`3 / ${String(slides.length)}`)
      expect(slides[2]?.classes()).toContain('active')

      document.dispatchEvent(new KeyboardEvent('keydown', { key: 'End' }))
      await nextTick()

      expect(w.findAll('.controls button')[1]?.attributes()).toHaveProperty('disabled')
      expect(w.get('.progress rect').attributes('width')).toBe('100%')

      document.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowLeft' }))
      document.dispatchEvent(new KeyboardEvent('keydown', { key: 'x' }))
      await w.findAll('.controls button')[0]?.trigger('click')

      expect(w.get('.counter').text()).toBe(`${String(slides.length - 2)} / ${String(slides.length)}`)

      document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Home' }))
      touch('touchstart', 300)
      touch('touchend', 100)
      await nextTick()

      expect(w.get('.counter').text()).toBe(`2 / ${String(slides.length)}`)

      touch('touchstart', 100)
      touch('touchend', 120)
      await w.findAll('.controls button')[1]?.trigger('click')

      expect(w.get('.counter').text()).toBe(`3 / ${String(slides.length)}`)

      w.unmount()
    })
  })

  it("leaves the browser's shortcuts and a focused button's Space alone", async () => {
    expect.hasAssertions()

    const w = mount(Deck, { attachTo: document.body })

    press(document, { key: 'End' })

    expect(press(document, { key: 'ArrowLeft', altKey: true })).toBe(true)
    expect(press(document, { key: 'Home', ctrlKey: true })).toBe(true)
    expect(press(document, { key: 'ArrowLeft', metaKey: true })).toBe(true)
    expect(press(w.get('.controls button').element, { key: ' ' })).toBe(true)

    await nextTick()

    expect(w.get('.counter').text()).toBe('5 / 5')

    expect(press(w.get('.controls button').element, { key: 'ArrowLeft' })).toBe(false)

    await nextTick()

    expect(w.get('.counter').text()).toBe('4 / 5')

    w.unmount()
  })

  it('a deck has no axe-core violations', async () => {
    expect.hasAssertions()

    const w = mount(Deck, { attachTo: document.body })
    // Contrast needs real layout; the browser audit checks it on the built site.
    const result = await axe.run(w.element as Element, { rules: { 'color-contrast': { enabled: false } } })

    expect(result.violations.map((v) => `${v.id}: ${v.help}`)).toStrictEqual([])

    w.unmount()
  })
})
