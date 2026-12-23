// Deferred hydration of default-theme parts (.vitepress/theme/lazy-hydration.ts) and the
// appearance switch without start-up cost (.vitepress/theme/appearance.ts).
import { mount } from '@vue/test-utils'
import { afterEach, describe, expect, it, vi } from 'vitest'
import { defineComponent, h, nextTick, ref } from 'vue'
import type { FunctionalComponent, Ref, VNode } from 'vue'
import { NO_TRANSITIONS, instantToggle } from '../../.vitepress/theme/appearance.ts'
import {
  DEFERRED,
  idleOnWideElseOnUse,
  idleOrOnUse,
  lazyComponent,
  syncClasses,
} from '../../.vitepress/theme/lazy-hydration.ts'

const route = { path: '/a' }
vi.mock('vitepress', () => ({ useRoute: () => route }))

/** Runs pending idle callbacks (happy-dom's requestIdleCallback is a timer). */
const idle = async (): Promise<void> => {
  await new Promise((resolve) => {
    setTimeout(resolve, 5)
  })
}

function setMedia(matches: boolean): void {
  vi.stubGlobal('matchMedia', () => ({ matches }))
}

function element(): HTMLElement {
  const el = document.createElement('div')
  document.body.append(el)
  return el
}

/** The forEachElement argument of a hydration strategy, over one element. */
function only(el: Element): (visit: (node: Element) => unknown) => void {
  return (visit) => {
    visit(el)
  }
}

const Part = defineComponent({
  setup:
    (_props, { slots }) =>
    () =>
      h('div', { class: 'part' }, slots['default']?.()),
})

describe('strategies', () => {
  afterEach(() => {
    vi.unstubAllGlobals()
    document.body.innerHTML = ''
  })

  it('idleOrOnUse hydrates once, on use if that comes first', async () => {
    expect.hasAssertions()

    const el = element()
    const hydrate = vi.fn<() => void>()
    const stop = idleOrOnUse()(hydrate, only(el))
    el.dispatchEvent(new MouseEvent('click'))
    await idle()

    expect(hydrate.mock.calls).toStrictEqual([[]])

    stop?.()
  })

  it('idleOrOnUse hydrates when idle without use', async () => {
    expect.hasAssertions()

    const hydrate = vi.fn<() => void>()
    idleOrOnUse()(hydrate, only(element()))
    await idle()

    expect(hydrate.mock.calls).toStrictEqual([[]])
  })

  it('idleOnWideElseOnUse waits for use on narrow screens and for idle on wide ones', async () => {
    expect.hasAssertions()

    setMedia(false)
    const el = element()
    const narrow = vi.fn<() => void>()
    idleOnWideElseOnUse('(min-width: 60rem)')(narrow, only(el))
    await idle()

    expect(narrow).not.toHaveBeenCalled()

    el.dispatchEvent(new FocusEvent('focusin'))

    expect(narrow.mock.calls).toStrictEqual([[]])

    setMedia(true)
    const wide = vi.fn<() => void>()
    idleOnWideElseOnUse('(min-width: 60rem)')(wide, only(element()))
    await idle()

    expect(wide.mock.calls).toStrictEqual([[]])
  })
})

describe('syncClasses', () => {
  it('gives each element its vnode’s class, through components and children', async () => {
    expect.hasAssertions()

    const on = ref(false)
    const Inner: FunctionalComponent = () => h('span', { class: { on: on.value } }, 'x')
    let root: VNode | undefined
    const Outer: FunctionalComponent = () => (root = h('div', { class: ['a', 'b'] }, [h(Inner), 'text']))
    const wrapper = mount(Outer, { attachTo: document.body })
    on.value = true
    await nextTick()
    const outer = wrapper.element as HTMLElement
    const span = wrapper.find('span').element
    outer.setAttribute('class', 'stale')
    span.setAttribute('class', 'old')
    syncClasses(root as VNode)

    expect(outer.getAttribute('class')).toBe('a b')
    expect(span.getAttribute('class')).toBe('on')

    wrapper.unmount()
  })
})

describe('lazyComponent', () => {
  it('names the parts it defers and refuses others', () => {
    expect.hasAssertions()

    expect(DEFERRED).toStrictEqual(['VPDocAside', 'VPDocFooter', 'VPNav', 'VPSidebarGroup'])
    expect(() => lazyComponent('VPFooter', () => Promise.resolve({}))).toThrow('No hydration strategy for VPFooter')
  })

  it('renders the part, with its slots and root attributes, on a client mount', async () => {
    expect.hasAssertions()

    setMedia(true)
    const Lazy = lazyComponent('VPDocAside', () => Promise.resolve(Part))
    const wrapper = mount(Lazy, { slots: { default: () => 'slot' }, attachTo: document.body })
    await idle()

    expect(wrapper.find('.part').text()).toBe('slot')
    expect(wrapper.find('.part').attributes('data-allow-mismatch')).toBe('children')

    wrapper.unmount()
    vi.unstubAllGlobals()
  })
})

describe('instantToggle', () => {
  it('flips the appearance with transitions off until the new colours apply', async () => {
    expect.hasAssertions()

    const state = { value: true }
    const pending = instantToggle(state as Ref<boolean>)()

    expect(document.head.querySelector('style')?.textContent).toBe(NO_TRANSITIONS)
    expect(state.value).toBe(false)

    await pending

    expect(document.head.querySelector('style')).toBeNull()
  })
})
