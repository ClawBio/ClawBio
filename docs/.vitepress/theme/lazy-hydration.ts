// Lazy hydration for parts of the default theme that the first screen does not need (Vue 3.5
// hydration strategies), so the page's first hydration task is shorter (Lighthouse Total
// Blocking Time). Their HTML from the build is on screen, and its links work, from the first
// paint; each part takes over the HTML when its strategy fires.
//
// Three details make this safe for the default theme:
// - Each part is keyed by the route, so after a client-side navigation it is mounted afresh with
//   the new page's data instead of waiting, unhydrated, with the previous page's HTML.
// - Its slots are marked stable and it takes no props, so a re-render of the layout never asks
//   Vue to update a part that has not hydrated yet (which Vue cannot do).
// - Once hydrated, its elements get the classes the client render gave them. The top bar and
//   the outline read state that the layout sets as it mounts (the page's headings), and Vue
//   corrects text and children while hydrating but not attributes. The outline's list is
//   filled in then, which Vue would report as a mismatch: its root carries
//   data-allow-mismatch="children" (Vue's marker for an expected difference).
import {
  defineAsyncComponent,
  defineComponent,
  h,
  hydrateOnIdle,
  hydrateOnInteraction,
  hydrateOnMediaQuery,
  hydrateOnVisible,
  isVNode,
  normalizeClass,
} from 'vue'
import type { Component, HydrationStrategy, VNode } from 'vue'
import { useRoute } from 'vitepress'

const USE_EVENTS: (keyof HTMLElementEventMap)[] = ['click', 'focusin', 'keydown', 'pointerenter']

/** Hydrates when the browser is next idle, or at once if the reader uses the part first (Vue
 * replays the event once the part has hydrated). */
export function idleOrOnUse(): HydrationStrategy {
  return (hydrate, forEachElement) => {
    let done = false
    const once = (): void => {
      if (!done) {
        done = true
        hydrate()
      }
    }
    const stopIdle = hydrateOnIdle()(once, forEachElement)
    const stopUse = hydrateOnInteraction(USE_EVENTS)(once, forEachElement)
    return () => {
      stopIdle?.()
      stopUse?.()
    }
  }
}

/** Idle on wide screens, otherwise on first use (narrow screens keep the sidebar off-canvas
 * until the menu opens). */
export function idleOnWideElseOnUse(query: string): HydrationStrategy {
  return (hydrate, forEachElement) =>
    matchMedia(query).matches
      ? hydrateOnIdle()(hydrate, forEachElement)
      : hydrateOnInteraction(USE_EVENTS)(hydrate, forEachElement)
}

/** The strategy for each deferred default-theme component. */
const STRATEGIES: Readonly<Record<string, () => HydrationStrategy>> = {
  // The outline is display: none below 80rem (VPDoc.vue).
  VPDocAside: () => hydrateOnMediaQuery('(min-width: 80rem)'),
  // Edit link and previous/next page, at the end of the article.
  VPDocFooter: () => hydrateOnVisible({ rootMargin: '200px' }),
  // The top bar: search, menus and the appearance switch.
  VPNav: idleOrOnUse,
  // The sidebar is beside the content from 60rem (VPSidebar.vue).
  VPSidebarGroup: () => idleOnWideElseOnUse('(min-width: 60rem)'),
}

/** Attributes for a part's root element. */
const ROOT_ATTRS: Readonly<Record<string, Readonly<Record<string, string>>>> = {
  VPDocAside: { 'data-allow-mismatch': 'children' },
}

/** The names this module can defer. */
export const DEFERRED = Object.keys(STRATEGIES)

/** Gives each element under vnode the class its vnode has. */
export function syncClasses(vnode: VNode): void {
  if (vnode.component) {
    syncClasses(vnode.component.subTree)
    return
  }
  const { el } = vnode
  if (typeof vnode.type === 'string' && el instanceof Element && vnode.props && 'class' in vnode.props) {
    const wanted = normalizeClass(vnode.props['class'])
    if ((el.getAttribute('class') ?? '') !== wanted) {
      el.setAttribute('class', wanted)
    }
  }
  if (Array.isArray(vnode.children)) {
    for (const child of vnode.children) {
      if (isVNode(child)) {
        syncClasses(child)
      }
    }
  }
}

/** The stand-in for the default theme's `name` component, keyed by route. */
export function lazyComponent(name: string, loader: () => Promise<Component>): Component {
  const strategy = STRATEGIES[name]
  if (strategy === undefined) {
    throw new Error(`No hydration strategy for ${name}`)
  }
  const inner = defineAsyncComponent({ loader, hydrate: strategy() })
  return defineComponent({
    name: `Lazy${name}`,
    inheritAttrs: false,

    setup(_props, { attrs, slots }) {
      const route = useRoute()
      return () =>
        h(
          inner,
          { ...attrs, ...ROOT_ATTRS[name], key: route.path, onVnodeMounted: syncClasses },
          { ...slots, $stable: true },
        )
    },
  })
}
