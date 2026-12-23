// The theme switch without the start-up cost. VueUse's useDark (which VitePress uses for the
// appearance) by default adds a "no transitions" stylesheet and forces a style recalculation
// every time it writes the dark class, including once while the page hydrates, when the inline
// script has already set that class: a full-document style pass inside the first long task. The
// site sets disableTransition: false (config.ts) and keeps the instant switch here instead, for
// the clicks on the switch only.
import { nextTick } from 'vue'
import type { Ref } from 'vue'

/** VueUse's rule: no transitions while the colours change. */
export const NO_TRANSITIONS =
  '*,*::before,*::after{-webkit-transition:none!important;-moz-transition:none!important;-o-transition:none!important;-ms-transition:none!important;transition:none!important}'

/** The handler VPSwitchAppearance injects as 'toggle-appearance'. */
export function instantToggle(isDark: Ref<boolean>): () => Promise<void> {
  return async () => {
    const style = document.createElement('style')
    style.textContent = NO_TRANSITIONS
    document.head.append(style)
    isDark.value = !isDark.value
    // useDark writes the class in a post-flush watcher; nextTick waits for that flush.
    await nextTick()
    // Reading a computed style applies the new colours before the rule goes away.
    getComputedStyle(style).getPropertyValue('opacity')
    style.remove()
  }
}

/**
 * Marks the built page's theme switches with the visitor's scheme. The page is built in dark, and
 * hydration leaves an attribute that differs as it is, so in light the switch would stay checked.
 */
export function markAppearance(isDark: boolean): void {
  for (const toggle of document.querySelectorAll('.VPSwitchAppearance')) {
    toggle.setAttribute('aria-checked', String(isDark))
  }
}
