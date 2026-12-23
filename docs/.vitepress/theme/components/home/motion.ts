// Whether the visitor paused a page's moving parts (the pause button on the landing, Events and
// community pages): the helix, the typed examples, the evidence sources, the hopping dinosaurs and the
// herd's wandering. What a visitor starts
// themselves, such as feeding the herd, still moves. WCAG 2.2.2 asks for it; reduced motion needs no button.
import { computed, ref } from 'vue'

export const paused = ref(false)

/** The button's icon, 12 by 12: two bars, or a triangle while paused. */
export const icon = computed(() => (paused.value ? 'M2 0l9 6-9 6z' : 'M1 0h3v12H1zM8 0h3v12H8z'))

/** What every such button has, given its two names. */
export function pauseButton(names: { pause?: string; play?: string }): Record<string, unknown> {
  const name = paused.value ? names.play : names.pause
  return {
    'data-pause': '',
    'aria-label': name,
    title: name,
    onClick: () => {
      paused.value = !paused.value
    },
  }
}
