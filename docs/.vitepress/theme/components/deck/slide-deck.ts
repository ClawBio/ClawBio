// The workshop slide decks (workshop-slides.html, workshop-gwas-slides.html): one slide at a time,
// moved by the Prev and Next buttons, the arrow keys and Space, Home and End, or a swipe.
import { computed, onBeforeUnmount, onMounted, ref } from 'vue'
import type { ComputedRef, InjectionKey, Ref } from 'vue'

export interface SlideDeck {
  /** The shown slide, from 0. */
  current: Ref<number>
  total: number
  go: (step: number) => void
  goTo: (slide: number) => void
  /** "3 / 20" */
  counter: ComputedRef<string>
  /** The progress bar's share, in percent. */
  progress: ComputedRef<number>
}

/** The shown slide, for the deck's slides (SlideDeck provides it, DeckSlide reads it). */
export const CURRENT_SLIDE: InjectionKey<Ref<number>> = Symbol('current slide')

/** A swipe moves a slide when the finger travels further than this, in CSS pixels. */
const SWIPE = 50

/** A key the browser or a control acts on itself: a shortcut (Alt+Left goes back), or Space on a button. */
const isTaken = (event: KeyboardEvent): boolean =>
  event.altKey ||
  event.ctrlKey ||
  event.metaKey ||
  (event.key === ' ' && event.target instanceof Element && event.target.closest('button') !== null)

export function useSlideDeck(total: number): SlideDeck {
  const current = ref(0)
  const goTo = (slide: number): void => {
    current.value = Math.max(0, Math.min(total - 1, slide))
  }
  const go = (step: number): void => {
    goTo(current.value + step)
  }
  const KEYS: Record<string, () => void> = {
    ArrowRight: () => {
      go(1)
    },
    ' ': () => {
      go(1)
    },
    ArrowLeft: () => {
      go(-1)
    },
    Home: () => {
      goTo(0)
    },
    End: () => {
      goTo(total - 1)
    },
  }
  const onKey = (event: KeyboardEvent): void => {
    const action = isTaken(event) ? undefined : KEYS[event.key]
    if (action) {
      event.preventDefault()
      action()
    }
  }
  let touchX = 0
  const onTouchStart = (event: TouchEvent): void => {
    touchX = event.touches[0]?.clientX ?? 0
  }
  const onTouchEnd = (event: TouchEvent): void => {
    const dx = (event.changedTouches[0]?.clientX ?? touchX) - touchX
    if (Math.abs(dx) > SWIPE) {
      go(dx < 0 ? 1 : -1)
    }
  }
  onMounted(() => {
    document.addEventListener('keydown', onKey)
    document.addEventListener('touchstart', onTouchStart)
    document.addEventListener('touchend', onTouchEnd)
  })
  onBeforeUnmount(() => {
    document.removeEventListener('keydown', onKey)
    document.removeEventListener('touchstart', onTouchStart)
    document.removeEventListener('touchend', onTouchEnd)
  })
  return {
    current,
    total,
    go,
    goTo,
    counter: computed(() => `${String(current.value + 1)} / ${String(total)}`),
    progress: computed(() => ((current.value + 1) / total) * 100),
  }
}
