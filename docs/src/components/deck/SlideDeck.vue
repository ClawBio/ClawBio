<script setup lang="ts">
import { computed, onBeforeUnmount, onMounted, shallowRef, useTemplateRef, watch } from 'vue'
import type { ComputedRef, Ref } from 'vue'
import { announce } from '../../scripts/dom.ts'

interface SlideDeck {
  current: Readonly<Ref<number>>
  go: (step: number) => void
  goTo: (slide: number) => void
  counter: ComputedRef<string>
  progress: ComputedRef<number>
}
const WORDS = { previous: 'Prev', next: 'Next' }
const SWIPE = 50
const isIn = (parts: string, { target }: Event): boolean => target instanceof Element && target.closest(parts) !== null
const isTaken = (event: KeyboardEvent): boolean =>
  event.altKey || event.ctrlKey || event.metaKey || isIn(event.key === ' ' ? 'button, dialog' : 'dialog, table', event)
function useSlideDeck(total: () => number): SlideDeck {
  const current = shallowRef(0)
  const goTo = (slide: number): void => {
    current.value = Math.max(0, Math.min(total() - 1, slide))
    announce(`Slide ${String(current.value + 1)} of ${String(total())}`)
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
      goTo(total() - 1)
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
    if (Math.abs(dx) > SWIPE && !isIn('table', event)) {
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
    go,
    goTo,
    counter: computed(() => `${String(current.value + 1)} / ${String(total())}`),
    progress: computed(() => ((current.value + 1) / total()) * 100),
  }
}

const { title, total } = defineProps<{
  title: string
  total: number
}>()
defineSlots<{ default: () => unknown }>()
const deck = useSlideDeck(() => total)
const slides = useTemplateRef<HTMLElement>('slides')
watch(deck.current, (shown) => {
  for (const [i, slide] of (slides.value?.querySelectorAll('.slide') ?? []).entries()) {
    slide.classList.toggle('active', i === shown)
  }
})
</script>

<template>
  <main class="cb-root-main" :aria-label="title">
    <div class="deck-page">
      <div class="cb-deck">
        <svg class="progress" aria-hidden="true"><rect :width="`${deck.progress.value}%`" height="100%" /></svg>
        <div class="counter">{{ deck.counter.value }}</div>
        <div ref="slides" class="deck">
          <slot />
        </div>
        <div class="controls">
          <button type="button" :disabled="deck.current.value === 0" @click="deck.go(-1)">
            <span class="icon-arrow-left" aria-hidden="true"></span> {{ WORDS.previous }}
          </button>
          <button type="button" :disabled="deck.current.value === total - 1" @click="deck.go(1)">
            {{ WORDS.next }} <span class="icon-arrow-right" aria-hidden="true"></span>
          </button>
        </div>
      </div>
    </div>
  </main>
</template>
