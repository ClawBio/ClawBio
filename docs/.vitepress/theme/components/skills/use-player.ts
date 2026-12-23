// Plays a run of `length()` seconds, round and round, while it is on the screen. The page is built
// with the run's end on show; under reduced motion it stays there until the reader moves it.
import { onBeforeUnmount, onMounted, ref } from 'vue'
import type { Ref } from 'vue'

export interface Player {
  time: Ref<number>
  playing: Ref<boolean>
  replay: () => void
}

export function usePlayer(length: () => number, stage: Readonly<Ref<HTMLElement | null>>): Player {
  const time = ref(length())
  const playing = ref(false)
  let frame = 0
  let last = 0
  let seen: IntersectionObserver | undefined
  const replay = (): void => {
    time.value = 0
    playing.value = true
  }
  const tick = (now: number): void => {
    frame = requestAnimationFrame(tick)
    if (playing.value) {
      time.value = (time.value + Math.min(0.1, (now - last) / 1000)) % length()
    }
    last = now
  }
  onMounted(() => {
    if (!matchMedia('(prefers-reduced-motion: reduce)').matches) {
      replay()
    }
    seen = new IntersectionObserver((entries) => {
      cancelAnimationFrame(frame)
      if (entries.some((e) => e.isIntersecting)) {
        last = performance.now()
        frame = requestAnimationFrame(tick)
      }
    })
    if (stage.value) {
      seen.observe(stage.value)
    }
  })
  onBeforeUnmount(() => {
    cancelAnimationFrame(frame)
    seen?.disconnect()
  })
  return { time, playing, replay }
}
