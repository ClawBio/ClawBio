import { defineComponent, h, onBeforeUnmount, onMounted, readonly, shallowRef } from 'vue'
import type { Ref } from 'vue'

const isPaused = shallowRef(false)
export const paused = readonly(isPaused)

interface Names {
  pause?: string | undefined
  play?: string | undefined
}

export const PauseButton = defineComponent(
  (props: Names) => {
    const press = (): void => {
      isPaused.value = !isPaused.value
    }
    onBeforeUnmount(() => {
      isPaused.value = false
    })
    return () => {
      const name = (isPaused.value ? props.play : props.pause) ?? ''
      return h('button', { type: 'button', 'data-pause': '', title: name, onClick: press }, [
        h('span', { class: 'visually-hidden' }, name),
        h('span', { class: isPaused.value ? 'icon-play' : 'icon-pause', 'aria-hidden': 'true' }),
      ])
    }
  },
  { props: { pause: { type: String, default: '' }, play: { type: String, default: '' } } },
)

export function onFirstSight(element: Readonly<Ref<Element | null>>, run: () => void, threshold = 0): void {
  let seen: IntersectionObserver | undefined
  onMounted(() => {
    seen = new IntersectionObserver(
      (entries) => {
        if (entries.some((e) => e.isIntersecting)) {
          seen?.disconnect()
          run()
        }
      },
      { threshold },
    )
    if (element.value) {
      seen.observe(element.value)
    }
  })
  onBeforeUnmount(() => {
    seen?.disconnect()
  })
}
