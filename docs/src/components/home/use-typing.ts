import { computed, onBeforeUnmount, onMounted, shallowRef } from 'vue'
import type { ComputedRef, Ref } from 'vue'
import { paused } from '../shared/motion.ts'

export interface Example {
  ask: string
  skill: string
  result: string
}

export interface Typing {
  example: ComputedRef<Example>
  typed: ComputedRef<string>
  answered: ComputedRef<boolean>
  turn: Readonly<Ref<number>>
}

const TICK_MS = 38
const ANSWER = 12
const NEXT = 120

export function useTyping(examples: () => readonly Example[]): Typing {
  const turn = shallowRef(0)
  const tick = shallowRef(0)
  let timer: ReturnType<typeof setInterval> | undefined
  const example = computed(() => examples()[turn.value % examples().length] ?? { ask: '', skill: '', result: '' })
  const play = (i: number): void => {
    turn.value = i
    tick.value = 0
  }
  onMounted(() => {
    const still = matchMedia('(prefers-reduced-motion: reduce)')
    timer = setInterval(() => {
      const { length } = example.value.ask
      if (still.matches) {
        tick.value = length + ANSWER + 1
      } else if (!paused.value) {
        if (tick.value > length + NEXT) {
          play(turn.value + 1)
        } else {
          tick.value += 1
        }
      }
    }, TICK_MS)
  })
  onBeforeUnmount(() => {
    clearInterval(timer)
  })
  return {
    example,
    typed: computed(() => example.value.ask.slice(0, tick.value)),
    answered: computed(() => tick.value > example.value.ask.length + ANSWER),
    turn,
  }
}
