// The prompt box's examples, typed out one after another: the question letter by letter, then what
// the skill answered, then the next example. Under reduced motion each question stands complete.
import { computed, onBeforeUnmount, onMounted, ref } from 'vue'
import type { ComputedRef, Ref } from 'vue'
import { paused } from './motion.ts'

export interface Example {
  /** What the person types. */
  ask: string
  /** The skill that runs. */
  skill: string
  /** What it hands back, in one line. */
  result: string
}

export interface Typing {
  example: ComputedRef<Example>
  typed: ComputedRef<string>
  /** True once the question is written and its skill has answered. */
  answered: ComputedRef<boolean>
  turn: Ref<number>
}

const TICK_MS = 38
/** Ticks after the last letter: before the answer shows, and before the next example starts. */
const ANSWER = 12
const NEXT = 120

export function useTyping(examples: () => readonly Example[]): Typing {
  const turn = ref(0)
  const tick = ref(0)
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
      } else if (paused.value) {
        // The words stay as they are.
      } else if (tick.value > length + NEXT) {
        play(turn.value + 1)
      } else {
        tick.value += 1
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
