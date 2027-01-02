import { onBeforeUnmount, shallowRef } from 'vue'
import type { Ref } from 'vue'

export interface Copying {
  copied: Readonly<Ref<boolean>>
  copy: (text: string) => Promise<boolean>
  clear: () => void
}

export function useCopy(ms: number): Copying {
  const copied = shallowRef(false)
  let timer: ReturnType<typeof setTimeout> | undefined
  const clear = (): void => {
    clearTimeout(timer)
    copied.value = false
  }
  onBeforeUnmount(clear)
  async function copy(text: string): Promise<boolean> {
    try {
      await navigator.clipboard.writeText(text)
    } catch {
      return false
    }
    copied.value = true
    clearTimeout(timer)
    timer = setTimeout(clear, ms)
    return true
  }
  return { copied, copy, clear }
}
