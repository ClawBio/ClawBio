export const announce = (text: string): void => {
  document.querySelector('#cb-status')?.replaceChildren(text)
}

export const LAST_SEARCH = 'clawbio:search'

export type Storage = 'localStorage' | 'sessionStorage'

function unlessStorageIsBlocked<T>(use: () => T): T | null {
  try {
    return use()
  } catch {
    return null
  }
}

export const stored = (storage: Storage, key: string): string | null =>
  unlessStorageIsBlocked(() => globalThis[storage].getItem(key))

export const store = (storage: Storage, key: string, value: string): void => {
  unlessStorageIsBlocked(() => {
    globalThis[storage].setItem(key, value)
  })
}

export const calm = (): boolean => matchMedia('(prefers-reduced-motion: reduce)').matches
