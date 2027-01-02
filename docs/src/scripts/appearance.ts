import { store } from './dom.ts'

export function beforePaint(): void {
  const { classList } = document.documentElement
  let chosen: string | null
  try {
    chosen = localStorage.getItem('theme')
  } catch {
    chosen = null
  }
  classList.add('js')
  classList.toggle('dark', chosen !== 'light')
  classList.toggle('mac', /Mac|iPhone|iPod|iPad/iu.test(navigator.platform))
}

const applyStylesNow = (element: Element): void => {
  getComputedStyle(element).getPropertyValue('opacity')
}

function withoutTransitions(changeColours: () => void): void {
  const style = document.createElement('style')
  style.textContent = '*,*::before,*::after{transition:none!important}'
  document.head.append(style)
  changeColours()
  applyStylesNow(style)
  style.remove()
}

export function appearance(signal: AbortSignal): void {
  const { classList } = document.documentElement
  const switches = document.querySelectorAll('.theme-switch')
  const mark = (): void => {
    for (const button of switches) {
      button.setAttribute('aria-checked', String(classList.contains('dark')))
    }
  }
  const change = (): void => {
    withoutTransitions(() => {
      store('localStorage', 'theme', classList.toggle('dark') ? 'dark' : 'light')
      mark()
    })
  }
  mark()
  for (const button of switches) {
    button.addEventListener('click', change, { signal })
  }
}
