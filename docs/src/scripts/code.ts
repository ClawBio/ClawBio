import { announce } from './dom.ts'

function keepInPlace(element: HTMLElement, change: () => void): void {
  const before = element.getBoundingClientRect().top
  change()
  scrollBy({ top: element.getBoundingClientRect().top - before, behavior: 'instant' })
}

function choose(all: readonly HTMLElement[], chosen: HTMLElement): void {
  keepInPlace(chosen, () => {
    for (const tab of all) {
      tab.setAttribute('aria-selected', String(tab === chosen))
      tab.tabIndex = tab === chosen ? 0 : -1
      document.querySelector(`#${tab.getAttribute('aria-controls') ?? ''}`)?.toggleAttribute('hidden', tab !== chosen)
    }
  })
  chosen.focus()
}

export function tabs(signal: AbortSignal): void {
  for (const group of document.querySelectorAll('.cb-tabs')) {
    const all = [...group.querySelectorAll<HTMLElement>(':scope > div > [role=tab]')]
    for (const [i, tab] of all.entries()) {
      const moves: Record<string, number> = { ArrowRight: i + 1, ArrowLeft: i - 1, Home: 0, End: -1 }
      tab.addEventListener(
        'click',
        () => {
          choose(all, tab)
        },
        { signal },
      )
      tab.addEventListener(
        'keydown',
        (event) => {
          const to = moves[event.key]
          if (to !== undefined) {
            event.preventDefault()
            choose(all, all.at(to % all.length) ?? tab)
          }
        },
        { signal },
      )
    }
  }
}

const COPIED_MS = 2000

function copyableText(block: Element): string {
  const code = document.createElement('div')
  code.innerHTML = block.querySelector('pre')?.innerHTML ?? ''
  for (const line of code.querySelectorAll('.diff.remove')) {
    line.remove()
  }
  const text = code.textContent
  const isShell = /\blanguage-(?:shellscript|shell|bash|sh|zsh)\b/u.test(block.className)
  return isShell ? text.replaceAll(/^ *[$>] /gmu, '').trim() : text
}

async function copy(button: Element): Promise<void> {
  const show = (isCopied: boolean, text: string): void => {
    button.classList.toggle('copied', isCopied)
    announce(text)
  }
  try {
    await navigator.clipboard.writeText(copyableText(button.parentElement ?? button))
    show(true, 'Copied')
  } catch {
    show(false, 'The browser did not allow the copy')
  }
  setTimeout(show, COPIED_MS, false, '')
}

export function listenToCodeBlocks(): void {
  document.addEventListener('click', ({ target }) => {
    const button = target instanceof Element ? target.closest('div[class*="language-"] > button.copy') : null
    if (button) {
      void copy(button)
    }
  })
  document.addEventListener('change', ({ target }) => {
    const group = target instanceof Element ? target.closest('.code-group') : null
    const inputs = [...(group?.querySelectorAll('.tabs input') ?? [])]
    for (const [i, block] of [...(group?.querySelectorAll('.blocks > *') ?? [])].entries()) {
      block.classList.toggle('active', inputs[i] === target)
    }
  })
}
