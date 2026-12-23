// What the site adds to VitePress' menu button, tabs and code groups.
import { afterEach, describe, expect, it } from 'vitest'
import { nextTick } from 'vue'
import { completeWidgets, nameCodeGroups } from '../../.vitepress/theme/a11y/widgets.ts'

const TABS = `<div class="plugin-tabs--tab-list" role="tablist">
  <button role="tab">macOS</button><button role="tab">Linux</button><button role="tab">Windows</button></div>`

describe('completeWidgets', () => {
  afterEach(() => {
    document.body.innerHTML = ''
  })

  it('names the phone menu on its button while the menu is open', async () => {
    expect.assertions(2)

    document.body.innerHTML = '<button class="VPNavBarHamburger" aria-expanded="false"></button>'
    completeWidgets()
    const button = document.querySelector('button')
    button?.setAttribute('aria-expanded', 'true')
    await nextTick()

    expect(button?.getAttribute('aria-controls')).toBe('VPNavScreen')

    button?.setAttribute('aria-expanded', 'false')
    await nextTick()

    expect(button?.hasAttribute('aria-controls')).toBe(false)
  })

  it.each([
    ['End', 'Windows'],
    ['Home', 'macOS'],
  ])('%s focuses and opens the tab %s', (key, name) => {
    expect.assertions(2)

    document.body.innerHTML = TABS
    completeWidgets()
    const opened: string[] = []
    document.body.addEventListener('click', ({ target }) => {
      opened.push((target as HTMLElement).textContent)
    })
    const [, middle] = document.querySelectorAll<HTMLElement>('[role="tab"]')
    middle?.focus()
    middle?.dispatchEvent(new KeyboardEvent('keydown', { key, bubbles: true }))

    expect(document.activeElement?.textContent).toBe(name)
    expect(opened).toContain(name)
  })
})

describe('nameCodeGroups', () => {
  it('makes the choices a named radio group', () => {
    expect.assertions(2)

    document.body.innerHTML = '<div class="vp-code-group"><div class="tabs"></div></div>'
    nameCodeGroups()
    const choices = document.querySelector('.tabs')

    expect(choices?.getAttribute('role')).toBe('radiogroup')
    expect(choices?.getAttribute('aria-label')).toBe('Versions of this code')
  })
})
