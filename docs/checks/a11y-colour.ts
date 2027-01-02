import type { Page } from 'playwright-core'

function answerColourMisuse(): string {
  const CHOSEN =
    '[aria-current]:not([aria-current="false"]), [aria-selected="true"], [aria-pressed="true"], [aria-checked="true"]'
  const NO_LINES = '0px 0px 0px 0px'
  const LEAST_RATIO = 3

  const pixel = new OffscreenCanvas(1, 1).getContext('2d', { willReadFrequently: true })
  const luminanceOf = (layers: string[]): number => {
    if (!pixel) {
      throw new Error('no canvas')
    }
    pixel.clearRect(0, 0, 1, 1)
    for (const colour of layers) {
      pixel.fillStyle = colour
      pixel.fillRect(0, 0, 1, 1)
    }
    const [r = 0, g = 0, b = 0] = [...pixel.getImageData(0, 0, 1, 1).data].map((v) =>
      v <= 10.31 ? v / 3294.6 : ((v / 255 + 0.055) / 1.055) ** 2.4,
    )
    return 0.2126 * r + 0.7152 * g + 0.0722 * b
  }
  const standApart = (first: string[], second: string[]): boolean => {
    const [light = 0, dark = 0] = [luminanceOf(first), luminanceOf(second)].toSorted((a, b) => b - a)
    return (light + 0.05) / (dark + 0.05) >= LEAST_RATIO
  }

  const isClear = (colour: string): boolean => /^(?:transparent|rgba\(.*, 0\)|.*\/ 0\))$/u.test(colour)
  const visibleBorders = (style: CSSStyleDeclaration): string =>
    (['Top', 'Right', 'Bottom', 'Left'] as const)
      .map((side) => (isClear(style[`border${side}Color`]) ? '0px' : style[`border${side}Width`]))
      .join(' ')
  const pseudoElement = (el: Element, name: '::before' | '::after'): string => {
    const style = getComputedStyle(el, name)
    const isDrawn = !['none', 'normal'].includes(style.content) && style.display !== 'none' && style.opacity !== '0'
    return isDrawn
      ? [
          style.content,
          style.width,
          style.height,
          style.maskImage,
          visibleBorders(style),
          isClear(style.backgroundColor),
        ].join(' ')
      : ''
  }
  const looksApartFromColour = (el: Element): string =>
    [el, ...el.querySelectorAll('*')]
      .map((part) => {
        const style = getComputedStyle(part)
        return [
          style.fontWeight,
          style.textDecorationLine,
          style.outlineStyle === 'none' ? '' : style.outlineWidth,
          style.boxShadow === 'none' ? '' : 'shadow',
          style.transform,
          style.display,
          visibleBorders(style),
          pseudoElement(part, '::before'),
          pseudoElement(part, '::after'),
        ].join('|')
      })
      .join(';')

  const backgroundsBehind = (el: Element): string[] => {
    const layers: string[] = []
    for (let part: Element | null = el; part; part = part.parentElement) {
      layers.unshift(getComputedStyle(part).backgroundColor)
    }
    return layers
  }
  const textColour = (el: Element): string[] => [getComputedStyle(el).color]
  const differOnlyInColour = (a: Element, b: Element): boolean =>
    looksApartFromColour(a) === looksApartFromColour(b) &&
    !standApart(backgroundsBehind(a), backgroundsBehind(b)) &&
    !standApart(textColour(a), textColour(b))

  const isVisible = (el: Element): boolean => el.checkVisibility({ visibilityProperty: true, opacityProperty: true })
  const describe = (el: Element): string =>
    `${el.localName}.${[...el.classList].join('.')} "${el.textContent.trim().slice(0, 40)}"`

  const hasLine = (el: Element): boolean => {
    const style = getComputedStyle(el)
    return style.textDecorationLine.includes('underline') || visibleBorders(style) !== NO_LINES
  }
  const isInSentence = (link: Element): boolean =>
    [...(link.closest('p, li, td, dd')?.childNodes ?? [])].some(
      (node) => node instanceof Text && /\p{L}{2}/u.test(node.textContent),
    )
  const isPlainLink = (link: Element): boolean =>
    isVisible(link) &&
    isInSentence(link) &&
    link.textContent.trim() !== '' &&
    ![link, ...link.querySelectorAll('*')].some((part) => hasLine(part))

  const notChosenNeighbour = (chosen: Element): Element | undefined => {
    let neighbour: Element | undefined
    for (let group = chosen.parentElement; group && !neighbour; group = group.parentElement) {
      neighbour = [...group.querySelectorAll(`${chosen.localName}:not(${CHOSEN})`)].find(
        (el) => el.role === chosen.role && el.classList[0] === chosen.classList[0] && isVisible(el),
      )
    }
    return neighbour
  }
  const isChosenByColourOnly = (chosen: Element): boolean => {
    const neighbour = notChosenNeighbour(chosen)
    return neighbour !== undefined && differOnlyInColour(chosen, neighbour)
  }

  const plainLink = [...document.querySelectorAll('main :is(p, li, td, dd) a[href]')].find((link) => isPlainLink(link))
  if (plainLink) {
    return `only its colour sets this link apart from the sentence: ${describe(plainLink)}`
  }
  const chosen = [...document.querySelectorAll(CHOSEN)].find((el) => isVisible(el) && isChosenByColourOnly(el))
  return chosen ? `only its colour shows that this one is chosen: ${describe(chosen)}` : ''
}

export async function installColourAnswer(page: Page): Promise<void> {
  await page.evaluate(`globalThis.a11yAnswers['style_color_misuse'] = ${answerColourMisuse.toString()}`)
}
