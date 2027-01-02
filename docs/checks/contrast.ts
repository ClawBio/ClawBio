import process from 'node:process'
import type { ElementHandle, Page } from 'playwright-core'
import { everyPage, scanPages } from './a11y-pages.ts'
import { revealAll, startAll, waitForTabStops } from './a11y-answers.ts'
import { writeReport } from './lib.ts'

const TEXT_RATIO = 7
const LARGE_TEXT_RATIO = 4.5
const FOCUS_RATIO = 3
const FOCUS_RING_WIDTH = 2
const SHARE_LEFT_BY_ROUND_CORNERS = 0.85
const WITHOUT_MOTION =
  '*, *::before, *::after { transition: none !important; animation: none !important; content-visibility: visible !important; }'
const WITHOUT_TEXT = `*, *::before, *::after {
  color: transparent !important; -webkit-text-fill-color: transparent !important; caret-color: transparent !important;
  text-shadow: none !important; text-decoration-color: transparent !important; }
  svg :is(text, tspan) { fill: transparent !important; }`

type Box = readonly [x: number, y: number, width: number, height: number]

interface Run {
  mark: string
  selector: string
  text: string
  colour: string
  halo: string
  opacity: number
  target: number
  pinned: boolean
  boxes: Box[]
}

export interface Finding {
  mark: string
  selector: string
  text: string
  colour: string
  behind: string
  ratio: number
  target: number
}

function readText(wanted: { text: number; largeText: number }): Run[] {
  const describe = (el: Element): string => {
    const nameAndClasses = (e: Element): string => [e.localName, ...[...e.classList].slice(0, 2)].join('.')
    return [el.parentElement, el]
      .filter((e) => e !== null)
      .map((e) => nameAndClasses(e))
      .join(' > ')
  }
  const withAncestors = (el: Element): Element[] => {
    const elements: Element[] = []
    for (let e: Element | null = el; e; e = e.parentElement) {
      elements.push(e)
    }
    return elements
  }
  const px = (length: string): number => Number(length.replace('px', ''))
  const opacityOf = (all: number[]): number => {
    let product = 1
    for (const n of all) {
      product *= n
    }
    return product
  }
  interface Ancestor {
    element: Element
    style: CSSStyleDeclaration
  }
  type Edges = Record<'left' | 'right' | 'top' | 'bottom', number>
  const areaNotCutOff = (ancestors: Ancestor[]): Edges => {
    const areas = ancestors
      .filter(({ element, style }) => element !== document.body && style.overflowX !== 'visible')
      .map(({ element }) => element.getBoundingClientRect())
    return {
      left: Math.max(...areas.map((area) => area.left), -Infinity),
      right: Math.min(...areas.map((area) => area.right), Infinity),
      top: Math.max(...areas.map((area) => area.top), -Infinity),
      bottom: Math.min(...areas.map((area) => area.bottom), Infinity),
    }
  }
  const visibleLines = (node: Node, area: Edges): Box[] => {
    const LEAST_HEIGHT = 4
    const range = document.createRange()
    range.selectNodeContents(node)
    return [...range.getClientRects()].flatMap((line): Box[] => {
      const x = Math.max(line.left, area.left) + 1
      const y = Math.max(line.top, area.top)
      const width = Math.min(line.right, area.right) - 1 - x
      const height = Math.min(line.bottom, area.bottom) - y
      return width >= 1 && height > LEAST_HEIGHT ? [[x + scrollX, y + scrollY, width, height]] : []
    })
  }
  const targetFor = (style: CSSStyleDeclaration): number => {
    const LARGE = 24
    const LARGE_IF_BOLD = 18.66
    const isBold = Number(style.fontWeight) >= 700
    return px(style.fontSize) >= (isBold ? LARGE_IF_BOLD : LARGE) ? wanted.largeText : wanted.text
  }
  const colours = (el: Element, style: CSSStyleDeclaration): { colour: string; halo: string } => {
    if (el.closest('svg') === null) {
      return { colour: style.color, halo: '' }
    }
    const hasHalo = style.stroke !== 'none' && style.paintOrder.startsWith('stroke') && px(style.strokeWidth) >= 3
    return { colour: style.fill, halo: hasHalo ? style.stroke : '' }
  }
  const isPinned = (ancestors: Ancestor[], boxes: Box[]): boolean =>
    ancestors.some(({ style }) => ['fixed', 'sticky'].includes(style.position)) &&
    boxes.every(([, y, , height]) => y + height <= innerHeight)
  const SKIP = 'script, style, noscript, template, :disabled, [aria-disabled="true"]'
  const isShown = (el: Element): boolean =>
    el.closest(SKIP) === null && el.checkVisibility({ visibilityProperty: true, opacityProperty: true })
  const read = (node: Node, el: HTMLElement): Run[] => {
    const style = getComputedStyle(el)
    const ancestors = withAncestors(el).map((element) => ({ element, style: getComputedStyle(element) }))
    const boxes = visibleLines(node, areaNotCutOff(ancestors))
    const isForScreenReadersOnly = ancestors.some((ancestor) => ancestor.style.clipPath.startsWith('inset(50%'))
    if (boxes.length === 0 || isForScreenReadersOnly) {
      return []
    }
    el.dataset['contrast'] ??= String(document.querySelectorAll('[data-contrast]').length)
    return [
      {
        mark: el.dataset['contrast'],
        selector: describe(el),
        text: String(node.textContent).trim().slice(0, 40),
        ...colours(el, style),
        opacity: opacityOf(ancestors.map((ancestor) => Number(ancestor.style.opacity))),
        target: targetFor(style),
        pinned: isPinned(ancestors, boxes),
        boxes,
      },
    ]
  }
  const modal = document.querySelector('dialog:modal') ?? document.body
  const walker = document.createTreeWalker(modal, NodeFilter.SHOW_TEXT)
  const nodes: Node[] = []
  while (walker.nextNode()) {
    if (!walker.currentNode.parentElement?.closest('[inert]')) {
      nodes.push(walker.currentNode)
    }
  }
  return nodes
    .filter((node) => node.textContent?.trim() !== '')
    .flatMap((node) => (node.parentElement && isShown(node.parentElement) ? read(node, node.parentElement) : []))
}

interface Pictures {
  wholePage: string
  firstScreen: string
  runs: Run[]
}

async function lowContrast({ wholePage, firstScreen, runs }: Pictures): Promise<Finding[]> {
  const LINE_SPACE_ABOVE = 0.12
  const HEIGHT_OF_LETTERS = 0.76
  const SHARE_THAT_COUNTS = 0.01
  const load = async (png: string): Promise<OffscreenCanvasRenderingContext2D> => {
    const image = new Image()
    image.src = `data:image/png;base64,${png}`
    await image.decode()
    const context = new OffscreenCanvas(image.width, image.height).getContext('2d', { willReadFrequently: true })
    if (!context) {
      throw new Error('no canvas')
    }
    context.drawImage(image, 0, 0)
    return context
  }
  const swatch = new OffscreenCanvas(1, 1).getContext('2d', { willReadFrequently: true })
  const rgba = (colour: string): number[] => {
    swatch?.clearRect(0, 0, 1, 1)
    if (swatch) {
      swatch.fillStyle = colour
      swatch.fillRect(0, 0, 1, 1)
    }
    return [...(swatch?.getImageData(0, 0, 1, 1).data ?? [])]
  }
  const linear = (v: number): number => (v <= 10.31 ? v / 3294.6 : ((v / 255 + 0.055) / 1.055) ** 2.4)
  const luminance = ([r = 0, g = 0, b = 0]: readonly number[]): number =>
    0.2126 * linear(r) + 0.7152 * linear(g) + 0.0722 * linear(b)
  const hex = (c: readonly number[]): string =>
    `#${c
      .slice(0, 3)
      .map((v) => Math.round(v).toString(16).padStart(2, '0'))
      .join('')}`
  const pictures = { wholePage: await load(wholePage), firstScreen: await load(firstScreen) }
  const countColours = (data: Uint8ClampedArray, counts: Map<string, number>): void => {
    const OPAQUE = 255
    for (let i = 0; i < data.length; i += 4) {
      if (data[i + 3] === OPAQUE) {
        const key = data.slice(i, i + 3).join(',')
        counts.set(key, (counts.get(key) ?? 0) + 1)
      }
    }
  }
  const sum = (all: Iterable<number>): number => {
    let total = 0
    for (const n of all) {
      total += n
    }
    return total
  }
  const pixelsBehind = (run: Run): Map<string, number> => {
    const counts = new Map<string, number>()
    if (run.halo !== '') {
      return counts.set(rgba(run.halo).slice(0, 3).join(','), 1)
    }
    const picture = run.pinned ? pictures.firstScreen : pictures.wholePage
    for (const [x, y, width, height] of run.boxes) {
      const { data } = picture.getImageData(
        Math.round(x),
        Math.round(y + height * LINE_SPACE_ABOVE),
        Math.max(1, Math.round(width)),
        Math.max(1, Math.round(height * HEIGHT_OF_LETTERS)),
      )
      countColours(data, counts)
    }
    return counts
  }
  return runs.flatMap((run) => {
    const ink = rgba(run.colour)
    const alpha = ((ink[3] ?? 255) / 255) * run.opacity
    const counts = pixelsBehind(run)
    const enoughPixels = sum(counts.values()) * SHARE_THAT_COUNTS
    const fromLowestRatio = [...counts]
      .map(([key, pixels]) => {
        const ground = key.split(',').map(Number)
        const textOnGround = ground.map((v, i) => (ink[i] ?? 0) * alpha + v * (1 - alpha))
        const [light = 0, dark = 0] = [luminance(textOnGround), luminance(ground)].toSorted((a, b) => b - a)
        return { ground, pixels, ratio: (light + 0.05) / (dark + 0.05) }
      })
      .toSorted((a, b) => a.ratio - b.ratio)
    let pixelsSoFar = 0
    const worst = fromLowestRatio.find(({ pixels }) => {
      pixelsSoFar += pixels
      return pixelsSoFar >= enoughPixels
    })
    return worst && worst.ratio < run.target
      ? [
          {
            mark: run.mark,
            selector: run.selector,
            text: run.text,
            colour: hex(ink),
            behind: hex(worst.ground),
            ratio: worst.ratio,
            target: run.target,
          },
        ]
      : []
  })
}

async function drop(tag: ElementHandle): Promise<void> {
  await tag.evaluate((el) => {
    if (el instanceof Element) {
      el.remove()
    }
  })
}

async function inView(page: Page, finding: Finding): Promise<Finding[]> {
  const { mark, text } = finding
  await page.evaluate((n) => {
    document.querySelector(`[data-contrast="${n}"]`)?.scrollIntoView({ block: 'center', behavior: 'instant' })
  }, mark)
  const runs = await page.evaluate(readText, { text: TEXT_RATIO, largeText: LARGE_TEXT_RATIO })
  const again = runs.filter((r) => r.mark === mark && r.text === text)
  const at = await page.evaluate(() => [scrollX, scrollY, innerHeight] as const)
  for (const run of again) {
    run.pinned = true
    run.boxes = run.boxes.map(([x, y, w, h]) => [x - at[0], y - at[1], w, h])
  }
  if (again.length === 0 || again.some((r) => r.boxes.some(([, y, , h]) => y < 0 || y + h > at[2]))) {
    return [finding]
  }
  const clear = await page.addStyleTag({ content: WITHOUT_TEXT })
  const shot = await page.screenshot()
  await drop(clear)
  const png = shot.toString('base64')
  return page.evaluate(lowContrast, { wholePage: png, firstScreen: png, runs: again })
}

export async function textContrast(page: Page): Promise<Finding[]> {
  const still = await page.addStyleTag({ content: WITHOUT_MOTION })
  await page.evaluate(() => {
    scrollTo(0, 0)
  })
  await page.waitForTimeout(100)
  const runs = await page.evaluate(readText, { text: TEXT_RATIO, largeText: LARGE_TEXT_RATIO })
  const clear = await page.addStyleTag({ content: WITHOUT_TEXT })
  const first = await page.screenshot()
  const whole = await page.screenshot({ fullPage: true })
  const low = await page.evaluate(lowContrast, {
    wholePage: whole.toString('base64'),
    firstScreen: first.toString('base64'),
    runs,
  })
  await drop(clear)
  const findings: Finding[] = []
  for (const f of low) {
    findings.push(...(await inView(page, f)))
  }
  await drop(still)
  return findings
}

export const contrastWords = (f: Finding): string =>
  `"${f.text}" ${f.colour} on ${f.behind} is ${f.ratio.toFixed(2)}:1 < ${String(f.target)}:1`

async function pixelsChanged([before, after, ratio]: readonly [string, string, number]): Promise<number> {
  const read = async (png: string): Promise<Uint8ClampedArray> => {
    const image = new Image()
    image.src = `data:image/png;base64,${png}`
    await image.decode()
    const context = new OffscreenCanvas(image.width, image.height).getContext('2d')
    context?.drawImage(image, 0, 0)
    return context?.getImageData(0, 0, image.width, image.height).data ?? new Uint8ClampedArray()
  }
  const pixelsBefore = await read(before)
  const pixelsAfter = await read(after)
  const linear = (v = 0): number => (v <= 10.31 ? v / 3294.6 : ((v / 255 + 0.055) / 1.055) ** 2.4)
  const luminance = (pixels: Uint8ClampedArray, i: number): number =>
    0.2126 * linear(pixels[i]) + 0.7152 * linear(pixels[i + 1]) + 0.0722 * linear(pixels[i + 2])
  let count = 0
  for (let i = 0; i < pixelsBefore.length; i += 4) {
    const [light = 0, dark = 0] = [luminance(pixelsBefore, i), luminance(pixelsAfter, i)].toSorted((a, b) => b - a)
    if ((light + 0.05) / (dark + 0.05) >= ratio) {
      count += 1
    }
  }
  return count
}

async function boxAndVisibleEdges(
  page: Page,
  id: string,
): Promise<Record<'x' | 'y' | 'width' | 'height' | 'edges', number> | null> {
  const box = await page.evaluate(async (n) => {
    const release = (): void => {
      if (document.activeElement instanceof HTMLElement || document.activeElement instanceof SVGElement) {
        document.activeElement.blur()
      }
    }
    const lengthInWindow = (from: number, to: number, end: number): number =>
      Math.max(0, Math.min(to, end) - Math.max(from, 0))
    const sharedWidth = (a: DOMRect | undefined, b: DOMRect): number =>
      a ? Math.max(0, Math.min(a.right, b.right) - Math.max(a.left, b.left)) : 0
    const edgesOfLine = (line: DOMRect, i: number, lines: DOMRect[]): number => {
      const sidesInWindow = [line.left >= 0, line.right <= innerWidth].filter(Boolean).length
      const endsInWindow = [line.top >= 0, line.bottom <= innerHeight].filter(Boolean).length
      const across = lengthInWindow(line.left, line.right, innerWidth) * endsInWindow
      const down = lengthInWindow(line.top, line.bottom, innerHeight) * sidesInWindow
      return across + down - 2 * sharedWidth(lines[i - 1], line)
    }
    const sum = (lengths: number[]): number => {
      let total = 0
      for (const length of lengths) {
        total += length
      }
      return total
    }
    const el = document.querySelector(`[data-focus-kind="${n}"]`)
    if (!el) {
      return null
    }
    const settle = async (block: ScrollLogicalPosition): Promise<DOMRect> => {
      el.scrollIntoView({ block })
      await new Promise((resolve) => {
        requestAnimationFrame(resolve)
      })
      return el.getBoundingClientRect()
    }
    scrollTo(0, 0)
    openMenuAround(el)
    await settle('nearest')
    const { top, bottom } = await settle('nearest')
    const HEIGHT_OF_TOP_BARS = 100
    const ROOM_FOR_RING = 10
    if (top < HEIGHT_OF_TOP_BARS || bottom > innerHeight - ROOM_FOR_RING) {
      await settle('center')
      await settle('center')
    }
    release()
    const { x, y, width, height } = el.getBoundingClientRect()
    const edges = sum([...el.getClientRects()].map((line, i, lines) => edgesOfLine(line, i, lines)))
    return { x, y, width, height, edges }
  }, id)
  return box && Math.min(box.width, box.height) >= 4 ? box : null
}

type Clip = Record<'x' | 'y' | 'width' | 'height', number>

async function roomAround(page: Page, box: Clip): Promise<Clip | null> {
  const [right, bottom] = await page.evaluate(() => [innerWidth, innerHeight] as const)
  const x = Math.max(0, Math.floor(box.x) - 10)
  const y = Math.max(0, Math.floor(box.y) - 10)
  const width = Math.min(right, Math.ceil(box.x + box.width) + 10) - x
  const height = Math.min(bottom, Math.ceil(box.y + box.height) + 10) - y
  return Math.min(width, height) < 5 ? null : { x, y, width, height }
}

async function focusChange(page: Page, id: string): Promise<{ pixels: number; needed: number } | null> {
  const box = await boxAndVisibleEdges(page, id)
  const clip = box && (await roomAround(page, box))
  if (!clip) {
    return null
  }
  const before = await page.screenshot({ clip })
  const isOutOfReachNow = await page.evaluate((n) => {
    const el = document.querySelector<HTMLElement>(`[data-focus-kind="${n}"]`)
    el?.focus({ preventScroll: true, focusVisible: true })
    return el === null || (document.activeElement !== el && isOutOfReach(el))
  }, id)
  if (isOutOfReachNow) {
    return null
  }
  const after = await page.screenshot({ clip })
  const pixels = await page.evaluate(pixelsChanged, [
    before.toString('base64'),
    after.toString('base64'),
    FOCUS_RATIO,
  ] as const)
  return { pixels, needed: Math.round(FOCUS_RING_WIDTH * box.edges * SHARE_LEFT_BY_ROUND_CORNERS) }
}

async function focusContrast(page: Page): Promise<{ selector: string; pixels: number; needed: number }[]> {
  const still = await page.addStyleTag({ content: WITHOUT_MOTION })
  await waitForTabStops(page)
  const kinds = await page.evaluate(() => {
    const seen = new Set<string>()
    const own = (e: Element | null): string => (e ? [e.localName, ...e.classList].join('.') : '')
    const takesFocus = (el: Element): boolean =>
      !el.matches(':disabled') && el.checkVisibility({ visibilityProperty: true, opacityProperty: true })
    const all = document.querySelectorAll<HTMLElement>(
      ':is(a[href], button, input, select, textarea, summary, [tabindex="0"])',
    )
    return [...all].flatMap((el, i) => {
      const kind = `${own(el.parentElement)} > ${own(el)}`
      if (seen.has(kind) || !takesFocus(el)) {
        return []
      }
      seen.add(kind)
      el.dataset['focusKind'] = String(i)
      return [{ kind, id: String(i) }]
    })
  })
  const out: { selector: string; pixels: number; needed: number }[] = []
  for (const { kind, id } of kinds) {
    const seen = await focusChange(page, id)
    if (seen && seen.pixels < seen.needed) {
      out.push({ selector: kind, ...seen })
    }
  }
  await drop(still)
  await page.evaluate(() => {
    ;(document.activeElement as HTMLElement | null)?.blur()
  })
  return out
}

if (process.argv[1] === import.meta.filename) {
  const pages = everyPage()
  const problems: string[] = []
  await scanPages(
    pages,
    async (page, path, view) => {
      await startAll(page)
      for (const f of await focusContrast(page)) {
        problems.push(
          `${path} ${view.name}: focus on ${f.selector} changes ${String(f.pixels)} px < ${String(f.needed)} px`,
        )
      }
      await revealAll(page)
      for (const f of await textContrast(page)) {
        problems.push(`${path} ${view.name}: ${f.selector} ${contrastWords(f)}`)
      }
    },
    (path, view, message) => {
      problems.push(`${path} ${view.name}: ${message}`)
    },
  )
  const file = writeReport('contrast.json', { pages, problems })
  console.log(
    `contrast: ${String(pages.length)} pages, light and dark, phone and desktop: ${String(problems.length)} problems. Report: ${file}`,
  )
  for (const p of problems) {
    console.log(`  ${p}`)
  }
  process.exit(problems.length > 0 ? 1 : 0)
}
