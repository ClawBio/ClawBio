// Colour maths behind checks/cvd.mts.
import { describe, expect, it } from 'vitest'
import {
  contrast,
  deltaE2000,
  mixSrgb,
  over,
  parseHex,
  resolveColour,
  schemeVars,
  simulate,
  textlessBadges,
  toHex,
  toLab,
} from '../../checks/colour.ts'

describe('cIEDE2000', () => {
  // Sharma, Wu & Dalal (2005), table 1.
  it.each([
    [[50, 2.6772, -79.7751], [50, 0, -82.7485], 2.0425],
    [[50, 0, 0], [50, -1, 2], 2.3669],
    [[50, 2.5, 0], [73, 25, -18], 27.1492],
    [[22.7233, 20.0904, -46.694], [23.0331, 14.973, -42.5619], 2.0373],
    [[2.0776, 0.0795, -1.135], [0.9033, -0.0636, -0.5514], 0.9082],
  ])('%j vs %j is %f', (a, b, want) => {
    expect(deltaE2000(a, b)).toBeCloseTo(want, 3)
    expect(deltaE2000(b, a)).toBeCloseTo(want, 3)
  })

  it('is 0 for identical colours', () => {
    expect(deltaE2000([40, 10, 10], [40, 10, 10])).toBe(0)
  })
})

describe('lab and contrast', () => {
  it('converts sRGB to D65 Lab', () => {
    const [L, a, b] = toLab(parseHex('#ff0000'))

    expect(L).toBeCloseTo(53.24, 1)
    expect(a).toBeCloseTo(80.09, 1)
    expect(b).toBeCloseTo(67.2, 1)
    expect(toLab(parseHex('#fff'))[0]).toBeCloseTo(100, 3)
  })

  it('gives WCAG contrast ratios', () => {
    expect(contrast(parseHex('#000'), parseHex('#fff'))).toBeCloseTo(21, 5)
    expect(contrast(parseHex('#777'), parseHex('#fff'))).toBeCloseTo(4.48, 2)
  })
})

describe('colour-vision simulation (Machado 2009)', () => {
  it('leaves greys grey', () => {
    for (const d of ['protanopia', 'deuteranopia', 'tritanopia'] as const) {
      expect(toHex(simulate(parseHex('#808080'), d))).toBe('#808080')
    }
  })

  it('turns pure red olive for protanopia and deuteranopia, and leaves it red for tritanopia', () => {
    const red = parseHex('#ff0000')

    expect(toHex(simulate(red, 'protanopia'))).toBe('#6d5f00')
    expect(toHex(simulate(red, 'deuteranopia'))).toBe('#a39000')
    expect(toHex(simulate(red, 'tritanopia'))).toBe('#ff000f')
  })

  it('makes amber and red hard to tell apart with deuteranopia', () => {
    const [amber, red] = [parseHex('#92400e'), parseHex('#b91c1c')]

    expect(deltaE2000(toLab(amber), toLab(red))).toBeGreaterThan(13)
    expect(deltaE2000(toLab(simulate(amber, 'deuteranopia')), toLab(simulate(red, 'deuteranopia')))).toBeLessThan(5)
  })
})

describe('tokens', () => {
  const css = `
    :root { --p-white: #fff; --p-black: #000; --p-green: #2e7d32; }
    :root:not(.dark) { --bg: var(--p-white); --fg: color-mix(in srgb, var(--p-black) 87%, transparent); --tint: color-mix(in srgb, var(--p-green) 10%, transparent) }
    .dark { --bg: var(--p-black); --fg: var(--p-white); --tint: var(--fg); }
  `
  const { light, dark } = schemeVars(css)

  it('splits light and dark and keeps shared values', () => {
    expect(light.get('--bg')).toBe('var(--p-white)')
    expect(dark.get('--bg')).toBe('var(--p-black)')
    expect(dark.get('--p-green')).toBe('#2e7d32')
    expect(light.get('--tint')).toContain('color-mix')
  })

  it('resolves var chains and color-mix with transparent', () => {
    const fg = resolveColour('--fg', light)

    expect(fg.a).toBeCloseTo(0.87, 5)
    expect(toHex(over(fg, resolveColour('--bg', light)))).toBe('#212121')
    expect(toHex(over(resolveColour('--tint', light), parseHex('#fff')))).toBe('#eaf2eb')
    expect(toHex(resolveColour('--tint', dark))).toBe('#ffffff')
  })

  it('mixes two opaque colours', () => {
    expect(toHex(mixSrgb(parseHex('#000'), parseHex('#fff'), 0.5))).toBe('#808080')
    expect(mixSrgb(parseHex('#0000'), parseHex('#0000'), 0.5).a).toBe(0)
  })

  it('rejects bad input', () => {
    expect(() => resolveColour('--missing', light)).toThrow(/Undefined/u)
    expect(() => resolveColour('--a', new Map([['--a', 'var(--a)']]))).toThrow(/Circular/u)
    expect(() => resolveColour('--a', new Map([['--a', 'hsl(0 0% 0%)']]))).toThrow(/Unsupported/u)
    expect(() => parseHex('#12')).toThrow(/Not a hex/u)
  })
})

describe('textlessBadges', () => {
  it('passes badges that say what they mean', () => {
    expect(
      textlessBadges('<span class="status-badge mvp"><span class="sr-only">Status: </span>MVP</span>'),
    ).toStrictEqual([])
    expect(textlessBadges('<span class="difficulty-badge" aria-label="Advanced"></span>')).toStrictEqual([])
  })

  it('flags colour-only badges, ignoring hidden icons', () => {
    expect(textlessBadges('<span class="difficulty-badge difficulty-badge--advanced"></span>')).toHaveLength(1)
    expect(textlessBadges('<div class="badge"><span aria-hidden="true">●</span></div><p>x</p>')).toHaveLength(1)
  })
})
