// Unit tests for checks/tokens.mts: the real tokens.css passes, and each rule catches a
// minimal broken example.
import { readFileSync } from 'node:fs'
import { describe, expect, it } from 'vitest'
import { checkTokens, normaliseHex, parseBreakpoints, parseDeclarations, themeSources } from '../../checks/tokens.mts'

const FILE = 'tokens.css'

/** A valid tokens file plus a stylesheet that reads every token, with `extra` appended. */
function check(tokens: string, uses = 'a { color: var(--cb-a); background: var(--cb-b); }'): string[] {
  return checkTokens(FILE, tokens, [{ file: 'styles.css', text: uses }])
}

const palette = ':root { --cb-palette-x: #111; --cb-palette-y: #222; }'
const roles = (light: string, dark: string): string => `${palette} :root:not(.dark) { ${light} } .dark { ${dark} }`
const valid = roles(
  '--cb-a: var(--cb-palette-x); --cb-b: var(--cb-palette-y);',
  '--cb-a: var(--cb-palette-y); --cb-b: var(--cb-a);',
)

describe('checkTokens', () => {
  it('accepts the theme tokens', () => {
    const sources = themeSources('.vitepress/theme')

    expect(sources.map((x) => x.file)).toContain('.vitepress/theme/styles.css')
    expect(checkTokens(FILE, readFileSync('.vitepress/theme/tokens.css', 'utf8'), sources)).toStrictEqual([])
  })

  it('accepts a minimal valid file', () => {
    expect(check(valid)).toStrictEqual([])
  })

  it('rejects duplicate and non-hex palette entries', () => {
    const css = valid.replace('#222', '#111111').replace(':root {', ':root { --cb-palette-z: red;')

    expect(check(css)).toStrictEqual([
      '--cb-palette-z: palette entries are raw hex colours, got "red"',
      '--cb-palette-y and --cb-palette-x are both #111111: merge them',
      '--cb-palette-z is never used',
    ])
  })

  it('rejects palette entries outside :root', () => {
    expect(check(`${valid} .x { --cb-palette-w: #333; }`)).toContain('--cb-palette-w: palette entries belong in :root')
  })

  it('rejects raw colours and unknown references in roles', () => {
    const css = roles(
      '--cb-a: #fff; --cb-b: var(--cb-zz);',
      '--cb-a: var(--cb-palette-y); --cb-b: var(--cb-palette-x);',
    )

    expect(check(css)).toStrictEqual(
      expect.arrayContaining([
        'light --cb-a: raw colour "#fff"; read a --cb-palette-* entry',
        'light --cb-b: reads --cb-zz, which is neither a palette entry nor a role',
        'tokens.css: var(--cb-zz) is not defined in tokens.css',
      ]),
    )
  })

  it('rejects two roles with one value unless one is an alias', () => {
    const css = roles(
      '--cb-a: var(--cb-palette-x); --cb-b: var(--cb-palette-x);',
      '--cb-a: var(--cb-palette-y); --cb-b: var(--cb-a);',
    )

    expect(check(css)).toStrictEqual([
      'light --cb-b and --cb-a are both "var(--cb-palette-x)": make one an alias (var(--cb-a))',
    ])
  })

  it('rejects a role missing from one scheme', () => {
    const css = roles('--cb-a: var(--cb-palette-x); --cb-b: var(--cb-palette-y);', '--cb-a: var(--cb-palette-y);')

    expect(check(css)).toStrictEqual(['--cb-b has no dark value'])

    const css2 = roles('--cb-a: var(--cb-palette-x);', '--cb-a: var(--cb-palette-y); --cb-b: var(--cb-a);')

    expect(check(css2)).toStrictEqual(['--cb-b has no light value'])
  })

  it('rejects unused tokens, undefined references and palette reads outside tokens.css', () => {
    expect(check(valid, 'a { color: var(--cb-a); fill: var(--cb-palette-x); stroke: var(--cb-nope); }')).toStrictEqual([
      'styles.css: reads --cb-palette-x; outside tokens.css read a role instead',
      'styles.css: var(--cb-nope) is not defined in tokens.css',
      '--cb-b is never used',
    ])
  })

  it('allows only the listed breakpoints, and each must be used', () => {
    const css = `/* @breakpoints 640px 720px */ ${valid}`
    const uses =
      'a { color: var(--cb-a); background: var(--cb-b); } @media (width <= 641px) { a { color: var(--cb-a); } }'

    expect(check(css, uses)).toStrictEqual([
      'styles.css: @media width 641px is not a breakpoint (640px, 720px)',
      'breakpoint 640px is never used',
      'breakpoint 720px is never used',
    ])
  })
})

describe('helpers', () => {
  it('parses declarations without comments', () => {
    expect(parseDeclarations('/* --cb-x: 1; */ :root { --cb-y: 2px; }')).toStrictEqual([
      { selector: ':root', name: '--cb-y', value: '2px' },
    ])
  })

  it('reads breakpoints and normalises hex', () => {
    expect(parseBreakpoints('/* @breakpoints 1px 2px */')).toStrictEqual(['1px', '2px'])
    expect(parseBreakpoints('')).toStrictEqual([])
    expect(normaliseHex('#ABC')).toBe('#aabbcc')
    expect(normaliseHex('#A0B1C2')).toBe('#a0b1c2')
  })
})
