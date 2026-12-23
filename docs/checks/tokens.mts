// Design-token structure check (`npm run check:tokens`, part of `npm run verify`).
// Stylelint keeps raw values out of every stylesheet but tokens.css; this checks tokens.css
// itself and how the theme uses it. It fails when:
//   - two palette colours have the same value, or a palette entry is not a raw colour;
//   - a role holds a raw colour, or reads anything but the palette and other roles;
//   - two roles of one scheme resolve to the same value without one being an alias
//     (`--cb-a: var(--cb-b)`) of the other, or a role is missing from one scheme;
//   - a token is never read, or a var(--cb-*) anywhere in the theme is never defined;
//   - the palette is read outside tokens.css;
//   - an @media width is not one of the breakpoints listed in tokens.css (`@breakpoints`).
import { readFileSync, readdirSync } from 'node:fs'
import path from 'node:path'
import process from 'node:process'

const root = path.join(import.meta.dirname, '..')
const themeDir = path.join(root, '.vitepress', 'theme')
const LIGHT = ':root:not(.dark)'
const DARK = '.dark'
const PALETTE_PREFIX = '--cb-palette-'
const RAW_HEX = /^#(?:[\da-f]{3}|[\da-f]{6})$/iu
const RAW_COLOUR = /#[\da-f]{3,8}\b|\b(?:rgba?|hsla?|hwb|lab|lch|oklab|oklch)\(|\b(?:white|black|red|green|blue)\b/iu
const VAR_REF = /var\(\s*(--cb-[\w-]+)/gu
const ALIAS = /^var\(\s*(--cb-[\w-]+)\s*\)$/u

export interface Declaration {
  readonly selector: string
  readonly name: string
  readonly value: string
}

export interface Source {
  readonly file: string
  readonly text: string
}

function stripComments(css: string): string {
  return css.replaceAll(/\/\*[\s\S]*?\*\//gu, '')
}

/** Every custom-property declaration of a flat stylesheet (no nesting), comments removed. */
export function parseDeclarations(css: string): Declaration[] {
  const out: Declaration[] = []
  for (const block of stripComments(css).matchAll(/(?<selector>[^{}]+)\{(?<body>[^{}]*)\}/gu)) {
    const selector = (block.groups?.['selector'] ?? '').trim()
    const body = block.groups?.['body'] ?? ''
    for (const decl of body.matchAll(/(?<name>--[\w-]+)\s*:\s*(?<value>[^;]+);/gu)) {
      out.push({ selector, name: decl.groups?.['name'] ?? '', value: (decl.groups?.['value'] ?? '').trim() })
    }
  }
  return out
}

/** The widths listed after `@breakpoints` in a comment. */
export function parseBreakpoints(css: string): string[] {
  const line = /@breakpoints(?<list>[^\n]*)/u.exec(css)?.groups?.['list'] ?? ''
  return line.split(/\s+/u).filter((w) => w.endsWith('px'))
}

/** Lower-case six-digit form of a hex colour, so #fff and #ffffff compare equal. */
export function normaliseHex(hex: string): string {
  const digits = hex.slice(1).toLowerCase()
  return digits.length === 3 ? `#${digits.replaceAll(/(?<d>[\da-f])/gu, '$<d>$<d>')}` : `#${digits}`
}

function checkPalette(palette: readonly Declaration[], errors: string[]): void {
  const seen = new Map<string, string>()
  for (const { name, value } of palette) {
    if (!RAW_HEX.test(value)) {
      errors.push(`${name}: palette entries are raw hex colours, got "${value}"`)
      continue
    }
    const key = normaliseHex(value)
    const twin = seen.get(key)
    if (twin === undefined) {
      seen.set(key, name)
    } else {
      errors.push(`${name} and ${twin} are both ${key}: merge them`)
    }
  }
}

/** A role's own errors: a raw colour, or a var() that names neither a palette entry nor a role. */
function valueErrors(label: string, value: string, names: ReadonlySet<string>): string[] {
  const raw = RAW_COLOUR.test(value.replaceAll(VAR_REF, 'var('))
  return [
    ...(raw ? [`${label}: raw colour "${value}"; read a --cb-palette-* entry`] : []),
    ...[...value.matchAll(VAR_REF)]
      .map(([, target = '']) => target)
      .filter((target) => !target.startsWith(PALETTE_PREFIX) && !names.has(target))
      .map((target) => `${label}: reads ${target}, which is neither a palette entry nor a role`),
  ]
}

/** True for a role that is another role's alias (var(--cb-text)), not a palette entry's. */
function isAlias(value: string): boolean {
  const alias = ALIAS.exec(value)?.[1]
  return alias !== undefined && !alias.startsWith(PALETTE_PREFIX)
}

function checkScheme(
  scheme: string,
  roles: readonly Declaration[],
  names: ReadonlySet<string>,
  errors: string[],
): void {
  const byValue = new Map<string, string>()
  for (const { name, value } of roles) {
    errors.push(...valueErrors(`${scheme} ${name}`, value, names))
    if (isAlias(value)) {
      continue
    }
    const key = value.replaceAll(/\s+/gu, ' ')
    const twin = byValue.get(key)
    if (twin === undefined) {
      byValue.set(key, name)
    } else {
      errors.push(`${scheme} ${name} and ${twin} are both "${key}": make one an alias (var(${twin}))`)
    }
  }
}

function checkRoles(declarations: readonly Declaration[], errors: string[]): void {
  const light = declarations.filter((d) => d.selector === LIGHT)
  const dark = declarations.filter((d) => d.selector === DARK)
  const lightNames = new Set(light.map((d) => d.name))
  const darkNames = new Set(dark.map((d) => d.name))
  for (const name of lightNames) {
    if (!darkNames.has(name)) {
      errors.push(`${name} has no dark value`)
    }
  }
  for (const name of darkNames) {
    if (!lightNames.has(name)) {
      errors.push(`${name} has no light value`)
    }
  }
  checkScheme('light', light, lightNames, errors)
  checkScheme('dark', dark, darkNames, errors)
}

function checkUsage(
  declarations: readonly Declaration[],
  tokensFile: string,
  sources: readonly Source[],
  errors: string[],
): void {
  const defined = new Set(declarations.filter((d) => d.name.startsWith('--cb-')).map((d) => d.name))
  const used = new Set<string>()
  for (const { file, text } of sources) {
    for (const ref of stripComments(text).matchAll(VAR_REF)) {
      const name = ref[1] ?? ''
      used.add(name)
      if (!defined.has(name)) {
        errors.push(`${file}: var(${name}) is not defined in tokens.css`)
      }
      if (name.startsWith(PALETTE_PREFIX) && file !== tokensFile) {
        errors.push(`${file}: reads ${name}; outside tokens.css read a role instead`)
      }
    }
  }
  for (const name of defined) {
    if (!used.has(name)) {
      errors.push(`${name} is never used`)
    }
  }
}

function checkBreakpoints(breakpoints: readonly string[], sources: readonly Source[], errors: string[]): void {
  const allowed = new Set(breakpoints)
  const used = new Set<string>()
  for (const { file, text } of sources) {
    for (const media of stripComments(text).matchAll(/@media[^{]*?width\s*[<>]=?\s*(?<width>\d+px)/gu)) {
      const width = media.groups?.['width'] ?? ''
      used.add(width)
      if (!allowed.has(width)) {
        errors.push(`${file}: @media width ${width} is not a breakpoint (${breakpoints.join(', ')})`)
      }
    }
  }
  for (const width of allowed) {
    if (!used.has(width)) {
      errors.push(`breakpoint ${width} is never used`)
    }
  }
}

/** All problems with the tokens file and the theme sources that read it. */
export function checkTokens(tokensFile: string, tokensCss: string, sources: readonly Source[]): string[] {
  const errors: string[] = []
  const declarations = parseDeclarations(tokensCss)
  checkPalette(
    declarations.filter((d) => d.name.startsWith(PALETTE_PREFIX)),
    errors,
  )
  for (const d of declarations) {
    if (d.name.startsWith(PALETTE_PREFIX) && d.selector !== ':root') {
      errors.push(`${d.name}: palette entries belong in :root`)
    }
  }
  checkRoles(declarations, errors)
  const all = [{ file: tokensFile, text: tokensCss }, ...sources]
  checkUsage(declarations, tokensFile, all, errors)
  checkBreakpoints(parseBreakpoints(tokensCss), all, errors)
  return errors
}

export function themeSources(dir: string): Source[] {
  return readdirSync(dir, { recursive: true, encoding: 'utf8' })
    .filter((f) => /\.(?:css|vue|ts)$/u.test(f) && !f.endsWith('tokens.css'))
    .map((f) => ({ file: path.join('.vitepress/theme', f), text: readFileSync(path.join(dir, f), 'utf8') }))
}

if (process.argv[1] === import.meta.filename) {
  const tokensFile = '.vitepress/theme/tokens.css'
  const errors = checkTokens(tokensFile, readFileSync(path.join(root, tokensFile), 'utf8'), themeSources(themeDir))
  for (const e of errors) {
    process.stderr.write(`tokens: ${e}\n`)
  }
  if (errors.length > 0) {
    process.exit(1)
  }
  process.stdout.write('tokens: palette, roles, usage and breakpoints OK\n')
}
