// One source of Vue components (site rule 5): VitePress' default theme, plus one shared folder.
//   - the only .vue files in the site are the theme's Layout (.vitepress/theme/Layout.vue) and the
//     shared components (.vitepress/theme/components/, with one grouping folder: deck/ for the two
//     workshop slide decks); no page components, no per-page component folders;
//   - every file is PascalCase.vue;
//   - every shared component is registered in theme/index.ts or imported by a Markdown page, and has
//     a component test in tests/components/ (the deck's parts are tested together in Decks.test.ts);
//   - no per-page stylesheets: the theme's CSS is styles.css, tokens.css and the shared components'
//     own (theme/components/), and none of it sets a font or a colour except through a design token
//     (tokens.css defines them).
import { readFileSync, readdirSync } from 'node:fs'
import { basename, join, relative } from 'node:path'
import { describe, expect, it } from 'vitest'

const SKIP = /(^|\/)(node_modules|dist|cache|\.output|test-results|redirects-dist)(\/|$)/u

function walk(dir: string): string[] {
  return readdirSync(dir, { withFileTypes: true }).flatMap((e) => {
    const p = join(dir, e.name)
    if (SKIP.test(p)) {
      return []
    }
    return e.isDirectory() ? walk(p) : [p]
  })
}

const files = walk('.')
const vueFiles = files.filter((f) => f.endsWith('.vue')).map((f) => relative('.', f))
const shared = vueFiles.filter((f) => f.startsWith('.vitepress/theme/components/'))
const markdown = files
  .filter((f) => f.endsWith('.md'))
  .map((f) => readFileSync(f, 'utf8'))
  .join('\n')
const themeIndex = readFileSync('.vitepress/theme/index.ts', 'utf8')
const themeSources = files
  .filter((f) => f.startsWith('.vitepress/theme/') && /\.(vue|ts)$/u.test(f))
  .map((f) => readFileSync(f, 'utf8'))
  .join('\n')
const tested = new Set(readdirSync('tests/components').map((f) => f.replace(/\.test\.ts$/u, '')))

/** Shared components that no theme file or Markdown page imports or registers. */
const unusedShared = shared.filter((f) => {
  const name = basename(f)
  return !themeIndex.includes(`/${name}`) && !markdown.includes(`/${name}'`) && !themeSources.includes(`/${name}'`)
})
/** Shared components (the deck's parts, tested together, aside) with no test. */
const untestedShared = shared
  .filter((f) => !f.includes('/deck/'))
  .map((f) => basename(f, '.vue'))
  .filter((n) => !tested.has(n))

const css = files.filter((f) => f.startsWith('.vitepress/theme/') && f.endsWith('.css')).map((f) => relative('.', f))
/** Every stylesheet of the theme with its text; a component's <style> blocks count as its stylesheet. */
const sheets = [
  ...css.map((f) => [f, readFileSync(f, 'utf8')] as const),
  ...vueFiles.map(
    (f) =>
      [
        f,
        [...readFileSync(f, 'utf8').matchAll(/<style[^>]*>([\s\S]*?)<\/style>/gu)].map((m) => m[1] ?? '').join('\n'),
      ] as const,
  ),
].filter(([f]) => !f.endsWith('/tokens.css'))
const LITERAL_COLOUR = /#[\da-f]{3,8}\b|\b(?:rgba?|hsla?|oklch|lab|lch|hwb)\(/iu
const COLOUR_PROP =
  /^\s*(?:color|background(?:-color)?|border(?:-[a-z]+)*-color|border|outline(?:-color)?|fill|stroke|box-shadow|text-decoration-color|caret-color|accent-color)\s*:/u

/** Declarations that set a font family or a colour without a token, as "file: declaration". */
function rawValues(): string[] {
  return sheets.flatMap(([f, text]) =>
    text
      .split(/[;{}]/u)
      .filter((d) => {
        const decl = d.trim()
        if (/^font-family\s*:/u.test(decl)) {
          return !/^font-family\s*:\s*(?:var\(--|inherit|unset|initial|revert)/u.test(decl)
        }
        return COLOUR_PROP.test(decl) && LITERAL_COLOUR.test(decl)
      })
      .map((d) => `${f}: ${d.trim()}`),
  )
}

describe('one source of Vue components', () => {
  it('has no per-page stylesheet', () => {
    const allowed = /^\.vitepress\/theme\/(styles\.css|tokens\.css|components\/.+\.css)$/u

    expect(css.filter((f) => !allowed.test(f))).toStrictEqual([])
  })

  it('sets fonts and colours only through design tokens', () => {
    expect(rawValues()).toStrictEqual([])
  })

  it('has no .vue file outside the theme Layout and theme/components', () => {
    const allowed = /^\.vitepress\/theme\/(Layout\.vue|components\/(deck\/)?[^/]+\.vue)$/u

    expect(vueFiles.filter((f) => !allowed.test(f))).toStrictEqual([])
  })

  it('names every component file in PascalCase', () => {
    expect(vueFiles.filter((f) => !/^[A-Z][A-Za-z0-9]*\.vue$/u.test(basename(f)))).toStrictEqual([])
  })

  it('uses every shared component from the theme or a Markdown page', () => {
    expect(unusedShared).toStrictEqual([])
  })

  it('has a component test for every shared component', () => {
    expect(untestedShared).toStrictEqual([])
    expect(tested.has('Decks')).toBe(true)
  })
})
