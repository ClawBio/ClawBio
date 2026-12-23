// Build step for both sites (docs and root pages): tokens.css defines every design token of
// clawbio.ai, but each site reads only part of them. After bundling, this drops each --cb-*
// declaration that no stylesheet or script of the site reads, directly or through another
// token, so a site ships only its own tokens. Computed styles are unchanged: an unread custom
// property has no effect.
import type { Plugin } from 'vite'

/** A --cb-* declaration in a stylesheet (minified or not): name, value and its semicolon. */
const DECLARATION = /(?<=^|[{;\s])(?<name>--cb-[\w-]+)\s*:(?<value>[^;{}]*);?/gu
const NAME = /--cb-[\w-]+/gu

/** The --cb-* names that `text` mentions outside its own declarations' names. */
function mentions(text: string): Set<string> {
  const values = text.replaceAll(DECLARATION, (_m, _name: string, value: string) => `${value};`)
  return new Set(values.match(NAME))
}

/** Drops the unread --cb-* declarations of `stylesheets`, given every script of the site; again
 * until nothing changes, since dropping a token can leave the tokens it read unread. */
export function prune(stylesheets: readonly string[], scripts: readonly string[]): string[] {
  const read = new Set<string>()
  for (const text of [...stylesheets, ...scripts]) {
    for (const name of mentions(text)) {
      read.add(name)
    }
  }
  const next = stylesheets.map((css) =>
    css.replaceAll(DECLARATION, (whole, name: string) => (read.has(name) ? whole : '')),
  )
  return next.every((css, i) => css === stylesheets[i]) ? next : prune(next, scripts)
}

export function pruneTokens(): Plugin {
  return {
    name: 'clawbio:prune-tokens',
    apply: 'build',
    enforce: 'post',
    generateBundle(_options, bundle) {
      const files = Object.values(bundle)
      const css = files.filter((f) => f.type === 'asset' && f.fileName.endsWith('.css'))
      const scripts = files.map((f) => (f.type === 'chunk' ? f.code : '')).filter(Boolean)
      const pruned = prune(
        css.map((f) => (f.type === 'asset' ? String(f.source) : '')),
        scripts,
      )
      for (const [i, f] of css.entries()) {
        if (f.type === 'asset') {
          f.source = pruned[i] ?? f.source
        }
      }
    },
  }
}
