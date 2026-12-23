// Swaps a few of the default theme's components for lazily hydrated versions of themselves
// (theme/lazy-hydration.ts). Only the theme's own relative imports are redirected; the wrapper
// imports the original by its full path, which this plugin leaves alone.
import path from 'node:path'
import type { Plugin } from 'vite'

const THEME = `${path.sep}vitepress${path.sep}dist${path.sep}client${path.sep}theme-default${path.sep}`
const PREFIX = '\0clawbio-lazy:'
const RUNTIME = path.join(import.meta.dirname, 'theme', 'lazy-hydration.ts')

/** The module that stands in for one default-theme component. The component is imported
 * statically, as the theme imports it, so its code and CSS keep their place in the bundle (the
 * site's overrides in theme/styles.css come after the theme's rules); only its hydration waits. */
export function wrapperSource(name: string, original: string): string {
  return [
    `import { lazyComponent } from ${JSON.stringify(RUNTIME)}`,
    `import Original from ${JSON.stringify(original)}`,
    `export default lazyComponent(${JSON.stringify(name)}, () => Promise.resolve(Original))`,
  ].join('\n')
}

/** The Vite plugin; `names` are default-theme component names (VPDocAside, ...). */
export function lazyTheme(names: readonly string[]): Plugin {
  const wanted = new Set(names)
  return {
    name: 'clawbio:lazy-theme',
    enforce: 'pre',
    resolveId(source, importer) {
      const name = /^\.\/(?:components\/)?(?<name>VP\w+)\.vue$/u.exec(source)?.groups?.['name']
      if (name === undefined || !wanted.has(name) || importer?.includes(THEME) !== true) {
        return null
      }
      return `${PREFIX}${name}|${path.join(path.dirname(importer), source)}`
    },
    load(id) {
      if (!id.startsWith(PREFIX)) {
        return null
      }
      const [name = '', original = ''] = id.slice(PREFIX.length).split('|')
      return wrapperSource(name, original)
    },
  }
}
