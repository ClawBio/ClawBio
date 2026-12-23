// The build plugins behind the performance work: lazily hydrated default-theme parts
// (.vitepress/lazy-theme.ts).
import path from 'node:path'
import { describe, expect, it } from 'vitest'
import { lazyTheme, wrapperSource } from '../../.vitepress/lazy-theme.ts'
import { UNUSED, trimTheme } from '../../.vitepress/theme-trim.ts'

const THEME = path.join('/x', 'node_modules', 'vitepress', 'dist', 'client', 'theme-default')

type Resolve = (source: string, importer?: string) => string | null
type Load = (id: string) => string | null

describe('lazyTheme', () => {
  const plugin = lazyTheme(['VPNav', 'VPDocAside'])
  const resolveId = plugin.resolveId as unknown as Resolve
  const load = plugin.load as unknown as Load

  it('redirects the theme’s own imports of the named components', () => {
    expect(resolveId('./components/VPNav.vue', path.join(THEME, 'Layout.vue'))).toBe(
      `\0clawbio-lazy:VPNav|${path.join(THEME, 'components', 'VPNav.vue')}`,
    )
    expect(resolveId('./VPDocAside.vue', path.join(THEME, 'components', 'VPDoc.vue'))).toBe(
      `\0clawbio-lazy:VPDocAside|${path.join(THEME, 'components', 'VPDocAside.vue')}`,
    )
  })

  it('leaves other components, other importers and the wrapper’s own import alone', () => {
    expect(resolveId('./components/VPFooter.vue', path.join(THEME, 'Layout.vue'))).toBeNull()
    expect(resolveId('./VPNav.vue', '/x/docs/.vitepress/theme/index.ts')).toBeNull()
    expect(resolveId(path.join(THEME, 'components', 'VPNav.vue'), '\0clawbio-lazy:VPNav')).toBeNull()
    expect(resolveId('./VPNav.vue')).toBeNull()
  })

  it('loads the stand-in module for a redirected id only', () => {
    const original = path.join(THEME, 'components', 'VPNav.vue')

    expect(load(`\0clawbio-lazy:VPNav|${original}`)).toBe(wrapperSource('VPNav', original))
    expect(load(original)).toBeNull()
  })

  it('writes a module that wraps the original, imported where the theme imported it', () => {
    const source = wrapperSource('VPNav', '/t/VPNav.vue')

    expect(source).toContain('lazy-hydration.ts')
    expect(source).toContain('import Original from "/t/VPNav.vue"')
    expect(source).toContain('export default lazyComponent("VPNav", () => Promise.resolve(Original))')
  })
})

describe('trimTheme', () => {
  const plugin = trimTheme()
  const load = plugin.load as unknown as Load
  const transform = plugin.transform as unknown as (code: string, id: string) => unknown

  it('marks the unused sponsor and team components side-effect free', () => {
    expect(UNUSED).toContain('VPSponsors')
    expect(transform('code', path.join(THEME, 'components', 'VPTeamPage.vue'))).toStrictEqual({
      code: 'code',
      moduleSideEffects: false,
    })
    expect(transform('code', path.join(THEME, 'components', 'VPNav.vue'))).toBeNull()
  })

  it('empties the sponsor stylesheet only', () => {
    expect(load(path.join(THEME, 'styles', 'components', 'vp-sponsor.css'))).toBe('')
    expect(load(path.join(THEME, 'styles', 'components', 'vp-doc.css'))).toBeNull()
  })
})
