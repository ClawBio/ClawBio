// Leaves the default theme's sponsor and team components, and their stylesheets, out of the docs.
// The theme's entry imports every component it exports, so their CSS would reach every page's
// stylesheet even though no page uses them. Marking these modules side-effect free lets the
// bundler drop them (and the CSS they import) when nothing refers to them; vp-sponsor.css is
// imported by the entry itself and is emptied. Should a page start using one of the components,
// the bundler keeps that component and its own CSS as usual.
import path from 'node:path'
import type { Plugin } from 'vite'

const THEME = `${path.sep}vitepress${path.sep}dist${path.sep}client${path.sep}theme-default${path.sep}`

/** Default-theme components no docs page uses. */
export const UNUSED = [
  'VPDocAsideSponsors',
  'VPHomeSponsors',
  'VPSponsors',
  'VPTeamMembers',
  'VPTeamPage',
  'VPTeamPageSection',
  'VPTeamPageTitle',
]

/** The Vite plugin. */
export function trimTheme(): Plugin {
  const unused = new Set(UNUSED.map((name) => `${THEME}components${path.sep}${name}.vue`))
  const sponsorCss = `${THEME}styles${path.sep}components${path.sep}vp-sponsor.css`
  return {
    name: 'clawbio:trim-theme',
    enforce: 'pre',
    load(id) {
      return id.endsWith(sponsorCss) ? '' : null
    },
    transform(code, id) {
      return [...unused].some((file) => id.endsWith(file)) ? { code, moduleSideEffects: false } : null
    },
  }
}
