// A link in a component opens where the same link in Markdown would (.vitepress/md-links.ts):
// another website and a slide deck in a new tab, a page of the site in the same one.
import { withBase } from 'vitepress'

export interface Link {
  readonly text: string
  /** A full address, or a site path without the base (/docs/...). */
  readonly href: string
  /** Set apart from the card's other links. */
  readonly main?: boolean
}

export function linkTo(href: string): { href: string; target?: string; rel?: string } {
  const external = /^https?:/u.test(href)
  const url = external || href.startsWith('#') ? href : withBase(href)
  return external || /^\/docs\/presentations\/.+\.(?:html|pdf)$/u.test(href)
    ? { href: url, target: '_blank', rel: 'noopener' }
    : { href: url }
}
