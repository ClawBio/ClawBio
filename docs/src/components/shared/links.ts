export const withBase = (url: string): string =>
  url.startsWith('/') && !url.startsWith('//') ? import.meta.env.BASE_URL.replace(/\/$/u, '') + url : url

export const NEW_TAB = ' (opens in a new tab)'

export const isNewTab = (href: string): boolean => /^https?:|^\/workshop-(?:gwas-)?slides\//u.test(href)

export interface Link {
  readonly text: string
  readonly href: string
  readonly main?: boolean
}

export interface LinkAttributes {
  href: string
  target?: string
  rel?: string
}

export const linkTo = (href: string): LinkAttributes => ({
  href: withBase(href),
  ...(isNewTab(href) ? { target: '_blank', rel: 'noopener' } : {}),
})

export const newTab = (href: string): string => (isNewTab(href) ? NEW_TAB : '')
