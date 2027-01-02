export interface Heading {
  readonly level: number
  readonly link: string
  readonly title: string
}

export interface OutlineItem {
  readonly title: string
  readonly link: string
  readonly children: OutlineItem[]
}

const ATTRIBUTES = `(?:"[^"]*"|[^">])*`
const HEADING = new RegExp(`<h([1-3])\\b(${ATTRIBUTES})>([\\s\\S]*?)</h\\1>`, 'gu')
const BADGE = new RegExp(`<span class="cb-badge[^"]*"${ATTRIBUTES}>[^<]*</span>`, 'gu')
const PERMALINK = new RegExp(`\\s*<a\\b${ATTRIBUTES} class="header-anchor"${ATTRIBUTES}>[\\s\\S]*?</a>`, 'gu')
const TAG = new RegExp(`</?[a-z]${ATTRIBUTES}>`, 'giu')
const CHARACTERS: Readonly<Record<string, string>> = {
  '&lt;': '<',
  '&gt;': '>',
  '&quot;': '"',
  '&#39;': "'",
  '&amp;': '&',
}

const plainText = (html: string): string =>
  html
    .replaceAll(BADGE, '')
    .replaceAll(PERMALINK, '')
    .replaceAll(TAG, '')
    .replaceAll(/&(?:lt|gt|quot|#39|amp);/gu, (name) => CHARACTERS[name] ?? name)
    .trim()

export const headingsIn = (page: string): Heading[] =>
  [...page.matchAll(HEADING)].map(([, level, attributes = '', html = '']) => ({
    level: Number(level),
    link: `#${/\bid="([^"]+)"/u.exec(attributes)?.[1] ?? ''}`,
    title: plainText(html),
  }))

export function outlineOf(headings: readonly Heading[]): OutlineItem[] {
  const outline: OutlineItem[] = []
  for (const { level, title, link } of headings) {
    const isListed = level > 1 && link !== '#'
    if (isListed) {
      const parent = level === 3 ? outline.at(-1)?.children : undefined
      ;(parent ?? outline).push({ title, link, children: [] })
    }
  }
  return outline
}
