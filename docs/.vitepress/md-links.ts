// One rule for where a link opens, and one button, on every Markdown page:
//   - a link to another website opens in a new tab (VitePress does this for Markdown links; raw
//     HTML links get target="_blank" rel="noopener" here);
//   - a link to a slide deck (a static deck in public/presentations/, its PDF, or one of the two
//     workshop slide pages) opens the deck full screen in a new tab, with the external-link arrow;
//   - every other link within the site stays in the same tab;
//   - a `[text](url){.md-button}` link renders as VitePress' VPButton (`.md-button--primary` is
//     the brand button, the rest are alt), and a run of button-only paragraphs becomes one row of
//     buttons with a gap between them (`.cb-actions`).
import { existsSync } from 'node:fs'
import { join, posix, relative } from 'node:path'
import type { MarkdownRenderer } from 'vitepress'
import { PUBLIC, base, intoDocs, isDocsPage, onLinkOpen, repoLink } from './one-site.ts'

type Token = ReturnType<MarkdownRenderer['parse']>[number]

const SITE = join(import.meta.dirname, '..')
/** The two workshop decks that are pages of the site (home/workshop-*-slides/). */
const SLIDE_PAGES = /^\/workshop-(?:gwas-)?slides\/?(?:index\.html)?$/u

/** True for a URL (base-less, under /docs/ for docs files) that opens a slide deck. */
export function isDeck(url: string): boolean {
  const path = url.replace(/[?#].*$/u, '')
  if (SLIDE_PAGES.test(path)) {
    return true
  }
  const m = /^\/docs\/(presentations\/.+)$/u.exec(path)
  if (m?.[1] === undefined) {
    return false
  }
  const rel = decodeURI(m[1])
  const file = rel.endsWith('/') ? `${rel}index.html` : rel
  return /\.(?:html|pdf)$/u.test(file) && existsSync(join(PUBLIC, file))
}

const isExternal = (url: string): boolean => /^(?:[a-z]+:)?\/\//iu.test(url)

/** The page's own URL path (/docs/a/b or /a/), from its source file. */
function pageUrl(env: unknown): string {
  const { realPath, path } = env as { realPath?: string; path?: string }
  const file = relative(SITE, realPath ?? path ?? '')
  const docs = isDocsPage(env)
  const url = `/${docs ? 'docs/' : ''}${file.replace(/^home\//u, '')}`
  return url.replace(/(?:index)?\.md$/u, '')
}

/** A Markdown link's href as a base-less site URL (relative and .md links resolved). */
function siteUrl(href: string, env: unknown): string {
  if (isExternal(href) || /^(?:mailto|tel):|^#/u.test(href)) {
    return href
  }
  const [path = '', rest = ''] = href.split(/(?=[?#])/u, 2)
  let url = path
  if (!path.startsWith('/')) {
    const here = pageUrl(env)
    url = posix.normalize(posix.join(here.endsWith('/') ? here : posix.dirname(here), path))
  } else if (isDocsPage(env)) {
    url = intoDocs(path)
  }
  url = url.replace(/(?:\/index)?\.md$/u, (m) => (m.startsWith('/') ? '/' : ''))
  return url + rest
}

const escape = (s: string): string =>
  s.replaceAll('&', '&amp;').replaceAll('"', '&quot;').replaceAll('<', '&lt;').replaceAll('>', '&gt;')

/** The link_open tokens of a paragraph that holds only md-button links, else null. */
function buttonsOnly(inline: Token | undefined): Token[] | null {
  const kids = inline?.children ?? []
  const buttons: Token[] = []
  let depth = 0
  for (const k of kids) {
    if (k.type === 'link_open') {
      if (!/\bmd-button\b/u.test(String(k.attrGet('class') ?? ''))) {
        return null
      }
      depth += 1
      buttons.push(k)
    } else if (k.type === 'link_close') {
      depth -= 1
    } else if (depth === 0 && !(k.type === 'softbreak' || (k.type === 'text' && k.content.trim() === ''))) {
      return null
    }
  }
  return buttons.length > 0 ? buttons : null
}

/** The text of a link: its tokens up to link_close. */
function linkText(kids: Token[], open: Token): string {
  const at = kids.indexOf(open)
  let text = ''
  for (const k of kids.slice(at + 1)) {
    if (k.type === 'link_close') {
      break
    }
    text += k.content
  }
  return text.trim()
}

/** A VPButton for a md-button link. */
function button(open: Token, text: string, env: unknown): string {
  const raw = String(open.attrGet('href') ?? '')
  const url = siteUrl(repoLink(raw), env)
  // VPButton adds the site's base to pages, not to files such as a deck's PDF.
  const href = !isExternal(url) && /\.pdf(?:[?#]|$)/u.test(url) ? base + url.slice(1) : url
  const theme = /\bmd-button--primary\b/u.test(String(open.attrGet('class') ?? '')) ? 'brand' : 'alt'
  const newTab = isExternal(url) || isDeck(url)
  const tab = newTab ? ' target="_blank" rel="noopener"' : ''
  return `<VPButton tag="a" size="medium" theme="${theme}" href="${escape(href)}"${tab} text="${escape(text)}" />`
}

/** target="_blank" rel="noopener" on raw HTML links to other websites and to decks. */
const newTabLinks = (html: string, env: unknown): string =>
  html.replaceAll(/<a\b([^>]*?)\bhref="([^"]*)"([^>]*)>/gu, (tag, pre: string, href: string, post: string) => {
    const attrs = pre + post
    if (/\starget=/u.test(attrs) || /^(?:mailto|tel):|^#/u.test(href)) {
      return tag
    }
    const url = siteUrl(href, env)
    if (!isExternal(url) && !isDeck(url)) {
      return tag
    }
    return `<a${pre}href="${href}"${post} target="_blank" rel="noopener">`
  })

/** The run of button-only paragraphs that starts at token `from`: its buttons, and the token after it. */
function buttonRun(tokens: readonly Token[], from: number, env: unknown): { buttons: string[]; end: number } {
  const buttons: string[] = []
  let end = from
  while (tokens[end]?.type === 'paragraph_open' && tokens[end + 2]?.type === 'paragraph_close') {
    const inline = tokens[end + 1]
    const opens = buttonsOnly(inline)
    if (opens === null) {
      break
    }
    buttons.push(...opens.map((o) => button(o, linkText(inline?.children ?? [], o), env)))
    end += 3
  }
  return { buttons, end }
}

export function linkRules(md: MarkdownRenderer): void {
  // Markdown links to decks open in a new tab. A renderer rule, so it sees the final href: after
  // the repository-link rewrite (an old absolute deck address becomes the deck) and after
  // config.ts' rule, which gives links into public/ target="_self" and wraps this one.
  onLinkOpen(md, (link, href, env) => {
    if (!isExternal(href) && isDeck(siteUrl(href, env))) {
      link.attrSet('target', '_blank')
      link.attrSet('rel', 'noopener')
    }
  })
  md.core.ruler.push('clawbio_links', (state) => {
    const { tokens, env } = state
    // Buttons: runs of button-only paragraphs become one row of VPButtons.
    for (let i = 0; i < tokens.length; i += 1) {
      const { buttons, end } = buttonRun(tokens, i, env)
      if (buttons.length > 0) {
        const html = new state.Token('html_block', '', 0)
        html.content = `<div class="cb-actions">\n${buttons.join('\n')}\n</div>\n`
        tokens.splice(i, end - i, html)
      }
    }
    // Raw HTML links to other websites and to decks open in a new tab.
    for (const token of [...tokens, ...tokens.flatMap((t) => t.children ?? [])]) {
      if (token.type === 'html_block' || token.type === 'html_inline') {
        token.content = newTabLinks(token.content, env)
      }
    }
  })
}
