// Pages with `sections: true` in their front matter (the landing page) are laid out in full-width
// bands: everything from one `##` heading to the next goes in a <section class="cb-section">. A
// heading's own classes (`## Title {.cb-lead}`) move to its section, so the Markdown says how a
// band is laid out and the theme's styles.css has the layouts.
import type { MarkdownRenderer } from 'vitepress'

type Token = ReturnType<MarkdownRenderer['parse']>[number]

interface Env {
  readonly frontmatter?: Readonly<Record<string, unknown>>
}

export function sections(md: MarkdownRenderer): void {
  md.core.ruler.push('clawbio_sections', (state) => {
    if ((state.env as Env).frontmatter?.['sections'] !== true) {
      return
    }
    const band = (nesting: 1 | -1): Token => {
      const token = new state.Token(nesting === 1 ? 'section_open' : 'section_close', 'section', nesting)
      token.block = true
      return token
    }
    const out: Token[] = []
    let open = false
    for (const token of state.tokens) {
      if (token.type === 'heading_open' && token.tag === 'h2') {
        if (open) {
          out.push(band(-1))
        }
        const start = band(1)
        const own = token.attrGet('class')?.toString() ?? ''
        start.attrSet('class', `cb-section ${own}`.trim())
        token.attrs = token.attrs?.filter(([name]) => name !== 'class') ?? null
        out.push(start)
        open = true
      }
      out.push(token)
    }
    if (open) {
      out.push(band(-1))
    }
    state.tokens = out
  })
}
