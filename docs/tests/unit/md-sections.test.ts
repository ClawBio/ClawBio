// The landing page's bands (.vitepress/md-sections.ts).
import { createMarkdownRenderer } from 'vitepress'
import { describe, expect, it } from 'vitest'
import { sections } from '../../.vitepress/md-sections.ts'

const md = await createMarkdownRenderer(import.meta.dirname)
md.use(sections)
const render = (source: string, on: boolean): string => md.render(source, { frontmatter: { sections: on } })
const SOURCE = '# Title\n\n## One {.cb-lead}\n\nText\n\n## Two\n\nMore'

describe('sections', () => {
  it('wraps each second-level heading and what follows it in a band', () => {
    const html = render(SOURCE, true)

    expect(html.match(/<section class="[^"]*"/gu)).toStrictEqual([
      '<section class="cb-section cb-lead"',
      '<section class="cb-section"',
    ])
    expect(html.match(/<\/section>/gu)).toHaveLength(2)
    expect(html).not.toMatch(/<h2[^>]*cb-lead/u)
  })

  it('leaves other pages, and a page without such headings, alone', () => {
    expect(render(SOURCE, false)).not.toContain('<section')
    expect(render('# Title', true)).not.toContain('<section')
  })
})
