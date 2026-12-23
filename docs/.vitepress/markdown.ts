// The site's own markdown-it plugins, in the order the config applies them.
import { join } from 'node:path'
import type { MarkdownRenderer } from 'vitepress'
import { imageSizes } from './md-images.ts'
import { linkRules } from './md-links.ts'
import { rowHeaders } from './md-row-headers.ts'
import { sections } from './md-sections.ts'
import { mermaidFigures } from './mermaid.ts'

/**
 * Row headers for matrix tables, pre-rendered Mermaid diagrams, sized, lazy images, and one rule
 * for links and buttons (md-links.ts), and the landing page's sections (md-sections.ts).
 */
export function sitePlugins(md: MarkdownRenderer): void {
  md.use(rowHeaders)
  md.use(mermaidFigures)
  md.use(linkRules)
  md.use(sections)
  md.use(imageSizes({ repo: join(import.meta.dirname, '../..'), site: join(import.meta.dirname, '..') }))
}
