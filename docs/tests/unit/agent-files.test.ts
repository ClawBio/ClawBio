// The build's files for crawlers and agents (.vitepress/scripts/agent-files.mts). Importing it writes nothing.
import { describe, expect, it } from 'vitest'
import { dedupeLlmsTxt, pruneSitemap } from '../../.vitepress/scripts/agent-files.mts'

const entry = (loc: string): string => `<url><loc>${loc}</loc><changefreq>x</changefreq></url>`

describe('llms.txt', () => {
  it('lists each page once, under its headings', () => {
    const toc = '## Guides\n\n- [A](/a)\n\n### More\n\n- [B](/b)\nA note\n'

    expect(dedupeLlmsTxt(`# Site\n\n> About\n\n${toc}\n${toc}\n## Skills\n\n- [A](/a)\n- [C](/c)\n`)).toBe(
      '# Site\n\n> About\n\n## Guides\n\n- [A](/a)\n\n### More\n\n- [B](/b)\nA note\nA note\n\n## Skills\n\n- [C](/c)\n',
    )
  })

  it('is as written when it has no sections', () => {
    expect(dedupeLlmsTxt('# Site\n\nText')).toBe('# Site\n\nText')
  })
})

describe('sitemap.xml', () => {
  it('leaves out the pages that ask not to be indexed', () => {
    const xml = `<urlset>${entry('https://clawbio.ai/a')}${entry('https://clawbio.ai/b')}</urlset>`

    expect(pruneSitemap(xml, (loc) => loc.endsWith('/b'))).toStrictEqual({
      xml: `<urlset>${entry('https://clawbio.ai/a')}</urlset>`,
      dropped: ['https://clawbio.ai/b'],
    })
  })
})
