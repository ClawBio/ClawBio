import { mkdtempSync, rmSync, symlinkSync } from 'node:fs'
import { join, relative } from 'node:path'
import { pathToFileURL } from 'node:url'
import { markdownToHtml } from 'satteri'
import { describe, expect, it } from 'vitest'
import { skillFile } from '../../src/data/skills.ts'
import { headingsIn } from '../../src/layouts/headings.ts'
import { reading } from '../../src/markdown/index.ts'
import { REPO } from '../../src/site.ts'

const SKILL = 'skills/pharmgx-reporter/SKILL.md'
const PAGE = 'docs/usage.md'

async function shown(markdown: string, file = SKILL): Promise<string> {
  const { html } = await markdownToHtml(markdown, { ...reading, fileURL: pathToFileURL(join(REPO, file)) })
  return html
}

describe('a SKILL.md written by someone else', () => {
  it.each([
    '<img src="x" onerror="alert(1)">',
    'Text <img src="x" onerror="alert(1)"> text',
    '## Heading <a href="javascript:alert(1)">x</a>',
    '- item <b onclick="alert(1)">x</b>',
    '<b>x</b><script>alert(1)</script>',
    '<!--><script>alert(1)</script>-->',
    '[x](javascript:alert(1))',
    '[x](JavaScript:alert(1))',
    '[x](data:text/html,alert)',
    '[x](https://example.com){onclick="alert(1)"}',
  ])('cannot run a script on the site: %s', async (markdown) => {
    const html = await shown(markdown)

    expect(html).not.toMatch(/<[^>]*\son\w+=|<script|<b|<img|<[^>]*\s(?:href|src)="(?:javascript|data):/iu)
  })

  it('cannot show another file of the computer that builds the site', async () => {
    const html = await shown('```text file=docs/package.json lines=2\nwhat the reviewer saw\n```')

    expect(html).toContain('what the reviewer saw')
    expect(html).not.toContain('clawbio-docs')
  })

  it('cannot be a link to a file outside the repository', () => {
    const folder = mkdtempSync(join(REPO, 'skills/linked-'))
    symlinkSync('/etc/hostname', join(folder, 'SKILL.md'))
    try {
      expect(() => skillFile(relative(join(REPO, 'skills'), folder))).toThrow('is not in this repository')
    } finally {
      rmSync(folder, { recursive: true })
    }
  })

  it.each([
    '## Heading {style="position:fixed" .top-bar}',
    '*a*{style="position:fixed"} **b**{.top-bar} `c`{.top-bar} [d](https://example.com){.top-bar}',
    'Paragraph\n{style="position:fixed"}',
    '- item {.top-bar}',
    '> quote\n{.top-bar}',
    ':badge[Core]{.top-bar}',
    ':::section{.top-bar style="position:fixed"}\ninside\n:::',
    '::section[inside]{.top-bar}',
  ])('cannot change how the page looks: %s', async (markdown) => {
    expect(await shown(markdown)).not.toMatch(/<[^>]*(?:position:fixed|top-bar|cb-section|cb-badge)/u)
  })

  it('shows the words in and after a block that only this site knows', async () => {
    const html = await shown(':::section\ninside *it*\n\n:::tip\ndeeper\n:::\n\n:::\n\nafter')

    expect(html).toMatch(/section[\s\S]*inside <em>it<\/em>[\s\S]*deeper[\s\S]*after/u)
  })

  it('hides its comments and keeps the words beside them', async () => {
    const html = await shown('<!-- a note --> words\n\nMore <!-- another note --> words')

    expect(html).toMatch(/<p>words<\/p>\s*<p>More\s+words<\/p>/u)
  })

  it('keeps its line breaks and links', async () => {
    expect(await shown('| a |\n| - |\n| one<br>two [x](https://example.com) |')).toMatch(
      /one<br\s*\/?>two <a href="https:\/\/example\.com"/u,
    )
  })
})

describe('a page of the docs', () => {
  it('can show a part of a file in this repository', async () => {
    expect(await shown('```text file=docs/package.json lines=2\n```', PAGE)).toContain('clawbio-docs')
  })

  it('cannot show a file outside this repository', async () => {
    await expect(shown(`\`\`\`text file=${relative(REPO, '/etc/hostname')} lines=1\n\`\`\``, PAGE)).rejects.toThrow(
      'is not in this repository',
    )
  })
})

describe('the headings of a page', () => {
  it('are plain text without badge and permalink', () => {
    const html =
      '<h1 id="gwas" tabindex="-1">GWAS &amp; &lt;title&gt; <span class="cb-badge tip">Core</span> ' +
      '<a aria-label="Permalink to “<title>”" class="header-anchor" href="#gwas">​</a></h1>'

    expect(headingsIn(html)).toStrictEqual([{ level: 1, link: '#gwas', title: 'GWAS & <title>' }])
  })
})
