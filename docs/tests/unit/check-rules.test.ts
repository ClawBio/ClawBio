// The rules of the output checks that read text: checks/old-text.ts (test:parity), checks/prose.ts
// (test:consistency) and checks/html-findings.ts (test:html).
import { describe, expect, it } from 'vitest'
import { matches, startTag } from '../../checks/html-findings.ts'
import type { Finding } from '../../checks/html-findings.ts'
import { key, literalText, markdownText, sentences, verbatim, visibleText } from '../../checks/old-text.ts'
import { americanWords, capitalWords } from '../../checks/prose.ts'

describe('the words of an old page', () => {
  it('reads an old Markdown page as its visible text, one block per line', () => {
    const page = [
      '---\ntitle: x\n---\n# A `code` title {#id}\n',
      'A line with a [link](https://example.org)\nand *more* of **it**.  ',
      'After a break, press ++ctrl+t++ :material-star:',
      '!!! note "Mind this"',
      '=== "Linux"',
      '???+ tip',
      '- [x] Done\n1. First\n> Quoted',
      '| A | B |\n| --- | --- |\n| c<d | e |',
      '```bash\nnot text\n```\n*[HTML]: not text\n---',
    ].join('\n')

    expect(
      markdownText(page)
        .split('\n')
        .map((l) => l.trim())
        .filter(Boolean),
    ).toStrictEqual([
      'A code title',
      'A line with a link and more of it.',
      'After a break, press Ctrl+T',
      'Mind this',
      'Linux',
      'Done',
      'First',
      'Quoted',
      'A',
      'B',
      'c<d',
      'e',
    ])
  })

  it('reads HTML and built JavaScript as their visible text', () => {
    expect(visibleText('<p>a &amp; b&#33;</p><script>x</script><p>c &nope; &#x41;</p>').trim()).toMatch(
      /^a & b!\s+c {3}A$/u,
    )
    expect(literalText('o("p",{class:"line"},"Hello "),o(`code`,null,`wor\\u006cd\\n`)')).toBe('Hello world ')
  })

  it('compares sentences by letters, or as written', () => {
    expect(sentences('Too short. This one has enough words. This one has enough words.')).toStrictEqual([
      'This one has enough words.',
    ])
    expect(key('Updated 26 July 2026: 1,200 Stars!')).toBe(key('updated 2026-07-26 - 3 stars'))
    expect(verbatim('a\u00A0 b ( c ) .')).toBe('a b (c).')
  })
})

describe('the wording rules', () => {
  it('finds American spellings in prose, not in names, code or the verb', () => {
    expect(americanWords('The color of "tumor" cells')).toStrictEqual([
      ['color', 'The'],
      ['tumor', 'of'],
    ])
    expect(americanWords('GWAS Catalog, analyze-fasta, LICENSE, catalog.json, we license it')).toStrictEqual([])
    expect(americanWords('under this license')).toStrictEqual([['license', 'this']])
  })

  it('finds capitals inside a heading, but not after a colon or in a name', () => {
    const proper = new Set(['Python'])

    expect(capitalWords('Getting Started With Python', proper)).toStrictEqual(['Started', 'With'])
    expect(capitalWords('Step one: Install Python', proper)).toStrictEqual([])
  })
})

describe('html-validate findings', () => {
  const finding: Finding = {
    file: 'a.html',
    line: 1,
    rule: 'r',
    message: 'Bad id',
    selector: 'p > a',
    element: '<a id="1">',
  }

  it('are waived by the rule and every pattern given', () => {
    expect(matches({ rule: 'r', reason: '' }, finding)).toBe(true)
    expect(
      matches({ rule: 'r', selector: '> a$', message: '^Bad', file: 'a', element: 'id=', reason: '' }, finding),
    ).toBe(true)
    expect(matches({ rule: 'r', selector: 'div', reason: '' }, finding)).toBe(false)
    expect(matches({ rule: 'other', reason: '' }, finding)).toBe(false)
  })

  it('are shown with the start tag of their element', () => {
    const html = '<div id="a"><div>x</div></div>'

    expect(startTag(html, 14)).toBe('<div>')
    expect(startTag(html, html.length - 3)).toBe('<div id="a">')
    expect(startTag('x</p>', 3)).toBe('</p>')
  })
})
