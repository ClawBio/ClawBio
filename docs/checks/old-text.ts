// The words of an old page and of a built one, as checks/parity.mts compares them.

/** The named entities the old pages use, as characters. */
const ENTITIES: Readonly<Record<string, string>> = {
  amp: '&',
  lt: '<',
  gt: '>',
  quot: '"',
  apos: "'",
  nbsp: ' ',
  ldquo: '\u201C',
  rdquo: '\u201D',
  lsquo: '\u2018',
  rsquo: '\u2019',
  mdash: '\u2014',
  ndash: '\u2013',
  middot: '\u00B7',
  rarr: '\u2192',
  larr: '\u2190',
  times: '\u00D7',
  hellip: '\u2026',
  copy: '\u00A9',
  sum: '\u2211',
  Sigma: '\u03A3',
  le: '\u2264',
  ge: '\u2265',
  asymp: '\u2248',
  bull: '\u2022',
  check: '\u2713',
  darr: '\u2193',
  uarr: '\u2191',
  plusmn: '\u00B1',
  deg: '\u00B0',
  micro: '\u00B5',
}

/** Every tag but the inline text ones ends a block: a sentence never spans a badge, cell or chip. */
const BLOCK = /<\/?(?!(?:a|strong|em|b|i|code|sup|sub|abbr|small|mark|kbd|q|cite|dfn|var|s|u)\b)[a-z][^>]*>/giu

/** The visible text of an HTML document, one block per line. */
export function visibleText(html: string): string {
  return (
    html
      .replaceAll(/<(script|style|svg|noscript|template|head)\b[\s\S]*?<\/\1>/giu, ' ')
      .replaceAll(/<!--[\s\S]*?-->/gu, ' ')
      .replaceAll(BLOCK, '\n')
      .replaceAll(/<[^>]+>/gu, '')
      .replaceAll(/&#x([\da-f]+);/giu, (_, hex: string) => String.fromCodePoint(Number.parseInt(hex, 16)))
      .replaceAll(/&#(\d+);/gu, (_, dec: string) => String.fromCodePoint(Number(dec)))
      // Named entities are written out (&ldquo; -> “); one this table does not know becomes a space.
      .replaceAll(/&([a-z]+);/giu, (_, name: string) => ENTITIES[name] ?? ' ')
  )
}

/** The fewest words (with a letter) a text needs to count as a sentence. */
const MIN_WORDS = 4

/** Sentences of at least MIN_WORDS words, from text with one block per line. */
export function sentences(text: string): string[] {
  const out = new Set<string>()
  for (const line of text.split('\n')) {
    for (const part of line
      .replaceAll(/\s+/gu, ' ')
      .trim()
      .split(/(?<=[.!?])\s+(?=[A-Z0-9"'(])/u)) {
      if (part.split(' ').filter((w) => /[a-z]/iu.test(w)).length >= MIN_WORDS) {
        out.add(part)
      }
    }
  }
  return [...out]
}

/**
 * Letters only, lower case, each number as `0`: what a sentence is compared by. Numbers are left
 * out because the new pages read counts (skills, stars, tests, benchmark scores) live at build time,
 * so they differ from the old page's copy by design; the words around them must not. A month is
 * compared by its first three letters, and a whole date ("26 Jul 2026", 2026-07-26) as a number,
 * as the site writes every date "26 Jul 2026".
 */
export function key(text: string): string {
  return text
    .normalize('NFKD')
    .toLowerCase()
    .replaceAll(
      /\b(jan|feb|mar|apr|jun|jul|aug|sep|oct|nov|dec)(?:uary|ruary|ch|il|e|y|ust|tember|ober|ember)\b/gu,
      '$1',
    )
    .replaceAll(/\b\d{4}-\d{2}-\d{2}\b|\b\d{1,2} (?:jan|feb|mar|apr|may|jun|jul|aug|sep|oct|nov|dec) \d{4}\b/gu, '0')
    .replaceAll(/[\d][\d,.]*/gu, '0')
    .replaceAll(/[^a-z0]/gu, '')
}

/** A sentence as written: whitespace collapsed, nothing else changed (case, punctuation, numbers and dates count). */
export function verbatim(text: string): string {
  return text
    .normalize('NFKC')
    .replaceAll(/[\u00AD\u200B-\u200D\uFEFF]/gu, '')
    .replaceAll(/\s+/gu, ' ')
    .replaceAll(/ (?=[,.;:!?)\]])|(?<=[([]) /gu, '')
    .trim()
}

/** Keyboard keys as MkDocs (pymdownx.keys) and the site write them: ++ctrl+alt+t++ is "Ctrl+Alt+T". */
function keys(spec: string): string {
  return spec
    .split('+')
    .map((k) => (k.length <= 1 ? k.toUpperCase() : k.charAt(0).toUpperCase() + k.slice(1)))
    .join('+')
}

/** A Markdown block's text: a link as its text, no images, icons, attribute lists or emphasis marks. */
function inline(block: string): string {
  return block
    .replaceAll(/!\[[^\]]*\]\([^)]*\)/gu, ' ')
    .replaceAll(/\[([^\]]*)\]\([^)]*\)|\[([^\]]*)\]\[[^\]]*\]/gu, (_, a?: string, b?: string) => a ?? b ?? '')
    .replaceAll(/\{[:#.][^}]*\}|\{\s*\.[^}]*\}|\{\s*(?:width|height|target|title)=[^}]*\}/gu, '')
    .replaceAll(/:(?:material|fontawesome|octicons|simple)-[\w-]+:/gu, '')
    .replaceAll(/\+\+([\w+-]+)\+\+/gu, (_, k: string) => keys(k))
    .replaceAll(/\[\^[^\]]*\]/gu, '')
    .replaceAll(/`([^`]*)`/gu, (_, code: string) =>
      code.replaceAll('<', '&lt;').replaceAll('*', '&#42;').replaceAll('_', '&#95;'),
    )
    .replaceAll(
      /\*\*(?=\S)([\s\S]*?\S)\*\*|(?<!\w)__(?=\S)([\s\S]*?\S)__(?!\w)/gu,
      (_, a?: string, b?: string) => a ?? b ?? '',
    )
    .replaceAll(
      /(?<![\w*])\*(?=\S)([^*]*?\S)\*(?![\w*])|(?<![\w_])_(?=\S)([^_]*?\S)_(?![\w_])/gu,
      (_, a?: string, b?: string) => a ?? b ?? '',
    )
    .replaceAll(/<(?![a-z/!])/giu, '&lt;')
    .replace(/\s+\{#[\w-]+\}$/u, '')
    .trim()
}

/** A line that is no text: blank, an abbreviation or link definition, a rule, or a table's divider. */
const NO_TEXT = /^(?:$|\*\[[^\]]*\]:|\[\^?[^\]]*\]:\s|-{3,}$|\|?\s*:?-{3,})/u
/** An admonition (`!!! note "Title"`) or a tab (`=== "Title"`): its title. */
const ADMONITION = /^(?:!!!|\?\?\?\+?)\s*[\w-]+(?:\s+[\w-]+)*(?:\s+"([^"]*)")?\s*$/u
const TAB = /^===\+?\s+"([^"]*)"\s*$/u
/** A line that starts a block of its own: a heading, a list item, a quote or a table row. */
const BLOCK_START = /^(?:#{1,6}\s|[-*+]\s|\d+[.)]\s|>|\|)/u
/** A line that ends its paragraph's line: two spaces or a <br>. */
const HARD_BREAK = / {2}$|<br\s*\/?>$/u

const withoutMark = (line: string): string =>
  line
    .replace(/^#{1,6}\s+/u, '')
    .replace(/^(?:>\s*)+/u, '')
    .replace(/^(?:[-*+]|\d+[.)])\s+(?:\[[ xX]\]\s+)?/u, '')

/** The blocks a line is by itself (a title, a row's cells), or null for a line of running text. */
function ownBlocks(line: string): string[] | null {
  const title = ADMONITION.exec(line) ?? TAB.exec(line)
  if (title !== null) {
    return [(title[1] ?? '').trim()]
  }
  const text = withoutMark(line)
  return text.startsWith('|') ? text.split('|') : null
}

/**
 * The visible text of an old MkDocs page, one block per line: front matter, code, icons, attribute
 * lists and Markdown syntax removed, a link as its text, an admonition or tab as its title, the
 * lines of a paragraph joined.
 */
export function markdownText(md: string): string {
  const body = md
    .replace(/^---\n[\s\S]*?\n---\n/u, '')
    .replaceAll(/<!--[\s\S]*?-->/gu, ' ')
    .replaceAll(/^\s*(`{3,}|~{3,})[^\n]*\n[\s\S]*?^\s*\1\s*$/gmu, '\n')
  const blocks: string[] = []
  let current: string[] = []
  const flush = (): void => {
    if (current.length > 0) {
      blocks.push(current.join(' '))
      current = []
    }
  }
  for (const raw of body.split('\n')) {
    const line = raw.trim()
    const own = NO_TEXT.test(line) ? [] : ownBlocks(line)
    if (own !== null || BLOCK_START.test(line)) {
      flush()
    }
    if (own === null) {
      current.push(withoutMark(line))
    } else {
      blocks.push(...own)
    }
    if (HARD_BREAK.test(raw)) {
      flush()
    }
  }
  flush()
  return visibleText(blocks.map((b) => inline(b)).join('\n'))
}

/**
 * The text in a built JavaScript chunk's string literals, in order: a paragraph's text nodes and its
 * inline <code> are separate literals, so they are joined with nothing between them. Element names
 * (o(`code`, ...)), attribute names and values ({class:`line`}) are literals too: a literal is text
 * unless it is a call's first argument followed by more, or a property.
 */
export function literalText(source: string): string {
  const isText = (m: RegExpExecArray): boolean => {
    const before = source.slice(Math.max(0, m.index - 40), m.index)
    const after = source.charAt(m.index + m[0].length)
    return after !== ':' && !/:\s*$/u.test(before) && !(after === ',' && /[\w$]\(\s*$/u.test(before))
  }
  const js = [...source.matchAll(/"(?:[^"\\]|\\.)*"|`(?:[^`\\]|\\.)*`/gu)]
    .filter((m) => isText(m))
    .map((m) => m[0].slice(1, -1))
    .join('')
    .replaceAll(/\\u([\da-f]{4})/giu, (_, hex: string) => String.fromCodePoint(Number.parseInt(hex, 16)))
    .replaceAll(/\\([nt])/gu, ' ')
    .replaceAll(/\\(.)/gu, '$1')
  return visibleText(js)
}
