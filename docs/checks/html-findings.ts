// What checks/html-validate.ts knows about a finding: the waiver that covers it, and its element.

export interface Waiver {
  rule: string
  /** Regular expression on the finding's CSS selector. */
  selector?: string
  /** Regular expression on the finding's message. */
  message?: string
  /** Regular expression on the page's file, relative to docs/. */
  file?: string
  /** Regular expression on the element's start tag as written in the page. */
  element?: string
  reason: string
}
export interface Finding {
  file: string
  line: number
  rule: string
  message: string
  selector: string
  element: string
}

/** True when there is no pattern, or the text has it. */
const fits = (pattern: string | undefined, text: string): boolean =>
  pattern === undefined || new RegExp(pattern, 'u').test(text)

/** True when a waiver covers a finding: the same rule, and each of its patterns matches. */
export function matches(w: Waiver, f: Finding): boolean {
  const { selector, message, file, element } = w
  return (
    w.rule === f.rule &&
    fits(selector, f.selector) &&
    fits(message, f.message) &&
    fits(file, f.file) &&
    fits(element, f.element)
  )
}

/** Where the element that the end tag at `end` closes starts (the end tag itself when nothing opens it). */
function openingOf(html: string, end: number, name: string): number {
  const tags = [...html.slice(0, end).matchAll(new RegExp(`<(/?)${name}[\\s>]`, 'giu'))].toReversed()
  let depth = 1
  const open = tags.find((t) => {
    depth += t[1] === '/' ? 1 : -1
    return depth === 0
  })
  return open?.index ?? end
}

/**
 * The start tag of the element a finding is about. html-validate points inside the start tag (its
 * name or an attribute) or at the end tag; for an end tag, walk back to the start tag it closes.
 */
export function startTag(html: string, offset: number): string {
  const at = html.lastIndexOf('<', offset)
  const closes = /^<\/([a-z][a-z0-9-]*)/iu.exec(html.slice(at))?.[1]
  const text = html.slice(closes === undefined ? at : openingOf(html, at, closes))
  return text.slice(0, text.indexOf('>') + 1).slice(0, 300)
}
