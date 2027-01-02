import { readFileSync } from 'node:fs'
import { join, posix } from 'node:path'
import { defineMdastPlugin } from 'satteri'
import type { MdastContent, MdastNode, MdastPluginDefinition } from 'satteri'
import { DOCS } from '../site.ts'
import { element, fileOf, text } from './nodes.ts'
import type { Attributes } from './nodes.ts'
import { isOutsideDocs } from './outside-files.ts'

const box = (kind: string, title: string): { tag: string; className: string; title: string } => ({
  tag: kind === 'details' ? kind : 'div',
  className: `${kind} custom-block`,
  title,
})
const BLOCKS: Record<string, { tag: string; className: string; title?: string }> = {
  info: box('info', 'INFO'),
  tip: box('tip', 'TIP'),
  warning: box('warning', 'WARNING'),
  danger: box('danger', 'DANGER'),
  details: box('details', 'Details'),
  section: { tag: 'section', className: 'cb-section' },
}

interface Block {
  readonly name: string
  readonly attributes?: Attributes | null | undefined
  readonly children: readonly MdastNode[]
}

function partsOf({ children }: Block): { label: readonly MdastNode[] | undefined; inner: readonly MdastNode[] } {
  const [first, ...rest] = children
  return first?.type === 'paragraph' && first.data?.directiveLabel === true
    ? { label: first.children, inner: rest }
    : { label: undefined, inner: children }
}

function actions({ attributes, children }: Block): MdastContent {
  const links = children.flatMap((child) => (child.type === 'paragraph' ? child.children : []))
  const buttons = links
    .flatMap((link) => (link.type === 'link' ? [link] : []))
    .map(({ url: href, children: name }, i) =>
      element(
        'a',
        { href, class: `cb-button no-icon medium ${i === 0 && attributes?.['class'] === 'primary' ? 'brand' : 'alt'}` },
        name,
      ),
    )
  return element(
    'div',
    { class: 'cb-actions' },
    buttons.flatMap((button) => [button, text(' ')]),
  )
}

const withBlockClass = ({ name, attributes, children }: Block): MdastContent[] =>
  children.map((child) => ({
    ...child,
    data: { hProperties: { ...(name === 'reel' ? {} : { class: `cb-${name}` }), ...attributes } },
  }))

function block(node: Block): MdastContent | MdastContent[] {
  const kind = BLOCKS[node.name]
  if (!kind) {
    return withBlockClass(node)
  }
  const { tag, className, title } = kind
  const { class: own, id, ...attributes } = node.attributes ?? {}
  const { label, inner } = partsOf(node)
  const [first, ...rest] = inner
  const isFoundByHeading = first?.type === 'heading' && id !== undefined
  const content = isFoundByHeading ? [{ ...first, data: { hProperties: { id } } }, ...rest] : inner
  const words = label ?? (title === undefined ? undefined : [text(title)])
  const titleClass = `custom-block-title${label ? '' : ' custom-block-title-default'}`
  const heading =
    words && element(tag === 'details' ? 'summary' : 'p', tag === 'details' ? {} : { class: titleClass }, words)
  return element(
    tag,
    {
      ...attributes,
      ...(isFoundByHeading || id === undefined ? {} : { id }),
      class: [className, own ?? []].flat().join(' '),
    },
    [heading ?? [], content].flat(),
  )
}

const textOf = (nodes: readonly MdastNode[]): string =>
  nodes.map((node) => ('value' in node ? node.value : '')).join('')

function codeGroup(all: readonly ReturnType<typeof partsOf>[], id: string): MdastContent {
  const choices = all.flatMap(({ label = [] }, i) => {
    const input = `${id}-${String(i)}`
    return [
      element('input', { type: 'radio', name: id, id: input, checked: i === 0 }, []),
      element('label', { 'data-title': textOf(label), for: input }, label),
    ]
  })
  const codes = all.flatMap(({ inner }, i) =>
    inner.map((code) => (code.type === 'code' && i === 0 ? { ...code, meta: `${code.meta ?? ''} active` } : code)),
  )
  return element('div', { class: 'code-group' }, [
    element('div', { class: 'tabs', role: 'radiogroup', 'aria-label': 'Versions of this code' }, choices),
    element('div', { class: 'blocks' }, codes),
  ])
}

function tabs(node: Block, id: string): MdastContent {
  const all = node.children.filter((child) => child.type === 'containerDirective').map((tab) => partsOf(tab))
  if (node.attributes?.['class'] === 'code') {
    return codeGroup(all, id)
  }
  const buttons = all.map(({ label = [] }, i) =>
    element(
      'button',
      {
        type: 'button',
        role: 'tab',
        class: 'cb-tab',
        id: `${id}-tab-${String(i)}`,
        'aria-controls': `${id}-${String(i)}`,
        'aria-selected': String(i === 0),
        tabindex: i === 0 ? '0' : '-1',
      },
      label,
    ),
  )
  const panels = all.map(({ inner }, i) =>
    element(
      'div',
      {
        role: 'tabpanel',
        class: 'cb-tab-panel',
        id: `${id}-${String(i)}`,
        'aria-labelledby': `${id}-tab-${String(i)}`,
        tabindex: '0',
        hidden: i > 0,
      },
      inner,
    ),
  )
  return element('div', { class: 'cb-tabs' }, [
    element('div', { class: 'cb-tab-list', role: 'tablist' }, buttons),
    ...panels,
  ])
}

const badge = ({ attributes, children }: Block): MdastContent =>
  element('span', { class: `cb-badge ${String(attributes?.['class'] ?? 'tip')}`, dir: 'auto' }, children)

const DIAGRAM_NAME = 'Diagram. Its Mermaid source text is in the details below.'

const diagram = (code: MdastNode, page: string): MdastContent =>
  element('figure', { class: 'diagram', 'aria-label': DIAGRAM_NAME }, [
    { type: 'html', value: readFileSync(join(DOCS, 'src/diagrams', `${page.toLowerCase()}.svg`), 'utf8') },
    element('details', {}, [element('summary', {}, [text('Diagram source (Mermaid)')]), code]),
  ])

export const blocks = (): MdastPluginDefinition => {
  let count = 0
  return defineMdastPlugin({
    name: 'blocks',
    containerDirective(node, ctx) {
      if (node.name === 'tabs') {
        count += 1
        ctx.replaceNode(node, tabs(node, `${posix.parse(fileOf(ctx.fileURL)).name}-tabs-${String(count)}`))
      } else if (node.name === 'actions') {
        ctx.replaceNode(node, actions(node))
      } else if (node.name !== 'tab') {
        ctx.replaceNode(node, block(node))
      }
    },
    code(node, ctx) {
      const file = fileOf(ctx.fileURL)
      if (node.lang === 'mermaid' && !isOutsideDocs(ctx.fileURL)) {
        ctx.replaceNode(node, diagram(node, posix.parse(file).name))
      }
    },
    textDirective(node, ctx) {
      if (node.name === 'badge' && !isOutsideDocs(ctx.fileURL)) {
        const paragraph = ctx.parent(node)
        ctx.replaceNode(
          paragraph.type === 'paragraph' && paragraph.children.length === 1 ? paragraph : node,
          badge(node),
        )
      }
    },
  })
}
