import { defineMdastPlugin } from 'satteri'
import type { MdastContent, MdastNode, MdastVisitorContext } from 'satteri'
import { element, fileOf, text } from './nodes.ts'

export const isOutsideDocs = (url: URL | undefined): boolean => !fileOf(url).startsWith('docs/')

const isHtmlShownAsText = (node: MdastNode): node is Extract<MdastNode, { type: 'html' }> =>
  node.type === 'html' && !/^<br\s*\/?>$/iu.test(node.value)

const isComment = (node: MdastNode): boolean => node.type === 'html' && node.value.startsWith('<!--')

const COMMENTS = /<!--(?:>|->|[\s\S]*?(?:-->|$))/gu

const isDirective = (node: MdastNode): node is Extract<MdastNode, { type: 'containerDirective' | 'leafDirective' }> =>
  node.type === 'containerDirective' || node.type === 'leafDirective'

function directiveAsText(node: Extract<MdastNode, { type: 'containerDirective' | 'leafDirective' }>): MdastContent[] {
  if (node.type === 'leafDirective') {
    return [element('p', {}, [text(`::${node.name} `), ...node.children])]
  }
  const inner = node.children.flatMap((child) => (isDirective(child) ? directiveAsText(child) : [child]))
  return [element('p', {}, [text(`:::${node.name}`)]), ...inner, element('p', {}, [text(':::')])]
}

const showDirective = (node: Parameters<typeof directiveAsText>[0], ctx: MdastVisitorContext): void => {
  if (isOutsideDocs(ctx.fileURL)) {
    ctx.replaceNode(node, directiveAsText(node))
  }
}

export const outsideFiles = defineMdastPlugin({
  name: 'outside-files',
  containerDirective: showDirective,
  leafDirective: showDirective,
  heading(node, ctx) {
    if (node.depth !== 1 || !isOutsideDocs(ctx.fileURL)) {
      return
    }
    if (ctx.indexOf(node) === 0) {
      ctx.removeNode(node)
    } else {
      ctx.setField(node, 'depth', 2)
    }
  },
  paragraph(node, ctx) {
    const { children } = node
    if (isOutsideDocs(ctx.fileURL) && children.some((child) => isHtmlShownAsText(child))) {
      const words: typeof children = []
      for (const child of children.filter((part) => !isComment(part))) {
        const own = isHtmlShownAsText(child) ? ({ type: 'text', value: child.value } as const) : child
        const last = words.at(-1)
        if (last?.type === 'text' && own.type === 'text') {
          words[words.length - 1] = { type: 'text', value: last.value + own.value }
        } else {
          words.push(own)
        }
      }
      ctx.setField(node, 'children', words)
    }
  },
  html(node, ctx) {
    const { type: parent } = ctx.parent(node)
    if (!isOutsideDocs(ctx.fileURL) || parent === 'paragraph' || !isHtmlShownAsText(node)) {
      return
    }
    const words = node.value.replaceAll(COMMENTS, '').trim()
    if (words === '') {
      ctx.removeNode(node)
    } else {
      ctx.replaceNode(node, parent === 'root' ? element('p', {}, [text(words)]) : text(words))
    }
  },
})

const removeAttributes = (node: Readonly<MdastNode>, ctx: MdastVisitorContext): void => {
  if (isOutsideDocs(ctx.fileURL) && node.data?.['hProperties'] !== undefined) {
    ctx.setField(node, 'data', {})
  }
}

export const withoutAttributes = defineMdastPlugin({
  name: 'without-attributes',
  heading: removeAttributes,
  paragraph: removeAttributes,
  blockquote: removeAttributes,
  list: removeAttributes,
  listItem: removeAttributes,
  thematicBreak: removeAttributes,
  code: removeAttributes,
  inlineCode: removeAttributes,
  table: removeAttributes,
  tableRow: removeAttributes,
  tableCell: removeAttributes,
  emphasis: removeAttributes,
  strong: removeAttributes,
  delete: removeAttributes,
  link: removeAttributes,
  linkReference: removeAttributes,
  image: removeAttributes,
  imageReference: removeAttributes,
})
