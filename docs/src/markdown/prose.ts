import { defineMdastPlugin } from 'satteri'
import { splitQuotes } from '../components/shared/text.ts'
import { readFromRepository } from '../site.ts'
import { element, fileOf, text } from './nodes.ts'
import { isOutsideDocs } from './outside-files.ts'

const withScientificSigns = (value: string): string =>
  value
    .replaceAll(/(?<![\w.'])([35])'(?!s\b)/gu, '$1′')
    .replaceAll(/(?<=(?<!\S)[A-Za-z]) x (?=[A-Za-z](?!\w))/gu, ' × ')

export const prose = defineMdastPlugin({
  name: 'prose',
  text(node, ctx) {
    const value = withScientificSigns(node.value)
    const parts = splitQuotes(value)
    if (parts.length > 1 || value !== node.value) {
      ctx.replaceNode(
        node,
        parts.map((part, i) => (i % 2 === 1 ? element('q', {}, [text(part)]) : text(part))),
      )
    }
  },
  link(node, ctx) {
    const [name] = node.children
    const isHostNameWithoutLink = name?.type === 'text' && node.url === `http://${name.value}`
    if (isHostNameWithoutLink) {
      ctx.replaceNode(node, name)
    }
  },
  blockquote(node, ctx) {
    const last = node.children.at(-1)
    const source = last?.type === 'paragraph' ? last.children[0] : undefined
    if (last?.type === 'paragraph' && source?.type === 'text' && source.value.startsWith('— ')) {
      ctx.setField(last, 'children', [element('cite', {}, last.children)] as never)
    } else {
      ctx.setField(node, 'data', { hName: 'section', hProperties: { class: 'cb-note', role: 'note' } })
    }
  },
  list(node, ctx) {
    if (node.children.some(({ checked }) => typeof checked === 'boolean')) {
      ctx.setField(node, 'data', { hProperties: { className: ['contains-task-list', 'task-list-container'] } })
      ctx.wrapNode(node, element('div', { role: 'group', 'aria-label': 'Tasks' }, []) as never)
    }
  },
  table(node, ctx) {
    const {
      children: [head, ...rows],
    } = node
    ctx.setField(node, 'data', {
      ...node.data,
      hProperties: { ...(node.data?.['hProperties'] as object | undefined), tabindex: '0' },
    })
    if (head?.children[0]?.children.length !== 0) {
      return
    }
    for (const [i, cell] of head.children.entries()) {
      ctx.setField(cell, 'data', i === 0 ? { hName: 'td' } : { hProperties: { scope: 'col' } })
    }
    for (const row of rows) {
      const [first] = row.children
      if (first) {
        ctx.setField(first, 'data', { hName: 'th', hProperties: { scope: 'row' } })
      }
    }
  },
  code(node, ctx) {
    const [, file, lines, from] = /\bfile=(\S+)(?: lines=(\d+))?(?: from="(.+)")?/u.exec(node.meta ?? '') ?? []
    if (/^docs\/home\/index\.mdx$/u.test(fileOf(ctx.fileURL))) {
      ctx.setField(node, 'meta', `${node.meta ?? ''} landing`)
    }
    if (file !== undefined && !isOutsideDocs(ctx.fileURL)) {
      const all = readFromRepository(file).trimEnd().split('\n')
      const first = from === undefined ? 0 : all.indexOf(from)
      if (first === -1) {
        throw new Error(`${file} has no line "${String(from)}"`)
      }
      ctx.setField(node, 'value', all.slice(first, first + Number(lines ?? all.length)).join('\n'))
    }
  },
})
