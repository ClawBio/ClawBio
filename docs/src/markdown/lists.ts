import { defineMdastPlugin } from 'satteri'
import type { MdastNode } from 'satteri'

type List = Extract<MdastNode, { type: 'list' }>
type Steps = List['children']

const isNumberedList = (node: MdastNode): node is List => node.type === 'list' && node.ordered === true

function joinSplitList(siblings: readonly MdastNode[], first: number): { steps: Steps; end: number } {
  const steps: Steps = []
  let end = first
  for (let i = first; i < siblings.length; i += 1) {
    const node = siblings[i]
    if (node === undefined || node.type === 'heading') {
      break
    }
    if (isNumberedList(node)) {
      const continues = i === first || (steps.length > 0 && node.start === steps.length + 1)
      if (!continues) {
        break
      }
      const lastStep = steps.at(-1)
      if (lastStep) {
        const between = siblings.slice(end, i) as typeof lastStep.children
        steps[steps.length - 1] = { ...lastStep, children: [...lastStep.children, ...between] }
      }
      steps.push(...node.children)
      end = i + 1
    }
  }
  return { steps, end }
}

function isPartOfEarlierList(siblings: readonly MdastNode[], position: number): boolean {
  let next = 0
  while (next < position) {
    next = Math.max(next + 1, joinSplitList(siblings, next).end)
  }
  return next > position
}

export const lists = defineMdastPlugin({
  name: 'numbered-lists-split-by-code-blocks',
  list(node, ctx) {
    const { children: siblings } = ctx.parent(node) as { children: MdastNode[] }
    const position = ctx.indexOf(node) ?? 0
    if (isPartOfEarlierList(siblings, position)) {
      ctx.removeNode(node)
      return
    }
    const { steps, end } = joinSplitList(siblings, position)
    if (end > position + 1) {
      ctx.setField(node, 'children', steps)
      for (const moved of siblings.slice(position + 1, end).filter(({ type }) => type !== 'list')) {
        ctx.removeNode(moved)
      }
    }
  },
})
