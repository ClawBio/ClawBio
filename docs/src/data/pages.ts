import { readFileSync } from 'node:fs'
import { dirname, join } from 'node:path'
import { getCollection } from 'astro:content'
import type { CollectionEntry } from 'astro:content'
import { DOCS, SITE, addressOf } from '../site.ts'
import { skills } from './skills.ts'

export interface PageInfo {
  readonly address: string
  readonly markdown: string
  readonly title: string
  readonly description: string
  readonly source: string
  readonly body: string
  readonly search: boolean
}

export type PageLook = Partial<Pick<CollectionEntry<'pages'>['data'], 'frame' | 'italic' | 'social'>>

function firstParagraph(markdown: string): string {
  const text = markdown.replaceAll(/^(?:```|~~~)[\s\S]*?^(?:```|~~~)/gmu, '')
  const first = text.split(/\n\s*\n/u).find((block) => /^[\p{L}`[*]{1,2}\p{L}/u.test(block)) ?? ''
  const plain = first.replaceAll(/\]\([^)]*\)|[[\]`*]/gu, '').replaceAll(/\s+/gu, ' ')
  return plain.length > 200 ? `${plain.slice(0, 200).replace(/\s\S*$/u, '')}…` : plain
}

const FRONT_MATTER = /^---\n[\s\S]*?\n---\n/u
const MARKDOWN_IMPORT = /^import (\w+) from '(.+\.mdx?)'$/gmu
const COMPONENT_IMPORT = /^import (?!\w+ from '.+\.mdx?'$)/mu
const COMPONENT_LINE = /^<(\w+) \/>$/gmu
const CODE_BLOCK = /^```[\s\S]*?^```$/gmu
const MDX_ONLY = /^import .*$|^:::.*$|^\{[\s\S]*?\}$|<\/?[A-Z][^<]*?\/?>/gmu
const ATTRIBUTES = /^(#+ .*?|!\[.*?\]\(.*?\)|:badge\[.*?\]) ?\{[^}\n]*\}/gmu
const TAB = /^:::tab\[(.*)\]$/gmu
const BADGE = /:badge\[(.*?)\](?:\{[^}\n]*\})?/gu

const withoutMdx = (prose: string): string =>
  prose.replaceAll(TAB, '**$1**').replaceAll(MDX_ONLY, '').replaceAll(ATTRIBUTES, '$1').replaceAll(BADGE, '$1')

function outsideCodeBlocks(text: string, change: (prose: string) => string): string {
  const codeBlocks = text.match(CODE_BLOCK) ?? []
  const prose = text.split(CODE_BLOCK)
  return prose.map((part, i) => change(part) + (codeBlocks[i] ?? '')).join('')
}

function plainMarkdown(body: string, file: string): string {
  const imported = new Map(
    [...body.matchAll(MARKDOWN_IMPORT)].map(([, name, path = '']) => [
      name,
      readFileSync(join(DOCS, dirname(file), path), 'utf8').replace(FRONT_MATTER, ''),
    ]),
  )
  const whole = body.replaceAll(COMPONENT_LINE, (tag, name: string) => imported.get(name) ?? tag)
  return outsideCodeBlocks(whole, withoutMdx)
    .replaceAll(/\n{3,}/gu, '\n\n')
    .trim()
}

const readsAsMarkdown = (body: string): boolean => !COMPONENT_IMPORT.test(body.replaceAll(CODE_BLOCK, ''))

export const markdownOf = ({ markdown, description, body }: PageInfo): string =>
  `---\nurl: ${SITE}${markdown}\ndescription: ${JSON.stringify(description)}\n---\n\n${body}\n`

export function infoOf({ id, data, body = '', filePath = '' }: CollectionEntry<'pages'>): PageInfo {
  return {
    address: addressOf(id),
    markdown: readsAsMarkdown(body) ? `/${id.replace(/\/index$/u, '')}.md` : '',
    title: data.title ?? /^# (.+)$/mu.exec(body)?.[1]?.replaceAll('`', '') ?? '',
    description: data.description ?? firstParagraph(body),
    source: data.source ?? `docs/${filePath}`,
    body: plainMarkdown(body, filePath),
    search: data.search,
  }
}

const [ownPages, skillFiles] = await Promise.all([getCollection('pages'), getCollection('skills')])
const bodies = new Map(skillFiles.map(({ id, body = '' }) => [id, body]))

export const pages: readonly PageInfo[] = [
  ...ownPages.map((entry) => infoOf(entry)),
  ...skills.map(({ name, title, description }) => ({
    address: `/docs/skills/${name}`,
    markdown: `/docs/skills/${name}.md`,
    title,
    description,
    source: `skills/${name}/SKILL.md`,
    body: bodies.get(name) ?? '',
    search: true,
  })),
]

const byAddress = new Map(pages.map((page) => [page.address, page]))

export function pageAt(address: string): PageInfo {
  const page = byAddress.get(address)
  if (page === undefined) {
    throw new Error(`There is no page at ${address}`)
  }
  return page
}
