import { relative } from 'node:path'
import { fileURLToPath } from 'node:url'
import type { HastContent, MdastContent } from 'satteri'
import { REPO } from '../site.ts'

export type Attributes = Record<string, string | boolean | null | undefined>

export const fileOf = (url: URL | undefined): string => (url ? relative(REPO, fileURLToPath(url)) : '')

export const text = (value: string): MdastContent => ({ type: 'text', value })
export const element = (hName: string, hProperties: Attributes, children: readonly unknown[]): MdastContent =>
  ({ type: 'paragraph', data: { hName, hProperties }, children: [...children] }) as MdastContent

export const span = (className: string, value: string): HastContent => ({
  type: 'element',
  tagName: 'span',
  properties: { class: className },
  children: [{ type: 'text', value }],
})
