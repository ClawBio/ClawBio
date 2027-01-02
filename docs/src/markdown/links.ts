import { existsSync, readFileSync } from 'node:fs'
import { join, posix } from 'node:path'
import { imageMetadata } from 'astro/assets/utils'
import { defineHastPlugin } from 'satteri'
import type { HastFilteredVisitor, HastNode, HastPluginDefinition } from 'satteri'
import { NEW_TAB, isNewTab } from '../components/shared/links.ts'
import { moved } from '../redirects.ts'
import { BASE, DOCS, GITHUB, REPO, pageOf } from '../site.ts'
import { fileOf, span } from './nodes.ts'

const REPO_FILE = /^https:\/\/github\.com\/ClawBio\/ClawBio\/(?:blob|tree|edit|raw)\/[^/]+\/([^?#]*)[^#]*(#(?!L\d).*)?/u
const SLIDE_DECKS = 'https://docs.clawbio.ai/presentations/'
const OWN_SITE = /^https:\/\/(?:www\.)?(docs\.)?clawbio\.ai(\/[^?#]*)?([?#].*)?$/u

function resolve(href: string, file: string): string {
  const [, repoPath, repoHash = ''] = REPO_FILE.exec(href) ?? []
  if (repoPath !== undefined) {
    const page = pageOf(decodeURI(repoPath).replace(/\/$/u, ''))
    return page === undefined ? href : page + repoHash
  }
  const own = href.startsWith(SLIDE_DECKS) ? null : OWN_SITE.exec(href)
  if (own) {
    const [, docs, path = '/', rest = ''] = own
    const address = docs === undefined ? path : `/docs${path}`
    return (moved[address] ?? address) + rest
  }
  if (/^(?:https?:|mailto:|tel:|[#/])/iu.test(href)) {
    return href
  }
  if (/^[a-z][a-z\d+.-]*:/iu.test(href)) {
    return ''
  }
  const [path = '', hash = ''] = href.split(/(?=[?#])/u, 2)
  const target = posix.join(posix.dirname(file), decodeURI(path)).replace(/\/$/u, '')
  const page = pageOf(target)
  if (page !== undefined) {
    return page + hash
  }
  if (existsSync(join(REPO, target))) {
    return `${GITHUB}/blob/main/${target}${hash}`
  }
  if (file.startsWith('docs/')) {
    throw new Error(`${file} links to ${href}, which does not exist`)
  }
  return ''
}

const RAW_FILE =
  /^https:\/\/(?:raw\.githubusercontent\.com\/ClawBio\/ClawBio|github\.com\/ClawBio\/ClawBio\/(?:raw|blob))\/main\/([^?#]+)/u
async function sizeOf(src: string): Promise<{ width: number; height: number } | undefined> {
  const raw = RAW_FILE.exec(src)?.[1]
  const file = raw === undefined ? join(DOCS, 'public', src) : join(REPO, raw)
  if (raw === undefined && !src.startsWith('/')) {
    return undefined
  }
  const { width, height } = await imageMetadata(new Uint8Array(readFileSync(file)), file)
  return { width, height }
}

const HEADING_LINK = /(?<=#)[^=]+$/u

export const headingId = (words: string): string =>
  words
    .normalize('NFKD')
    .replaceAll(/[\u0300-\u036F]/gu, '')
    .replaceAll(/[\s~`!@#$%^&*()\-_+=[\]{}|\\;:"'“”‘’<>,.?/]+/gu, '-')
    .replaceAll(/^-|-$/gu, '')
    .replace(/^\d/u, '_$&')
    .toLowerCase()

export const elementsOf = (): HastPluginDefinition => {
  let mayBeOnFirstScreen = true
  const ids = new Set<string>()
  const element: HastFilteredVisitor<Extract<HastNode, { type: 'element' }>>[] = [
    {
      filter: ['a'],
      visit(node, ctx) {
        const { href } = node.properties
        if (typeof href !== 'string') {
          return
        }
        const link = resolve(href, fileOf(ctx.fileURL))
        const to = /^[#/]/u.test(link) ? link.replace(HEADING_LINK, headingId) : link
        ctx.setProperty(node, 'href', to.startsWith('/') ? BASE + to.slice(1) : to || null)
        if (isNewTab(to)) {
          ctx.setProperty(node, 'target', '_blank')
          ctx.setProperty(node, 'rel', 'noopener')
          ctx.appendChild(node, span('visually-hidden', NEW_TAB))
        }
      },
    },
    {
      filter: ['img'],
      async visit(node, ctx) {
        const { src, width } = node.properties
        const loading = mayBeOnFirstScreen ? {} : { loading: 'lazy' }
        mayBeOnFirstScreen = false
        if (typeof src !== 'string') {
          return
        }
        const url = src.startsWith('/') ? BASE + src.slice(1) : src
        const size = width === undefined ? await sizeOf(src) : {}
        for (const [name, value] of Object.entries({ src: url, ...size, ...loading, decoding: 'async' })) {
          ctx.setProperty(node, name, value)
        }
      },
    },
    {
      filter: ['input'],
      visit(node, ctx) {
        if (node.properties.type === 'checkbox') {
          ctx.setProperty(node, 'aria-label', ctx.textContent(ctx.parent(node)).trim())
          ctx.setProperty(node, 'class', 'task-list-item-checkbox')
        }
      },
    },
    {
      filter: ['h1', 'h2', 'h3', 'h4', 'h5', 'h6'],
      visit(node, ctx) {
        mayBeOnFirstScreen &&= node.tagName === 'h1'
        const first = node.properties.id ?? headingId(ctx.textContent(node))
        let id = first
        for (let i = 1; ids.has(id); i += 1) {
          id = `${first}-${i}`
        }
        ids.add(id)
        ctx.setProperty(node, 'id', id)
        ctx.setProperty(node, 'tabindex', '-1')
        if (/[1-4]/u.test(node.tagName) && !fileOf(ctx.fileURL).startsWith('docs/home/')) {
          const name = `Permalink to “${ctx.textContent(node)}”`
          ctx.appendChild(node, { type: 'text', value: ' ' })
          ctx.appendChild(node, {
            type: 'element',
            tagName: 'a',
            properties: {
              class: 'header-anchor',
              href: `#${id}`,
              'aria-label': name,
              'data-pagefind-ignore': 'all',
            },
            children: [{ type: 'text', value: '\u200B' }],
          })
        }
      },
    },
  ]
  return defineHastPlugin({ name: 'links-and-pictures', element })
}
