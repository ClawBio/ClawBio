// Every image a page shows gets its intrinsic width and height at build time, so the browser
// reserves its box before the file arrives (no layout shift), plus loading="lazy" and
// decoding="async" for all but the page's first image, which may be the largest paint.
// As MDN's rari does in fix_img.rs. Sizes are read from the file's header: the image in the
// repository (relative paths, the site's public/ folder, or raw.githubusercontent.com and
// github.com/.../raw links to this repository). Images that cannot be found keep their tags.
import { existsSync, readFileSync } from 'node:fs'
import { dirname, join, normalize, relative } from 'node:path'
import type { MarkdownRenderer } from 'vitepress'

interface Size {
  width: number
  height: number
}

/** 14-bit fields of WebP headers. */
const BITS_14 = 16_384

// JPEG markers: start of image, and the start-of-frame range minus DHT, JPG and DAC.
const JPEG_START = [255, 216]
const SOF_FIRST = 192
const SOF_LAST = 207
const NOT_FRAMES = new Set([196, 200, 204])

const be16 = (b: Buffer, at: number): number => b.readUInt16BE(at)

/** JPEG: the first start-of-frame marker holds height then width. */
function jpeg(b: Buffer): Size | undefined {
  let at = 2
  while (at + 9 < b.length) {
    const marker = b[at + 1] ?? 0
    const length = be16(b, at + 2)
    const isFrame = marker >= SOF_FIRST && marker <= SOF_LAST && !NOT_FRAMES.has(marker)
    if (isFrame) {
      return { height: be16(b, at + 5), width: be16(b, at + 7) }
    }
    at += 2 + length
  }
  return undefined
}

/** WebP: lossy (VP8), lossless (VP8L) or extended (VP8X). */
function webp(b: Buffer): Size | undefined {
  const chunk = b.toString('ascii', 12, 16)
  if (chunk === 'VP8 ') {
    return { width: b.readUInt16LE(26) % BITS_14, height: b.readUInt16LE(28) % BITS_14 }
  }
  if (chunk === 'VP8L') {
    const bits = b.readUInt32LE(21)
    return { width: (bits % BITS_14) + 1, height: (Math.floor(bits / BITS_14) % BITS_14) + 1 }
  }
  if (chunk === 'VP8X') {
    return { width: b.readUIntLE(24, 3) + 1, height: b.readUIntLE(27, 3) + 1 }
  }
  return undefined
}

/** SVG: width and height in px (or unitless), else the viewBox. */
function svg(text: string): Size | undefined {
  const tag = /<svg\b[^>]*>/iu.exec(text)?.[0] ?? ''
  const attr = (name: string): number | undefined => {
    const value = new RegExp(`\\s${name}="\\s*([\\d.]+)(px)?\\s*"`, 'u').exec(tag)?.[1]
    return value === undefined ? undefined : Number(value)
  }
  const [width, height] = [attr('width'), attr('height')]
  if (width !== undefined && height !== undefined && width > 0 && height > 0) {
    return { width, height }
  }
  const box = /\sviewBox="[\d.\s-]*?\s([\d.]+)\s+([\d.]+)\s*"/u.exec(tag)
  return box ? { width: Number(box[1]), height: Number(box[2]) } : undefined
}

/** The intrinsic size of an image file from its header, or undefined for unknown formats. */
export function imageSize(b: Buffer): Size | undefined {
  if (b.toString('ascii', 1, 4) === 'PNG') {
    return { width: b.readUInt32BE(16), height: b.readUInt32BE(20) }
  }
  if (b.toString('ascii', 0, 3) === 'GIF') {
    return { width: b.readUInt16LE(6), height: b.readUInt16LE(8) }
  }
  if (b[0] === JPEG_START[0] && b[1] === JPEG_START[1]) {
    return jpeg(b)
  }
  if (b.toString('ascii', 0, 4) === 'RIFF' && b.toString('ascii', 8, 12) === 'WEBP') {
    return webp(b)
  }
  const head = b.toString('utf8', 0, 4096)
  return head.includes('<svg') ? svg(head) : undefined
}

const REPO_RAW =
  /^https:\/\/(?:raw\.githubusercontent\.com\/ClawBio\/ClawBio\/main|github\.com\/ClawBio\/ClawBio\/(?:raw|blob)\/main)\/(?<path>[^?#]+)/u

/** Where an image's file is in the repository, or undefined for other sites and missing files. */
export function imageFile(src: string, page: string, roots: { repo: string; site: string }): string | undefined {
  const raw = REPO_RAW.exec(src)?.groups?.['path']
  const clean = decodeURI(src.replace(/[?#].*$/u, ''))
  let file: string | undefined
  if (raw !== undefined) {
    file = join(roots.repo, decodeURI(raw))
  } else if (/^[a-z]+:|^\/\//iu.test(src)) {
    file = undefined
  } else if (clean.startsWith('/')) {
    file = join(roots.site, 'public', clean)
  } else {
    file = normalize(join(roots.site, dirname(page), clean))
  }
  return file !== undefined && existsSync(file) ? file : undefined
}

const sizes = new Map<string, Size | undefined>()
function sizeOf(file: string): Size | undefined {
  if (!sizes.has(file)) {
    sizes.set(file, imageSize(readFileSync(file)))
  }
  return sizes.get(file)
}

/** The attributes an image tag lacks: its size, and lazy loading after the page's first image. */
export function missingAttributes(
  has: (name: string) => boolean,
  size: Size | undefined,
  first: boolean,
): [string, string][] {
  const out: [string, string][] = []
  if (size && !has('width') && !has('height')) {
    out.push(['width', String(Math.round(size.width))], ['height', String(Math.round(size.height))])
  }
  if (!first && !has('loading')) {
    out.push(['loading', 'lazy'])
  }
  if (!has('decoding')) {
    out.push(['decoding', 'async'])
  }
  return out
}

/** Adds the attributes to every <img> of a piece of raw HTML. */
export function sizeHtmlImages(html: string, find: (src: string) => Size | undefined, isFirst: () => boolean): string {
  return html.replaceAll(/<img\b[^>]*>/giu, (tag) => {
    const src = /\ssrc="([^"]+)"/u.exec(tag)?.[1]
    const has = (name: string): boolean => new RegExp(`\\s${name}=`, 'iu').test(tag)
    const attrs = missingAttributes(has, src === undefined ? undefined : find(src), isFirst())
    const extra = attrs.map(([k, v]) => ` ${k}="${v}"`).join('')
    return tag.replace(/\s*\/?>$/u, (end) => `${extra}${end}`)
  })
}

// The source file's path in docs/ (env.relativePath is the page's URL path, under docs/ for docs pages).
const SITE = join(import.meta.dirname, '..')
const page = (env: unknown): string => {
  const { realPath, relativePath } = env as { realPath?: string; relativePath?: string }
  return realPath === undefined ? (relativePath ?? '') : relative(SITE, realPath)
}

/** Counts the page's images (in markdown-it's env); true for the first. */
const isFirst =
  (env: unknown): (() => boolean) =>
  () => {
    const e = env as { images?: number }
    e.images = (e.images ?? 0) + 1
    return e.images === 1
  }

/** markdown-it plugin: Markdown images and <img> in raw HTML. */
export function imageSizes(roots: { repo: string; site: string }): (md: MarkdownRenderer) => void {
  const find =
    (env: unknown) =>
    (src: string): Size | undefined => {
      const file = imageFile(src, page(env), roots)
      return file === undefined ? undefined : sizeOf(file)
    }
  return (md) => {
    md.core.ruler.push('clawbio_image_count', (state) => {
      ;(state.env as { images?: number }).images = 0
    })
    const { image } = md.renderer.rules
    md.renderer.rules['image'] = (tokens, idx, opts, env, self) => {
      const { [idx]: token } = tokens
      if (token) {
        const src = String(token.attrGet('src') ?? '')
        const attrs = missingAttributes((n) => token.attrGet(n) !== null, find(env)(src), isFirst(env)())
        for (const [k, v] of attrs) {
          token.attrSet(k, v)
        }
      }
      return image ? image(tokens, idx, opts, env, self) : self.renderToken(tokens, idx, opts)
    }
    for (const rule of ['html_block', 'html_inline'] as const) {
      const orig = md.renderer.rules[rule]
      md.renderer.rules[rule] = (tokens, idx, opts, env, self) => {
        const html = orig ? orig(tokens, idx, opts, env, self) : (tokens[idx]?.content ?? '')
        return html.includes('<img') ? sizeHtmlImages(html, find(env), isFirst(env)) : html
      }
    }
  }
}
