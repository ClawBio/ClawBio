// Build-time image sizes and lazy loading (.vitepress/md-images.ts).
import { readFileSync } from 'node:fs'
import { describe, expect, it } from 'vitest'
import { createMarkdownRenderer } from 'vitepress'
import { imageFile, imageSize, imageSizes, missingAttributes, sizeHtmlImages } from '../../.vitepress/md-images.ts'

const ROOTS = { repo: '..', site: '.' }
const none = (): boolean => false

/** A buffer from bytes written at offsets, the rest zero. */
function bytes(length: number, parts: [number, number[] | string][]): Buffer {
  const b = Buffer.alloc(length)
  for (const [at, data] of parts) {
    if (typeof data === 'string') {
      b.write(data, at, 'ascii')
    } else {
      b.set(data, at)
    }
  }
  return b
}

describe('imageSize', () => {
  it('reads PNG, GIF, JPEG, WebP and SVG headers', () => {
    expect(imageSize(readFileSync('../img/AttwoodTerri.jpeg'))).toStrictEqual({ width: 688, height: 696 })

    const png = bytes(24, [[1, 'PNG']])
    png.writeUInt32BE(640, 16)
    png.writeUInt32BE(480, 20)

    expect(imageSize(png)).toStrictEqual({ width: 640, height: 480 })
    expect(
      imageSize(
        bytes(10, [
          [0, 'GIF'],
          [6, [16, 0, 8, 0]],
        ]),
      ),
    ).toStrictEqual({ width: 16, height: 8 })

    const riff = (chunk: string, at: number, data: number[]): Buffer =>
      bytes(32, [
        [0, 'RIFF'],
        [8, 'WEBP'],
        [12, chunk],
        [at, data],
      ])

    expect(imageSize(riff('VP8 ', 26, [100, 0, 50, 0]))).toStrictEqual({ width: 100, height: 50 })
    expect(imageSize(riff('VP8L', 21, [99, 64, 12, 0]))).toStrictEqual({ width: 100, height: 50 })
    expect(imageSize(riff('VP8X', 24, [9, 0, 0, 4, 0, 0]))).toStrictEqual({ width: 10, height: 5 })
    expect(imageSize(riff('ALPH', 0, []))).toBeUndefined()
    expect(imageSize(Buffer.from('<svg width="20px" height="10" viewBox="0 0 2 1">'))).toStrictEqual({
      width: 20,
      height: 10,
    })
    expect(imageSize(Buffer.from('<svg viewBox="0 0 30 15">'))).toStrictEqual({ width: 30, height: 15 })
    expect(imageSize(Buffer.from('<svg width="100%">'))).toBeUndefined()
    expect(imageSize(Buffer.from('plain text'))).toBeUndefined()
    expect(imageSize(bytes(12, [[0, [255, 216, 255, 217]]]))).toBeUndefined()
  })
})

describe('imageFile', () => {
  it('finds repository, public and page-relative files and skips other sites', () => {
    expect(
      imageFile('https://raw.githubusercontent.com/ClawBio/ClawBio/main/img/clawbio-logo.jpeg', 'a.md', ROOTS),
    ).toBe('../img/clawbio-logo.jpeg')
    expect(imageFile('/no-such-image.png', 'a.md', ROOTS)).toBeUndefined()
    expect(imageFile('../../img/clawbio-logo.jpeg?v=1', 'guide/a.md', ROOTS)).toBe('../img/clawbio-logo.jpeg')
    expect(imageFile('https://img.shields.io/badge/x.svg', 'a.md', ROOTS)).toBeUndefined()
  })
})

describe('missingAttributes', () => {
  it('adds the size only when neither is set, and lazy loading after the first image', () => {
    expect(missingAttributes(none, { width: 1.4, height: 2 }, true)).toStrictEqual([
      ['width', '1'],
      ['height', '2'],
      ['decoding', 'async'],
    ])
    expect(missingAttributes((n) => n !== 'width', { width: 1, height: 2 }, false)).toStrictEqual([])
    expect(missingAttributes(none, undefined, false)).toStrictEqual([
      ['loading', 'lazy'],
      ['decoding', 'async'],
    ])
  })
})

describe('sizeHtmlImages', () => {
  it('rewrites every <img> of a piece of HTML', () => {
    let n = 0
    const first = (): boolean => (n += 1) === 1
    const html = sizeHtmlImages(
      '<p><img src="a.png" alt="a"><img alt="b" loading="eager" /></p>',
      () => ({ width: 3, height: 4 }),
      first,
    )

    expect(html).toBe(
      '<p><img src="a.png" alt="a" width="3" height="4" decoding="async"><img alt="b" loading="eager" decoding="async" /></p>',
    )
  })
})

describe('imageSizes', () => {
  it('sizes Markdown images and raw HTML images of a page', async () => {
    expect.hasAssertions()

    const md = await createMarkdownRenderer('.')
    md.use(imageSizes(ROOTS))
    const html = md.render(
      '![logo](https://raw.githubusercontent.com/ClawBio/ClawBio/main/img/AttwoodTerri.jpeg)\n\n<img src="x.png" alt="x">\n',
      { relativePath: 'index.md' },
    )

    expect(html).toContain('width="688" height="696" decoding="async"')
    expect(html).toContain('<img src="x.png" alt="x" loading="lazy" decoding="async">')
  })
})
