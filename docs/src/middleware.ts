import { defineMiddleware } from 'astro:middleware'

const ISLAND_STYLE_IN_BODY = /<style>astro-island,[^<]*<\/style>/u
const SELF_CLOSED_TAG = /(<(?:hr|img|input|source|track)\b(?:[^>"]|"[^"]*")*)\/>/gu

const STYLESHEET = /<link rel="stylesheet" (href="[^"]+")>/gu
const FONT = '<link as="font"'

const preloadStylesBeforeFonts = (html: string): string =>
  html.replace(
    FONT,
    [...html.matchAll(STYLESHEET)].map(([, href]) => `<link as="style" ${href} rel="preload">`).join('') + FONT,
  )

const toValidHtml = (html: string): string => html.replace(ISLAND_STYLE_IN_BODY, '').replaceAll(SELF_CLOSED_TAG, '$1>')

export const onRequest = defineMiddleware(async (_context, render) => {
  const response = await render()
  if (response.headers.get('content-type')?.startsWith('text/html') !== true) {
    return response
  }
  const html = await response.text()
  return new Response(preloadStylesBeforeFonts(toValidHtml(html)), response)
})
