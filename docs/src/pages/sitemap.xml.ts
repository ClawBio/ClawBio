import type { APIRoute } from 'astro'
import { pages } from '../data/pages.ts'
import { SITE } from '../site.ts'

const urls = pages.filter(({ search }) => search).map(({ address }) => `<url><loc>${SITE}${address}</loc></url>`)

export const GET: APIRoute = () =>
  new Response(
    `<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n${urls.join('\n')}\n</urlset>\n`,
  )
