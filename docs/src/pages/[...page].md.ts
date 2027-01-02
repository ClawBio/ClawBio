import type { APIRoute, GetStaticPaths } from 'astro'
import { markdownOf, pages } from '../data/pages.ts'
import type { PageInfo } from '../data/pages.ts'

export const getStaticPaths: GetStaticPaths = () =>
  pages
    .filter(({ markdown }) => markdown !== '')
    .map((page) => ({ params: { page: page.markdown.slice(1, -'.md'.length) }, props: { ...page } }))

export const GET: APIRoute<PageInfo> = ({ props }) => new Response(markdownOf(props))
