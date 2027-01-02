import type { APIRoute, GetStaticPaths } from 'astro'
import { moved, redirectPage } from '../redirects.ts'
import { BASE } from '../site.ts'

function fileWithoutExtension(address: string): string {
  const path = address.replaceAll(/^\/|\/$/gu, '')
  return path.endsWith('.html') ? path.replace(/\.html$/u, '') : `${path}/index`
}

export const getStaticPaths: GetStaticPaths = () =>
  Object.entries(moved).map(([from, to]) => ({
    params: { moved: fileWithoutExtension(from) },
    props: { to: to.startsWith('/') ? BASE + to.slice(1) : to },
  }))

export const GET: APIRoute<{ to: string }> = ({ props }) => new Response(redirectPage(props.to))
