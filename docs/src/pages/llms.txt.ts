import type { APIRoute } from 'astro'
import { pageAt, pages } from '../data/pages.ts'
import type { PageInfo } from '../data/pages.ts'
import { skills } from '../data/skills.ts'
import { sections } from '../nav.ts'
import { SITE } from '../site.ts'

const inNav = new Set(sections.flatMap(({ groups }) => groups.flatMap((group) => group.pages)))
const others = pages.filter(({ address, search }) => search && address !== '/' && !inNav.has(address))
const list = (listed: readonly PageInfo[]): string =>
  listed
    .map(({ title, address, markdown, description }) => `- [${title}](${SITE}${markdown || address}): ${description}`)
    .join('\n')

const part = ({ text, pages: addresses }: (typeof sections)[number]['groups'][number]): string =>
  `#### ${text}\n\n${list(addresses.map((address) => pageAt(address)))}`

export const GET: APIRoute = () =>
  new Response(
    `${[
      '# ClawBio',
      `> Bioinformatics-native AI agent skill library with ${skills.length} skills.`,
      '## Table of Contents',
      ...sections.flatMap(({ text, groups }) => [`### ${text}`, groups.map((group) => part(group)).join('\n\n')]),
      '### Other',
      list(others),
    ].join('\n\n')}\n`,
  )
