import { existsSync, readFileSync, realpathSync } from 'node:fs'
import { join, matchesGlob, posix, relative } from 'node:path'
import process from 'node:process'

export const GITHUB = 'https://github.com/ClawBio/ClawBio'
export const SITE = 'https://clawbio.ai'
export const BASE = (process.env['SITE_BASE'] ?? '/').replace(/\/?$/u, '/')

export const DOCS = process.cwd()
export const REPO = join(DOCS, '..')

export function readFromRepository(file: string): string {
  const path = realpathSync(join(REPO, file))
  if (relative(REPO, path).startsWith('..')) {
    throw new Error(`${file} is not in this repository`)
  }
  return readFileSync(path, 'utf8')
}

export const PAGES = [
  '**/*.{md,mdx}',
  '!{README,genomebook,skill-highlights,atlas-benchmark-preflight}.md',
  '!{checks,node_modules,public,src,talks}/**',
]

export const pathOf = (file: string): string =>
  (file.startsWith('home/') ? file.slice('home/'.length) : `docs/${file.toLowerCase()}`).replace(/\.mdx?$/u, '')

export const addressOf = (path: string): string => `/${path.replace(/(?:^|(?<=\/))index$/u, '')}`

const SHOWN: Record<string, string> = {
  'README.md': '/docs/',
  skills: '/docs/skills/',
  'CONTRIBUTING.md': '/docs/contributing/',
  'SECURITY.md': '/docs/reference/security',
  'GOVERNANCE.md': '/docs/community/governance',
  'MAINTAINERS.md': '/docs/community/maintainers',
}

const isPage = (file: string): boolean =>
  existsSync(join(DOCS, file)) && PAGES.slice(1).every((glob) => !matchesGlob(file, glob.slice(1)))

function skillPage(name: string): string | undefined {
  return existsSync(join(REPO, 'skills', name, 'SKILL.md')) ? `/docs/skills/${name}` : undefined
}

function docsPage(path: string): string | undefined {
  const name = path.replace(/\.md$/u, '')
  const candidates = [path, `${name}.md`, `${name}.mdx`, posix.join(name, 'index.md'), posix.join(name, 'index.mdx')]
  const file = candidates.find((candidate) => /\.mdx?$/u.test(candidate) && isPage(candidate))
  return file === undefined ? undefined : addressOf(pathOf(file))
}

export function pageOf(path: string): string | undefined {
  const skill = /^skills\/([^/]+)(?:\/SKILL\.md)?$/u.exec(path)?.[1]
  if (skill !== undefined) {
    return skillPage(skill)
  }
  const isInDocs = path === 'docs' || path.startsWith('docs/')
  return isInDocs ? docsPage(path.slice('docs/'.length)) : SHOWN[path]
}
