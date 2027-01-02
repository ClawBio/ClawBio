import { execFileSync } from 'node:child_process'
import { globSync, readFileSync } from 'node:fs'
import { describe, expect, it } from 'vitest'
import config from '../../panda.config.ts'

const read = (path: string): string => readFileSync(path, 'utf8')
const wordsIn = (text: string): Set<string> => new Set(text.match(/[\w-]+/gu))

const files = globSync('src/**/*.{ts,vue,astro}').map((path) => ({ path, code: read(path) }))
const source = files.map(({ code }) => code).join('\n')
const MADE_FROM_A_NAME_IN_A_PAGE = /^(group|line|task-list)-/u

describe('every style that is written is used', () => {
  it('colours, sizes and the other names in tokens.ts', () => {
    const unused = execFileSync('node_modules/.bin/panda', ['analyze', '--unused', '--scope', 'tokens'], {
      encoding: 'utf8',
    }).match(/\S+/gu)
    const isLengthInUse = (name: string): boolean =>
      /^(sizes|spacing)\./u.test(name) &&
      !['sizes', 'spacing'].every((category) => unused?.includes(name.replace(/^\w+/u, category)))

    expect(unused?.filter((name) => !isLengthInUse(name))).toStrictEqual([])
  })

  it('conditions in panda.config.ts', () => {
    const conditions = Object.keys(config.conditions.extend)
    const words = wordsIn(source)

    expect(conditions.length).toBeGreaterThan(0)
    expect(conditions.filter((name) => !words.has(`_${name}`))).toStrictEqual([])
  })

  it('values of a property in panda.config.ts', () => {
    const code = `${source}\n${read('panda.config.ts').split('conditions: {')[0] ?? ''}`
    const unused = Object.entries(config.utilities.extend).flatMap(([property, options]) => {
      const uses = code.match(new RegExp(`\\b${property}: (\\{[^}]*|[^,\\n]*)`, 'gu'))?.join('\n') ?? ''
      const names = options.values instanceof Array ? options.values : Object.keys(options.values ?? {})
      return names.filter((name) => !uses.includes(`'${name}'`)).map((name) => `${property}: ${name}`)
    })

    expect(unused).toStrictEqual([])
  })

  it('classes in the styles that pages share', () => {
    const isShared = ({ path }: { path: string }): boolean => path.startsWith('src/styles/')
    const selectors = files.filter(isShared).flatMap(({ code }) => code.match(/^ +(['"]).+\1:/gmu) ?? [])
    const classes = new Set(selectors.flatMap((selector) => selector.match(/(?<=\.)[a-z][\w-]*/giu) ?? []))
    const components = files.filter((file) => !isShared(file)).map(({ code }) => code)
    const pages = globSync('**/*.{md,mdx}', { exclude: ['node_modules/**'] }).map(read)
    const blocks = pages.join('\n').match(/(?<=^:{3,})\w+/gmu) ?? []
    const words = new Set([...wordsIn([...components, ...pages].join('\n')), ...blocks.map((name) => `cb-${name}`)])

    expect(classes.size).toBeGreaterThan(0)
    expect([...classes].filter((name) => !words.has(name) && !MADE_FROM_A_NAME_IN_A_PAGE.test(name))).toStrictEqual([])
  })

  it('styles of a component', () => {
    const unused = files.flatMap(({ path, code }) =>
      [...code.matchAll(/^const (?<object>\w+) = \{\n(?<body>[\s\S]*?)^\}/gmu)]
        .map(({ groups }) => ({ object: groups?.['object'] ?? '', body: groups?.['body'] ?? '' }))
        .filter(({ object, body }) => /\bcss(\.raw)?\(/u.test(body) && !code.includes(`${object}[`))
        .flatMap(({ object, body }) => (body.match(/^ {2}\w+(?=:)/gmu) ?? []).map((name) => `${object}.${name.trim()}`))
        .filter((name) => !new RegExp(`\\b${name}\\b`, 'u').test(code))
        .map((name) => `${path} ${name}`),
    )

    expect(unused).toStrictEqual([])
  })
})
