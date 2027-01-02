import { execFileSync } from 'node:child_process'
import { existsSync, readFileSync } from 'node:fs'
import { join } from 'node:path'
import { describe, expect, it } from 'vitest'
import { REPO } from '../../src/site.ts'

const COMMAND = /python3? (skills\/[^\s`]+\.py)([^\n`]*)/gu
const CLAWBIO = /^\s*(?:!|\$ |uv run |python3? )*clawbio(?:\.py)? ([a-z][\w-]*)(?: ([^\s-]\S*))?/gmu
const EXAMPLE_NAME = /^(?:<|\.|$)/u
const EXAMPLE = /\/(?:my-|<)/u
const files = execFileSync('git', ['ls-files', '--', 'docs/*.md', 'docs/*.mdx'], {
  cwd: REPO,
  encoding: 'utf8',
})
  .trim()
  .split('\n')

function problemsOf(script: string, rest: string): string[] {
  if (!existsSync(join(REPO, script))) {
    return [`${script} does not exist`]
  }
  const code = readFileSync(join(REPO, script), 'utf8')
  const options = [...rest.matchAll(/\s(--[a-z][\w-]*)/gu)].map(([, option = '']) => option)
  const inputs = [...rest.matchAll(/\s((?:skills|examples)\/[^\s\]]+)/gu)].map(([, input = '']) => input)
  return [
    options.filter((option) => !code.includes(`"${option}"`)).map((option) => `${script} has no ${option}`),
    inputs.filter((input) => !existsSync(join(REPO, input))).map((input) => `${input} does not exist`),
  ].flat()
}

const cli = readFileSync(join(REPO, 'clawbio/cli.py'), 'utf8')
const ONLY_IN_0_7 = 'mcp'
const subcommands = new Set([ONLY_IN_0_7, ...[...cli.matchAll(/sub\.add_parser\("(\w+)"/gu)].map(([, name]) => name)])
const { skills } = JSON.parse(readFileSync(join(REPO, 'skills/catalog.json'), 'utf8')) as {
  skills: { name: string; cli_alias: string | null }[]
}
const skillNames = new Set(skills.flatMap(({ name, cli_alias: alias }) => [name, alias]))

function problemsOfClawbio(subcommand: string, skill: string): string[] {
  if (!subcommands.has(subcommand)) {
    return [`there is no clawbio ${subcommand}`]
  }
  return subcommand === 'run' && !EXAMPLE_NAME.test(skill) && !skillNames.has(skill)
    ? [`there is no skill ${skill}`]
    : []
}

describe('the commands in the docs', () => {
  it.each(files)('name scripts, options and input files that exist: %s', (file) => {
    const text = readFileSync(join(REPO, file), 'utf8').replaceAll('\\\n', ' ')
    const commands = [...text.matchAll(COMMAND)].filter(([, script = '']) => !EXAMPLE.test(script))

    expect(commands.flatMap(([, script = '', rest = '']) => problemsOf(script, rest))).toStrictEqual([])
  })

  it.each(files)('name parts of the clawbio command that exist: %s', (file) => {
    const text = readFileSync(join(REPO, file), 'utf8')
    const codeBlocks = text.match(/^ *```[\s\S]*?^ *```/gmu) ?? []
    const codeInSentences = [...text.matchAll(/(?<!`)`([^`\n]+)`(?!`)/gu)].map(([, code]) => code)
    const commands = [...[...codeBlocks, ...codeInSentences].join('\n').matchAll(CLAWBIO)]

    expect(commands.flatMap(([, subcommand = '', skill = '']) => problemsOfClawbio(subcommand, skill))).toStrictEqual(
      [],
    )
  })
})
