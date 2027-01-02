import { createHash } from 'node:crypto'
import type { APIRoute, GetStaticPaths } from 'astro'
import { skillFile, skills } from '../../../../data/skills.ts'
import { BASE } from '../../../../site.ts'

const index = (): string =>
  JSON.stringify({
    $schema: 'https://schemas.agentskills.io/discovery/0.2.0/schema.json',
    skills: skills.map(({ name, description }) => ({
      name,
      type: 'skill-md',
      description,
      url: `${BASE}docs/.well-known/agent-skills/${name}/SKILL.md`,
      digest: `sha256:${createHash('sha256').update(skillFile(name)).digest('hex')}`,
    })),
  })

export const getStaticPaths: GetStaticPaths = () => [
  { params: { file: 'index.json' }, props: { body: index() } },
  ...skills.map(({ name }) => ({ params: { file: `${name}/SKILL.md` }, props: { body: skillFile(name) } })),
]

export const GET: APIRoute<{ body: string }> = ({ props }) => new Response(props.body)
