import type { Card } from '../components/shared/cards.ts'
import { formatCount } from '../components/shared/numbers.ts'
import { bench, benchDate, benchRows, counts, passing } from './site-facts.ts'
import { skills, towers } from './skills.ts'

const verdict = bench.overall === 'FAIL' ? ` The suite currently reports an overall FAIL.` : ''

export const openCards = [
  {
    title: 'Local-first by default',
    text: 'Your genome is analysed on your machine. Skills that transmit data to external services are clearly labelled and run only when you invoke them.',
    art: 'lock',
    size: 'big',
  },
  { title: 'Open-source, free, community-driven', text: '', word: 'MIT' },
  { title: 'Modular', text: 'Each skill is a self-contained directory.', art: 'folder' },
  {
    title: `${String(passing.pass)} of ${String(passing.total)} public tests pass`,
    text: `${benchDate}, ${String(benchRows)} of ${counts.skills} skills.${verdict}`,
    tests: passing,
    size: 'wide',
    links: [{ text: 'View leaderboard', href: '/benchmarks/' }],
  },
  {
    title: 'Built on OpenClaw',
    text: 'The bioinformatics catalogue any OpenClaw-compatible agent can call.',
    art: 'claw',
  },
  { title: 'Equity-aware', text: 'Built-in support for underrepresented populations.', art: 'crowd' },
  {
    title: 'Claude Code plugin',
    text: 'Install with two commands.',
    code: ['/plugin marketplace add ClawBio/ClawBio', '/plugin install clawbio'],
    size: 'wide',
  },
] satisfies Card[]
const shown = [
  {
    title: 'PharmGx Reporter',
    text: 'Pharmacogenomic report from 23andMe or AncestryDNA data.',
    art: 'pill',
    link: '/docs/skills/pharmgx-reporter',
  },
  {
    title: 'NutriGx Advisor',
    text: 'Personalised nutrition report from consumer genetic data.',
    art: 'flask',
    link: '/docs/skills/nutrigx',
  },
  {
    title: 'GWAS Lookup',
    text: 'Federated variant lookup across 8 genomic databases.',
    art: 'peaks',
    link: '/docs/skills/gwas-lookup',
  },
  {
    title: 'GWAS polygenic risk',
    text: 'Polygenic risk scores from the PGS Catalog across 6 traits.',
    art: 'dna',
    link: '/docs/skills/gwas-prs',
  },
  {
    title: 'Equity Scorer',
    text: 'Diversity and equity metrics from VCF or ancestry data.',
    art: 'crowd',
    link: '/docs/skills/equity-scorer',
  },
] satisfies Card[]
export const showcase = [
  ...shown,
  {
    title: `${formatCount(skills.length - shown.length)} more skills`,
    text: 'Search the full catalogue by name or theme.',
    art: 'grid',
    link: '/docs/skills/',
  },
] satisfies Card[]
export const library = `${counts.skills} skills in ${String(towers.length)} themes: ${towers.map((t) => `${t.name} ${String(t.skills)}`).join(', ')}.`
