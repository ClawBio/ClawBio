// The site's one navigation, as on vite.dev: a tree of sections. The top bar (and the phone menu,
// which VitePress builds from the same items) links to each section; the sidebar of every page in a
// section shows that section, under the same name, with its groups. Every page of the site belongs to exactly one section
// (sectionOf), which also lights its top-bar entry, but the landing page (the logo's) and the Benchmarks
// page (the footer's, config.ts). tests/unit/nav.test.ts holds the tree to that.
// Links are site paths without the base: the docs under /docs/, the root pages at the root.
import type { DefaultTheme } from 'vitepress'

interface NavPage {
  readonly text: string
  readonly link: string
}
interface NavGroup {
  readonly text: string
  readonly items: readonly NavPage[]
  readonly collapsed?: boolean
}
export interface NavSection {
  readonly text: string
  readonly link: string
  /** URL folders whose every page is in this section (unless a page is listed in another section). */
  readonly folders: readonly string[]
  readonly groups: readonly NavGroup[]
}

interface Inputs {
  readonly skills: readonly { name: string; title: string; status: string }[]
  readonly skillCount: number
}

const page = (text: string, link: string): NavPage => ({ text, link })
const group = (text: string, items: [string, string][]): NavGroup => ({
  text,
  collapsed: false,
  items: items.map(([t, link]) => page(t, link)),
})

/** The navigation tree. */
export function navTree({ skills, skillCount }: Inputs): NavSection[] {
  // A skill's label is its page's title (the readable name), as on the page itself.
  const byStatus = (status: string): NavPage[] =>
    skills.filter((s) => s.status === status).map((s) => page(s.title, `/docs/skills/${s.name}`))

  return [
    {
      text: 'Docs',
      link: '/docs/',
      folders: ['/docs/'],
      groups: [
        group('Getting started', [
          ['Start here', '/docs/'],
          ['Using ClawBio', '/docs/usage'],
          ['Demo genome — The Corpasome', '/docs/demo-genome'],
        ]),
        group('Concepts', [
          ['ClawBio architecture', '/docs/architecture'],
          ['Skill lifecycle', '/docs/skill-lifecycle'],
          ['Skill action contract', '/docs/skill-action-contract'],
          ['Skill intent descriptors', '/docs/skill-intents'],
          ['Data handling: what leaves your machine', '/docs/data-handling'],
          ['Reproducibility guide', '/docs/reproducibility'],
          ['Validation and benchmarking', '/docs/benchmarking'],
          ['Reference genome -- Corpas 30x WGS', '/docs/reference-genome'],
        ]),
        group('Contributing and project', [
          ['Contributing to ClawBio', '/docs/contributing/'],
          ['Build a skill', '/docs/tutorials/build-a-skill'],
          ['Author a skill', '/docs/contributing/author-journey'],
          ['Integrate a framework', '/docs/contributing/framework-integration'],
          ['Governance', '/docs/community/governance'],
          ['Maintainers', '/docs/community/maintainers'],
          ['Security policy', '/docs/reference/security'],
          ['ClawBio brief', '/docs/clawbio-brief'],
        ]),
        group('Tutorials', [
          ['Tutorials', '/docs/tutorials/'],
          ['Try Conversational Genome', '/docs/tutorials/conversational-genome'],
          ['Ask ClawBio in your browser', '/docs/tutorials/ask-clawbio'],
          ['Try ClawBio in Google Colab', '/docs/tutorials/run-your-first-skill'],
          ['Set up an AI coding agent', '/docs/tutorials/setup'],
          ['Penguins analysis', '/docs/tutorials/penguins-analysis'],
          ['Journal club slides', '/docs/tutorials/journal-club-slides'],
          ['Single Cell Portal', '/docs/tutorials/single-cell-portal'],
          ['Context management', '/docs/tutorials/context-management'],
          ['Agent Package Manager (APM)', '/docs/tutorials/apm'],
          ['Rules and memory', '/docs/tutorials/rules'],
          ['GitHub education — Free Copilot access', '/docs/tutorials/github-education'],
          ['Building custom agents', '/docs/tutorials/making-agents'],
          ['Agents: local to production', '/docs/tutorials/agents-local-to-production'],
          ['tmux sessions', '/docs/tutorials/tmux-sessions'],
          ['Minimal Telegram adapter tutorial', '/docs/tutorial-roboterri-install'],
        ]),
        group('How-to guides', [
          ['Pointing a custom domain at an OpenClaw webchat', '/docs/custom-domain-webchat'],
          ['Conversational interfaces', '/docs/conversational-interfaces'],
          ['Packaging & distribution', '/docs/releasing'],
        ]),
        group('Deployment', [['Deployment', '/docs/deployment/']]),
        group('Reference', [
          ['SKILL.md specification', '/docs/reference/skillmd-spec'],
          ['CLI reference', '/docs/reference/cli'],
          ['MCP server (deprecated)', '/docs/reference/mcp'],
        ]),
      ],
    },
    {
      text: 'Skills',
      link: '/docs/skills/',
      folders: ['/docs/skills/'],
      groups: [
        group('Skills', [[`Skill Library (${skillCount})`, '/docs/skills/']]),
        { text: 'Core', items: byStatus('mvp') },
        { text: 'Extended', collapsed: true, items: byStatus('planned') },
      ],
    },
    {
      text: 'Events',
      link: '/events/',
      // One page. The two workshop decks (full window, no sidebar) are reached from it.
      folders: ['/events/', '/workshop-slides/', '/workshop-gwas-slides/'],
      groups: [group('All events', [['Build agentic bioinformatics with us', '/events/']])],
    },
    {
      text: 'Community',
      link: '/docs/community/',
      folders: ['/docs/community/', '/docs/research/'],
      groups: [
        group('Community', [
          ['Community', '/docs/community/'],
          ['Contributors', '/docs/community/contributors'],
          ['Genomics skills, in your editor. No bridge required', '/releases/v0.7.0/'],
          ['Related projects', '/docs/community/related-projects'],
        ]),
        group('Research', [
          ['Research projects', '/docs/research/'],
          ['Agentic genomics', '/definitions/'],
          ['Authored skills in agentic pharmacogenomics', '/docs/research/agentic-pgx-benchmark'],
        ]),
      ],
    },
  ]
}

/** A site path as VitePress' isActive sees it: no .html or .md, no index. */
export const normal = (path: string): string =>
  path
    .replace(/[?#].*$/u, '')
    .replace(/(?:index)?\.(?:html|md)$/u, '')
    .replace(/\/index$/u, '/')

/** The section a page (site path, no base) belongs to: the one listing it, else the one holding its folder. */
export function sectionOf(tree: readonly NavSection[], path: string): NavSection | undefined {
  const p = normal(path)
  const listed = tree.find((s) => s.groups.some((g) => g.items.some((i) => normal(i.link) === p)))
  if (listed) {
    return listed
  }
  return tree
    .flatMap((s) => s.folders.map((f) => [f, s] as const))
    .filter(([f]) => p.startsWith(f))
    .toSorted(([a], [b]) => b.length - a.length)[0]?.[1]
}

const escape = (s: string): string => s.replaceAll(/[.*+?^${}()|[\]\\]/gu, String.raw`\$&`)

/**
 * The regex that lights a section's top-bar entry: its folders, except pages other sections list
 * there and folders of theirs inside, plus the pages it lists outside its folders or in those.
 */
function activeMatch(tree: readonly NavSection[], section: NavSection): string {
  const inOwn = (p: string): boolean => section.folders.some((f) => p.startsWith(f))
  // A folder of another section inside one of this section's (/docs/skills/ in /docs/).
  const inner = tree.filter((s) => s !== section).flatMap((s) => s.folders.filter((f) => inOwn(f)))
  const links = (sections: readonly NavSection[]): string[] =>
    sections.flatMap((s) => s.groups.flatMap((g) => g.items.map((i) => normal(i.link))))
  const own = [...new Set(links([section]).filter((p) => !inOwn(p) || inner.some((f) => p.startsWith(f))))].map((p) =>
    escape(p),
  )
  const others = [...new Set(links(tree.filter((s) => s !== section)).filter((p) => inOwn(p)))].map((p) => escape(p))
  const folders = section.folders.map((f) => escape(f))
  const not = [...others.map((p) => `${p}$`), ...inner.map((f) => escape(f))]
  const branches = [
    ...(own.length > 0 ? [`(?:${own.join('|')})$`] : []),
    ...(folders.length > 0 ? [`${not.length > 0 ? `(?!${not.join('|')})` : ''}(?:${folders.join('|')})`] : []),
  ]
  return `^(?:${branches.join('|')})`
}

/** The top bar (and phone menu): a link to each section. */
export function topBar(tree: readonly NavSection[]): DefaultTheme.NavItemWithLink[] {
  return tree.map((s) => ({ text: s.text, link: s.link, activeMatch: activeMatch(tree, s) }))
}

/**
 * The sidebar: each section, under its top-bar name, for every docs page in it (by folder, and by
 * page for a page listed in a folder another section holds). Root pages show no sidebar.
 */
export function sideBar(tree: readonly NavSection[]): DefaultTheme.SidebarMulti {
  const bySection = new Map(
    tree.map((s) => [
      s,
      [
        {
          text: s.text,
          // A group of one page by its own name is that page's link.
          items: s.groups.map((g) =>
            g.items.length === 1 && g.items[0]?.text === g.text
              ? { text: g.text, link: g.items[0].link }
              : {
                  text: g.text,
                  collapsed: g.collapsed ?? false,
                  items: g.items.map((i) => ({ text: i.text, link: i.link })),
                },
          ),
        },
      ] satisfies DefaultTheme.SidebarItem[],
    ]),
  )
  // VitePress takes the matching key with the most path segments, and the first of equals: longer
  // keys go first, so a page another section lists wins over the folder (or folder page) it sits in.
  // Root pages (outside /docs/) show no sidebar, so need no key.
  const folders = tree.flatMap((s) => s.folders.filter((f) => f.startsWith('/docs/')).map((f) => [f, s] as const))
  /** The section whose folder holds a path (the longest folder that starts it). */
  const byFolder = (path: string): NavSection | undefined =>
    folders.filter(([f]) => path.startsWith(f)).toSorted(([a], [b]) => b.length - a.length)[0]?.[1]
  // A page needs a key of its own only when its folder is another section's (or no section's):
  // VitePress writes the whole sidebar once per key into every page's site data.
  const pages = tree.flatMap((s) =>
    s.groups.flatMap((g) =>
      g.items
        .filter((i) => i.link.startsWith('/docs/') && byFolder(i.link) !== s)
        // A folder's own page (/docs/community/) in another section than the folder: its file's name, so
        // the key is not the folder's.
        .map((i) => [folders.some(([f]) => f === i.link) ? `${i.link}index` : i.link, s] as const),
    ),
  )
  const out: DefaultTheme.SidebarMulti = {}
  for (const [key, s] of [...pages, ...folders].toSorted(([a], [b]) => b.length - a.length)) {
    out[key] ??= bySection.get(s) ?? []
  }
  return out
}
