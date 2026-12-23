import { existsSync } from 'node:fs'
import { join } from 'node:path'
import { defineConfig } from 'vitepress'
import { groupIconMdPlugin, groupIconVitePlugin } from 'vitepress-plugin-group-icons'
import llmstxt from 'vitepress-plugin-llms'
import { tabsMarkdownPlugin } from 'vitepress-plugin-tabs'
import { sitePlugins } from './markdown.ts'
import { prerenderDiagrams } from './mermaid.ts'
import { docsPlugins } from './vite-plugins.ts'
import {
  GITHUB,
  PUBLIC,
  UNBUILT,
  base,
  copyDocsPublic,
  docsPublic,
  facts,
  firstParagraph,
  intoDocs,
  isDocsPage,
  nav,
  onLinkOpen,
  repoLinksPlugin,
  rewrite,
  rewriteRepoHrefs,
  rootPageHead,
  sidebar,
  slackInvite,
} from './one-site.ts'

// ```mermaid fences become committed, pre-rendered SVGs (.vitepress/mermaid.ts); new ones render here.
await prerenderDiagrams(join(import.meta.dirname, '..'))

/** Replaces `{{ facts.<key> }}` with the generated value; an unknown key fails the build. */
const fillFacts = (text: string): string =>
  text.replaceAll(/\{\{\s*facts\.(\w+)\s*\}\}/gu, (_, key: string) => {
    if (!(key in facts)) {
      throw new Error(`Unknown fact "${key}" (see .vitepress/generated/facts.json)`)
    }
    return String(facts[key as keyof typeof facts])
  })

/** True when a root-relative URL names a file or folder in public/ (decks, slides, data), not a page. */
const isPublic = (url: string): boolean => {
  const path = url.replace(/[?#].*$/u, '')
  return path.startsWith('/') && !path.startsWith('//') && existsSync(join(PUBLIC, decodeURI(path)))
}

/** Raw HTML links get the base (and on docs pages docs/) prefixed (VitePress only rebases Markdown links). */
const rebase = (html: string, docs: boolean): string =>
  html.replaceAll(/<a\b([^>]*?)\bhref="(\/(?!\/)[^"]*)"/gu, (_, pre: string, url: string) => {
    const target = isPublic(url) && !/\btarget=/u.test(pre) ? ' target="_self"' : ''
    const path = docs && !url.startsWith('/docs/') ? `docs/${url.slice(1)}` : url.slice(1)
    return `<a${pre}href="${base}${path}"${target}`
  })

/**
 * A docs page's root-relative image sources point into the docs' public/ folder as /docs/<file>;
 * the clawbio:docs-public plugin keeps that URL (under the base) rather than bundling a copy.
 */
const rebaseImages = (html: string): string => html.replaceAll(/(<img\b[^>]*?\bsrc=")\/(?!\/|docs\/)/gu, '$1/docs/')

export default defineConfig({
  title: 'ClawBio',
  description:
    'Technical documentation, tutorials, and skill reference for ClawBio, the bioinformatics-native AI agent skill library.',
  lang: 'en-GB',
  base,
  cleanUrls: true,
  // Dark by default, with the light scheme on the toggle. The switch's instant colour change is in theme/appearance.ts.
  appearance: { initialValue: 'dark', disableTransition: false },
  lastUpdated: false,
  // Strict build: every internal page link must resolve (links into public/ are checked by the sweep).
  ignoreDeadLinks: false,
  srcExclude: UNBUILT,
  rewrites: rewrite,
  // sitemap.xml for crawlers; robots.txt and the agent-skills index are written by scripts/agent-files.mts.
  sitemap: { hostname: `https://clawbio.ai${base}` },
  head: [
    // Some root pages fold their menus behind a button only once JavaScript runs.
    ['script', {}, "document.documentElement.classList.add('js')"],
    ['link', { rel: 'icon', href: `${base}docs/assets/favicon.ico` }],
    ['link', { rel: 'icon', type: 'image/svg+xml', href: `${base}brand/rex-head.svg` }],
    ['link', { rel: 'icon', type: 'image/png', sizes: '32x32', href: `${base}docs/assets/favicon-32.png` }],
    ['meta', { name: 'theme-color', content: '#0a0a0a' }],
    ['meta', { property: 'og:type', content: 'website' }],
    ['meta', { property: 'og:site_name', content: 'ClawBio' }],
    ['meta', { name: 'twitter:card', content: 'summary_large_image' }],
  ],
  // The root pages (home/*.md: the landing page, benchmarks, definitions, a release, the decks) keep
  // the complete titles their frontmatter gives. They are docs pages with the sidebar of the section
  // that lists them (nav.ts), except the landing page and the Events page (top bar only) and the two
  // slide decks (full window, opened in a new tab), which have no sidebar.
  transformPageData(pageData) {
    if (pageData.relativePath.startsWith('docs/')) {
      pageData.description ||= firstParagraph(join(import.meta.dirname, '..', pageData.filePath))
      return
    }
    // A page's own class (cb-wide: the leaderboard's full page width) is kept beside cb-root-page.
    const own: unknown = pageData.frontmatter['pageClass']
    pageData.frontmatter['pageClass'] = typeof own === 'string' ? `cb-root-page ${own}` : 'cb-root-page'
    pageData.titleTemplate = ':title'
    pageData.frontmatter['layout'] ??= 'doc'
    // The landing page and the Events page are laid out in full-width bands (md-sections.ts).
    const bands = pageData.frontmatter['sections'] === true
    if (pageData.frontmatter['layout'] !== 'doc' || bands) {
      pageData.frontmatter['sidebar'] = false
      pageData.frontmatter['aside'] = false
      pageData.frontmatter['outline'] = false
    }
    // cb-home: a page in bands, which has no outline bar to keep room for (styles.css).
    if (bands) {
      pageData.frontmatter['pageClass'] += ' cb-home'
    }
    pageData.frontmatter['editLink'] = false
  },
  // A page in another language (`lang: es` front matter) says so on <html>; VitePress only takes the
  // site's or a locale's lang.
  transformHtml: (code, _id, { pageData }) => {
    const lang = pageData.frontmatter['lang'] as unknown
    return typeof lang === 'string' ? code.replace(/<html lang="[^"]*"/u, `<html lang="${lang}"`) : code
  },
  transformHead: ({ assets, pageData }) => rootPageHead(assets, pageData.relativePath),
  // The docs' public/ folder is served at docs/ (home/public/ is the site's own, at the root).
  buildEnd: (siteConfig) => {
    copyDocsPublic(siteConfig.outDir)
  },
  markdown: {
    config(md) {
      md.use(groupIconMdPlugin)
      md.use(tabsMarkdownPlugin)
      sitePlugins(md)
      repoLinksPlugin(md)
      // A code block without a language is plain text.
      md.core.ruler.push('clawbio_plain_code', (state) => {
        for (const token of state.tokens.filter((t) => t.type === 'fence' && t.info.trim() === '')) {
          token.info = 'text'
        }
      })
      // The root pages' headings keep their ids but get no permalink (clawbio.ai never showed one).
      md.core.ruler.after('anchor', 'clawbio_root_anchors', (state) => {
        if (isDocsPage(state.env)) {
          return
        }
        for (const token of state.tokens) {
          const kids = token.children ?? []
          const start = kids.findIndex((t) => t.type === 'link_open' && t.attrGet('class') === 'header-anchor')
          if (start !== -1) {
            const end = kids.findIndex((t, i) => i > start && t.type === 'link_close')
            kids.splice(start, end - start + 1)
          }
        }
      })
      // `{{ facts.pythonMin }}` anywhere in a page, code blocks included, becomes the value from
      // generated/facts.json (pyproject.toml, catalog.json), so pages never hand-type them.
      md.core.ruler.push('clawbio_facts', (state) => {
        for (const token of state.tokens) {
          for (const t of [token, ...(token.children ?? [])]) {
            if (t.content.includes('{{')) {
              t.content = fillFacts(t.content)
            }
          }
        }
      })
      // Decks, slides and data files live in public/. Links to them must skip the SPA router
      // and VitePress' .html -> clean-URL rewrite, so they get target="_self" (VitePress then
      // only prefixes the base). Raw HTML (cards, buttons) gets the base prefixed here too.
      // A docs page's root-relative links are written from the docs' root, so they move under docs/.
      onLinkOpen(md, (link, href, env) => {
        if (isPublic(href) && link.attrGet('target') === null) {
          link.attrSet('target', '_self')
        }
        if (isDocsPage(env)) {
          link.attrSet('href', intoDocs(href))
        }
      })
      const { image } = md.renderer.rules
      if (image) {
        md.renderer.rules['image'] = (tokens, idx, opts, env, self) => {
          const html = image(tokens, idx, opts, env, self)
          return isDocsPage(env) ? rebaseImages(html) : html
        }
      }
      for (const rule of ['html_block', 'html_inline'] as const) {
        const orig = md.renderer.rules[rule]
        if (orig) {
          md.renderer.rules[rule] = (tokens, idx, opts, env, self) => {
            const html = rebase(rewriteRepoHrefs(orig(tokens, idx, opts, env, self)), isDocsPage(env))
            return isDocsPage(env) ? rebaseImages(html) : html
          }
        }
      }
    },
  },
  vite: {
    // home/public/ is the site's public folder; the docs' public/ is copied to docs/ (buildEnd) and
    // served there in development by the clawbio:docs-public plugin.
    publicDir: 'home/public',
    // Font files stay files (the default inlines those under 4 KB into the stylesheet, as base64).
    build: { assetsInlineLimit: (file: string) => (/\.woff2?$/u.test(file) ? false : undefined) },
    // vitepress-plugin-tabs builds element ids from tab labels, so "Claude Code" yields
    // aria-controls="panel-Claude Code-…", which ARIA reads as two ids (axe aria-valid-attr-value).
    ssr: { noExternal: ['vitepress-plugin-tabs'] },
    plugins: [
      {
        name: 'clawbio:tab-ids',
        enforce: 'pre',
        transform(code, id) {
          if (!id.includes('vitepress-plugin-tabs/dist/client')) {
            return null
          }
          // oxlint-disable-next-line no-template-curly-in-string -- the replacement is JavaScript template-literal source
          return code.replaceAll(/`(tab|panel)-\$\{(tabLabel|__props\.label)\}-/gu, "`$1-${$2.replace(/\\s+/g, '-')}-")
        },
      },
      docsPublic(),
      groupIconVitePlugin(),
      ...docsPlugins(),
      llmstxt({
        domain: 'https://clawbio.ai',
        title: 'ClawBio',
        description: `Bioinformatics-native AI agent skill library with ${facts.skillCount} skills.`,
      }),
    ],
  },
  themeConfig: {
    // a11y: the 404 link's accessible name must contain its visible text (WCAG 2.5.3); the default label is 'go to home'.
    notFound: { linkLabel: 'Take me home' },
    siteTitle: 'ClawBio',
    logo: { light: '/brand/rex-ink.svg', dark: '/brand/rex-green.svg', alt: '', width: 36, height: 28 },
    // VitePress's arrow on links that open a new tab (other websites and the decks).
    externalLinkIcon: true,
    nav,
    sidebar,
    socialLinks: [{ icon: 'github', link: GITHUB }],
    // "Edit this page on GitHub", at the foot of a docs page: a page built from a repository file
    // (front matter `source`) opens that file, any other its own Markdown. The function is
    // serialised into the client bundle, so it must be self-contained.
    editLink: {
      pattern: ({ frontmatter, filePath }) =>
        `https://github.com/ClawBio/ClawBio/edit/main/${(frontmatter['source'] as string | undefined) ?? `docs/${filePath}`}`,
      text: 'Edit this page on GitHub',
    },
    search: { provider: 'local' },
    outline: { level: [2, 3] },
    footer: {
      // Same links and credit line as the clawbio.ai footer, and the Benchmarks page, which the top bar leaves out.
      message: [
        [GITHUB, 'GitHub'],
        ['https://luma.com/clawbio', 'Events Calendar'],
        [slackInvite, 'Slack'],
        [`${base}docs/`, 'Docs'],
        [`${base}benchmarks/`, 'Benchmarks'],
        [`${base}docs/research/`, 'Research'],
        [`${base}docs/contributing/`, 'Contributing'],
        [`${GITHUB}/blob/main/LICENSE`, 'MIT License'],
        ['mailto:mc@manuelcorpas.com', 'Contact'],
      ]
        // Links to other websites open a new tab, as everywhere on the site.
        .map(([href = '', text = '']) =>
          /^https?:/u.test(href)
            ? `<a href="${href}" target="_blank" rel="noopener">${text}</a>`
            : `<a href="${href}">${text}</a>`,
        )
        .join(''),
      copyright:
        'ClawBio — MIT License · Built by <a href="https://www.linkedin.com/in/manuelcorpas" target="_blank" rel="noopener">Manuel Corpas</a> and the community. Research and educational tool. Not a medical device.',
    },
  },
})
