// Mermaid diagrams, pre-rendered to static SVG so no Mermaid JavaScript ships to readers.
//
// A ```mermaid fence in any page (docs/architecture.md, for one) becomes an inline <svg> plus a
// <details> holding the diagram source. The SVG keeps Mermaid's accTitle/accDescr as <title>/<desc>,
// and every colour is a var(--cb-*) design token, so it follows the light/dark toggle.
//
// Rendered SVGs are committed in .vitepress/diagrams/<hash>.svg, keyed by the diagram source, so a
// normal build needs no browser. When a diagram is new or edited, the build renders it once with
// Chromium (Playwright's, CHROME_PATH or /opt/pw-browsers/chromium) and Mermaid from the npm
// registry (`npm pack`, integrity-checked by npm); commit the new file. Unused SVGs are deleted.
import { execFileSync } from 'node:child_process'
import { createHash } from 'node:crypto'
import { existsSync, mkdirSync, mkdtempSync, readFileSync, readdirSync, rmSync, writeFileSync } from 'node:fs'
import { tmpdir } from 'node:os'
import { join } from 'node:path'
import type { MarkdownRenderer } from 'vitepress'

const MERMAID_VERSION = '11.17.2'
/** Bump when the post-processing below changes, so every diagram is rendered again. */
const RENDER_REVISION = 4
const DIR = join(import.meta.dirname, 'diagrams')
const FENCE = /^(`{3,}|~{3,})mermaid[ \t]*\n([\s\S]*?)\n\1[ \t]*$/gmu

/** Placeholder colours handed to Mermaid, swapped for design tokens after rendering. */
const SENTINELS: Record<string, { hex: string; token: string }> = {
  node: { hex: '#0a0b0c', token: 'var(--cb-bg-2)' },
  border: { hex: '#0d0e0f', token: 'var(--cb-accent)' },
  text: { hex: '#101112', token: 'var(--cb-text)' },
  line: { hex: '#131415', token: 'var(--cb-text-muted)' },
  cluster: { hex: '#161718', token: 'var(--cb-bg)' },
  label: { hex: '#191a1b', token: 'var(--cb-bg)' },
}
const s = (k: keyof typeof SENTINELS): string => SENTINELS[k]?.hex ?? ''
const THEME_VARIABLES = {
  background: s('cluster'),
  primaryColor: s('node'),
  secondaryColor: s('node'),
  tertiaryColor: s('node'),
  mainBkg: s('node'),
  primaryBorderColor: s('border'),
  secondaryBorderColor: s('border'),
  tertiaryBorderColor: s('border'),
  nodeBorder: s('border'),
  primaryTextColor: s('text'),
  secondaryTextColor: s('text'),
  tertiaryTextColor: s('text'),
  textColor: s('text'),
  titleColor: s('text'),
  nodeTextColor: s('text'),
  lineColor: s('line'),
  clusterBkg: s('cluster'),
  clusterBorder: s('line'),
  edgeLabelBackground: s('label'),
}

const hashOf = (source: string): string =>
  createHash('sha256')
    .update(`${String(RENDER_REVISION)}\n${source.trim()}`)
    .digest('hex')
    .slice(0, 16)

const svgPath = (source: string): string => join(DIR, `${hashOf(source)}.svg`)

/** Every ```mermaid fence body in a Markdown text. */
function mermaidBlocks(markdown: string): string[] {
  return [...markdown.matchAll(FENCE)].map((m) => m[2] ?? '').filter((b) => b.trim() !== '')
}

const escapeHtml = (t: string): string =>
  t
    .replaceAll('&', '&amp;')
    .replaceAll('<', '&lt;')
    .replaceAll('>', '&gt;')
    .replaceAll('{', '&#123;')
    .replaceAll('}', '&#125;')

/** The figure that replaces a ```mermaid fence. Throws when the SVG has not been rendered. */
function figure(source: string): string {
  const file = svgPath(source)
  if (!existsSync(file)) {
    throw new Error(`Mermaid diagram not rendered (${file}). Run \`npm run build\` where Chromium is available.`)
  }
  return (
    `<figure class="diagram">${readFileSync(file, 'utf8').trim()}` +
    `<details><summary>Diagram source (Mermaid)</summary><pre><code>${escapeHtml(source.trim())}</code></pre></details></figure>\n`
  )
}

/** markdown-it plugin: ```mermaid fences render as the committed SVG. */
export function mermaidFigures(md: MarkdownRenderer): void {
  const { fence } = md.renderer.rules
  md.renderer.rules['fence'] = (tokens, idx, opts, env, self) => {
    const token = tokens[idx]
    if (token?.info.trim() === 'mermaid') {
      return figure(token.content)
    }
    return fence ? fence(tokens, idx, opts, env, self) : self.renderToken(tokens, idx, opts)
  }
}

function markdownFiles(root: string): string[] {
  return readdirSync(root, { recursive: true, encoding: 'utf8' })
    .filter((f) => f.endsWith('.md') && !/(^|\/)(node_modules|\.vitepress|public|\.cache)\//u.test(f))
    .map((f) => join(root, f))
}

function mermaidScript(): string {
  const tmp = mkdtempSync(join(tmpdir(), 'clawbio-mermaid-'))
  try {
    const tgz = execFileSync('npm', ['pack', `mermaid@${MERMAID_VERSION}`, '--silent', '--pack-destination', tmp], {
      encoding: 'utf8',
    }).trim()
    execFileSync('tar', ['-xzf', join(tmp, tgz), '-C', tmp, 'package/dist/mermaid.min.js'])
    return readFileSync(join(tmp, 'package/dist/mermaid.min.js'), 'utf8')
  } finally {
    rmSync(tmp, { recursive: true, force: true })
  }
}

function chromePath(): string | undefined {
  const env = process.env['CHROME_PATH']
  if (env) {
    return env
  }
  return existsSync('/opt/pw-browsers/chromium') ? '/opt/pw-browsers/chromium' : undefined
}

/** Runs in the page: render, inline computed colours as tokens, drop Mermaid's <style>. */
/* oxlint-disable unicorn/consistent-function-scoping -- page.evaluate ships only renderInPage's source, so its helpers stay inside */
async function renderInPage(args: {
  id: string
  source: string
  themeVariables: Record<string, string>
  tokens: Record<string, string>
}): Promise<{ svg: string; unmapped: string[] }> {
  interface Mermaid {
    initialize: (c: unknown) => void
    render: (id: string, src: string) => Promise<{ svg: string }>
  }
  const { mermaid } = globalThis as unknown as { mermaid: Mermaid }
  mermaid.initialize({
    startOnLoad: false,
    securityLevel: 'strict',
    theme: 'base',
    htmlLabels: false,
    flowchart: { htmlLabels: false, curve: 'basis' },
    fontFamily: "'Segoe UI', system-ui, -apple-system, sans-serif",
    themeVariables: args.themeVariables,
  })
  const { svg } = await mermaid.render(args.id, args.source)
  document.body.innerHTML = svg
  const root = document.querySelector('svg')
  if (!root) {
    throw new Error('Mermaid returned no <svg>')
  }
  // Colours a diagram sets itself (classDef, style) are not tokens: they are drawn neutral so text
  // keeps its contrast in both schemes, and listed in the build log.
  // Helpers live inside this function because page.evaluate ships only its source to the page.
  const unmapped = new Set<string>()
  const transparent = new Set(['none', '', 'rgba(0, 0, 0, 0)'])
  const token = (v: string, fallback: string): string => {
    if (transparent.has(v)) {
      return 'none'
    }
    const t = args.tokens[v]
    if (t === undefined) {
      unmapped.add(v)
    }
    return t ?? fallback
  }
  const shapeDecls = (cs: CSSStyleDeclaration, stroke: string): string[] => {
    if (stroke === 'none') {
      return []
    }
    const dashed = !/^(none|[\d.]+px, 0px)$/u.test(cs.strokeDasharray)
    return [
      `stroke:${stroke}`,
      `stroke-width:${cs.strokeWidth}`,
      ...(dashed ? [`stroke-dasharray:${cs.strokeDasharray}`] : []),
    ]
  }
  const textDecls = (cs: CSSStyleDeclaration): string[] =>
    [
      `text-anchor:${cs.textAnchor}`,
      cs.dominantBaseline === 'auto' ? '' : `dominant-baseline:${cs.dominantBaseline}`,
      cs.fontSize === '16px' ? '' : `font-size:${cs.fontSize}`,
      Number(cs.fontWeight) >= 600 ? `font-weight:${cs.fontWeight}` : '',
    ].filter(Boolean)
  const paint = (el: Element): void => {
    const cs = getComputedStyle(el)
    const isText = el.tagName === 'text'
    const fill = `fill:${token(cs.fill, isText ? 'var(--cb-text)' : 'var(--cb-bg-2)')}`
    const stroke = token(cs.stroke, 'var(--cb-text-muted)')
    el.setAttribute('style', [fill, ...(isText ? textDecls(cs) : shapeDecls(cs, stroke))].join(';'))
  }
  const strip = (diagram: Element): void => {
    for (const el of diagram.querySelectorAll('tspan')) {
      el.removeAttribute('style')
    }
    for (const st of diagram.querySelectorAll('style')) {
      st.remove()
    }
    for (const el of [diagram, ...diagram.querySelectorAll('[class]')]) {
      el.removeAttribute('class')
    }
  }
  const size = (diagram: Element): void => {
    const width = /max-width:\s*([\d.]+)px/u.exec(diagram.getAttribute('style') ?? '')?.[1] ?? '800'
    diagram.setAttribute(
      'style',
      `max-width:${String(Math.ceil(Number(width)))}px;height:auto;font-family:var(--cb-font);font-size:16px`,
    )
    diagram.removeAttribute('height')
  }
  const label = (diagram: Element): void => {
    diagram.setAttribute('role', 'img')
    if (diagram.querySelector('title')) {
      return
    }
    // No accTitle in the source: name the image so screen readers announce it (axe diagram-img-alt).
    const title = document.createElementNS('http://www.w3.org/2000/svg', 'title')
    title.id = `${args.id}-title`
    title.textContent = 'Diagram. Its Mermaid source text is in the details below.'
    diagram.prepend(title)
    diagram.setAttribute('aria-labelledby', title.id)
  }
  for (const el of root.querySelectorAll('rect, path, polygon, circle, ellipse, line, polyline, text')) {
    paint(el)
  }
  strip(root)
  size(root)
  label(root)
  // Hundredths of a pixel are invisible; keeping one decimal halves the size of large diagrams.
  const svgText = root.outerHTML.replaceAll(/(\d+\.\d)\d+/gu, '$1')
  return { svg: svgText, unmapped: [...unmapped] }
}
/* oxlint-enable unicorn/consistent-function-scoping */

async function render(sources: string[]): Promise<void> {
  const { chromium } = await import('playwright-core')
  const executablePath = chromePath()
  const browser = await chromium.launch(executablePath ? { executablePath } : {})
  try {
    const page = await browser.newPage()
    await page.setContent('<!doctype html><html><body></body></html>')
    await page.addScriptTag({ content: mermaidScript() })
    const tokens = Object.fromEntries(
      Object.values(SENTINELS).map(({ hex, token }) => {
        const [r, g, b] = [1, 3, 5].map((i) => Number.parseInt(hex.slice(i, i + 2), 16))
        return [`rgb(${String(r)}, ${String(g)}, ${String(b)})`, token]
      }),
    )
    // One page renders the diagrams one after another: Mermaid keeps global state per render.
    for (const source of sources) {
      const id = `diagram-${hashOf(source)}`
      // oxlint-disable-next-line no-await-in-loop -- renders share one page, so they run in turn
      const { svg, unmapped } = await page.evaluate(renderInPage, {
        id,
        source: source.trim(),
        themeVariables: THEME_VARIABLES,
        tokens,
      })
      if (unmapped.length > 0) {
        console.warn(`[mermaid] ${id}: own colours drawn neutral: ${unmapped.join(', ')}`)
      }
      writeFileSync(svgPath(source), `${svg}\n`)
      console.log(`[mermaid] rendered ${id}`)
    }
  } finally {
    await browser.close()
  }
}

function pruneUnused(sources: readonly string[]): void {
  const used = new Set(sources.map((src) => `${hashOf(src)}.svg`))
  for (const f of readdirSync(DIR).filter((name) => name.endsWith('.svg') && !used.has(name))) {
    rmSync(join(DIR, f))
    console.log(`[mermaid] removed unused ${f}`)
  }
}

/** Render diagrams that have no SVG yet and delete SVGs no page uses. Called from the VitePress config. */
export async function prerenderDiagrams(siteRoot: string): Promise<void> {
  const sources = [...new Set(markdownFiles(siteRoot).flatMap((f) => mermaidBlocks(readFileSync(f, 'utf8'))))]
  mkdirSync(DIR, { recursive: true })
  // Pages synced from docs/ exist only after `npm run generate`; before that, prune nothing.
  const generated = existsSync(join(siteRoot, '.vitepress/generated/skills.json'))
  const missing = sources.filter((src) => !existsSync(svgPath(src)))
  if (missing.length > 0) {
    await render(missing)
  }
  if (generated) {
    pruneUnused(sources)
  }
}
