// Site rule 6: the pages ported from the old clawbio.ai and the old docs.clawbio.ai keep their
// words, word for word. For each old page this reads the upstream HTML (ClawBio/ClawBio) or the old
// MkDocs Markdown (ClawBio/docs) at the pinned commit (parity.json), splits its visible text into
// sentences and fails unless every one of them appears in the built page as written: case,
// spelling, punctuation, dates and numbers count; only spacing and Markdown/HTML formatting are
// ignored. The only other ways a sentence may be missing:
//   - parity.json "dropped": left out on purpose (a removed duplicate, a dead repository), with the
//     reason; it must stay missing.
//   - parity-exceptions.json: an approved change of wording (a live count, the Python version read
//     from pyproject.toml...), with the text the site shows instead and the reason.
//   node checks/parity.mts          (after `npm run build`; reads ClawBio/docs from GitHub)
import { execFileSync } from 'node:child_process'
import { existsSync, readFileSync, readdirSync } from 'node:fs'
import { join } from 'node:path'
import process from 'node:process'
import { HOME_DIST } from './lib.ts'
import { key, literalText, markdownText, sentences, verbatim, visibleText } from './old-text.ts'

interface Page {
  /** The old page, a path in the upstream repository. */
  readonly old: string
  /** The built page, a path under .vitepress/dist. */
  readonly built: string
  /** Sentences of the old page that were left out on purpose, with the reason. */
  readonly dropped?: Readonly<Record<string, string>>
}
interface Source {
  readonly repo: string
  readonly commit: string
  readonly pages: readonly Page[]
}
interface Config extends Source {
  /** The old docs.clawbio.ai (MkDocs): each page's Markdown at its pinned commit. */
  readonly docs: Source
}
interface Exception {
  /** The old page, as in parity.json. */
  readonly page: string
  /** The old sentence, as this check prints it. */
  readonly sentence: string
  /** What the site shows instead; `#` stands for any number (a count read at build time). */
  readonly now: string
  readonly reason: string
}

const config = JSON.parse(readFileSync(join(import.meta.dirname, 'parity.json'), 'utf8')) as Config
/** The approved exceptions: old sentences the site may show in other words, each with its reason. */
const { exceptions } = JSON.parse(readFileSync(join(import.meta.dirname, 'parity-exceptions.json'), 'utf8')) as {
  exceptions: Exception[]
}

/**
 * The text of a built page's JavaScript chunk: the panels of a tab group other than the first are
 * rendered in the browser, so their text is only there.
 */
function chunkText(built: string): string {
  const name = `${built.replace(/\.html$/u, '').replaceAll('/', '_')}.md.`
  const assets = join(HOME_DIST, 'assets')
  const chunk = readdirSync(assets).find((f) => f.startsWith(name) && f.endsWith('.js') && !f.endsWith('.lean.js'))
  if (chunk === undefined) {
    return ''
  }
  return literalText(readFileSync(join(assets, chunk), 'utf8'))
}

/** Whether the page shows an exception's text; `#` in it stands for any number (a live count). */
function shows(builtExact: string, now: string): boolean {
  const pattern = verbatim(now)
    .split('#')
    .map((part) => part.replaceAll(/[.*+?^${}()|[\]\\]/gu, String.raw`\$&`))
    .join(String.raw`[\d,.]+`)
  return new RegExp(pattern, 'u').test(builtExact)
}

function gitShow(commit: string, file: string): string {
  try {
    return execFileSync('git', ['show', `${commit}:${file}`], {
      encoding: 'utf8',
      stdio: ['ignore', 'pipe', 'ignore'],
    })
  } catch {
    return ''
  }
}

async function fetchOld(source: Source, file: string): Promise<string> {
  const local = source === config ? gitShow(source.commit, file) : ''
  if (local) {
    return local
  }
  const response = await fetch(`https://raw.githubusercontent.com/${source.repo}/${source.commit}/${file}`)
  if (!response.ok) {
    throw new Error(`${file}: HTTP ${String(response.status)}`)
  }
  return response.text()
}

let failed = false
const usedExceptions = new Set<Exception>()
for (const [source, pages] of [
  [config, config.pages],
  [config.docs, config.docs.pages],
] as const) {
  for (const page of pages) {
    const builtPath = join(HOME_DIST, page.built)
    if (!existsSync(builtPath)) {
      console.error(`✗ ${page.old}: ${page.built} is not built (run npm run build)`)
      failed = true
      continue
    }
    const builtText = `${visibleText(readFileSync(builtPath, 'utf8'))}\n${chunkText(page.built)}`
    const built = key(builtText)
    const builtExact = verbatim(builtText)
    const dropped = page.dropped ?? {}
    const old = await fetchOld(source, page.old)
    const all = sentences(page.old.endsWith('.md') ? markdownText(old) : visibleText(old))
    const counted = all.filter((s) => !(s in dropped))
    const missing: string[] = []
    let excepted = 0
    for (const s of counted) {
      if (builtExact.includes(verbatim(s))) {
        continue
      }
      const exception = exceptions.find((e) => e.page === page.old && e.sentence === s)
      if (exception !== undefined && shows(builtExact, exception.now)) {
        usedExceptions.add(exception)
        excepted += 1
      } else {
        missing.push(s)
      }
    }
    const kept = counted.length - missing.length
    const stale = Object.keys(dropped).filter((s) => built.includes(key(s)) || !all.includes(s))
    const ok = missing.length === 0 && stale.length === 0
    failed ||= !ok
    console.log(
      `${ok ? '✓' : '✗'} ${page.old} → ${page.built}: ${kept}/${counted.length} sentences word for word${excepted > 0 ? ` (${String(excepted)} approved exceptions)` : ''}, ${Object.keys(dropped).length} dropped on purpose`,
    )
    for (const s of missing) {
      console.log(`    missing: ${s}`)
    }
    for (const s of stale) {
      const where = all.includes(s) ? 'on the page' : 'not on the old page'
      console.log(`    parity.json lists as dropped, but it is ${where}: ${s}`)
    }
  }
}
for (const e of exceptions.filter((x) => !usedExceptions.has(x))) {
  failed = true
  console.log(
    `✗ parity-exceptions.json: stale (the sentence is on the page, or the exception's text is not): ${e.page}: ${e.sentence}`,
  )
}
process.exitCode = failed ? 1 : 0
