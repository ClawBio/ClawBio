#!/usr/bin/env node
// Usage: node checks/npm-audit.mts [report-dir]
//
// npm audit for the production dependency tree (what ships to readers) and the full tree
// (build tools included). Writes both JSON reports and fails on any high or critical
// advisory in production dependencies; the full-tree counts are reported for review.
import { execFile } from 'node:child_process'
import { mkdir, writeFile } from 'node:fs/promises'
import { join } from 'node:path'
import { promisify } from 'node:util'

interface AuditReport {
  metadata?: { vulnerabilities?: Record<string, number>; dependencies?: { prod?: number; total?: number } }
}

const dir = process.argv[2] ?? 'test-results'

/** npm audit exits non-zero when it finds anything, so read stdout whatever the exit code. */
// oxlint-disable-next-line typescript/strict-void-return -- promisify ignores the ChildProcess that execFile returns
const run = promisify(execFile)
async function audit(args: string[]): Promise<string> {
  try {
    const { stdout } = await run('npm', ['audit', '--json', ...args], { maxBuffer: 32 * 1024 * 1024 })
    return stdout
  } catch (error: unknown) {
    const { stdout } = error as { stdout?: string }
    if (stdout !== undefined && stdout !== '') {
      return stdout
    }
    throw error
  }
}

await mkdir(dir, { recursive: true })
const summary = (name: string, raw: string): Record<string, number> => {
  const sev = (JSON.parse(raw) as AuditReport).metadata?.vulnerabilities
  // Without counts npm did not audit (the registry was unreachable): that is not "0 vulnerabilities".
  if (sev === undefined) {
    throw new Error(`${name}: npm audit gave no result: ${raw.slice(0, 300)}`)
  }
  const counts = ['critical', 'high', 'moderate', 'low'].map((level) => `${level}=${sev[level] ?? 0}`)
  console.log(`${name}: ${sev['total'] ?? 0} vulnerabilities (${counts.join(' ')})`)
  return sev
}

const prod = await audit(['--omit=dev'])
await writeFile(join(dir, 'npm-audit-prod.json'), prod)
const all = await audit([])
await writeFile(join(dir, 'npm-audit-all.json'), all)

const sev = summary('production deps', prod)
summary('all deps (report only)', all)
process.exit((sev['high'] ?? 0) + (sev['critical'] ?? 0) > 0 ? 1 : 0)
